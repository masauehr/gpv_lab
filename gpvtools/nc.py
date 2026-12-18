"""NetCDF の検査、GRIB2→NetCDF 変換（wgrib2 -netcdf）、変換後の突き合わせ。"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .wg2 import run_wgrib2, wgrib2_inventory


def inspect_netcdf(path) -> dict:
    """NetCDF の中身を検査する。xarray で読み、値は実際に計算して確認する。

    戻り値: {"summary": dict, "coords": DataFrame, "variables": DataFrame, "warnings": [str]}
    確認すること: 次元・座標の範囲と等間隔性・時刻の刻み・各変数の単位/最小/最大/欠損率。
    """
    import xarray as xr

    p = Path(path)
    warnings: list[str] = []
    with xr.open_dataset(p) as ds:
        ds = ds.load()
    summary = {"file": p.name, "size_MB": round(p.stat().st_size / 1e6, 2),
               "dims": dict(ds.sizes), "attrs": dict(ds.attrs)}

    crows = []
    for name, c in ds.coords.items():
        row = {"coord": name, "n": int(c.size), "dtype": str(c.dtype)}
        if np.issubdtype(c.dtype, np.datetime64):
            v = c.values
            row.update(min=str(v.min())[:19], max=str(v.max())[:19])
            if c.size > 1:
                d = np.unique(np.diff(v))
                row["step"] = str(d[0] / np.timedelta64(1, "h")) + " h" if len(d) == 1 else "不揃い"
                if len(d) != 1:
                    warnings.append(f"時刻 {name} の刻みが一定でない: {[str(x / np.timedelta64(1, 'h')) + 'h' for x in d[:5]]}")
        elif np.issubdtype(c.dtype, np.number) and c.size > 0:
            v = c.values.astype("float64")
            row.update(min=float(v.min()), max=float(v.max()))
            if c.size > 1:
                d = np.unique(np.round(np.diff(v), 6))
                row["step"] = float(d[0]) if len(d) == 1 else "不揃い"
                if len(d) != 1:
                    warnings.append(f"座標 {name} の刻みが一定でない")
        crows.append(row)

    vrows = []
    for name, v in ds.data_vars.items():
        a = v.values.astype("float64")
        nan = float(np.isnan(a).mean()) if a.size else 1.0
        vrows.append({"var": name, "dims": ",".join(v.dims), "units": v.attrs.get("units"),
                      "long_name": v.attrs.get("long_name"), "level": v.attrs.get("level"),
                      "min": float(np.nanmin(a)) if nan < 1 else None,
                      "max": float(np.nanmax(a)) if nan < 1 else None,
                      "nan_frac": round(nan, 4)})
        if nan > 0 and "time" in v.dims:
            # 全面欠損の時刻を示す（積算・平均の要素は先頭時刻が空になりやすい）
            arr = v.transpose("time", ...).values.reshape(v.sizes["time"], -1)
            empty = np.isnan(arr).all(axis=1)
            if empty.any():
                ts = [str(t)[:13] for t in v["time"].values[empty]]
                warnings.append(f"{name}: 全面欠損の時刻 {ts[:6]}{'…' if len(ts) > 6 else ''}")
    return {"summary": summary, "coords": pd.DataFrame(crows),
            "variables": pd.DataFrame(vrows), "warnings": warnings}


def nc_varname(var: str, level: str) -> str:
    """wgrib2 -netcdf が付ける変数名の規則（実機で確認した範囲）。

    『要素_レベル』で、レベルの空白は除き、小数点は D にする。
    例: TMP + "1.5 m above ground" → TMP_1D5maboveground / TMP + "1000 mb" → TMP_1000mb
    """
    return f"{var}_{level.replace(' ', '').replace('.', 'D')}"


def grib_to_netcdf(grib, out, match: str) -> dict:
    """GRIB2 の一部（-match で選んだメッセージ）を NetCDF にする。

    WXBC と同じ方式（wgrib2 -match ... -netcdf）。途中で失敗した不完全なファイルが
    残らないよう .part に書いてから改名する。選んだメッセージ数も記録に残す。
    変換で失われる情報（積算・平均の区間など）は verify_netcdf_against_grib で確認する。
    """
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    sel = wgrib2_inventory(grib, match=match)
    if sel.empty:
        raise ValueError(f"-match '{match}' に一致するメッセージが無い")
    part = out.with_name(out.name + ".part")
    part.unlink(missing_ok=True)
    try:
        run_wgrib2(grib, "-match", match, "-netcdf", str(part))
        part.rename(out)
    except Exception:
        part.unlink(missing_ok=True)
        raise
    return {"out": str(out), "selected_messages": len(sel),
            "vars": sorted(set(zip(sel["var"], sel["level"]))), "size_MB": round(out.stat().st_size / 1e6, 2)}


def verify_netcdf_against_grib(grib, nc, lonlat: tuple[float, float], match: str,
                               rtol: float = 5e-5, atol: float = 1e-6) -> pd.DataFrame:
    """変換後の NetCDF が元の GRIB2 と同じ値かを、1地点で突き合わせる。

    選んだ各メッセージについて、NetCDF の同じ変数・同じ時刻・最寄り格子の値と比べる。
    status: ok / 値違い / 変数なし / 時刻なし / 欠損（NetCDF側がNaN）
    NetCDF に落ちた時点で『区間（0-1 hour acc など）』の情報は time 座標に畳まれるので、
    積算・平均の要素は時刻の対応（区間の終わりか）をここで確かめる。
    """
    import xarray as xr

    inv = wgrib2_inventory(grib, lonlat, match=match)
    rows = []
    with xr.open_dataset(nc) as ds:
        for _, r in inv.iterrows():
            name = nc_varname(r["var"], r["level"])
            rec = {"msg": r["msg"], "var": r["var"], "level": r["level"], "step": r["step"],
                   "vt": r["vt"], "nc_var": name, "grib_val": r["val"], "nc_val": None, "status": None}
            if name not in ds.data_vars:
                rec["status"] = "変数なし"
            else:
                t = pd.to_datetime(r["vt"], format="%Y%m%d%H")
                try:
                    pt = ds[name].sel(time=t).sel(latitude=r["lat"], longitude=r["lon"], method="nearest")
                    v = float(pt.values)
                    rec["nc_val"] = v
                    gv = r["val"] if abs(r["val"]) < 1e19 else np.nan
                    if np.isnan(v) and np.isnan(gv):
                        rec["status"] = "ok"
                    elif np.isnan(v):
                        rec["status"] = "欠損（NetCDF側がNaN）"
                    else:
                        rec["status"] = "ok" if np.isclose(v, gv, rtol=rtol, atol=atol) else "値違い"
                except KeyError:
                    rec["status"] = "時刻なし"
            rows.append(rec)
    return pd.DataFrame(rows)
