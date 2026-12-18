"""格子点の値の取得と、『緯度経度から正しい格子点を取れているか』の確認。

格子点の選び方を3通りで行い、突き合わせる。
  1. 計算（この関数の nearest_index）: 格子の定義（緯度・経度の並び）から最寄りの添字を計算する。独立した基準。
  2. wgrib2 の `-lon 経度 緯度`
  3. pygrib で緯度経度配列から距離最小(argmin)を探す（よく書かれる素朴な方法）
領域外・格子の中間（タイ）・経度表記（西経/0〜360）・緯度の並び順で、この3つの結果が割れうる。
"""
from __future__ import annotations

import math
import re

import numpy as np
import pandas as pd

from .pgutil import close_grib
from .wg2 import parse_inventory_line, run_wgrib2, wgrib2_inventory

TIE_TOL = 1e-6          # 距離の差が格子間隔のこの割合以下ならタイ
RTOL, ATOL = 5e-5, 1e-6   # wgrib2 の表示は有効数字6桁


# ---------------------------------------------------------------- 格子の軸
def grid_axes(m) -> tuple[np.ndarray, np.ndarray]:
    """pygrib のメッセージから、緯度の1次元配列と経度の1次元配列を返す（規則緯度経度格子のみ）。

    配列の並びはファイルのまま。GRIB2 は多くが北から南（緯度が小さくなる向き）で、
    values[j, i] の j が緯度（北から）、i が経度（西から）の添字になる。
    """
    if m.gridType != "regular_ll":
        raise NotImplementedError(f"規則緯度経度格子のみ対応: {m.gridType}")
    la, lo = m.latlons()
    return la[:, 0].copy(), lo[0, :].copy()


def nearest_index(lats, lons, lon: float, lat: float) -> dict:
    """緯度経度から最寄りの格子点の添字を『計算』する。

    戻り値の主なキー:
      j, i          最寄り格子点の添字（距離が同じ2点があるときは添字の小さい方）
      lat_g, lon_g  その格子点の緯度経度（経度は格子の表記に合わせる）
      in_domain     領域内か（格子点から半格子以内）。外なら False
      tie_lat/tie_lon  最寄りが2点（格子の中間）か。candidates に候補の添字を入れる
      dlat, dlon    格子間隔
    経度は 0〜360・-180〜180・-220.5 など、どの表記で与えても格子の表記に合わせて扱う。
    """
    lats = np.asarray(lats, float)
    lons = np.asarray(lons, float)
    if lons.size < 2 or lats.size < 2:
        raise ValueError("格子が小さすぎる")
    if not np.all(np.diff(lons) > 0):
        raise ValueError("経度が昇順でない格子は未対応")
    dlat, dlon = float(abs(lats[1] - lats[0])), float(abs(lons[1] - lons[0]))
    span = float(lons[-1] - lons[0]) + dlon
    is_global = span >= 360.0 - 1e-6

    lonq = lons[0] + ((lon - lons[0]) % 360.0)            # 格子の経度の表記に合わせる
    if is_global:
        dl = np.abs(((lons - lonq + 180.0) % 360.0) - 180.0)   # 周期（経度0度をまたぐ）
    else:
        dl = np.abs(lons - lonq)
    dt = np.abs(lats - lat)

    def pick(d, step):
        order = np.argsort(d, kind="stable")
        best = int(order[0])
        tie = abs(d[order[0]] - d[order[1]]) <= TIE_TOL * step
        return best, bool(tie), [int(order[0]), int(order[1])] if tie else [best]

    i, tie_lon, cand_i = pick(dl, dlon)
    j, tie_lat, cand_j = pick(dt, dlat)
    lat_in = (lats.min() - dlat / 2 - 1e-9) <= lat <= (lats.max() + dlat / 2 + 1e-9)
    lon_in = True if is_global else bool(dl[i] <= dlon / 2 + 1e-9)
    return {"j": j, "i": i, "lat_g": float(lats[j]), "lon_g": float(lons[i]),
            "in_domain": bool(lat_in and lon_in),
            "tie_lat": tie_lat, "tie_lon": tie_lon, "cand_j": cand_j, "cand_i": cand_i,
            "dlat": dlat, "dlon": dlon, "global": is_global}


def distance_km(lon1, lat1, lon2, lat2) -> float:
    """2点間の大圏距離[km]（確認用の概算）。"""
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dphi, dl = p2 - p1, math.radians(((lon2 - lon1 + 180) % 360) - 180)
    a = math.sin(dphi / 2) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2) ** 2
    return 6371.0 * 2 * math.asin(min(1.0, math.sqrt(a)))


def _filled(a) -> float:
    return float(np.ma.filled(np.ma.asarray(a, dtype="float64"), np.nan))


# ---------------------------------------------------------------- 値の取得（3通り）
def value_formula(m, lonlat, axes=None):
    """方法1: 添字を計算して values[j, i] を読む。(値, 選択情報) を返す。領域外なら値は NaN。"""
    la, lo = axes or grid_axes(m)
    sel = nearest_index(la, lo, lonlat[0], lonlat[1])
    v = _filled(m.values[sel["j"], sel["i"]]) if sel["in_domain"] else float("nan")
    return v, sel


def value_argmin(m, lonlat):
    """方法3: 緯度経度配列から距離最小の点を探す素朴な方法。領域外でも端の値を返してしまう点に注意。"""
    la, lo = m.latlons()
    d = (la - lonlat[1]) ** 2 + (((lo - lonlat[0] + 180) % 360) - 180) ** 2
    j, i = np.unravel_index(int(np.argmin(d)), d.shape)
    return _filled(m.values[j, i]), (float(lo[j, i]), float(la[j, i]))


def wgrib2_point(path, label: str, lonlat) -> dict:
    """方法2: wgrib2 の -lon で1メッセージ（label 例 "1.5"）の最寄り点の値を読む。

    領域外は lon=999,lat=999,val=9.999e+20 で返る（欠損として扱い、NaN にする）。
    """
    out = run_wgrib2(path, "-d", label, "-lon", str(lonlat[0]), str(lonlat[1]), check=False)
    line = [l for l in out.splitlines() if "val=" in l][-1]
    kv = dict(x.split("=", 1) for x in re.search(r"lon=[^:]*", line).group(0).split(",") + [re.search(r"val=[^:]*", line).group(0)])
    lon, lat, val = float(kv["lon"]), float(kv["lat"]), float(kv["val"])
    undefined = abs(val) > 1e19 or lon == 999
    return {"lon_g": float("nan") if undefined else lon, "lat_g": float("nan") if undefined else lat,
            "val": float("nan") if undefined else val, "undefined": bool(undefined)}


def values_close(a, b) -> bool:
    if np.isnan(a) and np.isnan(b):
        return True
    return bool(np.isclose(a, b, rtol=RTOL, atol=ATOL))


# ---------------------------------------------------------------- メッセージの選択・時系列
def find_messages(path, var: str, level: str | None = None, lonlat=None) -> pd.DataFrame:
    """wgrib2 のインベントリから、要素(var)・レベル(level)でメッセージを選ぶ。n は pygrib の通し番号。

    wgrib2 と pygrib はメッセージ順が一致する（読み比べで確認済み）ので、行番号+1 が n。
    """
    inv = wgrib2_inventory(path, lonlat)
    inv.insert(0, "n", np.arange(1, len(inv) + 1))
    sel = inv[inv["var"] == var]
    if level is not None:
        sel = sel[sel["level"] == level]
    return sel.reset_index(drop=True)


def series(path, var: str, level: str, lonlat) -> pd.DataFrame:
    """ある要素・レベルの、指定点の時系列を3通りの方法で取り出して並べる。

    列: n, msg, step, vt(wgrib2の有効時刻=積算は区間の終わり), val_formula, val_wgrib2, val_argmin,
        lon_g, lat_g（計算で選んだ格子点）, in_domain, tie, agree（計算とwgrib2が一致 or タイ）
    """
    import pygrib

    rows = find_messages(path, var, level, lonlat)
    if rows.empty:
        raise ValueError(f"{var} / {level} が見つからない")
    g = pygrib.open(str(path))
    cache = {}
    out = []
    for _, r in rows.iterrows():
        m = g.message(int(r["n"]))
        key = (m.Ni, m.Nj, m["latitudeOfFirstGridPointInDegrees"], m["longitudeOfFirstGridPointInDegrees"])
        if key not in cache:
            cache[key] = grid_axes(m)
        vf, sel = value_formula(m, lonlat, cache[key])
        va, _ = value_argmin(m, lonlat)
        vw = r["val"] if abs(r["val"]) < 1e19 else float("nan")
        tie = sel["tie_lat"] or sel["tie_lon"]
        out.append({"n": r["n"], "msg": r["msg"], "step": r["step"], "vt": r["vt"],
                    "val_formula": vf, "val_wgrib2": vw, "val_argmin": va,
                    "lon_g": sel["lon_g"], "lat_g": sel["lat_g"], "in_domain": sel["in_domain"], "tie": tie,
                    "agree": bool(tie or values_close(vf, vw))})
    close_grib(g)
    df = pd.DataFrame(out)
    df["time"] = pd.to_datetime(df["vt"], format="%Y%m%d%H")
    return df


def neighborhood(path, n: int, lonlat, half: int = 2):
    """最寄り格子点のまわり(2*half+1 四方)の数値を、緯度経度のラベルつきで返す。

    戻り値: (DataFrame[行=緯度, 列=経度], 選ばれたセルの(行, 列)の位置, 選択情報)
    端では範囲を切り詰める。行は緯度の並び（ファイルのまま。北から南が多い）。
    """
    import pygrib

    g = pygrib.open(str(path))
    m = g.message(n)
    la, lo = grid_axes(m)
    sel = nearest_index(la, lo, lonlat[0], lonlat[1])
    j0, j1 = max(0, sel["j"] - half), min(la.size, sel["j"] + half + 1)
    i0, i1 = max(0, sel["i"] - half), min(lo.size, sel["i"] + half + 1)
    vals = np.ma.filled(np.ma.asarray(m.values[j0:j1, i0:i1], dtype="float64"), np.nan)
    df = pd.DataFrame(vals, index=[round(float(x), 4) for x in la[j0:j1]],
                      columns=[round(float(x), 4) for x in lo[i0:i1]])
    df.index.name, df.columns.name = "緯度\\経度", None
    close_grib(g)
    return df, (sel["j"] - j0, sel["i"] - i0), sel


def nc_series(nc_path, name: str, lonlat, lat_name="latitude", lon_name="longitude") -> pd.DataFrame:
    """NetCDF（wgrib2 -netcdf の出力など）の変数について、同じ計算で格子点を選んで時系列を返す。

    NetCDF は緯度が南から北の並びになることが多く、GRIB2（北から南）と添字が逆になる点を確認できる。
    """
    import xarray as xr

    with xr.open_dataset(nc_path) as ds:
        sel = nearest_index(ds[lat_name].values, ds[lon_name].values, lonlat[0], lonlat[1])
        da = ds[name].isel({lat_name: sel["j"], lon_name: sel["i"]}).load()
    out = pd.DataFrame({"time": pd.to_datetime(da["time"].values), "val": da.values.astype("float64")})
    out.attrs.update(sel)
    return out
