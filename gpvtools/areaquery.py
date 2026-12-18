"""指定領域の数値を取り出して、表・統計・画像・CSV にする（Webアプリの中身。画面に依存しない部分）。

流れ:
  list_files      … 取得済みの GRIB2 ファイルを探す（Webには「id」だけを渡し、パスは渡さない）
  element_catalog … ファイルにある要素・レベル・有効時刻の一覧（＋計算で作れる要素）
  get_field       … 要素と有効時刻を指定して、全域の格子値を読む
  parse_box       … 領域の指定を検査する
  region_stats    … 領域内の統計
  to_csv          … CSV（縦持ち long / 行列 matrix）
  render_png      … 分布図＋格子点値の画像

値は GRIB2 に入っている値そのもの（単位変換しない）。気温[℃]・相当温位・推定地形高度は「計算で作る要素」として別に並べる。
"""
from __future__ import annotations

import csv
import hashlib
import io
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from . import areaplot as ap
from . import thermo
from .wg2 import wgrib2_inventory

# 代表的な要素の日本語名と単位（GRIB2 の短縮名 → (名前, 単位)）。未登録の要素はそのまま表示する。
ELEMENT_INFO = {
    "TMP": ("気温", "K"), "RH": ("相対湿度", "%"), "UGRD": ("風 東西成分", "m/s"), "VGRD": ("風 南北成分", "m/s"),
    "PRES": ("地上気圧", "Pa"), "PRMSL": ("海面更正気圧", "Pa"), "TCDC": ("全雲量", "%"), "LCDC": ("下層雲量", "%"),
    "MCDC": ("中層雲量", "%"), "HCDC": ("上層雲量", "%"), "APCP": ("降水量", "kg/m2"), "DSWRF": ("下向き短波放射", "W/m2"),
    "HGT": ("ジオポテンシャル高度", "gpm"), "VVEL": ("鉛直p速度", "Pa/s"), "DZDT": ("鉛直速度", "m/s"),
    "TMAX": ("最高気温", "K"), "TMIN": ("最低気温", "K"), "tt": ("気温", "K"),
}

# 計算で作る要素: key → (表示名, 単位, 必要な (要素, レベル) の一覧)。レベル "NS" は地上気温の高さ（下の NS_LEVELS から自動で選ぶ）
NS_LEVELS = ("1.5 m above ground", "2 m above ground")          # MSM は 1.5 m、GSM は 2 m
_NEED = [("TMP", "NS"), ("RH", "NS"), ("PRES", "surface"), ("PRMSL", "mean sea level")]
DERIVED = {
    "d:tc": ("気温 [℃]（TMPを℃に換算）", "℃", [_NEED[0]]),
    "d:thetae": ("相当温位 [K]（気温・相対湿度・地上気圧から計算）", "K", [_NEED[0], _NEED[1], _NEED[2]]),
    "d:zest": ("推定地形高度 [m]（PRMSLとPRESから推定。目安）", "m", [_NEED[0], _NEED[2], _NEED[3]]),
}

MAX_AREA_JSON_CELLS = 2500        # 画面の数値表に載せる格子の上限。これを超える領域は、この数以下になるよう間引く
MAX_IMAGE_LABELS = 300            # 画像に数値を書く格子の上限（超えたら間引く）
MIN_PLACEMENT_CELLS = 20          # 位置の確認に必要な最小の格子数（縦横それぞれ。足りなければ領域を広げる）


# ---------------------------------------------------------------- ファイル
def _is_grib(path: Path) -> bool:
    try:
        with open(path, "rb") as f:
            return f.read(4) == b"GRIB"
    except OSError:
        return False


def file_id(path) -> str:
    return hashlib.sha1(str(Path(path).resolve()).encode("utf-8")).hexdigest()[:10]


def list_files(dirs) -> list[dict]:
    """dirs 以下の GRIB2 ファイルを新しい順に並べる。戻り値の id でだけ後続の関数を呼ぶ（任意パスは受けない）。"""
    out = []
    for prio, d in enumerate(dirs):
        d = Path(d)
        if not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if p.is_file() and p.suffix.lower() in (".bin", ".grib2", ".grb2") and not p.name.endswith(".part") and _is_grib(p):
                st = p.stat()
                out.append({"id": file_id(p), "name": p.name, "path": str(p), "size_mb": round(st.st_size / 1e6, 1),
                            "mtime": st.st_mtime, "prio": prio})
    out.sort(key=lambda r: r["name"], reverse=True)
    out.sort(key=lambda r: r["prio"])               # 安定ソート: フォルダの優先順 → 名前の新しい順
    seen, uniq = set(), []
    for r in out:                                   # 同じ id（同じファイル）の重複を除く
        if r["id"] not in seen:
            seen.add(r["id"]); uniq.append(r)
    return uniq


def resolve_file(files: list[dict], fid: str) -> Path:
    for r in files:
        if r["id"] == fid:
            return Path(r["path"])
    raise KeyError(f"ファイルidが見つからない: {fid}")


# ---------------------------------------------------------------- 要素の一覧
def vt_labels(vt: str) -> dict:
    t = datetime.strptime(vt, "%Y%m%d%H")
    j = t + timedelta(hours=9)
    return {"vt": vt, "utc": t.strftime("%Y-%m-%d %H UTC"), "jst": j.strftime("%m/%d %H時 JST")}


_CATALOG_CACHE: dict = {}


def is_hidden_var(var: str) -> bool:
    """一覧に出さない補助的な要素（面的統計の備考 rmk・誤差 err_*。値が一定・目的の値でないため）。"""
    return var == "rmk" or var.startswith("err_")


def element_catalog(path) -> dict:
    """ファイルにある要素の一覧。

    積算・平均（acc/ave）の要素も含める（面的統計の気温 tt など、主役の要素がこの形のため）。
    その有効時刻は wgrib2 と同じ「区間の終わり」で、vt_interval に印を付ける（画面に注記する）。
    """
    path = Path(path)
    key = (str(path), path.stat().st_mtime_ns)
    if key in _CATALOG_CACHE:
        return _CATALOG_CACHE[key]
    inv = wgrib2_inventory(path)
    inv = inv[~inv["var"].map(is_hidden_var)]
    inv = inv.assign(interval=inv["step"].str.contains("acc|ave|min|max"))
    elements, have = [], {}
    for (var, level), g in inv.groupby(["var", "level"], sort=False):
        name, unit = ELEMENT_INFO.get(var, (var, ""))
        inst = set(g.loc[~g["interval"], "vt"])
        only_interval = sorted(set(g.loc[g["interval"], "vt"]) - inst)      # 瞬間値が無く、区間の値だけの時刻
        elements.append({"key": f"g:{var}|{level}", "var": var, "level": level, "unit": unit,
                         "label": f"{name}（{var}） {level}" + (f" [{unit}]" if unit else ""),
                         "vts": sorted(inst | set(only_interval)), "vt_interval": only_interval})
        have[(var, level)] = inst                                            # 計算要素の材料は瞬間値のみ
    for k, (label, unit, need) in DERIVED.items():
        for ns in NS_LEVELS:                                       # 地上気温の高さを1.5 m → 2 m の順に試す
            nd = [(v, ns if lv == "NS" else lv) for v, lv in need]
            if all(n in have for n in nd):
                vts = sorted(set.intersection(*[have[n] for n in nd]))
                if vts:
                    elements.append({"key": k, "var": k, "level": "", "unit": unit, "ns_level": ns,
                                     "label": label + f"  ※計算（地上気温は {ns}）", "vts": vts})
                    break
    init = inv["init"].iloc[0] if len(inv) else ""
    res = {"init": init, "n_messages": int(len(inv)), "elements": elements}
    _CATALOG_CACHE[key] = res
    return res


# ---------------------------------------------------------------- 読み取り
def get_field(path, key: str, vt: str) -> dict:
    """要素 key と有効時刻 vt の全域の格子値を読む。戻り値: la, lo, vals, label, unit（値の並びはファイルのまま＝北→南）。"""
    if key.startswith("g:"):
        var, level = key[2:].split("|", 1)
        la, lo, vals, _ = ap.field_at(path, var, level, vt, allow_interval=True)
        name, unit = ELEMENT_INFO.get(var, (var, ""))
        return {"la": la, "lo": lo, "vals": vals, "label": f"{name}（{var}） {level}", "short": f"{name}（{var}）", "unit": unit}
    if key in DERIVED:
        label, unit, _ = DERIVED[key]
        short = {"d:tc": "気温", "d:thetae": "相当温位", "d:zest": "推定地形高度"}[key]
        ns = next(e["ns_level"] for e in element_catalog(path)["elements"] if e["key"] == key)
        la, lo, T = ap.field_at(path, "TMP", ns, vt)[:3]
        if key == "d:tc":
            vals = T - 273.15
        elif key == "d:thetae":
            RH = ap.field_at(path, "RH", ns, vt)[2]
            PS = ap.field_at(path, "PRES", "surface", vt)[2]
            vals = thermo.theta_e_k(PS / 100, T, RH)
        else:
            PS = ap.field_at(path, "PRES", "surface", vt)[2]
            PM = ap.field_at(path, "PRMSL", "mean sea level", vt)[2]
            vals = thermo.terrain_height_est_m(T, PS / 100, PM / 100)
        return {"la": la, "lo": lo, "vals": vals, "label": short, "short": short, "unit": unit}
    raise ValueError(f"未知の要素キー: {key}")


# ---------------------------------------------------------------- 領域
def parse_box(w, e, s, n) -> tuple[float, float, float, float]:
    """領域 (経度西, 経度東, 緯度南, 緯度北) を検査する。"""
    try:
        w, e, s, n = (float(x) for x in (w, e, s, n))
    except (TypeError, ValueError):
        raise ValueError("領域は数値で指定してください")
    if not all(np.isfinite([w, e, s, n])):
        raise ValueError("領域は有限の数値で指定してください")
    if not (w < e and s < n):
        raise ValueError("領域は 西<東・南<北 で指定してください")
    if not (-90 <= s and n <= 90):
        raise ValueError("緯度は -90〜90 で指定してください")
    return w, e, s, n


def extend_for_box(fld: dict, box) -> dict:
    """全球データ（経度が 0〜360 表記）で、西経（負の経度）や 360 超の経度を含む領域を指定できるようにする。

    経度の配列を複製して連続させる（例: -10〜10 → 350〜360 を -10〜0 として手前に付ける）。
    表示・CSV の経度は、指定した表記（-10〜10）のまま出る。領域データ（日本周辺など）は何もしない。
    """
    lo = fld["lo"]
    if lo.max() - lo.min() < 359.0:                 # 全球でない
        return fld
    w, e = box[0], box[1]
    n_west = min(2, max(0, int(np.ceil((lo.min() - w) / 360.0))))      # 西側に何周ぶん足すか
    n_east = min(2, max(0, int(np.ceil((e - lo.min() - 360.0) / 360.0))))   # 東側（経度360°は0°と同じ点なので、それを超えるときだけ）
    if n_west == 0 and n_east == 0:
        return fld
    shifts = list(range(-n_west, n_east + 1))                          # 例: [-1, 0] → 経度-360 を手前に付ける
    los = [lo + 360.0 * k for k in shifts]
    vs = [fld["vals"]] * len(shifts)
    out = dict(fld)
    out["lo"] = np.concatenate(los)
    out["vals"] = np.concatenate(vs, axis=1)
    return out


def region_arrays(fld: dict, box):
    """領域を切り出す。戻り値: (緯度[], 経度[], 値[緯度,経度])。範囲が空ならエラー。"""
    lab, lob, vb = ap.crop(fld["la"], fld["lo"], fld["vals"], box)
    if vb.size == 0:
        la, lo = fld["la"], fld["lo"]
        raise ValueError(f"指定した領域に格子点がありません（データの範囲: 経度 {lo.min():.2f}〜{lo.max():.2f}、"
                         f"緯度 {la.min():.2f}〜{la.max():.2f}）")
    return lab, lob, vb


def _spacing(x) -> float:
    d = np.abs(np.diff(x))
    return float(np.median(d)) if len(d) else float("nan")


def region_stats(lab, lob, vb) -> dict:
    ok = np.isfinite(vb)
    st = {"n_lat": int(len(lab)), "n_lon": int(len(lob)), "n_cells": int(vb.size), "n_missing": int((~ok).sum()),
          "lat_min": float(lab.min()), "lat_max": float(lab.max()), "lon_min": float(lob.min()), "lon_max": float(lob.max()),
          "dlat": _spacing(lab), "dlon": _spacing(lob)}
    if ok.any():
        st.update({"min": float(vb[ok].min()), "max": float(vb[ok].max()), "mean": float(vb[ok].mean()),
                   "std": float(vb[ok].std())})
        j, i = np.unravel_index(np.nanargmin(np.where(ok, vb, np.inf)), vb.shape)
        st["argmin"] = {"lat": float(lab[j]), "lon": float(lob[i])}
        j, i = np.unravel_index(np.nanargmax(np.where(ok, vb, -np.inf)), vb.shape)
        st["argmax"] = {"lat": float(lab[j]), "lon": float(lob[i])}
    return st


def thin(lab, lob, vb, k: int):
    """k 格子おきに取り出す（領域の北西の角から数える。格子点そのものの値で、平均ではない）。"""
    if k < 1:
        raise ValueError("間引き幅は1以上の整数")
    return lab[::k], lob[::k], vb[::k, ::k]


def table_step(n_lat: int, n_lon: int, step=None) -> int:
    """数値表・CSV に使う間引き幅。step が None なら、表の上限(MAX_AREA_JSON_CELLS)に収まる最小の幅を自動で選ぶ。"""
    if step is None:
        return ap.thin_step(n_lat, n_lon, MAX_AREA_JSON_CELLS)
    if int(step) < 1:
        raise ValueError("間引き幅は1以上の整数")
    return int(step)


def to_json_values(vb):
    """NaN を None にした二重リスト（JSONに載せる用）。"""
    return [[(float(v) if np.isfinite(v) else None) for v in row] for row in vb]


# ---------------------------------------------------------------- CSV
def _fmt(v) -> str:
    return "" if not np.isfinite(v) else f"{v:.7g}"


def to_csv(lab, lob, vb, fmt: str = "long", meta: dict | None = None) -> str:
    """CSV 文字列を作る。

    long  : 列 lat,lon,value（1格子点が1行。北→南・西→東）。他のツールで読みやすい。
    matrix: 1行目に経度、1列目に緯度の行列（画面の表と同じ並び）。
    meta を渡すと先頭に「# キー: 値」の行を付ける（読み込み側で comment="#" を指定する）。
    欠損は空欄。
    """
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    for k, v in (meta or {}).items():
        buf.write(f"# {k}: {v}\n")
    if fmt == "long":
        w.writerow(["lat", "lon", "value"])
        for j, y in enumerate(lab):
            for i, x in enumerate(lob):
                w.writerow([f"{y:.5f}", f"{x:.5f}", _fmt(vb[j, i])])
    elif fmt == "matrix":
        w.writerow(["lat\\lon"] + [f"{x:.5f}" for x in lob])
        for j, y in enumerate(lab):
            w.writerow([f"{y:.5f}"] + [_fmt(vb[j, i]) for i in range(len(lob))])
    else:
        raise ValueError("形式は long か matrix")
    return buf.getvalue()


# ---------------------------------------------------------------- 画像
def setup_matplotlib():
    import matplotlib
    matplotlib.use("Agg", force=True)
    from matplotlib import font_manager as fm
    import matplotlib.pyplot as plt
    for f in ["Hiragino Sans", "Hiragino Maru Gothic Pro", "AppleGothic", "Arial Unicode MS"]:
        if any(f == x.name for x in fm.fontManager.ttflist):
            plt.rcParams["font.family"] = f
            break
    plt.rcParams["axes.unicode_minus"] = False


def render_png(fld: dict, box, title: str, cmap: str = "turbo", step=None, footer: str | None = None) -> bytes:
    """領域の分布図（左）と格子点値（右。色は全格子、数値は多ければ間引いて）を並べた PNG。

    step: 数値を書く間引き幅。None なら、画面の数値表と同じ幅（その格子数が MAX_IMAGE_LABELS 以下の場合）か、
    多すぎるときは MAX_IMAGE_LABELS 以下になる幅を自動で選ぶ。
    """
    setup_matplotlib()
    import matplotlib.pyplot as plt

    region = {"box": box, "zoom": box}
    unit = fld["unit"]
    vmax_abs = np.nanmax(np.abs(region_arrays(fld, box)[2]))
    fmt = "{:.0f}" if vmax_abs >= 1000 else ("{:.1f}" if vmax_abs >= 10 else "{:.2f}")
    lab, lob, _ = region_arrays(fld, box)
    k = table_step(len(lab), len(lob), step)
    if -(-len(lab) // k) * -(-len(lob) // k) > MAX_IMAGE_LABELS:
        k = ap.thin_step(len(lab), len(lob), MAX_IMAGE_LABELS)
    fig = plt.figure(figsize=(14, 6))
    try:
        ap.plot_distribution(fld["la"], fld["lo"], fld["vals"], region, title, f"{fld['short']} [{unit}]" if unit else fld["short"],
                             cmap=cmap, fmt=fmt, fig=fig, label_step=k)
        if footer:                                          # 出典・ライセンス（公開データでは必須）
            import textwrap
            fig.subplots_adjust(bottom=0.17)
            fig.text(0.5, 0.01, textwrap.fill(footer, 120), ha="center", va="bottom", fontsize=8, color="#333")
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=100)
    finally:
        plt.close(fig)
    return buf.getvalue()


# ---------------------------------------------------------------- 位置の確認
def placement(path, vt: str, box) -> dict:
    """ファイル版: 推定地形（PRMSL・PRES）と外部の陸地の相関で、領域の位置が正しいかを確かめる（地上要素のファイルのみ）。"""
    cat = element_catalog(path)
    if not any(e["key"] == "d:zest" and vt in e["vts"] for e in cat["elements"]):
        return {"available": False, "message": "このファイル・時刻では推定地形高度（TMP・PRES・PRMSL）が作れないため、位置の確認はできません。"}
    return placement_from_field(get_field(path, "d:zest", vt), box)


def placement_from_field(zest_fld: dict, box) -> dict:
    """推定地形の格子値（d:zest）から、領域の位置が外部の陸地とそろっているかを確かめる。

    領域が小さいと相関が計算できないので、縦横が MIN_PLACEMENT_CELLS 格子になるよう、中心をそのままに広げる。
    """
    fld = extend_for_box(zest_fld, box)
    la, lo = fld["la"], fld["lo"]
    dlat, dlon = _spacing(la), _spacing(lo)
    w, e, s, n = box
    need_w, need_h = MIN_PLACEMENT_CELLS * dlon, MIN_PLACEMENT_CELLS * dlat
    expanded = False
    if e - w < need_w:
        c = (w + e) / 2; w, e = c - need_w / 2, c + need_w / 2; expanded = True
    if n - s < need_h:
        c = (s + n) / 2; s, n = c - need_h / 2, c + need_h / 2; expanded = True
    used = tuple(round(x, 4) for x in (w, e, s, n))
    r = ap.placement_check(la, lo, fld["vals"], used)
    if r["peak"] is None:
        return {"available": True, "ok": None, "box_used": used, "expanded": expanded,
                "message": "この範囲は全域が海（または地形が一定）で、位置のずれを調べられません。陸地を含む範囲にしてください。"}
    return {"available": True, "ok": bool(r["ok"]), "box_used": used, "expanded": expanded,
            "peak": [int(r["peak"][0]), int(r["peak"][1])], "r0": float(r["r0"]), "r_far": float(r["r_far"]),
            "r_flip": float(r["r_flip"]), "land_frac": float(r["land_frac"]),
            "message": ("位置は外部の陸地とそろっています（最大のずれは1格子以内）。" if r["ok"] else
                        "位置がずれているか、この範囲では判定できません。海岸線との重なりを画像で確かめてください。")}
