"""pygrib と wgrib2 の読み比べ。"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .pg import pygrib_inventory
from .wg2 import wgrib2_inventory

# wgrib2 の -lon は有効数字6桁で表示するので、値の比較は相対 5e-5 までを一致とみなす
RTOL = 5e-5
ATOL = 1e-6


_INTERVAL = re.compile(r"(\d+)-(\d+) (hour|min|day)")


def classify_vt(step: str, wg_vt: str, pg_vt: str) -> str:
    """時刻の突き合わせ結果を分類する（純関数。テスト対象）。

    "一致" / "区間表記の違い" / "不一致"。
    積算・平均など区間をもつ要素（例 "0-1 hour acc fcst"、GSMの日積算 "0-1 day acc fcst"）は、wgrib2 の vt が区間の終わり、
    pygrib の validDate が区間の始まりになる。差が区間の長さに等しいときだけ「区間表記の違い」とする。
    """
    if wg_vt == pg_vt:
        return "一致"
    m = _INTERVAL.search(step or "")
    if m:
        unit = {"min": "minutes", "hour": "hours", "day": "days"}[m.group(3)]
        length = int(m.group(2)) - int(m.group(1))
        a = pd.to_datetime(wg_vt, format="%Y%m%d%H")
        b = pd.to_datetime(pg_vt, format="%Y%m%d%H")
        if a - b == pd.Timedelta(**{unit: length}):
            return "区間表記の違い"
    return "不一致"


def _dist2(q, lon, lat):
    """問い合わせ点 q=(経度,緯度) と格子点との距離の2乗（経度は周期360で最短側）。"""
    dlon = ((lon - q[0] + 180.0) % 360.0) - 180.0
    return dlon * dlon + (lat - q[1]) ** 2


def classify_grid(q, wg_lonlat, pg_lonlat, tol: float = 1e-4) -> str:
    """両手法が選んだ最寄り格子点の関係を分類する（純関数。テスト対象）。

    "一致" / "タイ" / "不一致"。
    問い合わせ点が格子点の中間にあると最寄りが2点になり（タイ）、wgrib2 と pygrib で
    選ぶ側が違うことがある。両方の距離が等しいときだけ「タイ」とし、それ以外は不一致。
    """
    d = _dist2(q, wg_lonlat[0], wg_lonlat[1])
    e = _dist2(q, pg_lonlat[0], pg_lonlat[1])
    same_pt = abs(((wg_lonlat[0] - pg_lonlat[0] + 180.0) % 360.0) - 180.0) < tol and abs(wg_lonlat[1] - pg_lonlat[1]) < tol
    if same_pt:
        return "一致"
    return "タイ" if abs(d - e) < 1e-6 else "不一致"


def compare_grib2(path, lonlat: tuple[float, float]) -> tuple[pd.DataFrame, dict]:
    """同じGRIB2を両手法で読み、メッセージ順に突き合わせる。

    戻り値: (突き合わせ表, 要約dict)
    表の列: msg(wgrib2の副番号) / n(pygribの通し番号) / wg_var / pg_shortName / level表記 /
            wg_vt / pg_vt / vt_kind / vt_ok / wg_val / pg_val / val_ok / pg_grid / grid_kind / grid_ok
    要約: メッセージ数・時刻一致数・値一致数・不一致の一覧。
    メッセージ数が違うときは先頭から短い方に合わせて比べ、数の違いを要約に残す。
    """
    wg = wgrib2_inventory(path, lonlat)
    pg = pygrib_inventory(path, lonlat)
    k = min(len(wg), len(pg))
    a, b = wg.iloc[:k].reset_index(drop=True), pg.iloc[:k].reset_index(drop=True)
    t = pd.DataFrame({
        "msg": a["msg"], "n": b["n"],
        "wg_var": a["var"], "pg_shortName": b["shortName"], "pg_name": b["name"],
        "wg_level": a["level"], "pg_level": b["typeOfLevel"] + ":" + b["level"].astype(str),
        "wg_step": a["step"], "wg_vt": a["vt"], "pg_vt": b["vt"],
        "wg_val": a["val"], "pg_val": b["val"], "pg_units": b["units"],
    })
    t["vt_kind"] = [classify_vt(st, w, p) for st, w, p in zip(t["wg_step"], t["wg_vt"], t["pg_vt"])]
    t["vt_ok"] = t["vt_kind"] != "不一致"   # 区間表記の違いは想定内として扱い、件数は別に数える
    both_nan = t["wg_val"].isna() & t["pg_val"].isna()
    # wgrib2 は欠損を 9.999e+20 で表示する。これも欠損として扱う
    wv = t["wg_val"].where(t["wg_val"].abs() < 1e19)
    pv = t["pg_val"]
    t["val_ok"] = both_nan | (wv.isna() & pv.isna()) | np.isclose(wv, pv, rtol=RTOL, atol=ATOL)
    t["pg_grid"] = b["Ni"].astype(str) + "x" + b["Nj"].astype(str)
    t["grid_kind"] = [classify_grid(lonlat, (wl, wa), (pl, pa)) for wl, wa, pl, pa in zip(a["lon"], a["lat"], b["lon"], b["lat"])]
    t["grid_ok"] = t["grid_kind"] != "不一致"
    # タイの行は、両手法が別の点を選んでいるので値が違って当然。wgrib2 が選んだ点そのものを
    # pygrib で読み直して、値を比べる（点を揃えた上での突き合わせ）。
    tie = t["grid_kind"] == "タイ"
    if tie.any():
        for (lo, la), idx in a[tie].groupby(["lon", "lat"]).groups.items():
            pg2 = pygrib_inventory(path, (lo, la))
            v2 = pg2.loc[list(idx), "val"]
            t.loc[list(idx), "pg_val"] = v2.values
            t.loc[list(idx), "val_ok"] = np.isclose(wv.loc[list(idx)], v2.values, rtol=RTOL, atol=ATOL)
    summary = {
        "wgrib2_messages": len(wg), "pygrib_messages": len(pg),
        "count_match": len(wg) == len(pg),
        "compared": k,
        "vt_exact": int((t["vt_kind"] == "一致").sum()),
        "vt_interval_diff": int((t["vt_kind"] == "区間表記の違い").sum()),
        "vt_mismatch": int((t["vt_kind"] == "不一致").sum()),
        "val_match": int(t["val_ok"].sum()),
        "grid_exact": int((t["grid_kind"] == "一致").sum()),
        "grid_tie": int((t["grid_kind"] == "タイ").sum()),
        "grid_mismatch": int((t["grid_kind"] == "不一致").sum()),
        "grids": t["pg_grid"].value_counts().to_dict(),
        "mismatch": t.loc[~(t["vt_ok"] & t["val_ok"] & t["grid_ok"]), ["msg", "wg_var", "pg_shortName", "wg_step", "wg_vt", "pg_vt", "wg_val", "pg_val"]],
    }
    return t, summary
