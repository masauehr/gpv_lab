"""確認演習: 緯度経度の指定で『正しい格子点の値』を取れているかを確かめる。

各演習は dict を返す: {"no", "title", "aim", "ok"(True/False/None=実施不可), "detail", "table"(任意)}
3通りの取り方（計算・wgrib2・pygrib argmin）を突き合わせて、割れるところと理由を見る。
  E1 格子点上の点      E2 格子の中間(タイ)     E3 経度の表記(西経・0〜360)
  E4 領域外            E5 NetCDFとの緯度の向き  E6 ランダムな点の一括照合
  E7 最近傍と双一次の差  E8 全球の1.0°格子（任意）
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from .nc import grib_to_netcdf
from .pgutil import close_grib
from .point import (RTOL, ATOL, distance_km, find_messages, grid_axes, nc_series, nearest_index,
                    series, value_argmin, value_formula, values_close, wgrib2_point)

VAR, LEVEL = "TMP", "1.5 m above ground"      # 演習に使う要素（MSM地上の気温）


def _open(path, var=VAR, level=LEVEL):
    """(pygrib, メッセージ, wgrib2のラベル, 軸) を返す。解析値(先頭)のメッセージを使う。"""
    import pygrib

    row = find_messages(path, var, level).iloc[0]
    g = pygrib.open(str(path))
    m = g.message(int(row["n"]))
    return g, m, row["msg"], grid_axes(m)


def _three(path, m, label, axes, q):
    """点 q で3方式の (値, 格子点) を取る。"""
    vf, sel = value_formula(m, q, axes)
    w = wgrib2_point(path, label, q)
    va, cell_a = value_argmin(m, q)
    return vf, sel, w, va, cell_a


def e1_on_grid(path) -> dict:
    g, m, lab, (la, lo) = _open(path)
    j0, i0 = la.size // 3, lo.size // 3        # 中央は上下反転しても同じ添字になるので、中央を避ける
    q = (float(lo[i0]), float(la[j0]))
    vf, sel, w, va, cell_a = _three(path, m, lab, (la, lo), q)
    raw = float(np.ma.filled(m.values[j0, i0], np.nan))
    km = distance_km(q[0], q[1], sel["lon_g"], sel["lat_g"])
    ok = (sel["j"], sel["i"]) == (j0, i0) and km < 1e-6 and values_close(vf, raw) \
        and values_close(w["val"], raw) and values_close(va, raw) and not (sel["tie_lat"] or sel["tie_lon"])
    close_grib(g)
    t = pd.DataFrame([{"方法": "計算", "lon": sel["lon_g"], "lat": sel["lat_g"], "値": vf},
                      {"方法": "wgrib2", "lon": w["lon_g"], "lat": w["lat_g"], "値": w["val"]},
                      {"方法": "pygrib argmin", "lon": cell_a[0], "lat": cell_a[1], "値": va}])
    return {"no": "E1", "title": "格子点そのものを指定する", "ok": bool(ok), "table": t,
            "aim": "格子点の緯度経度をそのまま指定したら、同じ格子点・同じ値が3方式で得られる（距離0）",
            "detail": f"指定=({q[0]:.4f}E, {q[1]:.4f}N)、添字 (j,i)=({j0},{i0})、選ばれた点との距離 {km:.3f} km"}


def e2_tie(path) -> dict:
    g, m, lab, (la, lo) = _open(path)
    j0, i0 = la.size // 2, lo.size // 2
    q = (float((lo[i0] + lo[i0 + 1]) / 2), float(la[j0]))          # 経度の中間（格子間隔 1/16 度は2進で正確）
    vf, sel, w, va, cell_a = _three(path, m, lab, (la, lo), q)
    v0, v1 = float(np.ma.filled(m.values[j0, i0], np.nan)), float(np.ma.filled(m.values[j0, i0 + 1], np.nan))
    ok = sel["tie_lon"] and sorted(sel["cand_i"]) == [i0, i0 + 1] \
        and (values_close(w["val"], v0) or values_close(w["val"], v1)) \
        and (values_close(va, v0) or values_close(va, v1))
    close_grib(g)
    side = lambda x: "西側" if abs(x - lo[i0]) < 1e-6 else "東側"
    t = pd.DataFrame([{"方法": "計算(添字の小さい方)", "lon": sel["lon_g"], "値": vf, "側": side(sel["lon_g"])},
                      {"方法": "wgrib2", "lon": w["lon_g"], "値": w["val"], "側": side(w["lon_g"])},
                      {"方法": "pygrib argmin", "lon": cell_a[0], "値": va, "側": side(cell_a[0])}])
    return {"no": "E2", "title": "格子と格子のちょうど中間を指定する（タイ）", "ok": bool(ok), "table": t,
            "aim": "最寄りが2点になる。どちらを選んでも『正しい』が、手法によって選ぶ側が違い、値も違う。タイは検知して記録する",
            "detail": f"指定=({q[0]:.5f}E, {q[1]:.4f}N)、候補の値 西={v0:.3f} / 東={v1:.3f}。"
                      f"3方式の値がどちらかの候補に入っていれば合格（一致するとは限らない）"}


def e3_lon_notation(path) -> dict:
    g, m, lab, ax = _open(path)
    base = (139.5, 36.0)
    rows, ok = [], True
    ref = None
    for name, lon in [("139.5（東経）", 139.5), ("-220.5（西経表記）", -220.5), ("499.5（+360）", 499.5)]:
        vf, sel, w, va, _ = _three(path, m, lab, ax, (lon, base[1]))
        rows.append({"指定経度": name, "計算の格子": f"({sel['lon_g']}, {sel['lat_g']:.2f})", "計算": vf,
                     "wgrib2": w["val"], "格子(wgrib2)": f"({w['lon_g']}, {w['lat_g']:.2f})"})
        ref = ref or (sel["j"], sel["i"], vf)
        ok &= (sel["j"], sel["i"]) == ref[:2] and values_close(vf, ref[2]) and values_close(w["val"], ref[2])
    close_grib(g)
    return {"no": "E3", "title": "経度の書き方を変える（西経・+360）", "ok": bool(ok), "table": pd.DataFrame(rows),
            "aim": "139.5°E は -220.5 や 499.5 と同じ地点。表記が違っても同じ格子点・同じ値になること",
            "detail": "経度の表記は 0〜360 と -180〜180 が混在する。取り込み時に格子の表記へそろえる"}


def e4_out_of_domain(path) -> dict:
    g, m, lab, ax = _open(path)
    rows, ok = [], True
    for name, q in [("経度が西に外れる(0E,0N)", (0.0, 0.0)), ("緯度が北に外れる(135E,60N)", (135.0, 60.0))]:
        vf, sel, w, va, cell_a = _three(path, m, lab, ax, q)
        rows.append({"指定": name, "計算の領域内判定": sel["in_domain"], "計算の値": vf,
                     "wgrib2": "欠損(領域外)" if w["undefined"] else w["val"],
                     "argmin の値": round(va, 3), "argmin が選んだ点": f"({cell_a[0]:.2f}E, {cell_a[1]:.2f}N)"})
        ok &= (not sel["in_domain"]) and np.isnan(vf) and w["undefined"] and np.isfinite(va)
    close_grib(g)
    return {"no": "E4", "title": "領域外の点を指定する", "ok": bool(ok), "table": pd.DataFrame(rows),
            "aim": "領域外は欠損として検知できること。素朴な argmin は端の格子点の値を黙って返す（誤りに気づけない）",
            "detail": "計算（in_domain）と wgrib2（欠損）は領域外を検知する。pygrib の argmin だけは値を返すので、"
                      "距離（格子間隔の半分以内か）を必ず確認する"}


def e5_netcdf_orientation(path) -> dict:
    g, m, lab, (la, lo) = _open(path)
    q = (139.53, 36.02)
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "tmp.nc"
        grib_to_netcdf(path, out, f":{VAR}:{LEVEL}:")
        import xarray as xr
        with xr.open_dataset(out) as ds:
            nclat = ds["latitude"].values
            nclon = ds["longitude"].values
        name = "TMP_1D5maboveground"
        ncs = nc_series(out, name, q)
    gs = series(path, VAR, LEVEL, q)
    g_j = nearest_index(la, lo, *q)["j"]
    n_j = ncs.attrs["j"]
    merged = gs.merge(ncs, on="time", how="inner")
    same_vals = len(merged) == len(gs) and bool(np.all([values_close(a, b) for a, b in zip(merged["val_formula"], merged["val"])]))
    flipped = bool(nclat[0] < nclat[-1]) and bool(la[0] > la[-1])
    mirror = (g_j + n_j) == la.size - 1
    wrong_lat = float(nclat[g_j])                      # GRIB2 の j をそのまま NetCDF に使った場合の緯度
    wrong = not np.isclose(wrong_lat, ncs.attrs["lat_g"])
    half_lat = abs(la[1] - la[0]) / 2 + 1e-9
    near = abs(float(la[g_j]) - q[1]) <= half_lat and abs(float(nclat[n_j]) - q[1]) <= half_lat   # 選んだ緯度が指定に近い
    close_grib(g)
    t = pd.DataFrame([{"": "GRIB2", "緯度の並び": f"{la[0]:.2f} → {la[-1]:.2f}（北→南）", "選ばれた添字 j": g_j, "選ばれた緯度": round(float(la[g_j]), 4)},
                      {"": "NetCDF", "緯度の並び": f"{nclat[0]:.2f} → {nclat[-1]:.2f}（南→北）", "選ばれた添字 j": n_j, "選ばれた緯度": round(float(nclat[n_j]), 4)},
                      {"": "NetCDFにGRIB2の j を流用", "緯度の並び": "-", "選ばれた添字 j": g_j, "選ばれた緯度": round(wrong_lat, 4)}])
    return {"no": "E5", "title": "GRIB2とNetCDFで緯度の並びが逆", "ok": bool(same_vals and flipped and mirror and wrong and near), "table": t,
            "aim": "添字ではなく座標で格子点を選べば、GRIB2とNetCDFで同じ値になる。添字を流用すると緯度が違う点を読む",
            "detail": f"16時刻の値が一致={same_vals}、j の対応 j_grib + j_nc = {g_j}+{n_j} = {g_j + n_j}（= Nj-1 = {la.size - 1}）。"
                      f"流用すると緯度 {wrong_lat:.2f}N を読む（指定は {q[1]}N）"}


def e6_random_points(path, n: int = 10, seed: int = 0) -> dict:
    g, m, lab, (la, lo) = _open(path)
    rng = np.random.default_rng(seed)
    rows, ok = [], True
    while len(rows) < n:
        q = (float(rng.uniform(lo.min(), lo.max())), float(rng.uniform(la.min(), la.max())))
        vf, sel, w, va, cell_a = _three(path, m, lab, (la, lo), q)
        if sel["tie_lat"] or sel["tie_lon"]:
            continue                                    # タイは E2 で扱う
        half = (abs(q[1] - sel["lat_g"]) <= sel["dlat"] / 2 + 1e-9) and (abs(q[0] - sel["lon_g"]) <= sel["dlon"] / 2 + 1e-9)
        same_cell = abs(w["lon_g"] - sel["lon_g"]) < 1e-4 and abs(w["lat_g"] - sel["lat_g"]) < 1e-4
        row_ok = half and same_cell and values_close(vf, w["val"]) and values_close(vf, va)
        ok &= row_ok
        rows.append({"指定": f"({q[0]:.4f}, {q[1]:.4f})", "選ばれた格子": f"({sel['lon_g']:.4f}, {sel['lat_g']:.2f})",
                     "距離km": round(distance_km(q[0], q[1], sel["lon_g"], sel["lat_g"]), 2),
                     "半格子以内": half, "wgrib2と同じ格子": same_cell, "値一致": values_close(vf, w["val"]) and values_close(vf, va), "判定": "✅" if row_ok else "❌"})
    close_grib(g)
    return {"no": "E6", "title": f"ランダムな{n}点を一括照合", "ok": bool(ok), "table": pd.DataFrame(rows),
            "aim": "領域内の任意の点で、計算・wgrib2・pygrib が同じ格子点・同じ値を返し、指定点との差が半格子以内に収まる",
            "detail": f"乱数の種={seed}（再現できる）。タイになった点は除いて抽選"}


def e7_nearest_vs_bilinear(path) -> dict:
    g, m, lab, (la, lo) = _open(path)
    q = (139.53, 36.02)
    vf, sel, *_ = _three(path, m, lab, (la, lo), q)
    jn = int(np.searchsorted(-la, -q[1], side="right") - 1)        # la は北→南（降順）なので符号を反転して探す
    jn = min(max(jn, 0), la.size - 2)
    ii = int(np.searchsorted(lo, q[0], side="right") - 1)
    ii = min(max(ii, 0), lo.size - 2)
    v = lambda j, i: float(np.ma.filled(m.values[j, i], np.nan))
    ty = (la[jn] - q[1]) / (la[jn] - la[jn + 1])                    # 北の行からの割合
    tx = (q[0] - lo[ii]) / (lo[ii + 1] - lo[ii])
    cells = [v(jn, ii), v(jn, ii + 1), v(jn + 1, ii), v(jn + 1, ii + 1)]
    bil = (cells[0] * (1 - tx) + cells[1] * tx) * (1 - ty) + (cells[2] * (1 - tx) + cells[3] * tx) * ty
    close_grib(g)
    ok = any(values_close(vf, c) for c in cells) and min(cells) - 1e-6 <= bil <= max(cells) + 1e-6
    t = pd.DataFrame([{"方法": "最近傍（本ツール）", "値": round(vf, 3)}, {"方法": "双一次補間（4点）", "値": round(bil, 3)},
                      {"方法": "差", "値": round(vf - bil, 3)}])
    return {"no": "E7", "title": "最近傍と双一次補間の違い", "ok": bool(ok), "table": t,
            "aim": "最近傍は『周りの4点のうち1点の値』そのもの。補間値は4点の範囲内。どちらを使うかで差が出る",
            "detail": f"4点の値 {[round(c, 2) for c in cells]}。この演習は『最近傍が補間ではない』ことの確認で、"
                      f"どちらが良いかは用途で決める（差の大きさは地形・要素で変わる）"}


def e8_global_two_grids(global_path) -> dict:
    """全球GSM（0.5°と1.0°の格子が混在）で、同じ緯度経度でも選ばれる格子点が要素で変わることを見る。"""
    if not global_path or not Path(global_path).exists():
        return {"no": "E8", "title": "全球の1.0°格子（任意）", "ok": None, "detail": "全球ファイルが無いので未実施",
                "aim": "同じファイルでも要素により格子が違うと、選ばれる格子点が変わる"}
    q = (139.5, 36.0)
    rows, res = [], {}
    for level in ["500 mb", "70 mb"]:
        g, m, lab, ax = _open(global_path, "TMP", level)
        vf, sel, w, va, cell_a = _three(global_path, m, lab, ax, q)
        res[level] = (sel, w, vf)
        rows.append({"要素": f"TMP {level}", "格子間隔(度)": f"{sel['dlat']}×{sel['dlon']}", "タイ": sel["tie_lon"] or sel["tie_lat"],
                     "計算の格子": f"({sel['lon_g']}, {sel['lat_g']})", "wgrib2の格子": f"({w['lon_g']}, {w['lat_g']})",
                     "pygrib argminの格子": f"({cell_a[0]}, {cell_a[1]})"})
        close_grib(g)
    s5, s7 = res["500 mb"][0], res["70 mb"][0]
    ok = s5["dlon"] == 0.5 and s7["dlon"] == 1.0 and (not (s5["tie_lon"] or s5["tie_lat"])) and (s7["tie_lon"] or s7["tie_lat"])
    return {"no": "E8", "title": "全球: 同じ点でも要素で格子が違う（0.5°と1.0°）", "ok": bool(ok), "table": pd.DataFrame(rows),
            "aim": "139.5°E は 0.5°格子では格子点上、1.0°格子では139°Eと140°Eの中間（タイ）になる",
            "detail": "全球GSMは10〜70 hPa が1.0°格子。同じ緯度経度でも、要素によって『格子点上』になったり『タイ』になったりする"}


def run_all(path, global_path=None) -> list[dict]:
    """全演習を実行して結果のリストを返す。"""
    return [e1_on_grid(path), e2_tie(path), e3_lon_notation(path), e4_out_of_domain(path),
            e5_netcdf_orientation(path), e6_random_points(path), e7_nearest_vs_bilinear(path),
            e8_global_two_grids(global_path)]


def summary(results: list[dict]) -> pd.DataFrame:
    mark = {True: "✅", False: "❌", None: "－(未実施)"}
    return pd.DataFrame([{"No": r["no"], "演習": r["title"], "判定": mark[r["ok"]]} for r in results])
