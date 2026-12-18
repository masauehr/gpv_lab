"""領域の分布図と、格子点値（色＋数値）を並べて描く。位置が正しいかを外部の参照（陸地・地形）で確かめる。

使い方の流れ:
  1. field_at で要素を読む（領域を切り出さず全域を読み、描画時に領域で切る）
  2. plot_distribution で「分布図｜格子点値(色+数値)」を並べる
  3. placement_check で、外部の陸地（Natural Earth）と位置が合っているか（ずれの探索）を見る
  4. plot_misplaced で、誤った取り方（緯度反転・経度ずれ）だとどう見えるかを並べる
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .pgutil import close_grib
from .point import find_messages, grid_axes

REGIONS = {
    # box=(経度西, 経度東, 緯度南, 緯度北)  分布図の範囲 / zoom= 格子点値(色+数値)を出す範囲
    "沖縄本島": {"box": (127.3, 128.6, 25.9, 27.1), "zoom": (127.55, 128.15, 26.05, 26.65)},
    "関東〜中部山岳": {"box": (137.0, 140.5, 34.6, 37.2), "zoom": (138.4, 139.15, 35.15, 35.75)},
}


def field_at(path, var: str, level: str, vt: str, allow_interval: bool = False):
    """有効時刻 vt（'YYYYMMDDHH'）の要素を読む。戻り値: (緯度配列, 経度配列, 値[Nj,Ni], 行情報)。

    既定では積算・平均のメッセージ（acc/ave）は除く（pygrib と wgrib2 で時刻の基準が違うため）。
    allow_interval=True なら含める。この場合 vt は wgrib2 の有効時刻＝区間の終わりで、
    同じ時刻に瞬間値があればそちらを優先する。値の並びはファイルのまま（GRIB2 は北→南）。
    """
    import pygrib

    rows = find_messages(path, var, level)
    rows = rows[rows["vt"] == vt]
    interval = rows["step"].str.contains("acc|ave|min|max")
    rows = rows[~interval] if (not allow_interval or (~interval).any()) else rows
    if rows.empty:
        raise ValueError(f"{var}/{level} の有効時刻 {vt} が見つからない")
    r = rows.iloc[0]
    g = pygrib.open(str(path))
    m = g.message(int(r["n"]))
    la, lo = grid_axes(m)
    vals = np.ma.filled(np.ma.asarray(m.values, dtype="float64"), np.nan)
    close_grib(g)
    return la, lo, vals, r


def crop(la, lo, vals, box):
    """box=(経度西, 経度東, 緯度南, 緯度北) の範囲を切り出す。向きはファイルのまま。"""
    lon0, lon1, lat0, lat1 = box
    j = np.where((la >= lat0 - 1e-9) & (la <= lat1 + 1e-9))[0]
    i = np.where((lo >= lon0 - 1e-9) & (lo <= lon1 + 1e-9))[0]
    return la[j], lo[i], vals[np.ix_(j, i)]


def _edges(x):
    """格子点の座標から、セルの境界（1つ多い配列）を作る。"""
    x = np.asarray(x, float)
    mid = (x[1:] + x[:-1]) / 2
    return np.concatenate([[x[0] - (mid[0] - x[0])], mid, [x[-1] + (x[-1] - mid[-1])]])


def land_fraction(la, lo, resolution: str = "10m", n: int = 5):
    """Natural Earth の陸地（外部の参照）に対する、各セルの陸の割合（0〜1）。形は [len(la), len(lo)]。

    格子の中心点だけで陸/海を判定すると、5 km 格子では海岸線の扱いの違いで1格子ずれて見える。
    セルを n×n の点に分けて陸にある割合を数え、モデルの『セル平均』的な性質に合わせる。
    """
    import cartopy.io.shapereader as shpreader
    import shapely
    from shapely.geometry import box as sbox
    from shapely.ops import unary_union

    dla, dlo = abs(float(la[1] - la[0])), abs(float(lo[1] - lo[0]))
    window = sbox(float(lo.min()) - 0.5, float(la.min()) - 0.5, float(lo.max()) + 0.5, float(la.max()) + 0.5)
    geoms = [g.intersection(window) for g in shpreader.Reader(
        shpreader.natural_earth(resolution=resolution, category="physical", name="land")).geometries() if g.intersects(window)]
    land = unary_union(geoms)
    offs = (np.arange(n) + 0.5) / n - 0.5
    acc = np.zeros((la.size, lo.size))
    for a_ in offs:
        for b_ in offs:
            LON, LAT = np.meshgrid(lo + b_ * dlo, la + a_ * dla)
            acc += np.asarray(shapely.contains_xy(land, LON, LAT))
    return acc / (n * n)


def terrain_indicator(z, sat: float = 50.0):
    """推定地形高度を『陸らしさ』（0〜1）に変換する。sat[m] 以上は 1 に飽和させる。

    連続値のままだと山の高さに相関が引きずられ、陸海の位置の確認に向かない。
    """
    return np.clip(z, 0.0, sat) / sat


def shift_scan(terrain, land, max_shift: int = 6) -> pd.DataFrame:
    """『陸らしさ』の指標を (dj, di) 格子だけずらしたとき、外部の陸の割合との相関がどう変わるかを調べる。

    正しく読めていれば相関は (0, 0) 付近で最大になる。dj は緯度方向（添字）、di は経度方向のずれ。
    戻り値: 行=dj、列=di の相関係数の表。縁の影響を避けるため max_shift 分は内側だけで比べる。
    """
    h, w = terrain.shape
    s = max_shift
    ref = land[s:h - s, s:w - s].astype(float).ravel()
    out = {}
    for dj in range(-s, s + 1):
        row = {}
        for di in range(-s, s + 1):
            t = terrain[s + dj:h - s + dj, s + di:w - s + di].ravel()
            row[di] = float(np.corrcoef(ref, np.clip(t, 0, None))[0, 1]) if np.std(t) > 0 and np.std(ref) > 0 else np.nan
        out[dj] = row
    return pd.DataFrame(out).T


def peak_of(df: pd.DataFrame) -> tuple[int, int, float]:
    """shift_scan の表から、相関が最大のずれ (dj, di) と値を返す。"""
    a = df.values
    k = np.unravel_index(int(np.nanargmax(a)), a.shape)
    return int(df.index[k[0]]), int(df.columns[k[1]]), float(a[k])


def placement_check(la, lo, z, box, sat: float = 50.0, max_shift: int = 6, far: int = 4) -> dict:
    """読んだ格子の位置が正しいかを、外部の陸地（Natural Earth）との相関で確かめる。

    比べるもの: モデル地形の推定（PRMSL と PRES から）が作る『陸らしさ』と、外部の陸の割合。
    合格の基準（すべて満たす）:
      1. 相関が最大になるずれが 縦・横とも ±1 格子以内（約5 km。海岸線の表現の差は許容）
      2. ずれなしの相関が、far 格子ずらしたときの平均より 0.2 以上大きい
      3. ずれなしの相関が、緯度を反転して読んだ場合より 0.2 以上大きい
    戻り値: scan(表)・peak(dj,di)・r0・r_far・r_flip・land_frac・ok
    """
    lab, lob, zc = crop(la, lo, z, box)
    lf = land_fraction(lab, lob)
    t = terrain_indicator(zc, sat)
    scan = shift_scan(t, lf, max_shift)
    if np.all(np.isnan(scan.values)):          # 指標が一定（全部海など）で相関が計算できない = 位置は確認できない
        return {"scan": scan, "peak": None, "r_peak": float("nan"), "r0": float("nan"), "r_far": float("nan"),
                "r_flip": float("nan"), "land_frac": float(lf.mean()), "ok": False}
    dj, di, rp = peak_of(scan)
    r0 = float(scan.loc[0, 0])
    r_far = float(np.nanmean([scan.loc[a, b] for a in (-far, far) for b in (-far, far)]))
    s = max_shift
    ref = lf[s:-s, s:-s].ravel()
    r_flip = float(np.corrcoef(ref, t[::-1, :][s:-s, s:-s].ravel())[0, 1])
    ok = abs(dj) <= 1 and abs(di) <= 1 and (r0 - r_far) >= 0.2 and (r0 - r_flip) >= 0.2
    return {"scan": scan, "peak": (dj, di), "r_peak": rp, "r0": r0, "r_far": r_far, "r_flip": r_flip,
            "land_frac": float(lf.mean()), "ok": bool(ok)}


def _coast(ax, res="10m"):
    import cartopy.feature as cfeature
    ax.coastlines(resolution=res, linewidth=0.9, color="k")


def thin_step(n_lat: int, n_lon: int, max_cells: int) -> int:
    """間引き幅 k（k 格子おき）。間引いた後の格子数 ceil(n_lat/k)×ceil(n_lon/k) が max_cells 以下になる最小の k。"""
    k = 1
    while -(-n_lat // k) * -(-n_lon // k) > max_cells:
        k += 1
    return k


def _half_spacing(x) -> float:
    d = np.abs(np.diff(x))
    return float(np.median(d)) / 2 if len(d) else 0.0


def data_extent(lab, lob, box):
    """指定領域とデータの範囲の重なり（セルの縁まで）。領域がデータより広い（全域など）ときは、データの範囲になる。"""
    dx, dy = _half_spacing(lob), _half_spacing(lab)
    return (max(box[0], float(lob.min()) - dx), min(box[1], float(lob.max()) + dx),
            max(box[2], float(lab.min()) - dy), min(box[3], float(lab.max()) + dy))


def _axes_proj(box):
    """領域の描画用の投影と、地図の範囲を設定する関数を返す。

    経度が 180 を超える／-180 を下回る領域（全球の 0〜360 や日付変更線をまたぐ領域）は、cartopy が 360 を 0 に畳み込んで
    幅ゼロになるので、領域の中心を中心経度にした投影で描く。データの座標は PlateCarree() のまま渡す。
    """
    import cartopy.crs as ccrs

    plain = ccrs.PlateCarree()
    if box[1] > 180 or box[0] < -180:
        cl = (box[0] + box[1]) / 2.0
        proj = ccrs.PlateCarree(central_longitude=cl)

        def set_extent(ax, x0, x1, y0, y1):
            # 全球のセル境界は中心から±180度をわずかに超える。超えると cartopy が畳み込んで幅がほぼ0になるので収める
            ax.set_extent([max(x0 - cl, -180.0), min(x1 - cl, 180.0), y0, y1], crs=proj)
        return proj, set_extent
    return plain, lambda ax, x0, x1, y0, y1: ax.set_extent([x0, x1, y0, y1], crs=plain)


def plot_distribution(la, lo, vals, region: dict, title: str, label: str, cmap="turbo", fmt="{:.1f}", levels=None, fig=None,
                      annotate=None, label_step=None):
    """左: 連続的な分布図（等値線塗り）、右: 格子点値（セルの色＋数値）。どちらも海岸線を重ねる。

    region の box が左の範囲、zoom が右の範囲（セル数が多すぎると数値が読めないので小さく取る）。
    左の図には右の範囲を四角で示す（box と zoom が同じなら示さない）。
    annotate: 右の図に数値を書くか。None なら書く。False なら書かない。
    label_step: 数値を k 格子おきに書く（間引き。色は全格子を塗る。数値は格子点そのものの値で平均ではない）。
        None なら、格子が 300 個以下は全部、多ければ 300 個以下になる幅で自動に間引く。
    """
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt

    lab, lob, vb = crop(la, lo, vals, region["box"])
    laz, loz, vz = crop(la, lo, vals, region["zoom"])
    vmin, vmax = np.nanmin(vb), np.nanmax(vb)
    fig = fig or plt.figure(figsize=(14, 6))
    proj = ccrs.PlateCarree()                       # データの座標系
    eff = data_extent(lab, lob, region["box"])      # 指定領域がデータより広くても、地図はデータのある範囲に合わせる
    axproj, set_ext = _axes_proj(eff)

    ax1 = fig.add_subplot(1, 2, 1, projection=axproj)
    set_ext(ax1, *eff)
    cs = ax1.contourf(lob, lab, vb, levels=levels or 20, cmap=cmap, vmin=vmin, vmax=vmax, transform=proj)
    _coast(ax1)
    z = region["zoom"]
    if tuple(z) != tuple(region["box"]):
        ax1.plot([z[0], z[1], z[1], z[0], z[0]], [z[2], z[2], z[3], z[3], z[2]], "k-", lw=2, transform=proj)
        ax1.text(z[0], z[3], " 右の範囲", transform=proj, va="bottom", fontsize=9, weight="bold")
    gl = ax1.gridlines(draw_labels=True, linewidth=0.3); gl.top_labels = False; gl.right_labels = False
    fig.colorbar(cs, ax=ax1, shrink=0.8, label=label, pad=0.03)
    ax1.set_title("分布図（等値線塗り）")

    ax2 = fig.add_subplot(1, 2, 2, projection=axproj)
    ex, ey = _edges(loz), _edges(laz)
    set_ext(ax2, ex.min(), ex.max(), ey.min(), ey.max())     # 端のセルが半分切れないようセル境界に合わせる
    ax2.pcolormesh(_edges(loz), _edges(laz), vz, cmap=cmap, vmin=vmin, vmax=vmax, shading="flat", transform=proj)
    if annotate is None:
        annotate = True
    k = label_step or (1 if len(laz) * len(loz) <= 300 else thin_step(len(laz), len(loz), 300))
    ncell = max(len(range(0, len(laz), k)), len(range(0, len(loz), k)))      # 数値を書く格子の縦横の多い方
    fs = max(5, min(9, 130 // ncell))
    rng = vmax - vmin if vmax > vmin else 1.0
    for a in (range(0, len(laz), k) if annotate else []):
        y = laz[a]
        for b in range(0, len(loz), k):
            x = loz[b]
            v = vz[a, b]
            if not np.isfinite(v):
                continue
            ax2.text(x, y, fmt.format(v), ha="center", va="center", fontsize=fs, transform=proj,
                     color="white" if (cmap in ("turbo", "viridis", "terrain") and (v - vmin) / rng < 0.25) else "black")
    _coast(ax2)
    gl2 = ax2.gridlines(draw_labels=True, linewidth=0.2); gl2.top_labels = False; gl2.right_labels = False
    set_ext(ax2, ex.min(), ex.max(), ey.min(), ey.max())      # 描画後に範囲が変わることがある（全球など）ので、もう一度設定する
    ax2.set_title(f"格子点の値（{('色＋数値' + (f'。数値は{k}格子おき' if k > 1 else '')) if annotate else '色のみ'}）  {len(laz)}×{len(loz)} 格子")
    fig.suptitle(title, fontsize=13)
    fig.tight_layout()
    return fig


def plot_misplaced(la, lo, terrain, box, dj_flip=True, shift=(0, 4), fig=None):
    """推定地形を、正しい読み方と誤った読み方（緯度反転・経度ずれ）で海岸線と重ねて並べる。

    正しければ陸域の高まりが海岸線の内側に重なり、誤ると海上や別の場所に出る。
    """
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt

    proj = ccrs.PlateCarree()
    cases = [("正しい読み方", la, lo, terrain),
             ("緯度を反転して読んだ場合", la[::-1], lo, terrain)]
    dj, di = shift
    sh = np.roll(np.roll(terrain, dj, axis=0), di, axis=1)
    cases.append((f"経度方向に{di}格子ずれた場合", la, lo, sh))
    fig = fig or plt.figure(figsize=(16, 5.5))
    # 色の上限は『正しい読み方』の領域内の最大に合わせる（誤った読み方は別の場所の値が入るので、上限を超えたら飽和して見える）
    vmax = max(50.0, float(np.nanmax(np.clip(crop(la, lo, terrain, box)[2], 0, None))))
    for k, (name, a, b, v) in enumerate(cases, 1):
        lab, lob, vb = crop(a, b, v, box)
        ax = fig.add_subplot(1, 3, k, projection=proj)
        ax.set_extent([box[0], box[1], box[2], box[3]], crs=proj)
        cs = ax.pcolormesh(_edges(lob), _edges(lab), np.clip(vb, 0, None), cmap="terrain", vmin=0,
                           vmax=vmax, shading="flat", transform=proj)
        _coast(ax)
        ax.set_title(name)
        gl = ax.gridlines(draw_labels=True, linewidth=0.2); gl.top_labels = False; gl.right_labels = False
    fig.colorbar(cs, ax=fig.axes, shrink=0.75, label="推定地形高度 [m]")
    return fig
