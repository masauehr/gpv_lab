"""指定した地点（緯度経度の最寄り格子点）の時系列を取り出す。値は表示用の単位（℃・hPa）に換算する。"""
from __future__ import annotations

import math
import re
from pathlib import Path

from . import areaquery as aq
from . import units
from .point import nearest_index

MAX_POINTS = 400
_RANGE = re.compile(r"_(FH\d+-\d+|FD\d{4}(?:-\d{4})?)_")        # ファイル名の予報時間の部分


def sibling_files(paths, path) -> list[Path]:
    """path と同じ初期値・同じ種類で、予報時間の範囲だけが違うファイル（path 自身を含む）。名前順。"""
    path = Path(path)
    m = _RANGE.search(path.name)
    if not m:
        return [path]
    pat = re.compile(re.escape(path.name[:m.start()]) + _RANGE.pattern + re.escape(path.name[m.end():]) + r"$")
    found = {Path(p).name: Path(p) for p in paths if pat.match(Path(p).name)}
    found[path.name] = path
    return [found[k] for k in sorted(found)]


def point_value(fld: dict, lat: float, lon: float) -> dict:
    """格子値から最寄り格子点の値を取る。領域の外なら ValueError。"""
    r = nearest_index(fld["la"], fld["lo"], lon, lat)
    if not r["in_domain"]:
        raise ValueError("指定した地点はデータの範囲の外です")
    v = float(fld["vals"][r["j"], r["i"]])
    lat_g, lon_g = r["lat_g"], r["lon_g"]
    lon_show = ((lon_g + 180.0) % 360.0) - 180.0 if lon < 0 else lon_g
    dy = (lat_g - lat) * 111.2
    dx = (((lon_g - lon + 180.0) % 360.0) - 180.0) * 111.2 * math.cos(math.radians(lat))
    return {"value": v if math.isfinite(v) else None, "lat": lat_g, "lon": lon_show,
            "distance_km": round(math.hypot(dx, dy), 1)}


def local_series(paths, key: str, lat: float, lon: float) -> dict:
    """手元のファイル（複数可）から、要素 key の地点値を有効時刻順に並べる。"""
    points, label, unit, grid = {}, None, None, None
    for p in paths:
        el = next((e for e in aq.element_catalog(p)["elements"] if e["key"] == key), None)
        if el is None:
            continue
        for vt in el["vts"]:
            if vt in points:
                continue
            if len(points) >= MAX_POINTS:
                raise ValueError(f"時刻が多すぎます（{MAX_POINTS} まで）")
            fld = units.display_field(aq.get_field(p, key, vt))
            pv = point_value(fld, lat, lon)
            label, unit, grid = fld["label"], fld["unit"], pv
            points[vt] = dict(aq.vt_labels(vt), value=pv["value"], interval=vt in el.get("vt_interval", []))
    if not points:
        raise ValueError("その要素はこのファイルにありません")
    return {"label": label, "unit": unit, "grid": {k: grid[k] for k in ("lat", "lon", "distance_km")},
            "points": [points[k] for k in sorted(points)], "files": [Path(p).name for p in paths]}
