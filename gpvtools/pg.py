"""pygrib を使った読み取り（自分の手法）。pygrib は関数内で import する。"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .pgutil import close_grib


def _grid_key(m):
    """格子が同じメッセージ同士で最寄り点の計算を使い回すためのキー。"""
    try:
        return (m.gridType, m.Ni, m.Nj,
                m["latitudeOfFirstGridPointInDegrees"], m["longitudeOfFirstGridPointInDegrees"],
                m["latitudeOfLastGridPointInDegrees"], m["longitudeOfLastGridPointInDegrees"])
    except Exception:
        return None


def pygrib_inventory(path, lonlat: tuple[float, float] | None = None) -> pd.DataFrame:
    """pygrib で全メッセージを表にする。lonlat=(経度, 緯度) で最寄り格子点の値(val)も付く。

    経度は 0〜360 に正規化して最寄りを探す（格子が0〜360で持たれていても動くように）。
    """
    import pygrib  # 遅延import（無い環境でも他の機能は使えるように）

    g = pygrib.open(str(path))
    cache = {}
    rows = []
    for n, m in enumerate(g, start=1):
        rec = {"n": n, "shortName": m.shortName, "name": m.name,
               "typeOfLevel": m.typeOfLevel, "level": m.level, "stepType": m.stepType,
               "forecastTime": m.forecastTime, "init": f"{m.dataDate:08d}{m.dataTime // 100:02d}",
               "vt": m.validDate.strftime("%Y%m%d%H"), "units": m.units,
               "Ni": getattr(m, "Ni", None), "Nj": getattr(m, "Nj", None),
               "lon": None, "lat": None, "val": None}
        if lonlat is not None:
            key = _grid_key(m)
            if key is not None and key in cache:
                la, lo, idx = cache[key]
            else:
                la, lo = m.latlons()
                d = (la - lonlat[1]) ** 2 + (((lo - lonlat[0] + 180) % 360) - 180) ** 2
                idx = np.unravel_index(int(np.argmin(d)), la.shape)
                if key is not None:
                    cache[key] = (la, lo, idx)
            v = np.ma.filled(m.values[idx].astype("float64"), np.nan)
            rec.update(lon=float(lo[idx]), lat=float(la[idx]), val=float(v))
        rows.append(rec)
    close_grib(g)
    return pd.DataFrame(rows)
