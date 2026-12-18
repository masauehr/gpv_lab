"""格子点の選択（gpvtools.point）と確認演習（gpvtools.exercises）のテスト。
実行: python -m unittest discover -s tests
"""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from gpvtools.point import distance_km, nearest_index

MSM_SURF = Path.home() / "WXBC/jmadata/msm/2026/202606/Z__C_RJTD_20260601000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin"
GSM_RGL = Path.home() / "projects/tenkizu/data_gsm/Z__C_RJTD_20260611000000_GSM_GPV_Rgl_FD0000_grib2.bin"

# 日本域の模擬格子（MSM地上と同じ: 北→南の緯度、西→東の経度）
LATS = 47.6 - 0.05 * np.arange(505)
LONS = 120.0 + 0.0625 * np.arange(481)
# 全球の模擬格子（0.5度、経度 0〜359.5）
GLATS = 90.0 - 0.5 * np.arange(361)
GLONS = 0.5 * np.arange(720)


class TestNearestIndex(unittest.TestCase):
    def test_on_grid(self):
        s = nearest_index(LATS, LONS, 139.5, 36.0)
        self.assertAlmostEqual(s["lon_g"], 139.5)
        self.assertAlmostEqual(s["lat_g"], 36.0, places=6)
        self.assertTrue(s["in_domain"])
        self.assertFalse(s["tie_lon"] or s["tie_lat"])

    def test_lat_axis_is_north_to_south(self):
        s = nearest_index(LATS, LONS, 139.5, 47.6)
        self.assertEqual(s["j"], 0)           # 北端が j=0
        self.assertEqual(nearest_index(LATS, LONS, 139.5, 22.4)["j"], 504)

    def test_tie(self):
        s = nearest_index(LATS, LONS, (LONS[10] + LONS[11]) / 2, 36.0)
        self.assertTrue(s["tie_lon"])
        self.assertEqual(sorted(s["cand_i"]), [10, 11])
        self.assertEqual(s["i"], 10)          # 添字の小さい方

    def test_lon_notation(self):
        a = nearest_index(LATS, LONS, 139.5, 36.0)
        for lon in (-220.5, 499.5):
            b = nearest_index(LATS, LONS, lon, 36.0)
            self.assertEqual((a["j"], a["i"]), (b["j"], b["i"]))

    def test_out_of_domain(self):
        self.assertFalse(nearest_index(LATS, LONS, 0.0, 0.0)["in_domain"])
        self.assertFalse(nearest_index(LATS, LONS, 135.0, 60.0)["in_domain"])
        self.assertFalse(nearest_index(LATS, LONS, 151.0, 36.0)["in_domain"])
        self.assertTrue(nearest_index(LATS, LONS, 120.0, 22.4)["in_domain"])   # 端の格子点は領域内

    def test_global_wrap(self):
        s = nearest_index(GLATS, GLONS, -0.2, 51.0)       # 経度0度をまたぐ
        self.assertTrue(s["global"])
        self.assertAlmostEqual(s["lon_g"], 0.0)
        s = nearest_index(GLATS, GLONS, -120.0, 40.0)
        self.assertAlmostEqual(s["lon_g"], 240.0)
        self.assertTrue(s["in_domain"])
        s = nearest_index(GLATS, GLONS, 359.9, 0.0)        # 360.0(=0.0)まで0.1、359.5まで0.4なので 0.0
        self.assertAlmostEqual(s["lon_g"], 0.0)

    def test_distance(self):
        self.assertAlmostEqual(distance_km(139.5, 36.0, 139.5, 36.0), 0.0)
        self.assertAlmostEqual(distance_km(0.0, 0.0, 0.0, 1.0), 111.19, places=1)


@unittest.skipUnless(MSM_SURF.exists(), "ローカルのWXBCデータが無い")
class TestExercises(unittest.TestCase):
    def test_all_pass(self):
        from gpvtools import have_pygrib
        if not have_pygrib():
            self.skipTest("pygrib が無い環境")
        from gpvtools import exercises as ex
        res = ex.run_all(MSM_SURF, GSM_RGL if GSM_RGL.exists() else None)
        failed = [r["no"] for r in res if r["ok"] is False]
        self.assertEqual(failed, [], f"失敗した演習: {failed}")


if __name__ == "__main__":
    unittest.main()
