"""領域の分布図・位置の確認（gpvtools.areaplot / thermo）のテスト。
実行: python -m unittest discover -s tests
"""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from gpvtools import areaplot as ap
from gpvtools import thermo

RAW = Path(__file__).resolve().parent.parent / "data/raw/Z__C_RJTD_20261217000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin"
WXBC = Path.home() / "WXBC/jmadata/msm/2026/202606/Z__C_RJTD_20260601000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin"
DATA = RAW if RAW.exists() else WXBC


class TestThermo(unittest.TestCase):
    def test_dewpoint_saturated(self):
        self.assertAlmostEqual(float(thermo.dewpoint_c(20.0, 100.0)), 20.0, places=6)

    def test_theta_e_known_value(self):
        # 1013 hPa・20℃・60%: 約 317 K（Bolton の式）
        self.assertAlmostEqual(float(thermo.theta_e_k(1013.0, 293.15, 60.0)), 317.15, delta=0.2)

    def test_theta_e_increases_with_humidity(self):
        a = thermo.theta_e_k(1000.0, 295.0, 40.0)
        b = thermo.theta_e_k(1000.0, 295.0, 90.0)
        self.assertGreater(b, a)

    def test_against_metpy_in_winter(self):
        try:
            import metpy.calc as mc
            from metpy.units import units
        except ImportError:
            self.skipTest("metpy が無い環境")
        rng = np.random.default_rng(0)
        t, rh, p = rng.uniform(263, 293, 500), rng.uniform(20, 100, 500), rng.uniform(950, 1030, 500)
        td = mc.dewpoint_from_relative_humidity(t * units.K, rh * units.percent)
        ref = mc.equivalent_potential_temperature(p * units.hPa, t * units.K, td).to("K").m
        # metpy 1.7 は飽和水蒸気圧の式が違うので、冬の条件で 0.15 K 以内を許容（夏の高温多湿は最大 0.7 K 差）
        self.assertLess(float(np.abs(thermo.theta_e_k(p, t, rh) - ref).max()), 0.15)

    def test_terrain_estimate(self):
        self.assertAlmostEqual(float(thermo.terrain_height_est_m(288.0, 1013.25, 1013.25)), 0.0, places=6)
        z = float(thermo.terrain_height_est_m(280.0, 900.0, 1013.25))      # 約 1 km 地点
        self.assertTrue(900 < z < 1100)


class TestAreaPure(unittest.TestCase):
    def setUp(self):
        self.la = 40.0 - 0.1 * np.arange(30)
        self.lo = 130.0 + 0.1 * np.arange(40)

    def test_crop_keeps_orientation(self):
        v = np.arange(30 * 40, dtype=float).reshape(30, 40)
        la, lo, sub = ap.crop(self.la, self.lo, v, (131.0, 132.0, 38.0, 39.0))
        self.assertTrue(la[0] > la[-1])                        # 北→南のまま
        self.assertEqual(sub.shape, (len(la), len(lo)))
        self.assertAlmostEqual(float(lo[0]), 131.0)

    def test_edges(self):
        e = ap._edges([1.0, 2.0, 3.0])
        self.assertEqual(list(e), [0.5, 1.5, 2.5, 3.5])

    def test_terrain_indicator(self):
        t = ap.terrain_indicator(np.array([-5.0, 0.0, 25.0, 50.0, 500.0]), 50.0)
        self.assertEqual(list(t), [0.0, 0.0, 0.5, 1.0, 1.0])

    def test_shift_scan_finds_known_shift(self):
        rng = np.random.default_rng(0)
        ref = np.clip(rng.normal(size=(40, 40)), 0, 1)
        ref = np.convolve(ref.ravel(), np.ones(3) / 3, mode="same").reshape(40, 40)   # 少しなめらかに
        ind = np.roll(np.roll(ref, 2, axis=0), -1, axis=1)          # ind[p,q] = ref[p-2, q+1]
        sc = ap.shift_scan(ind, ref, max_shift=4)
        dj, di, r = ap.peak_of(sc)
        self.assertEqual((dj, di), (2, -1))                         # ind[a+dj, b+di] = ref[a, b] となるずれ
        self.assertGreater(r, 0.99)


@unittest.skipUnless(DATA.exists(), "対象のMSM地上ファイルが無い")
class TestPlacementWithData(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            from gpvtools import have_pygrib
            import cartopy.io.shapereader as shp
            shp.natural_earth(resolution="10m", category="physical", name="land")
        except Exception as e:                                      # pygrib/cartopy/地図データが無い環境
            raise unittest.SkipTest(f"前提が無い: {e}")
        if not have_pygrib():
            raise unittest.SkipTest("pygrib が無い環境")
        import re
        init = re.search(r"_(\d{8})\d{6}_", DATA.name).group(1)      # ファイル名の初期値（YYYYMMDD）
        vt = init + "06"
        cls.la, cls.lo, T, _ = ap.field_at(DATA, "TMP", "1.5 m above ground", vt)
        _, _, P, _ = ap.field_at(DATA, "PRES", "surface", vt)
        _, _, PM, _ = ap.field_at(DATA, "PRMSL", "mean sea level", vt)
        cls.z = thermo.terrain_height_est_m(T, P / 100, PM / 100)

    def test_correct_reading_passes(self):
        for name, reg in ap.REGIONS.items():
            r = ap.placement_check(self.la, self.lo, self.z, reg["box"])
            self.assertTrue(r["ok"], f"{name}: {r['peak']} r0={r['r0']:.2f}")

    def test_wrong_readings_fail(self):
        for name, reg in ap.REGIONS.items():
            flipped = ap.placement_check(self.la[::-1], self.lo, self.z, reg["box"])   # 緯度のラベルを逆にした誤り
            self.assertFalse(flipped["ok"], f"{name}: 緯度反転を見逃した")
            shifted = ap.placement_check(self.la, self.lo, np.roll(self.z, 5, axis=1), reg["box"])
            self.assertFalse(shifted["ok"], f"{name}: 経度5格子ずれを見逃した")


if __name__ == "__main__":
    unittest.main()
