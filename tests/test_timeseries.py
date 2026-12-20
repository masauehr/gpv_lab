"""地点の時系列（gpvtools/timeseries.py）のテスト。実データのテストは data/raw のMSM地上があるときだけ動く。"""
import unittest
from pathlib import Path

import numpy as np

from gpvtools import timeseries

RAW = Path(__file__).resolve().parent.parent / "data" / "raw"


class TestSiblings(unittest.TestCase):
    def test_予報時間だけ違うファイルをまとめる(self):
        base = "Z__C_RJTD_20261218000000_MSM_GPV_Rjp_Lsurf_{}_grib2.bin"
        names = [base.format(x) for x in ("FH00-15", "FH16-33", "FH34-39")]
        other = [base.format("FH00-15").replace("20261218000000", "20261218030000"),
                 base.format("FH00-15").replace("Lsurf", "L-pall")]
        got = timeseries.sibling_files([Path("/d") / n for n in names + other], Path("/d") / names[1])
        self.assertEqual([p.name for p in got], names)

    def test_GSM全球の時刻ごとのファイル(self):
        base = "Z__C_RJTD_20261218000000_GSM_GPV_Rgl_{}_grib2.bin"
        names = [base.format(x) for x in ("FD0000", "FD0006", "FD0012")]
        self.assertEqual(len(timeseries.sibling_files([Path(n) for n in names], Path(names[0]))), 3)

    def test_予報時間の無い名前はそのまま(self):
        self.assertEqual(timeseries.sibling_files([], Path("a.bin")), [Path("a.bin")])


class TestPoint(unittest.TestCase):
    fld = {"la": np.array([27.0, 26.0]), "lo": np.array([127.0, 128.0]), "vals": np.array([[1.0, 2.0], [3.0, np.nan]])}

    def test_最寄り点(self):
        r = timeseries.point_value(self.fld, 26.1, 127.1)
        self.assertEqual((r["value"], r["lat"], r["lon"]), (3.0, 26.0, 127.0))
        self.assertTrue(0 < r["distance_km"] < 20)

    def test_欠損はNone(self):
        self.assertIsNone(timeseries.point_value(self.fld, 26.0, 128.0)["value"])

    def test_範囲外はエラー(self):
        with self.assertRaises(ValueError):
            timeseries.point_value(self.fld, 40.0, 140.0)


FILES = sorted(RAW.glob("*MSM_GPV_Rjp_Lsurf_FH00-15*.bin"))


@unittest.skipUnless(FILES, "data/raw にMSM地上が無い")
class TestLocalSeries(unittest.TestCase):
    def test_時刻順で単位は表示用(self):
        r = timeseries.local_series([FILES[-1]], "g:TMP|1.5 m above ground", 26.21, 127.68)
        vts = [p["vt"] for p in r["points"]]
        self.assertEqual(vts, sorted(vts))
        self.assertEqual((r["unit"], len(vts)), ("℃", 16))
        self.assertTrue(all(-10 < p["value"] < 40 for p in r["points"]))

    def test_無い要素はエラー(self):
        with self.assertRaises(ValueError):
            timeseries.local_series([FILES[-1]], "g:XXX|surface", 26.21, 127.68)


if __name__ == "__main__":
    unittest.main()
