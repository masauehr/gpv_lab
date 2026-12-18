"""gpvtools の単体テスト。外部データ・ネットワークは使わない部分と、
ローカルに WXBC データがあるときだけ動く部分に分ける。
実行: python -m unittest discover -s tests
"""
import datetime as dt
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from gpvtools.compare import classify_grid, classify_vt
from gpvtools.detect import detect_format
from gpvtools.nc import nc_varname
from gpvtools.rish import day_url, parse_links
from gpvtools.wg2 import parse_inventory_line

MSM_SURF = Path.home() / "WXBC/jmadata/msm/2026/202606/Z__C_RJTD_20260601000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin"


class TestPure(unittest.TestCase):
    def test_parse_line(self):
        r = parse_inventory_line("1.3:0:d=2026060100:UGRD:10 m above ground:anl::vt=2026060100:lon=139.5,lat=36.0,val=0.46979")
        self.assertEqual((r["msg"], r["var"], r["level"], r["step"], r["vt"]), ("1.3", "UGRD", "10 m above ground", "anl", "2026060100"))
        self.assertAlmostEqual(r["val"], 0.46979)

    def test_parse_line_without_point(self):
        r = parse_inventory_line("1.21:0:d=2026060100:APCP:surface:0-1 hour acc fcst::vt=2026060101")
        self.assertEqual(r["step"], "0-1 hour acc fcst")
        self.assertIsNone(r["val"])

    def test_classify_vt(self):
        self.assertEqual(classify_vt("anl", "2026060100", "2026060100"), "一致")
        self.assertEqual(classify_vt("0-1 hour acc fcst", "2026060101", "2026060100"), "区間表記の違い")
        self.assertEqual(classify_vt("14-15 hour ave fcst", "2026060115", "2026060114"), "区間表記の違い")
        self.assertEqual(classify_vt("0-1 day acc fcst", "2026060200", "2026060100"), "区間表記の違い")   # GSMの日積算
        self.assertEqual(classify_vt("0-1 day acc fcst", "2026060112", "2026060100"), "不一致")
        self.assertEqual(classify_vt("2 hour fcst", "2026060102", "2026060101"), "不一致")   # 区間でないのにずれたら本物の不一致
        self.assertEqual(classify_vt("0-1 hour acc fcst", "2026060103", "2026060100"), "不一致")  # ずれが区間長と違う

    def test_classify_grid(self):
        q = (139.5, 36.0)
        self.assertEqual(classify_grid(q, (139.5, 36.0), (139.5, 36.0)), "一致")
        self.assertEqual(classify_grid(q, (140.0, 36.0), (139.0, 36.0)), "タイ")      # 1度格子の中間
        self.assertEqual(classify_grid(q, (140.0, 36.0), (138.0, 36.0)), "不一致")    # 距離が違う
        self.assertEqual(classify_grid((0.0, 51.0), (359.0, 51.0), (1.0, 51.0)), "タイ")  # 経度0度をまたぐ

    def test_nc_varname(self):
        self.assertEqual(nc_varname("TMP", "1.5 m above ground"), "TMP_1D5maboveground")
        self.assertEqual(nc_varname("TMP", "1000 mb"), "TMP_1000mb")

    def test_parse_links(self):
        html = '<a href="../">up</a><a href="a_grib2.bin">a</a><a href="b.txt">b</a>'
        self.assertIn("a_grib2.bin", parse_links(html))

    def test_day_url(self):
        self.assertTrue(day_url(dt.date(2026, 6, 1)).endswith("/2026/06/01/"))

    def test_detect_format(self):
        with tempfile.TemporaryDirectory() as td:
            for name, head, want in [("a.bin", b"GRIB\x00\x00\x00\x02" + b"0" * 20, "grib2"),
                                     ("b.nc", b"\x89HDF\r\n\x1a\n" + b"0" * 20, "netcdf4"),
                                     ("c.nc", b"CDF\x01" + b"0" * 20, "netcdf3"),
                                     ("d.txt", b"hello world", "unknown")]:
                p = Path(td) / name
                p.write_bytes(head)
                self.assertEqual(detect_format(p)["format"], want, name)


@unittest.skipUnless(MSM_SURF.exists(), "ローカルのWXBCデータが無い")
class TestWithLocalData(unittest.TestCase):
    def test_compare_counts_and_values(self):
        from gpvtools import compare_grib2, have_pygrib
        if not have_pygrib():
            self.skipTest("pygrib が無い環境")
        t, s = compare_grib2(MSM_SURF, (139.5, 36.0))
        self.assertTrue(s["count_match"])
        self.assertEqual(s["val_match"], s["compared"])
        self.assertEqual(s["vt_mismatch"], 0)


if __name__ == "__main__":
    unittest.main()
