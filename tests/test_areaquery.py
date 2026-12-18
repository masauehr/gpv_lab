"""領域の数値を取り出す部分（gpvtools.areaquery）とWebアプリ（webapp.server）のテスト。
実行: python -m unittest discover -s tests
"""
import csv
import io
import json
import sys
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from gpvtools import areaquery as aq

RAW = Path(__file__).resolve().parent.parent / "data/raw/Z__C_RJTD_20261217000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin"
WXBC = Path.home() / "WXBC/jmadata/msm/2026/202606/Z__C_RJTD_20260601000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin"
DATA = RAW if RAW.exists() else WXBC
VT = DATA.name.split("_")[4][:8] + "06"
BOX = (127.55, 128.15, 26.05, 26.65)


class TestPure(unittest.TestCase):
    def setUp(self):
        self.lab = np.array([26.2, 26.1, 26.0])            # 北→南
        self.lob = np.array([127.0, 127.1])
        self.vb = np.array([[1.0, 2.0], [3.0, np.nan], [5.0, 6.0]])

    def test_parse_box_ok_and_errors(self):
        self.assertEqual(aq.parse_box("1", "2", "3", "4"), (1.0, 2.0, 3.0, 4.0))
        for bad in [("a", 2, 3, 4), (2, 1, 3, 4), (1, 2, 4, 3), (1, 2, -100, 4), (1, 2, 3, float("nan"))]:
            with self.assertRaises(ValueError, msg=str(bad)):
                aq.parse_box(*bad)

    def test_stats_ignores_nan(self):
        st = aq.region_stats(self.lab, self.lob, self.vb)
        self.assertEqual((st["n_lat"], st["n_lon"], st["n_cells"], st["n_missing"]), (3, 2, 6, 1))
        self.assertEqual((st["min"], st["max"]), (1.0, 6.0))
        self.assertAlmostEqual(st["mean"], 3.4)
        self.assertEqual(st["argmax"], {"lat": 26.0, "lon": 127.1})
        self.assertAlmostEqual(st["dlat"], 0.1)

    def test_csv_long_roundtrip(self):
        rows = list(csv.reader(io.StringIO(aq.to_csv(self.lab, self.lob, self.vb, "long"))))
        self.assertEqual(rows[0], ["lat", "lon", "value"])
        self.assertEqual(len(rows), 1 + 6)
        self.assertEqual(rows[1], ["26.20000", "127.00000", "1"])      # 北西の角が先頭
        self.assertEqual(rows[4], ["26.10000", "127.10000", ""])       # 欠損は空欄
        self.assertEqual(rows[-1], ["26.00000", "127.10000", "6"])

    def test_csv_matrix_shape_and_orientation(self):
        rows = list(csv.reader(io.StringIO(aq.to_csv(self.lab, self.lob, self.vb, "matrix"))))
        self.assertEqual(rows[0], ["lat\\lon", "127.00000", "127.10000"])
        self.assertEqual(rows[1], ["26.20000", "1", "2"])
        self.assertEqual(rows[3], ["26.00000", "5", "6"])

    def test_csv_meta_lines_are_comments(self):
        text = aq.to_csv(self.lab, self.lob, self.vb, "long", {"file": "a.bin", "unit": "K"})
        lines = text.splitlines()
        self.assertEqual(lines[:2], ["# file: a.bin", "# unit: K"])
        rows = list(csv.reader(l for l in lines if not l.startswith("#")))
        self.assertEqual(rows[0], ["lat", "lon", "value"])

    def test_csv_bad_format(self):
        with self.assertRaises(ValueError):
            aq.to_csv(self.lab, self.lob, self.vb, "xml")

    def test_json_values_nan_to_none(self):
        v = aq.to_json_values(self.vb)
        self.assertIsNone(v[1][1])
        json.dumps(v, allow_nan=False)                                  # NaN が残っていれば例外

    def test_list_files_only_grib_and_ids(self):
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / "a.bin").write_bytes(b"GRIB" + b"0" * 10)
            (Path(d) / "b.bin").write_bytes(b"NOTG" + b"0" * 10)
            (Path(d) / "c.txt").write_text("x")
            (Path(d) / "d.bin.part").write_bytes(b"GRIB")
            files = aq.list_files([d])
            self.assertEqual([f["name"] for f in files], ["a.bin"])
            self.assertEqual(aq.resolve_file(files, files[0]["id"]), Path(files[0]["path"]))
            with self.assertRaises(KeyError):
                aq.resolve_file(files, "../../etc/passwd")


@unittest.skipUnless(DATA.exists(), "ローカルのGPVデータが無い")
class TestWithData(unittest.TestCase):
    def test_catalog_has_derived_and_vts(self):
        cat = aq.element_catalog(DATA)
        keys = {e["key"]: e for e in cat["elements"]}
        self.assertIn("g:TMP|1.5 m above ground", keys)
        for k in ("d:tc", "d:thetae", "d:zest"):
            self.assertIn(k, keys)
        self.assertIn(VT, keys["d:tc"]["vts"])
        self.assertFalse(any("acc" in str(e.get("level")) for e in cat["elements"]))

    def test_derived_tc_matches_tmp_minus_273_15(self):
        a = aq.get_field(DATA, "g:TMP|1.5 m above ground", VT)
        b = aq.get_field(DATA, "d:tc", VT)
        np.testing.assert_allclose(b["vals"], a["vals"] - 273.15)

    def test_region_values_equal_full_field_slice(self):
        """領域で切り出した値が、全域の配列の同じ位置の値と一致する（切り出し・並びの検証）。"""
        fld = aq.get_field(DATA, "d:tc", VT)
        lab, lob, vb = aq.region_arrays(fld, BOX)
        j = int(np.argmin(np.abs(fld["la"] - lab[3]))); i = int(np.argmin(np.abs(fld["lo"] - lob[4])))
        self.assertEqual(vb[3, 4], fld["vals"][j, i])
        self.assertTrue(np.all(lab >= BOX[2] - 1e-9) and np.all(lab <= BOX[3] + 1e-9))
        self.assertTrue(np.all(lob >= BOX[0] - 1e-9) and np.all(lob <= BOX[1] + 1e-9))

    def test_region_outside_domain_is_error(self):
        fld = aq.get_field(DATA, "d:tc", VT)
        with self.assertRaises(ValueError):
            aq.region_arrays(fld, (10.0, 11.0, 1.0, 2.0))

    def test_render_png(self):
        fld = aq.get_field(DATA, "d:tc", VT)
        png = aq.render_png(fld, BOX, "テスト")
        self.assertEqual(png[:4], b"\x89PNG")

    def test_placement_ok_for_okinawa(self):
        r = aq.placement(DATA, VT, BOX)
        self.assertTrue(r["available"])
        self.assertTrue(r["ok"])
        self.assertTrue(r["expanded"])                                   # 小さい領域は広げて計算する


@unittest.skipUnless(DATA.exists(), "ローカルのGPVデータが無い")
class TestServer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from webapp.server import make_server
        cls.srv = make_server(port=0, data_dirs=[DATA.parent])
        cls.base = f"http://127.0.0.1:{cls.srv.server_address[1]}"
        threading.Thread(target=cls.srv.serve_forever, daemon=True).start()
        files = cls.get("/api/files")[2]["files"]
        cls.fid = next(f["id"] for f in files if f["name"] == DATA.name)
        cls.q = f"file={cls.fid}&key=d:tc&vt={VT}&w={BOX[0]}&e={BOX[1]}&s={BOX[2]}&n={BOX[3]}"

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown(); cls.srv.server_close()

    @classmethod
    def get(cls, path):
        try:
            r = urllib.request.urlopen(cls.base + path)
        except urllib.error.HTTPError as e:
            return e.code, e.headers, json.loads(e.read())
        body = r.read()
        return r.status, r.headers, (json.loads(body) if "json" in r.headers["Content-Type"] else body)

    def test_index_and_files_do_not_expose_paths(self):
        st, _, body = self.get("/")
        self.assertEqual(st, 200)
        st, _, js = self.get("/api/files")
        self.assertTrue(all(set(f) == {"id", "name", "size_mb"} for f in js["files"]))

    def test_area_json_matches_csv(self):
        _, _, a = self.get("/api/area?" + self.q)
        st, h, body = self.get("/api/csv?" + self.q + "&format=long")
        self.assertEqual(st, 200)
        self.assertIn("attachment", h["Content-Disposition"])
        rows = list(csv.reader(io.StringIO(body.decode())))[1:]
        self.assertEqual(len(rows), a["stats"]["n_cells"])
        flat = [v for row in a["values"] for v in row]
        np.testing.assert_allclose([float(r[2]) for r in rows], flat, rtol=1e-6)          # 画面の表とCSVが同じ値
        np.testing.assert_allclose([float(r[0]) for r in rows[:len(a["lon"])]], a["lat"][0], atol=1e-4)

    def test_csv_matrix_matches_json(self):
        _, _, a = self.get("/api/area?" + self.q)
        _, _, body = self.get("/api/csv?" + self.q + "&format=matrix")
        rows = list(csv.reader(io.StringIO(body.decode())))
        self.assertEqual((len(rows) - 1, len(rows[0]) - 1), (a["stats"]["n_lat"], a["stats"]["n_lon"]))
        self.assertAlmostEqual(float(rows[1][1]), a["values"][0][0], places=5)

    def test_image_is_png(self):
        st, h, body = self.get("/api/image.png?" + self.q)
        self.assertEqual((st, h["Content-Type"], body[:4]), (200, "image/png", b"\x89PNG"))

    def test_errors_are_json_with_status(self):
        st, _, js = self.get("/api/area?" + self.q.replace(self.fid, "nope"))
        self.assertEqual(st, 404)
        st, _, js = self.get("/api/area?" + self.q.replace(f"w={BOX[0]}&e={BOX[1]}", "w=2&e=1"))
        self.assertEqual(st, 400); self.assertIn("西<東", js["error"])
        st, _, js = self.get("/api/area?" + self.q.replace(f"w={BOX[0]}&e={BOX[1]}", "w=10&e=11").replace("s=26.05&n=26.65", "s=1&n=2"))
        self.assertEqual(st, 400); self.assertIn("範囲", js["error"])
        st, _, js = self.get("/api/csv?" + self.q + "&format=xml")
        self.assertEqual(st, 400)
        st, _, js = self.get("/api/image.png?" + self.q + "&cmap=../../x")
        self.assertEqual(st, 400)

    def test_big_region_omits_table_but_csv_has_all(self):
        q = self.q.replace(f"w={BOX[0]}&e={BOX[1]}", "w=120&e=150").replace("s=26.05&n=26.65", "s=22&n=48")
        _, _, a = self.get("/api/area?" + q)
        self.assertTrue(a["values_omitted"]); self.assertIsNone(a["values"])
        _, _, body = self.get("/api/csv?" + q)
        self.assertEqual(body.decode().count("\n"), a["stats"]["n_cells"] + 1)


if __name__ == "__main__":
    unittest.main()
