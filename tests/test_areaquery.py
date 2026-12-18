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

    def test_extend_for_box_wraps_global_longitude(self):
        """全球（0〜360）で西経や360超を指定しても、半分に欠けず連続した経度・値になる。"""
        lo = np.arange(0, 360, 0.5); la = np.array([1.0, 0.0])
        f = {"la": la, "lo": lo, "vals": np.tile(lo, (2, 1)), "label": "x", "short": "x", "unit": ""}      # 値=経度
        for box in [(-10, 10, 0, 1), (350, 370, 0, 1), (-190, -170, 0, 1), (170, 190, 0, 1), (10, 20, 0, 1)]:
            lob, vb = aq.region_arrays(aq.extend_for_box(f, box), box)[1:]
            self.assertTrue(np.all(np.diff(lob) > 0), box)
            self.assertAlmostEqual(lob.min(), box[0]); self.assertAlmostEqual(lob.max(), box[1])
            np.testing.assert_allclose(lob % 360, vb[0] % 360)           # 表示する経度と値の元の経度が対応
        self.assertEqual(len(aq.region_arrays(aq.extend_for_box(f, (-10, 10, 0, 1)), (-10, 10, 0, 1))[1]), 41)   # 0°は重複しない

    def test_thin_step_and_thin(self):
        from gpvtools import areaplot as ap_
        self.assertEqual(ap_.thin_step(10, 10, 300), 1)
        k = ap_.thin_step(505, 481, 2500)
        self.assertLessEqual(-(-505 // k) * -(-481 // k), 2500)
        self.assertGreater(-(-505 // (k - 1)) * -(-481 // (k - 1)), 2500)                 # 最小の幅になっている
        lab, lob, vb = aq.thin(self.lab, self.lob, self.vb, 2)
        np.testing.assert_array_equal(lab, [26.2, 26.0]); np.testing.assert_array_equal(lob, [127.0])
        np.testing.assert_array_equal(vb, [[1.0], [5.0]])                                 # 北西の角から数える
        with self.assertRaises(ValueError):
            aq.thin(self.lab, self.lob, self.vb, 0)
        self.assertEqual(aq.table_step(30, 30, None), 1)
        self.assertEqual(aq.table_step(30, 30, 4), 4)

    def test_extend_for_box_leaves_regional_grid(self):
        f = {"la": np.array([1.0, 0.0]), "lo": np.arange(120, 150, 0.0625), "vals": np.zeros((2, 480)), "label": "", "short": "", "unit": ""}
        self.assertIs(aq.extend_for_box(f, (-10, 10, 0, 1)), f)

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

    def test_msm_interval_elements_are_listed_with_marker(self):
        """降水量(acc)・日射(ave)などの区間要素も一覧に出る。瞬間値と同じ時刻は瞬間値を優先する。"""
        keys = {e["key"]: e for e in aq.element_catalog(DATA)["elements"]}
        ap_ = next((e for k, e in keys.items() if e["var"] == "APCP"), None)
        self.assertIsNotNone(ap_)
        self.assertTrue(set(ap_["vt_interval"]) <= set(ap_["vts"]))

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

    def test_left_map_extent_follows_data_not_requested_box(self):
        """領域を『全域』にしても、地図（左）の範囲はデータのある範囲になり、右の格子点値と同じ範囲を描く。"""
        import matplotlib; matplotlib.use("Agg", force=True)
        import matplotlib.pyplot as plt
        from gpvtools import areaplot as ap_
        fld = aq.get_field(DATA, "d:tc", VT)
        box = (0, 360, -90, 90)
        lab, lob, _ = aq.region_arrays(fld, box)
        fig = ap_.plot_distribution(fld["la"], fld["lo"], fld["vals"], {"box": box, "zoom": box}, "t", "l")
        try:
            e1, e2 = fig.axes[0].get_extent(), [a for a in fig.axes if a.get_title().startswith("格子点の値")][0].get_extent()
        finally:
            plt.close(fig)
        for e in (e1, e2):
            self.assertAlmostEqual(e[0], lob.min() - 0.03125, delta=0.01); self.assertAlmostEqual(e[1], lob.max() + 0.03125, delta=0.01)
            self.assertAlmostEqual(e[2], lab.min() - 0.025, delta=0.01); self.assertAlmostEqual(e[3], lab.max() + 0.025, delta=0.01)
        self.assertLess(e1[1] - e1[0], 40)                                # 世界(360度)ではない

    def test_render_png(self):
        fld = aq.get_field(DATA, "d:tc", VT)
        png = aq.render_png(fld, BOX, "テスト")
        self.assertEqual(png[:4], b"\x89PNG")

    def test_placement_ok_for_okinawa(self):
        r = aq.placement(DATA, VT, BOX)
        self.assertTrue(r["available"])
        self.assertTrue(r["ok"])
        self.assertTrue(r["expanded"])                                   # 小さい領域は広げて計算する


GSM = sorted((Path.home() / "projects/tenkizu/data_gsm").glob("*GSM_GPV_Rgl_FD0000_grib2.bin"))
GSM = GSM[-1] if GSM else Path("/nonexistent")


MESH = sorted((Path.home() / "WXBC/jmadata/mmsd/hourly/tem").rglob("*Ggis1km_OSTAhourly_Ptt_grib2.bin"))
MESH = MESH[0] if MESH else Path("/nonexistent")


@unittest.skipUnless(MESH.exists(), "ローカルの面的統計(1kmメッシュ気温)データが無い")
class TestMeshStatistics(unittest.TestCase):
    """面的統計: 気温 tt は『平均(ave)』の区間要素。備考 rmk・誤差 err_tt は一覧に出さない。"""

    def test_tt_listed_and_helpers_hidden(self):
        cat = aq.element_catalog(MESH)
        vars_ = {e["var"] for e in cat["elements"]}
        self.assertIn("tt", vars_)
        self.assertNotIn("rmk", vars_)
        self.assertFalse(any(v.startswith("err_") for v in vars_))
        tt = next(e for e in cat["elements"] if e["var"] == "tt")
        self.assertEqual(tt["vt_interval"], tt["vts"])               # 瞬間値が無く、区間の終わりの時刻

    def test_tt_values_are_plausible_kelvin_and_sparse_over_sea(self):
        tt = next(e for e in aq.element_catalog(MESH)["elements"] if e["var"] == "tt")
        fld = aq.get_field(MESH, tt["key"], tt["vts"][0])
        v = fld["vals"][np.isfinite(fld["vals"])]
        self.assertTrue(250 < v.min() and v.max() < 330)
        self.assertLess(np.isfinite(fld["vals"]).mean(), 0.1)        # 陸上のみ（海は欠損）


@unittest.skipUnless(GSM.exists(), "ローカルのGSM全球データが無い")
class TestGsmGlobal(unittest.TestCase):
    """GSM全球（0.5°と1.0°の格子が混在・経度0〜360・地上気温は2 m）での動作。"""

    def setUp(self):
        self.vt = GSM.name.split("_")[4][:10]

    def test_derived_use_2m_level(self):
        keys = {e["key"]: e for e in aq.element_catalog(GSM)["elements"]}
        for k in ("d:tc", "d:thetae", "d:zest"):
            self.assertEqual(keys[k]["ns_level"], "2 m above ground")
        a = aq.get_field(GSM, "g:TMP|2 m above ground", self.vt); b = aq.get_field(GSM, "d:tc", self.vt)
        np.testing.assert_allclose(b["vals"], a["vals"] - 273.15)

    def test_mixed_grids_are_chosen_per_element(self):
        """同じファイルでも、気圧面の 500 hPa は 0.5°、50 hPa は 1.0° の格子で読む。"""
        for key, d in (("g:HGT|500 mb", 0.5), ("g:HGT|50 mb", 1.0)):
            lab, lob, vb = aq.region_arrays(aq.get_field(GSM, key, self.vt), (130, 140, 30, 40))
            self.assertAlmostEqual(aq.region_stats(lab, lob, vb)["dlat"], d)

    def test_whole_globe_has_no_duplicate_meridian_and_renders(self):
        """全球（0〜360）を指定しても、経度360°（=0°）の重複列が入らない。画像は幅ゼロに潰れず描ける。"""
        box = (0, 360, -90, 90)
        fld = aq.extend_for_box(aq.get_field(GSM, "d:tc", self.vt), box)
        lab, lob, vb = aq.region_arrays(fld, box)
        self.assertEqual((len(lab), len(lob)), (361, 720))
        self.assertEqual(aq.render_png(fld, box, "全球")[:4], b"\x89PNG")

    def test_dateline_region_renders(self):
        box = (150, 210, -20, 40)
        fld = aq.extend_for_box(aq.get_field(GSM, "d:tc", self.vt), box)
        self.assertEqual(aq.render_png(fld, box, "日付変更線")[:4], b"\x89PNG")

    def test_west_longitude_region_not_truncated(self):
        box = (-10, 10, 40, 50)
        fld = aq.extend_for_box(aq.get_field(GSM, "g:TMP|2 m above ground", self.vt), box)
        lab, lob, vb = aq.region_arrays(fld, box)
        self.assertEqual((len(lab), len(lob)), (21, 41))
        self.assertAlmostEqual(lob.min(), -10.0)
        # 西経の格子（-10〜-0.5）の値は、元の 350〜359.5 の値と同じ
        orig = aq.get_field(GSM, "g:TMP|2 m above ground", self.vt)
        j = int(np.argmin(np.abs(orig["la"] - lab[0]))); i = int(np.argmin(np.abs(orig["lo"] - 350.0)))
        self.assertEqual(vb[0, 0], orig["vals"][j, i])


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

    BIG = "w=120&e=150&s=22&n=48"

    def _big_q(self, extra=""):
        return self.q.replace(f"w={BOX[0]}&e={BOX[1]}", "w=120&e=150").replace("s=26.05&n=26.65", "s=22&n=48") + extra

    def test_big_region_is_thinned_automatically(self):
        """広い領域は表を自動で間引く。間引いた値は、全格子の配列から k 個おきに取った値と一致する（平均ではない）。"""
        _, _, a = self.get("/api/area?" + self._big_q())
        k = a["step"]
        self.assertGreater(k, 1)
        self.assertFalse(a["values_omitted"])
        self.assertLessEqual(a["n_shown"], aq.MAX_AREA_JSON_CELLS)
        fld = aq.get_field(DATA, "d:tc", VT)
        lab, lob, vb = aq.region_arrays(fld, (120, 150, 22, 48))
        self.assertEqual(a["stats"]["n_cells"], vb.size)                                  # 統計は間引かず全格子
        self.assertAlmostEqual(a["stats"]["mean"], float(np.nanmean(vb)), places=4)
        np.testing.assert_allclose(a["lat"], lab[::k]); np.testing.assert_allclose(a["lon"], lob[::k])
        np.testing.assert_allclose(np.array(a["values"], dtype=float), vb[::k, ::k], rtol=1e-6)

    def test_step_one_on_big_region_omits_table_but_csv_has_all(self):
        _, _, a = self.get("/api/area?" + self._big_q("&step=1"))
        self.assertEqual(a["step"], 1)
        self.assertTrue(a["values_omitted"]); self.assertIsNone(a["values"])
        _, _, body = self.get("/api/csv?" + self._big_q())
        self.assertEqual(body.decode().count("\n"), a["stats"]["n_cells"] + 1)         # CSV は既定で全格子点

    def test_csv_thin_option_matches_table(self):
        _, _, a = self.get("/api/area?" + self._big_q("&step=10"))
        _, _, body = self.get("/api/csv?" + self._big_q("&step=10&thin=1&meta=1"))
        text = body.decode()
        self.assertIn("# thinning: 10格子おき", text)
        rows = list(csv.reader(l for l in text.splitlines() if not l.startswith("#")))[1:]
        self.assertEqual(len(rows), a["n_shown"])
        flat = [v for row in a["values"] for v in row]
        np.testing.assert_allclose([float(r[2]) for r in rows], flat, rtol=1e-6)         # 画面の表と間引きCSVが同じ値

    def test_step_validation(self):
        for bad in ("0", "abc", "5000", "-1"):
            st, _, js = self.get("/api/area?" + self.q + f"&step={bad}")
            self.assertEqual(st, 400, bad)

    def test_image_with_thinned_labels(self):
        st, h, body = self.get("/api/image.png?" + self._big_q())
        self.assertEqual((st, body[:4]), (200, b"\x89PNG"))


if __name__ == "__main__":
    unittest.main()
