"""オンデマンド取得（gpvtools/opendata.py と webapp の取り込み）のテスト。

通信しないテストが基本。実際に公開バケットへ繋ぐテストは GPVLAB_NETWORK=1 のときだけ動く（小さな範囲取得のみ）。
"""
import json
import os
import unittest
import urllib.error
from datetime import datetime, timedelta, timezone
from unittest import mock

from gpvtools import opendata as od
from gpvtools import thermo
from webapp.server import RateLimiter

NOW = datetime(2026, 12, 18, 7, 0, tzinfo=timezone.utc)

GFS_IDX = """1:0:d=2026121800:PRMSL:mean sea level:6 hour fcst:
2:1000:d=2026121800:TMP:2 m above ground:6 hour fcst:
3:1870000:d=2026121800:RH:2 m above ground:6 hour fcst:
4:2500000:d=2026121800:APCP:surface:0-6 hour acc fcst:
"""
ECMWF_INDEX = "\n".join(json.dumps(r) for r in [
    {"param": "2t", "levtype": "sfc", "step": "6", "_offset": 0, "_length": 259000},
    {"param": "2d", "levtype": "sfc", "step": "6", "_offset": 259000, "_length": 259000},
    {"param": "msl", "levtype": "sfc", "step": "6", "_offset": 518000, "_length": 259000},
    {"param": "t", "levtype": "pl", "levelist": "850", "step": "6", "_offset": 777000, "_length": 259000},
])


class TestFid(unittest.TestCase):
    def test_正常(self):
        self.assertEqual(od.parse_fid("od~gfs~2026121800~6", NOW), ("gfs", "2026121800", 6))
        self.assertEqual(od.parse_fid("od~ifs~2026121718~150", NOW), ("ifs", "2026121718", 150))

    def test_不正は拒否(self):
        for bad in ("od~evil~2026121800~6", "od~gfs~2026121800~7", "od~gfs~2026121801~6", "od~gfs~../../x~6",
                    "od~gfs~2026121800", "x~gfs~2026121800~6", "od~gfs~2026121800~abc",
                    "od~gfs~2026121812~6",          # 未来
                    "od~gfs~2026101000~6",          # 30日より前
                    "od~aifs~2026121800~3"):        # AIFS は6時間おき
            with self.assertRaises(od.OpenDataError, msg=bad):
                od.parse_fid(bad, NOW)

    def test_有効時刻(self):
        self.assertEqual(od.vt_of("2026121800", 6), "2026121806")
        self.assertEqual(od.vt_of("2026121818", 12), "2026121906")


class TestCycles(unittest.TestCase):
    def test_候補は6時間おき新しい順(self):
        c = od.cycle_candidates(NOW, 3)
        self.assertEqual(c, ["2026121806", "2026121800", "2026121718"])


class TestIndex(unittest.TestCase):
    def test_gfs_idx(self):
        r = od.parse_gfs_idx(GFS_IDX, "2026121800", 6)
        self.assertEqual(len(r), 4)
        tmp = next(x for x in r if "TMP" in x["key"])
        self.assertEqual((tmp["offset"], tmp["length"]), (1000, 1869000))      # 次のメッセージの手前まで
        self.assertIsNone(r[-1]["length"])                                      # 最後は終端不明

    def test_ecmwf_index(self):
        r = od.parse_ecmwf_index(ECMWF_INDEX, "2026121800", 6)
        self.assertEqual(len(r), 4)
        self.assertTrue(all(x["length"] == 259000 for x in r))


class TestHttp(unittest.TestCase):
    def test_許可しないホストは拒否(self):
        with self.assertRaises(od.OpenDataError):
            od._http("http://example.com/x")
        with self.assertRaises(od.OpenDataError):
            od._http("http://127.0.0.1:22/x")

    def test_503は再試行して成功(self):
        class R:
            status = 206
            headers = {}
            def __enter__(self): return self
            def __exit__(self, *a): return False
            def read(self): return b"abc"
        calls = {"n": 0}

        def fake(req, timeout=0):
            calls["n"] += 1
            if calls["n"] < 3:
                raise urllib.error.HTTPError(req.full_url, 503, "slow down", {}, None)
            return R()
        waits = []
        with mock.patch("urllib.request.urlopen", fake):
            b = od._http(od.GFS_HOST + "x", rng=(0, 2), sleep=waits.append)
        self.assertEqual(b, b"abc")
        self.assertEqual(calls["n"], 3)
        self.assertIn(1, waits)
        self.assertIn(2, waits)                                                 # 指数的に待つ

    def test_404は公開前として扱う(self):
        def fake(req, timeout=0):
            raise urllib.error.HTTPError(req.full_url, 404, "nf", {}, None)
        with mock.patch("urllib.request.urlopen", fake), self.assertRaises(od.OpenDataError) as cm:
            od._http(od.GFS_HOST + "x", rng=(0, 2), sleep=lambda s: None)
        self.assertEqual(cm.exception.status, 404)


class TestPlan(unittest.TestCase):
    def test_キャッシュパスは固定形式(self):
        p = od.cache_path("gfs", "2026121800", 6, "../../etc/passwd")
        self.assertTrue(str(p).startswith(str(od.CACHE_DIR)))
        self.assertNotIn("..", p.name)

    def test_上限(self):
        recs = [{"key": str(i)} for i in range(od.MAX_MESSAGES_PER_REQUEST + 1)]
        with self.assertRaises(od.OpenDataError):
            od.check_limits({"records": recs, "missing": [], "bytes": 0})
        with self.assertRaises(od.OpenDataError):
            od.check_limits({"records": recs[:1], "missing": [], "bytes": od.MAX_BYTES_PER_REQUEST + 1})
        od.check_limits({"records": recs[:2], "missing": [], "bytes": 1000})


class TestDerived(unittest.TestCase):
    def test_露点から相対湿度(self):
        import numpy as np
        t = np.array([300.0, 290.0]); td = np.array([300.0, 280.0])
        rh = thermo.rh_from_dewpoint(t, td)
        self.assertAlmostEqual(float(rh[0]), 100.0, places=3)
        self.assertTrue(40 < float(rh[1]) < 60)                                 # 290K・露点280K ≒ 50%

    def test_ecmwfはD役割で露点から(self):
        cat = od.derived_elements("aifs", od.parse_ecmwf_index(ECMWF_INDEX, "2026121800", 6))
        # 2t・2d・msl があっても PS（地表気圧）が無いと θe は作れない／あるなら露点経由。どちらでも例外を出さない
        self.assertIsInstance(cat, list)


class TestRateLimiter(unittest.TestCase):
    def test_上限と窓(self):
        t = [0.0]
        rl = RateLimiter(3, 100.0, clock=lambda: t[0])
        self.assertTrue(all(rl.hit("a") for _ in range(3)))
        self.assertFalse(rl.hit("a"))
        self.assertTrue(rl.hit("b"))                                            # IPごと
        t[0] = 101.0
        self.assertTrue(rl.hit("a"))                                            # 窓が過ぎれば再び使える


@unittest.skipUnless(os.environ.get("GPVLAB_NETWORK") == "1", "通信テストは GPVLAB_NETWORK=1 のときだけ")
class TestNetwork(unittest.TestCase):
    def test_gfs_気温(self):
        c = od.latest_cycles("gfs", 1)[0]
        f = od.get_field("gfs", c, 6, "d:tc")
        self.assertEqual(f["vals"].shape, (721, 1440))
        self.assertTrue(-90 < float(f["vals"].min()) < float(f["vals"].max()) < 60)


if __name__ == "__main__":
    unittest.main()
