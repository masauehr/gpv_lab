"""画面からの京大RISH取得（webapp/server.py の /api/rish/*）のテスト。通信せず、RISH側は模擬にする。"""
import datetime as dt
import json
import tempfile
import threading
import time
import unittest
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from unittest import mock

from webapp import server as sv

NAME = "Z__C_RJTD_20261217000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin"
DATE = (dt.datetime.now(dt.timezone.utc).date() - dt.timedelta(days=1)).isoformat()


def call(base, path, method="GET", headers=None):
    req = urllib.request.Request(base + path, method=method, headers=headers or {})
    try:
        r = urllib.request.urlopen(req)
        return r.status, json.loads(r.read())
    except urllib.error.HTTPError as e:
        return e.code, json.loads(e.read())


class TestQuietHours(unittest.TestCase):
    def test_時間帯(self):
        jst = dt.timezone(dt.timedelta(hours=9))
        f = lambda h, m: sv.in_quiet_hours(dt.datetime(2026, 12, 18, h, m, tzinfo=jst))
        self.assertFalse(f(16, 14)); self.assertTrue(f(16, 15)); self.assertTrue(f(17, 29)); self.assertFalse(f(17, 30))


class TestRishApi(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.patches = [
            mock.patch.object(sv, "RAW_DIR", Path(self.tmp.name)),
            mock.patch.object(sv, "in_quiet_hours", lambda now=None: False),
            mock.patch.object(sv.rish, "list_day", lambda d, **k: [NAME, "other_grib2.bin"]),
            mock.patch.object(sv.rish, "head_size", lambda url, **k: 1000),
        ]
        for p in self.patches:
            p.start()
        self.srv = sv.make_server(port=0, data_dirs=[self.tmp.name])
        self.base = f"http://127.0.0.1:{self.srv.server_address[1]}"
        threading.Thread(target=self.srv.serve_forever, daemon=True).start()

    def tearDown(self):
        self.srv.shutdown(); self.srv.server_close()
        for p in self.patches:
            p.stop()
        self.tmp.cleanup()

    def q(self, **kw):
        return "?" + urllib.parse.urlencode(dict(date=DATE, **kw))

    def test_一覧と情報(self):
        s, j = call(self.base, "/api/rish/list" + self.q())
        self.assertEqual(s, 200); self.assertEqual([x["name"] for x in j["files"]], [NAME, "other_grib2.bin"])
        s, j = call(self.base, "/api/rish/info" + self.q(name=NAME))
        self.assertEqual((s, j["size"]), (200, 1000))

    def test_索引に無い名前や不正な名前は拒否(self):
        for bad in ("../../etc/passwd", "x_grib2.bin", "a b_grib2.bin", "http://evil/x_grib2.bin"):
            s, _ = call(self.base, "/api/rish/info" + self.q(name=bad))
            self.assertIn(s, (400, 404), bad)

    def test_日付の検証(self):
        s, _ = call(self.base, "/api/rish/list?date=2999-01-01"); self.assertEqual(s, 400)
        s, _ = call(self.base, "/api/rish/list?date=abc"); self.assertEqual(s, 400)

    def test_postは独自ヘッダが必須(self):
        s, _ = call(self.base, "/api/rish/fetch" + self.q(name=NAME), "POST")
        self.assertEqual(s, 403)

    def test_通勤時間帯でも手動の取得はできる(self):
        with mock.patch.object(sv, "in_quiet_hours", lambda now=None: True), \
             mock.patch.object(sv.rish, "fetch_file", lambda *a, **k: {"status": "ok"}):
            s, info = call(self.base, "/api/rish/info" + self.q(name=NAME))
            self.assertTrue(info["quiet"])                                     # 注意は画面に出す
            s, _ = call(self.base, "/api/rish/fetch" + self.q(name=NAME), "POST", {"X-GPVLab": "1"})
        self.assertEqual(s, 200)

    def test_大きすぎるファイルは取らない(self):
        with mock.patch.object(sv.rish, "head_size", lambda url, **k: sv.RISH_MAX_BYTES + 1):
            s, _ = call(self.base, "/api/rish/fetch" + self.q(name=NAME), "POST", {"X-GPVLab": "1"})
        self.assertEqual(s, 400)

    def test_取得は裏で動き完了する(self):
        def fake_fetch(url, dest, manifest=None, sleep_sec=0, **k):
            time.sleep(0.3)
            (Path(dest) / NAME).write_bytes(b"x" * 10)
            return {"status": "ok", "file": NAME}
        with mock.patch.object(sv.rish, "fetch_file", fake_fetch):
            s, j = call(self.base, "/api/rish/fetch" + self.q(name=NAME), "POST", {"X-GPVLab": "1"})
            self.assertEqual((s, j["state"]), (200, "running"))
            s2, j2 = call(self.base, "/api/rish/fetch" + self.q(name=NAME), "POST", {"X-GPVLab": "1"})
            self.assertEqual(s2, 409)                                           # 取得中は2件目を受けない
            for _ in range(30):
                st = call(self.base, "/api/rish/status")[1]
                if st["state"] != "running":
                    break
                time.sleep(0.1)
        self.assertEqual(st["state"], "done")
        s, j = call(self.base, "/api/rish/info" + self.q(name=NAME))
        self.assertTrue(j["downloaded"])                                       # 取得済みと表示される

    def test_受信後の検査中は0に戻らない(self):
        job = sv.RishJob()
        job.state = {"state": "running", "name": NAME, "size": 10}
        (Path(self.tmp.name) / (NAME + ".part")).write_bytes(b"x" * 4)
        self.assertEqual((job.snapshot()["done_bytes"], job.snapshot()["verifying"]), (4, False))
        (Path(self.tmp.name) / (NAME + ".part")).rename(Path(self.tmp.name) / NAME)
        (Path(self.tmp.name) / NAME).write_bytes(b"x" * 10)
        self.assertEqual((job.snapshot()["done_bytes"], job.snapshot()["verifying"]), (10, True))

    def test_無効化(self):
        srv = sv.make_server(port=0, data_dirs=[self.tmp.name], rish_enabled=False)
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        try:
            s, _ = call(f"http://127.0.0.1:{srv.server_address[1]}", "/api/rish/list" + self.q())
            self.assertEqual(s, 403)
        finally:
            srv.shutdown(); srv.server_close()


if __name__ == "__main__":
    unittest.main()
