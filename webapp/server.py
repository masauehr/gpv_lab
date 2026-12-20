"""領域の数値を表示・画像確認・CSVダウンロードするローカルWebアプリ（標準ライブラリのサーバー）。

起動:  conda の met_env_310 で
    python -m webapp.server            # http://127.0.0.1:8797/
    python -m webapp.server --port 8800 --data-dir /path/to/grib2

- 手元のGRIB2を pygrib・wgrib2 で読む。公開サーバー向けではない（127.0.0.1 のみで待ち受ける）。
- オンデマンド（試作）: NOAA GFS・ECMWF IFS/AIFS を、必要な要素だけ範囲取得して使う（gpvtools/opendata.py）。
  取得先は固定の公開バケット2つだけ。
- 京大RISH（MSM・GSM など・研究/教育目的）の取得: 画面の「京大RISHから取得」。その日の索引に載るファイルだけを data/raw へ取る
  （1ファイル1GBまで・空き5GB確保・1時間10回・1件ずつ裏で実行。通勤時間帯16:50〜19:30は注意を表示）。`--no-rish` で無効。1要素 0.3〜0.9MB。`--no-opendata` で無効化、`--od-rate N` で IP別の取得回数（1時間あたり）を変更。
- ファイルはパスでなく id で指定する（一覧に出たものしか読めない）。
- pygrib・matplotlib は並行に使うと不安定なので、処理は1つずつ（ロック）。
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import shutil
import threading
import time
import urllib.error
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, quote, urlparse

from gpvtools import areaquery as aq
from gpvtools import areaplot as ap
from gpvtools import opendata as od
from gpvtools import rish
from gpvtools import timeseries
from gpvtools import units

ROOT = Path(__file__).resolve().parent.parent
STATIC = Path(__file__).resolve().parent / "static"
LOCK = threading.Lock()
CMAPS = ("turbo", "viridis", "coolwarm", "terrain", "Blues", "YlOrRd")


def default_data_dirs() -> list[Path]:
    """データの探し先。環境変数 GPVLAB_DATA_DIRS（: 区切り）があればそれ、無ければ data/raw と手元のWXBC配布分。"""
    env = os.environ.get("GPVLAB_DATA_DIRS")
    if env:
        return [Path(p) for p in env.split(":") if p]
    return [ROOT / "data" / "raw", Path.home() / "WXBC" / "jmadata"]


RAW_DIR = ROOT / "data" / "raw"
RISH_NAME_RE = re.compile(r"^[A-Za-z0-9_.\-]+_grib2\.bin$")
RISH_MAX_BYTES = 1_000_000_000            # 1ファイルの上限（これを超えるものは取らない）
RISH_MIN_FREE = 5_000_000_000             # 取得後に空きを5GB以上残す
QUIET_JST = ((16, 50), (19, 30))          # 通勤でMacのネットが切れる時間帯（手動の取得は止めず、画面で注意するだけ）


def in_quiet_hours(now: dt.datetime | None = None) -> bool:
    """JST の 16:50〜19:30 なら True。"""
    now = now or dt.datetime.now(dt.timezone(dt.timedelta(hours=9)))
    hm = (now.hour, now.minute)
    return QUIET_JST[0] <= hm < QUIET_JST[1]


class RishJob:
    """京大RISHからの取得を1つずつ裏で行う（画面は経過を見に来る）。"""

    def __init__(self):
        self.lock = threading.Lock()
        self.state = {"state": "idle"}

    def snapshot(self) -> dict:
        with self.lock:
            st = dict(self.state)
        if st.get("state") == "running":
            part = RAW_DIR / (st["name"] + ".part")
            done = RAW_DIR / st["name"]
            st["verifying"] = done.exists()     # 受信が終わり .part から改名された後は、検査（SHA-256）中
            if st["verifying"]:
                st["done_bytes"] = done.stat().st_size
            else:
                st["done_bytes"] = part.stat().st_size if part.exists() else 0
        return st

    def start(self, url: str, name: str, size: int | None) -> bool:
        with self.lock:
            if self.state.get("state") == "running":
                return False
            self.state = {"state": "running", "name": name, "size": size, "started": time.time()}
        threading.Thread(target=self._run, args=(url, name), daemon=True).start()
        return True

    def _run(self, url: str, name: str):
        try:
            rec = rish.fetch_file(url, RAW_DIR, manifest=RAW_DIR / "fetch_manifest.jsonl", sleep_sec=0)
            st = {"state": "done" if rec["status"] in ("ok", "skip(既存)") else "error", "name": name, "result": rec}
        except Exception as e:                  # 想定外。内容は画面に出す
            st = {"state": "error", "name": name, "result": {"status": f"{type(e).__name__}: {e}"}}
        with self.lock:
            self.state = st


class RateLimiter:
    """IP別の取得回数の制限（直近 window 秒に max_events 回まで）。上流への取得が実際に起きる要求にだけ使う。"""

    def __init__(self, max_events: int = 30, window: float = 3600.0, clock=time.monotonic):
        self.max_events, self.window, self.clock = max_events, window, clock
        self.events: dict[str, list[float]] = {}

    def hit(self, ip: str) -> bool:
        """1回数える。上限を超えるなら False（数えない）。"""
        now = self.clock()
        ev = [t for t in self.events.get(ip, []) if now - t < self.window]
        ok = len(ev) < self.max_events
        if ok:
            ev.append(now)
        self.events[ip] = ev
        return ok


class ApiError(Exception):
    def __init__(self, msg, status=400):
        super().__init__(msg)
        self.status = status


class Handler(BaseHTTPRequestHandler):
    data_dirs: list[Path] = []
    opendata = True
    rish_enabled = True
    limiter = RateLimiter()
    rish_limiter = RateLimiter(10)
    rish_job = RishJob()
    server_version = "gpvlab/1"

    # ---- 共通
    def log_message(self, fmt, *args):      # 標準エラーへの1行ログ（アクセスログは静かに）
        pass

    def _send(self, status, body: bytes, ctype: str, extra=None):
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        self.wfile.write(body)

    def _json(self, obj, status=200):
        self._send(status, json.dumps(obj, ensure_ascii=False, allow_nan=False).encode("utf-8"), "application/json; charset=utf-8")

    # ---- 入力の取り出し
    def _q(self, name, default=None, required=True):
        v = self.query.get(name, [None])[0]
        if v is None or v == "":
            if default is not None:
                return default
            if required:
                raise ApiError(f"パラメータ {name} がありません")
        return v

    def _file(self):
        files = aq.list_files(self.data_dirs)
        try:
            return aq.resolve_file(files, self._q("file"))
        except KeyError as e:
            raise ApiError(str(e), 404)

    def _source(self):
        """('local', Path) または ('od', (model, cycle, step))。オンデマンドの指定はここで検証する。"""
        fid = self._q("file")
        if fid.startswith("od~"):
            if not self.opendata:
                raise ApiError("オンデマンド取得は無効です", 403)
            try:
                return "od", od.parse_fid(fid)
            except od.OpenDataError as e:
                raise ApiError(str(e), e.status)
        return "local", self._file()

    def _od_field(self, src, key, vt):
        """オンデマンドの要素を読む。上流への取得が要る（キャッシュに無い）ときだけ、回数制限を数える。"""
        model, cycle, step = src
        want_vt = od.vt_of(cycle, step)
        if vt != want_vt:
            raise ApiError(f"このデータの有効時刻は {want_vt} です")
        cat = od.catalog(model, cycle, step)
        el = next((e for e in cat["elements"] if e["key"] == key), None)
        if el is None:
            raise ApiError("その要素はこのデータにありません", 404)
        p = od.plan(model, cycle, step, el["needs"])
        od.check_limits(p)
        if p["missing"] and not self.limiter.hit(self.client_address[0]):
            raise ApiError("取得回数の上限に達しました。しばらく待ってからもう一度お試しください（同じ要素は取得済みなら何度でも使えます）", 429)
        return od.get_field(model, cycle, step, key, cat)

    def _name(self, src) -> str:
        if src[0] == "local":
            return src[1].name
        model, cycle, step = src[1]
        return f"{od.MODELS[model]['label']} {cycle[:8]} {cycle[8:]}UTC +{step}h"

    def _box(self):
        try:
            return aq.parse_box(self._q("w"), self._q("e"), self._q("s"), self._q("n"))
        except ValueError as e:
            raise ApiError(str(e))

    def _field_and_region(self):
        src, key, vt = self._source(), self._q("key"), self._q("vt")
        if not (vt.isdigit() and len(vt) == 10):
            raise ApiError("vt は YYYYMMDDHH（UTC）で指定してください")
        box = self._box()
        try:
            raw = self._od_field(src[1], key, vt) if src[0] == "od" else aq.get_field(src[1], key, vt)
            fld = aq.extend_for_box(units.display_field(raw), box)
            lab, lob, vb = aq.region_arrays(fld, box)
        except (ValueError, KeyError) as e:
            raise ApiError(str(e))
        return src, key, vt, box, fld, (lab, lob, vb)

    def _attribution(self, src):
        """出典・ライセンス（オンデマンドの公開データでは必須。ローカルのファイルは None）。"""
        return od.ATTRIBUTION[src[1][0]] if src[0] == "od" else None

    def _point_latlon(self):
        try:
            lat, lon = float(self._q("lat")), float(self._q("lon"))
        except ValueError:
            raise ApiError("緯度・経度は数値で指定してください")
        if not (-90 <= lat <= 90 and -180 <= lon <= 360):
            raise ApiError("緯度は -90〜90、経度は -180〜360 で指定してください")
        return lat, lon

    def _step(self):
        """間引き幅。省略・auto なら None（自動）。"""
        v = self._q("step", "auto")
        if v == "auto":
            return None
        try:
            k = int(v)
        except ValueError:
            raise ApiError("step は auto か整数で指定してください")
        if not 1 <= k <= 1000:
            raise ApiError("step は 1〜1000 で指定してください")
        return k

    def _meta(self, src, key, vt, box, fld):
        j = aq.vt_labels(vt)
        m = {"file": self._name(src), "element": fld["label"], "unit": fld["unit"], "valid_time_utc": j["utc"],
             "valid_time_jst": j["jst"], "region_w_e_s_n": ",".join(f"{x:g}" for x in box),
             "note": "値はGRIB2の格子点の値（気温は℃・気圧はhPaに換算。ほかは計算要素を除き換算なし）。格子は北→南・西→東"}
        att = self._attribution(src)
        if att:
            m["source_and_license"] = att
        return m

    # ---- ルート
    def do_GET(self):
        u = urlparse(self.path)
        self.query = parse_qs(u.query)
        try:
            if u.path in ("/", "/index.html"):
                return self._send(200, (STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
            if u.path.startswith("/api/rish/"):
                return self._rish(u.path, "GET")
            if u.path.startswith("/api/"):
                with LOCK:
                    return self._api(u.path)
            raise ApiError("not found", 404)
        except ApiError as e:
            self._json({"error": str(e)}, e.status)
        except od.OpenDataError as e:
            self._json({"error": str(e)}, e.status)
        except Exception as e:                  # 想定外。内容は画面に出す（手元用のため）
            self._json({"error": f"{type(e).__name__}: {e}"}, 500)

    def do_POST(self):
        u = urlparse(self.path)
        self.query = parse_qs(u.query)
        try:
            # 他サイトのページから localhost へ送らせる攻撃（CSRF）を防ぐ: 独自ヘッダ必須（別オリジンはプリフライトで止まる）
            if self.headers.get("X-GPVLab") != "1":
                raise ApiError("不正な要求です", 403)
            if u.path.startswith("/api/rish/"):
                return self._rish(u.path, "POST")
            raise ApiError("not found", 404)
        except ApiError as e:
            self._json({"error": str(e)}, e.status)
        except Exception as e:
            self._json({"error": f"{type(e).__name__}: {e}"}, 500)

    # ---- 京大RISH（MSM・GSMなど）の一覧・取得
    def _rish_date(self) -> dt.date:
        try:
            d = dt.date.fromisoformat(self._q("date"))
        except ValueError:
            raise ApiError("date は YYYY-MM-DD で指定してください")
        today = dt.datetime.now(dt.timezone.utc).date()
        if d > today or (today - d).days > 400:
            raise ApiError("日付は直近400日以内（今日まで）で指定してください")
        return d

    def _rish_name(self, d: dt.date) -> str:
        """ファイル名は、その日の索引に載っているものだけを受け付ける（任意のURLは取らない）。"""
        name = self._q("name")
        if not RISH_NAME_RE.match(name):
            raise ApiError("ファイル名が不正です")
        try:
            names = rish.list_day(d)
        except Exception as e:
            raise ApiError(f"RISHの索引を読めませんでした（{type(e).__name__}）", 502)
        if name not in names:
            raise ApiError("その日の索引にないファイルです", 404)
        return name

    def _rish(self, path, method):
        if not self.rish_enabled:
            raise ApiError("RISHからの取得は無効です", 403)
        if path == "/api/rish/list" and method == "GET":
            d = self._rish_date()
            try:
                names = rish.list_day(d)
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    return self._json({"files": [], "message": "この日の索引はまだ公開されていないか、ありません"})
                raise ApiError(f"RISHがエラーを返しました（HTTP {e.code}）", 502)
            except Exception as e:
                raise ApiError(f"RISHに接続できませんでした（{type(e).__name__}）", 502)
            return self._json({"files": [{"name": n, "downloaded": (RAW_DIR / n).exists()} for n in names]})
        if path == "/api/rish/info" and method == "GET":
            d = self._rish_date(); name = self._rish_name(d)
            try:
                size = rish.head_size(rish.day_url(d) + name)
            except Exception as e:
                raise ApiError(f"サイズを確認できませんでした（{type(e).__name__}）", 502)
            free = shutil.disk_usage(ROOT).free
            return self._json({"name": name, "size": size, "downloaded": (RAW_DIR / name).exists(), "free_bytes": free,
                               "quiet": in_quiet_hours(), "max_bytes": RISH_MAX_BYTES})
        if path == "/api/rish/status" and method == "GET":
            return self._json(self.rish_job.snapshot())
        if path == "/api/rish/fetch" and method == "POST":
            d = self._rish_date(); name = self._rish_name(d)
            if (RAW_DIR / name).exists():
                return self._json({"state": "done", "name": name, "result": {"status": "skip(既存)"}})
            url = rish.day_url(d) + name
            try:
                size = rish.head_size(url)
            except Exception as e:
                raise ApiError(f"サイズを確認できませんでした（{type(e).__name__}）", 502)
            if size and size > RISH_MAX_BYTES:
                raise ApiError(f"1ファイルの上限（{RISH_MAX_BYTES // 10**6} MB）を超えています（{size // 10**6} MB）", 400)
            if size and shutil.disk_usage(ROOT).free - size < RISH_MIN_FREE:
                raise ApiError("ディスクの空きが足りないため取得しません", 507)
            if not self.rish_limiter.hit(self.client_address[0]):
                raise ApiError("取得回数の上限に達しました（1時間に10回まで）。しばらく待ってください", 429)
            if not self.rish_job.start(url, name, size):
                raise ApiError("ほかのファイルを取得中です。終わるまでお待ちください", 409)
            return self._json(self.rish_job.snapshot())
        raise ApiError("not found", 404)

    def _api(self, path):
        if path == "/api/files":
            files = aq.list_files(self.data_dirs)
            return self._json({"files": [{k: r[k] for k in ("id", "name", "size_mb")} for r in files]})
        if path == "/api/regions":
            return self._json({"regions": [{"name": k, "box": list(v["box"])} for k, v in ap.REGIONS.items()]})
        if path == "/api/od/models":
            if not self.opendata:
                return self._json({"models": []})
            return self._json({"models": [{"model": k, "label": v["label"], "steps": v["steps"], "attribution": od.ATTRIBUTION[k]}
                                          for k, v in od.MODELS.items()]})
        if path == "/api/od/cycles":
            if not self.opendata:
                raise ApiError("オンデマンド取得は無効です", 403)
            model = self._q("model")
            if model not in od.MODELS:
                raise ApiError("未対応のモデルです")
            return self._json({"cycles": od.latest_cycles(model, 4)})
        if path == "/api/catalog":
            src = self._source()
            cat = od.catalog(*src[1]) if src[0] == "od" else aq.element_catalog(src[1])
            cat = dict(cat, elements=[units.display_element(e) for e in cat["elements"]])   # 写し（元の一覧は使い回される）
            for e in cat["elements"]:
                iv = set(e.get("vt_interval", []))
                e["vt_labels"] = [dict(aq.vt_labels(v), interval=(v in iv)) for v in e["vts"]]
            return self._json(cat)
        if path == "/api/area":
            p, key, vt, box, fld, (lab, lob, vb) = self._field_and_region()
            st = aq.region_stats(lab, lob, vb)                 # 統計は間引かず、領域の全格子で計算
            k = aq.table_step(len(lab), len(lob), self._step())
            tl, to, tv = aq.thin(lab, lob, vb, k)
            out = {"meta": self._meta(p, key, vt, box, fld), "stats": st, "step": k, "n_shown": int(tv.size),
                   "lat": [float(x) for x in tl], "lon": [float(x) for x in to], "values": None,
                   "values_omitted": tv.size > aq.MAX_AREA_JSON_CELLS}
            if not out["values_omitted"]:
                out["values"] = aq.to_json_values(tv)
            return self._json(out)
        if path == "/api/image.png":
            p, key, vt, box, fld, _ = self._field_and_region()
            cmap = self._q("cmap", "turbo")
            if cmap not in CMAPS:
                raise ApiError("cmap が不正です")
            j = aq.vt_labels(vt)
            title = f"{fld['label']}  有効時刻 {j['utc']}（{j['jst']}）"
            return self._send(200, aq.render_png(fld, box, title, cmap, self._step(), self._attribution(p)), "image/png")
        if path == "/api/csv":
            p, key, vt, box, fld, (lab, lob, vb) = self._field_and_region()
            fmt = self._q("format", "long")
            if fmt not in ("long", "matrix"):
                raise ApiError("format は long か matrix")
            force_meta = self._attribution(p) is not None        # 出典・ライセンスの表示が必要なデータは、メタ情報行を必ず付ける
            meta = self._meta(p, key, vt, box, fld) if (force_meta or self._q("meta", "0") == "1") else None
            if self._q("thin", "0") == "1":                    # 画面と同じ間引きで出す（既定は全格子）
                k = aq.table_step(len(lab), len(lob), self._step())
                lab, lob, vb = aq.thin(lab, lob, vb, k)
                if meta is not None:
                    meta["thinning"] = f"{k}格子おき（格子点そのものの値。平均ではない）"
            text = aq.to_csv(lab, lob, vb, fmt, meta)
            safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in units.hpa_text(key).replace("g:", "").replace("d:", "d_").replace("o:", ""))[:60]
            name = f"gpv_{safe}_{vt}_{fmt}.csv"
            return self._send(200, text.encode("utf-8"), "text/csv; charset=utf-8",
                              {"Content-Disposition": f"attachment; filename=\"{name}\"; filename*=UTF-8''{quote(name)}"})
        if path == "/api/series":                       # 手元のファイルの地点時系列（続きのファイルもつなぐ）
            src, key, (lat, lon) = self._source(), self._q("key"), self._point_latlon()
            if src[0] != "local":
                raise ApiError("オンデマンドは /api/point で1時刻ずつ取得します")
            paths = [src[1]]
            if self._q("siblings", "1") == "1":
                paths = timeseries.sibling_files([f["path"] for f in aq.list_files(self.data_dirs)], src[1])
            try:
                return self._json(timeseries.local_series(paths, key, lat, lon))
            except (ValueError, KeyError) as e:
                raise ApiError(str(e))
        if path == "/api/point":                        # オンデマンドの1時刻分の地点値（時系列は画面が繰り返し呼ぶ）
            src, key, (lat, lon) = self._source(), self._q("key"), self._point_latlon()
            if src[0] != "od":
                raise ApiError("手元のファイルは /api/series を使います")
            model, cycle, step = src[1]
            want = key.split("|")[:2]                    # 予報時間ごとに末尾が変わるので、要素と高さで突き合わせる
            elements = od.catalog(model, cycle, step)["elements"]
            el = next((e for e in elements if e["key"] == key), None)
            if el is None:
                el = next((e for e in elements if e["key"].split("|")[:2] == want), None)
            if el is None:
                return self._json({"missing": True})
            vt = od.vt_of(cycle, step)
            try:
                fld = units.display_field(self._od_field(src[1], el["key"], vt))
                pv = timeseries.point_value(fld, lat, lon)
            except (ValueError, KeyError) as e:
                raise ApiError(str(e))
            return self._json(dict(aq.vt_labels(vt), label=fld["label"], unit=fld["unit"], value=pv["value"],
                                   grid={k: pv[k] for k in ("lat", "lon", "distance_km")},
                                   attribution=od.ATTRIBUTION[model]))
        if path == "/api/placement":
            src, vt, box = self._source(), self._q("vt"), self._box()
            try:
                if src[0] == "local":
                    return self._json(aq.placement(src[1], vt, box))
                cat = od.catalog(*src[1])
                if not any(e["key"] == "d:zest" for e in cat["elements"]):
                    return self._json({"available": False, "message": "このデータでは推定地形高度が作れないため、位置の確認はできません。"})
                return self._json(aq.placement_from_field(self._od_field(src[1], "d:zest", vt), box))
            except (ValueError, KeyError) as e:
                raise ApiError(str(e))
        raise ApiError("not found", 404)


def make_server(host="127.0.0.1", port=8797, data_dirs=None, opendata=True, od_rate=120, rish_enabled=True) -> ThreadingHTTPServer:
    H = type("H", (Handler,), {"data_dirs": [Path(d) for d in (data_dirs or default_data_dirs())],
                               "opendata": opendata, "limiter": RateLimiter(od_rate),
                               "rish_enabled": rish_enabled, "rish_limiter": RateLimiter(10), "rish_job": RishJob()})
    return ThreadingHTTPServer((host, port), H)


def main():
    ap_ = argparse.ArgumentParser(description="領域の数値を表示・CSV出力するローカルWebアプリ")
    ap_.add_argument("--port", type=int, default=8797)
    ap_.add_argument("--data-dir", action="append", help="GRIB2を探すフォルダ（複数指定可。省略時は data/raw と ~/WXBC/jmadata）")
    ap_.add_argument("--no-opendata", action="store_true", help="オンデマンド取得（公開データの範囲取得）を無効にする")
    ap_.add_argument("--od-rate", type=int, default=120, help="IP別の、上流への取得を伴う要求の回数（1時間あたり）")
    ap_.add_argument("--no-rish", action="store_true", help="京大RISHからの取得（MSM・GSMなど）を無効にする")
    a = ap_.parse_args()
    srv = make_server(port=a.port, data_dirs=a.data_dir, opendata=not a.no_opendata, od_rate=a.od_rate, rish_enabled=not a.no_rish)
    print(f"http://127.0.0.1:{a.port}/  （終了は Ctrl+C）  データ: {', '.join(map(str, srv.RequestHandlerClass.data_dirs))}")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
