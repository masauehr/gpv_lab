"""領域の数値を表示・画像確認・CSVダウンロードするローカルWebアプリ（標準ライブラリのサーバー）。

起動:  conda の met_env_310 で
    python -m webapp.server            # http://127.0.0.1:8797/
    python -m webapp.server --port 8800 --data-dir /path/to/grib2

- 手元のGRIB2を pygrib・wgrib2 で読む。公開サーバー向けではない（127.0.0.1 のみで待ち受ける）。
- ファイルはパスでなく id で指定する（一覧に出たものしか読めない）。
- pygrib・matplotlib は並行に使うと不安定なので、処理は1つずつ（ロック）。
"""
from __future__ import annotations

import argparse
import json
import os
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, quote, urlparse

from gpvtools import areaquery as aq
from gpvtools import areaplot as ap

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


class ApiError(Exception):
    def __init__(self, msg, status=400):
        super().__init__(msg)
        self.status = status


class Handler(BaseHTTPRequestHandler):
    data_dirs: list[Path] = []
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

    def _box(self):
        try:
            return aq.parse_box(self._q("w"), self._q("e"), self._q("s"), self._q("n"))
        except ValueError as e:
            raise ApiError(str(e))

    def _field_and_region(self):
        path, key, vt = self._file(), self._q("key"), self._q("vt")
        if not (vt.isdigit() and len(vt) == 10):
            raise ApiError("vt は YYYYMMDDHH（UTC）で指定してください")
        box = self._box()
        try:
            fld = aq.extend_for_box(aq.get_field(path, key, vt), box)
            lab, lob, vb = aq.region_arrays(fld, box)
        except (ValueError, KeyError) as e:
            raise ApiError(str(e))
        return path, key, vt, box, fld, (lab, lob, vb)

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

    def _meta(self, path, key, vt, box, fld):
        j = aq.vt_labels(vt)
        return {"file": path.name, "element": fld["label"], "unit": fld["unit"], "valid_time_utc": j["utc"],
                "valid_time_jst": j["jst"], "region_w_e_s_n": ",".join(f"{x:g}" for x in box),
                "note": "値はGRIB2の値そのもの（計算要素を除き単位換算なし）。格子は北→南・西→東"}

    # ---- ルート
    def do_GET(self):
        u = urlparse(self.path)
        self.query = parse_qs(u.query)
        try:
            if u.path in ("/", "/index.html"):
                return self._send(200, (STATIC / "index.html").read_bytes(), "text/html; charset=utf-8")
            if u.path.startswith("/api/"):
                with LOCK:
                    return self._api(u.path)
            raise ApiError("not found", 404)
        except ApiError as e:
            self._json({"error": str(e)}, e.status)
        except Exception as e:                  # 想定外。内容は画面に出す（手元用のため）
            self._json({"error": f"{type(e).__name__}: {e}"}, 500)

    def _api(self, path):
        if path == "/api/files":
            files = aq.list_files(self.data_dirs)
            return self._json({"files": [{k: r[k] for k in ("id", "name", "size_mb")} for r in files]})
        if path == "/api/regions":
            return self._json({"regions": [{"name": k, "box": list(v["box"])} for k, v in ap.REGIONS.items()]})
        if path == "/api/catalog":
            cat = aq.element_catalog(self._file())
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
            return self._send(200, aq.render_png(fld, box, title, cmap, self._step()), "image/png")
        if path == "/api/csv":
            p, key, vt, box, fld, (lab, lob, vb) = self._field_and_region()
            fmt = self._q("format", "long")
            if fmt not in ("long", "matrix"):
                raise ApiError("format は long か matrix")
            meta = self._meta(p, key, vt, box, fld) if self._q("meta", "0") == "1" else None
            if self._q("thin", "0") == "1":                    # 画面と同じ間引きで出す（既定は全格子）
                k = aq.table_step(len(lab), len(lob), self._step())
                lab, lob, vb = aq.thin(lab, lob, vb, k)
                if meta is not None:
                    meta["thinning"] = f"{k}格子おき（格子点そのものの値。平均ではない）"
            text = aq.to_csv(lab, lob, vb, fmt, meta)
            safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in key.replace("g:", "").replace("d:", "d_"))
            name = f"gpv_{safe}_{vt}_{fmt}.csv"
            return self._send(200, text.encode("utf-8"), "text/csv; charset=utf-8",
                              {"Content-Disposition": f"attachment; filename=\"{name}\"; filename*=UTF-8''{quote(name)}"})
        if path == "/api/placement":
            p, vt, box = self._file(), self._q("vt"), self._box()
            try:
                return self._json(aq.placement(p, vt, box))
            except (ValueError, KeyError) as e:
                raise ApiError(str(e))
        raise ApiError("not found", 404)


def make_server(host="127.0.0.1", port=8797, data_dirs=None) -> ThreadingHTTPServer:
    H = type("H", (Handler,), {"data_dirs": [Path(d) for d in (data_dirs or default_data_dirs())]})
    return ThreadingHTTPServer((host, port), H)


def main():
    ap_ = argparse.ArgumentParser(description="領域の数値を表示・CSV出力するローカルWebアプリ")
    ap_.add_argument("--port", type=int, default=8797)
    ap_.add_argument("--data-dir", action="append", help="GRIB2を探すフォルダ（複数指定可。省略時は data/raw と ~/WXBC/jmadata）")
    a = ap_.parse_args()
    srv = make_server(port=a.port, data_dirs=a.data_dir)
    print(f"http://127.0.0.1:{a.port}/  （終了は Ctrl+C）  データ: {', '.join(map(str, srv.RequestHandlerClass.data_dirs))}")
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
