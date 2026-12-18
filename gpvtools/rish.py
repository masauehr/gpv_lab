"""京都大学生存圏研究所(RISH)のアーカイブからの取得。標準ライブラリのみ。

URL 規則（tenkizu の download_gsm.py で使われている形）:
  {BASE}/{YYYY}/{MM}/{DD}/{ファイル名}   日ごとの索引ページに <a href> で一覧が出る。
研究・教育目的のアーカイブなので、取得間隔を空け、再取得を避ける。
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import time
import urllib.error
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

from .detect import detect_format

BASE_URL = "http://database.rish.kyoto-u.ac.jp/arch/jmadata/data/gpv/original"
HEADERS = {"User-Agent": "gpv-lab (research use)"}


def day_url(date: dt.date, base: str = BASE_URL) -> str:
    return f"{base}/{date.year:04d}/{date.month:02d}/{date.day:02d}/"


class _LinkParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links: list[str] = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            for k, v in attrs:
                if k == "href" and v:
                    self.links.append(v)


def parse_links(html: str) -> list[str]:
    """索引ページのHTMLからリンク（href）を取り出す（純関数。テスト対象）。"""
    p = _LinkParser()
    p.feed(html)
    return p.links


def list_day(date: dt.date, contains: str = "", base: str = BASE_URL, timeout: int = 30) -> list[str]:
    """その日の索引ページからファイル名を列挙する。contains で部分一致の絞り込み。

    ページ自体が無い(404)ときは空リストではなく例外にして、『未公開』と『ファイルが無い』を区別する。
    """
    req = urllib.request.Request(day_url(date, base), headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        html = r.read().decode("utf-8", errors="replace")
    names = [x for x in parse_links(html) if x.endswith(("_grib2.bin", ".nc", ".bin")) and contains in x]
    return sorted(set(names))


def head_size(url: str, timeout: int = 30) -> int | None:
    """HEAD で Content-Length を調べる（取得前のサイズ確認用）。分からなければ None。"""
    req = urllib.request.Request(url, headers=HEADERS, method="HEAD")
    with urllib.request.urlopen(req, timeout=timeout) as r:
        v = r.headers.get("Content-Length")
    return int(v) if v else None


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_file(url: str, dest_dir, manifest: str | Path | None = None, timeout: int = 120,
               sleep_sec: float = 3.0) -> dict:
    """1ファイルを取得し、検査してから確定する。

    手順: .part に書く → サイズが Content-Length と一致するか → 先頭バイトで形式判定 →
          GRIB なら wgrib2 でメッセージ数を数える → 問題なければ改名。
    問題があれば .bad に改名して残す（原因調査用。上書きしない）。
    既に同名ファイルがあれば再取得しない。結果は manifest(JSON Lines) に1行追記する。
    """
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    name = url.rsplit("/", 1)[-1]
    dest = dest_dir / name
    rec = {"time": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
           "url": url, "file": name, "status": None}
    if dest.exists():
        rec.update(status="skip(既存)", size=dest.stat().st_size)
        return _log(rec, manifest)
    part = dest.with_name(name + ".part")
    part.unlink(missing_ok=True)
    try:
        req = urllib.request.Request(url, headers=HEADERS)
        with urllib.request.urlopen(req, timeout=timeout) as r, open(part, "wb") as f:
            expected = int(r.headers.get("Content-Length") or 0)
            while chunk := r.read(1 << 20):
                f.write(chunk)
    except urllib.error.HTTPError as e:
        part.unlink(missing_ok=True)
        rec.update(status="未公開(404)" if e.code == 404 else f"HTTPエラー({e.code})")
        return _log(rec, manifest)
    except Exception as e:  # 通信断など
        part.unlink(missing_ok=True)
        rec.update(status=f"取得失敗: {type(e).__name__}")
        return _log(rec, manifest)

    size = part.stat().st_size
    rec["size"] = size
    problems = []
    if expected and size != expected:
        problems.append(f"サイズ不一致(期待{expected}/実際{size})")
    fmt = detect_format(part)
    rec["format"] = fmt["format"]
    if fmt["format"] == "unknown":
        problems.append("形式が判定できない")
    if fmt["format"] == "grib2":
        try:
            from .wg2 import run_wgrib2
            n = len([l for l in run_wgrib2(part, "-s").splitlines() if l.strip()])
            rec["messages"] = n
            if n == 0:
                problems.append("メッセージ数0")
        except Exception as e:
            problems.append(f"wgrib2で読めない: {str(e)[:80]}")
    if problems:
        bad = dest.with_name(name + ".bad")
        part.rename(bad)
        rec.update(status="検査NG", problems=problems)
    else:
        part.rename(dest)
        rec.update(status="ok", sha256=_sha256(dest))
    time.sleep(sleep_sec)
    return _log(rec, manifest)


def _log(rec: dict, manifest) -> dict:
    if manifest:
        m = Path(manifest)
        m.parent.mkdir(parents=True, exist_ok=True)
        with open(m, "a", encoding="utf-8") as f:
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")
    return rec
