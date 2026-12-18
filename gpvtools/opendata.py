"""公開データ（NOAA GFS・ECMWF IFS/AIFS）を、必要な要素だけ範囲取得して使う（オンデマンド型の試作）。

考え方:
  * ファイル全体（GFS 0.25° は約500MB/ステップ）は取らない。インデックス（.idx / .index、数十KB）で
    メッセージの位置を調べ、必要な要素だけ HTTP の Range で取る（1要素 0.3〜0.9MB）。
  * 1メッセージ＝1ファイルとして data/cache/od/ に置く（再取得しない）。
  * 取った中身は検証する（GRIB の頭・終わり、格子の形、有効時刻）。
  * 要素は『名前』でなくインデックスの param で選ぶ。wgrib2 は ECMWF の msl を PRES、tp を tprate と表示するなど、
    名前で選ぶと取り違える（同じ時刻の 2t・mx2t3・mn2t3 が全部 TMP 2 m になる等）ため。
  * 上流への配慮: 取得先は固定の2ホストのみ（利用者はURLを指定できない）、リクエスト間に間隔、503等は待って再試行、
    1回の要求の件数・バイト数に上限、キャッシュの総量に上限。

出典・ライセンス（公開時は画面・CSV・画像に付ける）: ATTRIBUTION。
"""
from __future__ import annotations

import hashlib
import json
import re
import threading
import time
import urllib.error
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

from . import thermo
from .areaquery import ELEMENT_INFO
from .pgutil import close_grib
from .point import grid_axes

CACHE_DIR = Path(__file__).resolve().parent.parent / "data" / "cache" / "od"
USER_AGENT = "gpvlab/0.1 (open-data on-demand prototype)"
MIN_INTERVAL_S = 0.3              # 上流へのリクエストの最小間隔
MAX_RETRIES = 5                   # 503 などの再試行回数（待ち時間は 1,2,4,8 秒）
MAX_MESSAGES_PER_REQUEST = 6      # 1回の要求で取るメッセージ数の上限
MAX_BYTES_PER_REQUEST = 60_000_000  # 1回の要求で新たに取るバイト数の上限
MAX_CACHE_BYTES = 2_000_000_000   # キャッシュの総量の上限（超えたら古いものから消す）
CYCLE_RETRY_S = 300               # 公開済みサイクルの確認結果を覚えておく秒数

GFS_HOST = "https://noaa-gfs-bdp-pds.s3.amazonaws.com/"
ECMWF_HOST = "https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com/"
ALLOWED_HOSTS = (GFS_HOST, ECMWF_HOST)

ATTRIBUTION = {
    "gfs": ("出典: NOAA/NCEP 全球予報システム GFS（AWS Open Data）。NOAA が本表示・加工物を推奨・承認するものではありません。"
            "加工あり（領域の切り出し・間引き・単位換算・計算要素など）。無加工の NOAA の出力ではありません。"),
    "ifs": ("出典: ECMWF オープンデータ（IFS）、ライセンス CC BY 4.0（https://creativecommons.org/licenses/by/4.0/）。"
            "This output is based on data and products of the European Centre for Medium-Range Weather Forecasts (ECMWF). "
            "加工あり（領域の切り出し・間引き・単位換算・計算要素など）。"),
    "aifs": ("出典: ECMWF オープンデータ（AIFS）、ライセンス CC BY 4.0（https://creativecommons.org/licenses/by/4.0/）。"
             "This output is based on data and products of the European Centre for Medium-Range Weather Forecasts (ECMWF). "
             "加工あり（領域の切り出し・間引き・単位換算・計算要素など）。"),
}

MODELS = {
    "gfs": {"label": "NOAA GFS 0.25°", "steps": list(range(0, 121, 3)), "grid": (721, 1440)},
    "ifs": {"label": "ECMWF IFS 0.25°（オープンデータ）", "steps": list(range(0, 145, 3)) + list(range(150, 241, 6)), "grid": (721, 1440)},
    "aifs": {"label": "ECMWF AIFS 0.25°（オープンデータ）", "steps": list(range(0, 241, 6)), "grid": (721, 1440)},
}

# ECMWF の param → (日本語名, 単位)。未登録は param をそのまま出す。
ECMWF_INFO = {
    "2t": ("2 m 気温", "K"), "2d": ("2 m 露点", "K"), "10u": ("10 m 風 東西成分", "m/s"), "10v": ("10 m 風 南北成分", "m/s"),
    "100u": ("100 m 風 東西成分", "m/s"), "100v": ("100 m 風 南北成分", "m/s"), "10fg": ("10 m 突風（直近の最大）", "m/s"),
    "msl": ("海面更正気圧", "Pa"), "sp": ("地上気圧", "Pa"), "skt": ("地表面温度", "K"),
    "tcc": ("全雲量", "0-1"), "lcc": ("下層雲量", "0-1"), "mcc": ("中層雲量", "0-1"), "hcc": ("上層雲量", "0-1"),
    "tp": ("総降水量（積算）", "m"), "cp": ("対流性降水量（積算）", "m"), "sf": ("降雪量（積算）", "m"),
    "ssrd": ("下向き短波放射（積算）", "J/m2"), "strd": ("下向き長波放射（積算）", "J/m2"), "ssr": ("正味短波放射（積算）", "J/m2"),
    "str": ("正味長波放射（積算）", "J/m2"), "ttr": ("大気上端の長波放射（積算）", "J/m2"),
    "tcwv": ("可降水量", "kg/m2"), "tcw": ("全水分量", "kg/m2"), "sd": ("積雪水当量", "m"),
    "gh": ("ジオポテンシャル高度", "gpm"), "z": ("ジオポテンシャル", "m2/s2"), "t": ("気温", "K"),
    "u": ("風 東西成分", "m/s"), "v": ("風 南北成分", "m/s"), "w": ("鉛直p速度", "Pa/s"), "q": ("比湿", "kg/kg"),
    "r": ("相対湿度", "%"), "d": ("発散", "1/s"), "vo": ("渦度", "1/s"), "mucape": ("最大不安定CAPE", "J/kg"),
    "mx2t3": ("2 m 気温の直近3時間の最高", "K"), "mn2t3": ("2 m 気温の直近3時間の最低", "K"),
}
# 区間の値（積算・最大・最小）の param。有効時刻は区間の終わり。
ECMWF_INTERVAL = {"tp", "cp", "sf", "ssr", "ssrd", "str", "strd", "ttr", "ewss", "nsss", "ro", "rowe", "mx2t3", "mn2t3", "10fg", "lsp"}

# GFS の level のうち、地図に使える面だけを出す（hybrid level 等は除く）
_GFS_LEVEL_OK = re.compile(r"^(\d+(\.\d+)? mb|\d+ m above ground|surface|mean sea level|entire atmosphere( \(considered as a single layer\))?)$")
_GFS_INTERVAL = re.compile(r"acc|ave|min|max")

# 計算要素の材料（役割 → 各モデルでの (param, level)）。ECMWF は相対湿度が無く露点から作る。
ROLES = {
    "gfs": {"T": ("TMP", "2 m above ground"), "RH": ("RH", "2 m above ground"), "PS": ("PRES", "surface"), "PM": ("PRMSL", "mean sea level")},
    "ecmwf": {"T": ("2t", "sfc"), "D": ("2d", "sfc"), "PS": ("sp", "sfc"), "PM": ("msl", "sfc")},
}
DERIVED_LABEL = {"d:tc": ("気温 [℃]（2 m 気温をKから換算）※計算", "℃"),
                 "d:thetae": ("相当温位 [K]（2 m 気温・湿度・地上気圧から）※計算", "K"),
                 "d:zest": ("推定地形高度 [m]（海面気圧と地上気圧から。目安）※計算", "m")}


class OpenDataError(Exception):
    """取得・検証の失敗（利用者に見せてよい日本語の文）。"""

    def __init__(self, msg, status=502):
        super().__init__(msg)
        self.status = status


# ------------------------------------------------------------------ 入力の検証・URL
_CYCLE_RE = re.compile(r"^\d{8}(00|06|12|18)$")


def family(model: str) -> str:
    return "gfs" if model == "gfs" else "ecmwf"


def make_fid(model, cycle, step) -> str:
    return f"od~{model}~{cycle}~{step}"


def parse_fid(fid: str, now: datetime | None = None):
    """'od~gfs~2026121800~6' を検証して (model, cycle, step) にする。許可しない値は OpenDataError(400)。"""
    parts = str(fid).split("~")
    if len(parts) != 4 or parts[0] != "od":
        raise OpenDataError("オンデマンドのデータ指定が不正です", 400)
    _, model, cycle, step = parts
    if model not in MODELS:
        raise OpenDataError("未対応のモデルです", 400)
    if not _CYCLE_RE.match(cycle):
        raise OpenDataError("サイクルは YYYYMMDDHH（00/06/12/18 UTC）で指定してください", 400)
    try:
        step = int(step)
    except ValueError:
        raise OpenDataError("予報時間が不正です", 400)
    if step not in MODELS[model]["steps"]:
        raise OpenDataError(f"この予報時間は対象外です（{MODELS[model]['label']}: {MODELS[model]['steps'][0]}〜{MODELS[model]['steps'][-1]} 時間）", 400)
    now = now or datetime.now(timezone.utc)
    t = datetime.strptime(cycle, "%Y%m%d%H").replace(tzinfo=timezone.utc)
    if t > now:
        raise OpenDataError("未来のサイクルです", 400)
    if now - t > timedelta(days=30):
        raise OpenDataError("30日より前のサイクルは対象外です（公開データの保存期間が限られるため）", 400)
    return model, cycle, step


def vt_of(cycle: str, step: int) -> str:
    """初期時刻+予報時間の有効時刻（YYYYMMDDHH, UTC）。"""
    return (datetime.strptime(cycle, "%Y%m%d%H") + timedelta(hours=step)).strftime("%Y%m%d%H")


def data_url(model: str, cycle: str, step: int) -> tuple[str, str]:
    """(データのURL, インデックスのURL)。パスは検証済みの値からだけ組み立てる。"""
    ymd, hh = cycle[:8], cycle[8:]
    if model == "gfs":
        base = f"{GFS_HOST}gfs.{ymd}/{hh}/atmos/gfs.t{hh}z.pgrb2.0p25.f{step:03d}"
        return base, base + ".idx"
    sub = "ifs" if model == "ifs" else "aifs-single"
    base = f"{ECMWF_HOST}{ymd}/{hh}z/{sub}/0p25/oper/{ymd}{hh}0000-{step}h-oper-fc"
    return base + ".grib2", base + ".index"


def cycle_candidates(now: datetime, n: int = 8) -> list[str]:
    """現在時刻から遡った、00/06/12/18UTC のサイクル（新しい順）。"""
    t = now.astimezone(timezone.utc).replace(minute=0, second=0, microsecond=0)
    t -= timedelta(hours=t.hour % 6)
    return [(t - timedelta(hours=6 * i)).strftime("%Y%m%d%H") for i in range(n)]


# ------------------------------------------------------------------ HTTP（再試行・間隔・統計）
_HTTP_LOCK = threading.Lock()
_LAST_REQUEST = [0.0]
STATS = {"requests": 0, "retries": 0, "bytes": 0, "retry_codes": []}


def _http(url: str, rng=None, method="GET", timeout=60, sleep=time.sleep):
    """固定ホストだけに接続する。503 等は待って再試行する。HEAD は (status, headers)、GET は bytes を返す。"""
    if not url.startswith(ALLOWED_HOSTS):
        raise OpenDataError("許可していない取得先です", 400)
    headers = {"User-Agent": USER_AGENT}
    if rng is not None:
        headers["Range"] = f"bytes={rng[0]}-{'' if rng[1] is None else rng[1]}"
    last = None
    for k in range(MAX_RETRIES):
        with _HTTP_LOCK:                                    # 上流へのリクエストは間隔を空けて1つずつ
            wait = MIN_INTERVAL_S - (time.monotonic() - _LAST_REQUEST[0])
            if wait > 0:
                sleep(wait)
            _LAST_REQUEST[0] = time.monotonic()
        STATS["requests"] += 1
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers, method=method), timeout=timeout) as r:
                if method == "HEAD":
                    return r.status, r.headers
                body = r.read()
                STATS["bytes"] += len(body)
                return body
        except urllib.error.HTTPError as e:
            if method == "HEAD" and e.code in (403, 404):
                return e.code, e.headers
            if e.code in (500, 502, 503, 504):
                last = f"HTTP {e.code}"
                STATS["retries"] += 1; STATS["retry_codes"].append(e.code)
                sleep(2 ** k)
                continue
            if e.code in (403, 404):
                raise OpenDataError("このサイクル・予報時間のデータはまだ公開されていないか、期限切れです", 404)
            raise OpenDataError(f"取得先がエラーを返しました（HTTP {e.code}）")
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last = type(e).__name__
            STATS["retries"] += 1
            sleep(2 ** k)
    raise OpenDataError(f"取得先が混み合っています（{last}）。しばらくしてからもう一度お試しください", 503)


_CYCLE_CACHE: dict = {}


def latest_cycles(model: str, n: int = 4, now: datetime | None = None) -> list[str]:
    """公開済み（予報時間0のインデックスがある）サイクルを新しい順に最大 n 個。結果は数分覚えておく。"""
    now = now or datetime.now(timezone.utc)
    key = model
    hit = _CYCLE_CACHE.get(key)
    if hit and time.monotonic() - hit[0] < CYCLE_RETRY_S:
        return hit[1][:n]
    out = []
    for c in cycle_candidates(now, 8):
        status, _ = _http(data_url(model, c, 0)[1], method="HEAD")
        if status == 200:
            out.append(c)
        if len(out) >= n:
            break
    _CYCLE_CACHE[key] = (time.monotonic(), out)
    return out


# ------------------------------------------------------------------ インデックスの解析
def _clean(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s)


def parse_gfs_idx(text: str, cycle: str, step: int) -> list[dict]:
    """GFS の .idx（n:offset:d=YYYYMMDDHH:VAR:level:step:）を、メッセージの一覧にする。"""
    rows = [l.split(":") for l in text.strip().split("\n") if l.strip()]
    vt = (datetime.strptime(cycle, "%Y%m%d%H") + timedelta(hours=step)).strftime("%Y%m%d%H")
    out = []
    for i, r in enumerate(rows):
        if len(r) < 6:
            continue
        off = int(r[1])
        nxt = int(rows[i + 1][1]) if i + 1 < len(rows) else None
        param, level, stext = r[3], r[4], r[5]
        out.append({"key": f"o:{param}|{level}|{stext}", "param": param, "level": level, "variant": stext,
                    "offset": off, "length": (nxt - off) if nxt is not None else None,
                    "interval": bool(_GFS_INTERVAL.search(stext)), "vt": vt, "level_ok": bool(_GFS_LEVEL_OK.match(level))})
    return out


def parse_ecmwf_index(text: str, cycle: str, step: int) -> list[dict]:
    """ECMWF の .index（1行1JSON）を、メッセージの一覧にする。"""
    vt = (datetime.strptime(cycle, "%Y%m%d%H") + timedelta(hours=step)).strftime("%Y%m%d%H")
    out = []
    for line in text.strip().split("\n"):
        if not line.strip():
            continue
        d = json.loads(line)
        lt, lv, param = d.get("levtype", ""), d.get("levelist"), d["param"]
        level = "sfc" if lt == "sfc" else (f"{lv} hPa" if lt == "pl" else f"{lt} {lv}")
        out.append({"key": f"o:{param}|{level}|", "param": param, "level": level, "variant": "",
                    "offset": int(d["_offset"]), "length": int(d["_length"]), "interval": param in ECMWF_INTERVAL,
                    "vt": vt, "level_ok": lt in ("sfc", "pl")})
    return out


def fetch_index(model: str, cycle: str, step: int) -> list[dict]:
    """インデックスを取る（数十KB。取得済みならディスクから）。"""
    path = CACHE_DIR / model / cycle / f"f{step:03d}" / "index.txt"
    if path.exists():
        text = path.read_text(encoding="utf-8")
    else:
        text = _http(data_url(model, cycle, step)[1]).decode("utf-8")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return (parse_gfs_idx if model == "gfs" else parse_ecmwf_index)(text, cycle, step)


# ------------------------------------------------------------------ 要素の一覧
def _label(model: str, r: dict) -> tuple[str, str]:
    if model == "gfs":
        name, unit = ELEMENT_INFO.get(r["param"], (r["param"], ""))
        extra = f" ・{r['variant']}" if r["interval"] else ""
        return f"{name}（{r['param']}） {r['level']}{extra}" + (f" [{unit}]" if unit else ""), unit
    name, unit = ECMWF_INFO.get(r["param"], (r["param"], ""))
    lv = "地上" if r["level"] == "sfc" else r["level"]
    return f"{name}（{r['param']}） {lv}" + (f" [{unit}]" if unit else ""), unit


def _find(records, model, role):
    """役割（T/RH/D/PS/PM）に合うメッセージ。同じ param・levelなら、区間の値でないものを選ぶ。"""
    want = ROLES[family(model)].get(role)
    if want is None:
        return None
    c = [r for r in records if (r["param"], r["level"]) == want and not r["interval"]]
    return c[0] if c else None


def derived_elements(model: str, records: list[dict]) -> list[dict]:
    fam = family(model)
    vt = records[0]["vt"] if records else ""
    out = []
    T, PS, PM = (_find(records, model, x) for x in ("T", "PS", "PM"))
    H = _find(records, model, "RH") if fam == "gfs" else _find(records, model, "D")
    sets = {"d:tc": [T], "d:thetae": [T, H, PS], "d:zest": [T, PS, PM]}
    for key, parts in sets.items():
        if all(parts):
            label, unit = DERIVED_LABEL[key]
            roles = {"T": T["key"], "PS": PS["key"] if PS else None, "PM": PM["key"] if PM else None, "H": H["key"] if H else None}
            roles = {k: v for k, v in roles.items() if v and (k == "T" or (key == "d:thetae" and k in ("H", "PS")) or (key == "d:zest" and k in ("PS", "PM")))}
            out.append({"key": key, "var": key, "level": "", "unit": unit, "label": label, "vts": [vt], "vt_interval": [],
                        "needs": [v for v in roles.values()], "roles": roles})
    return out


def catalog(model: str, cycle: str, step: int) -> dict:
    """画面の要素一覧と同じ形（vts は1つ: 初期時刻+予報時間）。"""
    records = fetch_index(model, cycle, step)
    elements, seen = [], set()
    for r in records:
        if not r["level_ok"] or r["key"] in seen:
            continue
        seen.add(r["key"])
        label, unit = _label(model, r)
        elements.append({"key": r["key"], "var": r["param"], "level": r["level"], "unit": unit, "label": label,
                         "vts": [r["vt"]], "vt_interval": [r["vt"]] if r["interval"] else [], "needs": [r["key"]]})
    elements = derived_elements(model, records) + elements
    return {"init": cycle, "n_messages": len(records), "elements": elements, "model": model,
            "attribution": ATTRIBUTION[model]}


# ------------------------------------------------------------------ 取得（範囲取得・検証・キャッシュ）
def cache_path(model: str, cycle: str, step: int, key: str) -> Path:
    return CACHE_DIR / model / cycle / f"f{step:03d}" / (hashlib.sha1(key.encode("utf-8")).hexdigest()[:16] + ".grib2")


def plan(model: str, cycle: str, step: int, keys: list[str]) -> dict:
    """取るべきメッセージと、まだキャッシュに無いもの、新たに取るバイト数を調べる（取得はしない）。"""
    records = {r["key"]: r for r in fetch_index(model, cycle, step)}
    recs = []
    for k in dict.fromkeys(keys):
        if k not in records:
            raise OpenDataError("その要素はこのデータにありません", 404)
        recs.append(records[k])
    missing = [r for r in recs if not cache_path(model, cycle, step, r["key"]).exists()]
    est = sum((r["length"] or 1_000_000) for r in missing)
    return {"records": recs, "missing": missing, "bytes": est}


def check_limits(p: dict):
    if len(p["records"]) > MAX_MESSAGES_PER_REQUEST:
        raise OpenDataError("1回の要求で取れる要素数の上限を超えています", 400)
    if p["bytes"] > MAX_BYTES_PER_REQUEST:
        raise OpenDataError("1回の要求で取れるデータ量の上限を超えています", 400)


def verify_message(path: Path, model: str, rec: dict, expected_len: int | None):
    """取った中身の検証: GRIBの頭・終わり、メッセージ長、格子の形、有効時刻（瞬間値のみ）。"""
    import pygrib

    raw = path.read_bytes()
    if raw[:4] != b"GRIB" or raw[-4:] != b"7777":
        raise OpenDataError("取得したデータがGRIB2として不完全です（頭・終わりの印が違う）")
    if expected_len is not None and len(raw) != expected_len:
        raise OpenDataError(f"取得したバイト数が違います（期待 {expected_len}・実際 {len(raw)}）")
    g = pygrib.open(str(path))
    try:
        m = g.message(1)
        shape = (m.Nj, m.Ni)
        vd = m.validDate.strftime("%Y%m%d%H")
    finally:
        close_grib(g)
    if shape != MODELS[model]["grid"]:
        raise OpenDataError(f"格子の形が想定と違います（{shape}）")
    if not rec["interval"] and vd != rec["vt"]:
        raise OpenDataError(f"有効時刻が想定と違います（{vd} ≠ {rec['vt']}）")


def ensure(model: str, cycle: str, step: int, keys: list[str]) -> dict[str, Path]:
    """keys のメッセージをキャッシュに用意する。戻り値は key → ファイルのパス。"""
    p = plan(model, cycle, step, keys)
    check_limits(p)
    data_u, _ = data_url(model, cycle, step)
    for r in p["missing"]:
        a = r["offset"]
        b = None if r["length"] is None else a + r["length"] - 1
        body = _http(data_u, (a, b))
        dst = cache_path(model, cycle, step, r["key"])
        dst.parent.mkdir(parents=True, exist_ok=True)
        part = dst.with_suffix(".part")
        part.write_bytes(body)
        try:
            verify_message(part, model, r, r["length"])
        except Exception:
            part.unlink(missing_ok=True)
            raise
        part.replace(dst)
    if p["missing"]:
        prune()
    return {r["key"]: cache_path(model, cycle, step, r["key"]) for r in p["records"]}


def prune(max_bytes: int = MAX_CACHE_BYTES):
    """キャッシュの総量が上限を超えたら、古いものから消す。"""
    files = [f for f in CACHE_DIR.rglob("*") if f.is_file()]
    total = sum(f.stat().st_size for f in files)
    for f in sorted(files, key=lambda f: f.stat().st_mtime):
        if total <= max_bytes:
            break
        total -= f.stat().st_size
        f.unlink(missing_ok=True)


# ------------------------------------------------------------------ 読み取り
def read_single(path: Path):
    """1メッセージのファイルを読む。戻り値: (緯度[], 経度[], 値[Nj,Ni])。値の並びはファイルのまま（北→南）。"""
    import pygrib

    g = pygrib.open(str(path))
    try:
        m = g.message(1)
        la, lo = grid_axes(m)
        vals = np.ma.filled(np.ma.asarray(m.values, dtype="float64"), np.nan)
    finally:
        close_grib(g)
    return la, lo, vals


def get_field(model: str, cycle: str, step: int, key: str, cat: dict | None = None) -> dict:
    """要素 key の全域の格子値（areaquery.get_field と同じ形の dict）。計算要素は材料を取って計算する。"""
    cat = cat or catalog(model, cycle, step)
    el = next((e for e in cat["elements"] if e["key"] == key), None)
    if el is None:
        raise OpenDataError("その要素はこのデータにありません", 404)
    paths = ensure(model, cycle, step, el["needs"])
    if not key.startswith("d:"):
        la, lo, vals = read_single(paths[key])
        short = el["label"].split("）")[0] + "）"
        return {"la": la, "lo": lo, "vals": vals, "label": el["label"].split(" [")[0], "short": short, "unit": el["unit"]}
    fields = {role: read_single(paths[k]) for role, k in el["roles"].items()}
    la, lo, T = fields["T"]
    if key == "d:tc":
        vals, short = T - 273.15, "気温"
    elif key == "d:thetae":
        H = fields["H"][2]
        rh = H if family(model) == "gfs" else thermo.rh_from_dewpoint(T, H)
        vals, short = thermo.theta_e_k(fields["PS"][2] / 100, T, rh), "相当温位"
    else:
        vals, short = thermo.terrain_height_est_m(T, fields["PS"][2] / 100, fields["PM"][2] / 100), "推定地形高度"
    return {"la": la, "lo": lo, "vals": vals, "label": short, "short": short, "unit": el["unit"]}
