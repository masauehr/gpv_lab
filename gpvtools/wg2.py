"""wgrib2 を使った読み取り（WXBCの手法）。"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pandas as pd

from .config import find_wgrib2


def run_wgrib2(path, *opts: str, check: bool = True) -> str:
    """wgrib2 を実行して標準出力を返す。シェルは使わず引数リストで渡す。"""
    cmd = [str(find_wgrib2()), str(path), *opts]
    rc = subprocess.run(cmd, text=True, capture_output=True)
    if check and rc.returncode != 0:
        raise RuntimeError(f"wgrib2 失敗(code={rc.returncode}): {' '.join(cmd)}\n{rc.stdout}\n{rc.stderr}")
    return rc.stdout


def parse_inventory_line(line: str) -> dict:
    """`-s -vt [-lon lo la]` の1行を分解する（純関数。テスト対象）。

    例: 1.3:0:d=2026060100:UGRD:10 m above ground:anl::vt=2026060100:lon=139.5,lat=36.0,val=0.46979
    """
    parts = line.rstrip("\n").split(":")
    rec = {"msg": parts[0], "offset": int(parts[1]), "init": None, "var": None,
           "level": None, "step": None, "vt": None, "lon": None, "lat": None, "val": None}
    for p in parts[2:]:
        if p.startswith("d="):
            rec["init"] = p[2:]
        elif p.startswith("vt="):
            rec["vt"] = p[3:]
        elif p.startswith("lon=") and "val=" in p:
            kv = dict(x.split("=", 1) for x in p.split(","))
            rec["lon"], rec["lat"] = float(kv["lon"]), float(kv["lat"])
            rec["val"] = float(kv["val"])
    if len(parts) >= 6:
        rec["var"], rec["level"], rec["step"] = parts[3], parts[4], parts[5]
    return rec


def wgrib2_inventory(path, lonlat: tuple[float, float] | None = None,
                     match: str | None = None) -> pd.DataFrame:
    """インベントリを表にする。lonlat=(経度, 緯度) を渡すと最寄り格子点の値(val)も付く。
    match は wgrib2 の -match に渡す正規表現（例 ":(UGRD|VGRD):10 m"）。

    注意: 副メッセージ（1.N）はバイト位置が同じになる。msg 列で識別する。
    """
    opts = ["-match", match] if match else []
    opts += ["-s", "-vt"]
    if lonlat is not None:
        opts += ["-lon", str(lonlat[0]), str(lonlat[1])]
    out = run_wgrib2(path, *opts)
    rows = [parse_inventory_line(l) for l in out.splitlines() if l.strip()]
    return pd.DataFrame(rows)


def wgrib2_grid(path) -> str:
    """先頭メッセージの格子情報（-grid）をそのまま返す。格子の確認は目で読む。"""
    out = run_wgrib2(path, "-grid")
    return "\n".join(out.splitlines()[:5])
