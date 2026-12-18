"""外部ツールの場所の解決。"""
from __future__ import annotations

import importlib.util
import os
import shutil
from pathlib import Path


def find_wgrib2() -> Path:
    """wgrib2 の実行ファイルを探す。

    優先順: 環境変数 GPVLAB_WGRIB2 → ~/WXBC/wgrib2/wgrib2 → PATH 上の wgrib2。
    見つからなければ RuntimeError。
    """
    cands = []
    env = os.environ.get("GPVLAB_WGRIB2")
    if env:
        cands.append(Path(env))
    cands.append(Path.home() / "WXBC" / "wgrib2" / "wgrib2")
    which = shutil.which("wgrib2")
    if which:
        cands.append(Path(which))
    for c in cands:
        if c.exists():
            return c
    raise RuntimeError("wgrib2 が見つかりません。GPVLAB_WGRIB2 に実行ファイルのパスを設定してください。")


def have_pygrib() -> bool:
    """pygrib が import できる環境か。"""
    return importlib.util.find_spec("pygrib") is not None
