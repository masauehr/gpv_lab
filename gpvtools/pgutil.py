"""pygrib の安全な閉じ方。

pygrib 2.1.6（確認した環境）では、`g.message(n)` や `readline()` で**途中まで読んで閉じる**と、
その後に別のファイルを開いて読んだ処理がプロセスごと異常終了する（Abort trap / Bus error）ことがある。
最後まで読み切ってから閉じれば起きないので、閉じる前に必ず読み切る。
読み切りは、ヘッダを順に進めるだけで、値の復号はしない。
"""
from __future__ import annotations

from contextlib import contextmanager


def close_grib(g) -> None:
    """残りのメッセージを読み切ってから閉じる。"""
    try:
        for _ in g:
            pass
    finally:
        g.close()


@contextmanager
def open_grib(path):
    """`with open_grib(path) as g:` で開き、抜けるとき読み切って閉じる。"""
    import pygrib

    g = pygrib.open(str(path))
    try:
        yield g
    finally:
        close_grib(g)
