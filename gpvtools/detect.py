"""ファイル形式の判定（拡張子ではなく先頭バイトで見る）。"""
from __future__ import annotations

from pathlib import Path


def detect_format(path) -> dict:
    """先頭バイトから形式を判定する。

    戻り値: {"format": "grib2"|"grib1"|"netcdf4"|"netcdf3"|"unknown", "size": バイト数, "detail": 説明}
    ファイル名に頼らない（.bin でも .nc でも中身で決める）。
    GRIB は先頭付近に "GRIB" があり、版番号は8バイト目。
    """
    p = Path(path)
    size = p.stat().st_size
    with open(p, "rb") as f:
        head = f.read(512)
    if head[:4] == b"\x89HDF":
        return {"format": "netcdf4", "size": size, "detail": "HDF5 (NetCDF-4)"}
    if head[:3] == b"CDF":
        ver = head[3]
        return {"format": "netcdf3", "size": size, "detail": f"NetCDF classic (version byte {ver})"}
    i = head.find(b"GRIB")
    if i >= 0 and len(head) >= i + 8:
        edition = head[i + 7]
        fmt = {1: "grib1", 2: "grib2"}.get(edition, "unknown")
        return {"format": fmt, "size": size, "detail": f"GRIB edition {edition} (先頭から{i}バイト目)"}
    return {"format": "unknown", "size": size, "detail": "既知の形式の先頭バイトに一致しない"}
