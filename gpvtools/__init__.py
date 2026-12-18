"""gpvtools: GPV(GRIB2/NetCDF)の中身を確認しながら取得するための道具。

読み比べの方針: 同じGRIB2を pygrib と wgrib2 の両方で読み、突き合わせる。
pygrib が無い環境でも wgrib2 側だけで動く（比較は pygrib がある環境で）。
"""
from .config import find_wgrib2, have_pygrib
from .detect import detect_format
from .wg2 import wgrib2_inventory, wgrib2_grid
from .pg import pygrib_inventory
from .compare import compare_grib2
from .nc import inspect_netcdf, grib_to_netcdf, verify_netcdf_against_grib
from .rish import list_day, fetch_file, day_url
from .point import nearest_index, series, neighborhood, nc_series, find_messages
from . import exercises, thermo, areaplot

__all__ = [
    "find_wgrib2", "have_pygrib", "detect_format",
    "wgrib2_inventory", "wgrib2_grid", "pygrib_inventory", "compare_grib2",
    "inspect_netcdf", "grib_to_netcdf", "verify_netcdf_against_grib",
    "list_day", "fetch_file", "day_url",
    "exercises", "thermo", "areaplot", "nearest_index", "series", "neighborhood", "nc_series", "find_messages",
]
