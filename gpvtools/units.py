"""画面・画像・CSVに出すときの単位と表記の変換。読み取り（get_field）や計算は GRIB2 の単位のまま行い、出力の直前にだけ使う。

- 気温・露点などの温度 K → ℃（相当温位などの「温位」は K のまま）
- 気圧 Pa → hPa（鉛直p速度 Pa/s はそのまま）
- 気圧面の表記 "500 mb" → "500 hPa"
"""
from __future__ import annotations

import re

_MB = re.compile(r"(\d) mb\b")


def hpa_text(text: str) -> str:
    return _MB.sub(r"\1 hPa", text)


def _rule(label: str, unit: str):
    """(換算後の単位, 換算の式)。換算しないときは (unit, None)。"""
    if unit == "K" and "温位" not in label:
        return "℃", lambda v: v - 273.15
    if unit == "Pa":
        return "hPa", lambda v: v / 100.0
    return unit, None


def display_field(fld: dict) -> dict:
    """get_field の結果を、表示用の単位・表記にした写しを返す（元は変えない）。"""
    unit, conv = _rule(fld["label"], fld["unit"])
    out = dict(fld, unit=unit)
    for k in ("label", "short"):
        if k in out:
            out[k] = hpa_text(out[k]).replace(f"[{fld['unit']}]", f"[{unit}]")
    if conv is not None:
        out["vals"] = conv(fld["vals"])
    return out


def display_element(el: dict) -> dict:
    """要素一覧の1件を表示用にした写し（key は読み取りに使うので変えない）。"""
    unit, _ = _rule(el["label"], el["unit"])
    return dict(el, unit=unit, label=hpa_text(el["label"]).replace(f"[{el['unit']}]", f"[{unit}]"))
