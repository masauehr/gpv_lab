"""表示用の単位換算（gpvtools/units.py）のテスト。"""
import unittest

import numpy as np

from gpvtools import units


class TestUnits(unittest.TestCase):
    def fld(self, label, unit, v):
        return {"label": label, "short": label.split(" [")[0], "unit": unit, "vals": np.array([v])}

    def test_気温はセルシウス(self):
        src = self.fld("気温（TMP） 500 mb", "K", 273.15)
        out = units.display_field(src)
        self.assertEqual((out["unit"], out["label"]), ("℃", "気温（TMP） 500 hPa"))
        self.assertAlmostEqual(float(out["vals"][0]), 0.0)
        self.assertEqual(src["unit"], "K")                        # 元は変えない

    def test_気圧はhPa_鉛直p速度はそのまま(self):
        out = units.display_field(self.fld("海面更正気圧（PRMSL） mean sea level", "Pa", 101300.0))
        self.assertEqual((out["unit"], float(out["vals"][0])), ("hPa", 1013.0))
        out = units.display_field(self.fld("鉛直p速度（VVEL） 700 mb", "Pa/s", 1.0))
        self.assertEqual((out["unit"], float(out["vals"][0])), ("Pa/s", 1.0))

    def test_相当温位はKのまま(self):
        out = units.display_field(self.fld("相当温位 [K]（計算）", "K", 340.0))
        self.assertEqual((out["unit"], float(out["vals"][0])), ("K", 340.0))

    def test_一覧はkeyを変えない(self):
        e = units.display_element({"key": "g:TMP|500 mb", "label": "気温（TMP） 500 mb [K]", "unit": "K"})
        self.assertEqual((e["key"], e["label"], e["unit"]), ("g:TMP|500 mb", "気温（TMP） 500 hPa [℃]", "℃"))


if __name__ == "__main__":
    unittest.main()
