"""公開用サンプル（静的サイト）の生成。NOAA GFS 1サイクル分から、決めた領域・要素・時刻の画像と数値JSONを docs/ に作る。

実行: conda の met_env_310 で  python sample_site/build.py [--cycle YYYYMMDDHH]
- データは gpvtools.opendata で必要な要素だけ範囲取得する（約30MB。取得済みはキャッシュを使う）。
- 出力は docs/（GitHub Pages 用）。サーバー不要。GRIB2そのものは置かない。
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from gpvtools import areaplot as ap          # noqa: E402
from gpvtools import areaquery as aq         # noqa: E402
from gpvtools import opendata as od          # noqa: E402

OUT = ROOT / "docs"
STEPS = list(range(0, 25, 3))                 # +0〜+24h を3時間おき
ELEMENTS = [("d:tc", "tc"), ("d:thetae", "thetae"), ("d:zest", "zest"), ("o:PRMSL|mean sea level|", "prmsl")]
CMAP = {"tc": "turbo", "thetae": "turbo", "zest": "terrain", "prmsl": "viridis"}
REGION_ID = {"沖縄本島": "okinawa", "関東〜中部山岳": "kanto"}
MODEL = "gfs"


def element_key(cat: dict, prefix: str) -> str:
    """要素キー（PRMSL は予報時間で末尾が変わるので前方一致で探す）。"""
    for e in cat["elements"]:
        if e["key"] == prefix or (prefix.endswith("|") and e["key"].startswith(prefix)):
            return e["key"]
    raise KeyError(prefix)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--cycle", help="初期時刻 YYYYMMDDHH（省略時は公開済みの最新）")
    a = p.parse_args()
    cycle = a.cycle or od.latest_cycles(MODEL, 1)[0]
    ap_setup = getattr(aq, "setup_matplotlib", None)
    if ap_setup:
        ap_setup()
    if OUT.exists():                                                   # 生成物だけを作り直す（docs/ 内の手書きファイルは置かない）
        for sub in ("img", "data"):
            shutil.rmtree(OUT / sub, ignore_errors=True)
    (OUT / "img").mkdir(parents=True, exist_ok=True)
    (OUT / "data").mkdir(parents=True, exist_ok=True)

    manifest = {"model": MODEL, "model_label": od.MODELS[MODEL]["label"], "cycle": cycle,
                "attribution": od.ATTRIBUTION[MODEL], "regions": [], "elements": [], "steps": []}
    for name, cfg in ap.REGIONS.items():
        manifest["regions"].append({"id": REGION_ID[name], "name": name, "box": list(cfg["box"])})
    labels = {}
    for step in STEPS:
        cat = od.catalog(MODEL, cycle, step)
        vt = od.vt_of(cycle, step)
        j = aq.vt_labels(vt)
        manifest["steps"].append({"step": step, "vt": vt, "utc": j["utc"], "jst": j["jst"]})
        for prefix, eid in ELEMENTS:
            key = element_key(cat, prefix)
            fld = od.get_field(MODEL, cycle, step, key, cat)
            if eid == "prmsl":                                         # Pa → hPa（見やすさのため。加工として明記）
                fld = dict(fld, vals=fld["vals"] / 100.0, unit="hPa", label="海面更正気圧 [hPa]（Pa から換算）")
            labels[eid] = {"id": eid, "label": fld["label"], "unit": fld["unit"]}
            for rname, cfg in ap.REGIONS.items():
                rid = REGION_ID[rname]
                box = aq.parse_box(*cfg["box"])
                f2 = aq.extend_for_box(fld, box)
                lab, lob, vb = aq.region_arrays(f2, box)
                title = f"{fld['label']}  有効時刻 {j['utc']}（{j['jst']}）"
                png = aq.render_png(f2, box, title, CMAP[eid], None, od.ATTRIBUTION[MODEL])
                (OUT / "img" / f"{rid}_{eid}_{step:03d}.png").write_bytes(png)
                (OUT / "data" / f"{rid}_{eid}_{step:03d}.json").write_text(json.dumps({
                    "lat": [round(float(x), 4) for x in lab], "lon": [round(float(x), 4) for x in lob],
                    "values": [[None if not np.isfinite(v) else round(float(v), 3) for v in row] for row in vb],
                }, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
        print(f"+{step}h 完了", flush=True)
    manifest["elements"] = [labels[e] for _, e in ELEMENTS]
    (OUT / "data" / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=1), encoding="utf-8")
    print("生成:", len(list((OUT / 'img').glob('*.png'))), "枚,", sum(f.stat().st_size for f in OUT.rglob('*') if f.is_file()) // 1024, "KB")


if __name__ == "__main__":
    main()
