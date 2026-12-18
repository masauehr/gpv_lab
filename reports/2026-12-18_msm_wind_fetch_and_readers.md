# 読み比べ記録 #1: msm_wind_fetch の対応範囲と、pygrib / wgrib2 での読み取り

実施日: 2026-12-18 / 対象: WXBC配布のローカルデータ（再配布不可。このリポジトリには入れていない）

## 目的

既存の `msm_wind_fetch.py`（tenkizu）が、手元の2種類のデータ（NetCDF・GRIB2）を読めるかを確認し、読めない部分を pygrib と wgrib2 で読んで突き合わせる。

## 対象ファイル

| 区分 | パス（ローカル） | 内容 |
|---|---|---|
| NetCDF | `~/WXBC/challenge4/appendix/GPV/MSM201903.nc` ほか | 月別。wgrib2 で作成されたもの |
| NetCDF | `~/WXBC/challenge4/appendix/GPV/GSM201809.nc` ほか | 同上 |
| GRIB2 | `~/WXBC/jmadata/msm/2026/202606/Z__C_RJTD_20260601000000_MSM_GPV_Rjp_Lsurf_FH00-15_grib2.bin` | MSM 地上・初期値 2026-06-01 00UTC・FH00〜15 |

実行環境: conda `met_env_310`（pygrib 2.1.6・xarray）、wgrib2 3.8.0（`~/WXBC/wgrib2/wgrib2`）。

## 1. msm_wind_fetch.extract_point の結果

`extract_point(path, lat=36.0, lon=139.5)` を各ファイルに適用した。

| ファイル | 結果 | 原因 |
|---|---|---|
| `MSM201903.nc` | 失敗（`KeyError: 'u'`） | 風の変数が無い。座標名も `latitude` / `longitude`（スクリプトは `lat` / `lon` を想定） |
| `GSM201809.nc` | 失敗（`KeyError: 'u'`） | 同上 |
| MSM 地上 GRIB2 | 失敗（`ValueError`、xarray のバックエンドが見つからない） | スクリプトは `xr.open_dataset` でNetCDFを読む作り。GRIB2は対象外 |

結論: `msm_wind_fetch.py` は **京大RISHの日別NetCDF（MSM-S、変数 `u`・`v`、座標 `lat`・`lon`・`time`）専用**。WXBCのNetCDFにもGRIB2にもそのままでは使えない。

## 2. WXBC配布NetCDFの中身（xarray で確認）

| 項目 | MSM201903.nc | GSM201809.nc |
|---|---|---|
| 時刻 | 744点（時別） | 720点 |
| 格子 | 53 × 46（34.6〜37.2°N、138.1〜140.9°E） | 14 × 13（34.6〜37.2°N、138.0〜141.0°E 程度、0.2°間隔） |
| 変数 | `TMP_1D5maboveground`(K)、`RH_1D5maboveground`(%)、`DSWRF_surface`(W/m²) | `TMP_2maboveground`(K)、`RH_2maboveground`(%)、`DSWRF_surface`(W/m²) |
| 風 | なし | なし |
| 属性 | COARDS、`History: created by wgrib2`、`GRIB2_grid_template: 0` | 同左 |

- 変数名は wgrib2 が「要素名_レベル」で付けたもの（例: `TMP_1D5maboveground` は 1.5 m）。MSM は 1.5 m、GSM は 2 m と、**モデルでレベルが違う**。
- 時刻は UTC。先頭が `2019-02-28T16:00` なので、ファイル名の `201903` は **JSTの月**（UTCでは前月16時から）と読める。時刻の基準はファイル名から決めつけず、座標で確認する。

## 3. GRIB2（MSM 地上 FH00-15）の中身

| 項目 | wgrib2 | pygrib |
|---|---|---|
| メッセージ数 | `-s` で190行 | `g.messages` = 190 |
| 格子 | `-grid`: 481 × 505、22.4〜47.6°N（0.05°）、120〜150°E（0.0625°）、242905点 | `Ni`=481、`Nj`=505、`latlons()` の範囲も同じ |
| 10 m 風（UGRD・VGRD） | `-match "(UGRD\|VGRD):10 m"` で32件 | 10 metre U/V で32件（解析値+1〜15時間予報の16時刻×2成分） |
| 時刻 | `d=2026060100`（初期値）、`anl` / `N hour fcst` | `dataDate`=20260601、`validDate`、`forecastTime` |
| 単位 | `m/s` | `m s**-1` |

### 注意点（発見）

- **1つのGRIB2メッセージの中に190個の副メッセージが入っている**。wgrib2 の `-s` は全行が `1.N:0:`（先頭バイト位置0）と表示され、「1メッセージ」の中の副番号 N が並ぶ。バイト位置で個別に切り出そうとすると取り違える。pygrib は190個を別メッセージとして数える。
- 解析値は `anl`（FH00）で、予報時刻は `N hour fcst`。降水量（APCP）は `0-1 hour acc fcst`、日射量（DSWRF）は `0-1 hour ave fcst` のように**積算・平均の区間表記**になる。瞬間値と混ぜない。

## 4. 同一点・同一時刻の値の突き合わせ

条件: 36.0°N、139.5°E、有効時刻 2026-06-01 02UTC（FH02）、10 m 風 U 成分。

| 手段 | 最寄り格子 | 値 [m/s] |
|---|---|---|
| wgrib2（`-lon 139.5 36.0`） | 139.5°E、36.0°N | -0.673126 |
| pygrib（最近傍） | 36.0°N、139.5°E | -0.673126 |

→ **表示桁の範囲で一致**。この1点での確認であり、全体の一致（統計量・全格子）は次の課題。

参考（wgrib2 の `-V` より）: 全格子で `min=-29.0169`、`max=23.4987`、`mean=-0.991649`、欠損 `undef=0`。pygrib 側の1メッセージ目（解析値）の値域は -28.76〜23.78 で、時刻が違うため直接は比較していない。

## 5. 分かったこと・次にやること

- 既存コードは「どのデータなら読めるか」の前提が狭い。**ファイルの形式・変数名・座標名を先に検査してから読む**工程が要る（Phase1の動機）。
- NetCDF（wgrib2変換物）は、元のGRIB2のレベル・統計区間の情報が変数名・属性に圧縮されている。**変換前後で何が失われるか**の比較が必要。
- 次の課題:
  - [ ] pygrib と wgrib2 で、同じメッセージの全格子の統計量（最小・最大・平均）を比較する
  - [ ] 副メッセージの扱い（番号の対応、`-s` の `1.N` と pygrib のメッセージ番号）を表にする
  - [ ] WXBC NetCDF（変換物）と、元GRIB2の同じ要素・時刻・点の値を突き合わせる
  - [ ] 京大RISHの `original` のGRIB2で同じ検査をする（取得元の実地確認）
  - [ ] 両形式を読める検査ツールを `inspect/` に作る

## 再現方法

```bash
# wgrib2: インベントリ・格子・1点の値
~/WXBC/wgrib2/wgrib2 <GRIB2> -s | head
~/WXBC/wgrib2/wgrib2 <GRIB2> -grid | head -4
~/WXBC/wgrib2/wgrib2 <GRIB2> -match ":(UGRD):10 m above ground:2 hour" -lon 139.5 36.0 -V

# pygrib（met_env_310）
python - <<'PY'
import pygrib
g = pygrib.open("<GRIB2>")
print(g.messages)
PY
```
