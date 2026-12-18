# gpv_lab — 数値予報GPVの中身を確認して確実に取得・可視化する

最終更新: 2026-12-18 / 状態: Phase1（検査ツール gpvtools とノートブック01〜03を作成・実行済み）

## 1. 目的

数値予報GPV（GRIB2）を取得して可視化する。ただし主眼は**可視化そのものではなく、データの確かさ**に置く。

- 取得したファイルが「いつの初期値の」「いつの予報時刻の」「どの要素・高度・単位・格子」なのかを、**機械的に確認して記録**する。
- 取得の取りこぼし・重複・更新遅れ・壊れたファイルを**検知できる**取得方法にする。
- 図は、確認を通ったデータからだけ作る。

**方法論**: データは京都大学生存圏研究所（RISH）から取得する。同じファイルを **pygrib（自分の手法）** と **wgrib2（WXBCの手法）** の両方で読み、結果を突き合わせながら「取得した内容が何か」を確実に理解する。2つの道具で一致すれば確度が上がり、食い違えばどちらかの前提（テーブル・単位・格子・時刻の解釈）を疑う手がかりになる。

## 2. 背景: WXBCチャレンジとの比較

気象ビジネス推進コンソーシアム（WXBC）の「気象庁GPVデータ分析チャレンジ」シリーズ（記録: [wxbc_challenge](https://github.com/masauehr/wxbc_challenge)）は、GPVを使った分析を手を動かして学べる講習。ローカルで確認できた範囲で、本プロジェクトとの違いを整理する。

### 2.1 WXBCチャレンジの進め方（ローカルの資料から確認できた範囲）

| 項目 | 内容 |
|---|---|
| データ | 主催者配布の `jmadata.zip`（約450MB）。`cps`（長期予報系）・`gsm`・`msm`・`mmsd`（面的気象統計）のフォルダ構成 |
| 取り出し | `wgrib2`（面的気象統計のテーブル `JMA_gribtable.dat` を組み込んだもの）でGRIB2→NetCDF等に変換 |
| 補助 | 配布の Python ライブラリ `wxbcgribx.py`（wgrib2 を呼び出して xarray に読み込む形） |
| 環境 | conda `wx311`（xarray・cartopy・pandas・scikit-learn など） |
| 流れ | 概要 → 読み込み → 統計値の種類 → 精度 → 産業データ（電力使用量など）との比較 |
| データの入手 | 配布物を使う。**自分で最新データを取得する手順は主眼ではない** |

### 2.2 本プロジェクトが足すもの

| 観点 | WXBCチャレンジ | gpv_lab |
|---|---|---|
| データの入手 | 配布済みの固定データ | **自分で取得する**（取得元・更新タイミングの確認込み） |
| 中身の確認 | 講義の流れの中で確認 | **確認を独立した工程にする**（検査ツール・記録） |
| 取得の確実さ | 扱わない（配布物前提） | 欠落・重複・遅延・破損の検知 |
| 検証 | 精度の説明・産業データとの比較 | 観測・解析値・公式図との**突き合わせ** |
| 読み方 | wgrib2（+ xarray）の1通り | **pygrib と wgrib2 の2通りで読み比べる** |
| 成果物 | 分析（講義内） | 確認済みデータからの可視化＋取得・検査の記録 |

### 2.3 WXBC側から学んで取り入れること

- 面的気象統計・GPVを読むには、通常のGRIB2テーブルに無いJMA固有の定義が要る（`JMA_gribtable.dat` を組み込んだ wgrib2）。**「読めた」と「正しく読めた」は別**として扱う。
- `wgrib2` + `xarray` の分担（テキストでのインベントリ確認 → 配列として読み込み）の流れ。
- 時刻はUTC基準で保持し、表示でJSTに変換する（既存の `wxbcgribx.py` もそのように扱う）。

> 配布物（講義資料・jmadata・ライブラリ）は再配布できないので、本リポジトリには入れない。使う場合は各自のローカルの `~/WXBC/` を参照する。

## 3. 「確実な情報を取得する」の定義

次をすべて**ファイルごとに記録**でき、基準から外れたら止まる（図にしない）こと。

### 3.1 中身の確認項目（検査）

| 区分 | 確認すること | 方法の候補 |
|---|---|---|
| 識別 | 初期値時刻・予報時間（FH）・有効時刻 | wgrib2 のインベントリ（`-s` / `-V`）、GRIB2のセクション1・4 |
| 要素 | 要素名・レベル（地上/気圧面/高度）・統計処理の種別（瞬間値/平均/積算） | インベントリのキー、テーブル照合 |
| 単位 | 単位と換算（K/℃、Pa/hPa、m/s、kg/m²/h など） | 値域の妥当性チェックと併用 |
| 格子 | 格子の種類・間隔・範囲・格子点数・走査方向・緯度経度の向き | `-grid`、xarray の座標 |
| 値 | 欠損値の扱い・値域・NaN率・極端値 | 統計量、欠損率 |
| 符号化 | 圧縮方式・パッキング・ビット数 | `-V` の出力 |
| 完全性 | ファイルサイズ・メッセージ数が想定どおりか、全時刻が揃っているか | 期待値表との照合 |

### 3.2 取得の確実さ

- **取得元の確認**: 公式の配信元か、研究・教育用アーカイブか。利用条件・公開タイミング・遅延を事前に把握する。
- **更新遅れの検知**: 未公開（404）と欠落を区別する。
- **破損の検知**: 途中切れ（`.part` で受けて検査後にリネーム）、サイズ・メッセージ数・読み込み可否の確認。
- **重複・取り違えの防止**: ファイル名ではなく**中身（初期値・要素）で識別**する。
- **取得記録（マニフェスト）**: いつ・どこから・何を取得し、検査結果がどうだったかを1ファイル1行で残す。
- **サーバー負荷への配慮**: ダウンロード間隔を空ける。再取得を避ける。

### 3.3 独立な情報との突き合わせ（Phase4）

GPV単独で正しさは決まらないので、別系統の情報で裏を取る。

- 観測（アメダス・高層観測）との比較
- 同時刻の解析値（初期値＝FH00）との整合
- 気象庁の公式天気図・公開図との見た目の照合
- 異なる取得元・異なるモデル間の比較（差の大きさを把握する）

## 4. データ源: 京都大学生存圏研究所（RISH）

取得元は京大RISHの気象庁データアーカイブ（研究・教育目的）に決定。既存プロジェクト tenkizu で利用実績がある。

| 種別 | URL（ベース） | 備考 |
|---|---|---|
| GPV原データ（GRIB2） | `http://database.rish.kyoto-u.ac.jp/arch/jmadata/data/gpv/original` | GSMなど。tenkizu の `download_gsm.py` 等で利用中 |
| MSM地上の日別NetCDF | `http://database.rish.kyoto-u.ac.jp/arch/jmadata/data/gpv/netcdf/MSM-S/YYYY/MMDD.nc` | 1ファイル=1日(UTC)・約140MB。tenkizu の `msm_wind_fetch.py` で利用中。NetCDFなのでGRIB比較の対象外 |

- **GRIB2（original）を主対象**にする。pygrib と wgrib2 のどちらでも読めるため。
- 掲載内容は2026-12-16分の索引で確認済み（GSM・MSM・GWM・CWM の計278ファイル。[reports/2026-12-18_tools_first_run.md](reports/2026-12-18_tools_first_run.md) の3節）。公開タイミング（初期値から何時間後か）は未確認【要確認】。
- 利用条件（研究・教育目的）を守る。サーバー負荷に配慮し、間隔を空け、再取得を避ける。
- ローカルの練習用として、WXBC配布の `~/WXBC/jmadata`（gsm・msm・mmsd・cps）も使える。ただし再配布不可。

## 4.5 方法論: pygrib と wgrib2 の読み比べ

同一のGRIB2ファイルを2つの道具で読み、項目ごとに突き合わせる。

| 道具 | 立場 | 場所・環境 |
|---|---|---|
| pygrib | 自分の手法（tenkizu で使用）。メッセージ単位でキー（`name`, `level`, `validDate`, `values` など）を読む | conda `met_env_310`（2.1.6）。`wx311` には入っていない |
| wgrib2 | WXBCの手法。インベントリ（`-s` / `-V`）と NetCDF 化。面的気象統計はJMAテーブル組み込み版が必要 | `~/WXBC/wgrib2/wgrib2`（3.8.0） |

### 比較する項目

| 項目 | pygrib で見るもの | wgrib2 で見るもの | 一致の基準 |
|---|---|---|---|
| メッセージ数・順序 | `grbs.messages` と各メッセージ | `-s` の行数・並び | 数・順序が同じ |
| 要素の同定 | `shortName` / `name` / `paramId` / `discipline,category,number` | 要素名・パラメータ番号 | 同じ物理量を指す |
| レベル | `typeOfLevel` / `level` | レベル表記 | 同じ |
| 時刻 | `dataDate` / `dataTime` / `validDate` / `forecastTime` / `stepRange` | `d=`（初期値）と予報時間表記 | 初期値・有効時刻が同じ |
| 統計処理 | `typeOfStatisticalProcessing` など | 「ave/acc」等の表記 | 瞬間値/平均/積算の解釈が同じ |
| 格子 | `Ni, Nj`, 緯度経度配列 | `-grid` | 点数・範囲・間隔・走査方向が同じ |
| 値 | `values`（マスク配列・欠損） | `-stats` / テキスト・バイナリ出力 | 統計量・欠損数・特定点の値が一致 |
| 単位 | `units` | 単位表記 | 同じ。換算は明示 |

### 見る観点

- **一致したもの**: 理解の確度が高いとして記録する。
- **食い違い**: 原因を特定してから先へ進む（例: 欠損値の扱い、スケーリング、緯度の向き、時刻の基準、JMA固有テーブルの有無）。どちらが正しいかは、仕様（GRIB2の定義）・観測・別の道具で裏を取る。
- **片方で読めない/名前が出ない**: テーブル未対応の可能性として記録する。
- 比較の結果は `reports/` に、ファイル種別ごとの「読み比べ表」としてmdで残す。

## 5. 進め方（Phase）

| Phase | 内容 | 完了の目安 |
|---|---|---|
| 0 | 方針・WXBC比較・データ源整理（このmd） | md作成・GitHub公開 |
| 1 | 中身の確認ツール: pygrib版・wgrib2版それぞれで、インベントリ・格子・時刻・単位・欠損を出し、**読み比べ表**を作る。RISHのディレクトリ構成・ファイル名規則も記録 | **ツールとノートブックは作成済み（2026-12-18）**。MSM気圧面・GSM（地上・気圧面）（[#3](reports/2026-12-18_pall_gsm_compare.md)）と全球Rgl（[#4](reports/2026-12-18_rgl_compare.md)）の読み比べ済み。残り: 面的統計・波浪での読み比べ、全格子の統計比較 |
| 2 | 確実な取得: RISHからの取得、`.part` 運用、マニフェスト、欠落・遅延・破損の検知 | 数日分を取得し、欠落があれば検知して報告する |
| 3 | 可視化: 確認済みデータだけを図に（平面図・時系列・断面など） | 検査を通らないと作図しない仕組み |
| 4 | 突き合わせ: 観測・解析値・公式図との照合、差の大きさの記録 | 照合レポート |

## 6. 構成

```
gpv_lab/
├── README.md        # 入口（このプロジェクトの概要）
├── gpv-lab.md       # 計画・方針・WXBC比較（このファイル）
├── gpvtools/        # 検査・変換・取得の道具（Phase1）
│   ├── detect.py    #   形式判定（先頭バイト）
│   ├── wg2.py       #   wgrib2 でのインベントリ・格子
│   ├── pg.py        #   pygrib でのインベントリ（pygrib は関数内で import）
│   ├── compare.py   #   pygrib と wgrib2 の読み比べ
│   ├── nc.py        #   NetCDF検査・GRIB2→NetCDF変換・変換後の突き合わせ
│   ├── rish.py      #   京大RISHの索引・検査つき取得（標準ライブラリのみ）
│   ├── point.py     #   緯度経度→格子点の選択（計算）・指定点の時系列・周囲の数値表
│   ├── exercises.py #   確認演習 E1〜E8（正しい格子を取れているか）
│   ├── thermo.py    #   相当温位・気圧からの地形高度の推定
│   ├── areaplot.py  #   領域の分布図＋格子点値（色＋数値）・外部の陸地との位置確認
│   ├── areaquery.py #   領域の数値の取り出し・統計・CSV・画像・位置確認（Webアプリの中身）
│   └── pgutil.py    #   pygrib を読み切ってから閉じる（途中で閉じると後続の読み取りで異常終了するため）
├── webapp/          # 領域の数値ビューア（標準ライブラリのサーバー server.py ＋ static/index.html。127.0.0.1:8795）
├── notebooks/       # 01_inspect_and_fetch（確認しながら取得）・02_point_series_check（格子点の時系列と確認演習）・03_area_distribution_check（領域の分布図と格子点値で位置を確認）
├── tests/           # 単体テスト（python -m unittest discover -s tests）
├── reports/         # 検査・読み比べの記録（md）
└── data/            # 取得データ・変換結果・manifest（.gitignore。コミットしない）
```

- フォルダ名を `inspect/` にしなかった理由: Python 標準の `inspect` モジュールを隠してしまうため。
- Python は 4 スペースインデント・スネークケースのファイル名。
- 実行環境: conda `met_env_310`（pygrib・xarray・cartopy・Jupyter が揃う。カーネル名 `met_env_310`）。wgrib2 は `~/WXBC/wgrib2/wgrib2`（環境変数 `GPVLAB_WGRIB2` でも指定可）。pygrib が無い環境（`wx311`）でも wgrib2 側の機能は動く。
- wgrib2 は brew の netcdf に動的リンクしている。netcdf の更新・削除で起動しなくなるので注意（詳細は wxbc_challenge のマニュアル参照）。
- WXBC の `wxbcgribx.py`（MIT）は取り込まず、同じ方式（`wgrib2 -match … -netcdf`）を自前で実装した。変更点: 不完全ファイルを残さない `.part` 方式、選択メッセージ数の記録、変換後の突き合わせ。

### 使い方（概要）

```python
import gpvtools as gt
gt.detect_format(path)                       # 形式
gt.wgrib2_inventory(path, (139.5, 36.0))     # インベントリ＋最寄り点の値
gt.compare_grib2(path, (139.5, 36.0))        # pygrib と wgrib2 の読み比べ
gt.grib_to_netcdf(path, "out.nc", ":(UGRD|VGRD):10 m")   # NetCDF化
gt.verify_netcdf_against_grib(path, "out.nc", (139.5, 36.0), ":(UGRD|VGRD):10 m")  # 変換の突き合わせ
gt.inspect_netcdf("out.nc")                  # NetCDFの検査
gt.list_day(date); gt.fetch_file(url, dest, manifest)   # RISH（検査つき取得）
gt.nearest_index(lats, lons, lon, lat)       # 緯度経度→最寄り格子点を計算（領域外・タイ・経度表記に対応）
gt.series(path, "TMP", "1.5 m above ground", (139.53, 36.02))   # 指定点の時系列（計算/wgrib2/pygrib argmin）
gt.neighborhood(path, n, (139.53, 36.02))    # 最寄り点まわりの数値表
gt.exercises.run_all(path)                   # 確認演習 E1〜E8
```

Webアプリ（領域の数値を表示・画像確認・CSV）: `python -m webapp.server` → http://127.0.0.1:8795/。
API: `/api/files`・`/api/catalog`・`/api/area`（JSON）・`/api/image.png`・`/api/csv?format=long|matrix&meta=1`・`/api/placement`。
ファイルはパスでなく id で指定（一覧に出たものだけ読める）。pygrib・matplotlib を使うため処理は1つずつ（ロック）。公開サーバー向きではない。

通しの手順は [notebooks/01_inspect_and_fetch.ipynb](notebooks/01_inspect_and_fetch.ipynb)。格子点の時系列・数値表と、緯度経度の指定で正しい格子を取れているかの確認演習は [notebooks/02_point_series_check.ipynb](notebooks/02_point_series_check.ipynb)（記録: [#5](reports/2026-12-18_point_check_exercises.md)）。

## 7. 注意

- 気象庁データの利用規約を遵守する。
- 主催者配布の資料は再配布しない。
- 通勤時間帯（17時〜19時過ぎ）はMacのネットが切れるため、長いダウンロードを走らせない。
- 公開リポジトリのため、個人情報・認証情報・ローカルの絶対パスを必要以上にコミットしない。

## 8. 未決事項

- RISH の公開タイミング（初期値から何時間後に載るか）
- 次に読み比べる対象（面的統計 `mmsd`・長期予報系 `cps`・波浪 GWM/CWM）
- 一致の基準（値の許容差。現状は相対 5e-5、wgrib2 の表示桁による）
- 積算・平均の時刻基準（区間の終わりに揃える）を取得物の標準にするか
- 可視化の形（静止画か、Webか）

## 履歴

- 2026-12-18 プロジェクト作成（Phase0: 方針md整備）
- 2026-12-18 取得元を京大RISHに決定。pygrib（自分の手法）とwgrib2（WXBCの手法）の読み比べを方法論として追記
- 2026-12-18 読み比べ記録 #1 を追加（[reports/2026-12-18_msm_wind_fetch_and_readers.md](reports/2026-12-18_msm_wind_fetch_and_readers.md)）
- 2026-12-18 検査ツール gpvtools・ノートブック 01_inspect_and_fetch を作成。初回実行の記録を [reports/2026-12-18_tools_first_run.md](reports/2026-12-18_tools_first_run.md) に追加
- 2026-12-18 気圧面（MSM）・GSM（地上・気圧面）を2地点で読み比べ（[reports/2026-12-18_pall_gsm_compare.md](reports/2026-12-18_pall_gsm_compare.md)）。日積算の時刻判定に対応
- 2026-12-18 GSM全球(Rgl)を8地点・5ファイルで読み比べ（[reports/2026-12-18_rgl_compare.md](reports/2026-12-18_rgl_compare.md)）。1ファイル内の格子混在と最寄り点のタイに対応
- 2026-12-18 格子点の時系列・数値表と確認演習（E1〜E8）を追加（[reports/2026-12-18_point_check_exercises.md](reports/2026-12-18_point_check_exercises.md)）。領域外でpygrib argminが端の値を返す点、タイで手法により選ぶ側が違う点などを演習化
- 2026-12-18 京大RISHから実取得した 2026-12-17 のMSM地上で読み比べと確認演習をやり直し、全て合格（[#5 の5節](reports/2026-12-18_point_check_exercises.md)）。ONLINE=True の実取得を確認
- 2026-12-18 領域の分布図と格子点値（色＋数値）を並べて位置を確かめるノートブック03を追加（[reports/2026-12-18_area_distribution_check.md](reports/2026-12-18_area_distribution_check.md)）。沖縄本島・関東〜中部山岳で気温・相当温位・推定地形を表示し、外部の陸地（Natural Earth）との相関で位置のずれを検出。誤読（緯度反転・経度/緯度ずれ）は不合格になることを確認
- 2026-12-18 pygrib 2.1.6 は途中まで読んで閉じると後続の読み取りで異常終了することが分かり、読み切ってから閉じる `pgutil` に統一
- 2026-12-18 ノートブック03を別の有効時刻（+0〜+15h）・別季節（2026-06-01）の計32時刻でも試し、位置確認は全て合格（[reports/2026-12-18_area_distribution_check.md](reports/2026-12-18_area_distribution_check.md) の4.5節）。夏の日中は海風で低地が涼しく内陸盆地が暖かいため、気温の高度判定は標高200 m以上の帯に限定
- 2026-12-18 Webアプリ（webapp/・gpvtools/areaquery.py）を追加。03ノートブックの領域確認をブラウザから使えるようにし、指定領域の分布図・色付き数値表・統計・CSV（縦持ち/行列）・位置確認を提供。画面の表とCSVの一致、領域切り出しが全域配列の同位置と一致することをテストで確認（全49件）
- 2026-12-18 Webアプリを GSM全球(Rgl)でも試験。①西経・0/360またぎの領域が半分に欠ける→経度配列を複製して連続させる `extend_for_box` ②全球(0〜360)・日付変更線をまたぐ画像が幅ゼロに潰れる→中心経度つき投影＋範囲を±180度に収める ③計算要素(気温℃・相当温位・推定地形)が GSM で出ない→地上気温の高さ(1.5 m=MSM/2 m=GSM)を自動選択。気圧面は500 hPa=0.5°・50 hPa=1.0°の格子を要素ごとに正しく切り替えることを確認。テスト全56件
