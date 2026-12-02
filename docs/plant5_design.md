# plant5 設計書（反応器の順序を入れ替えた 2 段プラント）＋改質条件 E, F

状態: **実装済み（2026-11-29）**。検証結果は §8
関連: [reformer_co2removal_conditions.md](reformer_co2removal_conditions.md)（plant3 / plant4 の条件まとめ）

---

## 1. 目的

plant4 は「MeOH/DME ハイブリッド床 → 凝縮 → カルボニル化床」の順で、ハイブリッド床が
CO を先に消費して MA 床が CO 不足になる（plant4 D b_recycle η0.9 で R2 の DME/CO = 15.6、
DME 転化率 2.5%）。plant5 は**カルボニル化床を前に、ハイブリッド床を後ろに**置き、
新鮮 CO を先に MA 床へ当てる構成を評価する。

あわせて改質条件 E, F を追加し、plant3 / plant4 / plant5 のいずれとも組み合わせられるようにする。

---

## 2. 変更範囲

| ファイル | 種別 | 内容 |
|---|---|---|
| `examples/example_reformer.py` | 追記 | `CASES` に E, F を追加（A〜D は不変）。期待値の照合関数を追加 |
| `examples/example_plant5.py` | 新規 | `build()` / `solve_with_sv()` / `main()` |
| `examples/example_reformer_co2removal_plant5.py` | 新規 | 改質器 + plant5 の CO2 除去ケース比較 |
| `docs/reformer_co2removal_conditions.md` | 追記 | plant5 と E, F の節を追加 |
| `run_all_cases.sh` / `merge_all_cases.py` | 別途判断 | 一括実行・集計への組み込みは実装後に相談 |

plant3 / plant4 の既存スクリプトは変更しない。

---

## 3. 改質条件 E, F

A と同じく**供給 4 成分を全固定**する（H2/CO などは計算結果）。

| No. | T [℃] | P [MPaG] | CH4 | CO2 | H2O | H2 | 合計 [NL/h] |
|---|---|---|---|---|---|---|---|
| E | 875 | 1.47 | 22.3 | 64.5 | 20.2 | 6.02 | 113.02 |
| F | 875 | 1.47 | 25.8 | 49.2 | 31.1 | 6.92 | 113.02 |

期待値と、既存モデルでの事前試算（2026-11-29、scratchpad で実施）:

| | CH4 転化率 [%] | CO2 転化率 [%] | a_C | H2/CO |
|---|---|---|---|---|
| E 期待 | 94.9 | 47.6 | 0.32 | 0.75 |
| E 試算 | 94.84 | 47.77 | 0.323 | 0.746 |
| F 期待 | 90.9 | 49.7 | 0.37 | 1.1 |
| F 試算 | 90.89 | 49.90 | 0.366 | 1.101 |

- 試算の DryGas: E 125.7 NL/h（CO2 26.8 mol%）、F 128.0 NL/h（CO2 19.3 mol%）
- 照合関数は期待値との差を表示する（CO2 転化率は +0.2 ポイント程度ずれる見込み）
- 期待値表にある CO2 吸収率 0.99 は一例。除去率はケース引数 `--eta` で与える

---

## 4. plant5 のフローシート

ユニット: 除去なし 10、CO2 除去あり 11（plant4 の 9 / 10 に M2 を 1 つ追加）。

```
①Steam1 → M1 →②ReactorIn→ R1 MA床 →③→ Cond1 ┬④Cond1Gas → M2 →⑧R2In→ R2 hybrid →⑨→ Cond2
                                              └⑤Cond1Liq → Column3 ┬⑥MethylAcetate（製品）
                                                                   └⑦Col3Bottoms（系外）
Cond2 ┬⑩Cond2Gas ─[T-101]→ ⑱ScrubbedGas → SP-gas ┬⑯Purge
      │              └→ ⑲CO2Vent                 └⑰RecycleGas → M1
      └⑪Cond2Liq → Column1 ┬⑫Col1Top（≈0）
                           └⑬Sep1Liq → Column2 ┬⑭RecycleMeOH → M2
                                               └⑮Water
```

- T-101 は `b_recycle` のときだけ入る。入らないときは ⑩Cond2Gas が直接 SP-gas へ
- メタノールの循環は R2（ハイブリッド床）の前の M2 に戻す
- R2 で生成した DME は Cond2 のガス側に残り、循環ガスとして M1 → R1 で MA になる
- Mermaid 出力は plant4 と同じ `export_mermaid(..., style="diamond")`（ひし形の番号）

### 4.1 ストリーム名

| No. | 名前 | 相 | No. | 名前 | 相 |
|---|---|---|---|---|---|
| 1 | Steam1 | gas | 11 | Cond2Liq | liq |
| 2 | ReactorIn | gas | 12 | Col1Top | liq |
| 3 | R1Out | gas | 13 | Sep1Liq | liq |
| 4 | Cond1Gas | gas | 14 | RecycleMeOH | gas |
| 5 | Cond1Liq | liq | 15 | Water | liq |
| 6 | MethylAcetate | liq | 16 | Purge | gas |
| 7 | Col3Bottoms | liq | 17 | RecycleGas | gas |
| 8 | R2In | gas | 18 | ScrubbedGas | gas（除去ありのみ） |
| 9 | R2Out | gas | 19 | CO2Vent | gas（除去ありのみ、CO2 のみ） |
| 10 | Cond2Gas | gas | | | |

### 4.2 固定値

| 項目 | 値 |
|---|---|
| 成分 | plant4 と同じ 11 成分 |
| 新鮮供給 ①Steam1 | 改質器の PlantFeed（mol/h で固定） |
| ガス / 液 | 250 ℃・5 MPaG / 40 ℃・5 MPaG |
| R1 MA 床 | H-MOR、`DTU-Cheung2007-2`、充填密度 837 kg/m³ |
| R2 ハイブリッド床 | Cu/ZnO（`--synthesis-model` VBF 既定 / KOGAS）+ ZSM-5（Ortega）、`k_eq3="thermo"`、体積分率 synthesis 1/1.9、充填密度 1300 / 800 kg/m³ |
| パージ率 | 0.05（`--purge`） |

### 4.3 分離の拘束（第 2 出口への回収率）

| 分離器 → 第 2 出口 | 回収率 1 | 回収率 0 |
|---|---|---|
| Cond1 → ⑤Cond1Liq | MA, H2O, CH3OH, CH3CHO, AcOH | H2, CO, CO2, DME, CH4, N2（→ R2） |
| Column3 → ⑦Col3Bottoms | MA 以外すべて | MA（製品） |
| Cond2 → ⑪Cond2Liq | MA, H2O, CH3OH, CH3CHO, AcOH | H2, CO, CO2, **DME**, CH4, N2（→ 循環） |
| Column1 → ⑬Sep1Liq | H2O, CH3OH, AcOH | MA, CH3CHO, 軽質ガス |
| Column2 → ⑮Water | H2O, AcOH | CH3OH（→ M2）、その他 |
| T-101 → ⑲CO2Vent | CO2 = η | （1 成分ストリームなので他成分は書かない） |

### 4.4 触媒体積（SV の割り付け）

触媒（反応）に割り付ける。基準流量は両床とも **F = ②ReactorIn（R1 入口 = M1 出口）**。

| 床 | 位置 | SV | 体積 |
|---|---|---|---|
| MA 床 | R1（第一反応器） | 7,500 /h | V_MA = F·22.414e-3 / 7500 |
| ハイブリッド床 | R2（第二反応器） | 15,000 /h | V_hyb = F·22.414e-3 / 15000 |

- plant4（`--sv-mode plant3`）は R1 hybrid 15,000 /h・R2 MA 7,500 /h。plant5 は触媒の割り付けは
  同じで、反応器の順序だけが逆
- 両体積とも F だけで決まるので、外側反復は**全体積 V_tot = F·22.414e-3/5000 の 1 変数**
  （plant3 と同じ割線法、1 歩目は固定点ステップ、更新幅 0.2〜5 倍、収束 |g| ≤ 1e-4·V）
- 初期値は V_tot = V_SV(6.5 × 新鮮供給)（`RECYCLE_GUESS`。plant5 の実際の循環比で後に調整）
- plant4 の `per-bed` モードに相当するものは作らない

### 4.5 求解

plant4 と同じ。未知ストリームの初期推定は外側 1 回目が全成分 1.0 mol/h、以降は前回解。
`least_squares`（流量 0〜∞）、`--solve-tol` 1e-4、`--retry-tol` 1e-3、`--solver-tols` 1e-12、
`--x-scale jac`。

---

## 5. ケース比較スクリプト（`example_reformer_co2removal_plant5.py`）

| 引数 | 既定 | 備考 |
|---|---|---|
| `--reform` | `A` | A〜F |
| `--cases` | `baseline,a_upstream,b_recycle` | |
| `--eta` | `0.90` | カンマ区切りで複数値。E, F の表の 0.99 は `--eta 0.99` |
| `--purge` | `0.05` | |
| `--synthesis-model` | `VBF` | |
| `--outdir` | `examples/output/reformer/` | |
| その他 | plant4 版と同じ | `--solve-tol` `--retry-tol` `--solver-tols` `--x-scale` `--progress-every` `--stop-at-tol` |

| ケース | 塔 | 位置 |
|---|---|---|
| `baseline` | — | 除去なし |
| `a_upstream` | T-100 | 改質器 DryGas → PlantFeed（plant5 の外） |
| `b_recycle` | T-101 | ⑩Cond2Gas → SP-gas の手前 |

段間除去（④Cond1Gas → M2）は当初入れなかったが、前段 T-100 との組み合わせ
`ac_interstage`（2026-12-01）と段間単独 `c_interstage`（2026-12-02）を追加した
（[reformer_co2removal_conditions.md](reformer_co2removal_conditions.md) §5・§6）。

出力（ラベル `p5R<改質>_<ケース>[_eta<η>]`）:
`co2removal_<label>_{reformer,plant5,caustic}.{xlsx,html}`、`co2removal_<label>_metrics.json`。
指標は plant4 版と同じ項目に加え、触媒体積は「MA床」「hybrid」と名前で区別し、
plant5 で効くはずの量を足す: R1 入口の DME/CO 比、R1 の DME 転化率、R2 入口の H2/CO。

---

## 6. 期待される plant4 との違い（仮説）

実装後に検証する仮説。定量値は計算するまで分からない。

| 観点 | plant4 | plant5 で期待されること |
|---|---|---|
| MA 床の CO | ハイブリッド床が CO を先に消費し、MA 床が CO 不足（DME/CO ≫ 1） | 新鮮 CO を MA 床が先に受けるので CO 不足が解消し、MA 床の DME 転化率が上がる |
| ハイブリッド床の H2/CO | 改質ガスの H2/CO のまま（E 0.75、F 1.1 など H2 不足） | MA 床で CO だけが消費されるので、R2 入口の H2/CO が上がる。H2 不足の E, F で効く可能性 |
| DME の経路 | 生成 DME は 1 回 MA 床を通ってからパージ分岐へ | 生成 DME は**MA 床を通る前に**パージ分岐を通る。1 周あたり 5% が未反応のまま抜けるので、DME パージ損失は増える方向 |
| MA 床の DME 供給 | 単流で R1 → R2 に直接届く | 循環ガスからのみ（新鮮供給に DME は無い）。循環比が下がると DME 律速になり得る |
| WGS による CO 損失 | 高 CO 分圧のハイブリッド床で順方向 WGS が進む | ハイブリッド床に入る CO が少ないので、CO2 への損失は減る方向 |
| CO2 除去（b_recycle） | Cond2 ガス（MA 床の後） | Cond2 ガス（ハイブリッド床の後）。WGS で生じた CO2 を生成直後に抜ける |
| 触媒量 | F/5000（1:2 配分） | 同じ規則。F が同じなら触媒量も同じなので、STY を直接比べられる |

モデル上の注意:

- カルボニル化速度式は水阻害を無視（K_w = 0）。「MA 床に乾いたガスが入る」利点は
  plant4 でも plant5 でもモデルには現れない
- MA 床での MeOH の反応（脱水・カルボニル化）はモデル化していない。plant5 では MeOH は
  M2 に戻るので MA 床には入らず、この点は plant4 より実態に近い
- 250 ℃ はカルボニル化（150–190 ℃）と ZSM-5（140–190 ℃）の検証域外の外挿

---

## 7. 実装手順と確認

1. `example_reformer.py` に E, F を追加 → 照合関数で期待値との一致を確認
2. `example_plant5.py` の `build()` → Mermaid（diamond）を出力してユーザーが確認
3. `solve_with_sv()` → 既定供給（STEAM1）で収束を確認、物質収支（C, H, O）と CO 収支の閉じを確認
4. `example_reformer_co2removal_plant5.py` → A と E で baseline / b_recycle を回し、plant4 と比較
5. `docs/reformer_co2removal_conditions.md` に plant5 と E, F を追記

---

## 8. 検証結果（2026-11-29）

### 8.1 既定供給（STEAM1、`example_plant5.py`）

- 外側反復 3 回で収束（自由度 176 / 176、1 回の求解 2〜3 分）
- C・H・O の原子収支は相対 1e-6 で閉じる。CO 収支（3·MA + CO パージ + 正味 CO2 + 2·DME パージ）も
  供給 CO と一致
- 触媒: MA 床 187.9 mL（SV 7,500）、ハイブリッド床 93.9 mL（SV 15,000）、計 281.8 mL
- 酢酸メチル 1.0552 mol/h（新鮮 CO 基準 89.2%）、R1 DME 転化率 94.0%、R2 入口 H2/CO 2.32
- Column1 留出 5e-10 mol/h（設計どおり実質 0）

### 8.2 plant4 との比較（改質 A・E、η = 0.9、VBF）

plant4 は `--sv-mode plant3`（触媒の割り付け規則を plant5 と揃える）。`--stop-at-tol` で実行。

| 指標 | p4 A base | **p5 A base** | p4 A (b) | **p5 A (b)** | p4 E base | **p5 E base** | p4 E (b) | **p5 E (b)** |
|---|---|---|---|---|---|---|---|---|
| 酢酸メチル [mol/h] | 0.5023 | 0.4782 | 0.2651 | 0.4864 | 0.5084 | 0.4820 | 0.5321 | 0.5393 |
| 投入炭素基準 収率 [%] | 44.92 | 42.76 | 23.70 | 43.49 | 39.39 | 37.34 | 41.22 | 41.78 |
| 触媒 合計 [mL] | 196.5 | 199.8 | 81.7 | 58.6 | 233.8 | 237.9 | 40.7 | 40.3 |
| 反応器入口 [mol/h] | 43.83 | 44.56 | 18.21 | 13.06 | 52.15 | 53.06 | 9.08 | 8.98 |
| CO パージ [mol/h] | 0.172 | 0.197 | 0.029 | 0.023 | 0.382 | 0.417 | 0.061 | 0.071 |
| DME パージ [mol/h] | 0.0007 | 0.0253 | 0.2963 | 0.0383 | 0.0000 | 0.0254 | 0.0398 | 0.0306 |
| CO2 正味生成 [mol/h] | 0.191 | 0.189 | 0.455 | 0.312 | 0.408 | 0.401 | 0.578 | 0.565 |
| R1 入口 DME/CO | — | 0.085 | — | 0.316 | — | 0.047 | — | 0.159 |
| R1 DME 転化率 [%] | — | 99.67 | — | 66.78 | — | 99.99 | — | 92.82 |
| R2 入口 H2/CO | — | 1.02 | — | 3.28 | — | 0.37 | — | 0.63 |

全ケースで CO 収支は供給 CO と 4 桁一致。

### 8.3 仮説（§6）の判定

| 仮説 | 判定 | 根拠 |
|---|---|---|
| MA 床の CO 不足が解消する | **成立** | baseline で R1 の DME 転化率 99.7%（A）/ 99.99%（E）。MA 床は CO ではなく **DME の供給で律速** |
| R2 入口の H2/CO が上がる | **条件付き** | STEAM1（新鮮 1.38）では 2.32 に上がるが、A baseline 1.02・E baseline 0.37 と、H2 の少ない改質ガスではループに CO が溜まりむしろ下がる |
| DME パージ損失が増える | **成立** | baseline で 0.0007 → 0.025 mol/h（A）。生成 DME が MA 床の前にパージ分岐を通るため |
| WGS による CO 損失が減る | **(b) でのみ成立** | baseline の正味 CO2 は同等（0.191 / 0.189）、(b) では 0.455 → 0.312（A） |

### 8.4 まとめ

- **除去なしでは plant5 が約 5% 劣る**（A −4.8%、E −5.2%）。MA 床が DME を使い切っており、
  DME パージ・CO パージの増加ぶんだけ負ける
- **CO2 除去（b）との相性は plant5 が圧倒的に良い**。plant4 は A で除去すると MA が −47%
  （DME がパージに逃げる: 0.296 mol/h）のに対し、plant5 は +1.7%。A (b) では plant5 が plant4 の 1.83 倍
- (b) を入れると循環流量が 1/3〜1/6 になり、R1 入口基準の触媒量も同じだけ減る
  （A: 200 → 59 mL、E: 238 → 40 mL）。触媒あたりの生産性（STY）で比べると (b) の差はさらに大きい
- E は除去で plant4・plant5 とも MA が増える（+4.7% / +11.9%）。E の DryGas は CO2 26.8 mol% と多く、
  抜かないとループが CO2 で薄まるため
