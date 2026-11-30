r"""サンプル: 新しい改質器前提での CO2 除去位置の比較 — 後工程 plant4（2段反応器）。

example_co2_removal_plant4.py の**改質器部分を example_reformer.py（供給 113 NL/h の
新前提）に差し替えた版**。既存ファイルには触れず、出力は examples/output/reformer/ に
分けてある（ラベルに "p4R" を付けて旧検討と区別）。

example_co2_removal.py（後工程 plant3）の plant4 版。共通部分（苛性ソーダ吸収塔の
サブフローシート・成分行・basis）は例の相互 import で再利用し、**plant4 固有の部分
だけ**を書いてある。plant3 版とは別ファイルにしてあるのは:

  - plant4 には plant3 に無い除去位置 (c) 段間 がある → --cases の選択肢自体が違う
  - 触媒体積が plant3 はスカラー、plant4 は (V1, V2) の 2 つ → 指標の構造が違う
  - 仮説が違う（下記）ので docstring が別物になる

リポジトリの流儀（example_plant → plant2 → plant3 → plant4 がコピー＆改変の系列）
にも合わせている。3 つ目のプラントが出てきたら共通化を検討する。

────────────────────────────────────────────────────────────────────────
plant4 の構成と、除去位置が 3 つある理由
────────────────────────────────────────────────────────────────────────
    plant3:  M1 → R1(合成+脱水) → R2(カルボニル化) → Condenser → SP-gas
    plant4:  M1 → R1(合成+脱水) → Cond1 ┬ ガス → R2 → Cond2 ┬ ガス → SP-gas ┬ Purge
                                        └ 液(H2O,MeOH)      └ 液 → Col3 → MA

plant4 は **R1 と R2 の間で H2O と MeOH を抜く**（H-MOR のカルボニル化は水で強く
阻害されるため）。この Cond1 の存在が、除去位置と機構の両方に効いてくる。

    (a) 前段   改質器の下流・plant4 へ渡す手前        T-100  ← plant3 版と同じ
    (b) 循環   Cond2Gas とパージ分岐の間              T-101  ← plant3 の (b) に相当
    (c) 段間   Cond1Gas と R2 の間                    T-102  ← **plant4 でのみ可能**

(c) は Cond1 が既に水を抜いている場所なので、そこで CO2 も抜けば**カルボニル化床に
入る CO 分圧を直接上げられる**。H-MOR は水で阻害されるうえ CO2 で希釈されると不利
なので、plant3 には作れなかったこの位置に見込みがある。

────────────────────────────────────────────────────────────────────────
仮説: plant4 なら CO2 除去が効くかもしれない
────────────────────────────────────────────────────────────────────────
plant3 では **CO2 除去は 28 runs すべてで酢酸メチルを減らした**（例外なし）。
新鮮 CO の行き先を数えると、除去なしと (b) η=0.9 の差は完全に説明できた:

    酢酸メチル（3 CO/MA）   3.1248 → 2.5575   −0.5673
    順方向 WGS で CO2 へ    0.0922 → 0.5484   +0.4562  ← 損失の 80%
    DME としてパージ        0.0652 → 0.3196   +0.2544  ← 損失の 45%
    CO のままパージ         0.2675 → 0.1245   −0.1430  ← 25% 戻る

主因は **順方向 WGS（CO + H2O → CO2 + H2）が CO を食う**こと。ループ CO2 を抜くほど
生成物側阻害が外れて WGS が進む。

**plant4 は Cond1 で H2O を抜くので、この機構が弱まるはず**:
  - WGS が進める場所が R1 に限られ、R2 は乾いたガスで運転される
  - CO を食う経路が短くなる
→ plant4 は CO2 除去が実際に効くかもしれない唯一の構成。

────────────────────────────────────────────────────────────────────────
❌ 検証結果（A_base・η=0.9・3 runs）: **仮説は外れた。plant4 のほうがはるかに悪い。**
────────────────────────────────────────────────────────────────────────

    指標                    除去なし   (b)循環    (c)段間
    酢酸メチル [mol/h]       1.0651    0.4584    0.4582   ← **−57%**
    新鮮CO基準 炭素収率 [%]   90.01     38.74     38.72
    反応器入口 [mol/h]       62.95     47.38     47.38
    反応器入口 CO2 [mol%]    55.94      4.06      4.06   ← 狙いどおり下がる
    反応器入口 CO  [mol%]    10.39      8.97      8.97   ← **なのに CO も下がる**
    全触媒体積 [mL]         537.99    398.44    387.90
    CO パージ損失 [mol/h]    0.1573    0.0369    0.0369
    DME パージ [mol/h]       0.0536    0.7196    0.7198   ← **13 倍**
    CO2 正味生成 [mol/h]     0.0901    0.6987    0.6988

**WGS は確かに弱まったが、別の漏れ口が開いた。** 新鮮 CO の行き先で差を数えると
（供給 3.5498 に対し 3 ケースとも合計 3.5498 で厳密に閉じる）:

    酢酸メチル（3 CO/MA）  −1.8201
      順方向 WGS で CO2 へ  +0.6086   損失の 33%（plant3 では 80%）
      DME としてパージ      +1.3320   損失の 73%（plant3 では 45%）← **主因が入れ替わった**
      CO のままパージ       −0.1204   7% 戻る

**なぜ plant4 のほうが DME に弱いか:** plant4 は Cond2 で**未反応 DME をあえてガス側に
残して M1 へ戻す**設計（docstring 冒頭の構成図）。CO2 を抜くとループ全体の流量が
62.95 → 47.38 mol/h に縮み、CO の絶対量も 6.54 → 4.25 mol/h に落ちる。すると
カルボニル化が追いつかず DME が溜まり、パージ率 5% がその濃い DME を大量に系外へ
持ち出す。**CO2 を抜いたのに反応器入口の CO 濃度まで下がっている**のがその現れ。

────────────────────────────────────────────────────────────────────────
総当たり 40 runs の結果（4 改質条件 × 3 位置 × η 3 点、9.4 時間、40/40 成功）
────────────────────────────────────────────────────────────────────────

**(1) (b) 循環と (c) 段間は完全に等価だった。** 12 組すべてで差は 4 桁目以下:

    A_base η0.9 (b)0.4584/(c)0.4582   B_900C η0.9 (b)0.4068/(c)0.4068
    C_03MPaG η0.9 (b)0.4000/(c)0.4000  D_01MPaG η0.9 (b)0.4161/(c)0.4160

Cond1Gas と Cond2Gas の CO2 は絶対量が同一（R2 は CO2 を作りも消しもしない）なので、
どちらで抜いてもループへの効果は原理的に同じ。**カルボニル化床の CO 分圧を上げる
という (c) の狙いは実測でゼロだった。**ループ全体が痩せる影響に飲み込まれている。
差が出るのは塔の処理量だけ（Cond1Gas のほうが 4% 多い）。

**(2) CO2 を改質器へ戻す前提でも、plant4 では除去が効かない。**   ← ✗ 撤回済み

改質器の CO2 供給は H2/CO=1.3837 の制約で総量が決まっているので、回収 CO2 を
戻しても改質器の解は不変（新鮮 CO2 の勘定だけが変わる）。その前提で計算しても:

    構成                        MA      C効率(捨)  C効率(戻)  触媒
    B_900C  baseline          0.9547     63.15%    63.15%   415 mL  ← plant4 の最良
    A_base  a_upstream η0.5   0.9748     53.45%    63.11%   424 mL
    A_base  b_recycle η0.9    0.4584     25.14%    44.21%   398 mL

最良は**除去なし**。plant3 では戻す前提で評価が反転する（D_01MPaG b_recycle η0.9 が
75.06% → 86.43%）が、plant4 では反転しない。MA の落ち込みが大きすぎて新鮮 CO2 の
節約で取り返せない。

**(3) plant4 が plant3 に勝つのは A_base だけ。**   ← ✗ 撤回済み

    baseline の MA    plant3    plant4
    A_base            1.0416    1.0651   ← plant4 の勝ち
    B_900C            1.0036    0.9547
    C_03MPaG          0.9653    0.8005   ← 大きく負け
    D_01MPaG          0.9966    0.7963   ← 大きく負け

**真因は DME パージ。** plant4 は Cond2 で未反応 DME をあえてガス側に残して M1 へ
戻す設計なので、パージガスが DME に富む。ループ CO2 が少ないほど DME が濃縮され、
パージ率 5% がそれを大量に持ち出す。baseline の DME パージは A_base 0.054 に対し
D_01MPaG 0.439 と 8 倍。**plant4 の弱点は「CO2 希釈剤を失うこと」全般**であって、
CO2 除去に限らない。低 CO2 の改質条件でも同じ機構で悪化する。

新鮮 CO の行き先で数えると（供給 3.5498 に対し合計 3.5498 で厳密に閉じる）、
A_base 除去なし → (b) η0.9 の差は:

    酢酸メチル（3 CO/MA）  −1.8201
      DME としてパージ      +1.3320   損失の 73%  ← 主因
      順方向 WGS で CO2 へ  +0.6086   損失の 33%
      CO のままパージ       −0.1204   7% 戻る

仮説どおり WGS の寄与は plant3 の 80% から 33% に弱まった（Cond1 で H2O を抜く効果は
出ている）。だが DME という別の漏れ口が開き、差し引きで大幅に悪化した。

**当時の結論「plant4 は CO2 除去の受け皿として不適」は撤回する（下記）。**

────────────────────────────────────────────────────────────────────────
撤回: 上の (1)〜(3) は触媒 sizing の規約差による見かけの差だった
────────────────────────────────────────────────────────────────────────
上の比較は **plant3 と plant4 で SV=5000 の適用先が違うまま**行っていた。plant3 は
2 床の合計に、plant4 は各床にそれぞれ適用していたので、hybrid 床の接触時間が 3 倍
ずれ、plant4 は同じ処理量に対し 1.88 倍の触媒を積んだ状態で比較されていた。

規約を揃えて（--sv-mode plant3）68 ケースを解き直すと、差はほぼ消える:

    C効率(戻) [%] 上位（新規約・改質条件は A〜D の新前提）
      No.67  plant4  D  c_interstage η0.9   86.65 %   MA 0.8820   触媒 248.8 mL
      No.64  plant4  D  b_recycle    η0.9   86.59 %   MA 0.8813   触媒 248.9 mL
      No.27  plant3  D  b_recycle    η0.9   86.56 %   MA 0.8810   触媒 248.9 mL

上位 3 件の差は 0.09pt、触媒量も同一。**plant3 と plant4 は実質同等**で、旧規約で
plant4 が 41.02% と大きく劣って見えたのは規約差の産物（規約を揃えると +45.6pt）。

同時に撤回・修正する記述:

    「plant4 は触媒が 1.9 倍必要」  → 同一（248.9 mL vs 248.9 mL）
    「plant4 の STY は約半分」      → 同等（262.3 vs 262.2 g/(L·h)）
    「(c) 段間の狙いは実測でゼロ」  → わずかに優位。ただし改質条件で減衰
                                      （酢酸メチル比で A +4.7% → B +1.9% → C +0.2% → D +0.1%）

**なぜ規約差がこれほど効いたか。** plant4 の hybrid 床は接触時間が 3 倍あるため
CO を先に食い尽くし（D b_recycle η0.9 で CO 転化 76.1%）、MA 床が CO 不足になる。
そこでは DME/CO = 15.6 と化学量論 1:1 から大きく外れ、DME 転化率は 2.5% しか出ない。
捌けない DME がループに溜まり、パージで持ち出される。上の (3) が「真因は DME パージ」
としたのは現象としては正しいが、その DME は **hybrid 床への触媒の配分過多**が生んで
いた。MA 触媒を増やしても効かない（CO が無いので）。

**段間の水抜き (Cond1) の寄与は実質ゼロ。** カルボニル化の速度式は水阻害を無視して
いる（carbonylation.py「乾燥前提 K_w=0」）ので、水を抜いても分圧が変わるだけ。
規約を揃えた 30 ケースで plant4/plant3 の酢酸メチル比は 1.000〜1.011 に収まった。

**STY と C効率は別の構成を選ぶ。** STY 最良は No.36 plant4 A c_interstage η0.5 で
427.7 g/(L·h)（C効率(戻) 76.01%）、C効率 最良は No.67 で 86.65%（STY 262.6）。
触媒量あたりの生産性を採るか炭素の使い方を採るかで答えが変わる。

    旧規約の結果  examples/output/reformer/       （--sv-mode per-bed）
    新規約の結果  examples/output/reformer_sv3/   （--sv-mode plant3）

────────────────────────────────────────────────────────────────────────
実行方法
────────────────────────────────────────────────────────────────────────
要 Cantera（改質器）と reaction_rate（速度論反応器）。
PYTHONPATH の "." は examples.* を絶対 import するため、"../reaction_rate/src" は
速度論 PFR のため。**どちらも必須**。

■ まず向きを見る（除去なし + (b) + (c) を η=0.9 で = 3 runs）

    PYTHONPATH=.:../reaction_rate/src python3 -u examples/example_reformer_co2removal_plant4.py \
        --cases baseline,b_recycle,c_interstage --eta 0.9 --solve-tol 1e-4 --stop-at-tol

■ 触媒 sizing の規約（--sv-mode）— **plant3 と比べるなら必ず意識すること**

plant3 と plant4 では SV=5000 の適用先が違っていた。同じ「SV=5000」と書いてあり
ながら hybrid 床では 3 倍ずれ、触媒総量が 1.88 倍になる。触媒体積を含む指標
（STY・触媒合計・触媒/MA）は、規約を揃えないと比較が成立しない。

    --sv-mode plant3   （既定）両床とも R1 入口 F を基準に V_hyb=F/15000, V_MA=F/7500
                       = 合計 F/5000 を hybrid:MA = 1:2 で割る。example_plant3 と同一。
    --sv-mode per-bed  各床を**自分の入口**で SV=5000。この検討の元の設計。

**既定が plant3 なので、フラグ無しで回すと examples/output/reformer/ の既存 40 ケース
とは違う結果になる。** あれは per-bed で回したもので、再現には --sv-mode per-bed が要る。

規約を揃えると plant4 は plant3 とほぼ一致した（改質条件 A・baseline）:

                        p4 per-bed   p4 plant3規約    plant3
    酢酸メチル [mol/h]        0.5007       0.4877     0.4876
    触媒 合計 [mL]          382.15       202.95     202.99

段間水抜き (Cond1) の効果は実質ゼロ。カルボニル化の速度式が水阻害を無視している
（carbonylation.py「乾燥前提 K_w=0」）ため。plant4 が baseline で優れて見えたのは
触媒が 1.88 倍あったことによる。

■ 出力先（--outdir）

規約を変えて回すときは**別ディレクトリに出すこと**。ラベルが同じなので同じ場所に
出すと上書きになり、merge_all_cases.py が新旧の混ざった集計を作る。

    --outdir examples/output/reformer_sv3

--outdir は cr.OUT も差し替える。吸収塔サブフローシートは cr.report_caustic() に
任せていて、あれは cr.OUT を見るため（別ディレクトリに落ちて結合が全滅する事故を
一度踏んでいる）。

■ 総当たり（改質条件 4 種 × 除去位置 3 種 × η 3 点 = 40 runs）

    OUT=examples/output/reformer_sv3
    export PYTHONPATH=.:../reaction_rate/src
    for R in A B C D; do
      python3 -u examples/example_reformer_co2removal_plant4.py --reform "$R" \
        --cases baseline,a_upstream,b_recycle,c_interstage --eta 0.5,0.9,0.99 \
        --sv-mode plant3 --outdir "$OUT" --solve-tol 1e-4 --stop-at-tol
    done
    python3 examples/merge_all_cases.py --outdir "$OUT"   # 集計（結合も内部で走る）

plant3 側 28 ケースは規約が変わらないので再計算不要。同じ集計に載せるなら
examples/output/reformer/ から co2removal_R*_{reformer,plant3,caustic}.xlsx と
co2removal_R*_metrics.json を $OUT にコピーすればよい。

■ 旧規約（per-bed）で回す場合 — examples/output/reformer/ の既存 40 ケースの再現

**--sv-mode per-bed を明示すること。** 既定は plant3 なので、付け忘れると別物になる。

    export PYTHONPATH=.:../reaction_rate/src
    for R in A B C D; do
      python3 -u examples/example_reformer_co2removal_plant4.py --reform "$R" \
        --cases baseline,a_upstream,b_recycle,c_interstage --eta 0.5,0.9,0.99 \
        --sv-mode per-bed --solve-tol 1e-4 --stop-at-tol
    done
    python3 examples/merge_all_cases.py      # 既定の出力先 examples/output/reformer/

■ Windows (cmd)

    set PYTHONPATH=.;..\reaction_rate\src
    set OMP_NUM_THREADS=1
    set OPENBLAS_NUM_THREADS=1
    python -u examples\example_reformer_co2removal_plant4.py --reform A --cases baseline,a_upstream,b_recycle,c_interstage --eta 0.5,0.9,0.99 --sv-mode plant3 --outdir examples\output\reformer_sv3 --solve-tol 1e-4 --stop-at-tol

改質条件ごとに分けるのは仕様（1 回の比較の中で固定しないと「改質条件の効果」と
「除去位置の効果」が混ざる）。plant3 版と同じ理由。

**`-u` を付ける理由:** 付けないと stdout がブロックバッファになり、リダイレクト時に
進捗が何も見えなくなる（plant3 版で 52 分間無音になった事例あり）。
**`--solve-tol` について:** plant4 版はもともと既定 1e-4 なので明示は不要だが、
plant3 版と揃えて書いてある。1e-6 のような厳しい値にすると収束が渋いケースで
時間が倍になる（PFR の積分誤差で残差は 3e-6 で頭打ちになるため到達できない）。

■ 出力（examples/output/）

    co2removal_p4R{改質条件}_{ケース}_eta{η}_reformer.xlsx / .html
    co2removal_p4R{改質条件}_{ケース}_eta{η}_plant4.xlsx   / .html
    co2removal_p4R{改質条件}_{ケース}_eta{η}_caustic.xlsx  / .html

ラベルに "p4_" を付けて plant3 版の出力と混ざらないようにしてある。
xlsx は 3 つとも plant3 版と同じ MERGE_BASIS / MERGE_COMPONENTS で行構造を揃えて
あるので、merge_xlsx.py が列を連結するだけで 1 枚のストリーム表になる。

■ 前段 + 後段の同時除去（ab_recycle / ac_interstage）

改質ガスに未転化の CO2 が多い条件（E・F は DryGas の CO2 が 26.8 / 19.3 mol%）では、
反応に入る前に抜く (a) と、ループ内で WGS が生む CO2 を抜く (b)/(c) を同時に使える:

    ab_recycle     T-100（改質器 DryGas → PlantFeed）＋ T-101（Cond2Gas → パージ分岐）
    ac_interstage  T-100（改質器 DryGas → PlantFeed）＋ T-102（Cond1Gas → R2）

除去率は塔ごとに別に与える。前段 T-100 は --eta-up（既定 0.99）、後段は --eta。
--eta-up は組み合わせケースにしか効かない（a_upstream 単独の除去率は従来どおり --eta）。
ラベルは前段の η も含む: p4RE_ab_recycle_up0.99_eta0.9。吸収塔の出力は前段が
co2removal_<label>_caustic_up.*、後段が co2removal_<label>_caustic.*。

    # E・F で前段 0.99 + 後段（循環 / 段間）0.9・0.99
    for R in E F; do
      python3 -u examples/example_reformer_co2removal_plant4.py --reform $R \
        --cases ab_recycle,ac_interstage --eta-up 0.99 --eta 0.9,0.99 \
        --sv-mode plant3 --outdir examples/output/reformer_sv3 --stop-at-tol
    done

一括実行は run_all_cases.sh の RUNS 5 番目の欄（前段 η）で指定する。

■ メタノール合成の速度論モデル（--synthesis-model）

R1 ハイブリッド床の合成側は **既定が VBF**（Vanden Bussche–Froment 1996 原著の前指数）。
`--synthesis-model KOGAS` で Ng 1999（= KOGAS 2008/2021 掲載値）に戻せる。式形も活性化
エネルギー B も共通で、**違うのは前指数 A だけ**（同一単位では KOGAS ≈ 0.43×VBF）。
既定を VBF にしたのは、原著 FIG.5（断熱ベンチ反応器）の再現検証が取れているのが
こちらだから（reaction_rate/examples/vbf_fig5.py）。

改質 A・baseline で両モデルを解いた実測差（KOGAS → VBF）:

    plant4: 酢酸メチル +0.4% / 炭素収率 80.8→81.2% / CO パージ損失 −5%  / 触媒体積 −0.6%
    plant3: 酢酸メチル +2.2% / 炭素収率 78.8→80.5% / CO パージ損失 −21% / 触媒体積 −2.8%

単流の差はもっと大きい（R1 出口 DME 15.8→21.4 mol%）が、パージ 5% の高循環比ループが
吸収するのでプラント指標には波及しない。出力ファイル名はモデルで変わらないので、
両モデルを比べるときは **--outdir を分ける**こと（どちらで回したかは metrics JSON の
"synthesis_model" に残る）。

■ 所要時間（実測）

plant4 は plant3 より重い（変数 165〜177、触媒体積が 2 次元なので外側反復も 2 次元）。

    1 run        平均 13.5 分（最短 5.8 / 最長 24.7）
    総当たり 40 runs   **約 9 時間**
    まず向きを見る 3 runs  約 40 分

    参考: plant3 版は 28 runs で約 5 時間（1 run 平均 11 分）

**総当たりは半日仕事**なので、まず 3 runs で向きを見てから広げること。実際その
段取りで、plant4 の CO2 除去が −57% と桁違いに悪いことが 40 分で分かった
（docstring 冒頭の検証結果）。

1 ケースが収束判定を外しても自動で 1 回だけ緩和再試行するので、途中で止まらない。
失敗したケースは最後に一覧される。
"""

import argparse
import os
import time

import numpy as np

import examples.example_co2_removal as cr      # 吸収塔サブフローシートと出力設定を共有
import examples.example_plant4 as p4
import examples.example_reformer as rf         # 前工程（改質器・新前提）
from chemflow2 import export_mermaid, stream_table, to_excel

OUT = rf.OUT      # examples/output/reformer/（既存の検討と混ざらないよう分離）
# 吸収塔は cr.report_caustic() に任せているが、あれは cr.OUT（= examples/output/）へ
# 書く。ここで差し替えないと caustic だけ別ディレクトリに落ちて merge_xlsx.py が
# 3 ブロック揃わないと判断し、baseline 以外が結合されない。
cr.OUT = OUT

#: 比較の土台にする改質条件。example_reformer.CASES の A〜D。
#: 1 回の比較の中では固定すること（改質条件の効果と除去位置の効果が混ざるため）。
DEFAULT_REFORM = "A"

#: plant4 のストリーム名。plant3 とは番号も名前も違うのでここに集約しておく。
#: （plant3: 7.Purge / 9.MethylAcetate / 5.CondGas / 14.CO2Vent）
S_FEED = "1. Steam1"
S_REACTOR_IN = "2. ReactorIn"
S_COND1_GAS = "4. Cond1Gas"          # R2 の入口（段間除去を入れると 17 に変わる）
S_COND2_GAS = "11. Cond2Gas"         # 循環側（パージ分岐の手前）
S_PURGE = "12. Purge"
S_MA = "15. MethylAcetate"
S_VENT = "18. CO2Vent"
S_SCRUBBED = "17. ScrubbedGas"

#: ケース定義: tag → (改質器側の除去率を使うか, plant4 の co2_position, 塔の名前, 説明)
CASES = {
    "baseline":      (False, "recycle",    None,    "除去なし"),
    "a_upstream":    (True,  "recycle",    "T-100", "(a) 前段: 改質器の下流"),
    "b_recycle":     (False, "recycle",    "T-101", "(b) 循環: Cond2Gas → パージ分岐"),
    "c_interstage":  (False, "interstage", "T-102", "(c) 段間: Cond1Gas → R2"),
    # 前段 + 後段の同時除去。前段 T-100 の除去率は --eta-up、後段は --eta
    "ab_recycle":    (True,  "recycle",    "T-101", "(a)+(b) 前段 + 循環"),
    "ac_interstage": (True,  "interstage", "T-102", "(a)+(c) 前段 + 段間"),
}
#: 前段と後段の塔を同時に使うケース
COMBO = ("ab_recycle", "ac_interstage")
#: 組み合わせケースの前段 T-100 の除去率（--eta-up の既定。E・F の条件表の値）
ETA_UP_DEFAULT = 0.99


def case_label(reform: str, tag: str, eta: float, eta_up: float) -> str:
    """出力ファイル名の接頭辞。組み合わせケースは前段の η も入れる（上書き防止）。"""
    if tag == "baseline":
        return f"p4R{reform}_baseline"
    if tag in COMBO:
        return f"p4R{reform}_{tag}_up{eta_up:g}_eta{eta:g}"
    return f"p4R{reform}_{tag}_eta{eta:g}"


def run_case(tag: str, eta: float, purge: float, reform: dict, label: str,
             solve_tol: float = 1e-4, progress_every: int = 0,
             stop_at_tol: bool = False, solver_tols: float = 1e-12,
             x_scale: str | float = "jac",
             sv_mode: str = p4.SV_MODE_DEFAULT,
             synthesis_model: str = p4.SYNTHESIS_MODEL,
             eta_up: float = ETA_UP_DEFAULT) -> dict:
    """1 ケース解いて、改質側 + plant4 側の指標を返す。

    synthesis_model は R1 のメタノール合成速度論（"VBF" 既定 / "KOGAS"）。
    eta_up は組み合わせケース（ab_recycle / ac_interstage）の前段 T-100 の除去率。
    """
    use_upstream, position, tower, title = CASES[tag]
    combo = tag in COMBO
    up = f"前段 η={eta_up:.0%}, 後段 " if combo else ""
    print(f"\n{'=' * 78}\n=== {label}  {title}（{up}η={eta:.0%}, パージ率={purge:.0%}, "
          f"合成速度論={synthesis_model}）\n{'=' * 78}")

    # --- 前工程（改質器）。(a) を含むときだけ改質器側に T-100 を置く ---
    ref_eta = eta_up if combo else eta          # a_upstream 単独は --eta が前段の除去率
    ref_removal = ref_eta if use_upstream else None
    rp, rst = rf.solve_case(reform, co2_removal=ref_removal)
    DryGas, PlantFeed = rst[3], rst[5]
    rsum = rf.summary(reform, rp, rst)
    print(f"改質器 {reform}: {rsum['温度 [℃]']:.0f}℃ {rsum['圧力']}  "
          f"CH4転化 {rsum['CH4 転化率 [%]']:.2f}% / CO2転化 {rsum['CO2 転化率 [%]']:.2f}% "
          f"/ DryGas {rsum['DryGas 合計 [NL/h]']:.1f} NL/h "
          f"(CO2 {rsum['DryGas CO2 [mol%]']:.2f} mol%)")
    print(stream_table(rp.streams, basis=["mol", "mole_frac"]))
    to_excel(rp.streams, os.path.join(OUT, f"co2removal_{label}_reformer.xlsx"),
             sheet=cr.sheet_name(f"{label}_reformer"),
             basis=cr.MERGE_BASIS, components=cr.MERGE_COMPONENTS)
    export_mermaid(rp, os.path.join(OUT, f"co2removal_{label}_reformer.html"),
                   title=f"Reformer + CO2 removal ({label})", style="diamond")

    if use_upstream:
        # 組み合わせケースは後段の塔と出力名が衝突しないよう kind を分ける
        cr.report_caustic(label, {f: DryGas.flow_of(f) for f in DryGas.formulas},
                          ref_eta, name="T-100",
                          kind="caustic_up" if combo else "caustic")

    # --- 後工程（plant4）。(b)/(c) を含むときだけ plant4 の中に塔を置く ---
    feed = rf.plant_feed(PlantFeed)
    plant_removal = None if tag in ("baseline", "a_upstream") else eta
    problem, streams, v = p4.solve_with_sv(
        feed=feed, co2_removal=plant_removal, co2_position=position,
        purge=purge, solve_tol=solve_tol, progress_every=progress_every,
        stop_at_tol=stop_at_tol, solver_tols=solver_tols,
        solver_kwargs={"x_scale": x_scale}, sv_mode=sv_mode,
        synthesis_model=synthesis_model)

    by = {s.name: s for s in problem.streams}
    Steam1, ReactorIn = by[S_FEED], by[S_REACTOR_IN]
    Purge, MA = by[S_PURGE], by[S_MA]
    # 段間に塔を入れると R2 の入口が Cond1Gas → ScrubbedGas に差し替わる
    r2_in = next(u.inlets[0] for u in problem.units if u.name == "R2 MA bed")

    print(stream_table(problem.streams, basis=["mol", "mole_frac"]))
    to_excel(problem.streams, os.path.join(OUT, f"co2removal_{label}_plant4.xlsx"),
             sheet=cr.sheet_name(f"{label}_plant4"),
             basis=cr.MERGE_BASIS, components=cr.MERGE_COMPONENTS)
    export_mermaid(problem, os.path.join(OUT, f"co2removal_{label}_plant4.html"),
                   title=f"plant4 + CO2 removal ({label})", style="diamond")

    # (b)/(c) の吸収塔は、それぞれ Cond2Gas / Cond1Gas を処理する
    if plant_removal is not None:
        src = by[S_COND1_GAS] if position == "interstage" else by[S_COND2_GAS]
        cr.report_caustic(label, {f: src.flow_of(f) for f in src.formulas},
                          eta, name=tower)

    n_in = float(ReactorIn.total_flow.eval())
    n_r2 = float(r2_in.total_flow.eval())
    ref_vent = next((s for s in rp.streams if s.name == "7. CO2Vent"), None)
    up_removed = ref_vent.flow_of("CO2") if ref_vent is not None else 0.0
    loop_removed = by[S_VENT].flow_of("CO2") if S_VENT in by else 0.0
    ma = MA.flow_of("CH3COOCH3")
    # plant4 ループの CO2 収支（出 − 入）。(a) の前段除去は plant4 の外なので入れない
    net_co2 = Purge.flow_of("CO2") + loop_removed - Steam1.flow_of("CO2")
    return {
        "供給 CO2 [mol/h]": Steam1.flow_of("CO2"),
        "除去 CO2 [mol/h]": up_removed + loop_removed,
        "除去 CO2 前段 [mol/h]": up_removed,
        "除去 CO2 ループ [mol/h]": loop_removed,
        "反応器入口 [mol/h]": n_in,
        "反応器入口 CO2 [mol%]": ReactorIn.flow_of("CO2") / n_in * 100,
        "反応器入口 CO  [mol%]": ReactorIn.flow_of("CO") / n_in * 100,
        # (c) 段間除去の狙いはここ。カルボニル化床に入る CO 分圧を上げること
        "R2入口 CO  [mol%]": r2_in.flow_of("CO") / n_r2 * 100,
        "R2入口 CO2 [mol%]": r2_in.flow_of("CO2") / n_r2 * 100,
        "R2入口 H2O [mol%]": r2_in.flow_of("H2O") / n_r2 * 100,
        "触媒 V1 hybrid [mL]": v[0] * 1e6,
        "触媒 V2 MA床 [mL]": v[1] * 1e6,
        "触媒 合計 [mL]": (v[0] + v[1]) * 1e6,
        "酢酸メチル [mol/h]": ma,
        "CO パージ損失 [mol/h]": Purge.flow_of("CO"),
        "DME パージ [mol/h]": Purge.flow_of("CH3OCH3"),
        "CO2 正味生成 [mol/h]": net_co2,
        "新鮮CO基準 炭素収率 [%]": ma * 3 / Steam1.flow_of("CO") * 100,
        # 投入炭素 = 改質器に入れた CH4 + CO2。改質条件の比較にはこちらを使う。
        "投入炭素基準 収率 [%]": ma * 3 / ((rsum["供給 CH4 [NL/h]"]
                                          + rsum["供給 CO2 [NL/h]"]) / rf.NV) * 100,
        # 供給 CO = MA(3C) + CO パージ + 正味 CO2 + DME パージ(2C) で閉じるはず。
        # 閉じなければ指標の取り違えか、想定外の CO の行き先がある。
        "CO 収支計 [mol/h]": (3 * ma + Purge.flow_of("CO") + net_co2
                              + 2 * Purge.flow_of("CH3OCH3")),
        "供給 CO [mol/h]": Steam1.flow_of("CO"),
    }



def write_metrics(label: str, tag: str, eta: float, metrics: dict, *,
                  plant: str, reform: str, note: str = "",
                  synthesis_model: str = p4.SYNTHESIS_MODEL,
                  eta_up: float | None = None) -> None:
    """指標を xlsx の隣に JSON で残す。eta_up は組み合わせケースの前段除去率（他は None）。

    サマリ集計（merge_all_cases.py）は元々この指標を**標準出力の比較表**から
    拾っていた。だが表は画面に出るだけなので、`| tee` を付け忘れて回すと
    **xlsx は全部揃っているのに指標だけ再現できない**。計算し直す以外に手が無く、
    しかも 1 ケース数分かかる。結果と一緒に残しておけばその事故は起きない。

    比較表そのものは人が読む用に残す（列で並ぶほうが比べやすい）。JSON は
    機械が読む用で、両者は同じ dict から出るので食い違わない。
    """
    import json
    path = os.path.join(OUT, f"co2removal_{label}_metrics.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"label": label, "plant": plant, "reform": reform,
                   "case": tag, "eta": eta, "note": note,
                   "synthesis_model": synthesis_model, "eta_up": eta_up,
                   "metrics": metrics}, f, ensure_ascii=False, indent=1)


def main():
    global OUT                      # --outdir で差し替えるため
    ap = argparse.ArgumentParser(
        description="CO2 除去位置 (a)/(b)/(c) の比較 — 後工程 plant4")
    ap.add_argument("--eta", default="0.90",
                    help="CO2 除去率。カンマ区切りで複数指定すると η スイープ。"
                         "組み合わせケース（ab_recycle / ac_interstage）では後段の除去率")
    ap.add_argument("--eta-up", type=float, default=ETA_UP_DEFAULT,
                    help=f"組み合わせケースの前段 T-100 の除去率（既定 {ETA_UP_DEFAULT:g}）。"
                         "a_upstream 単独には効かない（そちらは --eta）")
    ap.add_argument("--cases", default="baseline,b_recycle,c_interstage",
                    help=f"実行するケース（{'/'.join(CASES)}）をカンマ区切りで")
    ap.add_argument("--reform", default=DEFAULT_REFORM,
                    help=f"土台にする改質条件（{'/'.join(rf.CASES)}）")
    ap.add_argument("--purge", type=float, default=p4.PURGE,
                    help=f"パージ率（既定 {p4.PURGE}）")
    ap.add_argument("--progress-every", type=int, default=200,
                    help="残差評価 N 回ごとに進捗を表示（既定 200、0 で無効）。"
                         "1 回の求解が数十分かかることがあり、無音だと計算中か"
                         "固まったか判別できないため")
    ap.add_argument("--stop-at-tol", action="store_true",
                    help="‖residual‖ が --solve-tol を下回った時点で打ち切る。"
                         "合否判定を満たした瞬間に止めるので、合格ラインをとうに"
                         "下回ってから延々と粘る無駄が無くなる（実測 7〜8 倍速）")
    ap.add_argument("--x-scale", default="jac",
                    help="least_squares の x_scale（既定 'jac'）。'jac' はヤコビアン各列の"
                         "ノルムの逆数から変数ごとのスケールを推定する（Moré 1978）。"
                         "本問題は流量が 25 桁にわたるため、既定の 1.0（全変数を同じ"
                         "物差しで測る）では trust region がうまく働かない。"
                         "'1.0' を渡すと従来の挙動")
    ap.add_argument("--solver-tols", type=float, default=1e-12,
                    help="least_squares の ftol/xtol/gtol に一括で入れる値（既定 1e-12）。"
                         "**実行時間を実際に決めているのはこれ**")
    ap.add_argument("--solve-tol", type=float, default=1e-4,
                    help="Problem.solve の残差ノルム判定（既定 1e-4）。**絶対値**なので"
                         "スケール依存。plant4 は PFR の積分誤差で残差が 3e-6 で"
                         "頭打ちになるため 1e-6 のような厳しい値には到達できない")
    ap.add_argument("--sv-mode", choices=("plant3", "per-bed"), default="plant3",
                    help="触媒体積の決め方。plant3（既定）= 両床とも R1 入口基準で "
                         "V_hyb=F/15000・V_MA=F/7500（example_plant3 と同一規則、"
                         "STY を plant3 と比較できる）。per-bed = 各床を自分の入口で "
                         "SV=5000（examples/output/reformer/ の既存 40 ケースはこちら）")
    ap.add_argument("--outdir", default=OUT,
                    help=f"出力先（既定 {OUT}）。規約を変えて回すときは別ディレクトリに")
    ap.add_argument("--synthesis-model", choices=("VBF", "KOGAS"),
                    default=p4.SYNTHESIS_MODEL,
                    help=f"R1 のメタノール合成速度論（既定 {p4.SYNTHESIS_MODEL}）。"
                         "VBF=Vanden Bussche–Froment 1996 原著 / "
                         "KOGAS=Ng 1999(=KOGAS 掲載値)。式形は同じで前指数 A だけが違い、"
                         "同一単位では KOGAS ≈ 0.43×VBF の活性。⚠ 出力ファイル名は"
                         "モデルで変わらないので、両方を比べるなら --outdir を分けること")
    ap.add_argument("--retry-tol", type=float, default=1e-3,
                    help="1 回目が収束判定を外したときの緩和 solve_tol（既定 1e-3）")
    args = ap.parse_args()

    if args.reform not in rf.CASES:
        ap.error(f"--reform は {list(rf.CASES)} のいずれか")
    reform = args.reform
    etas = [float(e) for e in args.eta.split(",") if e.strip()]
    OUT = args.outdir
    cr.OUT = OUT                       # 吸収塔サブフローシートも同じ場所へ
    os.makedirs(OUT, exist_ok=True)

    tags = [t.strip() for t in args.cases.split(",") if t.strip()]
    for t in tags:
        if t not in CASES:
            ap.error(f"--cases に未知のケース {t!r}（{list(CASES)} のいずれか）")

    # --x-scale は 'jac' か数値。数値なら float に直して渡す
    xs = args.x_scale if args.x_scale == "jac" else float(args.x_scale)

    os.makedirs(OUT, exist_ok=True)

    # baseline は η に依らないので 1 回だけ。その他は η ごとに回す。
    plan: list[tuple[str, float, str]] = []
    for tag in tags:
        if tag == "baseline":
            plan.append((tag, 0.0, case_label(args.reform, tag, 0.0, args.eta_up)))
        else:
            for eta in etas:
                plan.append((tag, eta, case_label(args.reform, tag, eta, args.eta_up)))

    print(f"実行計画: {len(plan)} runs（plant4 は 1 run 15〜30 分, "
          f"合成速度論={args.synthesis_model}）")
    for _tag, eta, label in plan:
        up = f"前段 η={args.eta_up:.0%} + 後段 " if _tag in COMBO else ""
        print(f"  - {label}  {up}η={eta:.0%}")

    # 1 ケースが収束判定を外しても 1 桁緩めて 1 回だけ再試行する（plant3 版と同じ）。
    # plant4 は既定 solve_tol が 1e-4（PFR の積分誤差で残差が 3e-6 で頭打ちになるため）
    # なので、緩和先は 1e-3。
    results, failed, retried = {}, [], []
    for i, (tag, eta, label) in enumerate(plan, 1):
        t0 = time.time()
        # 前回の指標 JSON を先に消す。残したままだと、このケースが失敗したときに
        # **古い値が最新の結果として集計される**（write_metrics は成功時にしか
        # 書かないので、失敗しても JSON は前回のまま残ってしまう）。
        stale_metrics = os.path.join(OUT, f"co2removal_{label}_metrics.json")
        if os.path.exists(stale_metrics):
            os.remove(stale_metrics)
        try:
            results[label] = run_case(tag, eta, args.purge, reform, label,
                                      solve_tol=args.solve_tol,
                                      progress_every=args.progress_every,
                                      stop_at_tol=args.stop_at_tol,
                                      solver_tols=args.solver_tols,
                                      x_scale=xs, sv_mode=args.sv_mode,
                                      synthesis_model=args.synthesis_model,
                                      eta_up=args.eta_up)
            write_metrics(label, tag, eta, results[label],
                          plant="plant4", reform=args.reform,
                          synthesis_model=args.synthesis_model,
                          eta_up=args.eta_up if tag in COMBO else None)
            print(f"[{i}/{len(plan)}] {label} 完了 ({time.time() - t0:.0f}s)")
        except Exception as e:                      # noqa: BLE001 — 打ち切らず続行
            print(f"[{i}/{len(plan)}] {label} 1回目失敗: {type(e).__name__}: {e}")
            print(f"    → solve_tol を {args.retry_tol:g} に緩めて再試行")
            try:
                results[label] = run_case(tag, eta, args.purge, reform, label,
                                          solve_tol=args.retry_tol,
                                          progress_every=args.progress_every,
                                          stop_at_tol=args.stop_at_tol,
                                          solver_tols=args.solver_tols,
                                          x_scale=xs, sv_mode=args.sv_mode,
                                          synthesis_model=args.synthesis_model,
                                          eta_up=args.eta_up)
                retried.append(label)
                write_metrics(label, tag, eta, results[label],
                              plant="plant4", reform=args.reform, note="緩和判定",
                              synthesis_model=args.synthesis_model,
                              eta_up=args.eta_up if tag in COMBO else None)
                print(f"[{i}/{len(plan)}] {label} 完了（緩和判定） "
                      f"({time.time() - t0:.0f}s)")
            except Exception as e2:                 # noqa: BLE001
                failed.append((label, f"{type(e2).__name__}: {e2}"))
                print(f"[{i}/{len(plan)}] {label} 失敗 ({time.time() - t0:.0f}s): "
                      f"{type(e2).__name__}: {e2}")

    if len(results) > 1:
        print(f"\n{'=' * 78}\n=== 除去位置の比較（plant4・改質条件 {args.reform} 固定・"
              f"パージ率 {args.purge:.0%}）\n{'=' * 78}")
        metrics = list(next(iter(results.values())))
        heads = {t: t[len(f"p4R{args.reform}") + 1:] or "baseline" for t in results}
        print(f"{'指標':>24s}" + "".join(f"{heads[t]:>18s}" for t in results))
        for m in metrics:
            print(f"{m:>24s}" + "".join(f"{results[t][m]:18.4f}" for t in results))
        print("\n判定: 酢酸メチルが「除去なし」より増えていれば、plant4 では CO2 除去が効く。\n"
              "      plant3 では 28 runs すべてで減った。plant4 は Cond1 で H2O を抜くぶん\n"
              "      順方向 WGS が弱まるはず、というのが仮説（docstring 参照）。\n"
              "      「CO2 正味生成」の増分が plant3 より小さければ、その仮説どおり。")

    if retried:
        print(f"\n※ 緩和判定（solve_tol={args.retry_tol:g}）で解いたケース {len(retried)} 件: "
              f"{', '.join(retried)}")
    if failed:
        print(f"\n⚠ 収束しなかったケース {len(failed)} 件:")
        for label, msg in failed:
            print(f"  - {label}: {msg}")


if __name__ == "__main__":
    main()
