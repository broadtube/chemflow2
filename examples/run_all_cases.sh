#!/usr/bin/env bash
# 改質器 × 後工程（plant3 / plant4 / plant5）× CO2 除去のケースを一括で解き、集計まで通す。
# 既定は従来の 68 ケース（plant3 28 + plant4 40、改質条件 A〜D）。
#
# これまで手順は merge_all_cases.py の docstring にコピペ用として書いてあるだけで、
# 実行可能な形が無かった。--reform が 1 条件しか取らないので 8 回に分けて回す必要があり、
# 手で打つと取りこぼす（実際、K3 修正後の再計算で必要になった）。
#
# ────────────────────────────────────────────────────────────────────────
# 使い方
# ────────────────────────────────────────────────────────────────────────
#   bash examples/run_all_cases.sh                     # 既定（従来の 68 ケース）
#   JOBS=3 bash examples/run_all_cases.sh              # 3 並列
#   SV_MODE=plant3 OUT=examples/output/reformer_sv3 \
#     bash examples/run_all_cases.sh                   # plant4 を新規約で回す
#
#   OUT       出力先ディレクトリ（既定 examples/output/reformer）
#   SV_MODE   plant4 の触媒 sizing 規約: per-bed（既定・この検討の元の設計）/ plant3
#             ⚠️ 規約を変えるときは OUT も変えること。ラベルが同じなので上書きになる
#             plant5 には効かない（plant5 は常に plant3 規約と同じ割り付け）
#   JOBS      同時実行数（既定 1）。各ソルバは単スレッドなので JOBS ≤ コア数-2 が目安
#   RUNS      回す組み合わせ（下記）。既定は従来の 68 ケース
#   PYTHONPATH  既定 .:../reaction_rate/src（Cantera と reaction_rate の両方が要る）
#
# ⚠️ 既存の JSON / xlsx は上書きされる。前の結果を残すなら OUT を分けるかコピーしておく。
#
# ────────────────────────────────────────────────────────────────────────
# RUNS: 一部の組み合わせだけ回す
# ────────────────────────────────────────────────────────────────────────
# 空白区切りで「反応管:改質条件:除去位置:η[:前段η]」を並べる。各欄の中はカンマ区切り。
#
#   反応管    plant3 / plant4 / plant5
#   改質条件  A〜F（E・F は 875℃・1.47 MPaG の供給全固定。example_reformer.CASES）
#   除去位置  baseline / a_upstream / b_recycle / c_interstage（c は plant4 / plant5）
#               baseline     除去なし（η に依らないので η を何個書いても 1 ケース）
#               a_upstream   (a) 前段: 改質器の下流
#               b_recycle    (b) 循環: 凝縮器ガス → パージ分岐の手前
#                              plant5 では「ハイブリッド床（R2）の後の Cond2 ガス」
#               c_interstage (c) 段間（「中間」）: plant4 は Cond1 ガス → R2、
#                              plant5 は Cond1 ガス → M2（MA 床とハイブリッド床の間）
#               ab_recycle   (a)+(b) 前段 T-100 と循環 T-101 を同時に（plant4 / plant5）
#               ac_interstage (a)+(c) 前段 T-100 と段間 T-102 を同時に（plant4 / plant5）
#                              段間は plant4 が Cond1 ガス → R2、plant5 が Cond1 ガス → M2
#   η         CO2 除去率（組み合わせケースでは後段の塔の除去率）
#   前段η     省略可。組み合わせケースの前段 T-100 の除去率（--eta-up、既定 0.99）。
#             a_upstream 単独の除去率は η 欄のほう。plant3 には指定できない
#
# 1 項目 = 改質条件ごとに 1 回の実行（--reform が 1 条件しか取らないため）。
#
# 既定（従来の 68 ケース）:
#   RUNS="plant3:A,B,C,D:baseline,a_upstream,b_recycle:0.5,0.9,0.99
#         plant4:A,B,C,D:baseline,a_upstream,b_recycle,c_interstage:0.5,0.9,0.99"
#
# 例 1: plant4 × D の中間（段間）η=0.99、plant4 × E,F の baseline と中間 η=0.99、
#       plant5 × D の除去 η=0.99、plant5 × E,F の baseline と除去 η=0.99（計 10 ケース）。
#       （この例を書いた時点では plant5 に段間が無かったので plant5 側は b_recycle。
#         plant5 の段間 c_interstage を回すなら plant5:D:c_interstage:0.99 のように書く）
#       plant4 と plant5 の触媒量を同じ規則にするため SV_MODE=plant3、出力は新規約の場所へ:
#
#     SV_MODE=plant3 OUT=examples/output/reformer_sv3 JOBS=3 \
#     RUNS="plant4:D:c_interstage:0.99 \
#           plant4:E,F:baseline,c_interstage:0.99 \
#           plant5:D:b_recycle:0.99 \
#           plant5:E,F:baseline,b_recycle:0.99" \
#       bash examples/run_all_cases.sh
#
#     → 実行は 6 回（plant4 D / E / F、plant5 D / E / F。改質条件ごとに 1 回）、ケースは
#       p4RD_c_interstage_eta0.99, p4RE_baseline, p4RE_c_interstage_eta0.99,
#       p4RF_baseline, p4RF_c_interstage_eta0.99, p5RD_b_recycle_eta0.99,
#       p5RE_baseline, p5RE_b_recycle_eta0.99, p5RF_baseline, p5RF_b_recycle_eta0.99
#       の 10 ケース。
#
# 例 2: plant5 を全改質条件 × 全除去位置で（42 ケース）
#     OUT=examples/output/reformer_sv3 \
#     RUNS="plant5:A,B,C,D,E,F:baseline,a_upstream,b_recycle:0.5,0.9,0.99" \
#       bash examples/run_all_cases.sh
#
# 例 3: 追加ケース No.69〜144 をすべて（plant3 E,F 14 + plant4 E,F 20 + plant5 A〜F 42
#       = 76 ケース、実行 10 回）。番号の割り当ては merge_all_cases.py の docstring 参照。
#
#     JOBS=3 \
#     RUNS="plant3:E,F:baseline,a_upstream,b_recycle:0.5,0.9,0.99 \
#           plant4:E,F:baseline,a_upstream,b_recycle,c_interstage:0.5,0.9,0.99 \
#           plant5:A,B,C,D,E,F:baseline,a_upstream,b_recycle:0.5,0.9,0.99" \
#       bash examples/run_all_cases.sh
#
#     ⚠️ plant3 版は --outdir を持たず、出力先が examples/output/reformer/ に固定。
#     そのため OUT は既定（examples/output/reformer）のままにして、No.1〜68 と同じ場所に
#     揃える。この場所の既存 68 ケースは plant4 が per-bed 規約なので SV_MODE も既定のまま。
#     plant4 を plant3 規約（SV_MODE=plant3, OUT=examples/output/reformer_sv3）で回すときは、
#     plant3 E,F の結果（co2removal_R{E,F}_*）が examples/output/reformer/ に出るので、
#     集計前に OUT へコピーしてから merge_all_cases.py --outdir "$OUT" を回し直すこと。
#
# 例 4: 前段 + 後段の同時除去を E・F で（前段 0.99 固定、後段 0.9 と 0.99。計 16 ケース）
#     SV_MODE=plant3 OUT=examples/output/reformer_sv3 JOBS=3 \
#     RUNS="plant4:E,F:ab_recycle,ac_interstage:0.9,0.99:0.99 \
#           plant5:E,F:ab_recycle,ac_interstage:0.9,0.99:0.99" \
#       bash examples/run_all_cases.sh
#
#     → p4RE_ab_recycle_up0.99_eta0.9 のように前段の η がラベルに入る。
#
# 例 6: plant5 の段間単独 c_interstage を全改質条件で（No.217〜234、18 ケース、実行 6 回）
#     OUT=examples/output/reformer_sv3 JOBS=3 \
#     RUNS="plant5:A,B,C,D,E,F:c_interstage:0.5,0.9,0.99" \
#       bash examples/run_all_cases.sh
#
# 例 5: 組み合わせケース No.145〜216 をすべて（plant4 36 + plant5 36 = 72 ケース、実行 12 回）。
#       集計の索引は前段 η = 0.99 固定なので、前段η 欄は 0.99（省略しても既定 0.99）。
#     SV_MODE=plant3 OUT=examples/output/reformer_sv3 JOBS=3 \
#     RUNS="plant4:A,B,C,D,E,F:ab_recycle,ac_interstage:0.5,0.9,0.99:0.99 \
#           plant5:A,B,C,D,E,F:ab_recycle,ac_interstage:0.5,0.9,0.99:0.99" \
#       bash examples/run_all_cases.sh
#
# 集計（merge_all_cases.py）は OUT にある結果をすべて拾う。今回回していないケースも
# 前回の結果が OUT に残っていれば載るので、⚠️ **コード版の違う結果が混ざり得る**
# （例: 合成速度論を VBF に替える前の JSON には "synthesis_model" が無い）。
# 混ぜたくなければ OUT を新しくする。
#
# ────────────────────────────────────────────────────────────────────────
# ログ
# ────────────────────────────────────────────────────────────────────────
# merge_all_cases.py の parse_log() は「######## plant3 REFORM=A ########」の見出しで
# 区間を判別する。並列実行すると 1 本のログでは混ざるので、**実行ごとに別ログに書き、
# 最後に RUNS の順で結合する**。集計自体は JSON から作れるのでログは必須ではない。
#
# 所要時間の実測: 逐次で plant3 約 3.3 h + plant4 約 2.8 h = 6 h 強（既定の 68 ケース）。
# plant5 は 1 ケース 3〜18 分（2026-11-29 の A・E 4 ケース）。
set -euo pipefail

OUT=${OUT:-examples/output/reformer}
SV_MODE=${SV_MODE:-per-bed}
JOBS=${JOBS:-1}
RUNS=${RUNS:-"plant3:A,B,C,D:baseline,a_upstream,b_recycle:0.5,0.9,0.99 plant4:A,B,C,D:baseline,a_upstream,b_recycle,c_interstage:0.5,0.9,0.99"}
export PYTHONPATH=${PYTHONPATH:-.:../reaction_rate/src}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

COMMON=(--solve-tol 1e-4 --stop-at-tol --outdir "$OUT")
mkdir -p "$OUT"

script_for() {                    # $1=plant3|plant4|plant5
    case "$1" in
        plant3) echo examples/example_reformer_co2removal.py ;;
        plant4) echo examples/example_reformer_co2removal_plant4.py ;;
        plant5) echo examples/example_reformer_co2removal_plant5.py ;;
        *) echo "未知の反応管: $1" >&2; return 1 ;;
    esac
}

run_one() {                       # $1=plant $2=改質条件 $3=除去位置 $4=η $5=ログ $6=前段η(空可)
    local plant=$1 R=$2 cases=$3 etas=$4 log=$5 eta_up=${6:-} script extra=()
    script=$(script_for "$plant")
    case "$plant" in
        plant3) extra=() ;;
        plant4) extra=(--sv-mode "$SV_MODE") ;;
        plant5) extra=() ;;
    esac
    [ -n "$eta_up" ] && extra+=(--eta-up "$eta_up")
    # plant3 版は --outdir を持たない（出力先は examples/output/reformer/ 固定）
    local common=("${COMMON[@]}")
    [ "$plant" = plant3 ] && common=(--solve-tol 1e-4 --stop-at-tol)
    echo "[$(date +%H:%M:%S)] start $plant REFORM=$R  cases=$cases  eta=$etas"
    python3 -u "$script" --reform "$R" --cases "$cases" --eta "$etas" \
        "${common[@]}" "${extra[@]}" > "$log" 2>&1
    echo "[$(date +%H:%M:%S)] done  $plant REFORM=$R"
}

# --- RUNS を展開して投入（改質条件ごとに 1 実行）---
LOGS=()                           # 結合用: "plant R logpath"
i=0
for item in $RUNS; do
    IFS=: read -r plant reforms cases etas eta_up <<< "$item"
    if [ -z "${etas:-}" ]; then
        echo "RUNS の書式エラー: '$item'（反応管:改質条件:除去位置:η[:前段η]）" >&2; exit 1
    fi
    if [ "$plant" = plant3 ] && [ -n "${eta_up:-}" ]; then
        echo "RUNS: plant3 には前段η を指定できない: '$item'" >&2; exit 1
    fi
    script_for "$plant" > /dev/null
    for R in ${reforms//,/ }; do
        i=$((i + 1))
        log="$OUT/sweep_${plant}_${R}_${i}.log"
        LOGS+=("$plant $R $log")
        run_one "$plant" "$R" "$cases" "$etas" "$log" "${eta_up:-}" &
        while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
    done
done
wait

# --- ログを RUNS の順に結合してから集計 ---
LOG="$OUT/sweep.log"
: > "$LOG"
for entry in "${LOGS[@]}"; do
    read -r plant R log <<< "$entry"
    echo "######## $plant REFORM=$R ########" >> "$LOG"
    cat "$log" >> "$LOG"
done

n=$(ls "$OUT"/*_metrics.json 2>/dev/null | wc -l)
echo "metrics JSON: $n 件（OUT にある全件。今回の実行分以外も含む）"
python3 examples/merge_all_cases.py --outdir "$OUT" --log "$LOG"
