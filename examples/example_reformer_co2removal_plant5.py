r"""サンプル: 新しい改質器前提での CO2 除去位置の比較 — 後工程 plant5（カルボニル化床が前）。

example_reformer_co2removal_plant4.py の**後工程を plant5 に差し替えた版**。既存ファイルには
触れず、出力は同じ examples/output/reformer/ にラベル "p5R" を付けて置く。

────────────────────────────────────────────────────────────────────────
plant5 の構成と除去位置
────────────────────────────────────────────────────────────────────────
    plant4:  M1 → R1(合成+脱水) → Cond1 → R2(カルボニル化) → Cond2 ┬ ガス → SP-gas → M1
    plant5:  M1 → R1(カルボニル化) → Cond1 ┬ ガス → M2 → R2(合成+脱水) → Cond2 ┬ ガス → SP-gas → M1
                                           └ 液 → Col3 → MA                     └ 液 → Col1 → Col2
                                                                                        └ MeOH → M2

    (a) 前段   改質器の下流・plant5 へ渡す手前   T-100  ← plant3/plant4 版と同じ
    (b) 循環   Cond2Gas とパージ分岐の間         T-101  ← ハイブリッド床の直後
    (c) 段間   Cond1Gas と M2 の間               T-102  ← MA 床とハイブリッド床の間

(b) はハイブリッド床（WGS で CO2 が生じる場所）の直後なので、生じた CO2 をすぐ抜ける。
(c) はハイブリッド床に入る前に抜く（生じた CO2 は一度 MA 床を通ってから抜ける）。
plant4 の (c) は Cond1Gas → R2（カルボニル化床の手前）で、反応器の順序が逆なので
同じ「段間」でも抜く前後の床が入れ替わる。

    # (c) 段間単独を E で η 0.9・0.99
    PYTHONPATH=.:../reaction_rate/src python3 -u examples/example_reformer_co2removal_plant5.py \
        --reform E --cases c_interstage --eta 0.9,0.99 \
        --outdir examples/output/reformer_sv3 --stop-at-tol

触媒は plant4（--sv-mode plant3）と同じ割り付けで、反応器の順序だけが逆:
    カルボニル化床（R1）SV 7,500 /h、ハイブリッド床（R2）SV 15,000 /h、どちらも R1 入口基準。

仮説（docs/plant5_design.md §6）: 新鮮 CO をカルボニル化床が先に受けるので、plant4 の
「ハイブリッド床が CO を食い尽くして MA 床が CO 不足」が解消する。一方、生成 DME は
MA 床を通る前にパージ分岐を通るので、DME パージ損失は増える方向。指標の
「R1入口 DME/CO」「R1 DME転化率」「R2入口 H2/CO」「DME パージ」でこの綱引きを見る。

改質条件は example_reformer.CASES の A〜F（E・F は 875℃・1.47 MPaG の供給全固定）。

────────────────────────────────────────────────────────────────────────
実行
────────────────────────────────────────────────────────────────────────
    PYTHONPATH=.:../reaction_rate/src python3 -u examples/example_reformer_co2removal_plant5.py \
        --reform A --cases baseline,a_upstream,b_recycle --eta 0.9

1 ケースが収束判定を外しても 1 桁緩めて 1 回だけ再試行する（plant4 版と同じ）。

────────────────────────────────────────────────────────────────────────
前段 + 後段の同時除去（ab_recycle / ac_interstage）
────────────────────────────────────────────────────────────────────────
改質ガスに未転化の CO2 が多い条件（E・F は DryGas の CO2 が 26.8 / 19.3 mol%）向けに、
反応に入る前の T-100 と、ループ内の塔を同時に使う:

    ab_recycle     T-100（改質器 DryGas → PlantFeed）＋ T-101（Cond2Gas → パージ分岐）
    ac_interstage  T-100（改質器 DryGas → PlantFeed）＋ T-102（Cond1Gas → M2）

ab_recycle はハイブリッド床の後（WGS で生じた CO2 を生成直後に）、ac_interstage は
MA 床とハイブリッド床の間（ハイブリッド床に入る前に）ループの CO2 を抜く。

前段 T-100 の除去率は --eta-up（既定 0.99）、後段は --eta。--eta-up は組み合わせ
ケースにしか効かない（a_upstream 単独の除去率は従来どおり --eta）。
ラベルは前段の η も含む: p5RE_ab_recycle_up0.99_eta0.9。吸収塔の出力は前段が
co2removal_<label>_caustic_up.*、後段が co2removal_<label>_caustic.*。

    # E・F で前段 0.99 + 後段（循環 / 段間）0.9・0.99
    for R in E F; do
      PYTHONPATH=.:../reaction_rate/src python3 -u examples/example_reformer_co2removal_plant5.py \
        --reform $R --cases ab_recycle,ac_interstage --eta-up 0.99 --eta 0.9,0.99 \
        --outdir examples/output/reformer_sv3 --stop-at-tol
    done

一括実行は run_all_cases.sh の RUNS 5 番目の欄（前段 η）で指定する。
"""

import argparse
import os
import time

import examples.example_co2_removal as cr      # 吸収塔サブフローシートと出力設定を共有
import examples.example_plant5 as p5
import examples.example_reformer as rf         # 前工程（改質器・新前提）
from chemflow2 import export_mermaid, stream_table, to_excel

OUT = rf.OUT      # examples/output/reformer/（plant3/plant4 版と同じ場所。ラベルで区別）
cr.OUT = OUT      # 吸収塔の出力も同じ場所へ（merge_xlsx.py が 3 ブロック揃えて結合できるように）

#: 比較の土台にする改質条件。example_reformer.CASES の A〜F。
DEFAULT_REFORM = "A"

#: plant5 のストリーム名（plant4 とは番号も並びも違うのでここに集約）
S_FEED = "1. Steam1"
S_REACTOR_IN = "2. ReactorIn"
S_R1_OUT = "3. R1Out"
S_R2_IN = "8. R2In"
S_COND1_GAS = "4. Cond1Gas"          # 段間（M2 の手前）= ac_interstage の後段塔入口
S_COND2_GAS = "10. Cond2Gas"         # 循環側（パージ分岐の手前）= (b) の塔入口
S_PURGE = "16. Purge"
S_MA = "6. MethylAcetate"
S_VENT = "19. CO2Vent"

#: ケース定義: tag → (改質器側の除去率を使うか, plant5 内の塔の位置 or None, 塔の名前, 説明)
CASES = {
    "baseline":      (False, None,         None,    "除去なし"),
    "a_upstream":    (True,  None,         "T-100", "(a) 前段: 改質器の下流"),
    "b_recycle":     (False, "recycle",    "T-101", "(b) 循環: Cond2Gas → パージ分岐"),
    "c_interstage":  (False, "interstage", "T-102", "(c) 段間: Cond1Gas → M2"),
    # 前段 + 後段の同時除去。前段 T-100 の除去率は --eta-up、後段は --eta
    "ab_recycle":    (True,  "recycle",    "T-101", "(a)+(b) 前段 + 循環"),
    "ac_interstage": (True,  "interstage", "T-102", "(a)+(c) 前段 + 段間: Cond1Gas → M2"),
}
#: 前段と後段の塔を同時に使うケース
COMBO = ("ab_recycle", "ac_interstage")
#: 組み合わせケースの前段 T-100 の除去率（--eta-up の既定。E・F の条件表の値）
ETA_UP_DEFAULT = 0.99


def case_label(reform: str, tag: str, eta: float, eta_up: float) -> str:
    """出力ファイル名の接頭辞。組み合わせケースは前段の η も入れる（上書き防止）。"""
    if tag == "baseline":
        return f"p5R{reform}_baseline"
    if tag in COMBO:
        return f"p5R{reform}_{tag}_up{eta_up:g}_eta{eta:g}"
    return f"p5R{reform}_{tag}_eta{eta:g}"


def run_case(tag: str, eta: float, purge: float, reform: str, label: str,
             solve_tol: float = 1e-4, progress_every: int = 0,
             stop_at_tol: bool = False, solver_tols: float = 1e-12,
             x_scale: str | float = "jac",
             synthesis_model: str = p5.SYNTHESIS_MODEL,
             eta_up: float = ETA_UP_DEFAULT) -> dict:
    """1 ケース解いて、改質側 + plant5 側の指標を返す。

    eta_up は組み合わせケース（ab_recycle / ac_interstage）の前段 T-100 の除去率。
    """
    use_upstream, position, tower, title = CASES[tag]
    combo = tag in COMBO
    up = f"前段 η={eta_up:.0%}, 後段 " if combo else ""
    print(f"\n{'=' * 78}\n=== {label}  {title}（{up}η={eta:.0%}, パージ率={purge:.0%}, "
          f"合成速度論={synthesis_model}）\n{'=' * 78}")

    # --- 前工程（改質器）。(a) を含むときだけ改質器側に T-100 を置く ---
    ref_eta = eta_up if combo else eta          # a_upstream 単独は --eta が前段の除去率
    rp, rst = rf.solve_case(reform, co2_removal=ref_eta if use_upstream else None)
    DryGas, PlantFeed = rst[3], rst[5]
    rsum = rf.summary(reform, rp, rst)
    print(f"改質器 {reform}: {rsum['温度 [℃]']:.0f}℃ {rsum['圧力']}  "
          f"CH4転化 {rsum['CH4 転化率 [%]']:.2f}% / CO2転化 {rsum['CO2 転化率 [%]']:.2f}% "
          f"/ DryGas {rsum['DryGas 合計 [NL/h]']:.1f} NL/h "
          f"(CO2 {rsum['DryGas CO2 [mol%]']:.2f} mol%)")
    rf.check_expected(reform, rsum)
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

    # --- 後工程（plant5）。(b) を含むときだけ plant5 の中に T-101 を置く ---
    feed = rf.plant_feed(PlantFeed)
    problem, streams, v_tot = p5.solve_with_sv(
        feed=feed, co2_removal=eta if position else None, purge=purge,
        co2_position=position or "recycle",
        solve_tol=solve_tol, progress_every=progress_every,
        stop_at_tol=stop_at_tol, solver_tols=solver_tols,
        solver_kwargs={"x_scale": x_scale}, synthesis_model=synthesis_model)

    by = {s.name: s for s in problem.streams}
    Steam1, ReactorIn, R1Out = by[S_FEED], by[S_REACTOR_IN], by[S_R1_OUT]
    R2In, Purge, MA = by[S_R2_IN], by[S_PURGE], by[S_MA]

    print(stream_table(problem.streams, basis=["mol", "mole_frac"]))
    to_excel(problem.streams, os.path.join(OUT, f"co2removal_{label}_plant5.xlsx"),
             sheet=cr.sheet_name(f"{label}_plant5"),
             basis=cr.MERGE_BASIS, components=cr.MERGE_COMPONENTS)
    export_mermaid(problem, os.path.join(OUT, f"co2removal_{label}_plant5.html"),
                   title=f"plant5 + CO2 removal ({label})", style="diamond")

    if position:
        src = by[S_COND1_GAS] if position == "interstage" else by[S_COND2_GAS]
        cr.report_caustic(label, {f: src.flow_of(f) for f in src.formulas}, eta, name=tower)

    v_ma, v_hyb = p5.catalyst_volumes(v_tot)
    n_in = float(ReactorIn.total_flow.eval())
    ref_vent = next((s for s in rp.streams if s.name == "7. CO2Vent"), None)
    up_removed = ref_vent.flow_of("CO2") if ref_vent is not None else 0.0
    loop_removed = by[S_VENT].flow_of("CO2") if S_VENT in by else 0.0
    ma = MA.flow_of("CH3COOCH3")
    dme_in = ReactorIn.flow_of("CH3OCH3")
    # plant5 ループの CO2 収支（出 − 入）。(a) の前段除去は plant5 の外なので入れない
    net_co2 = Purge.flow_of("CO2") + loop_removed - Steam1.flow_of("CO2")
    return {
        "供給 CO2 [mol/h]": Steam1.flow_of("CO2"),
        "除去 CO2 [mol/h]": up_removed + loop_removed,
        "除去 CO2 前段 [mol/h]": up_removed,
        "除去 CO2 ループ [mol/h]": loop_removed,
        "反応器入口 [mol/h]": n_in,
        "反応器入口 CO2 [mol%]": ReactorIn.flow_of("CO2") / n_in * 100,
        "反応器入口 CO  [mol%]": ReactorIn.flow_of("CO") / n_in * 100,
        # plant5 で効くはずの量（docs/plant5_design.md §6 の仮説を見るための指標）
        "R1入口 DME/CO [-]": dme_in / ReactorIn.flow_of("CO"),
        "R1 DME転化率 [%]": (dme_in - R1Out.flow_of("CH3OCH3")) / dme_in * 100,
        "R2入口 H2/CO [-]": R2In.flow_of("H2") / R2In.flow_of("CO"),
        "触媒 MA床(R1) [mL]": v_ma * 1e6,
        "触媒 hybrid(R2) [mL]": v_hyb * 1e6,
        "触媒 合計 [mL]": v_tot * 1e6,
        "酢酸メチル [mol/h]": ma,
        "CO パージ損失 [mol/h]": Purge.flow_of("CO"),
        "DME パージ [mol/h]": Purge.flow_of("CH3OCH3"),
        "CO2 正味生成 [mol/h]": net_co2,
        "新鮮CO基準 炭素収率 [%]": ma * 3 / Steam1.flow_of("CO") * 100,
        "投入炭素基準 収率 [%]": ma * 3 / ((rsum["供給 CH4 [NL/h]"]
                                          + rsum["供給 CO2 [NL/h]"]) / rf.NV) * 100,
        # 供給 CO = MA(3C) + CO パージ + 正味 CO2 + DME パージ(2C) で閉じるはず
        "CO 収支計 [mol/h]": (3 * ma + Purge.flow_of("CO") + net_co2
                              + 2 * Purge.flow_of("CH3OCH3")),
        "供給 CO [mol/h]": Steam1.flow_of("CO"),
    }


def write_metrics(label: str, tag: str, eta: float, metrics: dict, *,
                  reform: str, note: str = "",
                  synthesis_model: str = p5.SYNTHESIS_MODEL,
                  eta_up: float | None = None) -> None:
    """指標を xlsx の隣に JSON で残す（plant4 版と同じ形式。plant="plant5"）。

    eta_up は組み合わせケースの前段除去率（他は None）。
    """
    import json
    path = os.path.join(OUT, f"co2removal_{label}_metrics.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump({"label": label, "plant": "plant5", "reform": reform,
                   "case": tag, "eta": eta, "note": note,
                   "synthesis_model": synthesis_model, "eta_up": eta_up,
                   "metrics": metrics}, f, ensure_ascii=False, indent=1)


def main():
    global OUT                      # --outdir で差し替えるため
    ap = argparse.ArgumentParser(description="CO2 除去位置 (a)/(b)/(c)/(a)+(b)/(a)+(c) の比較 — 後工程 plant5")
    ap.add_argument("--eta", default="0.90",
                    help="CO2 除去率。カンマ区切りで複数指定すると η スイープ。"
                         "組み合わせケース（ab_recycle / ac_interstage）では後段の除去率")
    ap.add_argument("--eta-up", type=float, default=ETA_UP_DEFAULT,
                    help=f"組み合わせケースの前段 T-100 の除去率（既定 {ETA_UP_DEFAULT:g}）。"
                         "a_upstream 単独には効かない（そちらは --eta）")
    ap.add_argument("--cases", default="baseline,a_upstream,b_recycle",
                    help=f"実行するケース（{'/'.join(CASES)}）をカンマ区切りで")
    ap.add_argument("--reform", default=DEFAULT_REFORM,
                    help=f"土台にする改質条件（{'/'.join(rf.CASES)}）")
    ap.add_argument("--purge", type=float, default=p5.PURGE,
                    help=f"パージ率（既定 {p5.PURGE}）")
    ap.add_argument("--progress-every", type=int, default=200,
                    help="残差評価 N 回ごとに進捗を表示（既定 200、0 で無効）")
    ap.add_argument("--stop-at-tol", action="store_true",
                    help="‖residual‖ が --solve-tol を下回った時点で打ち切る")
    ap.add_argument("--x-scale", default="jac",
                    help="least_squares の x_scale（既定 'jac'。'1.0' で従来の挙動）")
    ap.add_argument("--solver-tols", type=float, default=1e-12,
                    help="least_squares の ftol/xtol/gtol に一括で入れる値（既定 1e-12）")
    ap.add_argument("--solve-tol", type=float, default=1e-4,
                    help="Problem.solve の残差ノルム判定（既定 1e-4。PFR の積分誤差で"
                         "残差は ~3e-6 で頭打ちになる）")
    ap.add_argument("--retry-tol", type=float, default=1e-3,
                    help="1 回目が収束判定を外したときの緩和 solve_tol（既定 1e-3）")
    ap.add_argument("--outdir", default=OUT,
                    help=f"出力先（既定 {OUT}）")
    ap.add_argument("--synthesis-model", choices=("VBF", "KOGAS"),
                    default=p5.SYNTHESIS_MODEL,
                    help=f"R2 のメタノール合成速度論（既定 {p5.SYNTHESIS_MODEL}）。"
                         "⚠ 出力ファイル名はモデルで変わらないので、両方を比べるなら"
                         " --outdir を分けること")
    args = ap.parse_args()

    if args.reform not in rf.CASES:
        ap.error(f"--reform は {list(rf.CASES)} のいずれか")
    etas = [float(e) for e in args.eta.split(",") if e.strip()]
    OUT = args.outdir
    cr.OUT = OUT
    os.makedirs(OUT, exist_ok=True)

    tags = [t.strip() for t in args.cases.split(",") if t.strip()]
    for t in tags:
        if t not in CASES:
            ap.error(f"--cases に未知のケース {t!r}（{list(CASES)} のいずれか）")
    xs = args.x_scale if args.x_scale == "jac" else float(args.x_scale)

    # baseline は η に依らないので 1 回だけ。その他は η ごとに回す。
    plan: list[tuple[str, float, str]] = []
    for tag in tags:
        if tag == "baseline":
            plan.append((tag, 0.0, case_label(args.reform, tag, 0.0, args.eta_up)))
        else:
            for eta in etas:
                plan.append((tag, eta, case_label(args.reform, tag, eta, args.eta_up)))

    print(f"実行計画: {len(plan)} runs（合成速度論={args.synthesis_model}）")
    for _tag, eta, label in plan:
        up = f"前段 η={args.eta_up:.0%} + 後段 " if _tag in COMBO else ""
        print(f"  - {label}  {up}η={eta:.0%}")

    kw = dict(progress_every=args.progress_every, stop_at_tol=args.stop_at_tol,
              solver_tols=args.solver_tols, x_scale=xs,
              synthesis_model=args.synthesis_model, eta_up=args.eta_up)
    results, failed, retried = {}, [], []
    for i, (tag, eta, label) in enumerate(plan, 1):
        t0 = time.time()
        # 前回の指標 JSON を先に消す（失敗したときに古い値が最新として集計されないように）
        stale = os.path.join(OUT, f"co2removal_{label}_metrics.json")
        if os.path.exists(stale):
            os.remove(stale)
        try:
            results[label] = run_case(tag, eta, args.purge, args.reform, label,
                                      solve_tol=args.solve_tol, **kw)
            write_metrics(label, tag, eta, results[label], reform=args.reform,
                          synthesis_model=args.synthesis_model,
                          eta_up=args.eta_up if tag in COMBO else None)
            print(f"[{i}/{len(plan)}] {label} 完了 ({time.time() - t0:.0f}s)")
        except Exception as e:                      # noqa: BLE001 — 打ち切らず続行
            print(f"[{i}/{len(plan)}] {label} 1回目失敗: {type(e).__name__}: {e}")
            print(f"    → solve_tol を {args.retry_tol:g} に緩めて再試行")
            try:
                results[label] = run_case(tag, eta, args.purge, args.reform, label,
                                          solve_tol=args.retry_tol, **kw)
                retried.append(label)
                write_metrics(label, tag, eta, results[label], reform=args.reform,
                              note="緩和判定", synthesis_model=args.synthesis_model,
                              eta_up=args.eta_up if tag in COMBO else None)
                print(f"[{i}/{len(plan)}] {label} 完了（緩和判定） ({time.time() - t0:.0f}s)")
            except Exception as e2:                 # noqa: BLE001
                failed.append((label, f"{type(e2).__name__}: {e2}"))
                print(f"[{i}/{len(plan)}] {label} 失敗 ({time.time() - t0:.0f}s): "
                      f"{type(e2).__name__}: {e2}")

    if len(results) > 1:
        print(f"\n{'=' * 78}\n=== 除去位置の比較（plant5・改質条件 {args.reform} 固定・"
              f"パージ率 {args.purge:.0%}）\n{'=' * 78}")
        metrics = list(next(iter(results.values())))
        heads = {t: t[len(f"p5R{args.reform}") + 1:] or "baseline" for t in results}
        print(f"{'指標':>24s}" + "".join(f"{heads[t]:>18s}" for t in results))
        for m in metrics:
            print(f"{m:>24s}" + "".join(f"{results[t][m]:18.4f}" for t in results))

    if retried:
        print(f"\n※ 緩和判定（solve_tol={args.retry_tol:g}）で解いたケース {len(retried)} 件: "
              f"{', '.join(retried)}")
    if failed:
        print(f"\n⚠ 収束しなかったケース {len(failed)} 件:")
        for label, msg in failed:
            print(f"  - {label}: {msg}")


if __name__ == "__main__":
    main()
