"""サンプル: example_plant4 の反応器の**順序を入れ替えた**版（カルボニル化床が前、ハイブリッド床が後）。

plant4 との違い（反応網・供給組成・パージ率・触媒の割り付け規則は同じ）:
    plant4:  M1 → R1(合成+脱水) → Cond1 ┬ ガス → R2(カルボニル化) → Cond2 ┬ ガス → M1
                                        └ 液(H2O,MeOH) → Col1 → Col2      └ 液 → Col3 → MA
                                                          └ MeOH → M1
    plant5:  M1 → R1(カルボニル化) → Cond1 ┬ ガス → M2 → R2(合成+脱水) → Cond2 ┬ ガス → M1
                                           └ 液 → Col3 → MA                     └ 液 → Col1 → Col2
                                                                                        └ MeOH → M2

狙い: plant4 はハイブリッド床が CO を先に消費し、カルボニル化床が CO 不足になる
（plant4 D b_recycle η0.9 で R2 の DME/CO = 15.6、DME 転化率 2.5%）。plant5 は**新鮮 CO を
カルボニル化床が先に受ける**。DME は R2 で生成し、Cond2 のガス側に残って循環ガスとして
M1 → R1 に届く（新鮮供給には DME が無いので、R1 の DME は循環分だけ）。

メタノールの循環はハイブリッド床（R2）の周りに付けるので、R2 の前に Mixer M2 を置く
（KineticReactor の入口は 1 本）。ユニットは plant4 より 1 つ多い 10（CO2 除去塔ありで 11）。

触媒量は**触媒（反応）に割り付ける**。基準流量は両床とも R1 入口（ReactorIn）:
    カルボニル化床（R1）  SV 7,500 /h   V_MA  = F·22.414e-3 / 7500
    ハイブリッド床（R2）  SV 15,000 /h  V_hyb = F·22.414e-3 / 15000
（plant4 の --sv-mode plant3 と同じ割り付けで、反応器の順序だけが逆）。両体積とも F だけで
決まるので、外側反復は全体積 V_tot = F·22.414e-3/5000 の 1 変数（plant3 と同じ割線法）。

設計の経緯と仮説は docs/plant5_design.md を参照。

要 reaction_rate: pip install -e ../reaction_rate
実行: PYTHONPATH=.:../reaction_rate/src python3 examples/example_plant5.py
"""

import os
import time

import numpy as np

from chemflow2 import (
    KineticReactor,
    Mixer,
    Problem,
    Separator,
    Splitter,
    Stream,
    StreamCondition,
    export_mermaid,
    generate_mermaid,
    stream_table,
    to_csv,
    to_excel,
)

# --- 成分（反応網7種 + 不活性・微量成分）: plant4 と同一 ---
C = ["H2", "CO", "CO2", "CH4", "H2O", "CH3OH", "CH3OCH3", "CH3COOCH3",
     "CH3CHO", "CH3COOH", "N2"]

# --- 新鮮供給 Steam1 [mol/h]: plant4 と同一 ---
STEAM1 = {"H2": 4.911989, "CO": 3.549828, "CO2": 1.675074, "CH4": 0.243186,
          "H2O": 0.0288, "CH3CHO": 0.0, "CH3COOH": 0.0, "N2": 0.0}

# --- 触媒の設計基準（触媒に割り付ける。基準流量は両床とも R1 入口）---
SV_MA = 7500.0                                   # [1/h] カルボニル化床（R1）
SV_HYB = 15000.0                                 # [1/h] ハイブリッド床（R2）
SV_TOT = 1.0 / (1.0 / SV_MA + 1.0 / SV_HYB)      # = 5000 /h（全触媒）
RHO_SYN, RHO_DEH, RHO_MA = 1300.0, 800.0, 837.0  # 充填密度 [kg/m³]
F_SYN = 1.0 / 1.9          # ハイブリッド床の体積分率（synthesis 側）
VM_STP = 22.414e-3         # 標準状態モル体積 [m³/mol]
PURGE = 0.05               # Cond2 ガスのパージ率

# --- メタノール合成の速度論モデル（既定 "VBF" / 切替 "KOGAS"）: plant4 と同一 ---
#: 式形は同じで前指数 A だけが違う（B は共通）。KOGAS ≈ 0.43 × VBF の活性。
#: 既定 VBF の理由と検証は example_plant3 の同名定数のコメントを参照。
SYNTHESIS_MODEL = "VBF"

gas = StreamCondition(T=250, P="5MPaG", phase="gas")   # 5 MPaG + atm = 51.0 bar
liq = StreamCondition(T=40, P="5MPaG", phase="liquid")

NAMES = ["1. Steam1", "2. ReactorIn", "3. R1Out", "4. Cond1Gas", "5. Cond1Liq",
         "6. MethylAcetate", "7. Col3Bottoms", "8. R2In", "9. R2Out", "10. Cond2Gas",
         "11. Cond2Liq", "12. Col1Top", "13. Sep1Liq", "14. RecycleMeOH", "15. Water",
         "16. Purge", "17. RecycleGas",
         # 以下は co2_removal を指定したときだけ現れる（既定の 17 本には影響しない）
         "18. ScrubbedGas", "19. CO2Vent"]


def catalyst_volumes(v_tot: float) -> tuple[float, float]:
    """全触媒体積 [m³] → (V_MA, V_hyb) [m³]。SV の比（7500:15000）で 2:1 に割る。"""
    v_ma = v_tot * SV_TOT / SV_MA
    return v_ma, v_tot - v_ma


def catalyst_masses(v_tot: float) -> tuple[float, float, float]:
    """全触媒体積 [m³] → (m_carbonylation, m_synthesis, m_dehydration) [kg]。"""
    v_ma, v_hyb = catalyst_volumes(v_tot)
    return RHO_MA * v_ma, RHO_SYN * v_hyb * F_SYN, RHO_DEH * v_hyb * (1 - F_SYN)


def volume_for(n_molh: float) -> float:
    """R1 入口モル流量 [mol/h] → 全触媒体積 [m³]（SV 5000 /h 相当）。"""
    return n_molh * VM_STP / SV_TOT


def build(v_tot: float, seed: dict[str, np.ndarray] | None = None,
          feed: dict[str, float] | None = None,
          co2_removal: float | None = None, purge: float = PURGE,
          co2_position: str = "recycle",
          synthesis_model: str = SYNTHESIS_MODEL):
    """全触媒体積 v_tot [m³] のフローシートを組む（MA 床 : ハイブリッド床 = 2 : 1）。

    feed を渡すと新鮮供給の組成を差し替えられる（改質器の DryGas を流し込むため。既定は STEAM1）。
    synthesis_model で R2 のメタノール合成速度論を "VBF"(既定) / "KOGAS" から選ぶ。

    co2_removal に除去率 η を渡すと CO2 除去塔を 1 段挿す。位置は co2_position で選ぶ:

        "recycle"      Cond2 のガス側とパージ分岐の間（ハイブリッド床の後）
                       Cond2Gas ─[T-101]→ ScrubbedGas ─[SP-gas]→ Purge / RecycleGas → M1
        "interstage"   Cond1 のガス側と M2 の間（MA 床とハイブリッド床の間）
                       Cond1Gas ─[T-102]→ ScrubbedGas → M2 → R2

    塔は「CO2 だけを η の割合で抜く分離器」なので Separator 1 個 + 回収率制約 1 本で表す。
    """
    if co2_position not in ("recycle", "interstage"):
        raise ValueError('co2_position は "recycle" か "interstage"')
    def S(i: int, cond: StreamCondition = gas) -> Stream:
        nm = NAMES[i - 1]
        return Stream(C, name=nm, order=i, condition=cond,
                      guess=seed.get(nm) if seed else None)

    Steam1      = Stream(C, name=NAMES[0], order=1, condition=gas,
                         flows=feed if feed is not None else STEAM1)
    ReactorIn   = S(2)
    R1Out       = S(3)          # カルボニル化床の出口
    Cond1Gas    = S(4)          # → M2 → ハイブリッド床
    Cond1Liq    = S(5, liq)     # 酢酸メチル（＋凝縮性の微量分）
    MA_Product  = S(6, liq)     # Column3 留出 = 酢酸メチル
    Col3Bottoms = S(7, liq)     # Column3 缶出 = 系外へ
    R2In        = S(8)          # Cond1Gas + 循環 MeOH
    R2Out       = S(9)          # ハイブリッド床の出口
    Cond2Gas    = S(10)         # → (T-101) → SP-gas（DME もここに乗って R1 へ戻る）
    Cond2Liq    = S(11, liq)    # H2O + MeOH
    Col1Top     = S(12, liq)    # plant4 の Column1 留出に相当（0 になる）
    Sep1Liq     = S(13, liq)
    RecycleMeOH = S(14)         # → M2（パージ無し）
    Water       = S(15, liq)
    Purge       = S(16)
    RecycleGas  = S(17)         # → M1

    # --- CO2 除去塔（オプション）。塔を入れると、その下流ユニットの入口が ScrubbedGas に替わる ---
    scrub_streams: list[Stream] = []
    scrub_units: list = []
    m2_feed, split_feed = Cond1Gas, Cond2Gas
    scrub_src = Cond1Gas if co2_position == "interstage" else Cond2Gas
    if co2_removal is not None:
        ScrubbedGas = S(18)
        CO2Vent     = Stream(["CO2"], name=NAMES[18], order=19, condition=gas,
                             guess=seed.get(NAMES[18]) if seed else None)
        scrub_streams = [ScrubbedGas, CO2Vent]
        tag = "T-102 CO2除去塔(段間)" if co2_position == "interstage" else "T-101 CO2除去塔"
        scrub_units = [Separator(scrub_src, [ScrubbedGas, CO2Vent], name=tag)]
        if co2_position == "interstage":
            m2_feed = ScrubbedGas
        else:
            split_feed = ScrubbedGas

    m_ma, m_syn, m_deh = catalyst_masses(v_tot)

    M1    = Mixer([Steam1, RecycleGas], ReactorIn, name="M1")
    R1    = KineticReactor(inlet=ReactorIn, outlet=R1Out,
                           masses={"carbonylation": m_ma},
                           models={"carbonylation": "DTU-Cheung2007-2"},
                           T=250, P="5MPaG", n_points=2, name="R1 MA bed")
    Cond1 = Separator(R1Out, [Cond1Gas, Cond1Liq], name="Cond1")
    Col3  = Separator(Cond1Liq, [MA_Product, Col3Bottoms], name="Column3")
    M2    = Mixer([m2_feed, RecycleMeOH], R2In, name="M2")
    R2    = KineticReactor(inlet=R2In, outlet=R2Out,
                           masses={"synthesis": m_syn, "dehydration": m_deh},
                           models={"synthesis": synthesis_model, "dehydration": "ZSM5"},
                           k_eq3="thermo", n_points=2, name="R2 hybrid")
    Cond2 = Separator(R2Out, [Cond2Gas, Cond2Liq], name="Cond2")
    SPg   = Splitter(split_feed, [Purge, RecycleGas], ratios=[purge, 1 - purge], name="SP-gas")
    Col1  = Separator(Cond2Liq, [Col1Top, Sep1Liq], name="Column1")
    Col2  = Separator(Sep1Liq, [RecycleMeOH, Water], name="Column2")

    streams = [Steam1, ReactorIn, R1Out, Cond1Gas, Cond1Liq, MA_Product, Col3Bottoms,
               R2In, R2Out, Cond2Gas, Cond2Liq, Col1Top, Sep1Liq, RecycleMeOH, Water,
               Purge, RecycleGas] + scrub_streams
    # 塔はフローの順に置く（段間なら Cond1 の後、循環なら Cond2 の後）
    if co2_position == "interstage":
        units = [M1, R1, Cond1, Col3] + scrub_units + [M2, R2, Cond2, SPg, Col1, Col2]
    else:
        units = [M1, R1, Cond1, Col3, M2, R2, Cond2] + scrub_units + [SPg, Col1, Col2]
    problem = Problem(streams=streams, units=units,
                      name="Syngas plant (2-stage: carbonylation -> knockout -> hybrid)")

    # 除去塔の指定: CO2 のみ η の割合で CO2Vent へ（CO2Vent は 1 成分なので他成分は書かない）
    if co2_removal is not None:
        problem.constrain_recovery(scrub_src, scrub_streams[1], {"CO2": float(co2_removal)},
                                   name=f"CO2除去率={co2_removal}")

    # --- 分離指定（各分離器の「第2出口」への回収率）---
    # Cond1: 酢酸メチル等の凝縮性は液、DME と軽質ガスはガス（→ ハイブリッド床）
    problem.constrain_recovery(R1Out, Cond1Liq, {
        "H2": 0, "CO": 0, "CO2": 0, "CH3OCH3": 0, "CH4": 0, "N2": 0,
        "H2O": 1, "CH3OH": 1, "CH3COOCH3": 1, "CH3CHO": 1, "CH3COOH": 1,
    })
    # Column3: 酢酸メチルだけを留出、それ以外は缶出（系外へ）
    problem.constrain_recovery(Cond1Liq, Col3Bottoms, {
        "CH3COOCH3": 0,
        "H2": 1, "CO": 1, "CO2": 1, "CH4": 1, "N2": 1, "CH3OCH3": 1,
        "H2O": 1, "CH3OH": 1, "CH3CHO": 1, "CH3COOH": 1,
    })
    # Cond2: H2O/MeOH 等は液、**DME はガス側**に残して M1 → R1 へ戻す
    problem.constrain_recovery(R2Out, Cond2Liq, {
        "H2": 0, "CO": 0, "CO2": 0, "CH4": 0, "N2": 0, "CH3OCH3": 0,
        "CH3COOCH3": 1, "H2O": 1, "CH3OH": 1, "CH3CHO": 1, "CH3COOH": 1,
    })
    # Column1: plant4 と同じ仕様（MA と CH3CHO を留出）。plant5 では留出が 0 になる
    problem.constrain_recovery(Cond2Liq, Sep1Liq, {
        "H2": 0, "CO": 0, "CO2": 0, "CH4": 0, "N2": 0, "CH3OCH3": 0,
        "CH3COOCH3": 0, "CH3CHO": 0, "H2O": 1, "CH3OH": 1, "CH3COOH": 1,
    })
    # Column2: メタノールを留出（全量 M2 へ）、水と酢酸は缶出
    problem.constrain_recovery(Sep1Liq, Water, {
        "H2": 0, "CO": 0, "CO2": 0, "CH4": 0, "N2": 0, "CH3OCH3": 0,
        "CH3COOCH3": 0, "CH3CHO": 0, "CH3OH": 0, "H2O": 1, "CH3COOH": 1,
    })
    return problem, streams


# R1 入口 / 新鮮供給 の初期推定（循環ぶん）。外側反復は割線法なので外れても収束する。
RECYCLE_GUESS = 6.5


def solve_with_sv(max_outer: int = 10, tol: float = 1e-4, verbose: bool = True,
                  feed: dict[str, float] | None = None,
                  co2_removal: float | None = None, purge: float = PURGE,
                  co2_position: str = "recycle",
                  solve_tol: float = 1e-4, progress_every: int = 0,
                  stop_at_tol: bool = False, solver_tols: float = 1e-12,
                  solver_kwargs: dict | None = None,
                  synthesis_model: str = SYNTHESIS_MODEL):
    """全触媒体積 V_tot を外側反復で決める: g(V) = volume_for(ReactorIn) − V の零点。

    1 回の評価が 1 回のフローシート求解なので、割線法で回数を切り詰める（1 歩目は固定点
    ステップ、更新幅は 0.2〜5 倍に制限）。
    feed / co2_removal / purge / co2_position は build() にそのまま渡す。
    solve_tol は Problem.solve の残差ノルム判定（plant4 と同じく 1e-4。PFR の積分誤差で
    残差は ~3e-6 で頭打ちになる）。
    戻り値 (problem, streams, v_tot)。
    """
    state: dict[str, object] = {}

    def g(v: float, it: int) -> float:
        t0 = time.time()
        problem, streams = build(v, state.get("seed"), feed=feed,
                                 co2_removal=co2_removal, purge=purge,
                                 co2_position=co2_position,
                                 synthesis_model=synthesis_model)
        if it == 1 and verbose:
            print("自由度 (変数, 方程式):", problem.degrees_of_freedom())
        sol = problem.solve(bounds=(0, np.inf), tol=solve_tol,
                            progress_every=progress_every, progress_label=f"外側{it}",
                            stop_at_tol=stop_at_tol,
                            ftol=solver_tols, xtol=solver_tols, gtol=solver_tols,
                            **(solver_kwargs or {}))
        if not sol.success:
            raise RuntimeError(f"外側反復 {it} で収束せず: {sol}")
        n1 = float(streams[1].total_flow.eval())    # ReactorIn（R1 入口）
        v_new = volume_for(n1)
        state["seed"] = {s.name: s.molar_flows.copy() for s in streams}
        state["problem"], state["streams"] = problem, streams
        n_pfr = sum(u.n_pfr_calls for u in problem.units if hasattr(u, "n_pfr_calls"))
        if verbose:
            print(f"  [{it}] V_tot={v*1e6:8.3f} mL → R1入口={n1:7.3f} mol/h → "
                  f"V_SV={v_new*1e6:8.3f} mL   "
                  f"({time.time()-t0:.1f}s, PFR積分 {n_pfr}回, nfev={sol.nfev})")
        return v_new - v

    n_feed = sum((feed if feed is not None else STEAM1).values())
    v_prev = volume_for(RECYCLE_GUESS * n_feed)
    g_prev = g(v_prev, 1)
    if abs(g_prev) <= tol * v_prev:
        return state["problem"], state["streams"], v_prev

    v = v_prev + g_prev                       # 1 歩目は固定点ステップ
    for it in range(2, max_outer + 1):
        g_cur = g(v, it)
        if abs(g_cur) <= tol * v:
            return state["problem"], state["streams"], v
        d = g_cur - g_prev
        step = -g_cur * (v - v_prev) / d if d != 0.0 else g_cur
        v_prev, g_prev = v, g_cur
        v = float(np.clip(v + step, 0.2 * v, 5.0 * v))   # 暴れ止め
    raise RuntimeError("触媒体積の外側反復が収束しませんでした")


def main():
    print(f"=== plant5: 2段反応器（250℃ / 51.0 bar / カルボニル化床 → ハイブリッド床）===")
    print(f"    SV: MA床 {SV_MA:.0f}/h・ハイブリッド床 {SV_HYB:.0f}/h（両床とも R1 入口基準）")
    print(f"    メタノール合成速度論: {SYNTHESIS_MODEL}")
    problem, streams, v_tot = solve_with_sv()
    by = {s.name: s for s in streams}
    Steam1, ReactorIn, R1Out = by["1. Steam1"], by["2. ReactorIn"], by["3. R1Out"]
    Cond1Gas, R2In, R2Out = by["4. Cond1Gas"], by["8. R2In"], by["9. R2Out"]
    MA_Product, Purge = by["6. MethylAcetate"], by["16. Purge"]
    RecycleMeOH, Col1Top = by["14. RecycleMeOH"], by["12. Col1Top"]

    v_ma, v_hyb = catalyst_volumes(v_tot)
    m_ma, m_syn, m_deh = catalyst_masses(v_tot)
    n_in = float(ReactorIn.total_flow.eval())
    print("\n--- 触媒（収束値）---")
    print(f"R1 カルボニル化床 : {v_ma*1e6:.4f} mL  (carbonylation {m_ma*1e3:.4f} g)"
          f"  SV {n_in*VM_STP/v_ma:.0f}/h")
    print(f"R2 ハイブリッド床 : {v_hyb*1e6:.4f} mL  "
          f"(synthesis {m_syn*1e3:.4f} g / dehydration {m_deh*1e3:.4f} g)"
          f"  SV {n_in*VM_STP/v_hyb:.0f}/h")
    print(f"合計              : {v_tot*1e6:.4f} mL")

    print()
    print(stream_table(problem.streams, basis=["mol", "mole_frac"]))

    # --- 性能 ---
    co_feed = Steam1.flow_of("CO")
    ma = MA_Product.flow_of("CH3COOCH3")
    dme_in = ReactorIn.flow_of("CH3OCH3")
    print("\n--- 性能 ---")
    print(f"R1 入口 DME/CO     : {dme_in / ReactorIn.flow_of('CO'):.4f}")
    print(f"R1 DME 1パス転化率 : {(dme_in - R1Out.flow_of('CH3OCH3')) / dme_in * 100:.2f} %")
    print(f"R2 入口 H2/CO      : {R2In.flow_of('H2') / R2In.flow_of('CO'):.4f}"
          f"（新鮮供給 {Steam1.flow_of('H2') / co_feed:.4f}）")
    print(f"R2 CO 1パス転化率  : "
          f"{(R2In.flow_of('CO') - R2Out.flow_of('CO')) / R2In.flow_of('CO') * 100:.2f} %")
    print(f"酢酸メチル生成     : {ma:.4f} mol/h（新鮮 CO 基準の炭素収率 {ma*3/co_feed*100:.2f} %）")
    print(f"CO パージ損失      : {Purge.flow_of('CO'):.4f} mol/h")
    print(f"DME パージ損失     : {Purge.flow_of('CH3OCH3'):.4f} mol/h")

    # --- 不活性・CO2 の蓄積 ---
    print("\n--- 循環による蓄積（パージ率 {:.0%}）---".format(PURGE))
    for f in ("CH4", "CO2"):
        print(f"{f:4s}: 供給 {Steam1.flow_of(f):7.4f} → R1入口 {ReactorIn.flow_of(f):8.4f} mol/h "
              f"({ReactorIn.flow_of(f)/n_in*100:5.2f} mol%)"
              f"  パージ {Purge.flow_of(f):7.4f} mol/h")

    # --- メタノール収支 ---
    print("\n--- メタノール収支 ---")
    print(f"ハイブリッド床 正味生成: {R2Out.flow_of('CH3OH') - R2In.flow_of('CH3OH'):.4f} mol/h")
    print(f"循環 MeOH（→ M2）      : {RecycleMeOH.flow_of('CH3OH'):.4f} mol/h（パージ無し）")
    print(f"Column1 留出（Col1Top）: {float(Col1Top.total_flow.eval()):.4e} mol/h"
          "  ← plant5 では 0 になる（MA は Cond1 で全量抜けるため）")
    print(f"Cond1 ガスの MA       : {Cond1Gas.flow_of('CH3COOCH3'):.4e} mol/h")

    # --- ファイル出力 ---
    out = os.path.join(os.path.dirname(__file__), "output")
    os.makedirs(out, exist_ok=True)
    csv_path = os.path.join(out, "plant5_streams.csv")
    to_csv(problem.streams, csv_path, basis=["mol", "mole_frac", "mass", "normal_volume"])
    print(f"\nCSV 出力  : {csv_path}")
    try:
        xlsx = os.path.join(out, "plant5_streams.xlsx")
        to_excel(problem.streams, xlsx, basis=["mol", "mole_frac", "mass", "normal_volume"])
        print(f"Excel 出力: {xlsx}")
    except ImportError:
        print("Excel 出力スキップ（openpyxl 未導入）")

    print("\n=== Mermaid ===")
    print(generate_mermaid(problem))
    path = os.path.join(out, "plant5.html")
    export_mermaid(problem, path,
                   title="Syngas Plant 5 (carbonylation -> knockout -> hybrid)",
                   style="diamond")
    print(f"\nフロー図(HTML): {path}")


if __name__ == "__main__":
    main()
