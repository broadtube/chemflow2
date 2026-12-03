r"""サンプル: 改質管を Xu–Froment 速度式の PFR で解き、軸方向の炭素活量を描く。

example_carbon_activity_vs_T.py は横軸が**温度**で、管内の途中は「平衡への接近度 f」を
振った束で代用していた（改質器モデルが出口の Gibbs 平衡しか持たないため）。ここでは
**改質反応の速度式を入れて管を PFR として解き**、横軸を**管の長さ**にする。

────────────────────────────────────────────────────────────────────────
モデル
────────────────────────────────────────────────────────────────────────
温度分布は**与える**（エネルギー収支は解かない）。入口 300 ℃ から出口の運転温度まで
長さ方向に線形:

    T(z) = T_in + (T_op − T_in) · z / L

物質収支（等圧・理想気体・プラグフロー）:

    dF_i/dz = ρ_b · A · η · Σ_j ν_ij · r_j

速度式は Xu & Froment (1989, AIChE J. 35, 88) の Ni/MgAl2O4 上の 3 反応:

    I    CH4 + H2O ⇌ CO + 3H2        r1 = k1/p_H2^2.5 · (p_CH4·p_H2O − p_H2³·p_CO/K1) / DEN²
    II   CO + H2O  ⇌ CO2 + H2        r2 = k2/p_H2     · (p_CO·p_H2O − p_H2·p_CO2/K2) / DEN²
    III  CH4 + 2H2O ⇌ CO2 + 4H2      r3 = k3/p_H2^3.5 · (p_CH4·p_H2O² − p_H2⁴·p_CO2/K3) / DEN²
    DEN = 1 + K_CO·p_CO + K_H2·p_H2 + K_CH4·p_CH4 + K_H2O·p_H2O/p_H2

分圧は bar、速度は kmol/(kg_cat·h)（→ mol/(kg·s) に換算）。CO2 改質（CH4 + CO2 →
2CO + 2H2）は I − II の組み合わせなので、CO2 の多い改質器 A〜F の供給にもこの 3 式で足りる。

⚠️ 定数（XF_PARAMS）は Xu & Froment 1989 Table として広く引用される値を二次資料から
   転記したもので、**原著との照合はしていない**。
⚠️ 平衡定数 K1, K2 は原著の相関式ではなく **Cantera（gri30.yaml）の標準ギブズエネルギー**
   から計算する。下の「平衡 a_C」と同じ熱力学データを使うためで、こうしておくと
   管の出口が平衡に近づいたとき、経路別の a_C が平衡 a_C に正しく収束する。
⚠️ 有効係数 η は一定値（既定 0.1）。粒内拡散を解いていない。温度分布も与えたもので、
   実際の管（外部加熱と吸熱反応の釣り合い）を解いたものではない。

────────────────────────────────────────────────────────────────────────
図
────────────────────────────────────────────────────────────────────────
横軸 = 長さ z [m]、第 1 縦軸 = 温度 [℃]、第 2 縦軸（対数）= 炭素活量 a_C:

    B   Boudouard          2CO   ⇌ C + CO2      a_C = K_B·p_CO²/p_CO2       （局所組成）
    M   メタン分解          CH4   ⇌ C + 2H2      a_C = K_M·p_CH4/p_H2²       （局所組成）
    R   CO 還元            CO+H2 ⇌ C + H2O      a_C = K_R·p_CO·p_H2/p_H2O   （局所組成）
    Eq  その温度での平衡    入口の元素組成を局所温度・圧力で Gibbs 平衡させたときの a_C

B・M・R は**PFR で解いた実際の（非平衡の）局所組成**から計算する。気相が平衡していれば
3 本は一致し Eq に重なる。入口は CO を含まないので B と R は 0（対数軸では描かない）。

炭素活量の定義と注意は chemflow2/core/carbon_activity.py と references/carbon_activity.html。

────────────────────────────────────────────────────────────────────────
実行
────────────────────────────────────────────────────────────────────────
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py              # 改質 A
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py --case E
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py \
        --case A --length 0.5 --diameter 0.0127 --eta 0.1 --T-in 300

出力: examples/output/reformer/tube_carbon_activity_{case}.png と .csv
要 Cantera + matplotlib。図中のラベルは英語（CJK フォントが無い環境で豆腐になるため）。
"""

import argparse
import csv
import math
import os

import matplotlib
import numpy as np
from scipy.integrate import solve_ivp

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from chemflow2.core.carbon_activity import CARBON_ROUTES, carbon_activity  # noqa: E402
from chemflow2.core.pressure import parse_pressure  # noqa: E402
from examples.example_reformer import CASES, NV, OUT  # noqa: E402

SPECIES = ["CH4", "H2O", "CO", "H2", "CO2"]
R_KJ = 8.314462618e-3      # [kJ/(mol·K)]
BAR_PER_ATM = 1.01325

#: Xu & Froment 1989 の定数（A, E [kJ/mol]）。x = A·exp(−E/RT)。吸着は E < 0（= ΔH）。
#: k1, k3: kmol·bar^0.5/(kg·h)、k2: kmol/(kg·h·bar)、K_i: bar⁻¹（K_H2O は無次元）。
XF_PARAMS = {
    "k1": (4.225e15, 240.1),
    "k2": (1.955e6, 67.13),
    "k3": (1.020e15, 243.9),
    "K_CO": (8.23e-5, -70.65),
    "K_H2": (6.12e-9, -82.90),
    "K_CH4": (6.65e-4, -38.28),
    "K_H2O": (1.77e5, 88.68),
}
#: kmol/(kg·h) → mol/(kg·s)
RATE_UNIT = 1000.0 / 3600.0

#: 既定の管（「適当に」決めた実験室規模）。供給 113 NL/h に対して出口で平衡近くまで進む大きさ。
LENGTH = 0.5        # [m]
DIAMETER = 0.0127   # [m] 内径 1/2 インチ
RHO_BED = 1000.0    # [kg/m³] 充填密度
ETA = 0.1           # [-] 有効係数（一定）
T_IN = 300.0        # [℃] 入口温度

# --- 配色: example_carbon_activity_vs_T.py と揃える ---
SURFACE, INK, INK2, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9"
ACCENT = "#eb6834"
TEMPCOL = "#b5495b"
ROUTE_COLOR = {"Boudouard": "#2a78d6", "CH4_cracking": "#7fb069", "CO_reduction": "#c9a227"}
ROUTE_LABEL = {"Boudouard": "B: 2CO $\\rightleftharpoons$ C + CO$_2$",
               "CH4_cracking": "M: CH$_4$ $\\rightleftharpoons$ C + 2H$_2$",
               "CO_reduction": "R: CO + H$_2$ $\\rightleftharpoons$ C + H$_2$O"}
EQCOL = "#8b2f8b"


# ────────────────────────────────────────────────────────────────
# 熱力学（Cantera）
# ────────────────────────────────────────────────────────────────
_GAS = None


def _gas():
    """CH4/H2O/CO/H2/CO2 だけの理想気体（gri30 の熱力学データ）。"""
    global _GAS
    if _GAS is None:
        import cantera as ct
        sp = [s for s in ct.Species.list_from_file("gri30.yaml") if s.name in SPECIES]
        _GAS = ct.Solution(thermo="ideal-gas", species=sp)
    return _GAS


def reforming_K(T_kelvin: float) -> tuple[float, float, float]:
    """(K1 [bar²], K2 [-], K3 [bar²])。Cantera の標準ギブズエネルギー（1 atm 基準）から。"""
    gas = _gas()
    gas.TP = T_kelvin, gas.reference_pressure
    g = {s: gas.standard_gibbs_RT[gas.species_index(s)] for s in SPECIES}
    K1 = math.exp(-(g["CO"] + 3 * g["H2"] - g["CH4"] - g["H2O"])) * BAR_PER_ATM ** 2
    K2 = math.exp(-(g["CO2"] + g["H2"] - g["CO"] - g["H2O"]))
    return K1, K2, K1 * K2


def equilibrium_partials(F_in: dict[str, float], T_kelvin: float, P_pa: float) -> dict:
    """入口の元素組成を (T, P) で Gibbs 平衡させたときの分圧 [atm]。"""
    gas = _gas()
    tot = sum(F_in.values())
    gas.TPX = T_kelvin, P_pa, {s: F_in[s] / tot for s in SPECIES}
    gas.equilibrate("TP")
    P_atm = P_pa / 101325.0
    return {s: gas.X[gas.species_index(s)] * P_atm for s in SPECIES}


# ────────────────────────────────────────────────────────────────
# 速度式（Xu & Froment 1989）
# ────────────────────────────────────────────────────────────────
def _arr(name: str, T_kelvin: float) -> float:
    A, E = XF_PARAMS[name]
    return A * math.exp(-E / (R_KJ * T_kelvin))


def xf_rates(p_bar: dict[str, float], T_kelvin: float) -> tuple[float, float, float]:
    """(r1, r2, r3) [mol/(kg_cat·s)]。p_bar は分圧 [bar]。"""
    pCH4, pH2O, pCO, pH2, pCO2 = (max(p_bar[s], 0.0) for s in SPECIES)
    pH2 = max(pH2, 1e-8)               # 入口の H2 が 0 でも発散しないように（A〜F は H2 を含む）
    K1, K2, K3 = reforming_K(T_kelvin)
    den = (1.0 + _arr("K_CO", T_kelvin) * pCO + _arr("K_H2", T_kelvin) * pH2
           + _arr("K_CH4", T_kelvin) * pCH4 + _arr("K_H2O", T_kelvin) * pH2O / pH2)
    r1 = _arr("k1", T_kelvin) / pH2 ** 2.5 * (pCH4 * pH2O - pH2 ** 3 * pCO / K1) / den ** 2
    r2 = _arr("k2", T_kelvin) / pH2 * (pCO * pH2O - pH2 * pCO2 / K2) / den ** 2
    r3 = _arr("k3", T_kelvin) / pH2 ** 3.5 * (pCH4 * pH2O ** 2 - pH2 ** 4 * pCO2 / K3) / den ** 2
    return r1 * RATE_UNIT, r2 * RATE_UNIT, r3 * RATE_UNIT


#: 量論 ν[成分][反応]（反応 I, II, III）
NU = {"CH4": (-1, 0, -1), "H2O": (-1, -1, -2), "CO": (1, -1, 0),
      "H2": (3, 1, 4), "CO2": (0, 1, 1)}


# ────────────────────────────────────────────────────────────────
# PFR
# ────────────────────────────────────────────────────────────────
def solve_tube(F_in: dict[str, float], P_pa: float, T_op: float, *,
               T_in: float = T_IN, length: float = LENGTH, diameter: float = DIAMETER,
               rho_bed: float = RHO_BED, eta: float = ETA, n_points: int = 201):
    """管を解いて (z [m], T [℃], {成分: F [mol/s] 配列}) を返す。F_in は mol/s。"""
    area = math.pi / 4 * diameter ** 2
    P_bar = P_pa / 1e5

    def T_at(z):
        return T_in + (T_op - T_in) * z / length

    def rhs(z, F):
        F = np.maximum(F, 0.0)
        tot = F.sum()
        p = {s: F[i] / tot * P_bar for i, s in enumerate(SPECIES)}
        r = xf_rates(p, T_at(z) + 273.15)
        return [rho_bed * area * eta * sum(nu * rj for nu, rj in zip(NU[s], r))
                for s in SPECIES]

    F0 = [F_in[s] for s in SPECIES]
    z = np.linspace(0.0, length, n_points)
    sol = solve_ivp(rhs, (0.0, length), F0, method="BDF", t_eval=z, rtol=1e-8, atol=1e-14)
    if not sol.success:
        raise RuntimeError(f"PFR の積分に失敗: {sol.message}")
    return sol.t, T_at(sol.t), {s: sol.y[i] for i, s in enumerate(SPECIES)}


def carbon_profiles(z, T, F, F_in, P_pa):
    """各点の経路別 a_C（局所組成）と、局所温度での平衡 a_C。{名前: 配列}。"""
    P_atm = P_pa / 101325.0
    out = {r: np.empty(len(z)) for r in CARBON_ROUTES}
    out["equilibrium"] = np.empty(len(z))
    for i in range(len(z)):
        tot = sum(F[s][i] for s in SPECIES)
        p = {s: max(F[s][i], 0.0) / tot * P_atm for s in SPECIES}
        routes = carbon_activity(p, float(T[i]), per_route=True)
        for r in CARBON_ROUTES:
            out[r][i] = routes[r]
        out["equilibrium"][i] = carbon_activity(
            equilibrium_partials(F_in, T[i] + 273.15, P_pa), float(T[i]))
    return out


# ────────────────────────────────────────────────────────────────
# 出力
# ────────────────────────────────────────────────────────────────
def draw(tag, z, T, ac, P_label, geom, path):
    fig, ax = plt.subplots(figsize=(9.0, 6.2), dpi=200)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    # 第 1 縦軸: 温度
    ax.plot(z, T, color=TEMPCOL, lw=2.6, label="Temperature (left axis)", zorder=4)
    ax.set_xlabel("Axial position  z  [m]", color=INK2, fontsize=10.5)
    ax.set_ylabel("Temperature  [°C]", color=TEMPCOL, fontsize=10.5)
    ax.set_xlim(z[0], z[-1])
    ax.tick_params(axis="y", colors=TEMPCOL, labelsize=9.5)
    ax.tick_params(axis="x", colors=MUTED, labelsize=9.5)
    ax.grid(True, color=GRID, lw=0.7, zorder=0)
    for side in ("top",):
        ax.spines[side].set_visible(False)

    # 第 2 縦軸: 炭素活量（対数）。0 は対数軸に載らないので描かない
    ax2 = ax.twinx()
    ax2.axhline(1.0, color=ACCENT, lw=1.3, ls=(0, (4, 3)), zorder=3,
                label="$a_C = 1$  (carbon forms above)")
    for r in CARBON_ROUTES:
        y = np.where(ac[r] > 0, ac[r], np.nan)
        ax2.plot(z, y, color=ROUTE_COLOR[r], lw=1.9, label=ROUTE_LABEL[r], zorder=5)
    ax2.plot(z, ac["equilibrium"], color=EQCOL, lw=2.2, ls="--",
             label="Eq: equilibrium at local T", zorder=6)
    ax2.set_yscale("log")
    ax2.set_ylabel("Carbon activity  $a_C$  [-]  (log)", color=INK2, fontsize=10.5)
    ax2.tick_params(colors=MUTED, labelsize=9.5)
    finite = np.concatenate([ac[k][ac[k] > 0] for k in ac])
    lo, hi = max(finite.min(), 1e-8), finite.max()
    ax2.set_ylim(lo / 3, hi * 3)
    for a in (ax, ax2):
        a.spines["top"].set_visible(False)
        for side in ("left", "right", "bottom"):
            a.spines[side].set_color(GRID)

    h1, l1 = ax.get_legend_handles_labels()
    h2, l2 = ax2.get_legend_handles_labels()
    leg = ax2.legend(h1 + h2, l1 + l2, loc="upper center", bbox_to_anchor=(0.5, -0.13),
                     ncol=3, frameon=False, fontsize=8.8, labelcolor=INK2)
    leg.set_zorder(8)
    ax.set_title(f"Case {tag} — reformer tube (Xu–Froment PFR), {P_label}   "
                 f"L={geom['length']:g} m, D={geom['diameter']*1e3:g} mm, "
                 f"$\\eta$={geom['eta']:g}", color=INK, fontsize=11.5, pad=12, loc="left")
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
    return path


def write_csv(path, z, T, F, ac):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["z_m", "T_C"] + [f"y_{s}" for s in SPECIES]
                   + [f"aC_{r}" for r in CARBON_ROUTES] + ["aC_equilibrium"])
        for i in range(len(z)):
            tot = sum(F[s][i] for s in SPECIES)
            w.writerow([f"{z[i]:.5f}", f"{T[i]:.3f}"]
                       + [f"{F[s][i] / tot:.8f}" for s in SPECIES]
                       + [f"{ac[r][i]:.6e}" for r in CARBON_ROUTES]
                       + [f"{ac['equilibrium'][i]:.6e}"])


def feed_of(tag: str) -> dict[str, float]:
    """改質ケースの供給 [mol/s]。A・E・F は CASES の値、B〜D は改質器を解いて得る。"""
    cfg = CASES[tag]
    if "feed_nl" in cfg:
        flows = {s: v / NV for s, v in cfg["feed_nl"].items()}          # mol/h
    else:
        from examples.example_reformer import solve_case
        _pb, st = solve_case(tag)
        flows = {s: st[0].flow_of(s) for s in st[0].formulas}
    return {s: flows.get(s, 0.0) / 3600.0 for s in SPECIES}


def main():
    ap = argparse.ArgumentParser(description="改質管（Xu–Froment PFR）の軸方向の炭素活量")
    ap.add_argument("--case", default="A", help=f"改質条件（{'/'.join(CASES)}）")
    ap.add_argument("--T-in", type=float, default=T_IN, help=f"入口温度 [℃]（既定 {T_IN:g}）")
    ap.add_argument("--length", type=float, default=LENGTH, help=f"管長 [m]（既定 {LENGTH:g}）")
    ap.add_argument("--diameter", type=float, default=DIAMETER,
                    help=f"内径 [m]（既定 {DIAMETER:g}）")
    ap.add_argument("--rho-bed", type=float, default=RHO_BED,
                    help=f"充填密度 [kg/m³]（既定 {RHO_BED:g}）")
    ap.add_argument("--eta", type=float, default=ETA, help=f"有効係数（既定 {ETA:g}）")
    args = ap.parse_args()
    if args.case not in CASES:
        ap.error(f"--case は {list(CASES)} のいずれか")

    cfg = CASES[args.case]
    T_op, P_label = cfg["T"], cfg["P"]
    P_pa = parse_pressure(P_label)
    F_in = feed_of(args.case)
    geom = dict(length=args.length, diameter=args.diameter, eta=args.eta)
    W = args.rho_bed * math.pi / 4 * args.diameter ** 2 * args.length

    print(f"=== 改質 {args.case}: 入口 {args.T_in:g} ℃ → 出口 {T_op:g} ℃（線形）, {P_label}")
    print(f"    管 L={args.length:g} m, D={args.diameter*1e3:g} mm, 触媒 {W*1e3:.1f} g, "
          f"η={args.eta:g}")
    print("    供給 [NL/h]: " + ", ".join(f"{s} {F_in[s]*3600*NV:.2f}" for s in SPECIES))

    z, T, F = solve_tube(F_in, P_pa, T_op, T_in=args.T_in, length=args.length,
                         diameter=args.diameter, rho_bed=args.rho_bed, eta=args.eta)
    ac = carbon_profiles(z, T, F, F_in, P_pa)

    x_ch4 = (F_in["CH4"] - F["CH4"][-1]) / F_in["CH4"]
    x_co2 = (F_in["CO2"] - F["CO2"][-1]) / F_in["CO2"]
    p_eq = equilibrium_partials(F_in, T_op + 273.15, P_pa)
    eq_tot = sum(p_eq.values())
    c_in = F_in["CH4"] + F_in["CO2"]
    x_ch4_eq = 1 - (p_eq["CH4"] / eq_tot) / ((p_eq["CH4"] + p_eq["CO"] + p_eq["CO2"]) / eq_tot) \
        * c_in / F_in["CH4"]
    print(f"\n出口: CH4 転化率 {x_ch4*100:.2f} %（平衡 {x_ch4_eq*100:.2f} %）, "
          f"CO2 転化率 {x_co2*100:.2f} %, H2/CO {F['H2'][-1]/F['CO'][-1]:.3f}")
    print("出口 a_C: " + ", ".join(f"{r} {ac[r][-1]:.4f}" for r in CARBON_ROUTES)
          + f", 平衡 {ac['equilibrium'][-1]:.4f}")
    for k in list(CARBON_ROUTES) + ["equilibrium"]:
        above = np.where(ac[k] > 1.0)[0]
        rng = (f"z = {z[above.min()]:.3f}〜{z[above.max()]:.3f} m "
               f"（{T[above.min()]:.0f}〜{T[above.max()]:.0f} ℃）") if len(above) else "なし"
        print(f"  a_C > 1 の区間 {k:13s}: {rng}")

    os.makedirs(OUT, exist_ok=True)
    png = os.path.join(OUT, f"tube_carbon_activity_{args.case}.png")
    csv_path = os.path.join(OUT, f"tube_carbon_activity_{args.case}.csv")
    draw(args.case, z, T, ac, P_label, geom, png)
    write_csv(csv_path, z, T, F, ac)
    print(f"\n図 : {png}\nCSV: {csv_path}")


if __name__ == "__main__":
    main()
