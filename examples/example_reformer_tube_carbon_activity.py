r"""サンプル: 改質管を速度式（Ni: Xu–Froment / Ru: Wei–Iglesia）の PFR で解き、軸方向の炭素活量を描く。

example_carbon_activity_vs_T.py は横軸が**温度**で、管内の途中は「平衡への接近度 f」を
振った束で代用していた（改質器モデルが出口の Gibbs 平衡しか持たないため）。ここでは
**改質反応の速度式を入れて管を PFR として解き**、横軸を**管の長さ**にする。

────────────────────────────────────────────────────────────────────────
モデル
────────────────────────────────────────────────────────────────────────
温度分布は**与える**（エネルギー収支は解かない）。入口 T_in から出口 T_op まで単調増加:

    T(z) = T_in + (T_op − T_in) · (z / L)^n

n = 1（既定）が線形。n > 1 で入口側をゆっくり昇温し、n < 1 で入口側を急に昇温する
（--T-shape）。T_op は既定でケースの運転温度、--T-out で差し替えられる
（800〜900 ℃ の外なら警告だけ出す）。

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
Ru 触媒（--catalyst ru）— Wei & Iglesia (2004) の一次式
────────────────────────────────────────────────────────────────────────
J. Wei, E. Iglesia, J. Phys. Chem. B 108 (2004) 7253–7262, DOI 10.1021/jp030783l
（3.2 wt% Ru/γ-Al2O3, 分散度 44.2 %, 823–1023 K, 原著全文で確認）:

    正反応   r_f = k · p_CH4        [表面 Ru 原子あたり s⁻¹], k [s⁻¹ kPa⁻¹], p_CH4 [kPa]
             CO2・H2O・H2・CO にはゼロ次（律速は C–H 解離）
    正味     r_n = r_f · (1 − η2),   η2 = p_CO·p_H2³ / (p_CH4·p_H2O·K1)
    Table 2  共反応物 H2O: A = 4.7e4 s⁻¹ kPa⁻¹, E = 91 kJ/mol（873 K で k = 0.18）
             共反応物 CO2: A = 8.7e4,          E = 96 kJ/mol（873 K で k = 0.16）

原著は「WGS は全域で平衡」としているので、ここでは改質 I を上式で、シフト II を
十分速い可逆の一次式（WGS_FAST）で解く（反応 III は 0）。WGS が平衡なら DRM の η1 と
SMR の η2 は一致するので、CH4 の消費を I 1 本に寄せても同じ。表面 Ru 量
[mol/kg_cat] = 担持率 / M_Ru × 分散度 で触媒重量あたりに直す（既定は原著の触媒の
3.2 wt%・44.2 % → 0.140 mol/kg）。

⚠️ 千代田の CT-CO2AR 型（Ru 数百 ppm / 低表面積 MgO）の分散度と有効係数は公表値が無いので、
   既定値は**原著の触媒**のまま。--ru-loading / --ru-dispersion / --eta で振ること。
⚠️ 原著の温度範囲は 550–750 ℃。入口側（400 ℃ 台）は外挿。
⚠️ **速度式に炭素生成の項は無い**。Ru の耐炭素性は a_C には現れず（a_C は気相だけで決まる）、
   析出が始まる閾値の側に出る（Rostrup-Nielsen & Bak Hansen 1993 Fig. 4 の読み取りで
   Ru ≈ 6.4、Ni-a ≈ 1.5。黒鉛基準の a_C がこれを超えて初めて析出。±30 %）。
   ただし千代田 JP2004-210626A 表1 では Ru/MgO でも Ac = 2.8 で 480 h で緩やかに失活し、
   Ac < 1 で再生できる。「炭素ができない」ではなく「ウィスカーで壊れない」が正確。

Ni と Ru の比較（--compare）は、同じ管・温度分布で両方を解き、3 経路最大 a_C と
CH4 転化率を 1 枚に重ねる（tube_carbon_compare_{case}{suffix}.png）。

実測（L = 0.5 m, 線形, η = 0.1, Ru は既定の触媒。括弧内は入口 1 cm 以降の最大）:

    条件                        触媒   管内の 3 経路最大 a_C        出口 CH4 転化率（平衡）
    A, 300 → 835 ℃              Ni     23.3（335 ℃）              87.6 %（87.9 %）
                                Ru     143（入口 3 µm）（3.1）     87.9 %
    A, 550 → 835 ℃              Ni     7.3（入口）（2.0）          87.8 %
                                Ru     13.9（入口）（1.96 ≈ Eq）   87.9 %
    E, 400 → 875 ℃              Ni     16.5（406 ℃）（15.3）       94.7 %（94.8 %）
                                Ru     34.7（入口）（4.1 ≈ Eq）    94.8 %
    A + H2O 80, 400 → 835 ℃,    Ni     0.80                        96.0 %（96.3 %）
      n = 2, L = 1 m            Ru     0.82（0.74）                96.3 %

  - Ru は 1 cm より先では Eq（窓の下限）に貼り付く。Ni は入口側で CO の行き過ぎ
    （反応 I がシフトより先行）やメタン化の遅れで Eq より大きく上に出る。
  - Ru の入口数 µm の鋭いピークは「供給ガス + シフト平衡」の状態。逆シフトで CO2 + H2 から
    CO ができ、改質（低温ではメタン化）が追いつく前に Boudouard / CO 還元が跳ねる。
    WGS_FAST を 1e2〜1e4 に振ってもピーク値はほぼ同じ（シフト平衡の値そのもの）。
    原著の WGS 平衡の確認は 550–750 ℃ なので、それより低い入口では外挿。
  - A/E は Ru でも a_C < 1 にできない（窓の判定どおり）。1 cm より先の最大 2.0〜4.1 は
    Ru 閾値 ≈ 6.4 の下、Ni-a ≈ 1.5 の上。
  - 水蒸気を足した成立例では Ni・Ru どちらも 1 未満。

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
窓の図 — 温度分布をどう選んでも越えられない熱力学の下限
────────────────────────────────────────────────────────────────────────
「入口を低めにして管内の温度をうまく制御すれば、全経路 a_C < 1 で通せるか」を、
速度式に頼らずに判定する（carbon_window()）。

気相は供給の元素組成を保ったまま 2 自由度（改質とシフトの進行度）で動く。

  (1) 触媒が効く前（未反応の供給ガス）は CO が 0 なので B・R は 0、M だけが効く。
      M < 1 でいられる上限温度を「凍結上限」と呼ぶ。供給に H2 が無いと M = ∞。
  (2) シフト（逆シフトを含む）は Ni でも Ru でも速く、CO はすぐシフト平衡に寄る。
      シフト平衡では B = R。改質が進むと M は下がり R は上がり、両者が交わるのが
      改質平衡の点なので、**3 経路の最大値の最小値 = その温度の平衡 a_C（Eq）に厳密に
      一致する**（数値走査でも確認済み）。

したがって入口温度 T_in で全経路 < 1 を保てる必要条件は

    M_凍結(T_in) < 1   かつ   T_in ≤ T ≤ T_op の全域で Eq(T) < 1

で、これは**速度式・触媒・管長・管径・温度分布の形のどれにもよらない**。
管長・管径・速度式・分布の形は「この条件を満たすときに実際に 1 未満で通せるか」に効く
（入口直後の CO の行き過ぎや、昇温に改質が遅れて M が上がる分）。

窓の図は横軸 = 温度、縦軸（対数）= Eq（= 全経路最大値の下限）と未反応供給ガスの M。
参考線に Rostrup-Nielsen & Bak Hansen (1993) Fig. 4 から読んだ析出の閾値
（黒鉛基準の a_C がこれを超えて初めて析出: Ni-a 1.5, Ru 6.4。目視読み取りで ±30 %）
を引く（references/carbon_activity.html §5.1）。

実測（窓の判定、黒鉛基準、5 ℃ 刻み）:

    供給                         Eq > 1 の温度域   凍結上限   必要条件を満たす入口
    A（S/C 1.4, CO2/CH4 2.2）     300–730 ℃        435 ℃     なし
    E（S/C 0.9, CO2/CH4 2.9）     300–765 ℃        455 ℃     なし
    F（S/C 1.2, CO2/CH4 1.9）     300–750 ℃        465 ℃     なし
    A + H2O 60 NL/h（S/C 4.0）    300–335 ℃        415 ℃     340–415 ℃
    A + H2O 80 NL/h（S/C 4.9）    なし             410 ℃     ≤ 410 ℃

  これは**必要条件**。範囲内でも、入口が低すぎると下記の CO の行き過ぎで 1 を超える。

PFR で実際に通せた例（L = 1 m, D = 12.7 mm, Xu–Froment, η = 0.1）:

    A + H2O 80, T_in 400 ℃, n = 2   → 管内の 3 経路最大 0.80, CH4 転化率 96 %
    F + H2O 80, T_in 420 ℃, n = 2   → 0.76
    E + H2O 100, T_in 400 ℃, n = 1  → 0.83
  T_in を 380 ℃ に下げると入口直後の CO の行き過ぎ（反応 I がシフトより先に進む）で
  1.0〜2.7 に跳ねる。凍結上限を超えると入口の M が 1 を超える。

────────────────────────────────────────────────────────────────────────
実行
────────────────────────────────────────────────────────────────────────
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py              # 改質 A
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py --case E
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py \
        --case A --length 0.5 --diameter 0.0127 --eta 0.1 --T-in 300

    # 水蒸気を 80 NL/h 足し、入口 400 ℃・入口側をゆっくり昇温（n = 2）・管長 1 m
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py \
        --case A --steam-add 80 --T-in 400 --T-shape 2 --length 1.0

    # Ru（Wei–Iglesia）で解く / Ni と Ru を両方解いて比較図も出す
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py --catalyst ru
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py --compare --case E --T-in 400
    # Ru の担持率・分散度を振る（例: 800 ppm・分散度 30 %。千代田型の公表値は無いので仮定）
    #   → 表面 Ru が 1/60 になり改質が平衡に追いつかない: 出口 CH4 転化率 85.1 %（平衡 87.9 %）、
    #     入口 1 cm 以降の最大 a_C 19（低温で改質が遅れ、シフト平衡の CO が Boudouard 側に出る）
    PYTHONPATH=. python3 -u examples/example_reformer_tube_carbon_activity.py \
        --catalyst ru --ru-loading 0.0008 --ru-dispersion 0.3

出力（既定の引数なら接尾辞なし。変えた引数は接尾辞 {suffix} に入る。例 _steam80_Tin400_n2_L1）:
    examples/output/reformer/tube_carbon_activity_{case}{suffix}.png と .csv   軸方向の図
    examples/output/reformer/tube_carbon_window_{case}{suffix}.png             窓の図
    examples/output/reformer/tube_carbon_activity_{case}{suffix}_ru.png / .csv Ru の軸方向
    examples/output/reformer/tube_carbon_compare_{case}{suffix}.png            Ni と Ru の比較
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

MODEL_LABEL = {"ni": "Ni, Xu–Froment", "ru": "Ru, Wei–Iglesia"}
CATALYST_COLOR = {"ni": "#2a78d6", "ru": "#c9a227"}

#: Wei & Iglesia 2004 Table 2（A [s⁻¹ kPa⁻¹], E [kJ/mol]）。表面 Ru 原子あたり。
RU_PARAMS = {"h2o": (4.7e4, 91.0), "co2": (8.7e4, 96.0)}
M_RU = 0.10107          # [kg/mol]
RU_LOADING = 0.032      # [-] 原著の触媒 3.2 wt%
RU_DISPERSION = 0.442   # [-] 同 44.2 %
#: Ru でシフトを平衡に保つための速い一次式の係数 [mol/(kg_cat·s·bar²)]。
#: 原著は「WGS は平衡」としか言わないので数値に意味は無い（平衡に貼り付けば良い）。
WGS_FAST = 1.0e3

#: 既定の管（「適当に」決めた実験室規模）。供給 113 NL/h に対して出口で平衡近くまで進む大きさ。
LENGTH = 0.5        # [m]
DIAMETER = 0.0127   # [m] 内径 1/2 インチ
RHO_BED = 1000.0    # [kg/m³] 充填密度
ETA = 0.1           # [-] 有効係数（一定）
T_IN = 300.0        # [℃] 入口温度
T_SHAPE = 1.0       # [-] 温度分布の指数 n（1 = 線形）
T_OUT_RANGE = (800.0, 900.0)    # [℃] 出口温度として想定する範囲（外れたら警告だけ）

#: Rostrup-Nielsen & Bak Hansen (1993) Fig. 4 から読んだ析出閾値（黒鉛基準の a_C）。
#: 目視読み取りで ±30 %。窓の図の参考線にだけ使う（判定は a_C = 1）。
CRIT_LINES = {"Ni-a (300 nm)": 1.5, "Ru": 6.4}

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


def ru_rates(p_bar: dict[str, float], T_kelvin: float, *, coreactant: str = "h2o",
             loading: float = RU_LOADING, dispersion: float = RU_DISPERSION
             ) -> tuple[float, float, float]:
    """Ru（Wei & Iglesia 2004）の (r1, r2, r3) [mol/(kg_cat·s)]。r3 = 0。

    r1 = n_s · k · p_CH4[kPa] · (1 − η2)、r2 は平衡に貼り付けるための速いシフト。
    """
    pCH4, pH2O, pCO, pH2, pCO2 = (max(p_bar[s], 0.0) for s in SPECIES)
    K1, K2, _K3 = reforming_K(T_kelvin)
    A, E = RU_PARAMS[coreactant]
    n_s = loading / M_RU * dispersion                       # 表面 Ru [mol/kg_cat]
    k = A * math.exp(-E / (R_KJ * T_kelvin))                # [s⁻¹ kPa⁻¹]
    # p_CH4·(1 − η2)。A〜F は H2O を含むが、0 でも発散しないように下限を置く
    drive = pCH4 - pCO * pH2 ** 3 / (K1 * max(pH2O, 1e-12))
    r1 = n_s * k * drive * 100.0                            # p [bar] → [kPa]
    r2 = WGS_FAST * (pCO * pH2O - pH2 * pCO2 / K2)
    return r1, r2, 0.0


#: 量論 ν[成分][反応]（反応 I, II, III）
NU = {"CH4": (-1, 0, -1), "H2O": (-1, -1, -2), "CO": (1, -1, 0),
      "H2": (3, 1, 4), "CO2": (0, 1, 1)}


# ────────────────────────────────────────────────────────────────
# PFR
# ────────────────────────────────────────────────────────────────
def solve_tube(F_in: dict[str, float], P_pa: float, T_op: float, *,
               T_in: float = T_IN, length: float = LENGTH, diameter: float = DIAMETER,
               rho_bed: float = RHO_BED, eta: float = ETA, shape: float = T_SHAPE,
               catalyst: str = "ni", ru_opts: dict | None = None, n_points: int = 201):
    """管を解いて (z [m], T [℃], {成分: F [mol/s] 配列}) を返す。F_in は mol/s。

    温度は T_in + (T_op − T_in)·(z/L)^shape（shape > 0 なので単調増加）。
    catalyst は "ni"（Xu–Froment）か "ru"（Wei–Iglesia）。ru_opts は ru_rates() の
    キーワード（coreactant / loading / dispersion）。
    """
    if shape <= 0:
        raise ValueError("shape は正（温度分布を単調増加にするため）")
    if catalyst == "ni":
        rates = xf_rates
    elif catalyst == "ru":
        def rates(p, T_kelvin):
            return ru_rates(p, T_kelvin, **(ru_opts or {}))
    else:
        raise ValueError(f"catalyst は 'ni' か 'ru'（{catalyst!r}）")
    area = math.pi / 4 * diameter ** 2
    P_bar = P_pa / 1e5

    def T_at(z):
        return T_in + (T_op - T_in) * (np.asarray(z) / length) ** shape

    def rhs(z, F):
        F = np.maximum(F, 0.0)
        tot = F.sum()
        p = {s: F[i] / tot * P_bar for i, s in enumerate(SPECIES)}
        r = rates(p, float(T_at(z)) + 273.15)
        return [rho_bed * area * eta * sum(nu * rj for nu, rj in zip(NU[s], r))
                for s in SPECIES]

    F0 = [F_in[s] for s in SPECIES]
    # 入口直後は CO の行き過ぎなどで a_C が鋭く跳ねるので、等間隔に対数間隔の点を足す
    z = np.unique(np.concatenate([np.linspace(0.0, length, n_points),
                                  length * np.geomspace(1e-6, 0.05, n_points // 2)]))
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
# 窓の判定（速度式によらない熱力学の下限）
# ────────────────────────────────────────────────────────────────
def frozen_cracking(F_in: dict[str, float], P_pa: float, T_celsius: float) -> float:
    """未反応の供給ガスのメタン分解 a_C。H2 が無ければ ∞（B・R は CO が 0 なので 0）。"""
    if F_in.get("H2", 0.0) <= 0.0:
        return math.inf
    tot = sum(F_in[s] for s in SPECIES)
    P_atm = P_pa / 101325.0
    p = {s: F_in[s] / tot * P_atm for s in SPECIES}
    return carbon_activity(p, T_celsius, per_route=True)["CH4_cracking"]


def carbon_window(F_in: dict[str, float], P_pa: float, T_op: float, *,
                  T_lo: float = 300.0, step: float = 5.0) -> dict:
    """T_lo〜T_op の各温度での Eq と未反応ガスの M、および入口として成り立つ温度。

    返り値の "feasible_T_in" は、M_凍結(T_in) < 1 かつ T_in〜T_op の全域で Eq < 1
    となる入口温度（格子点）の配列。これは**必要条件**で、範囲内でも速度論（入口直後の
    CO の行き過ぎ、昇温に改質が遅れて M が上がる分）で 1 を超えうる。空なら、どんな単調増加の温度分布・速度式・触媒・
    管寸法でも全経路 a_C < 1 では通せない（シフト平衡を仮定。モジュール docstring 参照）。
    """
    T = np.arange(T_lo, T_op + 1e-9, step)
    eq = np.array([carbon_activity(equilibrium_partials(F_in, t + 273.15, P_pa), float(t))
                   for t in T])
    frozen = np.array([frozen_cracking(F_in, P_pa, float(t)) for t in T])
    # 入口 T[i] から出口までの Eq の最大値（後ろからの累積最大）
    eq_tail_max = np.maximum.accumulate(eq[::-1])[::-1]
    ok = (frozen < 1.0) & (eq_tail_max < 1.0)
    above = T[eq > 1.0]
    return {
        "T": T, "eq": eq, "frozen": frozen,
        "eq_above": (above.min(), above.max()) if len(above) else None,
        "frozen_max_T": T[frozen < 1.0].max() if (frozen < 1.0).any() else None,
        "feasible_T_in": T[ok],
    }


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
    ax.set_title(f"Case {tag} — reformer tube ({MODEL_LABEL[geom.get('catalyst', 'ni')]} PFR), "
                 f"{P_label}   "
                 f"L={geom['length']:g} m, D={geom['diameter']*1e3:g} mm, "
                 f"$\\eta$={geom['eta']:g}, T ∝ (z/L)^{geom.get('shape', 1.0):g}",
                 color=INK, fontsize=11.5, pad=12, loc="left")
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
    return path


def draw_window(tag, win, P_label, path):
    """窓の図: 横軸 温度、縦軸（対数）Eq と未反応供給ガスの M。入口として成り立つ帯を塗る。"""
    T, eq, frozen = win["T"], win["eq"], win["frozen"]
    fig, ax = plt.subplots(figsize=(9.0, 5.6), dpi=200)
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    feas = win["feasible_T_in"]
    if len(feas):
        ax.axvspan(feas.min(), feas.max(), color=ROUTE_COLOR["CH4_cracking"], alpha=0.18,
                   lw=0, label=f"inlet T meeting the necessary condition: {feas.min():.0f}–{feas.max():.0f} °C")
    ax.axhline(1.0, color=ACCENT, lw=1.3, ls=(0, (4, 3)), label="$a_C = 1$ (graphite)")
    for (name, val), ls in zip(CRIT_LINES.items(), (":", "-.")):
        ax.axhline(val, color=MUTED, lw=1.0, ls=ls,
                   label=f"{name} threshold ≈ {val:g} (R-N & B-H 1993 Fig. 4, ±30 %)")
    ax.plot(T, eq, color=EQCOL, lw=2.4,
            label="Eq at local T  (= lower bound of max-route $a_C$ with shift equilibrated)")
    if np.isfinite(frozen).any():
        ax.plot(T, np.where(np.isfinite(frozen), frozen, np.nan),
                color=ROUTE_COLOR["CH4_cracking"], lw=2.0, ls="--",
                label="M of unreacted feed (catalyst not yet active)")
    ax.set_yscale("log")
    ax.set_xlim(T[0], T[-1])
    finite = np.concatenate([eq, frozen[np.isfinite(frozen)], [1.0, max(CRIT_LINES.values())]])
    ax.set_ylim(max(finite.min(), 1e-4) / 2, min(finite.max(), 1e4) * 2)
    ax.set_xlabel("Temperature  [°C]", color=INK2, fontsize=10.5)
    ax.set_ylabel("Carbon activity  $a_C$  [-]  (log)", color=INK2, fontsize=10.5)
    ax.tick_params(colors=MUTED, labelsize=9.5)
    ax.grid(True, color=GRID, lw=0.7)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    verdict = "feasible" if len(feas) else "NOT feasible for any monotonic profile"
    ax.set_title(f"Case {tag} — carbon window, {P_label}: {verdict}",
                 color=INK, fontsize=11.5, pad=12, loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=1, frameon=False,
              fontsize=8.6, labelcolor=INK2)
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
    return path


def draw_compare(tag, runs, P_label, geom, path):
    """Ni と Ru を同じ管・温度分布で解いた結果を重ねる。runs = {触媒: (z, T, F, ac, F_in)}。

    上段: 温度（左軸）と CH4 転化率（右軸）。下段: 3 経路最大 a_C と Eq、閾値の参考線。
    """
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.0, 8.4), dpi=200, sharex=True,
                                   gridspec_kw={"height_ratios": [1, 1.4]})
    fig.patch.set_facecolor(SURFACE)
    any_run = next(iter(runs.values()))
    z0, T0 = any_run[0], any_run[1]
    for a in (ax1, ax2):
        a.set_facecolor(SURFACE)
        a.grid(True, color=GRID, lw=0.7)
        a.tick_params(colors=MUTED, labelsize=9.5)
        for side in ("top",):
            a.spines[side].set_visible(False)
    ax1.plot(z0, T0, color=TEMPCOL, lw=2.4, label="Temperature (left)")
    ax1.set_ylabel("Temperature  [°C]", color=TEMPCOL, fontsize=10.5)
    ax1b = ax1.twinx()
    for cat, (z, _T, F, _ac, F_in) in runs.items():
        x = 1.0 - F["CH4"] / F_in["CH4"]
        ax1b.plot(z, x * 100, color=CATALYST_COLOR[cat], lw=1.9,
                  label=f"CH$_4$ conversion — {MODEL_LABEL[cat]}")
    ax1b.set_ylabel("CH$_4$ conversion  [%]", color=INK2, fontsize=10.5)
    ax1b.tick_params(colors=MUTED, labelsize=9.5)
    ax1b.spines["top"].set_visible(False)
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper left", frameon=False, fontsize=8.6,
               labelcolor=INK2)

    ax2.axhline(1.0, color=ACCENT, lw=1.3, ls=(0, (4, 3)), label="$a_C = 1$ (graphite)")
    for (name, val), ls in zip(CRIT_LINES.items(), (":", "-.")):
        ax2.axhline(val, color=MUTED, lw=1.0, ls=ls, label=f"{name} threshold ≈ {val:g}")
    for cat, (z, _T, _F, ac, _F_in) in runs.items():
        mx = np.max([ac[r] for r in CARBON_ROUTES], axis=0)
        ax2.plot(z, np.where(mx > 0, mx, np.nan), color=CATALYST_COLOR[cat], lw=2.0,
                 label=f"max of B/M/R — {MODEL_LABEL[cat]}")
    ax2.plot(z0, any_run[3]["equilibrium"], color=EQCOL, lw=2.0, ls="--",
             label="Eq at local T (lower bound)")
    ax2.set_yscale("log")
    ax2.set_ylabel("Carbon activity  $a_C$  [-]  (log)", color=INK2, fontsize=10.5)
    ax2.set_xlabel("Axial position  z  [m]", color=INK2, fontsize=10.5)
    ax2.set_xlim(z0[0], z0[-1])
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False,
               fontsize=8.6, labelcolor=INK2)
    ax1.set_title(f"Case {tag} — Ni vs Ru, {P_label}   L={geom['length']:g} m, "
                  f"D={geom['diameter']*1e3:g} mm, $\\eta$={geom['eta']:g}, "
                  f"T ∝ (z/L)^{geom['shape']:g}", color=INK, fontsize=11.5, pad=12, loc="left")
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
    return path


def report(z, T, F, ac, F_in, P_pa, T_op):
    """出口と管内の a_C を標準出力に出し、(管内の 3 経路最大, その位置の index) を返す。"""
    x_ch4 = (F_in["CH4"] - F["CH4"][-1]) / F_in["CH4"]
    x_co2 = (F_in["CO2"] - F["CO2"][-1]) / F_in["CO2"]
    p_eq = equilibrium_partials(F_in, T_op + 273.15, P_pa)
    eq_tot = sum(p_eq.values())
    c_in = F_in["CH4"] + F_in["CO2"]
    x_ch4_eq = 1 - (p_eq["CH4"] / eq_tot) / ((p_eq["CH4"] + p_eq["CO"] + p_eq["CO2"]) / eq_tot) \
        * c_in / F_in["CH4"]
    print(f"出口: CH4 転化率 {x_ch4*100:.2f} %（平衡 {x_ch4_eq*100:.2f} %）, "
          f"CO2 転化率 {x_co2*100:.2f} %, H2/CO {F['H2'][-1]/F['CO'][-1]:.3f}")
    print("出口 a_C: " + ", ".join(f"{r} {ac[r][-1]:.4f}" for r in CARBON_ROUTES)
          + f", 平衡 {ac['equilibrium'][-1]:.4f}")
    for k in list(CARBON_ROUTES) + ["equilibrium"]:
        above = np.where(ac[k] > 1.0)[0]
        rng = (f"z = {z[above.min()]:.3f}〜{z[above.max()]:.3f} m "
               f"（{T[above.min()]:.0f}〜{T[above.max()]:.0f} ℃）") if len(above) else "なし"
        print(f"  a_C > 1 の区間 {k:13s}: {rng}")
    mx = np.max([ac[r] for r in CARBON_ROUTES], axis=0)
    i = int(mx.argmax())
    print(f"管内の 3 経路最大 a_C: {mx[i]:.3f}（z = {z[i]:.4g} m, {T[i]:.0f} ℃）"
          f" → {'全域で 1 未満' if mx[i] < 1.0 else '1 を超える区間あり'}")
    rest = np.where(z >= 0.01)[0]
    if len(rest):
        j = rest[int(mx[rest].argmax())]
        print(f"  入口 1 cm 以降の最大  : {mx[j]:.3f}（z = {z[j]:.3f} m, {T[j]:.0f} ℃, "
              f"Eq {ac['equilibrium'][j]:.3f}）")
    return mx[i], i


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
    ap = argparse.ArgumentParser(description="改質管（Ni: Xu–Froment / Ru: Wei–Iglesia の PFR）の軸方向の炭素活量")
    ap.add_argument("--case", default="A", help=f"改質条件（{'/'.join(CASES)}）")
    ap.add_argument("--T-in", type=float, default=T_IN, help=f"入口温度 [℃]（既定 {T_IN:g}）")
    ap.add_argument("--length", type=float, default=LENGTH, help=f"管長 [m]（既定 {LENGTH:g}）")
    ap.add_argument("--diameter", type=float, default=DIAMETER,
                    help=f"内径 [m]（既定 {DIAMETER:g}）")
    ap.add_argument("--rho-bed", type=float, default=RHO_BED,
                    help=f"充填密度 [kg/m³]（既定 {RHO_BED:g}）")
    ap.add_argument("--eta", type=float, default=ETA, help=f"有効係数（既定 {ETA:g}）")
    ap.add_argument("--T-out", type=float, default=None,
                    help="出口温度 [℃]（既定はケースの運転温度。800〜900 ℃ の外は警告）")
    ap.add_argument("--T-shape", type=float, default=T_SHAPE,
                    help="温度分布の指数 n: T = T_in + (T_out − T_in)(z/L)^n（既定 1 = 線形）")
    ap.add_argument("--steam-add", type=float, default=0.0,
                    help="供給に足す水蒸気 [NL/h]（既定 0）")
    ap.add_argument("--catalyst", choices=("ni", "ru"), default="ni",
                    help="ni = Xu–Froment（既定）, ru = Wei–Iglesia")
    ap.add_argument("--compare", action="store_true",
                    help="Ni と Ru を両方解いて比較図も出す（--catalyst は無視）")
    ap.add_argument("--ru-coreactant", choices=tuple(RU_PARAMS), default="h2o",
                    help="Ru の A・E に使う Wei–Iglesia Table 2 の行（既定 h2o）")
    ap.add_argument("--ru-loading", type=float, default=RU_LOADING,
                    help=f"Ru 担持率 [-]（既定 {RU_LOADING:g} = 原著の触媒）")
    ap.add_argument("--ru-dispersion", type=float, default=RU_DISPERSION,
                    help=f"Ru 分散度 [-]（既定 {RU_DISPERSION:g} = 原著の触媒）")
    args = ap.parse_args()
    if args.case not in CASES:
        ap.error(f"--case は {list(CASES)} のいずれか")
    if args.T_shape <= 0:
        ap.error("--T-shape は正（温度分布を単調増加にするため）")

    cfg = CASES[args.case]
    T_op = cfg["T"] if args.T_out is None else args.T_out
    P_label = cfg["P"]
    P_pa = parse_pressure(P_label)
    F_in = feed_of(args.case)
    F_in["H2O"] += args.steam_add / NV / 3600.0
    geom = dict(length=args.length, diameter=args.diameter, eta=args.eta, shape=args.T_shape)
    W = args.rho_bed * math.pi / 4 * args.diameter ** 2 * args.length

    # 既定から変えた引数だけを出力名の接尾辞にする（既定なら従来どおり接尾辞なし）
    suffix = "".join(s for s, on in (
        (f"_steam{args.steam_add:g}", args.steam_add != 0.0),
        (f"_Tin{args.T_in:g}", args.T_in != T_IN),
        (f"_Tout{T_op:g}", args.T_out is not None),
        (f"_n{args.T_shape:g}", args.T_shape != T_SHAPE),
        (f"_L{args.length:g}", args.length != LENGTH),
        (f"_D{args.diameter*1e3:g}mm", args.diameter != DIAMETER),
        (f"_eta{args.eta:g}", args.eta != ETA),
        (f"_rho{args.rho_bed:g}", args.rho_bed != RHO_BED),
        (f"_ru{args.ru_coreactant}", args.ru_coreactant != "h2o"),
        (f"_ruw{args.ru_loading:g}", args.ru_loading != RU_LOADING),
        (f"_rud{args.ru_dispersion:g}", args.ru_dispersion != RU_DISPERSION)) if on)
    ru_opts = dict(coreactant=args.ru_coreactant, loading=args.ru_loading,
                   dispersion=args.ru_dispersion)

    shape_txt = "線形" if args.T_shape == 1.0 else f"(z/L)^{args.T_shape:g}"
    print(f"=== 改質 {args.case}: 入口 {args.T_in:g} ℃ → 出口 {T_op:g} ℃（{shape_txt}）, {P_label}")
    if not T_OUT_RANGE[0] <= T_op <= T_OUT_RANGE[1]:
        print(f"    ⚠️ 出口温度 {T_op:g} ℃ は想定範囲 {T_OUT_RANGE[0]:g}〜{T_OUT_RANGE[1]:g} ℃ の外")
    print(f"    管 L={args.length:g} m, D={args.diameter*1e3:g} mm, 触媒 {W*1e3:.1f} g, "
          f"η={args.eta:g}")
    if args.compare or args.catalyst == "ru":
        n_s = args.ru_loading / M_RU * args.ru_dispersion
        print(f"    Ru: Wei–Iglesia（{args.ru_coreactant} の行）, 担持 {args.ru_loading*100:g} wt%, "
              f"分散度 {args.ru_dispersion*100:g} % → 表面 Ru {n_s:.3f} mol/kg")
    print("    供給 [NL/h]: " + ", ".join(f"{s} {F_in[s]*3600*NV:.2f}" for s in SPECIES)
          + f"  (S/C {F_in['H2O']/F_in['CH4']:.2f}, CO2/CH4 {F_in['CO2']/F_in['CH4']:.2f})")

    # --- 窓の判定（速度式によらない） ---
    win = carbon_window(F_in, P_pa, T_op, T_lo=min(args.T_in, 300.0))
    rng = win["eq_above"]
    feas = win["feasible_T_in"]
    print("\n窓の判定（シフト平衡を仮定した熱力学の下限。速度式・触媒・管寸法によらない）:")
    print(f"  Eq > 1 の温度域        : {f'{rng[0]:.0f}〜{rng[1]:.0f} ℃' if rng else 'なし'}")
    fm = win["frozen_max_T"]
    print(f"  未反応ガスで M < 1 の上限: {f'{fm:.0f} ℃' if fm is not None else 'なし（H2 が無いか、全域で M ≥ 1）'}")
    if len(feas):
        print(f"  → 必要条件を満たす入口温度: {feas.min():.0f}〜{feas.max():.0f} ℃"
              f"（今の入口 {args.T_in:g} ℃ は"
              f"{'範囲内' if feas.min() <= args.T_in <= feas.max() else '範囲外'}）")
    else:
        print("  → どんな単調増加の温度分布でも全経路 a_C < 1 では通せない（供給組成の問題）")

    os.makedirs(OUT, exist_ok=True)
    win_png = os.path.join(OUT, f"tube_carbon_window_{args.case}{suffix}.png")
    draw_window(args.case, win, P_label, win_png)

    cats = ("ni", "ru") if args.compare else (args.catalyst,)
    runs = {}
    for cat in cats:
        z, T, F = solve_tube(F_in, P_pa, T_op, T_in=args.T_in, length=args.length,
                             diameter=args.diameter, rho_bed=args.rho_bed, eta=args.eta,
                             shape=args.T_shape, catalyst=cat, ru_opts=ru_opts)
        ac = carbon_profiles(z, T, F, F_in, P_pa)
        runs[cat] = (z, T, F, ac, F_in)
        print(f"\n--- 触媒 {MODEL_LABEL[cat]} ---")
        report(z, T, F, ac, F_in, P_pa, T_op)
        tail = "" if cat == "ni" else "_ru"           # Ni は従来どおりの名前
        png = os.path.join(OUT, f"tube_carbon_activity_{args.case}{suffix}{tail}.png")
        csv_path = os.path.join(OUT, f"tube_carbon_activity_{args.case}{suffix}{tail}.csv")
        draw(args.case, z, T, ac, P_label, dict(geom, catalyst=cat), png)
        write_csv(csv_path, z, T, F, ac)
        print(f"図 : {png}\nCSV: {csv_path}")
    if args.compare:
        cmp_png = os.path.join(OUT, f"tube_carbon_compare_{args.case}{suffix}.png")
        draw_compare(args.case, runs, P_label, geom, cmp_png)
        print(f"比較: {cmp_png}")
    print(f"窓 : {win_png}")


if __name__ == "__main__":
    main()
