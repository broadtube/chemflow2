"""改質管の炭素活量 example（窓の判定・温度分布の形）のテスト。"""

import math

import numpy as np
import pytest

pytest.importorskip("cantera")
pytest.importorskip("matplotlib")

import examples.example_reformer_tube_carbon_activity as tube  # noqa: E402
from chemflow2.core.carbon_activity import carbon_activity  # noqa: E402
from chemflow2.core.pressure import parse_pressure  # noqa: E402
from examples.example_reformer import CASES, NV  # noqa: E402

P_A = parse_pressure(CASES["A"]["P"])


def _feed_A(steam_add_nl=0.0):
    F = tube.feed_of("A")
    F["H2O"] += steam_add_nl / NV / 3600.0
    return F


def test_case_A_has_no_feasible_inlet():
    """A の供給のままでは、どんな単調増加の温度分布でも全経路 a_C < 1 は不可能。"""
    win = tube.carbon_window(_feed_A(), P_A, CASES["A"]["T"], step=10.0)
    assert len(win["feasible_T_in"]) == 0
    lo, hi = win["eq_above"]
    assert lo == 300.0 and 720.0 <= hi <= 740.0
    assert 420.0 <= win["frozen_max_T"] <= 440.0


def test_steam_addition_opens_window():
    """水蒸気 80 NL/h を足すと Eq > 1 の域が消え、400 ℃ 入口が必要条件を満たす。"""
    win = tube.carbon_window(_feed_A(80.0), P_A, CASES["A"]["T"], step=10.0)
    assert win["eq_above"] is None
    assert 400.0 in win["feasible_T_in"]


def test_equilibrium_is_lower_bound_under_shift_equilibrium():
    """シフト平衡の気相では、改質の進行度をどう取っても 3 経路最大 ≥ 平衡 a_C。"""
    from scipy.optimize import brentq

    T = 600.0
    F_in = _feed_A()
    f = np.array([F_in[s] for s in tube.SPECIES])   # CH4, H2O, CO, H2, CO2
    K2 = tube.reforming_K(T + 273.15)[1]
    P_atm = P_A / 101325.0
    a_eq = carbon_activity(tube.equilibrium_partials(F_in, T + 273.15, P_A), T)

    def comp(x1, x2):
        return f + np.array([-x1, -x1 - x2, x1 - x2, 3 * x1 + x2, x2])

    worst = math.inf
    for x1 in np.linspace(-0.04, 0.6, 161) * f[0]:
        lo = max(-f[4], -(f[3] + 3 * x1)) + 1e-15
        hi = min(x1 + f[2], f[1] - x1) - 1e-15

        def g(x2):
            F = comp(x1, x2)
            return math.log(F[4] * F[3] / (F[2] * F[1])) - math.log(K2)

        x2 = brentq(g, lo, hi)
        F = comp(x1, x2)
        p = {s: F[i] / F.sum() * P_atm for i, s in enumerate(tube.SPECIES)}
        worst = min(worst, carbon_activity(p, T))
    assert worst >= a_eq * (1 - 1e-3)
    assert worst == pytest.approx(a_eq, rel=0.05)    # 格子の粗さの範囲で一致


def test_frozen_cracking_without_h2_is_infinite():
    F = {"CH4": 1.0, "H2O": 1.0, "CO": 0.0, "H2": 0.0, "CO2": 1.0}
    assert tube.frozen_cracking(F, P_A, 400.0) == math.inf


def test_solve_tube_shape_profile():
    """温度分布 (z/L)^n は入口・出口を守り単調増加。n ≤ 0 は弾く。"""
    F_in = _feed_A(80.0)
    z, T, _F = tube.solve_tube(F_in, P_A, 835.0, T_in=400.0, length=0.2, shape=2.0,
                               n_points=21)
    assert T[0] == pytest.approx(400.0) and T[-1] == pytest.approx(835.0)
    assert np.all(np.diff(z) > 0) and np.all(np.diff(T) >= 0)
    np.testing.assert_allclose(T, 400.0 + 435.0 * (z / 0.2) ** 2)
    with pytest.raises(ValueError):
        tube.solve_tube(F_in, P_A, 835.0, shape=0.0)


# --- Ru（Wei & Iglesia 2004） --------------------------------------------- #
def test_ru_forward_rate_matches_table2_at_873K():
    """平衡から遠い組成で r1 / (表面 Ru · p_CH4[kPa]) = k(873 K)。

    Table 2 の実測 k は 0.18 s⁻¹ kPa⁻¹。同表の A・E（4.7e4, 91 kJ/mol）から組み直すと
    0.169 で、表の丸めの分だけ 6 % ずれる。ここでは A・E を使う実装なので 8 % で見る。
    """
    p = {"CH4": 0.25, "H2O": 0.25, "CO": 0.0, "H2": 0.01, "CO2": 0.0}     # bar
    r1, _r2, r3 = tube.ru_rates(p, 873.15)
    n_s = tube.RU_LOADING / tube.M_RU * tube.RU_DISPERSION
    assert r1 / (n_s * 25.0) == pytest.approx(0.18, rel=0.08)
    assert r3 == 0.0


def test_ru_rates_vanish_at_equilibrium():
    """Gibbs 平衡組成では改質もシフトも正味 0。"""
    T = 1073.15
    F_in = _feed_A()
    p_atm = tube.equilibrium_partials(F_in, T, P_A)
    p_bar = {s: v * 1.01325 for s, v in p_atm.items()}
    r1, r2, _ = tube.ru_rates(p_bar, T)
    r1_far, _, _ = tube.ru_rates({**p_bar, "CO": 0.0}, T)
    assert abs(r1) < 1e-6 * abs(r1_far)
    assert abs(r2) < 1e-6 * tube.WGS_FAST


def test_ru_tube_tracks_equilibrium_downstream():
    """既定の Ru 触媒では入口 1 cm より先の 3 経路最大が Eq に貼り付き、出口は平衡転化率。"""
    F_in = _feed_A()
    z, T, F = tube.solve_tube(F_in, P_A, 835.0, catalyst="ru", n_points=41)
    ac = tube.carbon_profiles(z, T, F, F_in, P_A)
    mx = np.max([ac[r] for r in tube.CARBON_ROUTES], axis=0)
    k = z >= 0.05
    assert np.all(mx[k] >= ac["equilibrium"][k] * (1 - 1e-3))
    assert np.all(mx[k] <= ac["equilibrium"][k] * 1.1)
    x = 1 - F["CH4"][-1] / F_in["CH4"]
    assert x == pytest.approx(0.879, abs=0.003)


def test_unknown_catalyst_rejected():
    with pytest.raises(ValueError):
        tube.solve_tube(_feed_A(), P_A, 835.0, catalyst="pt")
