r"""サンプル: 電気炉の温度 PID 制御 — サイリスタゲイン・炉ゲイン・むだ時間の影響を比べる。

炉を「むだ時間 L + 1 次遅れ T + 1 次遅れ T2」で近似し、PID（比例帯 PB・積分時間 Ti・
微分時間 Td）で SV = 200 ℃ に制御したときの PV と MV を 4 ケースで並べる。

────────────────────────────────────────────────────────────────────────
モデル
────────────────────────────────────────────────────────────────────────
    PID 出力 MV [%]  →  サイリスタ（ゲイン G、100 % でクリップ）
                   →  電力 p（位相制御で電圧フィードバックなしなら p ∝ 電圧² → sq=True）
                   →  むだ時間 L  →  1 次遅れ T（炉ゲイン K [℃/%]）→  1 次遅れ T2  →  PV

PID は速度形ではなく位置形で、
  - 比例帯 PB [%] は計測スパン 400 ℃ に対する値（Kc = 100 / (PB/100 · span)）
  - 微分は不完全微分（時定数 Td/8 のフィルタ）
  - 積分はアンチワインドアップ（出力が飽和しているときは、飽和を解く向きにだけ積分する）

ケース（G = サイリスタゲイン、K = 炉ゲイン、L = むだ時間、T = 1 次遅れ）:

    A  G=1, K=6 ℃/%                      … 基準
    B  G=2, K=10 ℃/%, 位相制御（p ∝ 電圧²）
    C  G=3, K=10 ℃/%, 位相制御, L=120 s
    D  G=4, K=10 ℃/%, 位相制御, L=180 s, T=900 s

ループゲインは Kc·G·K（位相制御では動作点の傾き 2·th/100 も掛かる）で効くので、
同じ PID 設定のまま G・K・L を大きくすると振動・リミットサイクルに近づく様子が見える。
標準出力には 5000 s 以降（整定後）の PV の最小・最大・平均を出す。

────────────────────────────────────────────────────────────────────────
実行
────────────────────────────────────────────────────────────────────────
    python3 examples/example_pid_furnace_sim.py

出力: examples/output/pid_furnace_sim.png
要 numpy + matplotlib。図中のラベルは英語（CJK フォントが無い環境で豆腐になるため。
他の example と同じ方針）。
"""

import os

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

OUT = os.path.join(os.path.dirname(__file__), "output")


def sim(G=1.0, K=6.0, T=600, L=60, T2=60, sq=False, tend=8000, dt=0.5,
        PB=20, Ti=200, Td=20, SV=200, Tamb=25):
    """1 ケースを解いて (時刻 [s], PV [℃], MV [%]) を返す。

    G    サイリスタゲイン（MV → サイリスタ出力。100 % でクリップ）
    K    炉ゲイン [℃/%]（電力 1 % あたりの到達温度上昇）
    T    1 次遅れ時定数 [s]、T2 2 段目の 1 次遅れ [s]、L むだ時間 [s]
    sq   True なら位相制御・電圧フィードバックなし（電力 ∝ 電圧²）
    PB   比例帯 [%]（スパン 400 ℃）、Ti 積分時間 [s]、Td 微分時間 [s]
    SV   設定値 [℃]、Tamb 周囲温度 [℃]（初期温度）
    """
    span = 400
    Kc = 100 / (PB / 100 * span)
    n = int(tend / dt)
    buf = int(L / dt)
    u_hist = np.zeros(n + buf)
    x1 = x2 = 0.0
    pv = np.zeros(n)
    mv = np.zeros(n)
    integ = 0.0
    e_prev = SV - Tamb          # 初期偏差で初期化（最初のステップで微分キックを出さない）
    dfilt = 0.0
    for k in range(n):
        y = Tamb + x2
        pv[k] = y
        e = SV - y
        de = (e - e_prev) / dt
        e_prev = e
        dfilt += (de - dfilt) * dt / (Td / 8 + 1e-9)    # 不完全微分
        out = Kc * (e + integ / Ti + Td * dfilt)
        # アンチワインドアップ: 飽和していなければ積分、飽和中は解く向きのときだけ積分
        if 0 < out < 100 or (out >= 100 and e < 0) or (out <= 0 and e > 0):
            integ += e * dt
        out = min(max(out, 0), 100)
        mv[k] = out
        th = min(max(G * out, 0), 100)      # サイリスタゲイン（100 % でクリップ）
        p = th ** 2 / 100 if sq else th     # 位相制御・FB なし → 電力 ∝ 電圧²
        u_hist[k + buf] = p
        u = u_hist[k]                       # むだ時間
        x1 += (K * u - x1) * dt / T
        x2 += (x1 - x2) * dt / T2
    return np.arange(n) * dt, pv, mv


#: (図のタイトル, 標準出力用の説明, sim() の引数)
CASES = [
    ("A: thyristor gain 1, furnace gain 6 °C/%",
     "A: ゲイン1, 炉ゲイン小(6℃/%)", dict(G=1, K=6)),
    ("B: gain 2, furnace gain 10 °C/%, phase control",
     "B: ゲイン2, 炉ゲイン大(10℃/%), 位相制御", dict(G=2, K=10, sq=True)),
    ("C: gain 3, furnace gain 10 °C/%, dead time 120 s",
     "C: ゲイン3, 炉ゲイン大, むだ時間120s", dict(G=3, K=10, L=120, sq=True)),
    ("D: gain 4, furnace gain 10 °C/%, dead time 180 s, T = 900 s",
     "D: ゲイン4, 炉ゲイン大, むだ時間180s", dict(G=4, K=10, L=180, sq=True, T=900)),
]


def main():
    fig, ax = plt.subplots(4, 1, figsize=(7, 11), sharex=True)
    for a, (title, desc, kw) in zip(ax, CASES):
        t, pv, mv = sim(**kw)
        a.plot(t / 60, pv, "C3", label="PV")
        a.axhline(200, color="k", ls="--", lw=0.8)
        a2 = a.twinx()
        a2.plot(t / 60, mv, "C0", lw=0.7, alpha=0.6)
        a2.set_ylim(-5, 105)
        a2.set_ylabel("MV  [%]")
        a.set_title(title, fontsize=10)
        a.set_ylabel("PV  [°C]")
        # 元は 0〜320 ℃ 固定だったが、C・D は PV が 345・358 ℃ まで振れて山が切れるので広げる
        a.set_ylim(0, max(320, pv.max() * 1.05))
        m = t > 5000                        # 整定後の区間
        print(f"{desc}  PV min/max/mean {pv[m].min():.1f} {pv[m].max():.1f} {pv[m].mean():.1f}")
    ax[-1].set_xlabel("time  [min]")
    fig.tight_layout()
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "pid_furnace_sim.png")
    fig.savefig(path, dpi=110)
    print(f"図: {path}")


if __name__ == "__main__":
    main()
