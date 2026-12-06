"""
空気駆動ダイヤフラムコンプレッサー + バッファタンク + 駆動空気CV
横河 UT32A のPID設定パラメータでのシミュレーション

UT32Aパラメータとの対応（制御側はUT32Aで設定できる項目だけ）
    P   比例帯 [%]        0.0〜999.9   （ゲイン換算 Kp = 100/P）
    I   積分時間 [s]      OFF(=0), 1〜6000
    D   微分時間 [s]      OFF(=0), 1〜6000
    OH  出力上限 [%]      -4.9〜105.0
    OL  出力下限 [%]      -4.9〜105.0（OL<OH）
    MR  マニュアルリセット [%]  I=OFFのときのみ有効
    AR  アンチリセットワインドアップ（過積分防止）
        → モデルでは「出力リミット到達で積分停止」として扱う（AUTO相当の近似）
    FL  PV入力フィルタ [s]  OFF(=0), 1〜120（一次遅れ）
    DR  正逆動作         RVS（逆動作：PV<SPで出力増）固定
    制御周期はモデル上 Ts（実機の設定・仕様に合わせて変更）

単位: 圧力 MPa(G) / 容積 L / 流量 NL/min / 時間 s
使い方:
    python examples/example_compressor_ut32a_sim.py            # 現状 vs 調整後 を比較して図を表示
    python examples/example_compressor_ut32a_sim.py --save out.png
パラメータは下の PLANT / PID_OLD / PID_NEW を実機値に書き換えてください（初期値はサンプル）。
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass, field, replace

import numpy as np
import matplotlib.pyplot as plt

PATM = 0.1013  # MPa abs


@dataclass
class Plant:
    SV: float = 2.0        # 目標圧 [MPaG]
    span: float = 5.0      # PV入力レンジ幅 [MPa]（比例帯%の基準。要実機値）
    Ts: float = 0.1        # 制御周期 [s]（要実機値）
    T: float = 1200.0      # 計算時間 [s]
    dt: float = 0.01       # 積分刻み [s]
    Pt0: float = 1.9       # 初期タンク圧 [MPaG]
    u0: float = 50.0       # 初期CV開度 [%]
    # 消費
    Qc: float = 50 / 60          # ユーザー消費量 [NL/min]
    Qc2: float | None = None  # T/2以降の消費量（Noneで変化なし）
    # タンク・コンプレッサー
    Vtank: float = 0.5    # バッファタンク容積 [L]
    Vdisp: float = 103.0   # 行程容積 [cm3/stroke]
    Pin: float = 0.2       # 吸込圧 [MPaG]
    eta: float = 0.8       # 体積効率 [-]
    R: float = 10.0        # 増圧比（ストール圧/駆動圧）
    Psup: float = 0.6      # 駆動空気 供給圧 [MPaG]
    Pfric: float = 0.12    # 摩擦相当圧 [MPaG]
    Pstart: float = 0.13   # 起動に要る駆動圧 [MPaG]
    hyst: float = 0.03     # 停止後の再起動差圧（Ps - PV）[MPa]
    fmax: float = 3.0      # 最大ストローク速度 [Hz]
    fmin: float = 0.5      # 最低速度（これ未満で停止）[Hz]
    taper: float = 0.05    # ストール手前で減速し始める幅（Ps比）
    # CV・駆動空気
    tauA: float = 1.5      # 駆動空気圧の時定数 [s]
    tauV: float = 1.0      # CV動作の時定数 [s]
    db: float = 0.3        # CV不感帯 [%]

    @property
    def Vstd(self) -> float:
        """1ストロークの吐出量 [NL]"""
        return self.Vdisp / 1000 * (self.Pin + PATM) / PATM * self.eta


@dataclass
class UT32A:
    P: float = 100.0   # 比例帯 [%]
    I: float = 30      # 積分時間 [s]（0=OFF）
    D: float = 0       # 微分時間 [s]（0=OFF）
    OH: float = 100.0  # 出力上限 [%]
    OL: float = 0.0    # 出力下限 [%]
    MR: float = 50.0   # マニュアルリセット [%]（I=OFF時のみ）
    FL: float = 0      # PV入力フィルタ [s]（0=OFF）
    name: str = "UT32A"

    def check(self) -> None:
        assert 0.0 <= self.P <= 999.9, "P: 0.0〜999.9 %"
        assert self.I == 0 or 1 <= self.I <= 6000, "I: OFF or 1〜6000 s"
        assert self.D == 0 or 1 <= self.D <= 6000, "D: OFF or 1〜6000 s"
        assert -4.9 <= self.OL < self.OH <= 105.0, "OL/OH: -4.9〜105.0 %, OL<OH"
        assert self.FL == 0 or (1 <= self.FL <= 120 and float(self.FL).is_integer()), "FL: OFF or 1〜120 s（整数）"
        assert float(self.I).is_integer() and float(self.D).is_integer(), "I/D は 1 s 単位"


@dataclass
class Result:
    t: np.ndarray
    pv: np.ndarray
    pvf: np.ndarray
    mv: np.ndarray
    pa: np.ndarray
    stroke_t: list = field(default_factory=list)
    start_t: list = field(default_factory=list)
    metrics: dict = field(default_factory=dict)


def simulate(p: Plant, c: UT32A, record_every: int = 10) -> Result:
    c.check()
    dt = p.dt
    n = int(round(p.T / dt))
    Kp = 100.0 / max(c.P, 0.1)            # P=0.0 は 0.1% として扱う
    u = u_act = p.u0
    Pa = p.Psup * u / 100
    Pt = p.Pt0
    pvf = Pt
    I = u if c.I > 0 else c.MR
    pv_prev = pvf
    last_scan = None
    running = False
    phase = 0.0
    dP_stroke = p.Vstd * PATM / p.Vtank
    stroke_t, start_t = [], []
    rec = {k: [] for k in ("t", "pv", "pvf", "mv", "pa")}

    for k in range(n):
        t = k * dt
        # ---- UT32A PID（位置形・逆動作、制御周期 Ts）----
        if last_scan is None or t - last_scan >= p.Ts - 1e-9:
            h = p.Ts if last_scan is None else t - last_scan
            last_scan = t
            a = h / (c.FL + h) if c.FL > 0 else 1.0          # FL: PV入力フィルタ
            pvf += a * (Pt - pvf)
            e = (p.SV - pvf) / p.span * 100                  # 偏差 [%of入力レンジ]
            Pterm = Kp * e
            Dterm = -Kp * c.D * (pvf - pv_prev) / p.span * 100 / h if c.D > 0 else 0.0
            pv_prev = pvf
            if c.I > 0:
                I_new = I + Kp * h / c.I * e
                # AR: 出力リミット到達時は積分を止める（過積分防止の近似）
                I = min(max(I_new, c.OL - Pterm - Dterm), c.OH - Pterm - Dterm)
            else:
                I = c.MR
            u = min(max(Pterm + I + Dterm, c.OL), c.OH)

        # ---- CV（一次遅れ + 不感帯）と駆動空気圧 ----
        if abs(u - u_act) > p.db:
            u_act += (u - u_act) * min(1.0, dt / p.tauV)
        Pa += (p.Psup * u_act / 100 - Pa) * min(1.0, dt / p.tauA)

        # ---- コンプレッサー ----
        Ps = p.R * max(0.0, Pa - p.Pfric)                     # ストール圧
        spd = min(1.0, max(0.0, (Pa - p.Pfric) / (p.Psup - p.Pfric)))
        near = min(1.0, max(0.0, (Ps - Pt) / (p.taper * max(Ps, 1e-6))))
        f = p.fmax * spd * near
        if not running:
            if Pa >= p.Pstart and f >= p.fmin and Pt <= Ps - p.hyst:
                running = True
                start_t.append(t)
        elif f < p.fmin:
            running = False
            phase = 0.0
        if running:
            phase += f * dt
            if phase >= 1.0:
                phase -= 1.0
                stroke_t.append(t)
                Pt += dP_stroke

        # ---- ユーザー消費 ----
        Qc = p.Qc2 if (p.Qc2 is not None and t >= p.T / 2) else p.Qc
        Pt = max(0.0, Pt - Qc / 60 * dt * PATM / p.Vtank)

        if k % record_every == 0:
            for key, val in (("t", t), ("pv", Pt), ("pvf", pvf), ("mv", u), ("pa", Pa)):
                rec[key].append(val)

    r = Result(**{k: np.asarray(v) for k, v in rec.items()}, stroke_t=stroke_t, start_t=start_t)
    late = r.t >= p.T / 2
    seg = r.pv[late]
    r.metrics = dict(
        starts=len(start_t),
        starts_late=sum(s >= p.T / 2 for s in start_t),
        strokes=len(stroke_t),
        mean=float(seg.mean()),
        dev=float(seg.mean() - p.SV),
        min=float(seg.min()),
        max=float(seg.max()),
        p2p=float(seg.max() - seg.min()),
        sd=float(seg.std()),
        strokes_per_start=(sum(x >= p.T / 2 for x in stroke_t) / max(1, sum(s >= p.T / 2 for s in start_t))
                           if sum(s >= p.T / 2 for s in start_t) > 0 else float("nan")),
    )
    return r


def plant_info(p: Plant) -> str:
    V = p.Vstd
    qmin, qmax = p.fmin * V * 60, p.fmax * V * 60
    q = min(p.Qc, p.Qc2) if p.Qc2 is not None else p.Qc
    msg = (f"1ストローク吐出 {V:.2f} NL / 圧力上昇 {V*PATM/p.Vtank:.3f} MPa / "
           f"最小連続流量 {qmin:.1f} NL/min / 最大流量 {qmax:.1f} NL/min")
    msg += f"\n消費 {q*60:.0f} NL/h → 連続運転なら {q/V:.2f} ストローク/min"
    if q < qmin:
        msg += "（最小連続流量未満なので間欠運転が前提。目標は『1起動1ストローク』）"
    return msg


def report(name: str, r: Result) -> None:
    m = r.metrics
    print(f"[{name}] 起動 {m['starts']}回 (後半 {m['starts_late']}回), ストローク {m['strokes']}, "
          f"後半平均PV {m['mean']:.3f} ({m['dev']:+.3f}), 標準偏差 {m['sd']:.3f}, 幅 {m['p2p']:.3f} MPa "
          f"[{m['min']:.3f}〜{m['max']:.3f}] -> "
          + ("連続運転" if m['starts_late'] <= 1 else f"間欠運転（1起動あたり {m['strokes_per_start']:.1f} ストローク）"))


def plot(p: Plant, results: dict[str, Result], save: str | None = None, window: float = 300.0) -> None:
    colors = ["#7d838c", "#ff4f00", "#1f77b4", "#2ca02c"]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7), sharex=True,
                                   gridspec_kw={"height_ratios": [2, 1]})
    for i, (name, r) in enumerate(results.items()):
        c = colors[i % len(colors)]
        m = r.metrics
        ax1.plot(r.t, r.pv, color=c, lw=1.4,
                 label=f"{name}: 後半起動{m['starts_late']}回, 平均{m['mean']:.3f}")
        ax2.plot(r.t, r.mv, color=c, lw=1.4)
    ax1.axhline(p.SV, color="k", ls="--", lw=1, label="SV")
    # ストロークの目印（下端）
    lo, hi = ax1.get_ylim()
    for i, (name, r) in enumerate(results.items()):
        ax1.plot(r.stroke_t, np.full(len(r.stroke_t), lo + (hi - lo) * (0.02 + 0.03 * i)),
                 "|", color=colors[i % len(colors)], ms=6)
    if p.Qc2 is not None:
        for ax in (ax1, ax2):
            ax.axvline(p.T / 2, color="gray", ls=":")
    ax2.set_xlim(max(0.0, p.T - window), p.T)
    ys = np.concatenate([r.pv[r.t >= p.T - window] for r in results.values()])
    pad = (ys.max() - ys.min()) * 0.15 + 0.01
    ax1.set_ylim(min(ys.min(), p.SV) - 2 * pad, max(ys.max(), p.SV) + pad)
    ax1.set_ylabel("タンク圧 PV [MPaG]")
    ax2.set_ylabel("CV開度 MV [%]")
    ax2.set_xlabel("時間 [s]")
    ax2.set_ylim(0, 105)
    ax1.legend(loc="upper right", fontsize=9)
    ax1.set_title(plant_info(p), fontsize=9, loc="left")
    for ax in (ax1, ax2):
        ax.grid(alpha=0.3)
    fig.tight_layout()
    if save:
        fig.savefig(save, dpi=120)
        print(f"saved: {save}")
    else:
        plt.show()


def _setup_jp_font() -> None:
    from matplotlib import font_manager
    for name in ("Noto Sans CJK JP", "IPAexGothic", "IPAGothic", "Yu Gothic", "Meiryo",
                 "Hiragino Sans", "MS Gothic"):
        if any(f.name == name for f in font_manager.fontManager.ttflist):
            plt.rcParams["font.family"] = name
            return


# ===== ここを実機値に書き換え（プラント側の初期値はサンプル）=====
PLANT = Plant()
UT_OLD = UT32A(P=5.0, I=3, FL=0, name="現状（仮）")
UT_NEW = UT32A(P=25.0, I=30, FL=0, name="調整後")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--save", help="図をファイル保存（指定しなければ表示）")
    ap.add_argument("--step", type=float, help="T/2で消費量をこの値[NL/min]に変更")
    ap.add_argument("--window", type=float, default=300.0, help="図に表示する末尾の時間幅 [s]")
    ap.add_argument("--sweep", action="store_true", help="P×I×FLのグリッド探索を実行")
    args = ap.parse_args()
    _setup_jp_font()

    p = replace(PLANT, Qc2=args.step) if args.step is not None else PLANT
    print(plant_info(p))

    if args.sweep:
        sweep(p)
        return

    results = {c.name: simulate(p, c) for c in (UT_OLD, UT_NEW)}
    for name, r in results.items():
        report(name, r)
    plot(p, results, args.save, args.window)


def sweep(p: Plant, Ps_=(5, 10, 25, 50, 100), Is=(3, 10, 30, 100), FLs=(0, 2)) -> None:
    """UT32Aの P・I・FL の組合せで、後半の起動回数・平均偏差・幅を一覧表示"""
    print(f"{'P[%]':>6} {'I[s]':>5} {'FL':>4} | {'起動あたり':>6} {'平均偏差':>8} {'標準偏差':>8} {'幅':>7}")
    for FL in FLs:
        for P in Ps_:
            for I in Is:
                m = simulate(p, UT32A(P=P, I=I, FL=FL)).metrics
                n = m["strokes_per_start"]
                flag = "  ◎" if (n != n or n <= 1.2) and abs(m["dev"]) < 0.01 * p.SV else ""
                print(f"{P:6.0f} {I:5.0f} {FL:4.0f} | {n:6.1f} "
                      f"{m['dev']:+8.3f} {m['sd']:8.3f} {m['p2p']:7.3f}{flag}")


if __name__ == "__main__":
    main()
