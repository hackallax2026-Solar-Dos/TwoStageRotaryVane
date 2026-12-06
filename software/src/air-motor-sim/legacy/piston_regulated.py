#!/usr/bin/env python3
"""
150 cc/rev piston engines (2 x single-acting, 1 x double-acting; geometry from
engine_layouts.py) with the same freedoms the vane motor got: a regulator cap on the
inlet pressure, a gear stage to the Baldor 2 hp (eta 0.95 when G != 1), and the load
resistor, all optimized for the 30 s average within 3,000 rpm and 10 A.
G = engine rpm / generator rpm (G < 1 is a step-up). Tank, hose, thermal model and
eta_mech 0.6 as in engine_layouts.py.
"""
import itertools, math, os
from multiprocessing import Pool
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import engine_layouts as el
from optimize_run import orifice, R, PSI

PA, CV, CP = el.PA, el.CV, el.CP


def run(args, record=False):
    kind, c, preg, G, RL = args
    alpha, beta, mv_in, mv_cl = el.cycle_coeffs(el.layout(kind), c)
    eta_g = 1.0 if G == 1 else 0.95
    Preg = preg * PSI + PA
    m = el.P0 * el.V_TANK / (R * el.T_AMB); m0 = m; T = el.T_AMB
    n = int(round(el.DUR / el.DT))
    P_el = np.zeros(n); rpm_e = np.zeros(n); pin_a = np.zeros(n); pt_a = np.zeros(n)
    Imax = rg_max = 0.0

    def demand(pin, T):
        W = max(0.0, alpha * pin - beta * PA)
        tq_g = el.ETA_MECH * eta_g * W / (2 * math.pi) * G
        wg = max(0.0, (tq_g - el.TDRAG) * (RL + el.RW) / (el.KT ** 2))
        we = wg * G
        mrev = max(0.0, (pin * mv_in - PA * mv_cl) / (R * T))
        return we, wg, mrev * we / (2 * math.pi)

    for i in range(n):
        pt = m * R * T / el.V_TANK
        lo, hi = PA, pt
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if orifice(pt, T, mid, el.A_SUP, el.CD) > demand(mid, T)[2]:
                lo = mid
            else:
                hi = mid
        pin = min(0.5 * (lo + hi), Preg)
        we, wg, md = demand(pin, T)
        md = min(md, m / el.DT)
        I = el.KT * wg / (RL + el.RW)
        P_el[i] = I * I * RL; Imax = max(Imax, I); rg_max = max(rg_max, wg * 30 / math.pi)
        rpm_e[i] = we * 30 / math.pi; pin_a[i] = (pin - PA) / PSI; pt_a[i] = (pt - PA) / PSI
        U = m * CV * T - md * CP * T * el.DT + el.HA * (el.T_AMB - T) * el.DT
        m -= md * el.DT; T = U / (m * CV)
    win = int(round(1 / el.DT))
    out = dict(args=args, avg=P_el.mean(), E=P_el.sum() * el.DT,
               peak=np.convolve(P_el, np.ones(win) / win, "valid").max(), Imax=Imax, rg=rg_max,
               rpm_e0=rpm_e[0], ok=Imax <= el.IMAX and rg_max <= el.RPM_MAX)
    if record:
        out.update(t=np.arange(n) * el.DT, P=P_el, pin=pin_a, pt=pt_a, rpm_e=rpm_e)
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    kinds = ["single", "double"]
    cs = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4]
    pregs = [40, 50, 60, 70, 80, 100, 125, 200]
    Gs = [0.5, 0.67, 0.8, 1.0, 1.25, 1.5]
    RLs = [12, 16, 20, 24, 30]
    grid = list(itertools.product(kinds, cs, pregs, Gs, RLs))
    with Pool(4) as p:
        res = p.map(run, grid, chunksize=10)
    ok = [r for r in res if r["ok"]]
    names = {"single": "2 x single", "double": "1 x double"}
    hdr = f"{'layout':<11} {'cutoff':>6} {'P reg':>5} {'G':>5} {'R_L':>4} {'E kJ':>6} {'avg W':>6} {'peak W':>7} {'eng rpm0':>8} {'gen rpm':>7} {'I':>5}"
    def fmt(r):
        k, c, p, G, RL = r["args"]
        return (f"{names[k]:<11} {c*100:5.0f}% {p:5.0f} {G:5.2f} {RL:4.0f} {r['E']/1e3:6.1f} {r['avg']:6.0f} "
                f"{r['peak']:7.0f} {r['rpm_e0']:8.0f} {r['rg']:7.0f} {r['Imax']:5.1f}")
    best = {}
    for k in kinds:
        print(f"Best average per cutoff, {names[k]}:"); print(hdr)
        for c in cs:
            b = max((r for r in ok if r["args"][:2] == (k, c)), key=lambda r: r["avg"])
            best[(k, c)] = b; print(fmt(b))
        print()
    top = max(ok, key=lambda r: r["avg"])
    print("Running pressure sweep for the overall best layout/cutoff:"); print(hdr)
    byp = {}
    for p in pregs:
        b = max((r for r in ok if r["args"][:2] == top["args"][:2] and r["args"][2] == p), key=lambda r: r["avg"])
        byp[p] = b; print(fmt(b))

    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    x = [c * 100 for c in cs]
    for k, col, ls in (("single", "C0", "-"), ("double", "C3", "--")):
        ax[0].plot(x, [best[(k, c)]["avg"] for c in cs], marker="o", color=col, ls=ls, lw=2, label=f"{names[k]} piston, regulated")
    ax[0].axhline(953, color="C2", ls="-.", lw=2, label="vane, 40% close, 60 psig (953 W)")
    ax[0].invert_xaxis(); ax[0].grid(alpha=0.3); ax[0].legend(fontsize=9); ax[0].set_ylim(bottom=0)
    ax[0].set(xlabel="cutoff, % of stroke", ylabel="30 s average W", title="Piston (150 cc) with regulator + gear vs vane")
    ps = list(byp)
    ax[1].plot(ps, [byp[p]["avg"] for p in ps], "o-", color="C2", lw=2, label="30 s average")
    ax[1].plot(ps, [byp[p]["peak"] for p in ps], "s--", color="C1", lw=2, label="1 s peak")
    ax[1].set(xlabel="regulator set, psig (200 = open)", ylabel="W",
              title=f"Running pressure, {names[top['args'][0]]}, cutoff {top['args'][1]*100:.0f}%")
    ax[1].grid(alpha=0.3); ax[1].legend(); ax[1].set_ylim(bottom=0)
    r = run(top["args"], record=True)
    ax[2].plot(r["t"], r["pt"], "C0-", lw=2, label="tank psig")
    ax[2].plot(r["t"], r["pin"], "C1--", lw=2, label="engine inlet psig")
    a2 = ax[2].twinx(); a2.plot(r["t"], r["P"], "C3-.", lw=2, label="power W"); a2.set_ylabel("W")
    h1, l1 = ax[2].get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels()
    ax[2].legend(h1 + h2, l1 + l2, fontsize=9); ax[2].grid(alpha=0.3)
    ax[2].set(xlabel="time (s)", ylabel="psig", title="Best piston run", xlim=(0, 30))
    fig.tight_layout()
    fig.savefig(os.path.join(here, "piston_regulated.png"), dpi=120)


if __name__ == "__main__":
    main()
