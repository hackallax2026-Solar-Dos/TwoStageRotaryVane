#!/usr/bin/env python3
"""
Vane motor with early inlet close, run from the 15 gal tank into the Baldor 2 hp.
Finds the best regulator (running) pressure, motor size, inlet-close point, gear ratio
and load resistor for the 30 s average, with vane tips held at or below Mach 0.8.

Geometry (per motor): housing radius Rh, rotor offset e = 0.15 Rh, rotor radius r = Rh - e,
axial length L = 1.5 Rh, N = 6 vanes. Cell volume vs angle is integrated exactly from the
offset-circle geometry. A cell grows from V_min (at the seal line) to V_max over half a
turn, then is exhausted back down to V_min.
  "Inlet close" c = (V_close - V_min)/(V_max - V_min): the inlet port ends where the cell
  has reached fraction c of its stroke; the cell then expands adiabatically to V_max.
  V_min acts like piston clearance: it is refilled from atmospheric to P_in each cycle.
Cycle work and air per rev use the same ideal-valve formulas as engine_layouts.py.

Losses
  Leakage   bypass from inlet to exhaust past vane tips and ends, choked orifice
            A_leak = g * (2 L + 8 e + 4 r beta), gap g = 0.03 mm (GUESS). Leaked air does
            no work. Constant with speed, so it hurts most at low speed.
  Friction  eta_mech 0.70 of indicated work (vane friction, bearings) (GUESS).
            With the leakage this gives ~60% of full-admission work at 90 psig, which
            matches typical commercial vane motors (~1 hp from ~33 SCFM at 90 psig).
  Gearbox   96% per spur stage: none at 1:1, 1 stage up to 5:1, 2 stages above (GUESS).
            Ratio G = motor rpm / generator rpm.
  Tank, hose and Baldor generator exactly as in engine_layouts.py.
Constraints
  vane tip speed  w_motor * (r + 2e) <= 0.8 * a(T_cold), where T_cold is the coldest cell
                  air in the run (end of expansion), a = sqrt(k R T)
  generator       <= 3,000 rpm and <= 10 A, as in the piston runs
  optional practical vane wear limit (--tip-limit, m/s); commercial motors run ~20-30 m/s
Not modelled: compounding (two motors in series), port throttling at speed, vane chatter.
"""
import argparse, itertools, math, os
from multiprocessing import Pool
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from optimize_run import orifice, R, K, PSI, IN, GAL, RHO_STD

CV = R / (K - 1); CP = K * CV
PA = 14.696 * PSI
T_AMB = (70 - 32) * 5 / 9 + 273.15
V_TANK = 15 * GAL
P0 = 200 * PSI + PA
A_SUP = math.pi / 4 * (0.20 * IN) ** 2
CD = 0.7
HA = 15.0
KT, RW, TDRAG, IMAX, RPM_MAX = 0.682, 0.494, 0.48, 10.0, 3000
ETA_MECH, ETA_GEAR = 0.70, 0.95   # ETA_GEAR kept for reference; gear_eta() is used
ETA_STAGE = 0.96                    # per spur stage (GUESS, 95-97% typical)


def gear_eta(G):
    """Spur gear train efficiency: 0 stages at 1:1, 1 stage up to 5:1, 2 stages up to 25:1."""
    r = max(G, 1 / G)
    stages = 0 if abs(r - 1) < 1e-9 else (1 if r <= 5 else 2)
    return ETA_STAGE ** stages
GAP = 0.03e-3
NV = 6
ECC, ASPECT = 0.15, 1.5
DT, DUR = 0.05, 30.0
TIP_LIMIT = None


def geometry(Rh):
    e = ECC * Rh; r = Rh - e; L = ASPECT * Rh
    beta = 2 * math.pi / NV
    phi = np.linspace(0, 2 * math.pi, 3601)
    rho = e * np.cos(phi) + np.sqrt(Rh ** 2 - (e * np.sin(phi)) ** 2)
    dA = 0.5 * (rho ** 2 - r ** 2)
    # cell volume as a function of its centre angle
    cum = np.concatenate([[0], np.cumsum(0.5 * (dA[1:] + dA[:-1]) * np.diff(phi))])
    def cell(c):
        a, b = c - beta / 2, c + beta / 2
        f = lambda x: np.interp(x % (2 * math.pi), phi, cum) + cum[-1] * np.floor(x / (2 * math.pi))
        return L * (f(b) - f(a))
    vmax, vmin = cell(0.0), cell(math.pi)
    a_leak = GAP * (2 * L + 8 * e + 4 * r * beta)
    return dict(Rh=Rh, e=e, r=r, L=L, vmax=vmax, vmin=vmin, vs=vmax - vmin,
                disp=NV * (vmax - vmin), tip_r=r + 2 * e, a_leak=a_leak)


def coeffs(g, c):
    vs, vc = g["vs"], g["vmin"]
    voff = vc + c * vs; vmax = vc + vs
    alpha = NV * (c * vs + voff * (1 - (voff / vmax) ** (K - 1)) / (K - 1))
    beta = NV * vs
    return alpha, beta, NV * voff, NV * vc, voff / vmax


def run(args, record=False):
    Rh, c, preg, G, RL = args
    g = geometry(Rh)
    alpha, beta, mv_in, mv_cl, vratio = coeffs(g, c)
    Preg = preg * PSI + PA
    m = P0 * V_TANK / (R * T_AMB); m0 = m; T = T_AMB
    n = int(round(DUR / DT))
    P_el = np.zeros(n); rec = {k: np.zeros(n) for k in ("rpm_m", "rpm_g", "pin", "pt", "tip", "mach", "leak")} if record else None
    Imax = rpm_g_max = mach_max = tip_max = 0.0; leak_m = used_m = 0.0

    def demand(pin, T):
        W = max(0.0, alpha * pin - beta * PA)
        tq_g = ETA_MECH * gear_eta(G) * W / (2 * math.pi) * G
        wg = max(0.0, (tq_g - TDRAG) * (RL + RW) / (KT * KT))
        wm = wg * G
        mrev = max(0.0, (pin * mv_in - PA * mv_cl) / (R * T))
        leak = orifice(pin, T, PA, g["a_leak"], 0.8)
        return wm, wg, mrev * wm / (2 * math.pi), leak

    for i in range(n):
        pt = m * R * T / V_TANK
        lo, hi = PA, pt
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            wm, wg, me, lk = demand(mid, T)
            if orifice(pt, T, mid, A_SUP, CD) > me + lk:
                lo = mid
            else:
                hi = mid
        pin = min(0.5 * (lo + hi), Preg)
        wm, wg, me, lk = demand(pin, T)
        md = min(me + lk, m / DT)
        I = KT * wg / (RL + RW)
        P_el[i] = I * I * RL
        Tcold = T * vratio ** (K - 1)
        tip = wm * g["tip_r"]
        mach = tip / math.sqrt(K * R * Tcold)
        Imax = max(Imax, I); rpm_g_max = max(rpm_g_max, wg * 60 / (2 * math.pi))
        mach_max = max(mach_max, mach); tip_max = max(tip_max, tip)
        leak_m += min(lk, md) * DT; used_m += md * DT
        if record:
            for k, v in (("rpm_m", wm * 30 / math.pi), ("rpm_g", wg * 30 / math.pi), ("pin", (pin - PA) / PSI),
                         ("pt", (pt - PA) / PSI), ("tip", tip), ("mach", mach), ("leak", lk / max(md, 1e-9))):
                rec[k][i] = v
        U = m * CV * T - md * CP * T * DT + HA * (T_AMB - T) * DT
        m -= md * DT
        T = U / (m * CV)
    win = int(round(1 / DT))
    ok = mach_max <= 0.8 and Imax <= IMAX and rpm_g_max <= RPM_MAX and \
        (TIP_LIMIT is None or tip_max <= TIP_LIMIT)
    out = dict(args=args, avg=P_el.mean(), E=P_el.sum() * DT,
               peak=np.convolve(P_el, np.ones(win) / win, "valid").max(),
               Imax=Imax, rpm_g_max=rpm_g_max, mach=mach_max, tip=tip_max, ok=ok,
               leak_frac=leak_m / max(used_m, 1e-9), used=1 - m / m0, disp=g["disp"],
               expansion=1 / vratio)
    if record:
        rec["t"] = np.arange(n) * DT; rec["P"] = P_el
        out["rec"] = rec
    return out


def check_calibration():
    """Shaft power and air use at fixed 90 psig, full admission, 150 cc motor, 2,500 rpm."""
    Rh = min(np.arange(0.02, 0.08, 0.0005), key=lambda x: abs(geometry(x)["disp"] - 150e-6))
    g = geometry(Rh)
    alpha, beta, mv_in, mv_cl, _ = coeffs(g, 1.0)
    pin = 90 * PSI + PA; w = 2500 * 2 * math.pi / 60
    shaft = ETA_MECH * (alpha * pin - beta * PA) * w / (2 * math.pi)
    mdot = (pin * mv_in - PA * mv_cl) / (R * T_AMB) * w / (2 * math.pi) + orifice(pin, T_AMB, PA, g["a_leak"], 0.8)
    scfm = mdot / RHO_STD * 60 / 0.0283168
    leak = orifice(pin, T_AMB, PA, g["a_leak"], 0.8) / mdot
    print(f"Calibration: 150 cc vane motor at 90 psig, 2,500 rpm, full admission: {shaft:.0f} W shaft from "
          f"{scfm:.0f} SCFM ({shaft/745.7/scfm*33:.2f} hp per 33 SCFM; commercial ~1), leakage {leak*100:.0f}%")


def main():
    global TIP_LIMIT
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tip-limit", type=float, default=None, help="practical vane tip speed limit, m/s")
    a = ap.parse_args()
    TIP_LIMIT = a.tip_limit
    here = os.path.dirname(os.path.abspath(__file__))
    check_calibration()

    Rhs = [0.020, 0.025, 0.030, 0.035, 0.040, 0.045, 0.050, 0.060]
    cs = [1.0, 0.8, 0.6, 0.5, 0.4]
    pregs = [60, 80, 100, 125, 150, 200]
    Gs = [0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0]
    RLs = [12, 16, 20, 24, 30]
    grid = list(itertools.product(Rhs, cs, pregs, Gs, RLs))
    with Pool(4, initializer=_init, initargs=(TIP_LIMIT,)) as p:
        res = p.map(run, grid, chunksize=20)
    ok = [r for r in res if r["ok"]]
    print(f"{len(grid)} designs run, {len(ok)} meet all limits "
          f"(Mach <= 0.8, generator <= {RPM_MAX} rpm and {IMAX:g} A"
          + (f", tip <= {TIP_LIMIT:g} m/s" if TIP_LIMIT else "") + ")\n")

    def fmt(r):
        Rh, c, preg, G, RL = r["args"]
        return (f"{c*100:4.0f}% {r['expansion']:5.2f} {r['disp']*1e6:5.0f} {Rh*2000:5.0f} {preg:5.0f} {G:4.2f} {RL:4.0f} "
                f"{r['E']/1e3:6.1f} {r['avg']:6.0f} {r['peak']:6.0f} {r['tip']:5.0f} {r['mach']:5.2f} "
                f"{r['rpm_g_max']:5.0f} {r['Imax']:5.1f} {r['leak_frac']*100:4.0f}%")
    hdr = (f"{'close':>5} {'exp':>5} {'cc':>5} {'D mm':>5} {'P reg':>5} {'G':>4} {'R_L':>4} {'E kJ':>6} "
           f"{'avg W':>6} {'peak':>6} {'tip':>5} {'Mach':>5} {'g rpm':>5} {'I':>5} {'leak':>5}")
    print("Best design for 30 s average at each inlet-close point:")
    print(hdr)
    best_by_c = {}
    for c in cs:
        cand = [r for r in ok if r["args"][1] == c]
        if cand:
            b = max(cand, key=lambda r: r["avg"]); best_by_c[c] = b
            print(fmt(b))
    best = max(ok, key=lambda r: r["avg"])
    print("\nRunning pressure for the best size/close point (other knobs re-optimized):")
    print(hdr)
    by_p = {}
    for preg in pregs:
        cand = [r for r in ok if r["args"][0] == best["args"][0] and r["args"][1] == best["args"][1] and r["args"][2] == preg]
        if cand:
            b = max(cand, key=lambda r: r["avg"]); by_p[preg] = b
            print(fmt(b))
    bp = max(ok, key=lambda r: r["peak"])
    print("\nBest 1 s peak within limits:")
    print(hdr); print(fmt(bp))

    # plots
    fig, ax = plt.subplots(2, 2, figsize=(14, 9.5))
    xs = [c * 100 for c in best_by_c]
    ax[0, 0].plot(xs, [b["avg"] for b in best_by_c.values()], "o-", color="C0", lw=2, label="vane: 30 s average")
    ax[0, 0].plot(xs, [b["peak"] for b in best_by_c.values()], "s:", color="C0", lw=1.5, label="vane: 1 s peak (same design)")
    pist = {1.0: (660, 1686), 0.9: (723, 1849)}
    ax[0, 0].plot([100, 90], [660, 723], "D--", color="C3", lw=2, label="double-acting piston 150 cc, within limits")
    ax[0, 0].invert_xaxis(); ax[0, 0].grid(alpha=0.3); ax[0, 0].legend(fontsize=9); ax[0, 0].set_ylim(bottom=0)
    ax[0, 0].set(xlabel="inlet close, % of cell stroke", ylabel="W to resistor", title="Best design at each inlet-close point")
    ps = list(by_p)
    ax[0, 1].plot(ps, [by_p[p]["avg"] for p in ps], "o-", color="C2", lw=2, label="30 s average")
    ax[0, 1].plot(ps, [by_p[p]["peak"] for p in ps], "s--", color="C1", lw=2, label="1 s peak")
    ax[0, 1].set(xlabel="regulator set pressure, psig (200 = wide open)", ylabel="W",
                 title=f"Running pressure, {best['disp']*1e6:.0f} cc motor, close {best['args'][1]*100:.0f}%")
    ax[0, 1].grid(alpha=0.3); ax[0, 1].legend(); ax[0, 1].set_ylim(bottom=0)
    r = run(best["args"], record=True)["rec"]
    ax[1, 0].plot(r["t"], r["pt"], "C0-", lw=2, label="tank psig")
    ax[1, 0].plot(r["t"], r["pin"], "C1--", lw=2, label="motor inlet psig")
    ax2 = ax[1, 0].twinx()
    ax2.plot(r["t"], r["P"], "C3-.", lw=2, label="power W")
    ax[1, 0].set(xlabel="time (s)", ylabel="psig", title="Best design over the run", xlim=(0, 30))
    ax2.set_ylabel("W"); ax[1, 0].grid(alpha=0.3)
    h1, l1 = ax[1, 0].get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax[1, 0].legend(h1 + h2, l1 + l2, fontsize=9)
    ax[1, 1].plot(r["t"], r["mach"], "C4-", lw=2, label="tip Mach (cold air)")
    ax[1, 1].axhline(0.8, color="k", ls=":", label="Mach 0.8 limit")
    ax3 = ax[1, 1].twinx(); ax3.plot(r["t"], r["rpm_m"], "C5--", lw=2, label="motor rpm")
    ax[1, 1].set(xlabel="time (s)", ylabel="Mach", title="Vane tip Mach and motor speed", xlim=(0, 30))
    ax3.set_ylabel("rpm"); ax[1, 1].grid(alpha=0.3)
    h1, l1 = ax[1, 1].get_legend_handles_labels(); h2, l2 = ax3.get_legend_handles_labels()
    ax[1, 1].legend(h1 + h2, l1 + l2, fontsize=9)
    fig.suptitle("Vane motor with early inlet close, 15 gal @ 200 psig, Baldor 2 hp (guesses in script)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(here, "vane_motor" + ("_tiplimit" if TIP_LIMIT else "") + ".png"), dpi=120)


def _init(tl):
    global TIP_LIMIT
    TIP_LIMIT = tl


if __name__ == "__main__":
    main()
