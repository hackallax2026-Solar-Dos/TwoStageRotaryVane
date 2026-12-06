#!/usr/bin/env python3
"""
Compound vane motor, split version: the HP vane motor and the LP vane motor each drive
their OWN generator directly (no gears). Score = total power into both load resistors.
Same tank, hose, thermal, leakage and friction model as compound_vane.py.

Generators (from the challenge spec):
  Baldor 1 hp CDP3450 : 0.0333 V/rpm, 0.318 N.m/A, 0.425 ohm, drag 0.22 N.m, 9.7 A
  Baldor 2 hp CDP3590 : 0.0715 V/rpm, 0.682 N.m/A, 0.494 ohm, drag 0.48 N.m, 10 A
  Pittman 12/24 V are left out: 46 W rated, far too small for either stage here.
Limits: each generator <= 3,000 rpm and its max current, each rotor tip <= 50 m/s.
NOTE: the spec says "pick one of four motors" and the scope reads one load resistor,
so check with the organizers that two generators are allowed.

With separate shafts each stage finds its own speed:
  HP: eta * W_hp(P_in, P_mid)/(2 pi) = Kt_h*I_h + drag_h ,  I_h = Ke_h*w_h/(R_h + Rw_h)
  LP: eta * W_lp(P_mid)/(2 pi)       = Kt_l*I_l + drag_l
  P_mid: HP air flow (+ HP leak) = LP air flow (+ LP leak)
"""
import itertools, math, os
from multiprocessing import Pool
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import vane_motor as vm
from optimize_run import orifice, R, K, PSI

PA, CV, CP = vm.PA, vm.CV, vm.CP
GENS = {"B1": (0.318, 0.425, 0.22, 9.7), "B2": (0.682, 0.494, 0.48, 10.0)}
NAMES = {"B1": "Baldor 1 hp", "B2": "Baldor 2 hp"}
TIP_MAX, RPM_MAX = 50.0, 3000
DT = 0.1


def run(args, record=False):
    Rh, scale, c_hp, c_lp, preg, gh_name, gl_name, RLh, RLl = args
    gh, gl = vm.geometry(Rh), vm.geometry(Rh * scale)
    a_h, b_h, mi_h, mc_h, _ = vm.coeffs(gh, c_hp)
    a_l, b_l, mi_l, mc_l, _ = vm.coeffs(gl, c_lp)
    Kh, Rwh, T0h, Imh = GENS[gh_name]
    Kl, Rwl, T0l, Iml = GENS[gl_name]
    Preg = preg * PSI + PA
    m = vm.P0 * vm.V_TANK / (R * vm.T_AMB); m0 = m; T = vm.T_AMB
    n = int(round(vm.DUR / DT))
    Ph = np.zeros(n); Pl = np.zeros(n)
    rec = {k: np.zeros(n) for k in ("pt", "pin", "pmid", "rpm_h", "rpm_l")} if record else None
    lim = dict(Ih=0.0, Il=0.0, rh=0.0, rl=0.0, tip=0.0)

    def state(pin, T):
        lo, hi = PA, pin
        for _ in range(25):
            pm = 0.5 * (lo + hi)
            mr_h = max(1e-12, (pin * mi_h - pm * mc_h) / (R * T))
            Wh = max(0.0, a_h * pin - b_h * pm)
            Tm = max(60.0, T - Wh / mr_h / CP)
            Wl = max(0.0, a_l * pm - b_l * PA)
            wh = max(0.0, (vm.ETA_MECH * Wh / (2 * math.pi) - T0h) * (RLh + Rwh) / Kh ** 2)
            wl = max(0.0, (vm.ETA_MECH * Wl / (2 * math.pi) - T0l) * (RLl + Rwl) / Kl ** 2)
            lk_h = orifice(pin, T, pm, gh["a_leak"], 0.8)
            m_hp = mr_h * wh / (2 * math.pi) + lk_h
            m_lp = max(0.0, (pm * mi_l - PA * mc_l) / (R * Tm)) * wl / (2 * math.pi) + orifice(pm, Tm, PA, gl["a_leak"], 0.8)
            if m_hp > m_lp:
                lo = pm
            else:
                hi = pm
        return pm, wh, wl, m_hp

    for i in range(n):
        pt = m * R * T / vm.V_TANK
        lo, hi = PA, pt
        for _ in range(22):
            pin = 0.5 * (lo + hi)
            if orifice(pt, T, pin, vm.A_SUP, vm.CD) > state(pin, T)[3]:
                lo = pin
            else:
                hi = pin
        pin = min(0.5 * (lo + hi), Preg)
        pm, wh, wl, md = state(pin, T)
        md = min(md, m / DT)
        Ih = Kh * wh / (RLh + Rwh); Il = Kl * wl / (RLl + Rwl)
        Ph[i] = Ih * Ih * RLh; Pl[i] = Il * Il * RLl
        lim["Ih"] = max(lim["Ih"], Ih); lim["Il"] = max(lim["Il"], Il)
        lim["rh"] = max(lim["rh"], wh * 30 / math.pi); lim["rl"] = max(lim["rl"], wl * 30 / math.pi)
        lim["tip"] = max(lim["tip"], wh * gh["tip_r"], wl * gl["tip_r"])
        if record:
            for k, v in (("pt", (pt - PA) / PSI), ("pin", (pin - PA) / PSI), ("pmid", (pm - PA) / PSI),
                         ("rpm_h", wh * 30 / math.pi), ("rpm_l", wl * 30 / math.pi)):
                rec[k][i] = v
        U = m * CV * T - md * CP * T * DT + vm.HA * (vm.T_AMB - T) * DT
        m -= md * DT; T = U / (m * CV)
    P = Ph + Pl
    win = int(round(1 / DT))
    ok = (lim["Ih"] <= Imh and lim["Il"] <= Iml and lim["rh"] <= RPM_MAX and lim["rl"] <= RPM_MAX
          and lim["tip"] <= TIP_MAX)
    out = dict(args=args, avg=P.mean(), avg_h=Ph.mean(), avg_l=Pl.mean(), E=P.sum() * DT,
               peak=np.convolve(P, np.ones(win) / win, "valid").max(), ok=ok,
               disp_hp=gh["disp"], disp_lp=gl["disp"], D_hp=2 * Rh, D_lp=2 * Rh * scale, **lim)
    if record:
        rec["t"] = np.arange(n) * DT; rec["Ph"] = Ph; rec["Pl"] = Pl; out["rec"] = rec
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    grid = list(itertools.product([0.035, 0.045, 0.055], [1.2, 1.4, 1.7], [0.7, 0.5], [1.0, 0.7],
                                  [60, 80, 100], [("B1", "B2"), ("B2", "B1"), ("B2", "B2")], [12, 20, 30], [12, 20, 30]))
    grid = [(a, b, c, d, e, g[0], g[1], h, i) for a, b, c, d, e, g, h, i in grid]
    with Pool(4) as p:
        res = p.map(run, grid, chunksize=8)
    ok = sorted([r for r in res if r["ok"]], key=lambda r: -r["avg"])
    print(f"{len(grid)} split designs, {len(ok)} within limits\n")
    hdr = (f"{'HP cc':>6} {'LP cc':>6} {'HPcl':>5} {'LPcl':>5} {'Preg':>5} {'HP gen':>11} {'R_h':>4} {'LP gen':>11} {'R_l':>4} "
           f"{'E kJ':>6} {'avg W':>6} {'(HP+LP)':>11} {'peak':>6} {'rpm h/l':>11} {'tip':>4}")
    def fmt(r):
        Rh, s, ch, cl, p, ghn, gln, RLh, RLl = r["args"]
        return (f"{r['disp_hp']*1e6:6.0f} {r['disp_lp']*1e6:6.0f} {ch*100:4.0f}% {cl*100:4.0f}% {p:5.0f} "
                f"{NAMES[ghn]:>11} {RLh:4.0f} {NAMES[gln]:>11} {RLl:4.0f} {r['E']/1e3:6.1f} {r['avg']:6.0f} "
                f"{r['avg_h']:5.0f}+{r['avg_l']:<5.0f} {r['peak']:6.0f} {r['rh']:5.0f}/{r['rl']:<5.0f} {r['tip']:4.0f}")
    print("Top 8:"); print(hdr)
    for r in ok[:8]:
        print(fmt(r))
    print("\nBest per generator pairing:"); print(hdr)
    for pair in (("B1", "B2"), ("B2", "B1"), ("B2", "B2")):
        c = [r for r in ok if r["args"][5:7] == pair]
        if c:
            print(fmt(c[0]))
    best = ok[0]
    r = run(best["args"], record=True)["rec"]
    fig, ax = plt.subplots(1, 2, figsize=(14, 5.2))
    ax[0].plot(r["t"], r["pt"], "C0-", lw=2, label="tank")
    ax[0].plot(r["t"], r["pin"], "C1--", lw=2, label="HP inlet")
    ax[0].plot(r["t"], r["pmid"], "C2-.", lw=2, label="between stages")
    ax[0].set(title="Pressures, best split design", xlabel="time (s)", ylabel="psig", xlim=(0, 30))
    ax[0].grid(alpha=0.3); ax[0].legend(); ax[0].set_ylim(bottom=0)
    ax[1].plot(r["t"], r["Ph"] + r["Pl"], "C3-", lw=2, label=f"total ({best['avg']:.0f} W avg)")
    ax[1].plot(r["t"], r["Ph"], "C1--", lw=2, label=f"HP generator ({NAMES[best['args'][5]]})")
    ax[1].plot(r["t"], r["Pl"], "C2-.", lw=2, label=f"LP generator ({NAMES[best['args'][6]]})")
    ax[1].set(title="Power to resistors", xlabel="time (s)", ylabel="W", xlim=(0, 30))
    ax[1].grid(alpha=0.3); ax[1].legend(); ax[1].set_ylim(bottom=0)
    fig.tight_layout()
    fig.savefig(os.path.join(here, "compound_split.png"), dpi=120)


if __name__ == "__main__":
    main()
