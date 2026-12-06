#!/usr/bin/env python3
"""
Compound vane motor: a small high-pressure (HP) vane motor exhausts into a short
receiver/pipe that feeds a larger low-pressure (LP) vane motor. Both rotors sit on one
shaft (no merging stage needed), geared to the Baldor 2 hp at 96% per spur stage. Same tank, hose, thermal model, leakage, friction
and generator limits as vane_motor.py.

Per time step (quasi-steady):
  HP cycle: inlet P_in (regulated), inlet close c_hp, exhausts against P_mid.
            W_hp = a_hp*P_in - b_hp*P_mid, air/rev = (P_in*Voff - P_mid*Vmin)/(R T_in)
            HP leakage goes from P_in to P_mid, so the LP stage still uses it.
  Receiver: T_mid = T_in - (HP indicated work per kg)/cp (adiabatic, no reheat; GUESS,
            conservative: warming the receiver with fins would help)
  LP cycle: inlet P_mid, inlet close c_lp, exhausts to atmosphere; leaks to atmosphere.
  P_mid is where HP flow (+HP leak) equals LP flow (+LP leak); speed comes from the
  torque balance with the generator; P_in from the hose supply balance, capped by
  the regulator.
LP size = HP size x scale (all dimensions), so swept volume ratio = scale^3.
Tips: both rotors at shaft speed; the larger LP rotor sets the tip speed (<= 50 m/s).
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
TIP_MAX = 50.0
SINGLE_VANE = 964.0  # single vane, 42 cc, 5:1 one spur stage
DT = 0.1


def run(args, record=False):
    Rh, scale, c_hp, c_lp, preg, G, RL = args
    gh, gl = vm.geometry(Rh), vm.geometry(Rh * scale)
    a_h, b_h, mi_h, mc_h, vr_h = vm.coeffs(gh, c_hp)
    a_l, b_l, mi_l, mc_l, vr_l = vm.coeffs(gl, c_lp)
    Preg = preg * PSI + PA
    m = vm.P0 * vm.V_TANK / (R * vm.T_AMB); m0 = m; T = vm.T_AMB
    n = int(round(vm.DUR / DT))
    P_el = np.zeros(n)
    rec = {k: np.zeros(n) for k in ("pt", "pin", "pmid", "rpm", "Tmid", "Ttank", "Tout")} if record else None
    Imax = rg_max = tip_max = 0.0
    wm = 0.0

    def mid_state(pin, T, wl):
        """P_mid for a given inlet; speed wl (from the previous step) only weights the leaks.
        Returns (pmid, Tmid, total work per rev, HP kg per rev, HP leak kg/s)."""
        wl = max(wl, 1.0)
        lo, hi = PA, pin
        for _ in range(25):
            pm = 0.5 * (lo + hi)
            mr_h = max(1e-12, (pin * mi_h - pm * mc_h) / (R * T))
            Tm = max(60.0, T - max(0.0, a_h * pin - b_h * pm) / mr_h / CP)
            lk_h = orifice(pin, T, pm, gh["a_leak"], 0.8)
            m_hp = mr_h * wl / (2 * math.pi) + lk_h
            m_lp = max(0.0, (pm * mi_l - PA * mc_l) / (R * Tm)) * wl / (2 * math.pi) + orifice(pm, Tm, PA, gl["a_leak"], 0.8)
            if m_hp > m_lp:
                lo = pm
            else:
                hi = pm
        pm = 0.5 * (lo + hi)
        W = max(0.0, a_h * pin - b_h * pm) + max(0.0, a_l * pm - b_l * PA)
        return pm, Tm, W, mr_h, lk_h

    def speed(W):
        tq_g = vm.ETA_MECH * vm.gear_eta(G) * W / (2 * math.pi) * G
        return max(0.0, (tq_g - vm.TDRAG) * (RL + vm.RW) / (vm.KT ** 2))

    def demand(pin, T, wl):
        pm, Tm, W, mr_h, lk_h = mid_state(pin, T, wl)
        wg = speed(W)
        return pm, Tm, wg, mr_h * wg * G / (2 * math.pi) + lk_h

    for i in range(n):
        pt = m * R * T / vm.V_TANK
        for _ in range(3 if i == 0 else 1):
            lo, hi = PA, pt
            for _ in range(22):
                pin = 0.5 * (lo + hi)
                if orifice(pt, T, pin, vm.A_SUP, vm.CD) > demand(pin, T, wm)[3]:
                    lo = pin
                else:
                    hi = pin
            pin = min(0.5 * (lo + hi), Preg)
            pm, Tm, wg, md = demand(pin, T, wm)
            wm = wg * G
        md = min(md, m / DT)
        I = vm.KT * wg / (RL + vm.RW)
        P_el[i] = I * I * RL
        Imax = max(Imax, I); rg_max = max(rg_max, wg * 30 / math.pi)
        tip_max = max(tip_max, wm * gl["tip_r"])
        if record:
            for k, v in (("pt", (pt - PA) / PSI), ("pin", (pin - PA) / PSI), ("pmid", (pm - PA) / PSI),
                         ("rpm", wm * 30 / math.pi), ("Tmid", Tm - 273.15), ("Ttank", T - 273.15),
                         ("Tout", Tm - 273.15 - max(0.0, a_l * pm - b_l * PA) /
                          max(1e-12, (pm * mi_l - PA * mc_l) / (R * Tm)) / CP)):
                rec[k][i] = v
        U = m * CV * T - md * CP * T * DT + vm.HA * (vm.T_AMB - T) * DT
        m -= md * DT; T = U / (m * CV)
    win = int(round(1 / DT))
    out = dict(args=args, avg=P_el.mean(), E=P_el.sum() * DT,
               peak=np.convolve(P_el, np.ones(win) / win, "valid").max(),
               Imax=Imax, rg=rg_max, tip=tip_max, disp_hp=gh["disp"], disp_lp=gl["disp"],
               ok=Imax <= vm.IMAX and rg_max <= vm.RPM_MAX and tip_max <= TIP_MAX)
    if record:
        rec["t"] = np.arange(n) * DT; rec["P"] = P_el; out["rec"] = rec
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    grid = list(itertools.product([0.020, 0.025, 0.030], [1.4, 1.7, 2.0], [0.7, 0.5], [1.0, 0.7, 0.5],
                                  [70, 80, 90, 100], [1.0, 3.0, 4.0, 5.0, 6.0], [16, 20, 24]))
    with Pool(4) as p:
        res = p.map(run, grid, chunksize=8)
    ok = [r for r in res if r["ok"]]
    print(f"{len(grid)} compound designs, {len(ok)} within limits (tip <= {TIP_MAX:g} m/s, gen <= 3000 rpm, 10 A)\n")
    hdr = (f"{'HP cc':>6} {'LP cc':>6} {'ratio':>5} {'HPclose':>7} {'LPclose':>7} {'Preg':>5} {'G':>4} {'R_L':>4} "
           f"{'E kJ':>6} {'avg W':>6} {'peak W':>7} {'tip':>5} {'I':>5}")
    def fmt(r):
        Rh, s, ch, cl, p, G, RL = r["args"]
        return (f"{r['disp_hp']*1e6:6.0f} {r['disp_lp']*1e6:6.0f} {s**3:5.1f} {ch*100:6.0f}% {cl*100:6.0f}% {p:5.0f} "
                f"{G:4.0f} {RL:4.0f} {r['E']/1e3:6.1f} {r['avg']:6.0f} {r['peak']:7.0f} {r['tip']:5.0f} {r['Imax']:5.1f}")
    ok.sort(key=lambda r: -r["avg"])
    print("Top 8 by 30 s average:"); print(hdr)
    for r in ok[:8]:
        print(fmt(r))
    best = ok[0]
    print("\nRegulator sweep, best geometry (G, R_L re-optimized):"); print(hdr)
    byp = {}
    for p in (70, 80, 90, 100):
        c = [r for r in ok if r["args"][:4] == best["args"][:4] and r["args"][4] == p]
        if c:
            byp[p] = max(c, key=lambda r: r["avg"]); print(fmt(byp[p]))
    print("\nBest per volume ratio:"); print(hdr)
    for s in (1.4, 1.7, 2.0):
        print(fmt(max((r for r in ok if r["args"][1] == s), key=lambda r: r["avg"])))

    r = run(best["args"], record=True)["rec"]
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    ax[0].plot(r["t"], r["pt"], "C0-", lw=2, label="tank")
    ax[0].plot(r["t"], r["pin"], "C1--", lw=2, label="HP inlet")
    ax[0].plot(r["t"], r["pmid"], "C2-.", lw=2, label="between stages")
    ax[0].set(title="Pressures, best compound design", xlabel="time (s)", ylabel="psig", xlim=(0, 30))
    ax[0].grid(alpha=0.3); ax[0].legend(); ax[0].set_ylim(bottom=0)
    ax[1].plot(r["t"], r["P"], "C3-", lw=2, label=f"compound vane ({best['avg']:.0f} W avg)")
    ax[1].axhline(SINGLE_VANE, color="C0", ls="--", label=f"single vane avg ({SINGLE_VANE:.0f} W)")
    ax[1].axhline(1012, color="C4", ls=":", label="regulated piston avg (1,012 W)")
    ax[1].set(title="Power to resistor", xlabel="time (s)", ylabel="W", xlim=(0, 30))
    ax[1].grid(alpha=0.3); ax[1].legend(fontsize=9); ax[1].set_ylim(bottom=0)
    ax[2].plot(r["t"], r["rpm"], "C5-", lw=2, label="shaft rpm")
    a2 = ax[2].twinx(); a2.plot(r["t"], r["Tmid"], "C6--", lw=2, label="air between stages, C")
    h1, l1 = ax[2].get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels()
    ax[2].legend(h1 + h2, l1 + l2, fontsize=9); ax[2].grid(alpha=0.3)
    ax[2].set(title="Motor speed and interstage temperature", xlabel="time (s)", ylabel="rpm", xlim=(0, 30))
    a2.set_ylabel("C")
    fig.tight_layout()
    fig.savefig(os.path.join(here, "compound_vane.png"), dpi=120)


if __name__ == "__main__":
    main()
