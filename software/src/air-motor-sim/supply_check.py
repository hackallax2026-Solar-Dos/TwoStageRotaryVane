#!/usr/bin/env python3
"""
How much do two supply-model issues in real_supply.py move the results?

1. Curve fit. real_supply pins its decay curve to the static 121 psig reading at t = 0,
   so it sits 2 to 9 psi above every reading taken while air was flowing. A least-squares
   fit of the same form to the flowing readings (4.5 to 30.5 s) is
   P = 123.9 psia * (1 + 0.00279 t)^-6   (109 psig at 0 s, rms 0.6 psi).
2. Imposed decay. real_supply makes the tank follow the hose-only test's decay even with
   an engine attached, although the engine passes less air (about 9 -> 5 g/s vs 13 -> 7),
   so the real tank would drain more slowly and stay at higher pressure.

Modes (hose friction K is refitted to each decay curve, as real_supply does):
  current   : real_supply as committed (pinned fit, imposed decay)
  refit     : least-squares fit, imposed decay
  tank      : least-squares fit for the hose K; tank pressure from a mass balance on a
              15 gal tank (polytropic n = 1.2, same as real_supply) starting at 109 psig,
              drained by the engine's own flow
  tank121   : as tank, but starting at the static 121 psig (the expected event-day start)
NOTE: written against real_supply.py at commit 2fda11f. real_supply.py now uses the tank
balance from 121 psig by default, so rerunning this no longer reproduces the "current"
column; results/supply_check.txt holds the original output.
The tank mode is first checked with the hose open to air: it should reproduce the readings.
Run from this folder: python supply_check.py
"""
import math, os
from multiprocessing import Pool
import numpy as np
import real_supply as rs
import vane_motor as vm
from supply import PSI

PA = rs.PA
READINGS = [(4.5, 101), (8.5, 92), (12.5, 86), (16.5, 80), (22.5, 72), (30.5, 61)]
REFIT = (123.9, 0.00279)


def use_curve(P0_psia, k):
    rs.p_supply = lambda t: P0_psia * PSI * (1 + k * t) ** -6
    rs.t_supply = lambda t: rs.T0 * (rs.p_supply(t) / rs.p_supply(0)) ** ((rs.N_POLY - 1) / rs.N_POLY)
    rs.K_HOSE, rs.X_STAR = rs.fit_K()


def simulate_tank(demand, tip_r, G, RL, P0_psig=None):
    """rs.simulate with the tank pressure from a mass balance instead of a fixed curve"""
    n_steps = int(round(rs.DUR / rs.DT))
    P0 = rs.p_supply(0) if P0_psig is None else P0_psig * PSI + PA
    T0 = rs.T0
    m0 = P0 * rs.V_TANK / (rs.R * T0); m_t = m0
    P = np.zeros(n_steps); pt_rec = np.zeros(n_steps); m_rec = np.zeros(n_steps)
    w = 3000 * math.pi / 30
    Imax = rg = tip = 0.0
    for i in range(n_steps):
        ps = P0 * (m_t / m0) ** rs.N_POLY
        T = T0 * (ps / P0) ** ((rs.N_POLY - 1) / rs.N_POLY)
        m = 0.0
        for _ in range(6 if i == 0 else 3):
            lo, hi = PA, ps
            for _ in range(22):
                pe = 0.5 * (lo + hi)
                if rs.hose(ps, T, pe) > demand(pe, T, w)[0]:
                    lo = pe
                else:
                    hi = pe
            pe = 0.5 * (lo + hi)
            m, Weta, _ = demand(pe, T, w)
            wg = rs.gen(Weta, G, RL)
            w = 0.5 * w + 0.5 * max(wg * G, 1.0)
        wg = w / G
        I = vm.KT * wg / (RL + vm.RW)
        P[i] = I * I * RL
        Imax = max(Imax, I); rg = max(rg, wg * 30 / math.pi)
        if tip_r:
            tip = max(tip, w * tip_r)
        pt_rec[i] = (ps - PA) / PSI; m_rec[i] = m
        m_t -= m * rs.DT
    roll = np.convolve(P, np.ones(int(round(1 / rs.DT))) / round(1 / rs.DT), "valid")
    return dict(avg=P.mean(), peak=roll.max(), Imax=Imax, rg=rg, tip=tip,
                ok=Imax <= vm.IMAX and rg <= vm.RPM_MAX and tip <= 50, pt=pt_rec, m=m_rec)


def hose_only_tank():
    """tank mass balance with the hose open to air; compare with the gauge readings"""
    open_end = lambda pe, T, w: (0.0, 0.0, {})   # unused; hose flow computed directly below
    P0 = rs.p_supply(0); m0 = P0 * rs.V_TANK / (rs.R * rs.T0); m_t = m0; out = []
    for i in range(int(31 / 0.05)):
        t = i * 0.05
        ps = P0 * (m_t / m0) ** rs.N_POLY; T = rs.T0 * (ps / P0) ** ((rs.N_POLY - 1) / rs.N_POLY)
        out.append((t, (ps - PA) / PSI))
        m_t -= rs.hose(ps, T, PA) * 0.05
    return out


DESIGNS = {
    "piston 150cc 40% 1:1 20R": ("piston", "single", 0.4, 1.0, 20, 1.0),
    "piston 150cc 40% 1:1 16R": ("piston", "single", 0.4, 1.0, 16, 1.0),
    "compound x1.0 off .15 gap .03 4:1 16R": ("compound", 1.0, 0.15, 2, 4.0, 16),
    "compound x0.75 off .15 gap .03 5:1 20R": ("compound", 0.75, 0.15, 2, 5.0, 20),
}


def job(a):
    mode, name = a
    if mode != "current":
        use_curve(*REFIT)
    spec = DESIGNS[name]
    if spec[0] == "piston":
        d, tr, _ = rs.make_piston(spec[1], spec[2], spec[5]); G, RL = spec[3], spec[4]
    else:
        d, tr, _ = rs.make_compound(*spec[1:4]); G, RL = spec[4], spec[5]
    if mode == "tank":
        r = simulate_tank(d, tr, G, RL)
    elif mode == "tank121":
        r = simulate_tank(d, tr, G, RL, P0_psig=121.0)
    else:
        r = rs.simulate(d, tr, G, RL, record=True)
    if not mode.startswith("tank"):
        r["pt"] = r["rec"]["ps"]; r["m"] = r["rec"]["m"]
    return mode, name, r["avg"], r["peak"], r["ok"], r["pt"][0], r["pt"][60], r["pt"][-1], r["m"][0], r["m"][-1]


def main():
    use_curve(*REFIT)
    print(f"Refit hose K = {rs.K_HOSE:.1f}. Tank-mode check, hose open to air (model vs gauge):")
    sim = hose_only_tank()
    for t, p in READINGS:
        pm = min(sim, key=lambda s: abs(s[0] - t))[1]
        print(f"  t {t:4.1f} s: model {pm:5.1f} psig, reading {p} psig, diff {pm - p:+.1f}")
    with Pool(min(12, os.cpu_count() or 4)) as pool:
        res = pool.map(job, [(m, n) for n in DESIGNS for m in ("current", "refit", "tank", "tank121")])
    print(f"\n{'design':40s} {'mode':8s} | {'avg W':>5} {'peak W':>6} ok | tank psig 0/15/30 s | flow g/s")
    for mode, name, avg, peak, ok, p0, p15, p30, m0, m30 in res:
        print(f"{name:40s} {mode:8s} | {avg:5.0f} {peak:6.0f} {'y' if ok else 'n'}  | {p0:5.0f} {p15:5.0f} {p30:5.0f}      | {m0*1e3:4.1f} -> {m30*1e3:4.1f}")


if __name__ == "__main__":
    main()
