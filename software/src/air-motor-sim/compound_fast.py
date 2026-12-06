#!/usr/bin/env python3
"""
Fast compound vane sweep on the MEASURED supply (same physics as real_supply.py + compound_ported.py).

What changed vs real_supply.py's compound jobs (about 12.5 s per design, ~11 min for 216 on 4 cores):
  * One solve per time step instead of three nested ones. The old code bisected on hose-outlet
    pressure, then on air flow inside compound_ported.chain, then on each port pressure.
    Here the unknown is the air flow m: from m every pressure follows directly
      hose outlet  Pe  : inverse of the hose law (lookup table)
      HP cell inlet ph : inverse of the HP inlet-port orifice (lookup table)
      LP inlet     p2  : LP cells + LP leak must pass m (short bisection)
      HP exhaust   p1  : inverse of the transfer-hole orifice (lookup table)
    and one bisection on m makes the HP stage pass exactly m (HP flow falls as m rises,
    so the root is unique).
  * Every design in the grid is solved at once as numpy arrays, so the Python loop runs
    once for the whole sweep, not once per design.
  * Supply trace, temperature and hose fit are computed once (hose fit cached in real_supply).
  * Regulator axis is gone (regulator is fixed open, per Advait).
Speed: shaft speed is relaxed with the same fixed-point as real_supply.simulate
(6 passes on the first step, 3 after), so results match it to within a few watts.

Usage:  python3 compound_fast.py            -> pruned sweep (72 designs, ~1 s), prints best, saves compound_fast.png
        python3 compound_fast.py --full     -> full 1,250-design grid (~20 s)
        python3 compound_fast.py --check    -> also runs the old solver on the best design and compares
Edit GRID / GRID_FULL below to change the sweep. Add gap values to GAPS to see leak sensitivity.
"""
import math, os, sys, time, itertools
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import vane_motor as vm
import compound_ported as cp
from supply import (R, K, PSI, PA, CP, T0, DT, DUR, PSI_C, TANK_P0, Tank, hose_only, hose_out, hose_max,
                    down_ratio, up_ratio, orifice_v as orifice)

# Vane retention (same rule as offset_leak_sweep.py, GUESSES): at full extension 40% of the
# vane stays in its slot, and the slot stops 6 mm from the centre (8 mm shaft + 2 mm wall).
RETAIN, HUB = 0.40, 6.0e-3


def buildable(size, ecc):
    """worst-case slot-depth margin (mm) over HP and LP; >= 0 means the vanes can be held"""
    worst = 1e9
    for Rh0 in (0.020, 0.028):
        Rh = Rh0 * size ** (1 / 3); e = ecc * Rh; r = Rh - e
        worst = min(worst, (r - HUB) - 2 * e / (1 - RETAIN))
    return worst * 1e3

# Pruned grid (what moves the result, from the full 1,250-design sweep and offset_leak_sweep.py):
#   ports on both faces always beat one face (+5-15%)            -> faces = 2 only
#   only offset 0.15 can hold its vanes (buildable() below); 0.30 kept as the unbuildable
#   reference (power rises with offset, flat above 0.30)         -> ecc 0.15, 0.30
#   size x0.75-x1.5 within ~3%; x0.25/0.5 and x2 are worse       -> size 0.75, 1.0, 1.5
#   gear 4-5:1 best; 2:1 and 6:1 lose 2-10%                      -> G 3, 4, 5
#   load flat 12-20 ohm (+-2%), 30 ohm worse                      -> RL 12, 16, 20
#   leak gap is the one guess that changes the ranking           -> 0.03, 0.015, 0.0075 mm
GRID = dict(size=(0.75, 1.0, 1.5), ecc=(0.15, 0.30), faces=(2,), G=(3.0, 4.0, 5.0), RL=(12, 16, 20))
GRID_FULL = dict(size=(0.25, 0.5, 0.75, 1.0, 1.25), ecc=(0.15, 0.2, 0.25, 0.3, 0.35), faces=(1, 2),
                 G=(2.0, 3.0, 4.0, 5.0, 6.0), RL=(12, 16, 20, 24, 30))
GAPS = (0.03e-3, 0.015e-3, 0.0075e-3)   # vane tip/side gap; 0.03 mm is the baseline guess


# ---------- design table ----------
def build(grid, gaps):
    rows = list(itertools.product(grid["size"], grid["ecc"], grid["faces"], grid["G"], grid["RL"], gaps))
    geo = {}
    cols = {k: [] for k in ("AH", "BH", "MIH", "MCH", "AL", "BL", "MIL", "MCL", "LKH", "LKL", "AIN", "AX", "TIP", "HPcc", "LPcc")}
    for s, e, f, G, RL, gap in rows:
        key = (s, e)
        if key not in geo:
            gh = cp.geometry(0.020 * s ** (1 / 3), e, cp.DISP_HP * s)
            gl = cp.geometry(0.028 * s ** (1 / 3), e, cp.DISP_LP * s)
            geo[key] = (gh, gl, vm.coeffs(gh, 0.7), vm.coeffs(gl, 0.5), gh["kidney"](30, 90), gl["kidney"](30, 67.5))
        gh, gl, ch, cl, kh, kl = geo[key]
        for k, v in zip(("AH", "BH", "MIH", "MCH"), ch[:4]): cols[k].append(v)
        for k, v in zip(("AL", "BL", "MIL", "MCL"), cl[:4]): cols[k].append(v)
        cols["LKH"].append(gh["a_leak"] * gap / vm.GAP); cols["LKL"].append(gl["a_leak"] * gap / vm.GAP)
        cols["AIN"].append(f * kh); cols["AX"].append(f * kl); cols["TIP"].append(gl["tip_r"])
        cols["HPcc"].append(gh["disp"] * 1e6); cols["LPcc"].append(gl["disp"] * 1e6)
    d = {k: np.array(v) for k, v in cols.items()}
    arr = np.array(rows)
    d.update(size=arr[:, 0], ecc=arr[:, 1], faces=arr[:, 2], G=arr[:, 3], RL=arr[:, 4], gap=arr[:, 5])
    d["geta"] = np.array([vm.gear_eta(g) for g in d["G"]])
    return d


def lp_back(D, m, Tm):
    """LP exhaust back pressure. Atmospheric unless the design table has an LP exhaust port
    area "AEX" (port_vane_sweep.py); then the pressure that pushes m through it to atmosphere
    (gas taken at the interstage temperature, which overstates the drop a little)."""
    if "AEX" not in D:
        return PA
    return PA / up_ratio(m * np.sqrt(R * Tm) / (cp.CDP * D["AEX"] * PA))


def lp_inlet(D, m, Tm, wr, pb=PA, iters=4):
    """LP inlet pressure where LP cells + LP leak pass m against back pressure pb. Start from
    the closed-form answer with the leak choked (true above ~13 psig), then Newton steps."""
    kc = D["MIL"] * wr / (R * Tm); k0 = pb * D["MCL"] * wr / (R * Tm)
    kl = 0.8 * D["LKL"] * PSI_C / np.sqrt(R * Tm)
    p = np.maximum((m + k0) / (kc + kl), pb * 1.0001)
    f = lambda p: np.maximum(0.0, kc * p - k0) + orifice(p, Tm, pb, D["LKL"], 0.8) - m
    for _ in range(iters):
        fp = f(p); d = (f(p + 10.0) - fp) / 10.0
        p = np.maximum(p - fp / np.maximum(d, 1e-12), pb * 1.0001)
    return p


def solve_flow(D, ps, T, Tm, w, n_m=26):
    """For every design: air flow m and stage pressures at shaft speed w (vectors)."""
    n = len(w)
    wr = w / (2 * math.pi)
    lo = np.zeros(n)
    hi = np.broadcast_to(hose_max(ps, T) * 0.999999, (n,)).copy()
    sRT, sRTm = np.sqrt(R * T), np.sqrt(R * Tm)
    for _ in range(n_m):
        m = 0.5 * (lo + hi)
        Pe = hose_out(ps, T, m)
        tgt = m * sRT / (cp.CDP * D["AIN"] * Pe)
        ph = np.where(tgt < PSI_C, down_ratio(tgt) * Pe, np.nan)
        pb = lp_back(D, m, Tm)
        p2 = lp_inlet(D, m, Tm, wr, pb)
        fmax = np.maximum(0.0, (ph * D["MIL"] - pb * D["MCL"]) / (R * Tm)) * wr + orifice(ph, Tm, pb, D["LKL"], 0.8)
        p1 = p2 / up_ratio(m * sRTm / (cp.CDP * D["AX"] * p2))
        bad = np.isnan(ph) | (fmax < m) | (p1 >= ph)
        mr_h = np.maximum(0.0, (ph * D["MIH"] - p1 * D["MCH"]) / (R * T))
        m_hp = mr_h * wr + orifice(ph, T, p1, D["LKH"], 0.8)
        up = ~bad & (m_hp > m)
        lo = np.where(up, m, lo); hi = np.where(up, hi, m)
    m = lo  # last feasible flow
    Pe = hose_out(ps, T, m)
    ph = down_ratio(m * sRT / (cp.CDP * D["AIN"] * Pe)) * Pe
    pb = lp_back(D, m, Tm)
    p2 = lp_inlet(D, m, Tm, wr, pb)
    p1 = np.minimum(p2 / up_ratio(m * sRTm / (cp.CDP * D["AX"] * p2)), ph)
    mr_h = np.maximum(0.0, (ph * D["MIH"] - p1 * D["MCH"]) / (R * T))
    Wh = np.maximum(0.0, D["AH"] * ph - D["BH"] * p1)
    Wl = np.maximum(0.0, D["AL"] * p2 - D["BL"] * pb)
    Tm_new = np.maximum(60.0, T - Wh / np.maximum(mr_h, 1e-12) / CP)
    return m, Pe, ph, p1, p2, Wh + Wl, Tm_new


def simulate(D, record=False):
    n = len(D["G"]); steps = int(round(DUR / DT))
    w = np.full(n, 3000 * math.pi / 30)
    Tm = np.full(n, T0 - 50)
    P = np.zeros((steps, n)); Imax = np.zeros(n); rg = np.zeros(n); tip = np.zeros(n)
    rec = {k: np.zeros((steps, n)) for k in ("ps", "pe", "ph", "p2", "rpm", "m", "Tm", "T")} if record else None
    eta = D.get("eta", vm.ETA_MECH)   # per-design friction (port_vane_sweep.py) or the 0.70 default
    tank = Tank(TANK_P0, n)          # one 15 gal tank per design, drained by that design's flow
    for i in range(steps):
        ps, T = tank.state()
        for _ in range(6 if i == 0 else 3):
            m, Pe, ph, p1, p2, W, Tm = solve_flow(D, ps, T, Tm, w)
            tq = eta * W * D["geta"] / (2 * math.pi) * D["G"]
            wg = np.maximum(0.0, (tq - vm.TDRAG) * (D["RL"] + vm.RW) / vm.KT ** 2)
            w = 0.5 * w + 0.5 * np.maximum(wg * D["G"], 1.0)
        wg = w / D["G"]
        I = vm.KT * wg / (D["RL"] + vm.RW)
        P[i] = I * I * D["RL"]
        Imax = np.maximum(Imax, I); rg = np.maximum(rg, wg * 30 / math.pi); tip = np.maximum(tip, w * D["TIP"])
        if record:
            for k, v in (("ps", (ps - PA) / PSI), ("pe", (Pe - PA) / PSI), ("ph", (ph - PA) / PSI), ("p2", (p2 - PA) / PSI),
                         ("rpm", w * 30 / math.pi), ("m", m), ("Tm", Tm - 273.15), ("T", T)):
                rec[k][i] = v
        tank.drain(m, DT)
    win = int(round(1 / DT))
    roll = np.array([np.convolve(P[:, j], np.ones(win) / win, "valid").max() for j in range(n)])
    out = dict(avg=P.mean(0), E=P.sum(0) * DT, peak=roll, Imax=Imax, rg=rg, tip=tip,
               ok=(Imax <= vm.IMAX) & (rg <= vm.RPM_MAX) & (tip <= 50))
    if record:
        out["rec"] = rec; out["P"] = P
    return out


def info(D, j):
    """same info dict as real_supply.make_compound, for its report"""
    s, e = D["size"][j], D["ecc"][j]
    gh = cp.geometry(0.020 * s ** (1 / 3), e, cp.DISP_HP * s); gl = cp.geometry(0.028 * s ** (1 / 3), e, cp.DISP_LP * s)
    return dict(HP_cc=D["HPcc"][j], LP_cc=D["LPcc"][j], a_in=D["AIN"][j], a_x=D["AX"][j],
                HP=(gh["Rh"] * 2e3, gh["L"] * 1e3, gh["e"] * 1e3), LP=(gl["Rh"] * 2e3, gl["L"] * 1e3, gl["e"] * 1e3))


def one(D, j):
    return {k: (v[j:j + 1] if isinstance(v, np.ndarray) else v) for k, v in D.items()}


def desc(D, j):
    return (f"x{D['size'][j]:.2f} ({D['HPcc'][j]:.0f}/{D['LPcc'][j]:.0f} cc) off {D['ecc'][j]:.2f} "
            f"{int(D['faces'][j])}-face G {D['G'][j]:.0f} RL {D['RL'][j]:.0f} gap {D['gap'][j]*1e3:.3f} mm")


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    t0 = time.time()
    D = build(GRID_FULL if "--full" in sys.argv else GRID, GAPS)
    r = simulate(D)
    dt = time.time() - t0
    n = len(D["G"]); ok = np.where(r["ok"])[0]
    D["margin"] = np.array([buildable(s, e) for s, e in zip(D["size"], D["ecc"])])
    print(f"{n} compound designs in {dt:.1f} s ({dt/n*1e3:.0f} ms each), {len(ok)} within generator/tip limits")
    print("Supply: 15 gal tank from 121 psig drained by each design's own flow, 25 ft 1/4\" hose (supply.py)")
    line = lambda j: (f"{desc(D, j)} -> {r['E'][j]/1e3:4.1f} kJ, avg {r['avg'][j]:4.0f} W, peak {r['peak'][j]:4.0f} W, "
                      f"gen {r['rg'][j]:.0f} rpm, {r['Imax'][j]:.1f} A, vane margin {D['margin'][j]:+.1f} mm")
    best_b = {}
    for gap in GAPS:
        sel = ok[D["gap"][ok] == gap]
        print(f"\nLeak gap {gap*1e3:.4f} mm")
        j = sel[np.argmax(r["avg"][sel])]; print("  best overall  : " + line(j))
        b = sel[D["margin"][sel] >= 0]
        if len(b):
            j = b[np.argmax(r["avg"][b])]; best_b[gap] = j; print("  best buildable: " + line(j))
        for s_ in sorted(set(D["size"])):
            c = b[D["size"][b] == s_]
            if len(c):
                j = c[np.argmax(r["avg"][c])]; print(f"    size x{s_:.2f} buildable: avg {r['avg'][j]:4.0f} W, peak {r['peak'][j]:4.0f} W (G {D['G'][j]:.0f}, {D['RL'][j]:.0f} ohm)")

    best = best_b.get(GAPS[0], ok[np.argmax(r["avg"][ok])])
    rr = simulate(one(D, best), record=True); rc = rr["rec"]; t = np.arange(rc["pe"].shape[0]) * DT
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    ax[0].plot(t, rc["ps"][:, 0], "k-", lw=2, label="tank")
    ax[0].plot(t, rc["pe"][:, 0], "C0--", label="hose outlet"); ax[0].plot(t, rc["ph"][:, 0], "C1-", label="HP cells")
    ax[0].plot(t, rc["p2"][:, 0], "C2-", label="LP inlet")
    ax[0].set(title="Pressures", xlabel="s", ylabel="psig"); ax[0].legend()
    ax[1].plot(t, rr["P"][:, 0], "C3", lw=2); ax[1].set(title=f"Load power: avg {rr['avg'][0]:.0f} W, peak {rr['peak'][0]:.0f} W", xlabel="s", ylabel="W")
    ax[2].plot(t, rc["rpm"][:, 0], "C4"); ax[2].set(title="Rotor rpm", xlabel="s", ylabel="rpm")
    for a in ax: a.grid(alpha=0.3); a.set_ylim(bottom=0)
    fig.suptitle("Best buildable compound vane, 15 gal tank from 121 psig + 25 ft hose: " + desc(D, best)); fig.tight_layout()
    os.makedirs(os.path.join(here, "results"), exist_ok=True)
    fig.savefig(os.path.join(here, "results", "compound_fast.png"), dpi=110)

    if "--check" in sys.argv:
        import real_supply as rs
        for j in sorted({best, ok[np.argmax(r["avg"][ok])]}):
            args = ("compound", D["size"][j], D["ecc"][j], int(D["faces"][j]), D["G"][j], D["RL"][j])
            vm.GAP = D["gap"][j]
            t1 = time.time(); old = rs.job(args); t_old = time.time() - t1
            print(f"\nCheck vs old solver, {desc(D, j)}: new avg {r['avg'][j]:.1f} W / peak {r['peak'][j]:.1f} W, "
                  f"old avg {old['avg']:.1f} W / peak {old['peak']:.1f} W (old took {t_old:.1f} s for this one design)")
        vm.GAP = 0.03e-3


if __name__ == "__main__":
    main()
