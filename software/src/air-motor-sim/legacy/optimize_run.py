#!/usr/bin/env python3
"""
Hackallax run optimizer: which regulated pressure and air flow give the best
30 s AVERAGE power and the best 1 s PEAK power from one charged 15 gal tank.

Flow path modelled
    tank --(supply restriction: 1/4" hose + 1/4" industrial quick-disconnects)-->
    regulator --(set pressure P_reg)--> engine --> atmosphere

The engine is represented by an equivalent orifice: its diameter sets how much
air it swallows at a given pressure (bigger engine / faster speed = bigger orifice).
For a positive-displacement engine at roughly constant speed this is a fair stand-in.

Energy, per kg of air delivered at regulator pressure P (abs), ambient Pa, T ambient:
  * isothermal ideal : R T ln(P/Pa)        upper bound, perfect expansion
  * full admission   : R T (1 - Pa/P)      a simple piston/vane engine that admits
                                           air at P for the whole stroke and exhausts
                                           without expanding it (typical hackathon engine)
Electrical power in the load resistor = full-admission power x ETA_ENGINE x ETA_GEN.

GUESSES (all options below):
  charge pressure 200 psig (tank rated 225; compressor cut-out is usually a bit below max)
  supply restriction = 0.20" equivalent orifice, Cd 0.7  (1/4" M-style QD bore guess)
  tank polytropic n = 1.2 (30 s blowdown of a steel tank: between isothermal and adiabatic)
  ETA_ENGINE = 0.50 of full-admission work (friction, leakage, valve losses)
  ETA_GEN    = 0.80 generator-to-resistor (winding loss is not scored)
"""
import argparse
import math
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

R, K = 287.05, 1.4
PSI, IN, GAL = 6894.757, 0.0254, 3.785411784e-3
RHO_STD = 101325 / (R * 288.706)
CRIT = (2 / (K + 1)) ** (K / (K - 1))


def orifice(p_up, t_up, p_dn, area, cd):
    if p_up <= p_dn:
        return 0.0
    r = p_dn / p_up
    if r <= CRIT:
        return cd * area * p_up * math.sqrt(K / (R * t_up)) * (2 / (K + 1)) ** ((K + 1) / (2 * (K - 1)))
    return cd * area * p_up * math.sqrt(2 * K / ((K - 1) * R * t_up) * (r ** (2 / K) - r ** ((K + 1) / K)))


def run(p_reg_psig, d_eng_in, c, record=False):
    """Simulate one run. Returns dict with avg/peak powers (W) and optional traces."""
    Pa = c.patm
    P0 = c.p0 * PSI + Pa
    Pset = p_reg_psig * PSI + Pa
    m0 = P0 * c.V / (R * c.T0)
    a_sup = math.pi / 4 * (c.supply_in * IN) ** 2
    a_eng = math.pi / 4 * (d_eng_in * IN) ** 2
    dt = c.dt
    n_steps = int(round(c.duration / dt))
    m = m0
    p_iso = np.zeros(n_steps)
    p_fa = np.zeros(n_steps)
    tr = {k: np.zeros(n_steps) for k in ("p_tank", "p_out", "scfm")} if record else None
    for i in range(n_steps):
        f = m / m0
        pt = P0 * f ** c.n
        tt = c.T0 * f ** (c.n - 1)
        # regulator can hold set point only if the supply line can feed the engine flow at P_in = P_set
        want = orifice(Pset, tt, Pa, a_eng, c.cd)
        if pt > Pset and orifice(pt, tt, Pset, a_sup, c.cd) >= want:
            pout, md = Pset, want
        else:  # starved: regulator wide open, find P where supply flow = engine flow
            lo, hi = Pa, min(pt, Pset)
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if orifice(pt, tt, mid, a_sup, c.cd) > orifice(mid, tt, Pa, a_eng, c.cd):
                    lo = mid
                else:
                    hi = mid
            pout = 0.5 * (lo + hi)
            md = orifice(pout, tt, Pa, a_eng, c.cd)
        md = min(md, m / dt)
        if pout > Pa:
            p_iso[i] = md * R * c.T0 * math.log(pout / Pa)
            p_fa[i] = md * R * c.T0 * (1 - Pa / pout)
        if record:
            tr["p_tank"][i] = (pt - Pa) / PSI
            tr["p_out"][i] = (pout - Pa) / PSI
            tr["scfm"][i] = md / RHO_STD * 60 / 0.0283168
        m -= md * dt
    w = int(round(1.0 / dt))
    elec = p_fa * c.eta_engine * c.eta_gen
    win = np.convolve(elec, np.ones(w) / w, mode="valid")
    res = dict(preg=p_reg_psig, d=d_eng_in,
               avg_iso=p_iso.mean(), avg_fa=p_fa.mean(),
               avg_el=elec.mean(), peak_el=win.max(),
               peak_iso=np.convolve(p_iso, np.ones(w) / w, mode="valid").max(),
               used=1 - m / m0, end_psig=(P0 * (m / m0) ** c.n - Pa) / PSI)
    if record:
        tr["t"] = np.arange(n_steps) * dt
        tr["elec"] = elec
        res["trace"] = tr
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--p0", type=float, default=200, help="charge pressure, psig (GUESS)")
    ap.add_argument("--volume-gal", type=float, default=15)
    ap.add_argument("--temp-f", type=float, default=70)
    ap.add_argument("--supply-in", type=float, default=0.20, help="hose+QD equivalent orifice, in (GUESS)")
    ap.add_argument("--cd", type=float, default=0.7)
    ap.add_argument("--n", type=float, default=1.2, help="tank polytropic exponent (GUESS)")
    ap.add_argument("--eta-engine", type=float, default=0.5, help="engine shaft / full-admission work (GUESS)")
    ap.add_argument("--eta-gen", type=float, default=0.8, help="resistor power / shaft power (GUESS)")
    ap.add_argument("--duration", type=float, default=30)
    ap.add_argument("--dt", type=float, default=0.01)
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    c = ap.parse_args()
    c.V = c.volume_gal * GAL
    c.T0 = (c.temp_f - 32) * 5 / 9 + 273.15
    c.patm = 14.696 * PSI

    pregs = np.arange(20, c.p0 + 1, 5)
    ds = np.round(np.arange(0.04, 0.401, 0.01), 3)
    grid = [[run(p, d, c) for d in ds] for p in pregs]
    flat = [r for row in grid for r in row]

    best_avg = max(flat, key=lambda r: r["avg_el"])
    best_avg_iso = max(flat, key=lambda r: r["avg_iso"])
    best_peak = max(flat, key=lambda r: r["peak_el"])

    print(f"Tank {c.volume_gal:g} gal @ {c.p0:g} psig, supply orifice {c.supply_in}\" , n={c.n}, "
          f"eta_engine={c.eta_engine}, eta_gen={c.eta_gen}\n")

    def show(tag, r):
        tr = run(r["preg"], r["d"], c, record=True)["trace"]
        held = (tr["p_out"] >= r["preg"] - 0.5).sum() * c.dt
        scfm = tr["scfm"][0]
        print(f"{tag:<34} reg {r['preg']:5.0f} psig | engine orifice {r['d']:.2f}\" | "
              f"{scfm:5.1f} SCFM | held {held:4.1f} s | air used {r['used']*100:4.0f}% | "
              f"avg {r['avg_el']:6.0f} W | peak {r['peak_el']:6.0f} W | ideal-iso avg {r['avg_iso']:6.0f} W")

    show("Best 30 s average (electrical)", best_avg)
    show("Best 30 s average (isothermal ideal)", best_avg_iso)
    show("Best 1 s peak (electrical)", best_peak)

    # Pareto frontier: best average achievable for each peak level
    pts = sorted(flat, key=lambda r: -r["peak_el"])
    front, best = [], -1
    for r in pts:
        if r["avg_el"] > best:
            front.append(r)
            best = r["avg_el"]
    print("\nTradeoff (Pareto frontier, electrical W):")
    print(f"{'peak':>7} {'avg':>7} {'reg psig':>9} {'engine in':>10} {'SCFM@start':>11}")
    csv = ["peak_W,avg_W,reg_psig,engine_orifice_in,scfm_start"]
    for r in front[:: max(1, len(front) // 12)] + [front[-1]]:
        s = run(r["preg"], r["d"], c, record=True)["trace"]["scfm"][0]
        print(f"{r['peak_el']:7.0f} {r['avg_el']:7.0f} {r['preg']:9.0f} {r['d']:10.2f} {s:11.1f}")
    for r in front:
        csv.append(f"{r['peak_el']:.1f},{r['avg_el']:.1f},{r['preg']},{r['d']},")
    with open(os.path.join(c.out, "optimize_frontier.csv"), "w") as f:
        f.write("\n".join(csv) + "\n")

    # ---- plots ------------------------------------------------------------
    fig, axs = plt.subplots(2, 2, figsize=(14, 9))
    A = np.array([[r["avg_el"] for r in row] for row in grid])
    Pk = np.array([[r["peak_el"] for r in row] for row in grid])
    ax = axs[0, 0]
    im = ax.contourf(ds, pregs, A, levels=20, cmap="viridis")
    fig.colorbar(im, ax=ax, label="W")
    ax.plot(best_avg["d"], best_avg["preg"], "r*", ms=14, label="best average")
    ax.plot(best_peak["d"], best_peak["preg"], "w^", ms=10, mec="k", label="best peak")
    ax.set(title="30 s average electrical power", xlabel="engine equivalent orifice (in)",
           ylabel="regulator set (psig)")
    ax.legend(loc="upper right")
    ax = axs[0, 1]
    im = ax.contourf(ds, pregs, Pk, levels=20, cmap="magma")
    fig.colorbar(im, ax=ax, label="W")
    ax.plot(best_avg["d"], best_avg["preg"], "r*", ms=14)
    ax.plot(best_peak["d"], best_peak["preg"], "w^", ms=10, mec="k")
    ax.set(title="Best 1 s peak electrical power", xlabel="engine equivalent orifice (in)",
           ylabel="regulator set (psig)")

    ax = axs[1, 0]
    ax.plot([r["peak_el"] for r in front], [r["avg_el"] for r in front], "o-", color="C0")
    ax.set(title="Tradeoff: best average you can keep for a given peak", xlabel="1 s peak (W)",
           ylabel="30 s average (W)")
    ax.grid(alpha=0.3)

    ax = axs[1, 1]
    for r, col, ls, lab in ((best_avg, "C0", "-", "best average"), (best_peak, "C3", "--", "best peak")):
        tr = run(r["preg"], r["d"], c, record=True)["trace"]
        ax.plot(tr["t"], tr["elec"], color=col, ls=ls, lw=2,
                label=f"{lab}: reg {r['preg']:.0f} psig, {r['d']:.2f}\"")
    ax.set(title="Electrical power vs time", xlabel="time (s)", ylabel="W", xlim=(0, c.duration))
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.suptitle(f"15 gal tank @ {c.p0:g} psig, 30 s run (guesses: supply {c.supply_in}\" orifice, "
                 f"engine eff {c.eta_engine}, gen eff {c.eta_gen}, n {c.n})")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    png = os.path.join(c.out, "optimize_run.png")
    fig.savefig(png, dpi=120)
    print(f"\nPlot: {png}")


if __name__ == "__main__":
    main()
