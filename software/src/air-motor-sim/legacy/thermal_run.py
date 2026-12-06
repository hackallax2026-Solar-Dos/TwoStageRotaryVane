#!/usr/bin/env python3
"""
Temperature effects on the Hackallax run (15 gal tank, hose + QD, engine sized ~80 SCFM).

Tank: full energy balance on the air instead of a fixed polytropic exponent
    dm/dt     = -mdot
    d(m cv T) = -mdot cp T dt + hA (T_wall - T) dt
  The steel wall (~25-30 kg, ~12 kJ/K) has ~10x the heat capacity of the air, so it is
  held at ambient. hA is a GUESS for natural convection inside a stirred-up tank.
Hose, QD and regulator: throttling, isenthalpic for an ideal gas, so air reaches the
  engine at tank temperature (Joule-Thomson cooling of real air, ~0.25 K/bar, ignored).
Engine: full admission (air admitted at inlet pressure for the whole stroke, exhausted
  without expanding). Work per kg = R T_in (1 - Pa/P_in). Cold air is denser, so the same
  displacement takes more kg, but each kg does less work: work per stroke depends only on
  pressure x displacement. The model keeps the engine as a fixed equivalent orifice,
  where flow ~ P/sqrt(T), so the power is ~ P*sqrt(T).
  An engine that expands the air in the cylinder (early cutoff) would cool it further
  during expansion; see the cutoff lines printed at the end.

Cases compared
  A  isothermal         tank stays at ambient (what an "isothermal estimate" means)
  B  previous model     tank polytropic n=1.2, but engine work still used ambient T
  C  adiabatic tank     no heat from the wall
  D  realistic (default) adiabatic + wall heat, hA guess
"""
import argparse, math, os, types
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from optimize_run import orifice, R, K, PSI, IN, GAL, RHO_STD

CV = R / (K - 1)
CP = K * CV


def work_per_kg(P, T, Pa, cutoff=1.0):
    """Indicated work per kg of air for a piston engine that admits at P for the first
    `cutoff` fraction of the stroke, then expands adiabatically to the end of stroke and
    exhausts to Pa (no clearance volume). cutoff=1 is full admission: R T (1 - Pa/P).
    If the air over-expands below Pa late in the run, the negative loop is included."""
    c = cutoff
    return R * T * (1 + (1 - c ** (K - 1)) / (K - 1)) - R * T * Pa / (P * c)


def simulate(c, mode, d_eng, cutoff=1.0):
    Pa = c.patm
    T_amb = c.T0
    P0 = c.p0 * PSI + Pa
    V = c.V
    m = P0 * V / (R * T_amb)
    T = T_amb
    a_sup = math.pi / 4 * (c.supply_in * IN) ** 2
    a_eng = math.pi / 4 * (d_eng * IN) ** 2
    m0 = m
    n = int(round(c.duration / c.dt))
    out = {k: np.zeros(n) for k in ("t", "T", "p_tank", "p_in", "scfm", "elec")}
    for i in range(n):
        if mode == "B":
            f = m / m0
            pt = P0 * f ** 1.2
            T = T_amb * f ** 0.2
        else:
            pt = m * R * T / V
        # engine inlet pressure: supply flow = engine flow (regulator wide open)
        lo, hi = Pa, pt
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if orifice(pt, T, mid, a_sup, c.cd) > orifice(mid, T, Pa, a_eng, c.cd):
                lo = mid
            else:
                hi = mid
        pin = 0.5 * (lo + hi)
        md = min(orifice(pin, T, Pa, a_eng, c.cd), m / c.dt)
        T_work = T_amb if mode == "B" else T
        w = md * work_per_kg(pin, T_work, Pa, cutoff) if pin > Pa else 0.0
        out["t"][i] = i * c.dt
        out["T"][i] = T - 273.15
        out["p_tank"][i] = (pt - Pa) / PSI
        out["p_in"][i] = (pin - Pa) / PSI
        out["scfm"][i] = md / RHO_STD * 60 / 0.0283168
        out["elec"][i] = w * c.eta_engine * c.eta_gen
        # advance tank
        if mode == "A":
            m -= md * c.dt
            T = T_amb
        elif mode in ("C", "D"):
            Q = c.hA * (T_amb - T) if mode == "D" else 0.0
            U = m * CV * T - md * CP * T * c.dt + Q * c.dt
            m -= md * c.dt
            T = U / (m * CV)
        else:
            m -= md * c.dt
    win = int(round(1 / c.dt))
    out["avg"] = out["elec"].mean()
    out["peak"] = np.convolve(out["elec"], np.ones(win) / win, "valid").max()
    out["used"] = 1 - m / m0
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--p0", type=float, default=200)
    ap.add_argument("--volume-gal", type=float, default=15)
    ap.add_argument("--temp-f", type=float, default=70)
    ap.add_argument("--supply-in", type=float, default=0.20)
    ap.add_argument("--engine-in", type=float, default=0.23, help="engine equivalent orifice (0.23 = ~80 SCFM)")
    ap.add_argument("--cd", type=float, default=0.7)
    ap.add_argument("--hA", type=float, default=15.0, help="wall heat transfer, W/K (GUESS: h~15 W/m2K x 0.9 m2)")
    ap.add_argument("--eta-engine", type=float, default=0.5)
    ap.add_argument("--eta-gen", type=float, default=0.8)
    ap.add_argument("--duration", type=float, default=30)
    ap.add_argument("--dt", type=float, default=0.01)
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)))
    c = ap.parse_args()
    c.V = c.volume_gal * GAL
    c.T0 = (c.temp_f - 32) * 5 / 9 + 273.15
    c.patm = 14.696 * PSI

    cases = [("A", "Isothermal tank (no cooling)", "C0", "-"),
             ("B", "Previous model (n=1.2, work at ambient T)", "C7", ":"),
             ("C", "Adiabatic tank, no wall heat", "C3", "--"),
             ("D", f"Adiabatic + wall heat (hA={c.hA:g} W/K)", "C2", "-.")]
    res = {k: simulate(c, k, c.engine_in) for k, *_ in cases}

    print(f"15 gal @ {c.p0:g} psig, engine {c.engine_in}\" (~80 SCFM), supply {c.supply_in}\", "
          f"eta {c.eta_engine}x{c.eta_gen}\n")
    print(f"{'case':<46} {'avg W':>6} {'peak W':>7} {'air used':>9} {'tank end':>9} {'min T':>7}")
    for k, lab, *_ in cases:
        r = res[k]
        print(f"{lab:<46} {r['avg']:6.0f} {r['peak']:7.0f} {r['used']*100:8.0f}% "
              f"{r['p_tank'][-1]:6.0f} psig {r['T'].min():5.0f} C")

    # re-size the engine for the realistic case
    best = max(((d, simulate(c, "D", d)) for d in np.arange(0.20, 0.301, 0.01)), key=lambda x: x[1]["avg"])
    print(f"\nBest engine size with temperature effects: {best[0]:.2f}\" -> "
          f"{best[1]['scfm'][0]:.0f} SCFM at start, avg {best[1]['avg']:.0f} W, peak {best[1]['peak']:.0f} W")

    # expansion in the engine (early cutoff) for reference
    print("\nIf the engine expands the air in the cylinder (cutoff), per kg of air at 100 psig, 20 C:")
    P, Pa, T = 100 * PSI + c.patm, c.patm, 293.15
    fa = R * T * (1 - Pa / P)
    ad = CP * T * (1 - (Pa / P) ** ((K - 1) / K))
    iso = R * T * math.log(P / Pa)
    print(f"  full admission {fa/1e3:5.1f} kJ/kg | full adiabatic expansion {ad/1e3:5.1f} kJ/kg "
          f"(exhaust {T*(Pa/P)**((K-1)/K)-273.15:.0f} C) | isothermal expansion {iso/1e3:5.1f} kJ/kg")

    fig, ax = plt.subplots(2, 2, figsize=(14, 9), sharex=True)
    for k, lab, col, ls in cases:
        r = res[k]
        kw = dict(color=col, ls=ls, lw=2, label=lab)
        ax[0, 0].plot(r["t"], r["T"], **kw)
        ax[0, 1].plot(r["t"], r["p_tank"], **kw)
        ax[1, 0].plot(r["t"], r["scfm"], **kw)
        ax[1, 1].plot(r["t"], r["elec"], **kw)
    ax[0, 0].set(title="Tank air temperature", ylabel="C")
    ax[0, 1].set(title="Tank pressure", ylabel="psig")
    ax[1, 0].set(title="Flow into engine", ylabel="SCFM", xlabel="time (s)")
    ax[1, 1].set(title="Electrical power to resistor", ylabel="W", xlabel="time (s)")
    for a in ax.flat:
        a.grid(alpha=0.3); a.set_xlim(0, c.duration)
    for a in (ax[0, 1], ax[1, 0], ax[1, 1]):
        a.set_ylim(bottom=0)
    ax[0, 0].legend(fontsize=9)
    fig.suptitle(f"Temperature effects: 15 gal @ {c.p0:g} psig, engine ~80 SCFM at start")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(os.path.join(c.out, "thermal_run.png"), dpi=120)


if __name__ == "__main__":
    main()
