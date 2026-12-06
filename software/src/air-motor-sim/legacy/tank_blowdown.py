#!/usr/bin/env python3
"""
Compressed-air tank blowdown through a regulator, simulated over a fixed time window.

For every (tank pressure, regulated pressure) pair it computes, vs. time:
  * tank pressure and temperature
  * regulator output pressure  (held at the set point until the tank falls below it,
    then it follows the tank)
  * mass flow and volumetric flow (SCFM) out through the outlet orifice
  * pneumatic power and cumulative energy delivered

All runs are overlaid on one figure (each run gets its own colour AND line style),
and a table of total energy delivered per run is printed (and saved as CSV).

-------------------------------------------------------------------------------
MODEL AND ASSUMPTIONS (every one of these is a command-line option)
-------------------------------------------------------------------------------
Flow path:  tank --> regulator --> outlet orifice --> atmosphere (the "motor")

1. Hole size, "standard NPT": default is a 1/4" NPT port. The flow area is the
   bore of 1/4" Schedule 40 pipe (0.364 in ID), not the thread OD.
   Change with --npt (1/8, 1/4, 3/8, 1/2, 3/4, 1) or give --orifice-in directly.
2. The outlet orifice (the load the regulator feeds) is that same NPT bore
   unless you give --load-in (your motor's equivalent orifice diameter),
   discharge coefficient Cd = 0.70 (--cd). Real motors are usually more restrictive
   than an open 1/4" port, so treat these flows as an upper bound.
3. Orifice flow is ideal-gas compressible flow, automatically choked when
   P_atm / P_out < 0.528 (sonic) and subsonic otherwise.
4. Regulator is ideal: P_out = min(P_set, P_tank). Throttling an ideal gas is
   isenthalpic, so air reaches the orifice at tank temperature.
5. The tank expands polytropically, P*V^n style on the remaining gas:
   n = 1.4 adiabatic (default, a fast blowdown), n = 1.0 isothermal (--n).
6. DEFAULT GUESSES, change them to your hardware:
      tank volume   = 5 US gal      (--volume-gal)
      tank/air temp = 70 F          (--temp-f)
      ambient       = 14.696 psia   (--patm-psia)
   All pressures you type are GAUGE (psig).

ENERGY DEFINITION
   "Energy delivered" = the ideal ISOTHERMAL expansion work of the air that leaves
   the regulator, expanded from P_out down to atmosphere at ambient temperature:
         dE = mdot * R * T_amb * ln(P_out_abs / P_atm) * dt
   This is the most a perfect air motor could extract. The ADIABATIC (isentropic)
   figure, closer to what a real fast-running vane/piston motor gets, is also listed:
         dE = mdot * cp * T_in * (1 - (P_atm / P_out_abs)^((k-1)/k)) * dt

Usage examples
   python tank_blowdown.py                                  # defaults
   python tank_blowdown.py --tank 150 125 100 --reg 90 60   # every tank x reg combo
   python tank_blowdown.py --tank 150 120 --reg 90 60 --pair  # pairwise (150/90, 120/60)
   python tank_blowdown.py --volume-gal 10 --npt 3/8 --n 1.0 --duration 60
Requires: numpy, matplotlib
"""

import argparse
import itertools
import math
import os

import numpy as np
import matplotlib
import matplotlib.pyplot as plt

# ---- constants -------------------------------------------------------------
R = 287.05          # J/(kg K), dry air
K = 1.4             # ratio of specific heats
CP = K * R / (K - 1)
PSI = 6894.757      # Pa per psi
IN = 0.0254         # m per inch
GAL = 3.785411784e-3  # m^3 per US gallon
RHO_STD = 101325 / (R * 288.706)  # kg/m^3 at standard 14.696 psia, 60 F (for SCFM)
CRIT = (2 / (K + 1)) ** (K / (K - 1))  # 0.528 critical pressure ratio

# Schedule 40 inside diameters (in) for common NPT sizes
NPT_BORE_IN = {"1/8": 0.269, "1/4": 0.364, "3/8": 0.493,
               "1/2": 0.622, "3/4": 0.824, "1": 1.049}


def orifice_mdot(p_up, t_up, p_down, area, cd):
    """Compressible ideal-gas mass flow (kg/s) through an orifice."""
    if p_up <= p_down:
        return 0.0
    r = p_down / p_up
    if r <= CRIT:  # choked
        return cd * area * p_up * math.sqrt(K / (R * t_up)) * \
            (2 / (K + 1)) ** ((K + 1) / (2 * (K - 1)))
    return cd * area * p_up * math.sqrt(
        2 * K / ((K - 1) * R * t_up) * (r ** (2 / K) - r ** ((K + 1) / K)))


def simulate(p_tank_psig, p_reg_psig, cfg):
    V, T0, Patm = cfg.V, cfg.T0, cfg.Patm
    P0 = p_tank_psig * PSI + Patm
    Pset = p_reg_psig * PSI + Patm
    m0 = P0 * V / (R * T0)
    n = cfg.n

    dt = cfg.dt
    steps = int(round(cfg.duration / dt)) + 1
    t = np.linspace(0, cfg.duration, steps)
    out = {k: np.zeros(steps) for k in
           ("p_tank", "t_tank", "p_out", "mdot", "scfm", "power_iso", "e_iso", "e_adi", "choked")}

    m = m0
    e_iso = e_adi = 0.0
    for i in range(steps):
        frac = m / m0
        p_tank = P0 * frac ** n
        t_tank = T0 * frac ** (n - 1)
        p_out = min(Pset, p_tank)
        mdot = orifice_mdot(p_out, t_tank, Patm, cfg.area, cfg.cd)

        pw_iso = mdot * R * cfg.T0 * math.log(p_out / Patm) if p_out > Patm else 0.0
        pw_adi = mdot * CP * t_tank * (1 - (Patm / p_out) ** ((K - 1) / K)) if p_out > Patm else 0.0

        out["p_tank"][i] = max(0.0, (p_tank - Patm) / PSI)
        out["t_tank"][i] = t_tank
        out["p_out"][i] = max(0.0, (p_out - Patm) / PSI)
        out["mdot"][i] = mdot
        out["scfm"][i] = mdot / RHO_STD * 60 / 0.0283168
        out["power_iso"][i] = pw_iso
        out["choked"][i] = Patm / p_out <= CRIT if p_out > Patm else 0
        out["e_iso"][i] = e_iso
        out["e_adi"][i] = e_adi

        # advance (trapezoid-free explicit Euler, dt is small)
        dm = min(mdot * dt, m)
        m -= dm
        e_iso += pw_iso * dt
        e_adi += pw_adi * dt

    # end-of-run summary
    sec_at_set = float(np.sum(out["p_out"] >= p_reg_psig - 1e-6) * dt) if p_tank_psig >= p_reg_psig else 0.0
    summary = dict(
        tank=p_tank_psig, reg=p_reg_psig,
        mass0=m0, mass_out=m0 - m,
        p_end=out["p_tank"][-1],
        t_held=min(sec_at_set, cfg.duration),
        peak_scfm=out["scfm"].max(),
        e_iso=e_iso, e_adi=e_adi,
    )
    return t, out, summary


def parse():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tank", type=float, nargs="+", default=[150, 120, 100],
                    help="starting tank pressure(s), psig")
    ap.add_argument("--reg", type=float, nargs="+", default=[90, 60],
                    help="regulator set pressure(s), psig")
    ap.add_argument("--pair", action="store_true",
                    help="pair tank[i] with reg[i] instead of running every combination")
    ap.add_argument("--duration", type=float, default=30.0, help="seconds to simulate")
    ap.add_argument("--dt", type=float, default=1e-3, help="time step, s")
    ap.add_argument("--volume-gal", type=float, default=5.0, help="tank volume, US gal (GUESS)")
    ap.add_argument("--temp-f", type=float, default=70.0, help="initial tank / ambient temp, F (GUESS)")
    ap.add_argument("--patm-psia", type=float, default=14.696, help="ambient pressure, psia")
    ap.add_argument("--npt", default="1/4", choices=list(NPT_BORE_IN), help="NPT port size")
    ap.add_argument("--orifice-in", type=float, default=None,
                    help="override orifice diameter in inches (ignores --npt)")
    ap.add_argument("--load-in", type=float, default=None,
                    help="equivalent orifice diameter (in) of the motor/load after the regulator; "
                         "default = the NPT bore, i.e. an open port")
    ap.add_argument("--cd", type=float, default=0.70, help="orifice discharge coefficient")
    ap.add_argument("--n", type=float, default=1.4,
                    help="tank polytropic exponent: 1.4 adiabatic, 1.0 isothermal")
    ap.add_argument("--out", default=os.path.dirname(os.path.abspath(__file__)),
                    help="folder for the plot and CSV")
    ap.add_argument("--show", action="store_true", help="open the plot window too")
    a = ap.parse_args()

    a.V = a.volume_gal * GAL
    a.T0 = (a.temp_f - 32) * 5 / 9 + 273.15
    a.Patm = a.patm_psia * PSI
    a.d_in = a.orifice_in if a.orifice_in else NPT_BORE_IN[a.npt]
    if a.load_in:
        a.d_in = a.load_in
    a.area = math.pi / 4 * (a.d_in * IN) ** 2
    return a


def main():
    cfg = parse()
    if not cfg.show:
        plt.switch_backend("Agg")
    if cfg.pair:
        if len(cfg.tank) != len(cfg.reg):
            raise SystemExit("--pair needs the same number of --tank and --reg values")
        combos = list(zip(cfg.tank, cfg.reg))
    else:
        combos = list(itertools.product(cfg.tank, cfg.reg))

    hole = f'{cfg.d_in:.3f}" bore' + ("" if (cfg.orifice_in or cfg.load_in) else f' ({cfg.npt}" NPT, Sch 40)')
    print(f"Tank {cfg.volume_gal:g} gal @ {cfg.temp_f:g} F | orifice {hole}, Cd={cfg.cd} | "
          f"n={cfg.n} | {cfg.duration:g} s\n")

    colors = plt.get_cmap("tab10").colors + plt.get_cmap("Dark2").colors
    styles = ["-", "--", "-.", ":", (0, (5, 1, 1, 1)), (0, (3, 1, 1, 1, 1, 1))]
    markers = ["o", "s", "^", "D", "v", "P", "X", "*"]

    fig, axs = plt.subplots(2, 2, figsize=(14, 9), sharex=True)
    (ax_tank, ax_out), (ax_flow, ax_e) = axs
    rows = []
    for idx, (pt, pr) in enumerate(combos):
        t, o, s = simulate(pt, pr, cfg)
        rows.append(s)
        style = dict(color=colors[idx % len(colors)],
                     linestyle=styles[idx % len(styles)],
                     marker=markers[idx % len(markers)],
                     markevery=(idx * 40 % max(1, len(t) // 8), max(1, len(t) // 8)),  # stagger markers
                     markersize=5, linewidth=1.8,
                     label=f"tank {pt:g} / reg {pr:g} psig")
        ax_tank.plot(t, o["p_tank"], **style)
        ax_out.plot(t, o["p_out"], **style)
        ax_flow.plot(t, o["scfm"], **style)
        ax_e.plot(t, o["e_iso"] / 1000, **style)

    ax_tank.set(title="Tank pressure", ylabel="psig")
    ax_out.set(title="Regulator output pressure", ylabel="psig")
    ax_flow.set(title="Flow out (standard 14.7 psia, 60 F)", ylabel="SCFM", xlabel="time (s)")
    ax_e.set(title="Cumulative energy delivered (isothermal)", ylabel="kJ", xlabel="time (s)")
    for ax in axs.flat:
        ax.grid(alpha=0.3)
        ax.set_xlim(0, cfg.duration)
        ax.set_ylim(bottom=0)
    handles, labels = ax_tank.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=min(len(labels), 4), frameon=False)
    fig.suptitle(f"Air tank blowdown: {cfg.volume_gal:g} gal, {hole}, Cd {cfg.cd}, n {cfg.n}",
                 fontsize=13)
    fig.tight_layout(rect=(0, 0.05 + 0.025 * ((len(labels) - 1) // 4), 1, 0.97))

    os.makedirs(cfg.out, exist_ok=True)
    png = os.path.join(cfg.out, "tank_blowdown.png")
    fig.savefig(png, dpi=130)

    # ---- table -------------------------------------------------------------
    hdr = (f"{'Tank':>6} {'Reg':>5} {'Air out':>8} {'Held at':>8} {'Peak':>7} {'Tank end':>9} "
           f"{'E isothermal':>13} {'E adiabatic':>12}")
    unit = (f"{'psig':>6} {'psig':>5} {'kg':>8} {'set, s':>8} {'SCFM':>7} {'psig':>9} "
            f"{'kJ (Wh)':>13} {'kJ (Wh)':>12}")
    print(hdr)
    print(unit)
    print("-" * len(hdr))
    csv = ["tank_psig,reg_psig,air_out_kg,seconds_at_setpoint,peak_scfm,tank_end_psig,"
           "energy_isothermal_kJ,energy_adiabatic_kJ"]
    for s in rows:
        iso = f"{s['e_iso']/1e3:.1f} ({s['e_iso']/3600:.2f})"
        adi = f"{s['e_adi']/1e3:.1f} ({s['e_adi']/3600:.2f})"
        print(f"{s['tank']:6g} {s['reg']:5g} {s['mass_out']:8.3f} {s['t_held']:8.1f} "
              f"{s['peak_scfm']:7.1f} {s['p_end']:9.1f} {iso:>13} {adi:>12}")
        csv.append(f"{s['tank']},{s['reg']},{s['mass_out']:.4f},{s['t_held']:.2f},"
                   f"{s['peak_scfm']:.2f},{s['p_end']:.2f},{s['e_iso']/1e3:.3f},{s['e_adi']/1e3:.3f}")
    with open(os.path.join(cfg.out, "tank_blowdown_energy.csv"), "w") as f:
        f.write("\n".join(csv) + "\n")
    print("\nE isothermal = ideal max work of delivered air expanded to atmosphere at ambient T.")
    print("E adiabatic  = isentropic expansion work (closer to a real fast air motor).")
    print(f"Plot: {png}")
    if cfg.show:
        plt.show()


if __name__ == "__main__":
    main()
