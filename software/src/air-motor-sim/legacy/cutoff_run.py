#!/usr/bin/env python3
"""
Best inlet cutoff for the Hackallax run, with tank cooling + wall heat (thermal_run.py model).

For each cutoff (fraction of the stroke the inlet valve stays open) the engine air flow
is swept (equivalent orifice size), and the best 30 s average power is kept.
Engine size: at inlet pressure P_in, actual volume of air admitted per second is
  Q_in = mdot / rho_in, and swept volume needed per second = Q_in / cutoff.
Guesses as in thermal_run.py: 200 psig, hose+QD 0.20", hA 15 W/K, engine 50% mech,
generator 80%. The 50% mechanical efficiency is applied to the indicated work for every
cutoff (a bigger, slower engine might do a bit better or worse).
"""
import types, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import thermal_run as th
from optimize_run import R, PSI, GAL

c = types.SimpleNamespace(p0=200, volume_gal=15, temp_f=70, supply_in=0.20, cd=0.7, hA=15.0,
                          eta_engine=0.5, eta_gen=0.8, duration=30, dt=0.02)
c.V = c.volume_gal * GAL; c.T0 = (c.temp_f - 32) * 5 / 9 + 273.15; c.patm = 14.696 * PSI
cutoffs = [1.0, 0.85, 0.7, 0.6, 0.5, 0.4, 0.3, 0.25]
sizes = np.round(np.arange(0.08, 0.301, 0.01), 3)
rows = []
for co in cutoffs:
    runs = [(d, th.simulate(c, "D", d, co)) for d in sizes]
    d_avg, r_avg = max(runs, key=lambda x: x[1]["avg"])
    d_pk, r_pk = max(runs, key=lambda x: x[1]["peak"])
    # swept volume rate at start for best-average engine
    P_in = r_avg["p_in"][0] * PSI + c.patm
    mdot = r_avg["scfm"][0] * 0.0283168 / 60 * (101325 / (R * 288.706))
    swept_Ls = mdot / (P_in / (R * c.T0)) / co * 1000
    rows.append((co, d_avg, r_avg, d_pk, r_pk, swept_Ls))

print(f"{'cutoff':>6} {'SCFM@0':>7} {'avg W':>6} {'peak W':>7} {'air used':>8} {'swept L/s':>9} "
      f"{'cc/rev @2500':>12} {'| best-peak W':>13}")
for co, d, r, dp, rp, sw in rows:
    print(f"{co*100:5.0f}% {r['scfm'][0]:7.0f} {r['avg']:6.0f} {r['peak']:7.0f} {r['used']*100:7.0f}% "
          f"{sw:9.2f} {sw*1000*60/2500:12.0f} | {rp['peak']:11.0f}")

fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
x = [r[0] * 100 for r in rows]
ax[0].plot(x, [r[2]["avg"] for r in rows], "o-", color="C0", lw=2, label="30 s average (best engine size)")
ax[0].plot(x, [r[4]["peak"] for r in rows], "s--", color="C3", lw=2, label="1 s peak (best engine size)")
ax[0].invert_xaxis()
ax[0].set(xlabel="inlet cutoff, % of stroke (100% = full admission)", ylabel="W to resistor",
          title="Power vs cutoff (with tank cooling)")
ax[0].grid(alpha=0.3); ax[0].legend(); ax[0].set_ylim(bottom=0)
styles = ["-", "--", "-.", ":", (0, (5, 1, 1, 1))]
for i, co in enumerate([1.0, 0.7, 0.5, 0.4, 0.3]):
    r = next(rr for rr in rows if rr[0] == co)[2]
    ax[1].plot(r["t"], r["elec"], color=f"C{i}", ls=styles[i], lw=2,
               label=f"cutoff {co*100:.0f}%: avg {r['avg']:.0f} W")
ax[1].set(xlabel="time (s)", ylabel="W", title="Power vs time, engine sized for best average",
          xlim=(0, 30)); ax[1].set_ylim(bottom=0); ax[1].grid(alpha=0.3); ax[1].legend()
fig.suptitle("15 gal @ 200 psig, hose+QD 0.20\", tank cooling + wall heat, engine 50% x generator 80%")
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cutoff_run.png"), dpi=120)
