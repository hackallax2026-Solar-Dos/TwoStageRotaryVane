"""Pressure / flow / power vs time for the suggested best-average setup
(regulator wide open / set high, engine sized ~0.23" equivalent orifice = ~80 SCFM at start).
Uses the same model and guesses as optimize_run.py."""
import types, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import optimize_run as o
c = types.SimpleNamespace(p0=200, volume_gal=15, temp_f=70, supply_in=0.2, cd=0.7, n=1.2,
                          eta_engine=0.5, eta_gen=0.8, duration=30, dt=0.01)
c.V = c.volume_gal * o.GAL; c.T0 = (c.temp_f - 32) * 5 / 9 + 273.15; c.patm = 14.696 * o.PSI
tr = o.run(150, 0.23, c, record=True)["trace"]
t = tr["t"]
print(f"{'t s':>4} {'tank psig':>9} {'engine psig':>11} {'SCFM':>6} {'elec W':>7}")
rows = ["t_s,tank_psig,engine_inlet_psig,scfm,electrical_W"]
for s in range(0, 31, 2):
    i = min(int(round(s / c.dt)), len(t) - 1)
    print(f"{s:4d} {tr['p_tank'][i]:9.0f} {tr['p_out'][i]:11.0f} {tr['scfm'][i]:6.1f} {tr['elec'][i]:7.0f}")
for i in range(0, len(t), 10):
    rows.append(f"{t[i]:.2f},{tr['p_tank'][i]:.2f},{tr['p_out'][i]:.2f},{tr['scfm'][i]:.2f},{tr['elec'][i]:.1f}")
open("sweep_80scfm.csv", "w").write("\n".join(rows) + "\n")
fig, ax = plt.subplots(3, 1, figsize=(10, 10), sharex=True)
ax[0].plot(t, tr["p_tank"], "C0-", lw=2, label="tank")
ax[0].plot(t, tr["p_out"], "C1--", lw=2, label="engine inlet (after hose + QD)")
ax[0].set(ylabel="psig", title="Pressure"); ax[0].legend()
ax[1].plot(t, tr["scfm"], "C2-", lw=2); ax[1].set(ylabel="SCFM", title="Air flow into engine")
ax[2].plot(t, tr["elec"], "C3-", lw=2); ax[2].set(ylabel="W", xlabel="time (s)",
           title="Electrical power to resistor (guess: 50% engine x 80% generator)")
for a in ax: a.grid(alpha=0.3); a.set_ylim(bottom=0); a.set_xlim(0, 30)
fig.suptitle("Suggested setup: 15 gal @ 200 psig, regulator open, engine ~80 SCFM at start")
fig.tight_layout(); fig.savefig("sweep_80scfm.png", dpi=120)
