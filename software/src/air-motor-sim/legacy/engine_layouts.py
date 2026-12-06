#!/usr/bin/env python3
"""
2 single-acting cylinders (90 deg apart) vs 1 double-acting cylinder, both ~150 cc/rev,
directly coupled to the Baldor 2 hp generator, run from the 15 gal tank.

What is modelled
  Tank      energy balance with wall heat (same as thermal_run.py, hA guess 15 W/K)
  Supply    hose + QD as a 0.20" equivalent orifice (guess), regulator wide open
  Cylinder  ideal-valve indicated cycle for each chamber:
              TDC -> cutoff : inlet open at P_in (clearance volume is refilled from
                              atmospheric to P_in first, which is the clearance loss)
              cutoff -> BDC : adiabatic expansion
              BDC -> TDC    : exhaust to atmosphere
            Work per rev = alpha*P_in - beta*P_atm (exactly linear in P_in for this cycle)
            Air per rev  = sum of (P_in*V_cutoff - P_atm*V_clearance) / (R T_in)
  Generator Baldor CDP3590: Kt = Ke = 0.682, R_w = 0.494 ohm, drag 0.48 N.m,
            load resistor R_L. Speed comes from the torque balance
              eta_mech * W_rev/(2 pi) = Kt*I + T_drag,  I = Ke*w/(R_L+R_w)
            and the inlet pressure from supply flow = engine flow. Speed therefore
            falls as the tank drains; the engine can stall at low pressure.
  For each layout and cutoff, the load resistor is chosen for the best 30 s average
  while keeping the generator within limits: current <= 10 A and speed <= RPM_MAX.

Where the layouts differ (GUESSES, all editable below)
  single x2 : each cylinder 75 cc swept, 49 mm bore x 40 mm stroke,
              clearance 6 cc each (8% of swept; one valve port per cylinder)
  double x1 : 49.6 mm bore x 40 mm stroke, 12 mm rod -> 150.0 cc/rev total.
              head end 77.3 cc swept, rod end 72.8 cc swept (rod takes 5.9% of area)
              clearance 7 cc per end: same port + valve per end, plus the rod
              gland passage on the rod end, so the rod end is ~9.5% of its swept.
  Same mechanical efficiency for both (0.6 of indicated work: friction, leakage,
  valve throttling). The double-acting rod seal is extra friction but it has one
  piston and one crank throw instead of two; called even.
Not modelled: spin-up of the generator rotor, port throttling at speed, heat transfer
in the cylinder. Torque ripple is computed separately at 100 psig inlet.
"""
import math, os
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
ETA_MECH = 0.6
KT, RW, TDRAG, IMAX = 0.682, 0.494, 0.48, 10.0
STROKE, LAMBDA = 0.040, 0.25          # m, crank radius / rod length
RPM_MAX = 3000                         # Baldor rated 2,500; ~20% overspeed allowed (GUESS)
J_GEN = 0.005                          # kg m^2 generator rotor + coupling (GUESS)
DT, DUR = 0.02, 30.0

cc = 1e-6


def layout(kind):
    """List of chambers: (swept m3, clearance m3, phase deg, sign) sign +1 head side, -1 rod side."""
    if kind == "single":
        vs = 75 * cc
        return [(vs, 6 * cc, 0, +1), (vs, 6 * cc, 90, +1)]
    bore, rod = 0.0496, 0.012
    A = math.pi / 4 * bore ** 2
    a = math.pi / 4 * rod ** 2
    return [(A * STROKE, 7 * cc, 0, +1), ((A - a) * STROKE, 7 * cc, 180, -1)]


def cycle_coeffs(chambers, cutoff):
    alpha = beta = mv_in = mv_cl = 0.0
    for vs, vc, *_ in chambers:
        voff = vc + cutoff * vs
        vmax = vc + vs
        alpha += cutoff * vs + voff * (1 - (voff / vmax) ** (K - 1)) / (K - 1)
        beta += vs
        mv_in += voff
        mv_cl += vc
    return alpha, beta, mv_in, mv_cl


def run(kind, cutoff, RL, record=False):
    ch = layout(kind)
    alpha, beta, mv_in, mv_cl = cycle_coeffs(ch, cutoff)
    m = P0 * V_TANK / (R * T_AMB); m0 = m; T = T_AMB
    n = int(round(DUR / DT))
    P_el = np.zeros(n); I_arr = np.zeros(n); rpm = np.zeros(n); pin_a = np.zeros(n); pt_a = np.zeros(n)

    def state(pin, T):
        W = max(0.0, alpha * pin - beta * PA)
        tq = ETA_MECH * W / (2 * math.pi)
        w = max(0.0, (tq - TDRAG) * (RL + RW) / (KT * KT))
        mrev = max(0.0, (pin * mv_in - PA * mv_cl) / (R * T))
        return w, mrev * w / (2 * math.pi)

    for i in range(n):
        pt = m * R * T / V_TANK
        lo, hi = PA, pt
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if orifice(pt, T, mid, A_SUP, CD) > state(mid, T)[1]:
                lo = mid
            else:
                hi = mid
        pin = 0.5 * (lo + hi)
        w, md = state(pin, T)
        md = min(md, m / DT)
        I = KT * w / (RL + RW)
        P_el[i] = I * I * RL; I_arr[i] = I; rpm[i] = w * 60 / (2 * math.pi)
        pin_a[i] = (pin - PA) / PSI; pt_a[i] = (pt - PA) / PSI
        U = m * CV * T - md * CP * T * DT + HA * (T_AMB - T) * DT
        m -= md * DT
        T = U / (m * CV)
    win = int(round(1 / DT))
    out = dict(avg=P_el.mean(), E=P_el.sum() * DT, peak=np.convolve(P_el, np.ones(win) / win, "valid").max(),
               Imax=I_arr.max(), rpm0=rpm[0], rpm_end=rpm[-1], used=1 - m / m0,
               stall=(rpm == 0).argmax() * DT if (rpm == 0).any() else None)
    if record:
        out.update(t=np.arange(n) * DT, P=P_el, rpm=rpm, pin=pin_a, pt=pt_a)
    return out


def torque_curve(kind, cutoff, pin_psig=100):
    """Indicated torque vs crank angle at fixed inlet pressure (N.m)."""
    pin = pin_psig * PSI + PA
    th = np.radians(np.arange(0, 360, 0.5))
    tq = np.zeros_like(th)
    for vs, vc, ph, sign in layout(kind):
        a = (th - math.radians(ph)) % (2 * math.pi)          # angle from this chamber's TDC
        # slider-crank piston travel fraction from TDC
        x = 0.5 * ((1 - np.cos(a)) + (1 - np.sqrt(1 - LAMBDA ** 2 * np.sin(a) ** 2)) / LAMBDA)
        dx = 0.5 * (np.sin(a) + LAMBDA * np.sin(a) * np.cos(a) / np.sqrt(1 - LAMBDA ** 2 * np.sin(a) ** 2))
        V = vc + vs * x
        voff = vc + cutoff * vs
        P = np.where(a <= math.pi, np.where(x <= cutoff, pin, pin * (voff / V) ** K), PA)
        tq += (P - PA) * vs * dx
    return np.degrees(th), tq * ETA_MECH


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    cutoffs = [1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4]
    RLs = np.arange(6, 61, 2.0)
    results = {}
    for kind in ("single", "double"):
        for co in cutoffs:
            runs = [(RL, run(kind, co, RL)) for RL in RLs]
            ok = [x for x in runs if x[1]["Imax"] <= IMAX and x[1]["rpm0"] <= RPM_MAX] or \
                [min(runs, key=lambda x: max(x[1]["Imax"] / IMAX, x[1]["rpm0"] / RPM_MAX))]
            RLb, rb = max(ok, key=lambda x: x[1]["avg"])
            RLp, rp = max(ok, key=lambda x: x[1]["peak"])
            results[(kind, co)] = (RLb, rb, RLp, rp)

    names = {"single": "2 x single-acting", "double": "1 x double-acting"}
    print(f"Generator limits applied: I <= {IMAX} A, speed <= {RPM_MAX} rpm (flag * = no resistor meets both)")
    print("15 gal @ 200 psig, hose+QD 0.20\", tank cooling + wall heat, eta_mech 0.6, Baldor 2 hp\n")
    print(f"{'layout':<18} {'cutoff':>6} {'R_L':>5} {'energy kJ':>9} {'avg W':>6} {'peak W':>7} "
          f"{'rpm start->end':>15} {'I max':>6} {'air used':>8} | {'best peak W (R_L)':>18}")
    for kind in ("single", "double"):
        for co in cutoffs:
            RLb, r, RLp, rp = results[(kind, co)]
            print(f"{names[kind]:<18} {co*100:5.0f}% {RLb:5.0f} {r['E']/1e3:9.1f} {r['avg']:6.0f} {r['peak']:7.0f} "
                  f"{r['rpm0']:7.0f}->{r['rpm_end']:<6.0f} {r['Imax']:6.1f} {r['used']*100:7.0f}% | "
                  f"{rp['peak']:9.0f} ({RLp:.0f})"
                  + (" *" if r["Imax"] > IMAX or r["rpm0"] > RPM_MAX else ""))
        print()

    print("Torque ripple at 100 psig inlet (shaft torque after eta_mech):")
    for co in (1.0, 0.4):
        for kind in ("single", "double"):
            ang, tq = torque_curve(kind, co)
            mean = tq.mean()
            # speed ripple with generator inertia at 2,500 rpm
            e = np.cumsum(tq - mean) * math.radians(0.5)
            w = 2500 * 2 * math.pi / 60
            dw = (e.max() - e.min()) / (J_GEN * w) / w
            print(f"  {names[kind]:<18} cutoff {co*100:3.0f}%: mean {mean:5.2f} N.m, min {tq.min():6.2f}, "
                  f"max {tq.max():5.2f}, zero/negative over {np.mean(tq <= 0.01)*100:3.0f}% of a rev, "
                  f"speed ripple {dw*100:4.1f}% at 2,500 rpm (J {J_GEN})")

    fig, ax = plt.subplots(2, 2, figsize=(14, 9.5))
    col = {"single": "C0", "double": "C3"}
    ls = {"single": "-", "double": "--"}
    x = [c * 100 for c in cutoffs]
    for kind in ("single", "double"):
        ax[0, 0].plot(x, [results[(kind, c)][1]["avg"] for c in cutoffs], marker="o", color=col[kind],
                      ls=ls[kind], lw=2, label=f"{names[kind]}: 30 s average")
        ax[0, 0].plot(x, [results[(kind, c)][3]["peak"] for c in cutoffs], marker="s", color=col[kind],
                      ls=":", lw=1.5, label=f"{names[kind]}: best 1 s peak")
    ax[0, 0].invert_xaxis(); ax[0, 0].grid(alpha=0.3); ax[0, 0].legend(fontsize=9)
    ax[0, 0].set(xlabel="inlet cutoff, % of stroke", ylabel="W to resistor", title="Power vs cutoff")
    for kind in ("single", "double"):
        for co, lsty in ((1.0, ls[kind]), (0.4, "-.")):
            r = run(kind, co, results[(kind, co)][0], record=True)
            ax[0, 1].plot(r["t"], r["P"], color=col[kind] if co == 1.0 else ("C2" if kind == "single" else "C1"),
                          ls=lsty, lw=2, label=f"{names[kind]}, cutoff {co*100:.0f}%")
            ax[1, 0].plot(r["t"], r["rpm"], color=col[kind] if co == 1.0 else ("C2" if kind == "single" else "C1"),
                          ls=lsty, lw=2, label=f"{names[kind]}, cutoff {co*100:.0f}%")
    ax[0, 1].set(title="Power vs time (best-average resistor)", xlabel="time (s)", ylabel="W", xlim=(0, 30))
    ax[1, 0].set(title="Generator speed vs time", xlabel="time (s)", ylabel="rpm", xlim=(0, 30))
    for a in (ax[0, 1], ax[1, 0]):
        a.grid(alpha=0.3); a.legend(fontsize=9); a.set_ylim(bottom=0)
    for kind, co, lsty, c in (("single", 1.0, "-", "C0"), ("double", 1.0, "--", "C3"),
                              ("single", 0.4, "-.", "C2"), ("double", 0.4, ":", "C1")):
        ang, tq = torque_curve(kind, co)
        ax[1, 1].plot(ang, tq, color=c, ls=lsty, lw=2, label=f"{names[kind]}, cutoff {co*100:.0f}%")
    ax[1, 1].axhline(0, color="k", lw=0.8)
    ax[1, 1].set(title="Shaft torque over one rev at 100 psig inlet", xlabel="crank angle (deg)",
                 ylabel="N.m", xlim=(0, 360))
    ax[1, 1].grid(alpha=0.3); ax[1, 1].legend(fontsize=9)
    fig.suptitle("Piston layouts, ~150 cc/rev, direct to Baldor 2 hp, 15 gal @ 200 psig (guesses in script)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(here, "engine_layouts.png"), dpi=120)


if __name__ == "__main__":
    main()
