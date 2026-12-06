#!/usr/bin/env python3
"""
Why the engines see different inlet pressures on the measured supply (real_supply.py),
and how much vane leakage and piston inlet-valve loss matter.

1. Best design of each type: hose-outlet pressure at 0/15/30 s, flow, air used,
   pressure inside the engine (after its inlet port).
2. Piston with an inlet valve modelled as an orifice (60, 40, 25 mm2, Cd 0.7).
3. Leakage breakdown at t = 0 for single vane and compound.
4. Vane leak gap sweep: 0.03 mm (default guess), 0.015 mm, 0.
2026-12-05 22:45 UTC: real_supply.py now uses a tank mass balance from 121 psig; section 3
takes its t = 0 operating point from the runs in section 1 instead of fixed numbers.
Findings (2026-12-05, before that change): hose is near max flow, so engines that pass more air (vane leaks)
sit at lower inlet pressure. Valve loss changes the piston by < 2%. Leak gap decides the
vane vs piston ranking.
Run from this folder: python3 inlet_leak_study.py
"""
import math
import real_supply as rs, vane_motor as vm, compound_ported as cp, engine_layouts as el
from supply import orifice, R, PSI

PA = rs.PA


def piston_valved(kind, cutoff, area, scale=1.0):
    a, b, mi, mc = [scale * v for v in el.cycle_coeffs(el.layout(kind), cutoff)]
    def d(Pe, T, w):
        w = max(w, 1.0); lo, hi = PA, Pe
        for _ in range(26):
            pc = 0.5 * (lo + hi); need = max(0.0, (pc * mi - PA * mc) / (R * T)) * w / (2 * math.pi)
            if orifice(Pe, T, pc, area, cp.CDP) > need: lo = pc
            else: hi = pc
        pc = 0.5 * (lo + hi)
        return orifice(Pe, T, pc, area, cp.CDP), el.ETA_MECH * max(0.0, a * pc - b * PA), dict(pc=pc)
    return d, None, {}


def inner_pc(d, Pe, T, w): return d(Pe, T, w)[2].get("pc", Pe)
def inner_ph(d, Pe, T, w): return d(Pe, T, w)[2].get("ph", Pe)


def stats(name, d, tr, G, RL, inner=None):
    r = rs.simulate(d, tr, G, RL, record=True); c = r["rec"]
    s = (f"{name:44s} avg {r['avg']:4.0f} W pk {r['peak']:4.0f} | inlet psig {c['pe'][0]:4.1f}/{c['pe'][60]:4.1f}/{c['pe'][-1]:4.1f}"
         f" | flow g/s {c['m'][0]*1e3:4.1f}->{c['m'][-1]*1e3:4.1f} | air {c['m'].sum()*rs.DT*1e3:4.0f} g"
         f" | {r['E']/(c['m'].sum()*rs.DT*1e3):4.1f} J/g")
    if inner:
        s += " | inside psig " + "/".join(f"{(inner(d, c['pe'][i]*PSI+PA, c['T'][i], c['rpm'][i]*math.pi/30)-PA)/PSI:.0f}" for i in (0, 60, 119))
    print(s, flush=True)
    return c


def main():
    print("== 1-2. Inlet conditions, best designs, and piston with inlet valve loss")
    d, tr, _ = rs.make_piston("single", 0.4, 1.0); stats("piston 150cc 40% no valve loss, 1:1 20R", d, tr, 1.0, 20)
    for A in (60e-6, 40e-6, 25e-6):
        for RL in (16, 20):
            d, tr, _ = piston_valved("single", 0.4, A); stats(f"piston 150cc 40% valve {A*1e6:.0f}mm2 1:1 {RL}R", d, tr, 1.0, RL, inner_pc)
    d, tr, _ = rs.make_compound(1.0, 0.30, 2); cc = stats("compound 22/59 off .30 2-face 4:1 16R", d, tr, 4.0, 16, inner_ph)
    d, tr, _ = rs.make_single_vane(20e-6, 0.35, 0.5, 2); cv = stats("vane 20cc off .35 50% 8:1 30R", d, tr, 8.0, 30, inner_pc)

    print("\n== 3. Leakage at t = 0 (inlet pressure and speed from the runs above)")
    T = cv["T"][0]
    d, tr, info = rs.make_single_vane(20e-6, 0.35, 0.5, 2)
    g = cp.geometry(info["Rh"], 0.35, 20e-6)
    m, W, x = d(cv["pe"][0] * PSI + PA, T, cv["rpm"][0] * math.pi / 30)
    lk = orifice(x["pc"], T, PA, g["a_leak"], 0.8)
    print(f"single vane: flow {m*1e3:.2f} g/s, leak {lk*1e3:.2f} g/s ({lk/m*100:.0f}%), leak area {g['a_leak']*1e6:.1f} mm2")
    gh = cp.geometry(0.020, 0.30, cp.DISP_HP); gl = cp.geometry(0.028, 0.30, cp.DISP_LP)
    geo = dict(gh=gh, gl=gl, ch=vm.coeffs(gh, 0.7), cl=vm.coeffs(gl, 0.5),
               ports={"p": (2 * gh["kidney"](30, 90), 2 * gl["kidney"](30, 67.5))})
    Tm = 240
    for _ in range(6):
        m, ph, p1, p2, W, Tm = cp.chain(cc["pe"][0] * PSI + PA, cc["T"][0], cc["rpm"][0] * math.pi / 30, "p", Tm, geo)
    lh = orifice(ph, T, p1, gh["a_leak"], 0.8); ll = orifice(p2, Tm, PA, gl["a_leak"], 0.8)
    print(f"compound: flow {m*1e3:.2f} g/s, HP leak {lh*1e3:.2f} g/s, LP leak {ll*1e3:.2f} g/s; "
          f"HP in {(ph-PA)/PSI:.1f}, HP out {(p1-PA)/PSI:.1f}, LP in {(p2-PA)/PSI:.1f} psig")

    print("\n== 4. Vane leak gap sweep (best of a few gear/load pairs)")
    for gap in (0.03e-3, 0.015e-3, 0.0):
        vm.GAP = gap
        cb = max((rs.simulate(*rs.make_compound(1.0, 0.30, 2)[:2], G, RL) for G, RL in ((3., 16), (4., 16), (4., 20), (5., 20))),
                 key=lambda r: r["avg"] if r["ok"] else -1)
        vb = max((rs.simulate(*rs.make_single_vane(20e-6, 0.35, 0.5, 2)[:2], G, RL) for G, RL in ((6., 30), (8., 30), (4., 20), (3., 16))),
                 key=lambda r: r["avg"] if r["ok"] else -1)
        print(f"gap {gap*1e3:.3f} mm: compound avg {cb['avg']:.0f} W peak {cb['peak']:.0f} W | single vane avg {vb['avg']:.0f} W peak {vb['peak']:.0f} W")
    vm.GAP = 0.03e-3


if __name__ == "__main__":
    main()
