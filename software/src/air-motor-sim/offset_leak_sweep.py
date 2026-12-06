#!/usr/bin/env python3
"""
Compound vane (through-hole layout, kidneys on both faces) on the MEASURED supply:
rotor offset x leak gap x size sweep, with a vane-retention buildability check.

Why: real_supply.py only tried offsets 0.15-0.30 and its best was at 0.30, the top
of the grid, so the optimum may be higher. inlet_leak_study.py showed the leak gap
decides vane vs piston. This sweeps both together and flags geometry that cannot
hold its vanes.

Model: compound_fast.simulate (vectorized; same physics as real_supply.simulate + make_compound:
supply.py tank balance and hose fit, compound_ported chain, Baldor 2 hp, limits 3,000 rpm / 10 A / 50 m/s tips).

Buildability (GUESSES, change here):
  Each vane slides out 2e between the seal line and the far side. At full extension
  at least RETAIN of its length must stay in the slot, so vane length = 2e / (1 - RETAIN).
  The slot cannot go deeper than the rotor radius minus the hub (shaft radius plus a
  wall): slot depth = r - HUB. Buildable if vane length <= slot depth, for HP and LP.
Run from this folder: python offset_leak_sweep.py
"""
import csv, math, os
from multiprocessing import Pool
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import vane_motor as vm
import real_supply as rs
import compound_fast as cf

RETAIN = 0.40            # GUESS: fraction of vane length kept in the slot at full extension
HUB = 4.0e-3 + 2.0e-3    # GUESS: 8 mm shaft (S2 stock) radius + 2 mm wall under the slots

SIZES = (0.75, 1.0, 1.5, 2.0)                 # x the 22/59 cc design
ECCS = (0.15, 0.20, 0.25, 0.30, 0.35, 0.40)   # offset / housing radius
GAPS = (0.03e-3, 0.015e-3, 0.0075e-3)         # vane leak gap (0.03 mm = model default GUESS)
LOADS = ((3.0, 16), (4.0, 16), (4.0, 20), (5.0, 20), (6.0, 30))  # gear ratio, load ohms


def buildable(size, ecc):
    """worst-case margin (mm) of slot depth minus required vane length, over HP and LP"""
    worst = 1e9
    for Rh0 in (0.020, 0.028):
        Rh = Rh0 * size ** (1 / 3)
        e = ecc * Rh; r = Rh - e
        worst = min(worst, (r - HUB) - 2 * e / (1 - RETAIN))
    return worst * 1e3


def job(args):
    size, ecc, gap, G, RL = args
    vm.GAP = gap                      # read by compound_ported.geometry when the motor is built
    d, tr, info = rs.make_compound(size, ecc, 2)
    r = rs.simulate(d, tr, G, RL)
    return dict(size=size, ecc=ecc, gap_mm=gap * 1e3, G=G, RL=RL, avg=r["avg"], peak=r["peak"], E_kJ=r["E"] / 1e3,
                rpm_gen=r["rg"], Imax=r["Imax"], tip=r["tip"], ok=r["ok"],
                HP_cc=info["HP_cc"], LP_cc=info["LP_cc"], HP_bore=info["HP"][0], HP_len=info["HP"][1],
                LP_bore=info["LP"][0], LP_len=info["LP"][1], margin_mm=buildable(size, ecc))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    # Vectorized solver (compound_fast.py): every size x offset x gap x gear x load at once.
    # Same physics and tank model as job()/real_supply; checked to 0.1 W against it.
    import time
    t0 = time.time()
    Gs = tuple(sorted({G for G, _ in LOADS})); RLs = tuple(sorted({RL for _, RL in LOADS}))
    D = cf.build(dict(size=SIZES, ecc=ECCS, faces=(2,), G=Gs, RL=RLs), GAPS)
    o = cf.simulate(D)
    res = []
    for j in range(len(D["G"])):
        if (D["G"][j], D["RL"][j]) not in LOADS:
            continue
        i = cf.info(D, j)
        res.append(dict(size=D["size"][j], ecc=D["ecc"][j], gap_mm=D["gap"][j] * 1e3, G=D["G"][j], RL=int(D["RL"][j]),
                        avg=o["avg"][j], peak=o["peak"][j], E_kJ=o["E"][j] / 1e3, rpm_gen=o["rg"][j], Imax=o["Imax"][j],
                        tip=o["tip"][j], ok=bool(o["ok"][j]), HP_cc=i["HP_cc"], LP_cc=i["LP_cc"], HP_bore=i["HP"][0],
                        HP_len=i["HP"][1], LP_bore=i["LP"][0], LP_len=i["LP"][1], margin_mm=buildable(D["size"][j], D["ecc"][j])))
    print(f"{len(res)} designs in {time.time()-t0:.1f} s (vectorized; the per-design solver took ~15 s each)\n")
    os.makedirs(os.path.join(here, "results"), exist_ok=True)
    with open(os.path.join(here, "results", "offset_leak_sweep.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)

    ok = [r for r in res if r["ok"]]
    best = {}
    for r in ok:
        k = (r["size"], r["ecc"], r["gap_mm"])
        if k not in best or r["avg"] > best[k]["avg"]:
            best[k] = r

    print(f"Buildability: RETAIN {RETAIN:.0%}, hub radius {HUB*1e3:.0f} mm. Margin > 0 means the vanes fit.")
    print(f"{'size':>5} {'offset':>6} {'margin mm':>9}")
    for s in SIZES:
        for e in ECCS:
            print(f"{s:5.2f} {e:6.2f} {buildable(s, e):9.1f}")

    def line(r):
        return (f"size x{r['size']:.2f} ({r['HP_cc']:.0f}/{r['LP_cc']:.0f} cc) off {r['ecc']:.2f} gap {r['gap_mm']:.4f} "
                f"G {r['G']:.0f} RL {r['RL']} -> avg {r['avg']:4.0f} W, peak {r['peak']:4.0f} W, gen {r['rpm_gen']:.0f} rpm, "
                f"{r['Imax']:.1f} A, tip {r['tip']:.0f} m/s, margin {r['margin_mm']:+.1f} mm")

    for g in sorted({k[2] for k in best}, reverse=True):
        cand = [r for k, r in best.items() if k[2] == g]
        ba = max(cand, key=lambda r: r["avg"])
        bb = [r for r in cand if r["margin_mm"] > 0]
        print(f"\n== gap {g:.4f} mm\n  best overall:   {line(ba)}")
        if bb:
            print(f"  best buildable: {line(max(bb, key=lambda r: r['avg']))}")
        print("  best average by offset (any size):")
        for e in ECCS:
            c = [r for r in cand if r["ecc"] == e]
            if c:
                print("    " + line(max(c, key=lambda r: r["avg"])))

    fig, ax = plt.subplots(1, len(GAPS), figsize=(6 * len(GAPS), 5), sharey=True)
    for a, g in zip(ax, sorted({k[2] for k in best}, reverse=True)):
        for i, s in enumerate(SIZES):
            xs, ys, bx, by = [], [], [], []
            for e in ECCS:
                r = best.get((s, e, g))
                if r:
                    xs.append(e); ys.append(r["avg"])
                    if r["margin_mm"] > 0:
                        bx.append(e); by.append(r["avg"])
            a.plot(xs, ys, color=f"C{i}", ls=":", lw=1.2)
            a.plot(bx, by, color=f"C{i}", marker="o", lw=2, label=f"x{s} ({22*s:.0f}/{59*s:.0f} cc)")
        a.axhline(267, color="k", ls="--", lw=1, label="piston 150 cc, 40% cutoff (real_supply)")
        a.set(title=f"leak gap {g:.4f} mm", xlabel="rotor offset / housing radius", ylabel="30 s average W")
        a.grid(alpha=0.3); a.set_ylim(bottom=0)
    ax[0].legend(fontsize=8, title="solid = vanes fit, dotted = not buildable", title_fontsize=8)
    fig.suptitle("Compound vane, both-face ports, measured supply: best average over gear/load")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(os.path.join(here, "results", "offset_leak_sweep.png"), dpi=120)


if __name__ == "__main__":
    main()
