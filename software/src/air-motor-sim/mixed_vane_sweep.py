#!/usr/bin/env python3
"""
Compound rotary vane: DIFFERENT vane counts on the HP and LP rotors (coarse sweep).

port_vane_sweep.py always gave both rotors the same count. Here every pair
(HP count, LP count) gets its own port timing, using the same model, grid and fixed design
(x0.75, 16/44 cc, offset 0.15, both-face ports, 0.03 mm gap, measured supply).

Method (coarse, cheap): start each pair at inlet close 110 deg (HP) / 90 deg (LP), the
optimum found by port_vane_sweep.py, sweep HP timing once, then LP timing once on the broad
grid (15-25 deg steps), then re-pick gear and load. About 9,000 designs, ~1.5 minutes on one core.

GUESSES: friction for a mixed pair uses the mean of the two vane counts in
port_vane_sweep.eta_mech (also shown with 0.70 for every pair). Slot check: 3 mm vanes,
>= 1.5 mm rotor web at the slot bottom, checked on each rotor with its own count.

Run from this folder:  py mixed_vane_sweep.py
Writes results/mixed_vane_sweep.txt, .csv, .png
"""
import csv, itertools, os, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import port_vane_sweep as pv

NH, NL = (4, 6, 8, 10), (4, 6, 8, 10, 12)
START = dict(H=110, L=90)
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def natural(N, stage):
    hb = 180.0 / N
    return (hb, START[stage], 180 + hb, 360 - hb)


def main():
    here = os.path.dirname(os.path.abspath(__file__)); t0 = time.time(); n_run = 0
    pairs = list(itertools.product(NH, NL))
    best = {p: dict(H=natural(p[0], "H"), L=natural(p[1], "L")) for p in pairs}
    grid = {st: list(itertools.product(*(pv.GRIDS[st][k] for k in pv.KEYS))) for st in "HL"}
    for si, stage in enumerate("HL"):
        rows, tag = [], []
        for p in pairs:
            for t in [best[p][stage]] + [t for t in grid[stage] if pv.valid(p[si], t)]:
                th, tl = (t, best[p]["L"]) if stage == "H" else (best[p]["H"], t)
                rows.append((p, th, tl, pv.G0, pv.RL0, "scaled")); tag.append((p, t))
        r = pv.run(rows); n_run += len(rows)
        for p in pairs:
            idx = [i for i, (q, _) in enumerate(tag) if q == p]
            best[p][stage] = tag[idx[int(np.argmax(r["score"][idx]))]][1]
        say(f"{'HP' if stage == 'H' else 'LP'} timing sweep: {len(rows)} designs, {time.time()-t0:.0f} s elapsed")

    rows = [(p, best[p]["H"], best[p]["L"], G, RL, mode) for p in pairs for mode in ("scaled", "flat") for G in pv.GS for RL in pv.RLS]
    r = pv.run(rows); n_run += len(rows)
    res = {}
    for p in pairs:
        for mode in ("scaled", "flat"):
            idx = [i for i, w in enumerate(rows) if w[0] == p and w[5] == mode]
            j = idx[int(np.argmax(r["score"][idx]))]
            res[p, mode] = dict(avg=float(r["avg"][j]), peak=float(r["peak"][j]), G=rows[j][3], RL=rows[j][4])
    wh = {n: pv.web(n, "H") for n in NH}; wl = {n: pv.web(n, "L") for n in NL}
    fits = lambda p: wh[p[0]] >= pv.WEB_MIN * 1e3 and wl[p[1]] >= pv.WEB_MIN * 1e3

    say(f"\n{n_run} designs in {time.time()-t0:.0f} s. Rows = HP vane count, columns = LP vane count. * = a rotor web is too thin.")
    say("Rotor web between 3 mm slots, mm:  HP " + ", ".join(f"{n}: {wh[n]:.1f}" for n in NH) +
        "   LP " + ", ".join(f"{n}: {wl[n]:.1f}" for n in NL))
    for mode, label in (("scaled", "friction grows with vane count (GUESS, mean of the two counts)"), ("flat", "friction 0.70 for every pair")):
        for q, name in (("avg", "30 s average W"), ("peak", "peak W (best 1 s)")):
            say(f"\n  {name}, {label}")
            say("    HP \\ LP " + "".join(f"{n:>7d}" for n in NL))
            for a in NH:
                say(f"    {a:7d} " + "".join(f"{res[(a, b), mode][q]:6.0f}{' ' if fits((a, b)) else '*'}" for b in NL))
    say("\nBest pairs that can be slotted (angles: inlet opens/closes, outlet opens/closes, deg from the seal line):")
    for mode, label in (("scaled", "friction grows with vane count"), ("flat", "friction 0.70")):
        top = sorted((p for p in pairs if fits(p)), key=lambda p: -res[p, mode]["avg"])[:4]
        say(f"  {label}")
        for p in top:
            d = res[p, mode]
            say(f"    HP {p[0]:2d} / LP {p[1]:2d} vanes: HP {pv.fmt(best[p]['H']):>15}  LP {pv.fmt(best[p]['L']):>15}  "
                f"G {d['G']:.0f} RL {d['RL']} -> avg {d['avg']:.0f} W, peak {d['peak']:.0f} W")

    os.makedirs(os.path.join(here, "results"), exist_ok=True)
    with open(os.path.join(here, "results", "mixed_vane_sweep.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["N_HP", "N_LP", "HP_io", "HP_ic", "HP_eo", "HP_ec", "LP_io", "LP_ic", "LP_eo", "LP_ec", "web_HP_mm", "web_LP_mm", "fits",
                    "avg_scaled", "peak_scaled", "G_scaled", "RL_scaled", "avg_flat", "peak_flat", "G_flat", "RL_flat"])
        for p in pairs:
            s, f = res[p, "scaled"], res[p, "flat"]
            w.writerow([*p, *best[p]["H"], *best[p]["L"], round(wh[p[0]], 2), round(wl[p[1]], 2), fits(p),
                        round(s["avg"], 1), round(s["peak"], 1), s["G"], s["RL"], round(f["avg"], 1), round(f["peak"], 1), f["G"], f["RL"]])
    with open(os.path.join(here, "results", "mixed_vane_sweep.txt"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for a, (mode, label) in zip(ax, (("scaled", "friction grows with vane count (GUESS)"), ("flat", "friction 0.70 for every pair"))):
        M = np.array([[res[(h, l), mode]["avg"] for l in NL] for h in NH])
        im = a.imshow(M, cmap="viridis", origin="lower", aspect="auto")
        for i, h in enumerate(NH):
            for j, l in enumerate(NL):
                a.text(j, i, f"{M[i, j]:.0f}" + ("" if fits((h, l)) else "*"), ha="center", va="center",
                       color="w" if M[i, j] < M.mean() else "k")
        a.set(xticks=range(len(NL)), xticklabels=NL, yticks=range(len(NH)), yticklabels=NH,
              xlabel="LP vanes", ylabel="HP vanes", title="30 s average W, " + label)
        fig.colorbar(im, ax=a)
    fig.suptitle("Compound vane x0.75 (16/44 cc): mixed vane counts, each pair at its own best port timing (* = rotor web too thin)")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(here, "results", "mixed_vane_sweep.png"), dpi=110)


if __name__ == "__main__":
    main()
