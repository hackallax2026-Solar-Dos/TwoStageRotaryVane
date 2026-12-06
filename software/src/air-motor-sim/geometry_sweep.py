#!/usr/bin/env python3
"""
Compound rotary vane: coarse sweep of the rotor/housing dimensions of each stage together with
vane count, displacement, gear ratio and port timing.

Swept per stage (HP and LP separately):
    OD    housing bore diameter
    ID    rotor diameter = OD x (1 - offset ratio); rotor offset e = (OD - ID) / 2
    cc    displacement per rev (the axial length follows from OD, ID and cc)
    N     number of vanes
    ic    inlet-close angle, the one port edge that matters (port_vane_sweep.py)
plus the gear ratio (bigger motors want a lower gear). Load 16 ohm during the sweep.
The other port edges sit at the values port_vane_sweep.py found (they are flat within ~3 W):
    HP inlet opens 25 (30 for 6 vanes), outlet 200 -> 330;  LP inlet opens 55, outlet 200 -> 290
and get a full timing sweep at the end, on the best design only.

Only designs that can be built count (same GUESSES as before, per rotor):
    vane retention  slot depth (rotor radius - 6 mm hub) >= vane length 2e / (1 - 0.40)
    slot web        >= 1.5 mm of rotor between 3 mm vane slots at the slot bottom
    rotor length    >= 10 mm (matters only for the big bores of --big)
Friction: port_vane_sweep.eta_mech with the mean vane count (GUESS); the best designs are also
shown with 0.70. Friction does not depend on rotor size here, which favours big rotors a little.

Method (cheap): for every (HP cc, LP cc, gear) group, sweep the HP stage options with the LP
stage held, then the LP options with the best HP, twice. The cc pair and gear are crossed in
full because they interact strongly; the rest is alternated.
About 9,000 designs, ~3 minutes on one core.

Run from this folder:  py geometry_sweep.py          bores HP 30-44 / LP 42-62 mm, offset 0.10-0.18, gear 3-5
                       py geometry_sweep.py --big    bores HP 44-66 / LP 62-92 mm, offset 0.14-0.20, gear 4-6
Writes results/geometry_sweep[_big].txt, .csv, .png
"""
import csv, itertools, os, sys, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import compound_fast as cf
import port_vane_sweep as pv

BIG = "--big" in sys.argv
if BIG:    # second run: the first one's best sat on its largest bore, largest LP offset and highest gear
    BORE = dict(H=(44, 54, 66), L=(62, 76, 92))
    ECCS = (0.14, 0.17, 0.20)
    GSW = (4.0, 5.0, 6.0)                          # 6:1 pays for a second gear stage (vane_motor.gear_eta)
else:
    BORE = dict(H=(30, 36, 44), L=(42, 51, 62))    # housing bore, mm (36 / 51 = current design)
    ECCS = (0.10, 0.14, 0.18)                      # offset / housing radius (current 0.15)
    GSW = (3.0, 4.0, 5.0)
DISP = dict(H=(11, 16, 24), L=(30, 44, 66))        # cc per rev (16 / 44 = current design)
NVS = (6, 8, 10)
ICS = dict(H=(95, 110, 125), L=(75, 90, 105))      # inlet close, deg from the seal line
RL0 = 16
L_MIN = 10.0                                       # GUESS: shortest rotor worth building, mm (big bores make thin discs)
TAG = "geometry_sweep_big" if BIG else "geometry_sweep"
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def timing(stage, N, ic):
    return (max(25.0, 360.0 / N - 30), ic, 200, 330) if stage == "H" else (55, ic, 200, 290)


def dims(bore, ecc, cc):
    return (bore * 0.5e-3, ecc, cc * 1e-6)


def margin(bore, ecc):
    """vane retention margin, mm: slot depth minus required vane length"""
    Rh = bore / 2; e = ecc * Rh
    return (Rh - e - cf.HUB * 1e3) - 2 * e / (1 - cf.RETAIN)


def fits(stage, opt, cc):
    bore, ecc, N, ic = opt
    return (margin(bore, ecc) >= 0 and pv.web(N, stage, dims(bore, ecc, cc)) >= pv.WEB_MIN * 1e3
            and pv.geometry(stage, N, dims(bore, ecc, cc))["L"] * 1e3 >= L_MIN and pv.valid(N, timing(stage, N, ic)))


def row(oh, ol, ch, cl, G, RL=RL0, mode="scaled", th=None, tl=None):
    return ((oh[2], ol[2]), th or timing("H", oh[2], oh[3]), tl or timing("L", ol[2], ol[3]), G, RL, mode,
            (dims(oh[0], oh[1], ch), dims(ol[0], ol[1], cl)))


def describe(stage, opt, cc, t=None):
    bore, ecc, N, ic = opt
    g = pv.geometry(stage, N, dims(bore, ecc, cc)); t = t or timing(stage, N, ic)
    return (f"{'HP' if stage == 'H' else 'LP'} {cc:2d} cc: OD {bore} mm, ID {2e3*g['r']:.1f} mm (offset {1e3*g['e']:.1f} mm), "
            f"length {1e3*g['L']:.0f} mm, {N} vanes, inlet {t[0]:.0f}-{t[1]:.0f}, outlet {t[2]:.0f}-{t[3]:.0f} deg; "
            f"vane margin {margin(bore, ecc):+.1f} mm, web {pv.web(N, stage, dims(bore, ecc, cc)):.1f} mm")


def main():
    here = os.path.dirname(os.path.abspath(__file__)); t0 = time.time(); n_run = 0
    opts = {s: list(itertools.product(BORE[s], ECCS, NVS, ICS[s])) for s in "HL"}
    groups = [g for g in itertools.product(DISP["H"], DISP["L"], GSW)
              if any(fits("H", o, g[0]) for o in opts["H"]) and any(fits("L", o, g[1]) for o in opts["L"])]
    start = dict(H=(BORE["H"][1], ECCS[1], 8, ICS["H"][1]), L=(BORE["L"][1], ECCS[1], 8, ICS["L"][1]))
    best = {g: dict(start) for g in groups}
    score = {}
    last = {}
    for p in (1, 2):
        for stage in "HL":
            rows, tag = [], []
            for g in groups:
                ch, cl, G = g
                for o in opts[stage]:
                    if not fits(stage, o, ch if stage == "H" else cl):
                        continue
                    oh, ol = (o, best[g]["L"]) if stage == "H" else (best[g]["H"], o)
                    rows.append(row(oh, ol, ch, cl, G)); tag.append((g, o))
            r = pv.run(rows); n_run += len(rows)
            for g in groups:
                idx = [i for i, (q, _) in enumerate(tag) if q == g]
                j = idx[int(np.argmax(r["score"][idx]))]
                best[g][stage] = tag[j][1]; score[g] = float(r["score"][j])
            last[stage] = (tag, r)
            say(f"pass {p} {'HP' if stage == 'H' else 'LP'} options: {len(rows)} designs, {time.time()-t0:.0f} s elapsed, "
                f"best so far {max(score.values()):.0f} W")

    # ---- load re-pick, both friction guesses ----
    rows = [row(best[g]["H"], best[g]["L"], g[0], g[1], g[2], RL, mode) for g in groups for mode in ("scaled", "flat") for RL in pv.RLS]
    key = [(g, mode) for g in groups for mode in ("scaled", "flat") for RL in pv.RLS]
    r = pv.run(rows); n_run += len(rows)
    res = {}
    for g in groups:
        for mode in ("scaled", "flat"):
            idx = [i for i, k in enumerate(key) if k == (g, mode)]
            j = idx[int(np.argmax(r["score"][idx]))]
            res[g, mode] = dict(avg=float(r["avg"][j]), peak=float(r["peak"][j]), RL=rows[j][4], E=float(r["E"][j]),
                                rg=float(r["rg"][j]), I=float(r["Imax"][j]), ok=bool(r["ok"][j]))

    say(f"\n{n_run} designs in {time.time()-t0:.0f} s. Only buildable designs counted. Current design for reference: "
        f"16/44 cc, OD 36/51 mm, offset 0.15, 8/8 vanes -> 167 W avg, 249 W peak.")
    for mode, label in (("scaled", "friction grows with vane count (GUESS)"), ("flat", "friction 0.70")):
        say(f"\n  Best 30 s average W by displacement (best gear, load, bore, rotor, vanes, inlet close), {label}")
        say("    HP cc \\ LP cc" + "".join(f"{c:>12d}" for c in DISP["L"]))
        for ch in DISP["H"]:
            cells = []
            for cl in DISP["L"]:
                cand = [(ch, cl, G) for G in GSW if (ch, cl, G) in groups]
                if not cand:
                    cells.append("-"); continue
                g = max(cand, key=lambda g: res[g, mode]["avg"] if res[g, mode]["ok"] else -1)
                cells.append(f"{res[g, mode]['avg']:6.0f} (G {g[2]:.0f})")
            say(f"    {ch:13d}" + "".join(f"{c:>12}" for c in cells))

    say("\nTop designs (friction grows with vane count):")
    order = sorted(groups, key=lambda g: -(res[g, "scaled"]["avg"] if res[g, "scaled"]["ok"] else -1))
    for g in order[:5]:
        d, f = res[g, "scaled"], res[g, "flat"]
        say(f"  gear {g[2]:.0f}:1, {d['RL']} ohm -> avg {d['avg']:.0f} W, peak {d['peak']:.0f} W, {d['E']/1e3:.1f} kJ, gen {d['rg']:.0f} rpm, "
            f"{d['I']:.1f} A   (friction 0.70: avg {f['avg']:.0f} W, peak {f['peak']:.0f} W)")
        say("      " + describe("H", best[g]["H"], g[0])); say("      " + describe("L", best[g]["L"], g[1]))

    # ---- what each dimension is worth (last pass, 16 ohm, friction scaled) ----
    say("\nSensitivity: best average W with one value fixed (everything else free, buildable only; '-' = cannot be built)")
    marg = {}
    for stage in "HL":
        tag, rr = last[stage]
        for i, (g, o) in enumerate(tag):
            for name, v in (("bore", o[0]), ("ecc", o[1]), ("N", o[2]), ("ic", o[3]), ("cc", g[0] if stage == "H" else g[1]), ("G", g[2])):
                marg[stage, name, v] = max(marg.get((stage, name, v), -1), float(rr["score"][i]))
    labels = (("bore", "OD (bore) mm", BORE), ("ecc", "offset / housing radius", dict(H=ECCS, L=ECCS)), ("N", "vanes", dict(H=NVS, L=NVS)),
              ("ic", "inlet close deg", ICS), ("cc", "displacement cc", DISP))
    for stage in "HL":
        for name, lab, vals in labels:
            say(f"  {'HP' if stage == 'H' else 'LP'} {lab:24s}" + "".join(
                f"  {v:g}: {marg[stage, name, v]:.0f}" if (stage, name, v) in marg else f"  {v:g}: -" for v in vals[stage]))
    say("  gear ratio                 " + "".join(f"  {G:g}: {marg['L', 'G', G]:.0f}" for G in GSW))

    # ---- full port-timing sweep on the single best design ----
    g = order[0]; oh, ol = best[g]["H"], best[g]["L"]; RLb = res[g, "scaled"]["RL"]
    t = dict(H=timing("H", oh[2], oh[3]), L=timing("L", ol[2], ol[3]))
    grid = list(itertools.product(*(pv.GRIDS["H"][k] for k in pv.KEYS)))
    grid = sorted(set(grid) | {(a, c, b, d) for a in (25, 40, 55) for c in (80, 90, 95, 100, 110, 120) for b in (200,) for d in (290, 310, 330)})
    for p in (1, 2):
        for stage, o in (("H", oh), ("L", ol)):
            cand = [t[stage]] + [x for x in grid if pv.valid(o[2], x)]
            rows = [row(oh, ol, g[0], g[1], g[2], RLb, "scaled", th=x if stage == "H" else t["H"], tl=x if stage == "L" else t["L"]) for x in cand]
            r = pv.run(rows); n_run += len(rows)
            t[stage] = cand[int(np.argmax(r["score"]))]
    rows = [row(oh, ol, g[0], g[1], G, RL, mode, th=t["H"], tl=t["L"]) for mode in ("scaled", "flat") for G in (g[2] - 1, g[2], g[2] + 1) for RL in pv.RLS]
    r = pv.run(rows); n_run += len(rows)
    say(f"\nBest design after a full port-timing sweep ({n_run} designs, {time.time()-t0:.0f} s total):")
    say("  " + describe("H", oh, g[0], t["H"])); say("  " + describe("L", ol, g[1], t["L"]))
    for mi, (mode, label) in enumerate((("scaled", "friction grows with vane count"), ("flat", "friction 0.70"))):
        idx = list(range(mi * 9, mi * 9 + 9)); j = idx[int(np.argmax(r["score"][idx]))]
        say(f"  {label}: gear {rows[j][3]:.0f}:1, {rows[j][4]} ohm -> avg {r['avg'][j]:.0f} W, peak {r['peak'][j]:.0f} W, {r['E'][j]/1e3:.1f} kJ, "
            f"gen {r['rg'][j]:.0f} rpm, {r['Imax'][j]:.1f} A, tip {r['tip'][j]:.0f} m/s")

    os.makedirs(os.path.join(here, "results"), exist_ok=True)
    with open(os.path.join(here, "results", TAG + ".csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["HP_cc", "LP_cc", "gear", "HP_OD_mm", "HP_offset_ratio", "HP_vanes", "HP_inlet_close", "LP_OD_mm", "LP_offset_ratio",
                    "LP_vanes", "LP_inlet_close", "RL_scaled", "avg_scaled", "peak_scaled", "RL_flat", "avg_flat", "peak_flat"])
        for q in groups:
            s, f = res[q, "scaled"], res[q, "flat"]
            w.writerow([*q, *best[q]["H"], *best[q]["L"], s["RL"], round(s["avg"], 1), round(s["peak"], 1), f["RL"], round(f["avg"], 1), round(f["peak"], 1)])
    with open(os.path.join(here, "results", TAG + ".txt"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")

    fig, ax = plt.subplots(2, 3, figsize=(17, 9))
    M = np.array([[max([res[(ch, cl, G), "scaled"]["avg"] for G in GSW if (ch, cl, G) in groups] or [0]) for cl in DISP["L"]] for ch in DISP["H"]])
    a = ax[0, 0]; im = a.imshow(M, origin="lower", aspect="auto", cmap="viridis")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            a.text(j, i, f"{M[i, j]:.0f}", ha="center", va="center", color="w" if M[i, j] < M.mean() else "k")
    a.set(xticks=range(3), xticklabels=DISP["L"], yticks=range(3), yticklabels=DISP["H"], xlabel="LP cc/rev", ylabel="HP cc/rev",
          title="Best average W by displacement"); fig.colorbar(im, ax=a)
    for a, (name, lab, vals) in zip(ax.flat[1:], labels[:4] + (("G", "gear ratio", dict(H=GSW, L=GSW)),)):
        for stage, c in (("H", "C0"), ("L", "C1")):
            if name == "G" and stage == "H":
                continue
            xs = [v for v in vals[stage] if marg.get((stage, name, v), -1) > 0]
            a.plot(xs, [marg[stage, name, v] for v in xs], "o-", color=c, label="LP" if stage == "L" else "HP")
        a.set(title=lab, xlabel=lab, ylabel="best 30 s average W"); a.grid(alpha=0.3)
        if name != "G":
            a.legend()
    fig.suptitle("Compound vane geometry sweep (coarse, buildable designs only, measured supply, friction grows with vane count)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(here, "results", TAG + ".png"), dpi=110)


if __name__ == "__main__":
    main()
