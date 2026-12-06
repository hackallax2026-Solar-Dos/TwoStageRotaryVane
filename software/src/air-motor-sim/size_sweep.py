#!/usr/bin/env python3
"""
Compound rotary vane: how SIZE changes the total energy delivered in the 30 s run.

Swept directly in build dimensions, per stage (8 vanes on both rotors, fixed):
    OD      housing bore diameter
    ID      rotor diameter (through the offset ratio; offset = (OD - ID) / 2)
    length  axial length of rotor and vanes (the "vane size"; displacement follows from OD, ID, length)
    inlet   inlet port arc: opens at 25 (HP) / 55 (LP) deg, close angle swept
plus the gear ratio; load 16 ohm in the sweep, re-picked at the end.
Outlet ports fixed at HP 200-330, LP 200-290 deg (flat within ~3 W, port_vane_sweep.py).

Result is the electrical energy into the load over 30 s, kJ (= average W x 30 / 1000).
Only buildable designs count (vane retention and slot web, same GUESSES as geometry_sweep.py).
Friction: port_vane_sweep.eta_mech (0.65 at 8 vanes); it does not depend on rotor size.

Method: start at the recommended design; for each gear sweep all HP options with LP held,
then all LP options with the best HP, three times. Then cross HP length x LP length in full
(the two that set displacement) with everything else at its best.
About 8,000 designs, ~2.5 minutes on one core.

Run from this folder:  py size_sweep.py
Writes results/size_sweep.txt, .csv, .png
"""
import csv, itertools, os, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import port_vane_sweep as pv
import geometry_sweep as gs

N = 8
BORE = dict(H=(36, 40, 44, 48, 54), L=(51, 56, 62, 68, 76))          # mm
ECCS = dict(H=(0.10, 0.12, 0.14, 0.16), L=(0.11, 0.14, 0.17, 0.19))  # offset / housing radius
LEN = dict(H=(10, 14, 19, 25, 32), L=(12, 17, 22, 28, 36))           # mm
ICS = dict(H=(95, 105, 115, 125), L=(80, 90, 100, 110))              # inlet close, deg from the seal line
GSW, RL0 = (3.0, 4.0, 5.0), 16
START = dict(H=(44, 0.14, 19, 115), L=(62, 0.17, 22, 90))
NAMES = (("bore", "OD (bore), mm"), ("ecc", "offset ratio"), ("len", "length, mm"), ("ic", "inlet close, deg"))
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def dims(stage, o):
    """(Rh, ecc, displacement) for an option (bore mm, ecc, length mm, inlet close)"""
    bore, ecc, L, _ = o
    ref = pv.geometry(stage, N, (bore * 0.5e-3, ecc, 1e-6))["L"]      # length that gives 1 cc
    return (bore * 0.5e-3, ecc, 1e-6 * L * 1e-3 / ref)


def cc(stage, o):
    return dims(stage, o)[2] * 1e6


def fits(stage, o):
    return gs.margin(o[0], o[1]) >= 0 and pv.web(N, stage, dims(stage, o)) >= pv.WEB_MIN * 1e3


def row(oh, ol, G, RL=RL0, mode="scaled"):
    return ((N, N), gs.timing("H", N, oh[3]), gs.timing("L", N, ol[3]), G, RL, mode, (dims("H", oh), dims("L", ol)))


def describe(stage, o):
    g = pv.geometry(stage, N, dims(stage, o)); t = gs.timing(stage, N, o[3])
    return (f"{'HP' if stage == 'H' else 'LP'}: OD {o[0]} mm, ID {2e3*g['r']:.1f} mm (offset {1e3*g['e']:.1f} mm), length {o[2]} mm "
            f"-> {cc(stage, o):.0f} cc/rev, inlet {t[0]:.0f}-{t[1]:.0f} deg ({t[1]-t[0]:.0f} deg arc, "
            f"{2*g['kidney'](t[0], t[1])*1e6:.0f} mm2 both faces), outlet {t[2]:.0f}-{t[3]:.0f} deg")


def main():
    here = os.path.dirname(os.path.abspath(__file__)); t0 = time.time(); n_run = 0
    opts = {s: [o for o in itertools.product(BORE[s], ECCS[s], LEN[s], ICS[s]) if fits(s, o)] for s in "HL"}
    best = {G: dict(START) for G in GSW}
    last = {}
    for p in (1, 2, 3):
        for stage in "HL":
            rows, tag = [], []
            for G in GSW:
                for o in opts[stage]:
                    oh, ol = (o, best[G]["L"]) if stage == "H" else (best[G]["H"], o)
                    rows.append(row(oh, ol, G)); tag.append((G, o))
            r = pv.run(rows); n_run += len(rows)
            for G in GSW:
                idx = [i for i, (g, _) in enumerate(tag) if g == G]
                best[G][stage] = tag[idx[int(np.argmax(r["score"][idx]))]][1]
            last[stage] = (tag, r)
            say(f"pass {p} {'HP' if stage == 'H' else 'LP'}: {len(rows)} designs, {time.time()-t0:.0f} s elapsed, "
                f"best so far {r['score'].max()*30/1e3:.2f} kJ")

    # ---- gear and load re-pick ----
    rows = [row(best[G]["H"], best[G]["L"], G, RL, mode) for G in GSW for mode in ("scaled", "flat") for RL in pv.RLS]
    r = pv.run(rows); n_run += len(rows)
    pick = {}
    for mi, mode in enumerate(("scaled", "flat")):
        idx = [i for i, w in enumerate(rows) if w[5] == mode]
        pick[mode] = idx[int(np.argmax(r["score"][idx]))]
    j = pick["scaled"]; Gb = rows[j][3]; RLb = rows[j][4]; oh, ol = best[Gb]["H"], best[Gb]["L"]
    say(f"\n{n_run} designs in {time.time()-t0:.0f} s. Energy = electrical energy into the load over the 30 s run. 8 vanes on both rotors.")
    say("\nBest size found:")
    say("  " + describe("H", oh)); say("  " + describe("L", ol))
    say(f"  gear {Gb:.0f}:1, {RLb} ohm -> {r['E'][j]/1e3:.2f} kJ in 30 s (avg {r['avg'][j]:.0f} W, peak {r['peak'][j]:.0f} W), "
        f"gen {r['rg'][j]:.0f} rpm, {r['Imax'][j]:.1f} A")
    k = pick["flat"]
    say(f"  with friction 0.70: gear {rows[k][3]:.0f}:1, {rows[k][4]} ohm -> {r['E'][k]/1e3:.2f} kJ (avg {r['avg'][k]:.0f} W, peak {r['peak'][k]:.0f} W)")

    # ---- what each dimension is worth, in kJ ----
    say("\nEnergy in 30 s (kJ) with one dimension fixed, everything else on that stage free (other stage at its best, best gear):")
    marg = {}
    for stage in "HL":
        tag, rr = last[stage]
        for i, (G, o) in enumerate(tag):
            e = float(rr["score"][i]) * 30 / 1e3
            for (name, _), v in zip(NAMES, o):
                marg[stage, name, v] = max(marg.get((stage, name, v), -1), e)
            marg[stage, "G", G] = max(marg.get((stage, "G", G), -1), e)
            marg[stage, "cc", round(cc(stage, o))] = max(marg.get((stage, "cc", round(cc(stage, o))), -1), e)
    vals = dict(bore=BORE, ecc=ECCS, len=LEN, ic=ICS)
    for stage in "HL":
        for name, lab in NAMES:
            say(f"  {'HP' if stage == 'H' else 'LP'} {lab:18s}" + "".join(
                f"   {v:g}: {marg[stage, name, v]:.2f}" if (stage, name, v) in marg else f"   {v:g}: -" for v in vals[name][stage]))
    say("  gear ratio            " + "".join(f"   {G:g}: {marg['L', 'G', G]:.2f}" for G in GSW))

    # ---- displacement: HP length x LP length crossed in full ----
    rows = [row(oh[:2] + (lh,) + oh[3:], ol[:2] + (ll,) + ol[3:], G, RLb) for lh in LEN["H"] for ll in LEN["L"] for G in GSW]
    r2 = pv.run(rows); n_run += len(rows)
    E = (r2["score"] * 30 / 1e3).reshape(len(LEN["H"]), len(LEN["L"]), len(GSW)); Gi = E.argmax(2); M = E.max(2)
    say(f"\nEnergy (kJ) vs rotor length = displacement, other dimensions at the best, {RLb} ohm, best gear in brackets:")
    say("   HP length (cc) \\ LP length (cc)" + "".join(f"{l:>5d} ({cc('L', ol[:2] + (l,) + ol[3:]):3.0f})" for l in LEN["L"]))
    for i, lh in enumerate(LEN["H"]):
        say(f"   {lh:9d} ({cc('H', oh[:2] + (lh,) + oh[3:]):3.0f})               " +
            "".join(f"  {M[i, k]:5.2f} [{GSW[Gi[i, k]]:.0f}]" for k in range(len(LEN["L"]))))

    os.makedirs(os.path.join(here, "results"), exist_ok=True)
    with open(os.path.join(here, "results", "size_sweep.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["stage_swept", "gear", "OD_mm", "offset_ratio", "ID_mm", "length_mm", "cc_per_rev", "inlet_close_deg", "energy_kJ", "avg_W", "peak_W", "within_limits"])
        for stage in "HL":
            tag, rr = last[stage]
            for i, (G, o) in enumerate(tag):
                w.writerow(["HP" if stage == "H" else "LP", G, o[0], o[1], round(o[0] * (1 - o[1]), 1), o[2], round(cc(stage, o), 1), o[3],
                            round(float(rr["E"][i]) / 1e3, 3), round(float(rr["avg"][i]), 1), round(float(rr["peak"][i]), 1), bool(rr["ok"][i])])
    with open(os.path.join(here, "results", "size_sweep.txt"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")

    fig, ax = plt.subplots(2, 3, figsize=(17, 9))
    for a, (name, lab) in zip(ax.flat, NAMES):
        for stage, c in (("H", "C0"), ("L", "C1")):
            xs = [v for v in vals[name][stage] if marg.get((stage, name, v), -1) > 0]
            a.plot(xs, [marg[stage, name, v] for v in xs], "o-", color=c, label="HP" if stage == "H" else "LP")
        a.set(title=lab, xlabel=lab, ylabel="energy in 30 s, kJ"); a.grid(alpha=0.3); a.legend()
    a = ax[1, 1]
    for stage, c in (("H", "C0"), ("L", "C1")):
        pts = sorted((k[2], v) for k, v in marg.items() if k[0] == stage and k[1] == "cc" and v > 0)
        a.plot([p[0] for p in pts], [p[1] for p in pts], ".", color=c, label="HP" if stage == "H" else "LP")
    a.set(title="displacement (every OD, ID, length combination)", xlabel="cc per rev", ylabel="energy in 30 s, kJ"); a.grid(alpha=0.3); a.legend()
    a = ax[1, 2]; im = a.imshow(M, origin="lower", aspect="auto", cmap="viridis")
    for i in range(M.shape[0]):
        for k in range(M.shape[1]):
            a.text(k, i, f"{M[i, k]:.2f}", ha="center", va="center", color="w" if M[i, k] < M.mean() else "k")
    a.set(xticks=range(len(LEN["L"])), xticklabels=LEN["L"], yticks=range(len(LEN["H"])), yticklabels=LEN["H"],
          xlabel="LP length, mm", ylabel="HP length, mm", title="energy, kJ: HP length x LP length"); fig.colorbar(im, ax=a)
    fig.suptitle("Compound vane, 8/8 vanes: total energy in the 30 s run vs size (buildable designs, measured supply)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(here, "results", "size_sweep.png"), dpi=110)


if __name__ == "__main__":
    main()
