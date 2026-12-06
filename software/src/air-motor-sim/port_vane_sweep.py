#!/usr/bin/env python3
"""
Compound rotary vane only: vane count and port timing sweep (BROAD first pass).

Question: best number of vanes, and where the inlet and outlet ports should start and stop
(angles from the seal line) on the HP and the LP stage.

Angles: degrees from the SEAL LINE (where the rotor almost touches the housing), measured
in the direction of rotation. 0 = seal, 180 = widest point of the crescent.
Each stage has four port edges:
    io  inlet opens      ic  inlet closes      eo  outlet opens      ec  outlet closes
A cell (the pocket between two vanes, N vanes -> cell width b = 360/N) is connected to a
port whenever any part of it overlaps the port, so with the cell CENTRE at angle th:
    th = io - b/2   leading vane uncovers the inlet     -> filling starts
    th = ic + b/2   trailing vane covers the inlet      -> cutoff, air expands
    th = eo - b/2   leading vane uncovers the outlet    -> blowdown to back pressure
    th = ec + b/2   trailing vane covers the outlet     -> trapped air is recompressed
Per cell and rev (adiabatic, k = 1.4), with V the cell volume at those four points:
    work  = p_in (V_ic - V_io) + (p_in V_ic - p_e V_eo)/(k-1)        fill + expansion
          + p_out (V_ec - V_eo) + (p_out V_ec - p_r V_io)/(k-1)      exhaust + recompression
    p_e = p_in (V_ic/V_eo)^k,  p_r = p_out (V_ec/V_io)^k
    air   = (p_in V_ic - p_r V_io) / (R T)
Both are linear in p_in and p_out, so compound_fast.simulate runs them unchanged. With
io = b/2, eo = 180 + b/2, ec = 360 - b/2 this is exactly vane_motor.coeffs (checked below).
Timing must keep a vane between the ports: eo - ic >= b and (360 - ec) + io >= b.

Port areas now follow the timing (0.7 x crescent area between the port edges, x2 faces, Cd 0.7):
    HP inlet  = HP kidney io..ic
    transfer  = HP outlet kidney eo..ec in series with LP inlet kidney io..ic
    LP outlet = LP kidney eo..ec to atmosphere (new: compound_fast.lp_back)

Vane count N changes: cell width (so cutoff and expansion ratio for a given port), the leak
area formula of vane_motor (2L + 8e + 4 r b), friction and whether the rotor can be slotted.
GUESSES (change here):
    friction  eta = 1 - 0.30 (0.5 + 0.5 N/6): half the 30% loss is fixed (bearings, end
              faces), half scales with vane count; 0.70 at N = 6 as before. Results are
              also given with eta = 0.70 for every N, because this guess decides N.
    slots     vane 3 mm thick; rotor web between slots at the slot bottom must be >= 1.5 mm.
Not modelled: vane thickness taking cell volume, port opening gradually, several vanes in
series cutting leakage, the seal line splitting the cell that straddles it.

Fixed (best buildable from compound_fast.py): size x0.75 (16/44 cc), offset 0.15, ports on
both faces, leak gap 0.03 mm, 15 gal tank from 121 psig + 25 ft hose, Baldor 2 hp.
Gear 5:1 and 16 ohm during the timing sweep; gear and load are re-picked at the end.

Method (cheap): the stages only talk through the interstage pressure, so instead of the full
HP x LP cross (about 100,000 designs per pass) sweep HP timing with LP held, then LP timing
with the best HP, twice. About 4,000 designs, ~1.5 minutes on one core.

Run from this folder:  py port_vane_sweep.py           broad: 4-12 vanes, 15-25 deg steps (~45 s)
                       py port_vane_sweep.py --fine    6-9 vanes, inlet close in 5 deg steps (~1.5 min)
Both also cross HP inlet close x LP inlet close (the two edges that matter) at the end.
Writes results/port_vane_sweep[_fine].txt, .csv, .png
"""
import csv, itertools, math, os, sys, time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import vane_motor as vm
import compound_ported as cp
import compound_fast as cf
from supply import K

SIZE, ECC, FACES, GAP = 0.75, 0.15, 2, 0.03e-3
G0, RL0 = 5.0, 16
FINE = "--fine" in sys.argv
if FINE:   # second pass: around the broad optimum (8 vanes, HP inlet close ~110, LP ~90), grid widened where the broad best sat on an edge
    NVS = (6, 7, 8, 9)
    _g = dict(io=(10, 25, 40, 55, 70), eo=(190, 200, 210, 220), ec=(270, 290, 310, 330, 350))
    GRIDS = dict(H=dict(_g, ic=(95, 100, 105, 110, 115, 120, 125)), L=dict(_g, ic=(75, 80, 85, 90, 95, 100, 105)))
    IC0 = dict(H=110, L=90)
else:
    NVS = (4, 6, 8, 10, 12)
    _g = dict(io=(10, 25, 40, 55), ic=(50, 70, 90, 110, 130), eo=(180, 200, 220, 240), ec=(290, 310, 330, 350))
    GRIDS = dict(H=_g, L=_g)
    IC0 = dict(H=80, L=60)                   # starting inlet-close angle (about the old 70% / 50% cutoff at N = 6)
TAG = "port_vane_sweep_fine" if FINE else "port_vane_sweep"
GS, RLS = (3.0, 4.0, 5.0, 6.0), (12, 16, 20)  # re-picked for the best timing of each N
VANE_T, WEB_MIN = 3.0e-3, 1.5e-3             # GUESS
KEYS = ("io", "ic", "eo", "ec")
_GEO, _ST = {}, {}
OUT = []


def say(s=""):
    print(s); OUT.append(s)


def eta_mech(N, mode="scaled"):
    return vm.ETA_MECH if mode == "flat" else 1 - (1 - vm.ETA_MECH) * (0.5 + 0.5 * N / 6)


def geometry(stage, N, dims=None):
    """offset-circle geometry for N vanes; length set so N (Vmax - Vmin) = the stage displacement.
    dims = (housing radius m, offset / housing radius, displacement m3) overrides the fixed design (geometry_sweep.py)."""
    if (stage, N, dims) in _GEO:
        return _GEO[stage, N, dims]
    Rh, ecc, disp = dims or ((0.020 if stage == "H" else 0.028) * SIZE ** (1 / 3), ECC,
                             (cp.DISP_HP if stage == "H" else cp.DISP_LP) * SIZE)
    e = ecc * Rh; r = Rh - e; b = 2 * math.pi / N
    phi = np.linspace(0, 2 * math.pi, 3601)                 # phi from the seal line
    rho = -e * np.cos(phi) + np.sqrt(Rh ** 2 - (e * np.sin(phi)) ** 2)
    dA = 0.5 * (rho ** 2 - r ** 2)
    cum = np.concatenate([[0], np.cumsum(0.5 * (dA[1:] + dA[:-1]) * np.diff(phi))])
    F = lambda x: np.interp(x % (2 * math.pi), phi, cum) + cum[-1] * np.floor(x / (2 * math.pi))
    cell = lambda th: F(th + b / 2) - F(th - b / 2)         # area of the cell centred at th (rad)
    L = disp / (N * (cell(math.pi) - cell(0.0)))
    kid = lambda a0, a1: 0.7 * (F(math.radians(a1)) - F(math.radians(a0)))
    g = dict(Rh=Rh, e=e, r=r, L=L, b=b, V=lambda deg: L * cell(math.radians(deg)), kidney=kid,
             vmin=L * cell(0.0), vmax=L * cell(math.pi), tip_r=r + 2 * e,
             a_leak=GAP * (2 * L + 8 * e + 4 * r * b))
    _GEO[stage, N, dims] = g
    return g


def stage_coeffs(stage, N, t, dims=None):
    """(A, B, MI, MC): work/rev = A p_in - B p_out, air/rev = (MI p_in - MC p_out)/(R T)"""
    key = (stage, N, t, dims)
    if key not in _ST:
        g = geometry(stage, N, dims); hb = 180.0 / N; io, ic, eo, ec = t
        Vio, Vic, Veo, Vec = g["V"](io - hb), g["V"](ic + hb), g["V"](eo - hb), g["V"](ec + hb)
        A = N * ((Vic - Vio) + Vic * (1 - (Vic / Veo) ** (K - 1)) / (K - 1))
        B = N * ((Veo - Vec) - Vec * (1 - (Vec / Vio) ** (K - 1)) / (K - 1))
        _ST[key] = (A, B, N * Vic, N * Vio * (Vec / Vio) ** K, Veo / Vic)
    return _ST[key]


def valid(N, t):
    io, ic, eo, ec = t; b = 360.0 / N
    return io < ic and eo - ic >= b - 1e-9 and eo < ec and (360 - ec) + io >= b - 1e-9


def natural(N, stage):
    hb = 180.0 / N
    return (hb, IC0[stage], 180 + hb, 360 - hb)


def web(N, stage="H", dims=None):
    """rotor web between vane slots at the slot bottom, mm (default HP rotor, the smaller one)"""
    g = geometry(stage, N, dims)
    rb = g["r"] - 2 * g["e"] / (1 - cf.RETAIN)
    return (2 * math.pi * rb / N - VANE_T) * 1e3


def build(rows, legacy_ports=False):
    """rows: (N, hp timing, lp timing, G, RL, friction mode) -> design table for cf.simulate.
    N is one vane count for both stages, or (N_HP, N_LP) (mixed_vane_sweep.py); friction then uses their mean."""
    cols = {k: [] for k in ("AH", "BH", "MIH", "MCH", "AL", "BL", "MIL", "MCL", "LKH", "LKL", "AIN", "AX", "AEX",
                            "TIP", "G", "RL", "geta", "eta")}
    for row in rows:
        N, th, tl, G, RL, mode = row[:6]
        dh, dl = row[6] if len(row) > 6 else (None, None)      # optional per-stage dims (geometry_sweep.py)
        NH, NL = N if isinstance(N, tuple) else (N, N)
        gh, gl = geometry("H", NH, dh), geometry("L", NL, dl)
        for k, v in zip(("AH", "BH", "MIH", "MCH"), stage_coeffs("H", NH, th, dh)): cols[k].append(v)
        for k, v in zip(("AL", "BL", "MIL", "MCL"), stage_coeffs("L", NL, tl, dl)): cols[k].append(v)
        cols["LKH"].append(gh["a_leak"]); cols["LKL"].append(gl["a_leak"]); cols["TIP"].append(gl["tip_r"])
        if legacy_ports:                      # compound_fast's fixed kidneys, free LP exhaust
            cols["AIN"].append(FACES * gh["kidney"](30, 90)); cols["AX"].append(FACES * gl["kidney"](30, 67.5))
        else:
            a1, a2 = FACES * gh["kidney"](th[2], th[3]), FACES * gl["kidney"](tl[0], tl[1])
            cols["AIN"].append(FACES * gh["kidney"](th[0], th[1]))
            cols["AX"].append(1 / math.sqrt(1 / a1 ** 2 + 1 / a2 ** 2))
            cols["AEX"].append(FACES * gl["kidney"](tl[2], tl[3]))
        cols["G"].append(G); cols["RL"].append(RL); cols["geta"].append(vm.gear_eta(G)); cols["eta"].append(eta_mech((NH + NL) / 2, mode))
    return {k: np.array(v, dtype=float) for k, v in cols.items() if v}


def run(rows, **kw):
    r = cf.simulate(build(rows, **kw))
    r["score"] = np.where(r["ok"], r["avg"], -1.0)
    return r


def angle_for_cutoff(stage, N, c):
    g = geometry(stage, N); hb = 180.0 / N; lo, hi = 0.0, 180.0 - hb
    tgt = g["vmin"] + c * (g["vmax"] - g["vmin"])
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if g["V"](mid + hb) < tgt else (lo, mid)
    return 0.5 * (lo + hi)


def fmt(t):
    return "/".join(f"{a:.0f}" for a in t)


def main():
    here = os.path.dirname(os.path.abspath(__file__)); t0 = time.time(); n_run = 0

    # ---- check against the existing model (N = 6, old cutoffs, old port areas) ----
    ich, icl = angle_for_cutoff("H", 6, 0.7), angle_for_cutoff("L", 6, 0.5)
    th0, tl0 = (30, ich, 210, 330), (30, icl, 210, 330)
    vm_nv = vm.NV; vm.NV = 6
    old = vm.coeffs(cp.geometry(0.020 * SIZE ** (1 / 3), ECC, cp.DISP_HP * SIZE), 0.7)
    vm.NV = vm_nv
    new = stage_coeffs("H", 6, th0)
    err = max(abs(a / b - 1) for a, b in zip(new[:4], old[:4]))
    r = run([(6, th0, tl0, G0, RL0, "flat")], legacy_ports=True)
    say("Check vs compound_fast.py (6 vanes, 70%/50% cutoff, its port areas, free LP exhaust):")
    say(f"  HP stage coefficients differ by {err:.1e}; avg {r['avg'][0]:.0f} W, peak {r['peak'][0]:.0f} W "
        f"(compound_fast.txt: 149 W avg at G 5, 20 ohm; 152 W at 16 ohm)")
    say(f"  old cutoffs as port angles: HP inlet closes {ich:.0f} deg, LP inlet closes {icl:.0f} deg from the seal")
    r = run([(6, th0, tl0, G0, RL0, "flat")])
    say(f"  same timing with ports sized from the timing + LP exhaust port: avg {r['avg'][0]:.0f} W, peak {r['peak'][0]:.0f} W\n")

    # ---- alternating HP / LP timing sweep, every vane count at once ----
    best = {N: dict(H=natural(N, "H"), L=natural(N, "L")) for N in NVS}
    grid = {st: list(itertools.product(*(GRIDS[st][k] for k in KEYS))) for st in "HL"}
    last = {}
    for p in (1, 2):
        for stage in ("H", "L"):
            rows, tag = [], []
            for N in NVS:
                for t in [best[N][stage]] + [t for t in grid[stage] if valid(N, t)]:
                    th, tl = (t, best[N]["L"]) if stage == "H" else (best[N]["H"], t)
                    rows.append((N, th, tl, G0, RL0, "scaled")); tag.append((N, t))
            r = run(rows); n_run += len(rows)
            for N in NVS:
                idx = [i for i, (n, _) in enumerate(tag) if n == N]
                j = idx[int(np.argmax(r["score"][idx]))]
                best[N][stage] = tag[j][1]
            last[stage] = (tag, r)
            say(f"pass {p} {'HP' if stage == 'H' else 'LP'} sweep: {len(rows)} designs, {time.time()-t0:.0f} s elapsed; " +
                ", ".join(f"N{N} {fmt(best[N][stage])}" for N in NVS))

    # ---- the two edges that matter, crossed: HP inlet close x LP inlet close ----
    rows = [(N, best[N]["H"][:1] + (a,) + best[N]["H"][2:], best[N]["L"][:1] + (c,) + best[N]["L"][2:], G0, RL0, "scaled")
            for N in NVS for a in GRIDS["H"]["ic"] for c in GRIDS["L"]["ic"]]
    rows = [w for w in rows if valid(w[0], w[1]) and valid(w[0], w[2])]
    r = run(rows); n_run += len(rows)
    say("\nHP inlet close x LP inlet close crossed (other edges at their best), average W:")
    for N in NVS:
        idx = [i for i, w in enumerate(rows) if w[0] == N]
        j = idx[int(np.argmax(r["score"][idx]))]
        if r["score"][j] > 0:
            best[N]["H"], best[N]["L"] = rows[j][1], rows[j][2]
        say(f"  N = {N}: best HP {rows[j][1][1]:.0f} / LP {rows[j][2][1]:.0f} -> {r['avg'][j]:.0f} W")
        say("      LP ic:" + "".join(f"{c:>6d}" for c in GRIDS["L"]["ic"]))
        for a in GRIDS["H"]["ic"]:
            d = {w[2][1]: r["score"][i] for i, w in enumerate(rows) if w[0] == N and w[1][1] == a}
            say(f"   HP ic {a:3d}" + "".join(f"{d[c]:6.0f}" if c in d else f"{'-':>6}" for c in GRIDS["L"]["ic"]))

    # ---- gear / load re-pick for the best timing of each N, both friction guesses ----
    rows = [(N, best[N]["H"], best[N]["L"], G, RL, mode) for N in NVS for mode in ("scaled", "flat") for G in GS for RL in RLS]
    r = run(rows); n_run += len(rows)
    say(f"\n{n_run} designs in {time.time()-t0:.0f} s. Angles are degrees from the seal line, in the direction of rotation.")
    say("Best timing per vane count (inlet opens/closes, outlet opens/closes), gear and load re-picked:")
    final = {}
    for mode, label in (("scaled", "friction grows with vane count (GUESS)"), ("flat", "friction 0.70 for every N")):
        say(f"\n  {label}")
        say(f"  {'N':>3} {'eta':>5} {'HP io/ic/eo/ec':>16} {'LP io/ic/eo/ec':>16} {'HP exp':>6} {'LP exp':>6} {'G':>3} {'RL':>3} "
            f"{'avg W':>6} {'peak W':>6} {'kJ':>5} {'gen rpm':>7} {'A':>5} {'web mm':>6}")
        for N in NVS:
            idx = [i for i, row in enumerate(rows) if row[0] == N and row[5] == mode]
            j = idx[int(np.argmax(r["score"][idx]))]
            final[N, mode] = dict(avg=r["avg"][j], peak=r["peak"][j], G=rows[j][3], RL=rows[j][4])
            xh, xl = stage_coeffs("H", N, best[N]["H"])[4], stage_coeffs("L", N, best[N]["L"])[4]
            say(f"  {N:3d} {eta_mech(N, mode):5.2f} {fmt(best[N]['H']):>16} {fmt(best[N]['L']):>16} {xh:6.2f} {xl:6.2f} "
                f"{rows[j][3]:3.0f} {rows[j][4]:3d} {r['avg'][j]:6.0f} {r['peak'][j]:6.0f} {r['E'][j]/1e3:5.1f} "
                f"{r['rg'][j]:7.0f} {r['Imax'][j]:5.1f} {web(N):6.1f}{'' if web(N) >= WEB_MIN*1e3 else '  (web too thin)'}")
    say(f"\n  HP/LP exp = volume at outlet opening / volume at cutoff. web = rotor material between {VANE_T*1e3:.0f} mm vane "
        f"slots at the slot bottom (HP rotor), needs >= {WEB_MIN*1e3:.1f} mm.")

    # ---- how much each port edge matters (pass 2, G 5 / 16 ohm, friction scaled) ----
    say("\nSensitivity: best average W with one port edge fixed (other three edges of that stage free, other stage at its best)")
    marg, out_rows = {}, []
    for stage in ("H", "L"):
        tag, rr = last[stage]
        for i, (N, t) in enumerate(tag):
            out_rows.append(dict(stage="HP" if stage == "H" else "LP", N=N, io=t[0], ic=t[1], eo=t[2], ec=t[3],
                                 avg=round(float(rr["avg"][i]), 1), peak=round(float(rr["peak"][i]), 1), ok=bool(rr["ok"][i])))
            for k, a in zip(KEYS, t):
                if a in GRIDS[stage][k]:
                    marg[stage, N, k, a] = max(marg.get((stage, N, k, a), -1), float(rr["score"][i]))
        for k, name in zip(KEYS, ("inlet opens", "inlet closes", "outlet opens", "outlet closes")):
            say(f"  {'HP' if stage == 'H' else 'LP'} {name:13s} at " + "".join(f"{a:>6d}" for a in GRIDS[stage][k]) + " deg")
            for N in NVS:
                say(f"      N = {N:2d}              " + "".join(
                    f"{marg[stage, N, k, a]:6.0f}" if (stage, N, k, a) in marg else f"{'-':>6}" for a in GRIDS[stage][k]))

    os.makedirs(os.path.join(here, "results"), exist_ok=True)
    with open(os.path.join(here, "results", TAG + ".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0])); w.writeheader(); w.writerows(out_rows)
    with open(os.path.join(here, "results", TAG + ".txt"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")

    fig, ax = plt.subplots(2, 5, figsize=(22, 8))
    for i, stage in enumerate(("H", "L")):
        for j, (k, name) in enumerate(zip(KEYS, ("inlet opens", "inlet closes", "outlet opens", "outlet closes"))):
            a = ax[i, j]
            for c, N in enumerate(NVS):
                xs = [x for x in GRIDS[stage][k] if (stage, N, k, x) in marg]
                a.plot(xs, [marg[stage, N, k, x] for x in xs], marker="o", color=f"C{c}", label=f"{N} vanes")
            a.set(title=f"{'HP' if stage == 'H' else 'LP'} {name}", xlabel="deg from seal line", ylabel="best 30 s average W")
            a.grid(alpha=0.3)
        a = ax[i, 4]
        if i == 0:
            for mode, ls, lab in (("scaled", "o-", "friction grows with N (GUESS)"), ("flat", "s--", "friction 0.70 for all N")):
                a.plot(NVS, [final[N, mode]["avg"] for N in NVS], ls, label="avg, " + lab)
                a.plot(NVS, [final[N, mode]["peak"] for N in NVS], ls, alpha=0.5, label="peak, " + lab)
            a.set(title="Best timing per vane count", xlabel="number of vanes", ylabel="W"); a.legend(fontsize=7)
        else:
            a.bar([str(N) for N in NVS], [web(N) for N in NVS]); a.axhline(WEB_MIN * 1e3, color="k", ls="--")
            a.set(title="Rotor web between slots (HP)", xlabel="number of vanes", ylabel="mm")
        a.grid(alpha=0.3)
    ax[0, 0].legend(fontsize=8)
    fig.suptitle(f"Compound vane x0.75 (16/44 cc), offset 0.15, gap 0.03 mm, measured supply: port timing and vane count ({'fine' if FINE else 'broad'} sweep, G 5, 16 ohm)")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(here, "results", TAG + ".png"), dpi=110)


if __name__ == "__main__":
    main()
