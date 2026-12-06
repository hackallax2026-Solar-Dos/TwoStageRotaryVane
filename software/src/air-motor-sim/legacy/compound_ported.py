#!/usr/bin/env python3
"""
Final compound vane design with REAL PORT AREAS and the shared transfer hole.

Geometry (from compound_vane.py best design):
  HP 22 cc/rev: housing 40 mm bore x 30 mm, offset 3.0 mm, inlet close 70% (port 30-90 deg)
  LP 59 cc/rev: housing 56 mm bore x 42 mm, offset 4.2 mm, inlet close 50% (port 30-67.5 deg)
  Both on one shaft, 4:1 spur stage (96%) to the Baldor 2 hp.
  Middle plate: HP exhaust kidney (210-320 deg, HP frame) -> through-hole -> LP inlet
  kidney. The LP housing is clocked 200 deg so its inlet (230-267.5 deg in the HP frame)
  sits inside the HP exhaust arc. Interstage volume is negligible.

Port areas: a kidney in an end plate can only use the crescent between rotor and housing
at those angles, minus ~30% for land around vane slots. Computed from the geometry:
  HP inlet kidney  (30-90 deg)   18.5 mm2 per face
  LP inlet kidney  (30-67.5 deg) 14.7 mm2 per face   <- sets the transfer-hole size
  HP exhaust kidney (210-320)    77.6 mm2,  LP exhaust 152 mm2 (not restrictive)
  (for scale: the hose + QD equivalent orifice is 20.3 mm2)
Each port is a steady orifice, Cd 0.7 (GUESS). Real cell filling at ~1,100 cell
passes per second is worse than steady flow, so treat this as optimistic.

Cases
  ideal     : no port losses (what compound_vane.py assumed)
  one-face  : HP inlet 18.5 mm2, transfer 14.7 mm2 (kidneys on one face only)
  two-face  : HP inlet 37 mm2 (kidneys in both HP end faces), transfer 29.4 mm2
              (LP inlet kidney on the middle plate plus a matching kidney fed through
              the LP housing wall or outer plate)

Solver, each time step: for a trial air flow m, walk the chain
  hose (tank -> regulator) -> HP inlet port -> HP cells (exhaust back pressure P1)
  -> transfer hole (P1 -> P2) -> LP cells -> atmosphere
and bisect on m until the HP cells pass exactly m. Shaft speed comes from the torque
balance with the generator (fixed-point, warm-started).
"""
import math, os, itertools, sys
from multiprocessing import Pool
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import vane_motor as vm
from optimize_run import orifice, R, K, PSI

PA, CV, CP = vm.PA, vm.CV, vm.CP
CDP = 0.7
DISP_HP, DISP_LP = 21.6e-6, 59.2e-6     # held fixed while the offset changes (length adjusts)
_GEO = {}


def geometry(Rh, ecc, disp):
    """vane_motor.geometry with a chosen offset; axial length set to keep displacement fixed"""
    e = ecc * Rh; r = Rh - e; beta = 2 * math.pi / vm.NV
    phi = np.linspace(0, 2 * math.pi, 3601)
    rho = e * np.cos(phi) + np.sqrt(Rh ** 2 - (e * np.sin(phi)) ** 2)
    dA = 0.5 * (rho ** 2 - r ** 2)
    cum = np.concatenate([[0], np.cumsum(0.5 * (dA[1:] + dA[:-1]) * np.diff(phi))])
    f = lambda x: np.interp(x % (2 * math.pi), phi, cum) + cum[-1] * np.floor(x / (2 * math.pi))
    cell = lambda c: f(c + beta / 2) - f(c - beta / 2)
    L = disp / (vm.NV * (cell(0) - cell(math.pi)))
    vmax, vmin = L * cell(0), L * cell(math.pi)
    def kidney(a0, a1, frac=0.7):
        psi = np.radians(np.linspace(a0, a1, 400)); ph = math.pi - psi
        rr = e * np.cos(ph) + np.sqrt(Rh ** 2 - (e * np.sin(ph)) ** 2)
        return frac * np.trapezoid(0.5 * (rr ** 2 - r ** 2), psi)
    return dict(Rh=Rh, e=e, r=r, L=L, vmax=vmax, vmin=vmin, vs=vmax - vmin, disp=vm.NV * (vmax - vmin),
                tip_r=r + 2 * e, a_leak=vm.GAP * (2 * L + 8 * e + 4 * r * beta), kidney=kidney)


def setup(ecc):
    if ecc not in _GEO:
        gh, gl = geometry(0.020, ecc, DISP_HP), geometry(0.028, ecc, DISP_LP)
        kh, kl = gh["kidney"](30, 90), gl["kidney"](30, 67.5)
        _GEO[ecc] = dict(gh=gh, gl=gl, ch=vm.coeffs(gh, 0.7), cl=vm.coeffs(gl, 0.5),
                         ports={"ideal": (None, None), "one-face": (kh, kl), "two-face": (2 * kh, 2 * kl)})
    return _GEO[ecc]


CASES = ("ideal", "one-face", "two-face")
G_DEFAULT = 4.0
DT = 0.2


def down_p(p_up, T, m, area):
    """downstream pressure that passes m through an orifice; None if m exceeds choked flow"""
    if area is None:
        return p_up
    if m >= orifice(p_up, T, PA * 0.0 + 1.0, area, CDP):
        return None
    lo, hi = 1.0, p_up
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        if orifice(p_up, T, mid, area, CDP) > m:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def up_p(p_dn, T, m, area, p_max):
    """upstream pressure needed to push m through an orifice into p_dn"""
    if area is None:
        return p_dn
    lo, hi = p_dn, p_max
    if orifice(hi, T, p_dn, area, CDP) < m:
        return None
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        if orifice(mid, T, p_dn, area, CDP) < m:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def lp_inlet_p(m, T_mid, w, p_max, geo):
    _, _, MI_L, MC_L, _ = geo["cl"]; GL = geo["gl"]
    lo, hi = PA, p_max
    f = lambda p: max(0.0, (p * MI_L - PA * MC_L) / (R * T_mid)) * w / (2 * math.pi) + orifice(p, T_mid, PA, GL["a_leak"], 0.8)
    if f(hi) < m:
        return None
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        if f(mid) < m:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def chain(p_sup, T, w, case, Tmid_guess, geo):
    """Given pressure upstream of the HP inlet port, inlet temp and shaft speed, find the
    flow and stage pressures. Returns (m, P_h, P1, P2, W_rev, T_mid) or None."""
    a_in, a_x = geo["ports"][case]
    A_H, B_H, MI_H, MC_H, _ = geo["ch"]; A_L, B_L, _, _, _ = geo["cl"]; GH = geo["gh"]
    w = max(w, 1.0)
    m_hi = orifice(p_sup, T, 1.0, a_in, CDP) if a_in else 1.0
    lo, hi = 0.0, m_hi
    best = None
    for _ in range(26):
        m = 0.5 * (lo + hi)
        ph = down_p(p_sup, T, m, a_in)
        p2 = lp_inlet_p(m, Tmid_guess, w, ph if ph else p_sup, geo) if ph else None
        p1 = up_p(p2, Tmid_guess, m, a_x, ph) if p2 else None
        if ph is None or p2 is None or p1 is None or p1 >= ph:
            hi = m
            continue
        mr_h = max(0.0, (ph * MI_H - p1 * MC_H) / (R * T))
        m_hp = mr_h * w / (2 * math.pi) + orifice(ph, T, p1, GH["a_leak"], 0.8)
        if m_hp > m:
            lo = m
        else:
            hi = m
        best = (m, ph, p1, p2, mr_h)
    if best is None:
        return None
    m, ph, p1, p2, mr_h = best
    Wh = max(0.0, A_H * ph - B_H * p1)
    Wl = max(0.0, A_L * p2 - B_L * PA)
    Tmid = max(60.0, T - Wh / max(mr_h, 1e-12) / CP)
    return m, ph, p1, p2, Wh + Wl, Tmid


def gen_speed(W, G, RL):
    tq_g = vm.ETA_MECH * vm.gear_eta(G) * W / (2 * math.pi) * G
    return max(0.0, (tq_g - vm.TDRAG) * (RL + vm.RW) / vm.KT ** 2)


def run(args, record=False):
    case, ecc, preg, G, RL = args
    geo = setup(ecc)
    Preg = preg * PSI + PA
    m_t = vm.P0 * vm.V_TANK / (R * vm.T_AMB); m0 = m_t; T = vm.T_AMB
    n = int(round(vm.DUR / DT))
    P = np.zeros(n)
    rec = {k: np.zeros(n) for k in ("pt", "psup", "ph", "p1", "p2", "rpm", "Tmid")} if record else None
    w = 8000 * math.pi / 30; Tmid = T - 50
    Imax = rg = tip = 0.0
    for i in range(n):
        pt = m_t * R * T / vm.V_TANK
        for _ in range(6 if i == 0 else 3):
            # supply pressure after hose + regulator: hose flow must equal engine flow
            lo, hi = PA, pt
            for _ in range(22):
                ps = 0.5 * (lo + hi)
                c = chain(ps, T, w, case, Tmid, geo)
                need = c[0] if c else 0.0
                if orifice(pt, T, ps, vm.A_SUP, vm.CD) > need:
                    lo = ps
                else:
                    hi = ps
            ps = min(0.5 * (lo + hi), Preg)
            c = chain(ps, T, w, case, Tmid, geo)
            if c is None:
                break
            md, ph, p1, p2, W, Tmid = c
            wg = gen_speed(W, G, RL)
            w = 0.5 * w + 0.5 * max(wg * G, 1.0)
        wg = w / G
        md = min(md, m_t / DT)
        I = vm.KT * wg / (RL + vm.RW)
        P[i] = I * I * RL
        Imax = max(Imax, I); rg = max(rg, wg * 30 / math.pi); tip = max(tip, w * geo["gl"]["tip_r"])
        if record:
            for k, v in (("pt", pt), ("psup", ps), ("ph", ph), ("p1", p1), ("p2", p2)):
                rec[k][i] = (v - PA) / PSI
            rec["rpm"][i] = w * 30 / math.pi; rec["Tmid"][i] = Tmid - 273.15
        U = m_t * CV * T - md * CP * T * DT + vm.HA * (vm.T_AMB - T) * DT
        m_t -= md * DT; T = U / (m_t * CV)
    win = int(round(1 / DT))
    roll = np.convolve(P, np.ones(win) / win, "valid")
    out = dict(args=args, avg=P.mean(), E=P.sum() * DT, peak=roll.max(), peak_t=roll.argmax() * DT,
               Imax=Imax, rg=rg, tip=tip, ok=Imax <= vm.IMAX and rg <= vm.RPM_MAX and tip <= 50)
    if record:
        rec["t"] = np.arange(n) * DT; rec["P"] = P; out["rec"] = rec
    return out


def steady_curve(case, p_sup_psig, rpms, ecc=0.15, T=vm.T_AMB, G=G_DEFAULT):
    geo = setup(ecc)
    """shaft torque/power and best-case electrical power vs motor rpm at a fixed supply pressure"""
    ps = p_sup_psig * PSI + PA
    tq, pw, pe, rl, scfm = [], [], [], [], []
    Tmid = T - 50
    for rpm in rpms:
        w = rpm * math.pi / 30
        c = None
        for _ in range(3):
            c = chain(ps, T, w, case, Tmid, geo)
            if c is None:
                break
            Tmid = c[5]
        if c is None:
            tq.append(np.nan); pw.append(np.nan); pe.append(np.nan); rl.append(np.nan); scfm.append(np.nan); continue
        m, ph, p1, p2, W, Tmid = c
        t_s = vm.ETA_MECH * W / (2 * math.pi)
        tq.append(t_s); pw.append(t_s * w)
        wg = w / G
        t_g = t_s * G * vm.gear_eta(G)
        I = max(0.0, (t_g - vm.TDRAG) / vm.KT)
        V = vm.KT * wg - I * vm.RW
        pe.append(max(0.0, V * I)); rl.append(V / I if I > 0 else np.nan)
        scfm.append(m / vm.RHO_STD * 60 / 0.0283168)
    return map(np.array, (tq, pw, pe, rl, scfm))


ECCS = [0.15, 0.20, 0.25, 0.30]
NAMES = {"ideal": "no port losses", "one-face": "kidneys on one face (as drawn)", "two-face": "kidneys on both faces"}


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    pregs = [60, 80, 100, 125, 150, 200]
    Gs = [2.0, 3.0, 4.0]
    RLs = [16, 20, 24, 30]
    grid = [("ideal", 0.15, p, G, RL) for p in pregs for G in [3.0, 4.0, 5.0] for RL in RLs]
    grid += [(c, e, p, G, RL) for c in ("one-face", "two-face") for e in ECCS for p in pregs for G in Gs for RL in RLs]
    with Pool(4) as pool:
        res = pool.map(run, grid, chunksize=2)
    ok = [r for r in res if r["ok"]]
    print("Port areas (mm2, one face):")
    for e in ECCS:
        g = setup(e)
        print(f"  offset {e:.2f} Rh: HP e={g['gh']['e']*1e3:.1f} mm L={g['gh']['L']*1e3:.1f} mm inlet {g['ports']['one-face'][0]*1e6:5.1f} | "
              f"LP e={g['gl']['e']*1e3:.1f} mm L={g['gl']['L']*1e3:.1f} mm transfer {g['ports']['one-face'][1]*1e6:5.1f} | "
              f"vane stroke HP {2*g['gh']['e']*1e3:.1f} / LP {2*g['gl']['e']*1e3:.1f} mm")
    print("\nBest per case and offset (pressure, gear, load re-optimized):")
    print(f"{'case':<9} {'offset':>6} | {'avg W':>6} {'Preg':>5} {'G':>3} {'R_L':>4} {'its peak':>8} | {'peak W':>6} {'Preg':>5} {'G':>3} {'R_L':>4} {'its avg':>7}")
    table = {}
    for case in CASES:
        for e in (ECCS if case != "ideal" else [0.15]):
            c = [r for r in ok if r["args"][0] == case and r["args"][1] == e]
            if not c:
                print(f"{case:<9} {e:6.2f} | none within limits"); continue
            ba = max(c, key=lambda r: r["avg"]); bp = max(c, key=lambda r: r["peak"])
            table[(case, e)] = (ba, bp)
            print(f"{case:<9} {e:6.2f} | {ba['avg']:6.0f} {ba['args'][2]:5.0f} {ba['args'][3]:3.0f} {ba['args'][4]:4.0f} {ba['peak']:8.0f} | "
                  f"{bp['peak']:6.0f} {bp['args'][2]:5.0f} {bp['args'][3]:3.0f} {bp['args'][4]:4.0f} {bp['avg']:7.0f}")
    bestoff = {}
    for case in ("one-face", "two-face"):
        e = max((k[1] for k in table if k[0] == case), key=lambda e: table[(case, e)][0]["avg"])
        bestoff[case] = e
        print(f"\nRegulator sweep, {case}, offset {e}:")
        print(f"{'Preg':>5} | {'best avg W':>10} {'G':>3} {'R_L':>4} | {'best peak W':>11} {'G':>3} {'R_L':>4}")
        for p in pregs:
            c = [r for r in ok if r["args"][:2] == (case, e) and r["args"][2] == p]
            if c:
                ba = max(c, key=lambda r: r["avg"]); bp = max(c, key=lambda r: r["peak"])
                print(f"{p:5.0f} | {ba['avg']:10.0f} {ba['args'][3]:3.0f} {ba['args'][4]:4.0f} | {bp['peak']:11.0f} {bp['args'][3]:3.0f} {bp['args'][4]:4.0f}")

    # ---- figure 1 ----
    fig, ax = plt.subplots(2, 2, figsize=(15, 10))
    sty = {("ideal", 0.15): ("C7", ":")}
    for i, e in enumerate(ECCS):
        sty[("one-face", e)] = (f"C{i}", "-"); sty[("two-face", e)] = (f"C{i}", "--")
    for key, (col, ls) in sty.items():
        case, e = key
        ps, av, pk = [], [], []
        for p in pregs:
            c = [r for r in ok if r["args"][:2] == key and r["args"][2] == p]
            if c:
                ps.append(p); av.append(max(r["avg"] for r in c)); pk.append(max(r["peak"] for r in c))
        lab = NAMES[case] + ("" if case == "ideal" else f", offset {e:.2f}")
        ax[0, 0].plot(ps, av, marker="o", color=col, ls=ls, lw=1.8, ms=4, label=lab)
        ax[0, 1].plot(ps, pk, marker="s", color=col, ls=ls, lw=1.8, ms=4, label=lab)
    ax[0, 0].set(title="Best 30 s average vs regulator output", xlabel="psig (200 = open)", ylabel="W")
    ax[0, 1].set(title="Best 1 s peak vs regulator output", xlabel="psig (200 = open)", ylabel="W")
    for a in ax[0]:
        a.grid(alpha=0.3); a.set_ylim(bottom=0)
    ax[0, 0].legend(fontsize=7, ncol=2)
    case = "two-face"
    best = table[(case, bestoff[case])][0]
    r = run(best["args"], record=True); rc = r["rec"]
    a = ax[1, 0]
    a.plot(rc["t"], rc["P"], "C3-", lw=2.2, label="load power")
    a.axvspan(r["peak_t"], r["peak_t"] + 1, color="C1", alpha=0.25, label=f"best 1 s: {r['peak']:.0f} W")
    a.axhline(r["avg"], color="C3", ls=":", label=f"30 s average: {r['avg']:.0f} W")
    a.set(xlabel="time (s)", ylabel="W", xlim=(0, 30),
          title=f"Run: {NAMES[case]}, offset {best['args'][1]}, {best['args'][2]} psig, {best['args'][3]:.0f}:1, {best['args'][4]} ohm")
    a.set_ylim(bottom=0)
    b = a.twinx()
    b.plot(rc["t"], rc["pt"], "C0--", lw=1.6, label="tank psig")
    b.plot(rc["t"], rc["ph"], "C2-.", lw=1.6, label="HP cell psig")
    b.plot(rc["t"], rc["p2"], "C4:", lw=1.8, label="LP cell psig")
    b.set_ylabel("psig"); b.set_ylim(bottom=0)
    h1, l1 = a.get_legend_handles_labels(); h2, l2 = b.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, fontsize=8, loc="upper right"); a.grid(alpha=0.3)
    a = ax[1, 1]
    a.plot(rc["t"], rc["rpm"], "C5-", lw=2, label="motor shaft rpm")
    a.plot(rc["t"], rc["rpm"] / best["args"][3], "C8--", lw=2, label="generator rpm")
    a.axhline(3000, color="k", ls=":", lw=1, label="generator limit 3,000 rpm")
    a.set(xlabel="time (s)", ylabel="rpm", xlim=(0, 30), title="Speeds over the run")
    a.grid(alpha=0.3); a.legend(fontsize=9); a.set_ylim(bottom=0)
    fig.suptitle("Compound vane (HP 22 cc -> LP 59 cc, shared transfer hole), 15 gal @ 200 psig, Baldor 2 hp")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(os.path.join(here, "compound_ported_run.png"), dpi=120)

    # ---- figure 2: power curves at the best offset, two-face ports ----
    e = bestoff["two-face"]; G = best["args"][3]
    rpms = np.arange(500, 20001, 250)
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.6))
    for p, col in {40: "C0", 60: "C2", 90: "C3", 120: "C1"}.items():
        tq, pw, pe, rl, sc = steady_curve("two-face", p, rpms, ecc=e, G=G)
        _, pw1, _, _, _ = steady_curve("one-face", p, rpms, ecc=0.15, G=G)
        ax[0].plot(rpms, pw, color=col, lw=2, label=f"{p} psig")
        ax[0].plot(rpms, pw1, color=col, lw=1, ls=":")
        ax[1].plot(rpms, tq, color=col, lw=2, label=f"{p} psig")
        ax[2].plot(rpms, pe, color=col, lw=2, label=f"{p} psig")
        if np.isfinite(pe).any():
            k = np.nanargmax(pe)
            ax[2].plot(rpms[k], pe[k], "o", color=col)
            ax[2].annotate(f"{pe[k]:.0f} W @ {rpms[k]:,} rpm\nR_L~{rl[k]:.0f} ohm, {sc[k]:.0f} SCFM",
                           (rpms[k], pe[k]), textcoords="offset points", xytext=(6, 4), fontsize=8, color=col)
    ax[0].set(title=f"Shaft power vs motor rpm (solid: offset {e}, both faces; dotted: as drawn)", xlabel="motor rpm", ylabel="W")
    ax[1].set(title="Shaft torque vs motor rpm", xlabel="motor rpm", ylabel="N.m")
    ax[2].set(title=f"Load power through {G:.0f}:1 into Baldor 2 hp", xlabel="motor rpm", ylabel="W")
    for a in ax:
        a.axvline(3000 * G, color="k", ls=":", lw=1)
        a.grid(alpha=0.3); a.legend(); a.set_ylim(bottom=0); a.set_xlim(0, 20000)
    fig.suptitle("Compound vane power curves at fixed supply pressure (regulator outlet, 21 C air)")
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(here, "compound_power_curve.png"), dpi=120)


if __name__ == "__main__":
    main()
