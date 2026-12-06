#!/usr/bin/env python3
"""
Compound vane physics with REAL PORT AREAS and the shared transfer hole (library).
Supply is in supply.py; the fast sweep is compound_fast.py; old 200 psig regulator sweep
is in legacy/compound_ported.py.

Geometry (baseline, scale all dimensions by size^(1/3)):
  HP 22 cc/rev: housing 40 mm bore, inlet close 70% (port 30-90 deg)
  LP 59 cc/rev: housing 56 mm bore, inlet close 50% (port 30-67.5 deg)
  Both on one shaft, spur gear (96%/stage) to the Baldor 2 hp.
  Middle plate: HP exhaust kidney (210-320 deg) -> through-hole -> LP inlet kidney; LP
  housing clocked 200 deg so its inlet sits inside the HP exhaust arc.
Ports: kidney area = 0.7 x crescent area between the port angles, steady orifice Cd 0.7.
chain(): for a trial air flow, walk HP inlet port -> HP cells -> transfer hole -> LP cells
and bisect on flow until the HP cells pass it.
"""
import math
import numpy as np
import vane_motor as vm
from supply import orifice, R, K, PSI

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
