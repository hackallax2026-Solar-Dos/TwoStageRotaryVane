#!/usr/bin/env python3
"""
Vane motor physics (library; no tank or supply in here, see supply.py).

Geometry (per motor): housing radius Rh, rotor offset e = ECC Rh, rotor radius r = Rh - e,
axial length L = ASPECT Rh (compound_ported.geometry sets L from a target displacement
instead), N = 6 vanes. Cell volume vs angle is integrated exactly from the offset-circle
geometry. A cell grows from V_min (at the seal line) to V_max over half a turn.
  Inlet close c = (V_close - V_min)/(V_max - V_min); the cell then expands adiabatically.
  V_min acts like piston clearance: refilled from atmospheric to P_in each cycle.
  Work per rev = alpha P_in - beta P_atm; air per rev = (P_in mv_in - P_atm mv_cl)/(R T).
Losses (GUESSES)
  Leakage  A_leak = g (2 L + 8 e + 4 r beta), gap g = 0.03 mm, choked orifice Cd 0.8.
  Friction eta_mech 0.70 of indicated work.
  Gearbox  96% per spur stage: none at 1:1, 1 stage up to 5:1, 2 stages above.
Old tank/regulator drivers (200 psig, 0.20" orifice) are in legacy/vane_motor.py.
"""
import math
import numpy as np
from supply import R, K, PSI, CV, CP, PA, T0, RHO_STD, KT, RW, TDRAG, IMAX, RPM_MAX

T_AMB = T0
ETA_MECH = 0.70
ETA_STAGE = 0.96                    # per spur stage (GUESS, 95-97% typical)
GAP = 0.03e-3
NV = 6
ECC, ASPECT = 0.15, 1.5


def gear_eta(G):
    """Spur gear train efficiency: 0 stages at 1:1, 1 stage up to 5:1, 2 stages up to 25:1."""
    r = max(G, 1 / G)
    stages = 0 if abs(r - 1) < 1e-9 else (1 if r <= 5 else 2)
    return ETA_STAGE ** stages


def geometry(Rh):
    e = ECC * Rh; r = Rh - e; L = ASPECT * Rh
    beta = 2 * math.pi / NV
    phi = np.linspace(0, 2 * math.pi, 3601)
    rho = e * np.cos(phi) + np.sqrt(Rh ** 2 - (e * np.sin(phi)) ** 2)
    dA = 0.5 * (rho ** 2 - r ** 2)
    # cell volume as a function of its centre angle
    cum = np.concatenate([[0], np.cumsum(0.5 * (dA[1:] + dA[:-1]) * np.diff(phi))])
    def cell(c):
        a, b = c - beta / 2, c + beta / 2
        f = lambda x: np.interp(x % (2 * math.pi), phi, cum) + cum[-1] * np.floor(x / (2 * math.pi))
        return L * (f(b) - f(a))
    vmax, vmin = cell(0.0), cell(math.pi)
    a_leak = GAP * (2 * L + 8 * e + 4 * r * beta)
    return dict(Rh=Rh, e=e, r=r, L=L, vmax=vmax, vmin=vmin, vs=vmax - vmin,
                disp=NV * (vmax - vmin), tip_r=r + 2 * e, a_leak=a_leak)


def coeffs(g, c):
    vs, vc = g["vs"], g["vmin"]
    voff = vc + c * vs; vmax = vc + vs
    alpha = NV * (c * vs + voff * (1 - (voff / vmax) ** (K - 1)) / (K - 1))
    beta = NV * vs
    return alpha, beta, NV * voff, NV * vc, voff / vmax

