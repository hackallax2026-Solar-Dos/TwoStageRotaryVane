#!/usr/bin/env python3
"""
Piston engine physics (library; supply is in supply.py, drivers in real_supply.py).

Layouts, ~150 cc/rev (scale coefficients linearly for other sizes):
  single x2 : 2 cylinders 90 deg apart, each 75 cc swept, 49 mm bore x 40 mm stroke, 6 cc clearance
  double x1 : 49.6 mm bore x 40 mm stroke, 12 mm rod; head end 77.3 cc, rod end 72.8 cc, 7 cc clearance per end
Ideal-valve indicated cycle per chamber: admission to cutoff (clearance refilled from
atmospheric), adiabatic expansion to BDC, exhaust to atmosphere.
  Work per rev = alpha P_in - beta P_atm;  air per rev = (P_in mv_in - P_atm mv_cl)/(R T)
eta_mech 0.6 of indicated work (friction, leakage, valve throttling) (GUESS).
Old tank/regulator drivers (200 psig, 0.20" orifice) are in legacy/engine_layouts.py.
"""
import math
import numpy as np
from supply import R, K, PSI, CV, CP, PA, T0, KT, RW, TDRAG, IMAX, RPM_MAX

T_AMB = T0
ETA_MECH = 0.6
STROKE, LAMBDA = 0.040, 0.25          # m, crank radius / rod length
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
