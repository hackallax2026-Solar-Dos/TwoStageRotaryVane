#!/usr/bin/env python3
"""
THE air supply for every current script: measured hose-test data (IMG_6460.MOV, 2026-12-05).
Nothing else in this folder defines a tank pressure or supply restriction.

Supply (Advait: tank starts ~120 psig, regulator is fixed and can't be changed, 25 ft 1/4" hose)
  Regulator reads within 0-5 psi of the tank, so it is effectively wide open.
  Hose-only test decay, least-squares fit to the gauge readings taken while air flowed
  (4.5-30.5 s; from Advait's commit 4a2d6e6):
      P_abs(t) = 123.9 psia * (1 + 0.00279 t)^-6   (rms 0.6 psi)
  This curve is used ONLY to fit the hose friction K_h below.
  Tank during a run: mass balance on a 15 gal tank, polytropic n = 1.2 (GUESS), starting at
  TANK_P0 = 121 psig static (expected event-day start), drained by the engine's own flow.
  With the hose open to air this reproduces the six flowing readings within ~1.1 psi.
Hose: 25 ft x 1/4" ID plus quick-disconnects, isothermal compressible pipe flow
      m = A P1 sqrt((1 - x^2) / (R T (K_h - 2 ln x))),  x = P2/P1, choked below x*
  K_h (friction fL/D + fittings) is fitted once so that the hose open to atmosphere passes
  the mass flow implied by the measured tank decay V/(nRT) dP/dt (15 gal tank).
  Fit: K_h ~ 133.5, choked below P_out/P_in ~ 0.085.
Generator: Baldor 2 hp (Kt = Ke = 0.682, Rw 0.494 ohm, drag 0.48 N.m; <= 3,000 rpm, <= 10 A).
"""
import math
import numpy as np

# ---- gas constants and units ----
R, K = 287.05, 1.4
PSI, IN, GAL = 6894.757, 0.0254, 3.785411784e-3
RHO_STD = 101325 / (R * 288.706)
CV = R / (K - 1); CP = K * CV
CRIT = (2 / (K + 1)) ** (K / (K - 1))
PSI_C = math.sqrt(K) * (2 / (K + 1)) ** ((K + 1) / (2 * (K - 1)))
PA = 14.696 * PSI
T0 = 294.26                      # 70 F

# ---- measured supply ----
N_POLY = 1.2
V_TANK = 15 * GAL
A_HOSE = math.pi / 4 * (0.25 * IN) ** 2
DUR, DT = 30.0, 0.25
P_START_PSIA, DECAY, EXP = 123.9, 0.00279, -6   # fit to the flowing gauge readings (hose-only test)
TANK_P0 = 121.0 * PSI + PA          # static tank pressure when the valve opens (event day ~120 psig)
READINGS = [(4.5, 101), (8.5, 92), (12.5, 86), (16.5, 80), (22.5, 72), (30.5, 61)]   # psig, flowing

# ---- generator ----
KT, RW, TDRAG, IMAX, RPM_MAX = 0.682, 0.494, 0.48, 10.0, 3000
TIP_MAX = 50.0                   # vane tip speed limit, m/s (Advait OK'd for few runs)


def p_supply(t):
    """hose-only test decay (fit to the flowing readings), Pa abs; used only to fit K_HOSE"""
    return P_START_PSIA * PSI * (1 + DECAY * t) ** EXP


def t_supply(t):
    return T0 * (p_supply(t) / p_supply(0)) ** ((N_POLY - 1) / N_POLY)


def orifice(p_up, t_up, p_dn, area, cd):
    """ideal compressible orifice mass flow, kg/s (scalar)"""
    if p_up <= p_dn:
        return 0.0
    r = p_dn / p_up
    if r <= CRIT:
        return cd * area * p_up * PSI_C / math.sqrt(R * t_up)
    return cd * area * p_up * math.sqrt(2 * K / ((K - 1) * R * t_up) * (r ** (2 / K) - r ** ((K + 1) / K)))


def _g(x, Kf):
    return math.sqrt(max(0.0, 1 - x * x) / (Kf - 2 * math.log(x)))


def fit_K():
    xs = np.linspace(0.005, 0.999, 4000)
    def mh(P1, T, Kf):
        xstar = xs[np.argmax([_g(x, Kf) for x in xs])]
        return A_HOSE * P1 * _g(max(PA / P1, xstar), Kf) / math.sqrt(R * T), xstar
    Ks = []
    for t in np.arange(1, 29, 1.0):
        P = p_supply(t); T = t_supply(t)
        dPdt = (p_supply(t + 0.01) - p_supply(t - 0.01)) / 0.02
        m_meas = -V_TANK / (N_POLY * R * T) * dPdt
        lo, hi = 1.0, 2000.0
        for _ in range(60):
            Kf = math.sqrt(lo * hi)
            if mh(P, T, Kf)[0] > m_meas:
                lo = Kf
            else:
                hi = Kf
        Ks.append(Kf)
    Kf = float(np.median(Ks))
    return Kf, mh(p_supply(0), T0, Kf)[1]


K_HOSE, X_STAR = fit_K()


def hose(P1, T, P2):
    """hose mass flow, kg/s (scalar)"""
    x = max(P2 / P1, X_STAR) if P1 > 0 else 1.0
    if x >= 1:
        return 0.0
    return A_HOSE * P1 * _g(x, K_HOSE) / math.sqrt(R * T)


class Tank:
    """15 gal tank, polytropic blowdown from P0 (n = N_POLY), drained by the hose flow.
    Works on scalars or numpy arrays (one tank per design)."""
    def __init__(self, P0=TANK_P0, n=None):
        self.P0 = P0; self.m0 = P0 * V_TANK / (R * T0)
        self.m = self.m0 if n is None else np.full(n, self.m0)

    def state(self):
        P = self.P0 * (self.m / self.m0) ** N_POLY
        return P, T0 * (P / self.P0) ** ((N_POLY - 1) / N_POLY)

    def drain(self, mdot, dt):
        self.m = np.maximum(self.m - mdot * dt, 1e-9) if isinstance(self.m, np.ndarray) else max(self.m - mdot * dt, 1e-9)


def hose_only(P0=None, dt=0.05, dur=31.0):
    """tank blowdown with the hose open to air: [(t, psig)] for checking against READINGS"""
    tk = Tank(p_supply(0) if P0 is None else P0); out = []
    for i in range(int(dur / dt)):
        P, T = tk.state(); out.append((i * dt, (P - PA) / PSI))
        tk.drain(hose(P, T, PA), dt)
    return out


# ---- vectorized versions and inverses (lookup tables), used by compound_fast.py ----
def psi(r):
    r = np.clip(r, 0.0, 1.0)
    sub = np.sqrt(np.maximum(0.0, 2 * K / (K - 1) * (r ** (2 / K) - r ** ((K + 1) / K))))
    return np.where(r <= CRIT, PSI_C, sub)


def orifice_v(p_up, T, p_dn, area, cd):
    return np.where(p_up > p_dn, cd * area * p_up * psi(p_dn / np.maximum(p_up, 1.0)) / np.sqrt(R * T), 0.0)


_r_sub = np.linspace(CRIT, 1.0, 4001)
_psi_sub = psi(_r_sub)
_r_all = np.concatenate([np.geomspace(1e-4, CRIT, 2000, endpoint=False), _r_sub])
_q_all = psi(_r_all) / _r_all
_x = np.linspace(X_STAR, 1.0, 4001)
_gx = np.array([_g(x, K_HOSE) if x < 1 else 0.0 for x in _x])
G_MAX = _gx[0]


def down_ratio(target):
    """p_dn/p_up giving psi = target on the subsonic branch (target < PSI_C)"""
    return np.interp(target, _psi_sub[::-1], _r_sub[::-1])


def up_ratio(q):
    """p_dn/p_up such that psi(r)/r = q, q = m sqrt(RT)/(Cd A p_dn)"""
    return np.interp(q, _q_all[::-1], _r_all[::-1])


def hose_out(P1, T, m):
    """hose outlet pressure that passes m (vector); NaN above choked hose flow"""
    tgt = m * np.sqrt(R * T) / (A_HOSE * P1)
    return np.where(tgt < G_MAX, np.interp(tgt, _gx[::-1], _x[::-1]) * P1, np.nan)


def hose_max(P1, T):
    return A_HOSE * P1 * G_MAX / np.sqrt(R * T)


if __name__ == "__main__":
    print(f"Hose fit: K = {K_HOSE:.1f}, choked below P_out/P_in = {X_STAR:.3f}")
    print("Check, tank balance with the hose open to air vs gauge readings:")
    ho = hose_only()
    for t, p in READINGS:
        pm = min(ho, key=lambda s: abs(s[0] - t))[1]
        print(f"  t={t:4.1f}s model {pm:5.1f} psig, reading {p} psig ({pm - p:+.1f})")
    print(f"Run start: tank {(TANK_P0-PA)/PSI:.0f} psig static, drained by the engine's own flow")
