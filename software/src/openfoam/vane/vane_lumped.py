#!/usr/bin/env python3
"""
Lumped (ideal-valve) estimate of one sliding-vane stage at a fixed operating point, to
compare against the 2D OpenFOAM model (vane_case.py). Standard library only.

Formulas follow the lumped model in air-motor-sim (vane_motor.py / compound_ported.py /
real_supply.py), generalised to a back pressure p_out instead of atmosphere:

  cell volume V(psi)   offset-circle geometry, psi = cell-centre angle from the seal line
                       (V is minimum at psi = 0, maximum at psi = 180 deg)
  close fraction c     (V(psi_c) - Vmin)/(Vmax - Vmin), psi_c = inlet_end + span/2
                       (the cell is cut off when its trailing vane passes the port end)
  alpha, beta          W_rev = alpha*p_cell - beta*p_out   (adiabatic expansion, k = 1.4)
  air per rev          (p_cell*MI - p_out*MC)/(R T)        MI = N*Voff, MC = N*Vmin
  leak                 orifice(p_cell, T, p_out, A_leak, 0.8)
  p_cell               inlet-port orifice flow (Cd = cd_port, area inlet_area) equals
                       cell flow + leak (bisection). inlet_area None -> p_cell = p_in.

Modes
  design  his geometry exactly: rotor radius Rh - e, zero-thickness vanes,
          A_leak = gap*(2L + 8e + 4 r beta)
  cfd     matches the CFD mesh: rotor radius p["r"], wedge vanes of half-angle
          hw = vane_t/2/(r+e) so a cell spans pitch - 2 hw and vane volume is excluded,
          A_leak = 2*L*gap (the two tip-gap paths a 2D model resolves)
"""
import argparse
import math

R_AIR = 287.05
K = 1.4
PSI_PA = 6894.757293168
PA = 101325.0
CRIT = (2 / (K + 1)) ** (K / (K - 1))
CD_LEAK = 0.8


def orifice(p_up, t_up, p_dn, area, cd):
    """compressible orifice flow, kg/s (same as optimize_run.orifice)"""
    if p_up <= p_dn:
        return 0.0
    r = p_dn / p_up
    if r <= CRIT:
        return cd * area * p_up * math.sqrt(K / (R_AIR * t_up)) * (2 / (K + 1)) ** ((K + 1) / (2 * (K - 1)))
    return cd * area * p_up * math.sqrt(2 * K / ((K - 1) * R_AIR * t_up) * (r ** (2 / K) - r ** ((K + 1) / K)))


# ------------------------------------------------------------------ geometry
class Geom:
    def __init__(self, p, mode):
        if mode not in ("cfd", "design"):
            raise ValueError("mode must be 'cfd' or 'design'")
        self.mode = mode
        self.Rh, self.e, self.L, self.N = p["Rh"], p["e"], p["L"], int(p["n_vanes"])
        self.pitch = 2 * math.pi / self.N
        if mode == "design":
            self.r = self.Rh - self.e
            self.hw = 0.0
        else:
            self.r = p["r"]
            self.hw = 0.5 * p["vane_t"] / (self.r + self.e)
        self.span = self.pitch - 2 * self.hw        # angular width of one cell
        self._calc_extremes()
        if mode == "design":
            self.a_leak = p["gap"] * (2 * self.L + 8 * self.e + 4 * self.r * self.pitch)
        else:
            self.a_leak = 2 * self.L * p["gap"]

    def _area_rate(self, phi):
        """0.5*(rho^2 - r^2): area per radian between rotor and stator, rotor-centred ray phi
        (phi measured from the largest gap)"""
        s = self.e * math.sin(phi)
        rho = self.e * math.cos(phi) + math.sqrt(self.Rh ** 2 - s * s)
        return 0.5 * (rho * rho - self.r * self.r)

    def _area(self, a, b, n=None):
        n = n or max(8, 2 * int(math.ceil(math.degrees(b - a) / 0.5 / 2)))   # Simpson, ~0.5 deg steps
        h = (b - a) / n
        s = self._area_rate(a) + self._area_rate(b)
        for i in range(1, n):
            s += (4 if i % 2 else 2) * self._area_rate(a + i * h)
        return s * h / 3

    def volume(self, psi):
        """cell volume, cell centre at psi (rad from the seal line)"""
        c = psi + math.pi                   # rotor-centred angle from the largest gap
        return self.L * self._area(c - self.span / 2, c + self.span / 2)

    def _calc_extremes(self):
        self.vmin = self.volume(0.0)
        self.vmax = self.volume(math.pi)

    @property
    def vs(self):
        return self.vmax - self.vmin

    @property
    def disp(self):
        return self.N * self.vs

    def close_fraction(self, inlet_end_deg):
        psi_c = math.radians(inlet_end_deg) + self.span / 2
        if psi_c >= math.pi:
            return 1.0
        return max(0.0, (self.volume(psi_c) - self.vmin) / self.vs)


def coeffs(g, c):
    """alpha, beta, MI, MC, vratio as in vane_motor.coeffs"""
    vs, vc = g.vs, g.vmin
    voff = vc + c * vs
    vmax = vc + vs
    N = g.N
    alpha = N * (c * vs + voff * (1 - (voff / vmax) ** (K - 1)) / (K - 1))
    beta = N * vs
    return alpha, beta, N * voff, N * vc, voff / vmax


# ------------------------------------------------------------------ estimate
def estimate(p, mode="cfd", close=None):
    """Single-stage lumped estimate at the operating point in p (vane_case params dict).
    close: optional explicit inlet-close fraction (overrides the port-angle derivation)."""
    g = Geom(p, mode)
    c = g.close_fraction(p["inlet"][1]) if close is None else close
    alpha, beta, mi, mc, vratio = coeffs(g, c)
    p_in, p_out, T = p["p_in"], p["p_out"], p["T_in"]
    omega = p["rpm"] * 2 * math.pi / 60
    rev_rate = omega / (2 * math.pi)

    def cells(pc):
        return max(0.0, (pc * mi - p_out * mc) / (R_AIR * T)) * rev_rate

    def leak(pc):
        return orifice(pc, T, p_out, g.a_leak, CD_LEAK)

    area = p.get("inlet_area")
    if area is None:
        p_cell = p_in
    else:
        lo, hi = p_out, p_in
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if orifice(p_in, T, mid, area, p["cd_port"]) > cells(mid) + leak(mid):
                lo = mid
            else:
                hi = mid
        p_cell = 0.5 * (lo + hi)
    m_cells, m_leak = cells(p_cell), leak(p_cell)
    m_tot = m_cells + m_leak
    w_rev = alpha * p_cell - beta * p_out
    torque = w_rev / (2 * math.pi)
    m_rev = m_tot / rev_rate if rev_rate > 0 else float("nan")
    return dict(
        mode=mode, vmax=g.vmax, vmin=g.vmin, disp=g.disp, a_leak=g.a_leak, cell_span_deg=math.degrees(g.span),
        close=c, psi_close_deg=math.degrees(math.radians(p["inlet"][1]) + g.span / 2),
        alpha=alpha, beta=beta, mv_in=mi, mv_cl=mc, vratio=vratio,
        p_in=p_in, p_out=p_out, p_cell=p_cell,
        mdot_cells=m_cells, mdot_leak=m_leak, mdot_total=m_tot,
        W_rev=w_rev, torque=torque, power=torque * omega,
        spec_work=w_rev / (m_rev * 1000.0) if m_rev == m_rev and m_rev > 0 else float("nan"),   # J/g
        p_exp=p_cell * vratio ** K, T_exp=T * vratio ** (K - 1),
        leak_frac=m_leak / m_tot if m_tot > 0 else float("nan"),
    )


def ideal_p_theta(p, mode="cfd", n=181, close=None):
    """Ideal cell pressure vs cell-centre angle psi (deg from the seal line), 0..360 inclusive.
    p_cell while connected to the inlet; adiabatic expansion from close to exhaust opening;
    p_out while exhausting and on the return side. Returns [(psi_deg, p_Pa), ...]."""
    g = Geom(p, mode)
    est = estimate(p, mode, close)
    p_cell, p_out = est["p_cell"], p["p_out"]
    half = g.span / 2
    open_deg = p["inlet"][0] - math.degrees(half)
    close_deg = est["psi_close_deg"]
    exh_deg = p["exhaust"][0] - math.degrees(half)
    v_close = g.vmin + est["close"] * g.vs
    out = []
    for i in range(n):
        psi = 360.0 * i / (n - 1)
        if open_deg <= psi < close_deg:
            pr = p_cell
        elif close_deg <= psi < exh_deg:
            pr = p_cell * (v_close / g.volume(math.radians(psi))) ** K
        else:
            pr = p_out
        out.append((psi, pr))
    return out


# ------------------------------------------------------------------ CLI
def _psig(x):
    return (x - PA) / PSI_PA


def format_report(p, e):
    def pr(name, x):
        return f"  {name:<24}{_psig(x):9.2f} psig {x / 1e3:10.2f} kPa"
    L = [f"Lumped single-stage estimate  preset={p.get('preset', '?')}  mode={e['mode']}",
         f"  rpm {p['rpm']:.0f}   T_in {p['T_in']:.1f} K   inlet port {p['inlet'][0]:g}-{p['inlet'][1]:g} deg",
         "geometry",
         f"  Vmax {e['vmax'] * 1e6:.4f} cc   Vmin {e['vmin'] * 1e6:.4f} cc   disp {e['disp'] * 1e6:.3f} cc/rev",
         f"  cell span {e['cell_span_deg']:.2f} deg   A_leak {e['a_leak'] * 1e6:.4f} mm2",
         f"  inlet close at psi={e['psi_close_deg']:.1f} deg -> close fraction {e['close'] * 100:.1f} %"
         f"   (expansion ratio {1 / e['vratio']:.3f})",
         "pressures",
         pr("upstream of port", e["p_in"]), pr("cell (inlet)", e["p_cell"]),
         pr("expansion end", e["p_exp"]), pr("back pressure", e["p_out"]),
         f"  expansion-end T {e['T_exp']:.1f} K",
         "flows",
         f"  cells {e['mdot_cells'] * 1e3:8.3f} g/s   leak {e['mdot_leak'] * 1e3:8.3f} g/s   "
         f"total {e['mdot_total'] * 1e3:8.3f} g/s   leak fraction {e['leak_frac'] * 100:.1f} %",
         "work",
         f"  W_rev {e['W_rev']:.4f} J   torque {e['torque']:.5f} N.m   power {e['power']:.1f} W"
         f"   specific work {e['spec_work']:.2f} J/g"]
    return "\n".join(L)


def main():
    import os
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import vane_case
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--preset", default="hp", choices=sorted(vane_case.PRESETS))
    ap.add_argument("--mode", default="cfd", choices=("cfd", "design"))
    ap.add_argument("--close", type=float, default=None, help="explicit close fraction (0-1)")
    a = ap.parse_args()
    p = vane_case.params(a.preset)
    print(format_report(p, estimate(p, a.mode, a.close)))


if __name__ == "__main__":
    main()
