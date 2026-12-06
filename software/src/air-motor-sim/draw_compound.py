#!/usr/bin/env python3
"""
Dimension list and front / side drawing of the recommended compound vane motor
(geometry_sweep.py --big result). No simulation: geometry only, from port_vane_sweep.geometry.

Angles are degrees from the seal line in the direction of rotation (drawn clockwise, seal at top).
PLACEHOLDERS, not designed: end-plate and middle-plate thickness, housing wall, vane thickness
3 mm, shaft 8 mm, hub radius 6 mm. LP housing clocking 200 deg (from compound_ported.py).

Run from this folder:  py draw_compound.py   -> results/compound_drawing.png, results/compound_dims.txt
"""
import math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Polygon, Rectangle
import compound_fast as cf
import port_vane_sweep as pv

DESIGN = dict(
    H=dict(name="HP", bore=44.0, ecc=0.14, cc=16, N=8, port=(25, 110, 200, 330)),
    L=dict(name="LP", bore=62.0, ecc=0.17, cc=44, N=8, port=(55, 90, 200, 290)),
)
SHAFT, VANE_T = 8.0, pv.VANE_T * 1e3
PLATE_END, PLATE_MID, WALL = 8.0, 10.0, 8.0      # placeholders for the drawing
CLOCK = 200.0                                     # LP housing rotated this far from the HP housing
C_IN, C_OUT, C_ROTOR, C_BODY, C_VANE = "#2a78c2", "#d9822b", "#c9ced6", "#8a93a1", "#30343b"


def stage(s):
    d = DESIGN[s]
    g = pv.geometry(s, d["N"], (d["bore"] * 0.5e-3, d["ecc"], d["cc"] * 1e-6))
    Rh, e, r, L = (g[k] * 1e3 for k in ("Rh", "e", "r", "L"))
    vane = 2 * e / (1 - cf.RETAIN)
    io, ic, eo, ec = d["port"]
    out = dict(d, Rh=Rh, e=e, r=r, L=L, vane=vane, slot_bottom=r - vane, web=pv.web(d["N"], s, (Rh * 1e-3, d["ecc"], d["cc"] * 1e-6)),
               a_in=g["kidney"](io, ic) * 1e6, a_out=g["kidney"](eo, ec) * 1e6,
               exp=pv.stage_coeffs(s, d["N"], d["port"], (Rh * 1e-3, d["ecc"], d["cc"] * 1e-6))[4])
    out["rho"] = lambda deg: -e * np.cos(np.radians(deg)) + np.sqrt(Rh ** 2 - (e * np.sin(np.radians(deg))) ** 2)
    return out


def xy(rad, deg, rot=0.0):
    a = np.radians(np.asarray(deg, dtype=float) + rot)
    return rad * np.sin(a), rad * np.cos(a)


def front(ax, st, rot=0.0):
    Rh, e, r = st["Rh"], st["e"], st["r"]
    hx, hy = xy(-e, 0, rot)                                   # housing centre, rotor centre at the origin
    ax.add_patch(Circle((hx, hy), Rh + WALL, fc=C_BODY, ec="k", lw=1))
    ax.add_patch(Circle((hx, hy), Rh, fc="white", ec="k", lw=1.2))
    for (a0, a1), col, lab in (((st["port"][0], st["port"][1]), C_IN, "inlet"), ((st["port"][2], st["port"][3]), C_OUT, "outlet")):
        t = np.linspace(a0, a1, 80)
        x1, y1 = xy(st["rho"](t), t, rot); x0, y0 = xy(np.full_like(t, r), t, rot)
        ax.add_patch(Polygon(np.column_stack([np.r_[x1, x0[::-1]], np.r_[y1, y0[::-1]]]), fc=col, ec=col, alpha=0.85, lw=0))
        for a in (a0, a1):
            xa, ya = xy(Rh + e + WALL + 6, a, rot)
            ax.plot(*zip(xy(r, a, rot), xy(Rh + e + WALL + 2, a, rot)), color=col, lw=0.8, ls="--")
            ax.text(xa, ya, f"{a:.0f}°", ha="center", va="center", fontsize=9, color=col, fontweight="bold")
        xm, ym = xy(Rh + e + WALL + 15, (a0 + a1) / 2, rot)
        ax.text(xm, ym, lab, ha="center", va="center", fontsize=10, color=col)
    ax.add_patch(Circle((0, 0), r, fc=C_ROTOR, ec="k", lw=1.2))
    for k in range(st["N"]):
        a = 12 + k * 360 / st["N"]
        tip = float(st["rho"](a)); base = tip - st["vane"]
        ux, uy = xy(1, a, rot); px, py = uy, -ux; h = VANE_T / 2
        sb = st["slot_bottom"]
        ax.add_patch(Polygon([(sb * ux + h * px, sb * uy + h * py), (r * ux + h * px, r * uy + h * py),
                              (r * ux - h * px, r * uy - h * py), (sb * ux - h * px, sb * uy - h * py)], fc="white", ec="k", lw=0.5))
        ax.add_patch(Polygon([(base * ux + h * px, base * uy + h * py), (tip * ux + h * px, tip * uy + h * py),
                              (tip * ux - h * px, tip * uy - h * py), (base * ux - h * px, base * uy - h * py)], fc=C_VANE, ec="k", lw=0.5))
    ax.add_patch(Circle((0, 0), SHAFT / 2, fc="#555", ec="k"))
    xs, ys = xy(Rh + WALL + 5, 0, rot)
    ax.plot(*zip(xy(r - 3, 0, rot), xy(Rh + WALL + 2, 0, rot)), color="k", lw=1)
    ax.text(xs, ys, "0° seal", ha="center", va="center", fontsize=9, fontweight="bold")
    t = np.linspace(125, 160, 30); ax.plot(*xy(r * 0.62, t, rot), color="k", lw=1.2)
    ax.annotate("", xy=xy(r * 0.62, 162, rot), xytext=xy(r * 0.62, 156, rot), arrowprops=dict(arrowstyle="->", lw=1.2))
    lim = Rh + e + WALL + 22
    ax.set(xlim=(hx - lim, hx + lim), ylim=(hy - lim, hy + lim), aspect="equal")
    ax.set_title(f"{st['name']} stage, front view (looking along the shaft)\nbore {2*Rh:.0f} mm, rotor {2*r:.1f} mm, offset {e:.1f} mm, "
                 f"{st['N']} vanes, length {st['L']:.1f} mm", fontsize=10)
    ax.set_xlabel("mm"); ax.grid(alpha=0.2)


def side(ax, H, L):
    x = 0.0
    R_out = L["Rh"] + L["e"] + WALL
    def block(w, label, fc):
        nonlocal x
        ax.add_patch(Rectangle((x, -R_out), w, 2 * R_out, fc=fc, ec="k", lw=1))
        ax.text(x + w / 2, R_out + 3, f"{label}\n{w:.1f}", ha="center", va="bottom", fontsize=8)
        x += w
        return x - w
    block(PLATE_END, "end plate*", C_BODY)
    for st, flip in ((H, 1), (L, -1)):
        x0 = block(st["L"], f"{st['name']} housing\nbore Ø{2*st['Rh']:.0f}", C_BODY)
        top, bot = flip * st["r"], -flip * (st["r"] + 2 * st["e"])        # seal side / wide side of the bore
        ax.add_patch(Rectangle((x0, min(top, bot)), st["L"], abs(top - bot), fc="white", ec="k", lw=1))
        ax.add_patch(Rectangle((x0, -st["r"]), st["L"], 2 * st["r"], fc=C_ROTOR, ec="k", lw=1))
        ax.add_patch(Rectangle((x0, -flip * (st["r"] + 2 * st["e"])), st["L"], flip * 2 * st["e"], fc=C_VANE, ec="k", lw=0.5, alpha=0.6))
        ax.annotate("", xy=(x0 + st["L"] / 2 - 3, st["r"]), xytext=(x0 + st["L"] / 2 - 3, -st["r"]), arrowprops=dict(arrowstyle="<->", lw=0.8))
        ax.text(x0 + st["L"] / 2 - 1.5, 0, f"rotor Ø{2*st['r']:.1f}", rotation=90, ha="left", va="center", fontsize=8)
        ax.text(x0 + st["L"] / 2, -flip * (st["r"] + st["e"]), f"vane out {2*st['e']:.1f}", ha="center", va="center", fontsize=7, color="w")
        if st is H:
            block(PLATE_MID, "middle plate*\n(transfer port)", C_BODY)
    block(PLATE_END, "end plate*", C_BODY)
    ax.add_patch(Rectangle((-12, -SHAFT / 2), x + 24, SHAFT, fc="#555", ec="k", lw=0.8))
    ax.text(x + 13, 0, f"shaft Ø{SHAFT:.0f}*", ha="left", va="center", fontsize=8)
    ax.axhline(0, color="k", lw=0.5, ls="-.")
    ax.set(xlim=(-16, x + 34), ylim=(-R_out - 6, R_out + 16), aspect="equal", xlabel="mm along the shaft")
    ax.set_title(f"Side view (section through the shaft), total stack {x:.0f} mm\n* placeholder, not designed. LP seal drawn opposite the HP seal (clocked {CLOCK:.0f}°)",
                 fontsize=10)
    ax.grid(alpha=0.2)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    H, L = stage("H"), stage("L")
    lines = ["Recommended compound vane motor (geometry_sweep.py --big). Angles from the seal line, in the direction of rotation.", ""]
    rows = (("Displacement, cc/rev", "cc", "{:.0f}"), ("Housing bore (OD), mm", "bore", "{:.1f}"), ("Rotor diameter (ID), mm", None, None),
            ("Rotor offset, mm", "e", "{:.2f}"), ("Axial length (rotor and vane), mm", "L", "{:.1f}"), ("Vanes", "N", "{:d}"),
            ("Vane radial length, min, mm", "vane", "{:.1f}"), ("Vane travel in and out, mm", None, None),
            ("Slot depth (= vane length), slot-bottom radius, mm", None, None), ("Rotor web between 3 mm slots at slot bottom, mm", "web", "{:.1f}"),
            ("Vane spacing, deg", None, None), ("Inlet port, deg", None, None), ("Outlet port, deg", None, None),
            ("Inlet port area per face (model), mm2", "a_in", "{:.0f}"), ("Outlet port area per face (model), mm2", "a_out", "{:.0f}"),
            ("Max crescent gap (opposite the seal), mm", None, None), ("Expansion ratio (volume at outlet open / at cutoff)", "exp", "{:.2f}"))
    special = {
        "Rotor diameter (ID), mm": lambda s: f"{2*s['r']:.1f}",
        "Vane travel in and out, mm": lambda s: f"{2*s['e']:.1f}",
        "Slot depth (= vane length), slot-bottom radius, mm": lambda s: f"{s['vane']:.1f}, R {s['slot_bottom']:.1f}",
        "Vane spacing, deg": lambda s: f"{360/s['N']:.0f}",
        "Inlet port, deg": lambda s: f"{s['port'][0]} to {s['port'][1]}",
        "Outlet port, deg": lambda s: f"{s['port'][2]} to {s['port'][3]}",
        "Max crescent gap (opposite the seal), mm": lambda s: f"{2*s['e']:.1f}",
    }
    lines.append(f"{'':52s}{'HP':>14}{'LP':>14}")
    for label, key, f in rows:
        val = (lambda s: special[label](s)) if label in special else (lambda s: f.format(s[key]))
        lines.append(f"{label:52s}{val(H):>14}{val(L):>14}")
    lines += ["", f"Common: shaft {SHAFT:.0f} mm, hub radius {cf.HUB*1e3:.0f} mm, vane thickness {VANE_T:.0f} mm, ports on both end faces of each stage,",
              f"LP housing clocked {CLOCK:.0f} deg from HP, gear 5:1 to the Baldor 2 hp, 16 ohm load.",
              "Placeholders (not designed): end plates, middle plate, housing wall."]
    txt = "\n".join(lines); print(txt)
    os.makedirs(os.path.join(here, "results"), exist_ok=True)
    with open(os.path.join(here, "results", "compound_dims.txt"), "w") as fh:
        fh.write(txt + "\n")

    fig, ax = plt.subplots(1, 3, figsize=(21, 7.5), gridspec_kw=dict(width_ratios=[1, 1.15, 1.1]))
    front(ax[0], H); front(ax[1], L); side(ax[2], H, L)
    ax[0].set_ylabel("mm")
    fig.suptitle("Compound rotary vane motor, recommended design: 16 / 44 cc, 8 / 8 vanes (blue = inlet port, orange = outlet port; rotation clockwise)",
                 fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(here, "results", "compound_drawing.png"), dpi=120)


if __name__ == "__main__":
    main()
