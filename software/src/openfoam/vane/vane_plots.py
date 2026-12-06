#!/usr/bin/env python3
"""Plots for the 2D sliding-vane CFD cases.

Usage:
  python vane_plots.py --cases-root DIR --out DIR case1 [case2 ...] [--summary summary.json]

Summary JSON: list of rows
  {"label": str, "group": str,
   "cfd": {"power_W":..,"mdot_gps":..,"spec_work":..},
   "est_cfd": {...}, "est_design": {...}}     (any sub-dict may be missing)
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import vane_post
import vane_lumped
from vane_case import PA, PSI

# Okabe-Ito
BLUE, ORANGE, GREEN, VERM, SKY, PINK, YEL = ("#0072B2", "#E69F00", "#009E73", "#D55E00",
                                             "#56B4E9", "#CC79A7", "#F0E442")
GREY = "#555555"
plt.rcParams.update({
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#dddddd", "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False, "figure.dpi": 130,
})


def smooth(t, v, width):
    """Centred moving average over a time width (samples may be non-uniform)."""
    n = len(t)
    out = []
    lo = hi = 0
    s = 0.0
    for i in range(n):
        while t[hi] < t[i] + width / 2 if hi < n else False:
            s += v[hi]; hi += 1
            if hi >= n:
                break
        while t[lo] < t[i] - width / 2:
            s -= v[lo]; lo += 1
        out.append(s / max(hi - lo, 1))
    return out


def plot_case(root, name, out):
    cdir = os.path.join(root, name)
    d = vane_post.load_case(cdir)
    res = vane_post.summarize(cdir, write=False)
    case = d["case"]
    p = case["params"]
    t_rev = float(case["t_rev"])
    n = int(p["n_vanes"])
    est = vane_lumped.estimate(p, "cfd")
    ideal = vane_lumped.ideal_p_theta(p, "cfd")

    fig, ax = plt.subplots(3, 1, figsize=(9, 11))
    # window
    wins = res.get("windows") or []
    win = None
    if wins and res.get("headline"):
        k = res["headline"]["n_windows_used"]
        win = (wins[-k]["t0"] / t_rev, wins[-1]["t1"] / t_rev)

    a = ax[0]
    a.plot([t / t_rev for t in d["torque"]["t"]], d["torque"]["v"], color=BLUE, lw=1)
    a.axhline(est["torque"], color=VERM, ls="--", lw=1.5,
              label="lumped (cfd mode) %.3g N.m" % est["torque"])
    if win:
        a.axvspan(*win, color=ORANGE, alpha=0.2, lw=0, label="averaging window")
    if res.get("headline"):
        a.axhline(res["headline"]["torque_Nm"], color=BLUE, ls=":", lw=1.2,
                  label="CFD mean %.3g N.m" % res["headline"]["torque_Nm"])
    a.set_ylabel("Shaft torque (N.m)")
    a.set_xlabel("Revolutions")
    a.legend(loc="best", fontsize=8)

    a = ax[1]
    w = t_rev / n / 10
    for key, col, lab in (("mdot_in", BLUE, "inlet"), ("mdot_out", GREEN, "outlet")):
        t = [x / t_rev for x in d[key]["t"]]
        v = [x * 1e3 for x in d[key]["v"]]
        if not t:
            continue
        a.plot(t, v, color=col, lw=0.7, alpha=0.25)
        a.plot(t, smooth(d[key]["t"], v, w), color=col, lw=1.6, label=lab + " (smoothed)")
    a.axhline(est["mdot_total"] * 1e3, color=VERM, ls="--", lw=1.5,
              label="lumped total %.3g g/s" % (est["mdot_total"] * 1e3))
    if win:
        a.axvspan(*win, color=ORANGE, alpha=0.2, lw=0)
    a.set_ylabel("Mass flow (g/s)")
    a.set_xlabel("Revolutions")
    a.legend(loc="best", fontsize=8)

    a = ax[2]
    for (lo, hi), col, lab in ((p["inlet"], BLUE, "inlet port"), (p["exhaust"], GREEN, "exhaust port")):
        a.axvspan(lo, hi, color=col, alpha=0.12, lw=0, label=lab)
    pts = res["ptheta"]["points"]
    if pts:
        lab = "CFD, last revolution" if res["ptheta"].get("full_revolution") else "CFD (partial revolution)"
        a.plot([q[0] for q in pts], [(q[1] - PA) / PSI for q in pts], color=BLUE, lw=1.8, label=lab)
    a.plot([q[0] for q in ideal], [(q[1] - PA) / PSI for q in ideal], color=VERM, ls="--", lw=1.5,
           label="lumped ideal cycle")
    a.set_xlim(0, 360)
    a.set_xticks(range(0, 361, 45))
    a.set_xlabel("Cell-centre angle psi from seal line (deg)")
    a.set_ylabel("Chamber pressure (psig)")
    a.legend(loc="best", fontsize=8)

    fig.suptitle("%s: %g rpm, gap %.3g mm, inlet %.3g psig, back %.3g psig" % (
        name, p["rpm"], p["gap"] * 1e3,
        (p["p_in"] - PA) / PSI, (p["p_out"] - PA) / PSI), fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    path = os.path.join(out, name + ".png")
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def plot_summary(rows, out):
    metrics = (("power_W", "Indicated power (W)", "%.0f"),
               ("mdot_gps", "Air flow (g/s)", "%.1f"),
               ("spec_work", "Specific work (J/g)", "%.1f"))
    series = (("cfd", "CFD", BLUE), ("est_cfd", "Estimate, 2D-matched leak", ORANGE),
              ("est_design", "Estimate, as designed", GREEN))
    labels = [r["label"] for r in rows]
    longest = max((len(l) for l in labels), default=0)
    rot = 30 if longest > 8 or len(rows) > 6 else 0
    fig, axs = plt.subplots(1, 3, figsize=(max(12, 1.0 * len(rows) * 3 + 3), 5.2 + (0.6 if rot else 0)))
    bw = 0.26
    for ax, (mk, ylab, fmt) in zip(axs, metrics):
        for j, (sk, sl, col) in enumerate(series):
            xs, vs = [], []
            for i, r in enumerate(rows):
                v = (r.get(sk) or {}).get(mk)
                if v is not None:
                    xs.append(i + (j - 1) * bw); vs.append(v)
            bars = ax.bar(xs, vs, bw * 0.95, color=col, label=sl)
            for x, v in zip(xs, vs):
                ax.annotate(fmt % v, (x, v), ha="center", va="bottom", fontsize=7,
                            xytext=(0, 2), textcoords="offset points", rotation=90 if len(rows) > 3 else 0)
        ax.set_xticks(range(len(rows)))
        ax.set_xticklabels(labels, rotation=rot, ha="right" if rot else "center", fontsize=9)
        ax.set_ylabel(ylab)
        ax.set_title(ylab)
        ax.margins(y=0.15)
        ax.grid(axis="x", visible=False)
    handles, labs = axs[0].get_legend_handles_labels()
    fig.legend(handles, labs, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    path = os.path.join(out, "summary.png")
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases-root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--summary")
    ap.add_argument("cases", nargs="*")
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    for c in a.cases:
        print(plot_case(a.cases_root, c, a.out))
    if a.summary:
        with open(a.summary) as fh:
            print(plot_summary(json.load(fh), a.out))


if __name__ == "__main__":
    main()
