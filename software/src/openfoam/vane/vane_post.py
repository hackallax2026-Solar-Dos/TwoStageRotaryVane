#!/usr/bin/env python3
"""Post-processor for the 2D OpenFOAM sliding-vane air-motor cases.

Stdlib only (runs under WSL python3 without numpy and Windows Python 3.12).

API
    load_case(case_dir)                      -> dict of series
    summarize(case_dir, avg_pitches=None)    -> result dict (also written to
                                                vane_result.json / vane_ptheta.csv)
    compare(result, lumped)                  -> text table
    plot(case_dir, out_png, lumped_ptheta=None)  (matplotlib imported lazily)

CLI
    python3 vane_post.py <case_dir> [--avg-pitches N] [--quiet]
"""
import argparse
import bisect
import json
import math
import os
import re
import sys

_NUM_RE = re.compile(r"[()\s]+")
PSI_BIN_DEG = 2.0


# ----------------------------------------------------------------- parsing
def _parse_dat(path, min_cols):
    """Return list of float rows. Skips comments, blank/partial/garbled lines."""
    try:
        with open(path, "r", errors="replace") as fh:
            text = fh.read()
    except OSError:
        return []
    lines = text.split("\n")
    # solver may be mid-write: if the file does not end with a newline the
    # last line may be truncated -> drop it
    if lines and lines[-1].strip() != "":
        lines = lines[:-1]
    rows = []
    for ln in lines:
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        toks = [t for t in _NUM_RE.split(s) if t]
        if len(toks) < min_cols:
            continue
        try:
            vals = [float(t) for t in toks]
        except ValueError:
            continue
        if not all(math.isfinite(v) for v in vals):
            continue
        rows.append(vals)
    return rows


def _time_folders(base):
    out = []
    if not os.path.isdir(base):
        return out
    for name in os.listdir(base):
        p = os.path.join(base, name)
        if os.path.isdir(p):
            try:
                out.append((float(name), p))
            except ValueError:
                pass
    out.sort()
    return out


def _load_object(case_dir, obj, fname, min_cols):
    """Merge all start-time folders; later-started files override overlap."""
    acc = []
    for _start, folder in _time_folders(os.path.join(case_dir, "postProcessing", obj)):
        rows = _parse_dat(os.path.join(folder, fname), min_cols)
        if not rows:
            continue
        cut = rows[0][0]
        acc = [r for r in acc if r[0] < cut]
        acc.extend(rows)
    # sort, dedupe identical times (keep last)
    acc.sort(key=lambda r: r[0])
    out = []
    for r in acc:
        if out and r[0] == out[-1][0]:
            out[-1] = r
        else:
            out.append(r)
    return out


def load_case(case_dir):
    """Load a case. Returns dict with keys:
    case (vane_case.json dict), torque, mdot_in, mdot_out, chamber_p, chamber_T
    (each {'t': [...], 'v': [...]}), t_start (first time incl. t=0 row), t_last.
    The t<=0 rows are dropped from torque/mdot series (they are zeros)."""
    with open(os.path.join(case_dir, "vane_case.json")) as fh:
        case = json.load(fh)

    forces = _load_object(case_dir, "torque", "forces.dat", 13)
    inl = _load_object(case_dir, "inletFlow", "surfaceFieldValue.dat", 2)
    outl = _load_object(case_dir, "outletFlow", "surfaceFieldValue.dat", 2)
    ch = _load_object(case_dir, "chamber0", "volFieldValue.dat", 3)

    t_start = min([s[0][0] for s in (forces, inl, outl, ch) if s] or [0.0])

    def ser(rows, f):
        rows = [r for r in rows if r[0] > 0.0]
        return {"t": [r[0] for r in rows], "v": [f(r) for r in rows]}

    return {
        "case": case,
        "torque": ser(forces, lambda r: r[9] + r[12]),  # Mpz + Mvz
        "mdot_in": ser(inl, lambda r: -r[1]),
        "mdot_out": ser(outl, lambda r: r[1]),
        "chamber_p": {"t": [r[0] for r in ch], "v": [r[1] for r in ch]},
        "chamber_T": {"t": [r[0] for r in ch], "v": [r[2] for r in ch]},
        "t_start": t_start,
    }


# --------------------------------------------------------------- numerics
def _interp(t, v, x):
    i = bisect.bisect_left(t, x)
    if i <= 0:
        return v[0]
    if i >= len(t):
        return v[-1]
    if t[i] == x:
        return v[i]
    t0, t1 = t[i - 1], t[i]
    return v[i - 1] + (v[i] - v[i - 1]) * (x - t0) / (t1 - t0)


def _window(t, v, a, b):
    """Trapezoidal mean of piecewise-linear v(t) over [a,b]; also min/max."""
    if not t or b <= a:
        return None
    pts = [(a, _interp(t, v, a))]
    lo = bisect.bisect_right(t, a)
    hi = bisect.bisect_left(t, b)
    pts.extend((t[i], v[i]) for i in range(lo, hi))
    pts.append((b, _interp(t, v, b)))
    s = 0.0
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        s += 0.5 * (y0 + y1) * (x1 - x0)
    ys = [p[1] for p in pts]
    return {"mean": s / (b - a), "min": min(ys), "max": max(ys)}


def _rel_change(new, old):
    if new is None or old is None:
        return None
    den = max(abs(new), 1e-300)
    return abs(new - old) / den


def _mean(xs):
    return sum(xs) / len(xs) if xs else None


# ---------------------------------------------------------------- summary
def _ptheta(data, n_vanes, omega, t_rev):
    t, p, T = data["chamber_p"]["t"], data["chamber_p"]["v"], data["chamber_T"]["v"]
    if len(t) < 2:
        return {"full_revolution": False, "points": [], "t_from": None, "t_to": None}
    t_last = t[-1]
    full = (t_last - t[0]) >= t_rev * (1 - 1e-9)
    t_from = t_last - t_rev if full else t[0]
    idx = [i for i in range(len(t)) if t[i] >= t_from - 1e-15]
    pitch = 360.0 / n_vanes
    nb = int(round(360.0 / PSI_BIN_DEG))
    sw = [0.0] * nb
    sp = [0.0] * nb
    sT = [0.0] * nb
    for k, i in enumerate(idx):
        # sample weight = half of adjacent intervals inside the span
        left = t[i] - t[idx[k - 1]] if k > 0 else 0.0
        right = t[idx[k + 1]] - t[i] if k + 1 < len(idx) else 0.0
        w = 0.5 * (left + right)
        psi = (pitch / 2.0 + omega * t[i] * 180.0 / math.pi - 180.0) % 360.0
        b = min(int(psi // PSI_BIN_DEG), nb - 1)
        sw[b] += w
        sp[b] += w * p[i]
        sT[b] += w * T[i]
    pts = [((b + 0.5) * PSI_BIN_DEG, sp[b] / sw[b], sT[b] / sw[b])
           for b in range(nb) if sw[b] > 0.0]
    return {"full_revolution": full, "points": pts, "t_from": t_from, "t_to": t_last}


def summarize(case_dir, avg_pitches=None, write=True):
    data = load_case(case_dir)
    case = data["case"]
    prm = case["params"]
    n = int(prm["n_vanes"])
    omega = float(case["omega"])
    t_rev = float(case["t_rev"])
    N = int(avg_pitches if avg_pitches else prm.get("avg_pitches", 2))
    N = max(N, 1)
    Tp = t_rev / n

    res = {
        "case_dir": os.path.abspath(case_dir),
        "n_vanes": n, "rpm": prm.get("rpm"), "omega": omega, "t_rev": t_rev,
        "t_pitch": Tp, "avg_pitches": N, "t_end_planned": case.get("t_end"),
    }
    series = [data["torque"], data["mdot_in"], data["mdot_out"]]
    if any(len(s["t"]) < 2 for s in series):
        res.update(t_last=None, revolutions=0.0, n_windows=0, complete=False,
                   windows=[], headline=None, convergence=None,
                   ptheta=_ptheta(data, n, omega, t_rev),
                   note="not enough samples yet")
        return _finish(res, case_dir, write)

    t_last = min(s["t"][-1] for s in series)
    t0 = data["t_start"]
    res["t_last"] = t_last
    res["t_first"] = t0
    res["revolutions"] = (t_last - t0) / t_rev
    tol = 1e-6 * Tp

    windows = []  # chronological
    k = 0
    while True:
        b = t_last - k * Tp
        a = b - Tp
        if a < t0 - tol:
            break
        a = max(a, t0)
        w = {"t0": a, "t1": b, "rev_end": (b - t0) / t_rev}
        for name, key in (("torque", "torque"), ("mdot_in", "mdot_in"),
                          ("mdot_out", "mdot_out")):
            st = _window(data[key]["t"], data[key]["v"], a, b)
            w[name] = st["mean"]
            if name == "torque":
                w["torque_min"], w["torque_max"] = st["min"], st["max"]
        windows.append(w)
        k += 1
    windows.reverse()
    for i, w in enumerate(windows):
        w["index"] = i
    nw = len(windows)
    res["n_windows"] = nw
    res["windows"] = windows
    res["complete"] = nw >= 2 * N

    if nw == 0:
        res.update(headline=None, convergence=None,
                   note="no complete pitch window yet (run incomplete)")
        res["ptheta"] = _ptheta(data, n, omega, t_rev)
        return _finish(res, case_dir, write)

    last = windows[-min(N, nw):]
    tq = _mean([w["torque"] for w in last])
    mi = _mean([w["mdot_in"] for w in last])
    mo = _mean([w["mdot_out"] for w in last])
    power = tq * omega
    res["headline"] = {
        "n_windows_used": len(last),
        "torque_Nm": tq,
        "power_W": power,
        "work_per_rev_J": tq * 2 * math.pi,
        "mdot_in_gps": mi * 1e3,
        "mdot_out_gps": mo * 1e3,
        "mass_imbalance": (mo - mi) / mi if mi else None,
        "specific_work_J_per_g": power / (mi * 1e3) if mi else None,
        "torque_min_Nm": min(w["torque_min"] for w in last),
        "torque_max_Nm": max(w["torque_max"] for w in last),
        "revolutions": res["revolutions"],
    }
    conv = {"complete": res["complete"], "torque_rel_change": None,
            "mdot_in_rel_change": None, "converged": False}
    if nw >= 2 * N:
        prev = windows[-2 * N:-N]
        conv["torque_rel_change"] = _rel_change(tq, _mean([w["torque"] for w in prev]))
        conv["mdot_in_rel_change"] = _rel_change(mi, _mean([w["mdot_in"] for w in prev]))
        conv["converged"] = (conv["torque_rel_change"] < 0.03
                             and conv["mdot_in_rel_change"] < 0.03)
    res["convergence"] = conv
    if not res["complete"]:
        res["note"] = ("INCOMPLETE: %d complete pitch window(s), need %d for a "
                       "convergence check; headline uses %d window(s)"
                       % (nw, 2 * N, len(last)))
    res["ptheta"] = _ptheta(data, n, omega, t_rev)
    return _finish(res, case_dir, write)


def _finish(res, case_dir, write):
    if write:
        try:
            with open(os.path.join(case_dir, "vane_result.json"), "w") as fh:
                json.dump(res, fh, indent=1)
            with open(os.path.join(case_dir, "vane_ptheta.csv"), "w") as fh:
                fh.write("psi_deg,p_Pa,T_K\n")
                for psi, p, T in res["ptheta"]["points"]:
                    fh.write("%.2f,%.6g,%.6g\n" % (psi, p, T))
        except OSError as e:
            res["write_error"] = str(e)
    return res


# ---------------------------------------------------------------- compare
def compare(result, lumped):
    h = result.get("headline") or {}
    pts = (result.get("ptheta") or {}).get("points") or []
    cfd = {
        "torque": (h.get("torque_Nm"), "N.m"),
        "power": (h.get("power_W"), "W"),
        "W_rev": (h.get("work_per_rev_J"), "J"),
        "mdot_total": (h["mdot_in_gps"] * 1e-3 if h.get("mdot_in_gps") is not None else None,
                       "kg/s (CFD inlet)"),
        "mdot_leak": (None, "kg/s"),
        "mdot_cells": (None, "kg/s"),
        "p_cell": (max(p for _, p, _ in pts) if pts else None, "Pa (CFD: chamber peak)"),
    }

    def f(x):
        return "-" if x is None else "%.4g" % x

    rows = [("quantity", "lumped", "CFD", "CFD/lumped")]
    for k, (cv, unit) in cfd.items():
        lv = lumped.get(k)
        ratio = cv / lv if (cv is not None and lv not in (None, 0)) else None
        rows.append(("%s [%s]" % (k, unit), f(lv), f(cv), f(ratio)))
    w = [max(len(r[i]) for r in rows) for i in range(4)]
    lines = [" | ".join(c.ljust(w[i]) for i, c in enumerate(r)) for r in rows]
    lines.insert(1, "-+-".join("-" * x for x in w))
    if not result.get("complete"):
        lines.append("(CFD run incomplete: values are preliminary)")
    return "\n".join(lines)


# ------------------------------------------------------------------- plot
def plot(case_dir, out_png, lumped_ptheta=None):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not available; skipping plot")
        return False
    data = load_case(case_dir)
    res = summarize(case_dir, write=False)
    t_rev = data["case"]["t_rev"]
    fig, ax = plt.subplots(3, 1, figsize=(8, 10))
    tq = data["torque"]
    ax[0].plot([t / t_rev for t in tq["t"]], tq["v"], lw=0.8)
    ax[0].set_xlabel("revolutions")
    ax[0].set_ylabel("shaft torque [N.m]")
    for key, lab in (("mdot_in", "inlet"), ("mdot_out", "outlet")):
        s = data[key]
        ax[1].plot([t / t_rev for t in s["t"]], [v * 1e3 for v in s["v"]], lw=0.8, label=lab)
    ax[1].set_xlabel("revolutions")
    ax[1].set_ylabel("mass flow [g/s]")
    ax[1].legend()
    pts = res["ptheta"]["points"]
    if pts:
        ax[2].plot([q[0] for q in pts], [q[1] / 1e5 for q in pts], label="CFD chamber 0")
    if lumped_ptheta:
        ax[2].plot([q[0] for q in lumped_ptheta], [q[1] / 1e5 for q in lumped_ptheta],
                   "--", label="lumped")
    ax[2].set_xlabel("psi from seal line [deg]")
    ax[2].set_ylabel("p [bar]")
    ax[2].legend()
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    return True


# -------------------------------------------------------------------- CLI
def _fmt(x, f="%.5g"):
    return "-" if x is None else f % x


def _pct(x, f="%.3f%%"):
    return "-" if x is None else f % (100.0 * x)


def format_summary(res):
    L = []
    L.append("case: %s" % res["case_dir"])
    L.append("n_vanes=%d  rpm=%s  omega=%.2f rad/s  t_rev=%.4g s  pitch=%.4g s  avg_pitches=%d"
             % (res["n_vanes"], res["rpm"], res["omega"], res["t_rev"],
                res["t_pitch"], res["avg_pitches"]))
    L.append("revolutions completed: %.3f   complete pitch windows: %d   status: %s"
             % (res.get("revolutions", 0.0), res.get("n_windows", 0),
                "COMPLETE" if res.get("complete") else "INCOMPLETE"))
    if res.get("note"):
        L.append("NOTE: " + res["note"])
    if res.get("windows"):
        L.append("")
        L.append("%4s %8s %12s %12s %12s" % ("win", "rev_end", "torque[N.m]",
                                              "mdot_in[g/s]", "mdot_out[g/s]"))
        for w in res["windows"]:
            L.append("%4d %8.3f %12.5g %12.5g %12.5g"
                     % (w["index"], w["rev_end"], w["torque"],
                        w["mdot_in"] * 1e3, w["mdot_out"] * 1e3))
    h = res.get("headline")
    if h:
        L.append("")
        L.append("headline (last %d window(s)):" % h["n_windows_used"])
        L.append("  torque        %s N.m   (min %s, max %s)"
                 % (_fmt(h["torque_Nm"]), _fmt(h["torque_min_Nm"]), _fmt(h["torque_max_Nm"])))
        L.append("  power         %s W" % _fmt(h["power_W"]))
        L.append("  work/rev      %s J" % _fmt(h["work_per_rev_J"]))
        L.append("  mdot in/out   %s / %s g/s   imbalance %s"
                 % (_fmt(h["mdot_in_gps"]), _fmt(h["mdot_out_gps"]),
                    _pct(h["mass_imbalance"], "%+.3f%%")))
        L.append("  specific work %s J/g" % _fmt(h["specific_work_J_per_g"]))
        c = res["convergence"]
        L.append("  convergence   d_torque %s  d_mdot_in %s  converged=%s%s"
                 % (_pct(c["torque_rel_change"]), _pct(c["mdot_in_rel_change"]),
                    c["converged"], "" if c["complete"] else "  (not assessable: incomplete)"))
    pt = res.get("ptheta", {})
    L.append("p-psi curve: %d bins (%s) -> vane_ptheta.csv"
             % (len(pt.get("points", [])),
                "last full revolution" if pt.get("full_revolution") else "PARTIAL revolution"))
    return "\n".join(L)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("case_dir")
    ap.add_argument("--avg-pitches", type=int, default=None)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    res = summarize(a.case_dir, a.avg_pitches)
    if not a.quiet:
        print(format_summary(res))
    return 0


if __name__ == "__main__":
    sys.exit(main())
