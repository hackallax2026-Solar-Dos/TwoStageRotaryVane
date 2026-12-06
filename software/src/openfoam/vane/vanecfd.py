#!/usr/bin/env python3
"""
Driver for the 2D sliding-vane OpenFOAM model. Run from WSL/Linux (needs docker, python3).

  vanecfd.py run   NAME [--preset hp|lp|single] [--set key=value ...] [--wait]
  vanecfd.py status
  vanecfd.py queue FILE.json [--cores N]    start many cases as cores free up
  vanecfd.py post  NAME [NAME ...] [--plot]
  vanecfd.py table NAME [NAME ...]          markdown table, CFD vs lumped estimate
  vanecfd.py stop  NAME [NAME ...]

Cases live in $VANE_CASES (default ~/vane-cfd-cases), outside the repository.
Parameters and their defaults are in vane_case.py (DEFAULTS, PRESETS).
Example: vanecfd.py run hp_gap15 --preset hp --set gap=0.015e-3 --set rpm=3000
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vane_case as vc      # noqa: E402
import vane_lumped as vl    # noqa: E402
import vane_post as vp      # noqa: E402

CASES = os.path.expanduser(os.environ.get("VANE_CASES", "~/vane-cfd-cases"))
IMAGE = os.environ.get("VANE_OF_IMAGE", "openfoam/openfoam11-paraview510")
ENV = "source /opt/openfoam11/etc/bashrc; export FOAM_USER_LIBBIN=/work/build LD_LIBRARY_PATH=/work/build:$LD_LIBRARY_PATH; "


def docker(cmd, name=None, detach=False):
    os.makedirs(CASES, exist_ok=True)
    os.makedirs(os.path.join(HERE, "build"), exist_ok=True)
    a = ["docker", "run", "--rm", "-u", f"{os.getuid()}:{os.getgid()}", "-v", f"{HERE}:/work",
         "-v", f"{CASES}:/cases", "-w", "/cases", "-e", "HOME=/tmp", "--entrypoint", "bash"]
    if name:
        a += ["--name", name]
    if detach:
        a += ["-d"]
    return subprocess.run(a + [IMAGE, "-c", ENV + cmd], check=True, capture_output=detach, text=True)


def parse_sets(sets):
    out = {}
    for s in sets or []:
        k, v = s.split("=", 1)
        if k not in vc.DEFAULTS:
            sys.exit(f"unknown parameter {k}; see DEFAULTS in vane_case.py")
        d = vc.DEFAULTS[k]
        if v.lower() in ("none", "open"):
            if k not in ("inlet_area", "exhaust_area"):
                sys.exit(f"{k} cannot be none")
            out[k] = "NONE"
        elif isinstance(d, tuple):
            out[k] = tuple(float(x) for x in v.split(","))
            if len(out[k]) != 2:
                sys.exit(f"{k} needs two comma-separated angles, e.g. {k}=30,90")
        elif isinstance(d, bool):
            out[k] = v.lower() in ("1", "true", "yes")
        elif isinstance(d, int):
            out[k] = int(float(v))
        else:
            out[k] = float(v)
    return out


def make_params(preset, sets):
    over = parse_sets(sets)
    p = vc.params(preset, **{k: v for k, v in over.items() if v != "NONE"})
    for k, v in over.items():
        if v == "NONE":
            p[k] = None
    return p


def start_case(name, preset="hp", sets=None, restart=False, force=False, wait=False):
    case = os.path.join(CASES, name)
    if os.path.exists(case) and not restart:
        if not force:
            sys.exit(f"{case} exists; use --restart to continue it, --force to delete and redo it, or another name")
        if not os.path.exists(os.path.join(case, "vane_case.json")):
            sys.exit(f"{case} is not a vane case; not deleting it")
        shutil.rmtree(case)
    docker("cd /work/vaneMotion && wmake libso > /work/build/log.wmake 2>&1")   # incremental
    if not restart:
        meta = vc.write_case(make_params(preset, sets), case)
        print(f"{name}: {meta['params']['rpm']:.0f} rpm, t_rev {meta['t_rev']*1e3:.2f} ms, {meta['params']['revs']} revs", flush=True)
    docker(f"cd {name} && ./Allrun", name=f"vanecfd-{name}", detach=not wait)
    print("finished" if wait else f"started container vanecfd-{name}; check with: vanecfd.py status", flush=True)


def cmd_run(a):
    start_case(a.name, a.preset, a.set, a.restart, a.force, a.wait)


def cores_in_use():
    names = subprocess.run(["docker", "ps", "--format", "{{.Names}}"], capture_output=True, text=True).stdout.split()
    n = 0
    for c in names:
        if c.startswith("vanecfd-"):
            try:
                n += json.load(open(os.path.join(CASES, c[8:], "vane_case.json")))["params"]["nproc"]
            except OSError:
                n += 4
    return n


def cmd_queue(a):
    """start the cases listed in a JSON file ([{name, preset, set: ["k=v", ...]}, ...]) as cores free up"""
    jobs = json.load(open(a.file))
    for j in jobs:
        need = make_params(j.get("preset", "hp"), j.get("set"))["nproc"]
        while cores_in_use() + need > a.cores:
            time.sleep(20)
        start_case(j["name"], j.get("preset", "hp"), j.get("set"), force=a.force)
    print("queue: all cases started", flush=True)


def progress(case):
    meta = json.load(open(os.path.join(case, "vane_case.json")))
    t, n, wall = 0.0, 0, 0.0
    log = os.path.join(case, "log.foamRun")
    state = "no log"
    if os.path.exists(log):
        with open(log, "rb") as f:
            f.seek(max(0, os.path.getsize(log) - 20000))
            tail = f.read().decode(errors="replace")
        for line in tail.splitlines():
            if line.startswith("Time = "):
                t = float(line.split()[2].rstrip("s"))
            elif line.startswith("ExecutionTime"):
                wall = float(line.split()[2])
        done = t >= meta["t_end"] * (1 - 1e-6) or "End" in tail.split()
        state = "FAILED" if "FOAM FATAL" in tail or "Floating point" in tail else ("done" if done else "running")
    return meta, t / meta["t_rev"], wall, state


def cmd_status(a):
    running = subprocess.run(["docker", "ps", "--format", "{{.Names}}"], capture_output=True, text=True).stdout.split()
    print(f"{'case':<22} {'state':<9} {'revs':>11} {'wall min':>9} {'eta min':>8}")
    for name in sorted(os.listdir(CASES)):
        case = os.path.join(CASES, name)
        if not os.path.exists(os.path.join(case, "vane_case.json")):
            continue
        meta, revs, wall, state = progress(case)
        if state == "running" and f"vanecfd-{name}" not in running:
            state = "stopped"
        total = meta["params"]["revs"]
        eta = wall * (total - revs) / revs / 60 if revs > 0 and state == "running" else 0
        print(f"{name:<22} {state:<9} {revs:5.2f}/{total:<5.2f} {wall/60:9.1f} {eta:8.1f}")


def lumped_for(case):
    p = json.load(open(os.path.join(case, "vane_case.json")))["params"]
    return p, vl.estimate(p, mode="cfd"), vl.estimate(p, mode="design")


def cmd_post(a):
    for name in a.names:
        case = os.path.join(CASES, name)
        res = vp.summarize(case)
        p, lc, ld = lumped_for(case)
        print(f"\n===== {name} =====")
        h = res.get("headline")
        if not h:
            print(res.get("note", "no complete window yet"))
            continue
        c = res["convergence"]
        print(f"revs {res['revolutions']:.2f}  windows used {h['n_windows_used']}  converged={c['converged']}  "
              f"(d_torque {c['torque_rel_change']}, d_mdot {c['mdot_in_rel_change']})")
        print("vs lumped, CFD-matched geometry and tip-only leak:")
        print(vp.compare(res, lc))
        print("vs lumped, design model (zero-thickness vanes, full leak area incl. end faces):")
        print(vp.compare(res, ld))
        if a.plot:
            vp.plot(case, os.path.join(case, f"{name}.png"), lumped_ptheta=vl.ideal_p_theta(p, mode="cfd"))


def cmd_table(a):
    print("| case | rpm | gap mm | p_in psig | p_out psig | conv | torque N.m CFD / est | power W CFD / est | flow g/s CFD / est | est leak g/s | J/g CFD / est | design-model: power W, flow g/s, J/g |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name in a.names:
        case = os.path.join(CASES, name)
        res = vp.summarize(case, write=False)
        p, lc, ld = lumped_for(case)
        h = res.get("headline")
        if not h:
            print(f"| {name} | incomplete |")
            continue
        g = lambda x: (x - vc.PA) / vc.PSI
        conv = "yes" if res["convergence"]["converged"] else "no"
        print(f"| {name} | {p['rpm']:.0f} | {p['gap']*1e3:.3f} | {g(p['p_in']):.1f} | {g(p['p_out']):.1f} | {conv} | "
              f"{h['torque_Nm']:.3f} / {lc['torque']:.3f} | {h['power_W']:.0f} / {lc['power']:.0f} | "
              f"{h['mdot_in_gps']:.2f} / {lc['mdot_total']*1e3:.2f} | {lc['mdot_leak']*1e3:.2f} | "
              f"{h['specific_work_J_per_g']:.1f} / {lc['spec_work']:.1f} | "
              f"{ld['power']:.0f}, {ld['mdot_total']*1e3:.2f}, {ld['spec_work']:.1f} |")


def cmd_stop(a):
    for name in a.names:
        subprocess.run(["docker", "stop", "-t", "2", f"vanecfd-{name}"], capture_output=True)
        print("stopped", name)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run"); r.add_argument("name"); r.add_argument("--preset", default="hp", choices=sorted(vc.PRESETS))
    r.add_argument("--set", action="append"); r.add_argument("--wait", action="store_true"); r.add_argument("--restart", action="store_true")
    r.add_argument("--force", action="store_true")
    r.set_defaults(f=cmd_run)
    sub.add_parser("status").set_defaults(f=cmd_status)
    u = sub.add_parser("queue"); u.add_argument("file"); u.add_argument("--cores", type=int, default=os.cpu_count() or 4)
    u.add_argument("--force", action="store_true"); u.set_defaults(f=cmd_queue)
    q = sub.add_parser("post"); q.add_argument("names", nargs="+"); q.add_argument("--plot", action="store_true"); q.set_defaults(f=cmd_post)
    t = sub.add_parser("table"); t.add_argument("names", nargs="+"); t.set_defaults(f=cmd_table)
    s = sub.add_parser("stop"); s.add_argument("names", nargs="+"); s.set_defaults(f=cmd_stop)
    a = ap.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
