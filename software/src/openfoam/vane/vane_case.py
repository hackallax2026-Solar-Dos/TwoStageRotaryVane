#!/usr/bin/env python3
"""
Parametric 2D sliding-vane air motor case for OpenFOAM 11 (standard library only).

One stage is modelled as a slab of axial length L (one cell thick), so forces, torque
and mass flow come out in real units for that stage.

Frame: rotor axis at the origin, stator centre at (+e, 0), rotation about +z
(counter-clockwise). The largest gap is at +x, the seal line at -x. Port angles are
given like the design notes: degrees from the seal line in the direction of rotation.

Mesh: block-structured crescent that rotates and stretches with the rotor
(vaneMotion library), plus stationary port stubs joined through a non-conformal
coupling on the stator surface. Stator faces not over a port stay a wall.

What is and is not resolved (v1)
  resolved   cell filling/expansion/exhaust at speed, tip-gap leakage past the vanes
             and across the seal land, vane thickness, port timing
  idealised  ports are radial slots through the stator with a throat of area
             cd_port * area (the real ports are axial kidneys in the end plates)
  missing    end-face (axial) leakage, vane friction, 3D effects, turbulence model
"""
import json
import math
import os

PA = 101325.0
PSI = 6894.757293168
R_AIR = 287.05
GAMMA = 1.4
CP = GAMMA * R_AIR / (GAMMA - 1)


def psig(x):
    return x * PSI + PA


DEFAULTS = dict(
    # ---- geometry (SI) ----
    Rh=0.020,              # housing (stator) radius
    ecc=0.30,              # rotor offset e / Rh
    L=0.015057,            # axial length of the stage
    n_vanes=6,
    vane_t=0.002,          # vane thickness (ASSUMPTION: not fixed in the design notes)
    gap=0.03e-3,           # vane tip clearance (the lumped model's leak gap)
    seal_clear=0.06e-3,    # rotor-to-stator clearance at the seal line (must exceed gap)
    inlet=(30.0, 90.0),    # port arc, deg from seal line in the direction of rotation
    exhaust=(210.0, 320.0),
    inlet_area=56.9e-6,    # geometric port area, m2 (None = whole arc open)
    exhaust_area=None,
    cd_port=0.7,           # throat area in the CFD = cd_port * area
    # ---- operating point ----
    rpm=4095.0,
    p_in=psig(49.8),       # total pressure upstream of the inlet port, Pa abs
    T_in=294.3,            # K
    p_out=psig(18.6),      # back pressure at the exhaust, Pa abs
    T_back=294.3,          # temperature of any air drawn back in through the exhaust
    # ---- mesh ----
    dphi=1.0,              # circumferential cell size, deg
    n_rad=16,              # cells across the chamber
    n_tip=2,               # cells across the tip clearance (sets the time step)
    # ---- run ----
    revs=2.0,
    avg_pitches=2,         # average the last N vane pitches
    max_co=2.0,            # 5 runs 3x faster but gives noisy, ~80 % too high mass flow (see docs)
    n_outer=2,
    transonic=False,       # transonic pressure equation (sensitivity check for the choked gap jets)
    correct_phi=False,     # flux correction after each mesh move (slow; not needed with fixed topology)
    nproc=4,               # small mesh: more cases at once beats more cores per case
    write_deg=30.0,
)

# Stage presets. Operating points are the lumped model's t = 0 state on the measured
# supply (real_supply.py, compound 22/59 cc, offset 0.30, ports on both faces, 4:1, 16 ohm;
# advait/docs/air-motor-design @ 2fda11f): 4,095 rpm, hose outlet 49.8 psig,
# interstage 18.6 psig, interstage temperature 245 K.
PRESETS = {
    "hp": dict(),
    "lp": dict(Rh=0.028, L=0.021054, inlet=(30.0, 67.5), inlet_area=43.0e-6,
               p_in=psig(18.6), T_in=245.2, p_out=PA, T_back=294.3),
    # best single vane on the measured supply: 20 cc, offset 0.35, 50% close, 8:1, 30 ohm
    "single": dict(Rh=0.019522, ecc=0.35, L=0.012559, inlet=(30.0, 77.0), inlet_area=33.9e-6,
                   rpm=10642.0, p_in=psig(35.1), p_out=PA),
}


def params(preset="hp", **over):
    p = dict(DEFAULTS)
    p.update(PRESETS[preset])
    p.update({k: v for k, v in over.items() if v is not None})
    p["preset"] = preset
    p["e"] = p["ecc"] * p["Rh"]
    p["r"] = p["Rh"] - p["e"] - p["seal_clear"]
    p["Rt"] = p["Rh"] - p["gap"]
    if p["seal_clear"] <= p["gap"]:
        raise ValueError("seal_clear must be larger than gap")
    return p


def rho(phi, R, e):
    """distance from the rotor axis to a stator-centred circle of radius R along angle phi"""
    return e * math.cos(phi) + math.sqrt(R * R - (e * math.sin(phi)) ** 2)


# --------------------------------------------------------------------------- mesh
class Blocks:
    def __init__(self, L):
        self.L = L
        self.verts, self.blocks, self.edges, self.patches = [], [], [], {}
        self._edge_keys = set()

    def vert2d(self, x, y):
        """one 2D point -> (index at z=0, index at z=L)"""
        self.verts.append((x, y, 0.0))
        self.verts.append((x, y, self.L))
        return (len(self.verts) - 2, len(self.verts) - 1)

    def arc(self, P, Q, mid):
        key = (min(P[0], Q[0]), max(P[0], Q[0]))
        if key in self._edge_keys:
            return
        self._edge_keys.add(key)
        for k, z in ((0, 0.0), (1, self.L)):
            self.edges.append(f"    arc {P[k]} {Q[k]} ({mid[0]:.10g} {mid[1]:.10g} {z:.10g})")

    def face(self, patch, ids):
        self.patches.setdefault(patch, []).append("(" + " ".join(str(i) for i in ids) + ")")

    def block(self, A, B, C, D, n1, n2, zone, xmin=None, xmax=None, ymin=None, ymax=None):
        """A->B is local x (radial), A->D is local y (circumferential, CCW)"""
        ids = [A[0], B[0], C[0], D[0], A[1], B[1], C[1], D[1]]
        self.blocks.append(f"    hex ({' '.join(map(str, ids))}) {zone} ({n1} {n2} 1) simpleGrading (1 1 1)")
        if xmin:
            self.face(xmin, (A[0], A[1], D[1], D[0]))
        if xmax:
            self.face(xmax, (B[0], C[0], C[1], B[1]))
        if ymin:
            self.face(ymin, (A[0], B[0], B[1], A[1]))
        if ymax:
            self.face(ymax, (D[0], D[1], C[1], C[0]))
        self.face("frontAndBack", (A[0], D[0], C[0], B[0]))
        self.face("frontAndBack", (A[1], B[1], C[1], D[1]))


def _stator_angle(phi, R, e):
    d = rho(phi, R, e)
    return math.atan2(d * math.sin(phi), d * math.cos(phi) - e)


def _mid_on_stator_circle(phi_a, phi_b, R, e):
    a, b = _stator_angle(phi_a, R, e), _stator_angle(phi_b, R, e)
    while b <= a:
        b += 2 * math.pi
    m = 0.5 * (a + b)
    return (e + R * math.cos(m), R * math.sin(m))


def build_blocks(p):
    Rh, e, r, Rt, L, N = p["Rh"], p["e"], p["r"], p["Rt"], p["L"], p["n_vanes"]
    dphi = math.radians(p["dphi"])
    ds = Rh * dphi
    hw = 0.5 * p["vane_t"] / (r + e)                # vane half-angle (wedge-shaped vane)
    pitch = 2 * math.pi / N
    n_phi = max(4, round((pitch - 2 * hw) / dphi))
    n_vane = max(3, round(2 * hw / dphi))
    m = Blocks(L)

    def col(phi):
        """rotor-surface, tip-circle and stator vertices on one ray"""
        out = []
        for d in (r, rho(phi, Rt, e), rho(phi, Rh, e)):
            out.append(m.vert2d(d * math.cos(phi), d * math.sin(phi)))
        return out

    lo = [col(i * pitch - hw) for i in range(N)]    # trailing side of vane i (smaller angle)
    hi = [col(i * pitch + hw) for i in range(N)]    # leading side of vane i

    def arcs(ca, cb, pa, pb, levels):
        pm = 0.5 * (pa + pb)
        for lvl in levels:
            if lvl == 0:
                mid = (r * math.cos(pm), r * math.sin(pm))
            else:
                mid = _mid_on_stator_circle(pa, pb, Rt if lvl == 1 else Rh, e)
            m.arc(ca[lvl], cb[lvl], mid)

    for i in range(N):
        j = (i + 1) % N
        pa, pb = i * pitch + hw, (i + 1) * pitch - hw
        a, b = hi[i], lo[j]
        arcs(a, b, pa, pb, (0, 1, 2))
        m.block(a[0], a[1], b[1], b[0], p["n_rad"], n_phi, f"chamber{i}",
                xmin="rotor", ymin="vanes", ymax="vanes")
        m.block(a[1], a[2], b[2], b[1], p["n_tip"], n_phi, "tip", xmax="statorSlide")
        a, b = lo[i], hi[i]
        arcs(a, b, i * pitch - hw, i * pitch + hw, (1, 2))
        m.block(a[1], a[2], b[2], b[1], p["n_tip"], n_vane, "tip", xmin="vanes", xmax="statorSlide")

    # ---- stationary port stubs (stator-centred polar coordinates) ----
    def sv(alpha, R):
        return m.vert2d(e + R * math.cos(alpha), R * math.sin(alpha))

    def sarc(P, Q, a0, a1, R):
        am = 0.5 * (a0 + a1)
        m.arc(P, Q, (e + R * math.cos(am), R * math.sin(am)))

    info = {}

    def port(name, arc_deg, area, patch):
        pa, pb = (math.pi + math.radians(x) for x in arc_deg)
        a0, a1 = _stator_angle(pa, Rh, e), _stator_angle(pb, Rh, e)
        while a1 <= a0:
            a1 += 2 * math.pi
        arc_len = Rh * (a1 - a0)
        w = None if area is None else p["cd_port"] * area / L
        if w is None or w > 0.8 * arc_len:
            h = max(1.5e-3, 4 * ds)
            n_h, n_a = max(4, round(h / ds)), max(4, round(arc_len / ds))
            A, B, C, D = sv(a0, Rh), sv(a0, Rh + h), sv(a1, Rh + h), sv(a1, Rh)
            sarc(A, D, a0, a1, Rh)
            sarc(B, C, a0, a1, Rh + h)
            m.block(A, B, C, D, n_h, n_a, "ports", xmin="portSlide", xmax=patch,
                    ymin="portWalls", ymax="portWalls")
            info[name] = dict(open_width=arc_len, throat=None)
            return
        h = min(max(2 * w, 1.5e-3), 6e-3)           # distribution plenum height
        ht = max(w, 1.0e-3)                         # throat length
        R1, R2 = Rh + h, Rh + h + ht
        ac = 0.5 * (a0 + a1)
        am0, am1 = ac - 0.5 * w / R1, ac + 0.5 * w / R1
        n_h, n_t = max(4, round(h / ds)), max(4, round(ht / ds))
        n_mid = max(6, round(w / ds))
        n_side = max(3, round(R1 * (am0 - a0) / ds))
        cols = [(sv(a, Rh), sv(a, R1)) for a in (a0, am0, am1, a1)]
        angs = (a0, am0, am1, a1)
        for k, n in enumerate((n_side, n_mid, n_side)):
            (A, B), (D, C) = cols[k], cols[k + 1]
            sarc(A, D, angs[k], angs[k + 1], Rh)
            sarc(B, C, angs[k], angs[k + 1], R1)
            m.block(A, B, C, D, n_h, n, "ports", xmin="portSlide",
                    xmax=None if k == 1 else "portWalls",
                    ymin="portWalls" if k == 0 else None, ymax="portWalls" if k == 2 else None)
        T0, T1 = sv(am0, R2), sv(am1, R2)
        sarc(T0, T1, am0, am1, R2)
        m.block(cols[1][1], T0, T1, cols[2][1], n_t, n_mid, "ports", xmax=patch,
                ymin="portWalls", ymax="portWalls")
        info[name] = dict(open_width=arc_len, throat=w)

    port("inlet", p["inlet"], p["inlet_area"], "inlet")
    port("exhaust", p["exhaust"], p["exhaust_area"], "outlet")
    info.update(n_phi=n_phi, n_vane=n_vane, vane_half_angle_deg=math.degrees(hw))
    return m, info


HEADER = """FoamFile
{{
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""


def _write(case, rel, cls, body):
    path = os.path.join(case, rel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="\n") as f:
        f.write(HEADER.format(cls=cls, obj=os.path.basename(rel)) + "\n" + body.strip() + "\n")


def block_mesh_dict(m):
    types = dict(rotor="wall", vanes="wall", statorSlide="wall", portSlide="wall", portWalls="wall",
                 inlet="patch", outlet="patch", frontAndBack="empty")
    s = "convertToMeters 1;\n\nvertices\n(\n"
    s += "\n".join(f"    ({x:.10g} {y:.10g} {z:.10g})" for x, y, z in m.verts)
    s += "\n);\n\nblocks\n(\n" + "\n".join(m.blocks) + "\n);\n\nedges\n(\n" + "\n".join(m.edges) + "\n);\n\nboundary\n(\n"
    for name, faces in m.patches.items():
        s += f"    {name}\n    {{\n        type {types[name]};\n        faces\n        (\n"
        s += "\n".join("            " + f for f in faces) + "\n        );\n    }\n"
    s += ");\n"
    return s


def write_case(p, case):
    m, info = build_blocks(p)
    omega = p["rpm"] * 2 * math.pi / 60
    t_rev = 2 * math.pi / omega
    t_end = p["revs"] * t_rev
    t_deg = t_rev / 360
    t_ramp = 0.05 * t_rev
    walls = '"(rotor|vanes|portWalls|statorSlide|portSlide)"'

    _write(case, "system/blockMeshDict", "dictionary", block_mesh_dict(m))

    _write(case, "0/p", "volScalarField", f"""
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform {p['p_out']:.8g};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet
    {{
        type            uniformTotalPressure;
        p0              table ((0 {p['p_out']:.8g}) ({t_ramp:.6g} {p['p_in']:.8g}));
        gamma           {GAMMA};
        value           uniform {p['p_out']:.8g};
    }}
    outlet
    {{
        type            totalPressure;
        p0              uniform {p['p_out']:.8g};
        gamma           {GAMMA};
        value           uniform {p['p_out']:.8g};
    }}
    {walls}
    {{
        type            zeroGradient;
    }}
}}
""")
    _write(case, "0/U", "volVectorField", """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    "(inlet|outlet)"
    {
        type            pressureInletOutletVelocity;
        value           uniform (0 0 0);
    }
    "(rotor|vanes)"
    {
        type            movingWallVelocity;
        value           uniform (0 0 0);
    }
    "(portWalls|statorSlide|portSlide)"
    {
        type            noSlip;
    }
}
""")
    _write(case, "0/T", "volScalarField", f"""
dimensions      [0 0 0 1 0 0 0];
internalField   uniform {p['T_in']:.6g};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet
    {{
        type            totalTemperature;
        T0              uniform {p['T_in']:.6g};
        gamma           {GAMMA};
        value           uniform {p['T_in']:.6g};
    }}
    outlet
    {{
        type            inletOutlet;
        inletValue      uniform {p['T_back']:.6g};
        value           uniform {p['T_back']:.6g};
    }}
    {walls}
    {{
        type            zeroGradient;
    }}
}}
""")
    _write(case, "constant/physicalProperties", "dictionary", f"""
thermoType
{{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleInternalEnergy;
}}
mixture
{{
    specie          {{ molWeight {8314.462618 / R_AIR:.6f}; }}
    thermodynamics  {{ Cp {CP:.4f}; Hf 0; }}
    transport       {{ mu 1.82e-05; Pr 0.71; }}
}}
""")
    _write(case, "constant/momentumTransport", "dictionary", "simulationType  laminar;")
    _write(case, "constant/dynamicMeshDict", "dictionary", f"""
mover
{{
    type            motionSolver;
    libs            ("libfvMeshMovers.so" "libvaneMotion.so");
    motionSolver    vane;
    rotorRadius     {p['r']:.10g};
    statorRadius    {p['Rh']:.10g};
    tipRadius       {p['Rt']:.10g};
    statorOffset    {p['e']:.10g};
    rpm             {p['rpm']:.10g};
    staticZone      ports;
}}
""")
    _write(case, "system/controlDict", "dictionary", f"""
application     foamRun;
solver          fluid;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {t_end:.8g};
deltaT          1e-8;
adjustTimeStep  yes;
maxCo           {p['max_co']};
maxDeltaT       {0.1 * t_deg:.6g};
writeControl    adjustableRunTime;
writeInterval   {p['write_deg'] * t_deg:.8g};
purgeWrite      0;
writeFormat     binary;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable yes;

functions
{{
    torque
    {{
        type            forces;
        libs            ("libforces.so");
        patches         (rotor vanes);
        CofR            (0 0 0);
        writeControl    timeStep;
        writeInterval   5;
    }}
    inletFlow
    {{
        type            surfaceFieldValue;
        libs            ("libfieldFunctionObjects.so");
        select          patch;
        patch           inlet;
        fields          (phi);
        operation       sum;
        writeFields     false;
        writeControl    timeStep;
        writeInterval   5;
    }}
    outletFlow
    {{
        $inletFlow;
        patch           outlet;
    }}
    chamber0
    {{
        type            volFieldValue;
        libs            ("libfieldFunctionObjects.so");
        select          cellZone;
        cellZone        chamber0;
        fields          (p T);
        operation       volAverage;
        writeFields     false;
        writeControl    timeStep;
        writeInterval   5;
    }}
}}
""")
    _write(case, "system/fvSchemes", "dictionary", """
ddtSchemes      { default Euler; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss limitedLinearV 1;
    div(phi,e)      Gauss limitedLinear 1;
    div(phi,K)      Gauss limitedLinear 1;
    div(phi,(p|rho)) Gauss limitedLinear 1;
    div(phid,p)     Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes   { default limited 0.5; }
""")
    _write(case, "system/fvSolution", "dictionary", f"""
solvers
{{
    p
    {{
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-8;
        relTol          0.01;
    }}
    pFinal          {{ $p; relTol 0; }}
    "pcorr.*"       {{ solver PCG; preconditioner DIC; tolerance 1e-3; relTol 0; }}
    MeshPhi
    {{
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-2;
        relTol          0;
    }}
    "(rho|U|e)"
    {{
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-8;
        relTol          0.01;
    }}
    "(rho|U|e)Final" {{ $U; relTol 0; }}
}}
PIMPLE
{{
    momentumPredictor   yes;
    transonic           {'yes' if p['transonic'] else 'no'};
    correctMeshPhi      yes;
    correctPhi          {'yes' if p['correct_phi'] else 'no'};
    nOuterCorrectors    {p['n_outer']};
    nCorrectors         2;
    nNonOrthogonalCorrectors 1;
}}
relaxationFactors {{ equations {{ ".*" 1; }} }}
""")
    _write(case, "system/fvConstraints", "dictionary", f"""
limitp
{{
    type            limitPressure;
    min             {0.2 * min(p['p_out'], PA):.6g};
    max             {1.5 * p['p_in']:.6g};
}}
limitT
{{
    type            limitTemperature;
    select          all;
    min             60;
    max             600;
}}
""")
    _write(case, "system/decomposeParDict", "dictionary", f"""
numberOfSubdomains {p['nproc']};
method          scotch;
""")
    run = "foamRun" if p["nproc"] <= 1 else f"mpirun -np {p['nproc']} foamRun -parallel"
    dec = "" if p["nproc"] <= 1 else "[ -d processor0 ] || decomposePar > log.decomposePar 2>&1\n"
    with open(os.path.join(case, "Allrun"), "w", newline="\n") as f:
        f.write(f"""#!/bin/bash
# Generated by vane_case.py. Run inside the OpenFOAM container (see dk.sh).
cd "${{0%/*}}" || exit 1
set -e
if [ ! -f constant/polyMesh/points ]; then
    blockMesh > log.blockMesh 2>&1
    createNonConformalCouples -overwrite statorSlide portSlide > log.createNCC 2>&1
    checkMesh > log.checkMesh 2>&1
fi
{dec}{run} > log.foamRun 2>&1
""")
    os.chmod(os.path.join(case, "Allrun"), 0o755)
    meta = dict(params=p, mesh=info, omega=omega, t_rev=t_rev, t_end=t_end)
    with open(os.path.join(case, "vane_case.json"), "w", newline="\n") as f:
        json.dump(meta, f, indent=1)
    return meta
