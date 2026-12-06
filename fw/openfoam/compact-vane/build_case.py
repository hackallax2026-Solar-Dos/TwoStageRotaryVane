#!/usr/bin/env python3
"""Build a frozen-rotor 3D fluid mesh and OpenFOAM case for one vane stage."""

import argparse
import json
import math
from pathlib import Path
import shutil

import gmsh


HERE = Path(__file__).resolve().parent
OCC = gmsh.model.occ


def bore_distance(radius, eccentricity, angle):
    return (
        math.sqrt(radius**2 - (eccentricity * math.sin(angle))**2)
        - eccentricity * math.cos(angle)
    )


def port_window(radius, eccentricity, arc, area_fractions, depth):
    """Extrude the curved plate window from z=-depth to just inside the bore."""
    start, end = map(math.radians, arc)
    angles = [start + (end - start) * index / 32 for index in range(33)]
    tangent_radius = radius - eccentricity
    curves = []
    endpoints = []
    for fraction in area_fractions:
        points = []
        for angle in angles:
            outer = bore_distance(radius, eccentricity, angle)
            radial = math.sqrt(tangent_radius**2 + fraction * (outer**2 - tangent_radius**2))
            points.append(OCC.addPoint(radial * math.sin(angle),
                                       eccentricity + radial * math.cos(angle), -depth))
        curves.append(OCC.addSpline(points))
        endpoints.append((points[0], points[-1]))
    inner, outer = endpoints
    loop = OCC.addWire([curves[0], OCC.addLine(inner[1], outer[1]),
                        -curves[1], OCC.addLine(outer[0], inner[0])])
    face = OCC.addPlaneSurface([loop])
    return next(tag for dim, tag in OCC.extrude([(2, face)], 0, 0, depth + 0.01)
                if dim == 3)


def radial_box(inner, outer, width, z, length, eccentricity, angle):
    box = OCC.addBox(inner, eccentricity - width / 2, z, outer - inner, width, length)
    OCC.rotate([(3, box)], 0, eccentricity, z, 0, 0, 1, math.pi / 2 - angle)
    return (3, box)


def fluid_domain(stage, shared, phase):
    radius = stage["bore_mm"] / 2
    eccentricity = stage["eccentricity_mm"]
    rotor_radius = stage["rotor_outer_diameter_mm"] / 2
    rotor_length = stage["rotor_length_mm"]
    end_gap = shared["rotor_end_gap_per_face_mm"]
    height = rotor_length + 2 * end_gap
    gap = radius - eccentricity - rotor_radius
    if not math.isclose(gap, shared["minimum_radial_gap_mm"], abs_tol=0.001):
        raise ValueError("Bore, offset and rotor diameter disagree with the specified radial gap")
    if not math.isclose(rotor_length - stage["vane_axial_length_mm"],
                        shared["vane_axial_reduction_mm"], abs_tol=0.001):
        raise ValueError("Rotor and vane lengths disagree with the specified axial reduction")
    if shared["vane_thickness_mm"] >= shared["slot_width_mm"]:
        raise ValueError("Vane thickness must be smaller than the finished slot width")
    depth = shared["port_reference_extension_mm"]
    count = shared["vane_count"]
    angles = [math.radians(phase + i * 360 / count) for i in range(count)]
    bore = OCC.addCylinder(0, 0, 0, 0, 0, height, radius)
    windows = [
        (3, port_window(radius, eccentricity, arc, shared["port_radial_area_fractions"], depth))
        for arc in (stage["inlet_angles_deg"], shared["outlet_angles_deg"])
    ]
    air, _ = OCC.fuse([(3, bore)], windows)

    rotor = OCC.addCylinder(0, eccentricity, end_gap, 0, 0, rotor_length, rotor_radius)
    slot_bottom = rotor_radius - stage["slot_depth_mm"]
    slots = [
        radial_box(slot_bottom, rotor_radius + 1, shared["slot_width_mm"],
                   end_gap - 0.01, rotor_length + 0.02, eccentricity, angle)
        for angle in angles
    ]
    slotted_rotor, _ = OCC.cut([(3, rotor)], slots)
    vane_solids = []
    tip_radius = radius - shared["vane_tip_gap_mm"]
    vane_length = stage["vane_axial_length_mm"]
    vane_z = (height - vane_length) / 2
    for angle in angles:
        tip = bore_distance(tip_radius, eccentricity, angle)
        root = tip - stage["vane_radial_length_mm"]
        if root <= slot_bottom or tip <= rotor_radius:
            raise ValueError(f"Vane does not fit the slot at {math.degrees(angle):.2f} degrees")
        box = radial_box(root, radius + eccentricity + 1, shared["vane_thickness_mm"],
                         vane_z, vane_length, eccentricity, angle)
        tip_envelope = OCC.addCylinder(0, 0, 0, 0, 0, height, tip_radius)
        blade, _ = OCC.intersect([box], [(3, tip_envelope)])
        vane_solids.extend(blade)

    fluid, _ = OCC.cut(air, slotted_rotor + vane_solids)
    OCC.synchronize()
    if len(fluid) != 1:
        raise RuntimeError(f"Expected one connected fluid volume, found {len(fluid)}")
    patches = {name: [] for name in ("inlet", "outlet", "rotorVanes", "housing")}
    for dim, tag in gmsh.model.getBoundary(fluid, oriented=False):
        _, _, z_min, _, _, z_max = gmsh.model.getBoundingBox(dim, tag)
        if abs(z_min + depth) < 0.001 and abs(z_max + depth) < 0.001:
            x, _, _ = OCC.getCenterOfMass(dim, tag)
            patch = "inlet" if x > 0 else "outlet"
        elif z_min >= end_gap - 0.001 and z_max <= height - end_gap + 0.001:
            patch = "rotorVanes"
        else:
            patch = "housing"
        patches[patch].append(tag)
    if any(not faces for faces in patches.values()):
        raise RuntimeError(f"Empty stage patches: {patches}")
    for name, faces in patches.items():
        gmsh.model.addPhysicalGroup(2, faces, name=name)
    gmsh.model.addPhysicalGroup(3, [fluid[0][1]], name="air")


def write_fields(case, stage):
    for field in ("p", "T", "U"):
        template = (HERE / "template" / "0" / field).read_text()
        for key in ("inlet_pressure_pa", "outlet_pressure_pa", "inlet_temperature_k"):
            template = template.replace(f"@{key}@", str(stage[key]))
        (case / "0" / field).write_text(template)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("hp", "lp"), required=True)
    parser.add_argument("--phase", type=float, default=None, help="first vane angle in degrees")
    parser.add_argument("--mesh-mm", type=float, default=1.0, help="maximum target cell size in mm")
    parser.add_argument("--output", type=Path, required=True, help="new case directory")
    parser.add_argument("--design", type=Path, default=HERE / "design.json")
    args = parser.parse_args()
    if args.mesh_mm <= 0:
        parser.error("--mesh-mm must be positive")
    model = json.loads(args.design.read_text())
    stage = model["stages"][args.stage]
    phase = (model["nominal_operating_point"]["rotor_phase_deg"]
             if args.phase is None else args.phase)
    phase %= 360 / model["shared"]["vane_count"]
    if args.output.exists():
        parser.error("--output must be a new directory")
    gmsh.initialize()
    try:
        gmsh.model.add(f"{args.stage}-phase-{phase:.2f}")
        fluid_domain(stage, model["shared"], phase)
        gmsh.option.setNumber("Mesh.MeshSizeMax", args.mesh_mm)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 16)
        gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
        gmsh.option.setNumber("Mesh.ScalingFactor", 0.001)
        gmsh.model.mesh.generate(3)
        shutil.copytree(HERE / "template", args.output)
        write_fields(args.output, stage)
        (args.output / "inputs.json").write_text(json.dumps(
            {"stage": args.stage, "phase_deg": phase, "mesh_mm": args.mesh_mm, "design": model},
            indent=2) + "\n")
        gmsh.write(str(args.output / "stage.msh"))
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()
