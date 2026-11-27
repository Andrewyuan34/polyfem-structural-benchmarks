#!/usr/bin/env python3
"""Generate CAEFEM 1-3 cantilever meshes and PolyFEM input configs.

Only the Python standard library is required. Run from any directory:
    python generate_straight_cantilevers.py
    python generate_straight_cantilevers.py --check
"""

import argparse
import hashlib
import json
import math
from pathlib import Path


LENGTH, HEIGHT, THICKNESS = 6.0, 0.2, 0.1
YOUNG, POISSON, FORCE = 1.0e7, 0.3, 1.0
SHAPES = {"regular": 1, "trapezoidal": 2, "parallelogram": 3}
LOADS = ("tip_nodal", "uniform_end_traction")
HERE = Path(__file__).resolve().parent


def macro_shift(shape, index):
    """Top-edge x shift, keeping end faces vertical and each macro area equal."""
    if index in (0, 6) or shape == "regular":
        return 0.0
    if shape == "trapezoidal":
        return (-1 if index % 2 else 1) * HEIGHT / 2
    if shape == "parallelogram":
        return HEIGHT / 2
    raise ValueError(shape)


def generate_mesh(shape, refinement):
    """Subdivide the six base bilinear quads without changing the boundary."""
    n = 2 ** refinement
    vertices = []
    for j in range(n + 1):
        eta = j / n
        for i in range(6 * n + 1):
            macro = min(i // n, 5)
            xi = i / n - macro
            shift = (1 - xi) * macro_shift(shape, macro) + xi * macro_shift(shape, macro + 1)
            x = i / n + shift * (2 * eta - 1)
            y = HEIGHT * (eta - 0.5)
            vertices.append((x, y))
    stride = 6 * n + 1
    cells = []
    for j in range(n):
        for i in range(6 * n):
            a = j * stride + i
            cells.append((a, a + 1, a + 1 + stride, a + stride))
    return vertices, cells


def signed_area(points):
    return sum(a[0] * b[1] - a[1] * b[0] for a, b in zip(points, points[1:] + points[:1])) / 2


def jacobian_det(points, xi, eta):
    dx = [-(1 - eta), 1 - eta, eta, -eta]
    dy = [-(1 - xi), -xi, xi, 1 - xi]
    xx = sum(w * p[0] for w, p in zip(dx, points))
    xy = sum(w * p[1] for w, p in zip(dx, points))
    yx = sum(w * p[0] for w, p in zip(dy, points))
    yy = sum(w * p[1] for w, p in zip(dy, points))
    return xx * yy - xy * yx


def validate_mesh(vertices, cells, refinement):
    n = 2 ** refinement
    assert len(cells) == 6 * n * n
    assert len(vertices) == (6 * n + 1) * (n + 1)
    total_area = 0.0
    min_jacobian = math.inf
    for cell in cells:
        points = [vertices[v] for v in cell]
        area = signed_area(points)
        assert area > 0
        total_area += area
        for xi, eta in ((0, 0), (1, 0), (1, 1), (0, 1)):
            min_jacobian = min(min_jacobian, jacobian_det(points, xi, eta))
    assert min_jacobian > 0
    assert math.isclose(total_area, LENGTH * HEIGHT, rel_tol=1e-11)
    assert sum(math.dist(p, (LENGTH, HEIGHT / 2)) < 1e-8 for p in vertices) == 1
    assert sum(abs(p[0]) < 1e-8 for p in vertices) == n + 1
    assert sum(abs(p[0] - LENGTH) < 1e-8 for p in vertices) == n + 1
    return {"vertices": len(vertices), "elements": len(cells), "total_area": total_area,
            "minimum_corner_jacobian": min_jacobian}


def mesh_text(vertices, cells):
    rows = ["# CAEFEM-inspired beam; coherent source length units; CCW quads."]
    rows += [f"v {x:.17g} {y:.17g} 0" for x, y in vertices]
    rows += ["f " + " ".join(str(v + 1) for v in cell) for cell in cells]
    return "\n".join(rows) + "\n"


def config(shape, refinement, degree, load_model):
    geometry = {
        "mesh": f"../meshes/{shape}_r{refinement}.obj",
        "surface_selection": [
            {"id": 1, "axis": "-x", "position": 1e-8, "relative": False},
            {"id": 2, "axis": "x", "position": LENGTH - 1e-8, "relative": False},
        ],
    }
    boundary = {"rhs": [0, 0], "dirichlet_boundary": [{"id": 1, "value": [0, 0]}]}
    if load_model == "tip_nodal":
        geometry["point_selection"] = [{"id": 3, "center": [LENGTH, HEIGHT / 2],
                                         "radius": 1e-8, "relative": False}]
        boundary["nodal_neumann_boundary"] = [{"id": 3, "value": [0, FORCE / THICKNESS]}]
    else:
        boundary["neumann_boundary"] = [{"id": 2, "value": [0, FORCE / (THICKNESS * HEIGHT)]}]
    return {
        "geometry": geometry,
        "space": {"discr_order": degree},
        "materials": {"type": "HookeLinearElasticity", "E": YOUNG, "nu": POISSON},
        "boundary_conditions": boundary,
        "solver": {"linear": {"solver": "Eigen::SimplicialLDLT"}},
        "output": {
            "json": "stats.json",
            "data": {"nodes": "nodes.txt", "solution": "solution.txt",
                     "advanced": {"reorder_nodes": False}},
            "paraview": {"file_name": "beam.vtu", "high_order_mesh": True},
        },
    }


def source_metadata():
    return {
        "primary": [
            {"problem_number": problem, "page": f"https://web.archive.org/web/20171108012757/https://caefem.com/problem_{problem}.htm",
             "drawing": f"https://web.archive.org/web/20171108012757/https://caefem.com/{drawing}"}
            for problem, drawing in ((1, "baa2.h2.gif"), (2, "bba2.h1.gif"), (3, "bca2.h3.gif"))
        ],
        "original_reference": {"authors": "R. H. MacNeal and R. L. Harder", "year": 1985,
                               "title": "A proposed standard set of problems to test finite element accuracy",
                               "doi": "10.1016/0168-874X(85)90003-4"},
        "corroborating_geometry_only": "https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/ans_vm/Hlp_V_VMD1.html",
        "notes": [
            "CAEFEM diagrams show six base elements and an upward force at the upper-right corner.",
            "Interior skewed separators use 45-degree shifts (+/-0.1 top/bottom).",
            "First and last cells in the parallelogram-pattern mesh are trapezoids because both end faces remain vertical.",
            "Uniform end traction is included alongside the concentrated tip-load case.",
        ],
    }


def artifacts(max_refinement, degrees):
    assets, cases, mesh_checks = {}, [], {}
    for shape, problem in SHAPES.items():
        for refinement in range(max_refinement + 1):
            vertices, cells = generate_mesh(shape, refinement)
            mesh_checks[f"{shape}_r{refinement}"] = validate_mesh(vertices, cells, refinement)
            assets[f"meshes/{shape}_r{refinement}.obj"] = mesh_text(vertices, cells)
            for degree in degrees:
                for load_model in LOADS:
                    case_id = f"caefem{problem}_{shape}_{load_model}_q{degree}_r{refinement}"
                    config_path = f"configs/{case_id}.json"
                    assets[config_path] = json.dumps(config(shape, refinement, degree, load_model), indent=2) + "\n"
                    loaded_probe = {"name": "upper_tip", "point": [LENGTH, HEIGHT / 2], "component": 1,
                                    "reference_value": 0.1081, "reference_kind": "approximate_beam_theory",
                                    "strict": False,
                                    "continuum_convergence_observable": load_model != "tip_nodal"}
                    cases.append({
                        "case_id": case_id, "config": config_path, "family": "caefem_beam",
                        "problem_number": problem, "shape": shape, "degree": degree,
                        "refinement": refinement, "elements": len(cells),
                        "load_model": load_model,
                        "validation_kind": "source_comparison" if load_model == "tip_nodal" else "regularized_convergence",
                        "probes": [loaded_probe, {"name": "lower_tip", "point": [LENGTH, -HEIGHT / 2],
                                                   "component": 1, "continuum_convergence_observable": True}],
                        "outputs": {"nodes": "nodes.txt", "solution": "solution.txt", "statistics": "stats.json"},
                        "physical_resultant": [0, FORCE], "unit_thickness_resultant": [0, FORCE / THICKNESS],
                        "physical_moment_about_origin": FORCE * LENGTH,
                        "assert_exact_beam_reference": False,
                    })
    moment = THICKNESS * HEIGHT ** 3 / 12
    shear_modulus = YOUNG / (2 * (1 + POISSON))
    manifest = {
        "schema_version": 1,
        "title": "CAEFEM 1-3 plane-stress beam comparisons and regularized companions",
        "target_polyfem_commit": "591b08bd5e115bdefec7e2998e98f5b56bc1367e",
        "generator": {"path": "generate.py", "max_refinement": max_refinement, "degrees": degrees},
        "model": {"length": LENGTH, "height": HEIGHT, "physical_thickness": THICKNESS,
                  "young_modulus": YOUNG, "poisson_ratio": POISSON, "physical_force": FORCE,
                  "formulation": "2D plane stress using HookeLinearElasticity E and nu",
                  "numeric_units": "coherent source units; no unit conversion or mesh normalization",
                  "thickness_handling": "unit-thickness stiffness with nodal force P/t=10 or end traction P/(t*h)=50",
                  "clamp": "both displacement components zero on the entire x=0 edge"},
        "sources": source_metadata(),
        "references": {"published_tip_deflection": 0.1081,
                       "euler_bernoulli_tip_deflection": FORCE * LENGTH ** 3 / (3 * YOUNG * moment),
                       "timoshenko_tip_with_5_over_6_shear_factor": FORCE * LENGTH ** 3 / (3 * YOUNG * moment) + FORCE * LENGTH / ((5 / 6) * shear_modulus * THICKNESS * HEIGHT)},
        "mesh_checks": mesh_checks,
        "asset_sha256": {name: hashlib.sha256(text.encode("utf-8")).hexdigest() for name, text in sorted(assets.items())},
        "cases": cases,
    }
    assets["manifest.json"] = json.dumps(manifest, indent=2, ensure_ascii=False) + "\n"
    return assets


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-refinement", type=int, default=3)
    parser.add_argument("--degrees", type=int, nargs="+", default=[1, 2])
    parser.add_argument("--check", action="store_true", help="Validate and compare committed assets without rewriting them")
    args = parser.parse_args()
    if not 0 <= args.max_refinement <= 7 or any(p not in (1, 2, 3) for p in args.degrees):
        parser.error("Refinement must be 0..7 and polynomial degrees must be 1, 2, or 3")
    if len(set(args.degrees)) != len(args.degrees):
        parser.error("Degrees must be unique")
    assets = artifacts(args.max_refinement, args.degrees)
    for name, text in assets.items():
        path = HERE / name
        if args.check:
            if not path.is_file() or path.read_text(encoding="utf-8") != text:
                raise SystemExit(f"Generated asset differs or is missing: {path}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("w", encoding="utf-8", newline="\n") as stream:
                stream.write(text)
    operation = "Verified" if args.check else "Generated"
    print(f"{operation} {len(assets)} files; {len(SHAPES) * (args.max_refinement + 1) * len(args.degrees) * len(LOADS)} benchmark cases.")


if __name__ == "__main__":
    main()
