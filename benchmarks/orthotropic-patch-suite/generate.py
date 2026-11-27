#!/usr/bin/env python3
"""Generate linear orthotropic patch benchmarks (Python stdlib only).

All lengths are in metres, elastic constants and stresses in pascals.

The exact stress is a prescribed constant Cartesian tensor. Strain is computed
from engineering compliance in the material frame, giving u(x) = epsilon_global x.
Only x=0 has Dirichlet displacement data; all other faces carry traction
t = sigma_global n.
"""

import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
YOUNG = [50.0, 20.0, 12.0]
POISSON = [0.15, 0.12, 0.2]  # nu_xy, nu_xz, nu_yz
SHEAR = [5.0, 6.0, 7.0]  # G_yz, G_xz, G_xy
STRESS_AMPLITUDE = 0.007


def zeros(n):
    return [[0.0 for _ in range(n)] for _ in range(n)]


def identity(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def matmul(a, b):
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def rotate(a, rotation):
    return matmul(matmul(rotation, a), transpose(rotation))


def cholesky_diagonal(a):
    """Independent positive definiteness check; failure aborts generation."""
    n = len(a)
    lower = zeros(n)
    for i in range(n):
        for j in range(i + 1):
            value = a[i][j] - sum(lower[i][k] * lower[j][k] for k in range(j))
            if i == j:
                if value <= 0:
                    raise ValueError("The engineering compliance is not positive definite")
                lower[i][j] = math.sqrt(value)
            else:
                lower[i][j] = value / lower[j][j]
    return [lower[i][i] for i in range(n)]


def inverse(a):
    """Small dense inverse used only for independently packed input fixtures."""
    n = len(a)
    aug = [row[:] + unit_row for row, unit_row in zip(a, identity(n))]
    for i in range(n):
        pivot = max(range(i, n), key=lambda j: abs(aug[j][i]))
        aug[i], aug[pivot] = aug[pivot], aug[i]
        if abs(aug[i][i]) < 1e-15:
            raise ValueError("Singular compliance")
        scale = aug[i][i]
        aug[i] = [value / scale for value in aug[i]]
        for j in range(n):
            if i == j:
                continue
            scale = aug[j][i]
            aug[j] = [x - scale * y for x, y in zip(aug[j], aug[i])]
    result = [row[n:] for row in aug]
    product = matmul(a, result)
    assert max(abs(product[i][j] - float(i == j)) for i in range(n) for j in range(n)) < 1e-12
    return result


def compliance(dim):
    ex, ey, ez = YOUNG
    nxy, nxz, nyz = POISSON
    gyz, gxz, gxy = SHEAR
    if dim == 2:
        return [[1 / ex, -nxy / ex, 0.0], [-nxy / ex, 1 / ey, 0.0], [0.0, 0.0, 1 / gxy]]
    result = zeros(6)
    for i, modulus in enumerate(YOUNG):
        result[i][i] = 1 / modulus
    result[0][1] = result[1][0] = -nxy / ex
    result[0][2] = result[2][0] = -nxz / ex
    result[1][2] = result[2][1] = -nyz / ey
    for i, modulus in enumerate(SHEAR, 3):
        result[i][i] = 1 / modulus
    return result


def stress_vector(stress):
    if len(stress) == 2:
        return [stress[0][0], stress[1][1], stress[0][1]]
    return [stress[0][0], stress[1][1], stress[2][2], stress[1][2], stress[0][2], stress[0][1]]


def strain_tensor(engineering_strain, dim):
    result = zeros(dim)
    for i in range(dim):
        result[i][i] = engineering_strain[i]
    planes = [(0, 1)] if dim == 2 else [(1, 2), (0, 2), (0, 1)]
    for value, (i, j) in zip(engineering_strain[dim:], planes):
        result[i][j] = result[j][i] = value / 2
    return result


def exact_strain(stress, rotation):
    material_stress = rotate(stress, transpose(rotation))
    stress_v = stress_vector(material_stress)
    strain_v = [sum(x * y for x, y in zip(row, stress_v)) for row in compliance(len(stress))]
    return rotate(strain_tensor(strain_v, len(stress)), rotation)


def axis_angle(degrees, axis):
    norm = math.sqrt(sum(x * x for x in axis))
    a = [x / norm for x in axis]
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    cross = [[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]]
    result = [[c * float(i == j) + (1 - c) * a[i] * a[j] + s * cross[i][j]
               for j in range(3)] for i in range(3)]
    gram = matmul(transpose(result), result)
    assert max(abs(gram[i][j] - float(i == j)) for i in range(3) for j in range(3)) < 1e-14
    return result


def constant_stresses(dim):
    for i in range(dim):
        result = zeros(dim)
        result[i][i] = STRESS_AMPLITUDE
        yield "normal_" + "xyz"[i], result
    for i, j in ([(0, 1)] if dim == 2 else [(1, 2), (0, 2), (0, 1)]):
        result = zeros(dim)
        result[i][j] = result[j][i] = STRESS_AMPLITUDE
        yield "shear_" + "xyz"[i] + "xyz"[j], result


def mixed_stress(dim):
    pattern = [[1.0, 0.6, -0.4], [0.6, -0.5, 0.8], [-0.4, 0.8, 0.3]]
    return [[STRESS_AMPLITUDE * pattern[i][j] for j in range(dim)] for i in range(dim)]


def write_mesh(dim):
    """Gmsh 4.1, positive orientation, four quads or eight hexes."""
    vertices = []
    for k in (range(3) if dim == 3 else [0]):
        for j in range(3):
            for i in range(3):
                vertices.append((i / 2, j / 2, k / 2))

    def vertex(i, j, k=0):
        return 1 + i + 3 * j + 9 * k

    elements = []
    for k in (range(2) if dim == 3 else [0]):
        for j in range(2):
            for i in range(2):
                bottom = [vertex(i, j, k), vertex(i + 1, j, k), vertex(i + 1, j + 1, k), vertex(i, j + 1, k)]
                elements.append(bottom if dim == 2 else bottom + [v + 9 for v in bottom])
    entity_counts = "0 0 1 0" if dim == 2 else "0 0 0 1"
    entity = "1 0 0 0 1 1 {} 1 1 0".format(0 if dim == 2 else 1)
    lines = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$PhysicalNames", "1",
             '{} 1 "body"'.format(dim), "$EndPhysicalNames", "$Entities", entity_counts,
             entity, "$EndEntities", "$Nodes", "1 {0} 1 {0}".format(len(vertices)),
             "{} 1 0 {}".format(dim, len(vertices))]
    lines.extend(str(i) for i in range(1, len(vertices) + 1))
    lines.extend(" ".join(format(value, ".17g") for value in v) for v in vertices)
    lines.extend(["$EndNodes", "$Elements", "1 {0} 1 {0}".format(len(elements)),
                  "{} 1 {} {}".format(dim, 3 if dim == 2 else 5, len(elements))])
    lines.extend(" ".join(map(str, [i] + element)) for i, element in enumerate(elements, 1))
    lines.extend(["$EndElements", ""])
    name = "square_quads_2x2.msh" if dim == 2 else "cube_hexes_2x2x2.msh"
    (ROOT / "meshes" / name).write_text("\n".join(lines), encoding="utf-8")
    return name


def affine_expressions(gradient):
    return [" + ".join("({:.17g})*{}".format(value, axis) for value, axis in zip(row, "xyz"))
            for row in gradient]


def material(dim, rotation, direction_name, encoding):
    if encoding == "engineering":
        entries = [YOUNG[0], YOUNG[1], POISSON[0], SHEAR[2]] if dim == 2 else YOUNG + POISSON + SHEAR
    else:
        stiffness = inverse(compliance(dim))
        entries = [stiffness[i][j] for i in range(len(stiffness)) for j in range(i, len(stiffness))]
    return {"type": "HookeLinearElasticity", "elasticity_tensor": entries,
            "fiber_direction": [] if direction_name == "identity" else rotation}


def make_case(dim, degree, direction_name, rotation, mode, stress, encoding, mesh_name):
    case_id = "ortho_{}d_{}_{}_{}_q{}".format(dim, direction_name, mode, encoding, degree)
    gradient = exact_strain(stress, rotation)
    displacement = affine_expressions(gradient)
    # Explicit face IDs avoid relying on the ordering of a box-side helper.
    faces = []
    neumann = []
    for axis in range(dim):
        for sign in [-1, 1]:
            face_id = 1 + 2 * axis + int(sign > 0)
            faces.append({"id": face_id, "axis": ("-" if sign < 0 else "+") + "xyz"[axis],
                          "position": 1e-8 if sign < 0 else 1 - 1e-8, "relative": False})
            if face_id != 1:
                neumann.append({"id": face_id, "value": [sign * stress[i][axis] for i in range(dim)]})
    config = {
        "geometry": {"mesh": "../meshes/" + mesh_name, "surface_selection": faces,
                     "advanced": {"normalize_mesh": False}},
        "space": {"discr_order": degree, "advanced": {"bc_method": "sample"}},
        "materials": material(dim, rotation, direction_name, encoding),
        "contact": {"enabled": False},
        "solver": {"linear": {"solver": "Eigen::SimplicialLDLT"}},
        "boundary_conditions": {"rhs": [0.0] * dim,
                                "dirichlet_boundary": [{"id": 1, "value": displacement}],
                                "neumann_boundary": neumann},
        "output": {"directory": "../results/" + case_id, "json": "stats.json",
                   "data": {"nodes": "nodes.txt", "solution": "solution.txt",
                            "advanced": {"reorder_nodes": False}},
                   "reference": {"solution": displacement,
                                 "gradient": [format(value, ".17g") for row in gradient for value in row]},
                   "advanced": {"compute_error": True}},
    }
    name = case_id + ".json"
    (ROOT / "configs" / name).write_text(json.dumps(config, indent=2) + "\n", encoding="utf-8")
    energy = 0.5 * sum(stress[i][j] * gradient[i][j] for i in range(dim) for j in range(dim))
    assert energy > 0 and math.isfinite(energy)
    return {"case_id": case_id, "config": "configs/" + name,
            "family": "orthotropic_patch", "dimension": dim, "degree": degree,
            "validation_kind": "analytic_field", "reference_displacement_gradient": gradient,
            "tolerance_abs": 1e-9, "stress_mode": mode, "direction": direction_name,
            "material_encoding": encoding, "material_rotation": rotation,
            "reference_stress": stress, "reference_strain_energy": energy,
            "mesh_elements": 4 if dim == 2 else 8,
            "expected_basis_nodes": (2 * degree + 1) ** dim,
            "output_directory": "results/" + case_id,
            "error_norm_tolerance_abs": 1e-9,
            "reference_description": "Constant global stress; engineering compliance in material axes; Cartesian tensor rotation; u=epsilon_global*x"}


def main():
    for name in ["meshes", "configs"]:
        (ROOT / name).mkdir(parents=True, exist_ok=True)
    spd = {str(dim): cholesky_diagonal(compliance(dim)) for dim in (2, 3)}
    cases = []
    for dim in [2, 3]:
        mesh_name = write_mesh(dim)
        directions = [("identity", identity(dim))]
        if dim == 3:
            directions += [("z45", axis_angle(45, [0, 0, 1])), ("axis37", axis_angle(37, [1, 2, 3]))]
        for direction_name, rotation in directions:
            for mode, stress in constant_stresses(dim):
                for degree in [1, 2]:
                    cases.append(make_case(dim, degree, direction_name, rotation, mode, stress, "engineering", mesh_name))
        # Matched engineering/packed inputs exercise every strain component.
        direction_name, rotation = directions[-1]
        for encoding in ["engineering", "packed"]:
            for degree in [1, 2]:
                cases.append(make_case(dim, degree, direction_name, rotation, "mixed", mixed_stress(dim), encoding, mesh_name))
        if dim == 3:
            # An unrotated control pair separates input packing from material
            # rotation when the general-axis mixed-stress pair disagrees.
            for encoding in ["engineering", "packed"]:
                for degree in [1, 2]:
                    cases.append(make_case(dim, degree, "identity", identity(dim), "mixed", mixed_stress(dim), encoding, mesh_name))
    ids = [case["case_id"] for case in cases]
    assert len(ids) == len(set(ids)) == 54
    manifest = {"schema_version": 1, "family": "orthotropic_patch",
                "description": "Mixed-boundary linear orthotropic patch benchmarks with exact affine solutions",
                "generator": "generate.py", "units": {"length": "m", "stress": "Pa"},
                "engineering_constants": {"E_x_E_y_E_z": YOUNG, "nu_xy_nu_xz_nu_yz": POISSON,
                                          "G_yz_G_xz_G_xy": SHEAR},
                "stress_amplitude": STRESS_AMPLITUDE,
                "compliance_cholesky_diagonal": spd,
                "rotation_convention": "R columns are material axes in global coordinates; sigma_m=R^T sigma_g R; epsilon_g=R epsilon_m R^T",
                "reference_derivation": "epsilon_x=sigma_x/E_x-nu_xy*sigma_y/E_x-nu_xz*sigma_z/E_x; reciprocal terms ensure symmetric compliance; gamma_ij=tau_ij/G_ij; epsilon_ij=gamma_ij/2. 2D is plane stress.",
                "boundary_conditions": "Prescribe exact u=epsilon*x only on x=0; prescribe constant traction sigma*n on every other exterior face; zero body force.",
                "coverage": ["2D three independent stress modes, Q1 and Q2", "3D six independent stress modes, Q1 and Q2, identity/z45/axis37",
                             "Engineering versus packed stiffness, mixed stress, with unrotated 3D controls", "Analytic nodal displacement and integrated error norms"],
                "cases": cases}
    (ROOT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("Generated {} orthotropic patch cases; 2D/3D compliance matrices are positive definite.".format(len(cases)))


if __name__ == "__main__":
    main()
