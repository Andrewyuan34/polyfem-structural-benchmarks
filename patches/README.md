# Source Patches

## Core PolyFEM Patches (Base Commit `591b08bd5e115bdefec7e2998e98f5b56bc1367e`)

Patches `01` through `06` apply cleanly on `polyfem/polyfem` at commit `591b08bd5e115bdefec7e2998e98f5b56bc1367e` (23 September 2026).

| Patch | Files Touched | Summary | Checks Run |
|---|---|---|---|
| `01-orthotropic-and-node-label-tests.patch` | `tests/CMakeLists.txt`, `tests/test_orthotropic_benchmarks.cpp` | Adds 7 orthotropic material C++ tests (472 assertions) and 1 high-order node-label remapping test (23 assertions). | Catch2 test target. |
| `02-fix-orthotropic-conventions.patch` | `src/polyfem/assembler/MatParams.cpp` | Uses engineering shear compliance `1/G`, engineering-Voigt 3D stiffness rotation without Mandel `sqrt(2)` factors, and full symmetric stiffness reconstruction from upper-triangular storage before rotation. | 472/472 orthotropic assertions pass (vs. 139 failed before); 4 existing assembler tests pass; 54/54 orthotropic patch benchmarks pass. |
| `03-fix-high-order-node-labels.patch` | `src/polyfem/mesh/Mesh.cpp`, `src/polyfem/mesh/Mesh.hpp` | Returns default label `-1` for unlabelled higher-order basis functions and reallocates/clears the label vector during vertex remapping. | 23/23 remapping assertions pass; unique point-load selection on Q2 meshes (CAEFEM-1 to CAEFEM-3). |
| `04-fix-quad-face-load-jacobian.patch` | `src/polyfem/assembler/RhsAssembler.cpp` | Multiplies quadrilateral Neumann boundary quadrature weights by the local surface Jacobian instead of a constant face area. | Rectangular and trapezoidal affine pressure controls; NAFEMS LE10 and LE11. |
| `05-fix-conforming-high-order-hex-ordering.patch` | `src/polyfem/basis/LagrangeBasis3d.cpp` | Aligns conforming complete tensor-product hexahedral basis node ordering (`q >= 3`) with the autogen local node coordinates. | Conforming complete hexahedra (`q >= 3`); NAFEMS LE10. |
| `06-coordinate-constraint-nullspace.patch` | `src/polyfem/solver/NLProblem.cpp` | Builds an exact coordinate nullspace when every linear constraint row selects a single degree of freedom. | Identical constraint equations with reduced nullspace cost; NAFEMS LE10. |

Apply in order on a clean checkout of `591b08bd5e115bdefec7e2998e98f5b56bc1367e`:

```bash
git apply patches/01-orthotropic-and-node-label-tests.patch
git apply patches/02-fix-orthotropic-conventions.patch
git apply patches/03-fix-high-order-node-labels.patch
git apply patches/04-fix-quad-face-load-jacobian.patch
git apply patches/05-fix-conforming-high-order-hex-ordering.patch
git apply patches/06-coordinate-constraint-nullspace.patch
```

## Extension Diffs

These two diffs apply on top of the element source files in `extensions/`:

| Patch | Base File in `extensions/` | Summary |
|---|---|---|
| `07-thermal-rod-vm3.patch` | `extensions/axial-rod/LinearRodVarForm.{cpp,hpp}` | Adds per-member thermal initial strain and joint-displacement equality groups for Ansys VM3. The patched files are also stored directly in `extensions/axial-rod/thermal-vm3/`. |
| `08-layered-thermal-shell-vm35.patch` | `extensions/kirchhoff-love-shell/KirchhoffLoveShellVarForm.{cpp,hpp}` | Adds planar isotropic layered `A`, `B`, `D` stiffness integration, thermal resultants `N_T`, `M_T`, normal orientation sign, and corner-slope constraints for Ansys VM35. |
