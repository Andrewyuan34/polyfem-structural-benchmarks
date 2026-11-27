# Added Structural Extensions

C++ source files written for the thesis on top of PolyFEM (`591b08bd5e115bdefec7e2998e98f5b56bc1367e`), corresponding to Chapter 4 and Appendix E of the thesis.

## Directory Map

| Directory | Formulation / Role | Thesis Benchmarks | Key Source Files |
|---|---|---|---|
| `axial-rod/` | 3D axial rod with Lagrange axial interpolation; `thermal-vm3/` adds member thermal strain and joint-displacement equality constraints | Ansys VM1, COMSOL in-plane and space truss, Ansys VM3 | `LinearRodVarForm.{hpp,cpp}`, `thermal-vm3/LinearRodVarForm.{hpp,cpp}` |
| `linear-beam/` | 3D Euler–Bernoulli beam (Hermite bending `p = 3..5`, Lagrange axial/twist `p - 2`, thermal strains, coupled channel mass, and double-double modal assembly/refinement) | COMSOL channel beam, COMSOL thermally loaded beam | `LinearBeamVarForm.{hpp,cpp}`, `BeamDoubleDouble.hpp`, `BeamModalPrecision.hpp`, `material-parameters.json` |
| `corotational-beam/` | Planar corotational beam using mean nodal rotation frame, polynomial enrichment, automatic differentiation, and double-double arithmetic (`arithmetic: dd`) | COMSOL large-deformation beam (beam branch) | `CorotationalBeamVarForm.{hpp,cpp}`, `BeamDoubleDouble.hpp`, `BeamHighPrecision.hpp`, `corotational_main.cpp`, control drivers |
| `kirchhoff-love-shell/` | Rotation-free Kirchhoff–Love shell using tensor-product B-splines over analytical surfaces, rigid fold constraints (LE5), and VarForm registration/schema (see `patches/08-layered-thermal-shell-vm35.patch` for VM35 layered thermal terms) | CAEFEM-4, CAEFEM-10, Scordelis–Lo roof, NAFEMS LE5, Ansys VM35 | `KirchhoffLoveShellVarForm.{hpp,cpp}`, `VarForm.{hpp,cpp}`, `VarFormFactory.cpp`, `CMakeLists.txt`, `material-parameters.json` |
| `c0ip-plate/` | Flat symmetric $C^0$ interior-penalty Kirchhoff plate on bilinear quadrilaterals (`Q2` transverse displacement) | CAEFEM-5, CAEFEM-6 | `C0InteriorPenaltyPlateVarForm.{hpp,cpp}` |
| `axisymmetric-shell/` | Linear shear-deformable axisymmetric shell interpolating radial displacement, axial displacement, and meridional rotation with `2*pi*r` integration | NAFEMS LE8, NAFEMS LE9 | `AxisymmetricShellVarForm.{hpp,cpp}`, `material-parameters.json` |
| `axisymmetric-solid/` | Standalone driver for $m = 0$ axisymmetric 3D linear elasticity (meridional and azimuthal blocks with cylindrical `1/r` strain terms and consistent mass) | COMSOL free cylinder | `AxisymmetricSolid.{hpp,cpp}`, `axisymmetric_main.cpp` |
| `section-analysis/` | Standalone driver solving two scalar shear potentials and a Prandtl torsion function on sharp or rounded channel cross-sections | COMSOL channel beam (section properties) | `SectionSaintVenant.{hpp,cpp}`, `section_main.cpp` |
| `rational-curved-hex/` | Exact rational Bézier quarter-ellipse O-grid extruded hexahedron (`Q2`/`Q3` rational displacement basis) | Saint-Venant torsion of an elliptical shaft | `CurvedHexLinearVarForm.{hpp,cpp}`, `VarFormFactory.cpp` |
| `raw-gradient-stopping/` | Local Newton stopping rule (`raw_free_component_v1`) checking the unweighted maximum free-gradient component for Saint Venant–Kirchhoff elasticity | COMSOL large-deformation beam (solid branch) | `RawGradientPolicy.hpp`, `NLProblem_raw.cpp`, `native_main_raw.cpp`, `native_norm_controls.cpp` |

## Build Layout

Each extension was built in a separate PolyFEM worktree linked against the corresponding base build. See [`../PROVENANCE.md`](../PROVENANCE.md) for the per-benchmark build mapping.
