# Build and Calculation Provenance

Mapping of the 30 benchmark problems and 36 calculation routes in the thesis to the PolyFEM base commit, patches, added formulations, build-hash prefixes, and repository directories.

## Source Base

- **Upstream repository:** `https://github.com/polyfem/polyfem`
- **Base commit:** `591b08bd5e115bdefec7e2998e98f5b56bc1367e` (23 September 2026)
- **Build configuration:** 64-bit Release, C++17.

## Per-Problem Route Map

Eight-character prefixes identify the compiled executables used to produce the saved solutions. Multiple prefixes on one row indicate separate builds for different substeps (for example, plate bending and membrane preload).

| Problem | Observations | Implementation Route | Build Prefix(es) | Repository Subdirectory |
|---|---|---|---|---|
| Ansys VM1 | O01, O02 | Axial rod | `7bc4c2b6` | `01-bars-trusses-beams/ansys-vm1` |
| Ansys VM3 | O01–O03 | Thermal axial rod with joint equality | `45f9c3b9` | `01-bars-trusses-beams/ansys-vm3` |
| COMSOL in-plane and space truss | O01–O04 | Axial rod | `7bc4c2b6` | `01-bars-trusses-beams/comsol-truss` |
| COMSOL channel beam | O01, O02 | Linear beam (sharp static) | `6488c13a` | `01-bars-trusses-beams/comsol-channel-beam/sharp-static` |
| COMSOL channel beam | O03 | Cross-section analysis (rounded) | `a0a922e6` | `01-bars-trusses-beams/comsol-channel-beam/rounded-section` |
| COMSOL channel beam | O04 | Linear beam (10-element modal, DD) | `9a4d4667` | `01-bars-trusses-beams/comsol-channel-beam/sharp-modal-n10` |
| COMSOL channel beam | O05 | Linear beam (256-element modal, DD) | `038cd433` | `01-bars-trusses-beams/comsol-channel-beam/sharp-modal-n256` |
| COMSOL thermally loaded beam | O01–O03 | Euler–Bernoulli thermal beam | `1223487a` | `01-bars-trusses-beams/comsol-thermally-loaded-beam` |
| COMSOL large-deformation beam | O01–O03 | Plane-stress Saint Venant–Kirchhoff solid (raw-gradient stop) | `635c839a` | `01-bars-trusses-beams/comsol-large-deformation-beam/solid` |
| COMSOL large-deformation beam | O04 | Planar corotational beam (DD arithmetic) | `a62ba4fd` | `01-bars-trusses-beams/comsol-large-deformation-beam/corotational-beam` |
| CAEFEM-1 | O01–O06 | Plane stress (patches 02, 03) + external modal/buckling | `2f60356c` | `02-cantilevers/caefem-1` |
| CAEFEM-2 | O01–O06 | Plane stress (patches 02, 03) + external modal/buckling | `2f60356c` | `02-cantilevers/caefem-2` |
| CAEFEM-3 | O01–O06 | Plane stress (patches 02, 03) + external modal/buckling | `2f60356c` | `02-cantilevers/caefem-3` |
| CAEFEM-4 | O01, O02, O05, O06 | Kirchhoff–Love shell (static) | `df7783fe` | `02-cantilevers/caefem-4/static_n6`, `static_n48` |
| CAEFEM-4 | O03, O04 | Kirchhoff–Love shell (preload + external spectra) | `41f13bc6` | `02-cantilevers/caefem-4/spectra_r3` |
| CAEFEM-5 | O01–O06 | $C^0$ interior-penalty plate + membrane preload + 50-digit eigenpairs | `41f13bc6`, `2f60356c` | `02-cantilevers/caefem-5` |
| CAEFEM-6 | O01–O06 | $C^0$ interior-penalty plate + membrane preload + 50-digit eigenpairs | `41f13bc6`, `2f60356c` | `02-cantilevers/caefem-6` |
| CAEFEM-8 | O01–O04 | 3D solid elasticity + Bernstein end-face maximum recovery | `2f60356c` | `02-cantilevers/caefem-8` |
| CAEFEM-9 | O01, O02 | Refined thermal solution + same-Q2 weak-residual postprocessing | `2f60356c` | `02-cantilevers/caefem-9/refined_n4` |
| CAEFEM-9 | O03, O04 | Original 6-element thermal solution | `2f60356c` | `02-cantilevers/caefem-9/original_r0` |
| NAFEMS LE1 | O01–O04 | Plane stress (converted linear meshes + refined Q2 mesh) | `2f60356c` | `03-plane-and-solid/nafems-le1` |
| Ansys VM142 | O01, O02 | Plane stress (circle-projected and fixed-polygon variants) | `2f60356c` | `03-plane-and-solid/ansys-vm142` |
| Dlubal VE0063 | O01–O03 | Plane stress with centrifugal body force | `2f60356c` | `03-plane-and-solid/dlubal-ve0063` |
| Ansys VM145 | O01–O03 | Orthotropic solid elasticity (patch 02 build) | `2f60356c` | `03-plane-and-solid/ansys-vm145` |
| Ansys VM38 | O01–O04 | 3D elastic solid with linear multipoint constraints | `2f60356c` | `03-plane-and-solid/ansys-vm38` |
| Saint-Venant torsion of an elliptical shaft | O01–O03 | Rational curved hexahedron (`rational-v2`) | `5f8fc7dc` | `03-plane-and-solid/elliptical-shaft-torsion` |
| NAFEMS LE10 | O01 | 3D solid elasticity (patches 04, 05, 06) | `20fba9d1` | `03-plane-and-solid/nafems-le10` |
| NAFEMS LE11 | O01 | 3D thermal solid elasticity (patch 04 build) | `20fba9d1` | `03-plane-and-solid/nafems-le11` |
| Ansys VM191 | O01–O04 | 3D solid with IPC and load-matching loop | `2f60356c` | `03-plane-and-solid/ansys-vm191` |
| COMSOL free cylinder | O01–O04 | Axisymmetric solid ($m=0$) + external eigenanalysis | `99eaf0e6` | `03-plane-and-solid/comsol-free-cylinder` |
| Scordelis–Lo roof | O01, O02 | Kirchhoff–Love cylindrical shell | `688228ea` | `04-plates-and-shells/scordelis-lo-roof` |
| CAEFEM-10 | O01, O02 | Kirchhoff–Love spherical shell (Morley hemisphere) | `df7783fe` | `04-plates-and-shells/caefem-10` |
| NAFEMS LE5 | O01, O02 | Kirchhoff–Love folded plate with rigid fold constraints | `688228ea` | `04-plates-and-shells/nafems-le5` |
| Ansys VM35 | O01–O03 | Layered thermal Kirchhoff–Love shell (patch 08) | `46ab7953` | `04-plates-and-shells/ansys-vm35` |
| NAFEMS LE8 | O01–O04 | Axisymmetric shear-deformable shell (+ independent BVP check) | `a2cdabda` | `04-plates-and-shells/nafems-le8` |
| NAFEMS LE9 | O01–O03 | Axisymmetric shear-deformable branched shell | `a2cdabda` | `04-plates-and-shells/nafems-le9` |

## Notes

1. **Patches per build:** Build `2f60356c` includes patches `02` and `03`. Build `20fba9d1` (NAFEMS LE10 and LE11) adds patches `04`, `05`, and `06`.
2. **Kirchhoff–Love binary `df7783fe`:** The earlier executable used for CAEFEM-4 static and CAEFEM-10 was later overwritten by build `688228ea`. The source files in `extensions/kirchhoff-love-shell/` correspond to the later superset build; saved spline coefficients and verification outputs from `df7783fe` are included in `results/`.
3. **Ansys VM38 releases:** The saved inputs follow the Ansys 2026 R1 listing, while the quoted table values in `data/published_values.csv` come from Ansys 2025 R2. Both releases share the same elastic geometry, material properties, pressure, and centroid extraction definitions.
4. **Omitted large files:** Exports over 50 MB (NAFEMS LE10/LE11 VTU files, the 92 MB `line.h5` constraint matrix for NAFEMS LE10, sparse stiffness matrices for CAEFEM-9 and CAEFEM-10, 256-element channel-beam mode fields, and dense section quadrature arrays) are excluded.
