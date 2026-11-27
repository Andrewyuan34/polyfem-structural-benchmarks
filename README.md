# PolyFEM Structural Mechanics Benchmarks

Data tables, model inputs, saved numerical results, PolyFEM patches, added structural element source code, and verification records for the MSc thesis:

> Yibo Yuan, *Verification of PolyFEM-Based Structural Analysis on Published Benchmark Problems*, Department of Computer Science, University of Victoria, 2026.

## Overview

This repository accompanies a verification study of 30 published structural mechanics benchmarks (110 observations) computed with [PolyFEM](https://github.com/polyfem/polyfem) starting from commit `591b08bd5e115bdefec7e2998e98f5b56bc1367e` (23 September 2026), together with five local patches and nine added structural formulations.

The benchmarks cover bars, trusses, beams, cantilevers, plane elasticity, 3D solids, frictionless contact, plates, and shells under static mechanical, thermal, modal, linear buckling, and large-deformation loading. Benchmark definitions and published comparison values come from Ansys, COMSOL, Abaqus, and Dlubal manuals, archived CAEFEM pages, NAFEMS LE problems, and a published elliptical-shaft torsion study.

## Summary of Results

- **Primary observations:** 25 of the 30 primary observations match their listed references within 1%. The five larger differences are NAFEMS LE8 (3.528%), Ansys VM191 (2.168%), COMSOL large-deformation beam (2.100%), Ansys VM142 (1.426%), and NAFEMS LE5 (1.370%).
- **Above-limit checks:** Six cantilever consistency checks for CAEFEM-2, CAEFEM-3, CAEFEM-5, and CAEFEM-6 exceed `1e-6` and are recorded in [`verification/consistency_checks.json`](verification/consistency_checks.json).
- **Omissions:** CAEFEM-7 and the plastic branch of Ansys VM38 are not included. Dense exports larger than 50 MB (VTU volume files, full sparse matrices, large HDF5 constraint matrices, and dense modal-field arrays) are omitted.

## Repository Layout

| Directory / File | Contents |
|---|---|
| [`data/`](data/README.md) | Full-precision thesis tables (`observations.csv`, `published_values.csv`, `sources.csv`) and the 10 plotting CSVs (`data/figures/`). |
| [`patches/`](patches/README.md) | Six unified diffs against `polyfem/polyfem@591b08bd` (five local fixes and C++ tests), plus two extension diffs (`Ansys VM3`, `Ansys VM35`). |
| [`extensions/`](extensions/README.md) | Added C++ source files for the nine structural formulations, standalone drivers, material schemas, and the raw-gradient Newton stopping rule. |
| `benchmarks/` | Model inputs, meshes, and generators for all 30 problems (grouped by thesis Chapters 5–8) plus the 54-case orthotropic patch suite (`benchmarks/orthotropic-patch-suite/`). |
| `results/` | Saved solution vectors, nodal coordinates, spline coefficients, eigenpairs, curve samples, and diagnostic summaries backing all 110 observations and thesis figures. |
| [`verification/`](verification/README.md) | Consistency-check records (`consistency_checks.json`), 50-digit eigenpair refinement (`high_precision_eigen.py`), and the repository check script (`verify_repository.py`). |
| [`PROVENANCE.md`](PROVENANCE.md) | Mapping of the 30 problems and 36 calculation routes to base commit, patches, added elements, and build hashes. |
| `SHA256SUMS.txt` | SHA-256 checksums for all tracked files. |

## Quick Verification

The check script uses only the Python 3.9+ standard library and runs without invoking a finite-element solver:

```bash
python verification/verify_repository.py
```

It checks:

1. SHA-256 checksums against `SHA256SUMS.txt`.
2. Row counts and schemas for `data/observations.csv` (110 rows, 30 problems, 30 primary observations), `data/published_values.csv` (310 rows), `data/sources.csv` (53 URLs), and `data/figures/` (10 CSVs).
3. Re-extraction of saved observables from `results/` against `data/observations.csv` within relative tolerance `5e-7`.
4. All 82 checks and the six above-limit cantilever entries in `verification/consistency_checks.json`.

## Applying the Core PolyFEM Patches

Apply patches `01` through `06` on a clean checkout of the base PolyFEM commit:

```bash
git clone https://github.com/polyfem/polyfem.git
cd polyfem
git checkout 591b08bd5e115bdefec7e2998e98f5b56bc1367e
git apply /path/to/patches/01-orthotropic-and-node-label-tests.patch
git apply /path/to/patches/02-fix-orthotropic-conventions.patch
git apply /path/to/patches/03-fix-high-order-node-labels.patch
git apply /path/to/patches/04-fix-quad-face-load-jacobian.patch
git apply /path/to/patches/05-fix-conforming-high-order-hex-ordering.patch
git apply /path/to/patches/06-coordinate-constraint-nullspace.patch
```

See [`patches/README.md`](patches/README.md) and [`extensions/README.md`](extensions/README.md) for patch details and per-problem usage.

## License

- Third-party benchmark manuals, commercial model files, and journal articles are excluded; public URLs and checksums are listed in `data/sources.csv`.
- Code, patches, extensions, and scripts are released under the MIT License (preserving upstream PolyFEM MIT notices where derived from PolyFEM).
- Tables in `data/` are released under CC BY 4.0, subject to the original rights of quoted third-party reference values. See [`LICENSE`](LICENSE).
