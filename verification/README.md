# Verification Records and Scripts

Consistency-check records and verification utilities accompanying the thesis.

## Files

- **`verify_repository.py`** — Standalone verification script (Python 3.9+, standard library only). Verifies `SHA256SUMS.txt` checksums, checks schemas and counts in `data/`, re-extracts saved observables from `results/` against `data/observations.csv` within `5e-7`, and verifies the summary counts in `consistency_checks.json`.
- **`consistency_checks.json`** — Record of 82 numerical consistency checks across 26 benchmark problems (equilibrium, virtual work, independent operator assembly, Rayleigh quotients, stress recovery, and the NAFEMS LE8 boundary-value check). Diagnostics for Ansys VM3, Ansys VM35, Dlubal VE0063, and elliptical-shaft torsion sit inside their respective `results/` folders.
- **`high_precision_eigen.py`** — 50-digit `Decimal` Newton eigenpair refinement routine used for the ill-conditioned $C^0$ interior-penalty plate operators in CAEFEM-5 and CAEFEM-6 on fixed binary64 sparse matrices.

## Above-Limit Consistency Checks

Six checks in `consistency_checks.json` exceed `1e-6` (Section 6.4 and Chapter 9 of the thesis):

1. `CAEFEM-2`, static solution (6 elements): largest free-DOF residual force divided by $P$ is `1.04e-4` (quadrature order mismatch on distorted quadrilaterals).
2. `CAEFEM-3`, static solution (6 elements): largest free-DOF residual force divided by $P$ is `6.40e-6` (same quadrature mismatch).
3. `CAEFEM-5`, static solution (384 elements): largest free-DOF residual force divided by $P$ is `4.47e-6`, relative work difference `1.16e-5`.
4. `CAEFEM-6`, first natural frequency (384 elements): Rayleigh-quotient relative difference `3.74e-6`.
5. `CAEFEM-6`, buckling load (384 elements): Rayleigh-quotient relative difference `2.57e-6`.
6. `CAEFEM-6`, static solution (384 elements): largest free-DOF residual force divided by $P$ is `3.61e-6`, relative work difference `1.07e-5`.

## Usage

Run from the repository root:

```bash
python verification/verify_repository.py
```
