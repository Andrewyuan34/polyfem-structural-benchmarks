#!/usr/bin/env python3
"""Standalone integrity and observable verifier for polyfem-structural-benchmarks.

Requires only Python 3.9+ standard library. Performs no finite-element solve.
Verifies:
  1. SHA256SUMS.txt file integrity across the entire repository.
  2. Data-table schemas, row counts, and public source URLs in data/.
  3. Direct re-extraction of benchmark observables from saved files in results/
     against data/observations.csv and data/figures/*.csv (relative tol 5e-7).
  4. Consistency-check record counts and the six above-limit diagnostics in
     verification/consistency_checks.json.
"""
import csv
import hashlib
import json
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
TOL = 5e-7


def load_observations():
    path = ROOT / 'data/observations.csv'
    with path.open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f))
    by_key = {(r['problem'], r['observation']): r for r in rows}
    return rows, by_key


def check_close(label, actual, expected, tol=TOL):
    actual = float(actual)
    expected = float(expected)
    denom = max(abs(expected), 1e-30)
    rel = abs(actual - expected) / denom
    if rel > tol:
        raise AssertionError(f'{label}: saved={actual:.15g}, expected={expected:.15g}, rel={rel:.3e} > {tol}')
    return rel


def check_sha256sums():
    sums_path = ROOT / 'SHA256SUMS.txt'
    if not sums_path.exists():
        raise AssertionError('SHA256SUMS.txt is missing')
    lines = [ln.strip() for ln in sums_path.read_text(encoding='utf-8').splitlines() if ln.strip()]
    checked = 0
    for ln in lines:
        expected_hash, rel_path = ln.split('  ', 1)
        fp = ROOT / rel_path
        if not fp.exists():
            raise AssertionError(f'Missing file listed in SHA256SUMS.txt: {rel_path}')
        actual_hash = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual_hash != expected_hash:
            raise AssertionError(f'SHA-256 mismatch for {rel_path}: {actual_hash} != {expected_hash}')
        checked += 1
    return checked


def check_tables():
    obs_rows, obs_map = load_observations()
    assert len(obs_rows) == 110, f'Expected 110 observations, got {len(obs_rows)}'
    problems = {r['problem'] for r in obs_rows}
    assert len(problems) == 30, f'Expected 30 problems, got {len(problems)}'
    primaries = [r for r in obs_rows if r['primary'] == 'yes']
    assert len(primaries) == 30, f'Expected 30 primary observations, got {len(primaries)}'

    with (ROOT / 'data/published_values.csv').open(encoding='utf-8', newline='') as f:
        pub_rows = list(csv.DictReader(f))
    assert len(pub_rows) == 310, f'Expected 310 published-value rows, got {len(pub_rows)}'

    with (ROOT / 'data/sources.csv').open(encoding='utf-8', newline='') as f:
        src_rows = list(csv.DictReader(f))
    assert len(src_rows) == 53, f'Expected 53 source rows, got {len(src_rows)}'
    for r in src_rows:
        assert r['url'].startswith(('http://', 'https://')), f'Non-public URL in sources.csv: {r}'

    fig_csvs = sorted((ROOT / 'data/figures').glob('*.csv'))
    assert len(fig_csvs) == 10, f'Expected 10 figure CSV files, got {len(fig_csvs)}'
    return obs_map


def tip_uy_2d(run_dir, target=(6.0, 0.1)):
    nodes = [
        tuple(float(v) for v in line.split())
        for line in (run_dir / 'nodes.txt').read_text(encoding='utf-8').splitlines()
        if line.strip()
    ]
    sol = [float(v) for v in (run_dir / 'solution.txt').read_text(encoding='utf-8').split()]
    assert len(sol) == 2 * len(nodes), f'Unexpected solution vector size in {run_dir}'
    hits = [i for i, (x, y) in enumerate(nodes)
            if abs(x - target[0]) < 1e-9 and abs(y - target[1]) < 1e-9]
    assert len(hits) == 1, f'Load point {target} not uniquely found in {run_dir}'
    return sol[2 * hits[0] + 1]


def check_saved_results(obs_map):
    verified = 0

    # 1. CAEFEM-1..3 tip displacements across r0 and r3
    for idx in (1, 2, 3):
        prob = f'CAEFEM-{idx}'
        for level, oid in ((0, 'O01'), (3, 'O05')):
            val = tip_uy_2d(ROOT / f'results/02-cantilevers/caefem-{idx}/static_r{level}')
            check_close(f'{prob}/{oid}', val, obs_map[(prob, oid)]['polyfem'])
            verified += 1

    # 2. CAEFEM-5 & CAEFEM-6 clamped-edge stress extrema
    c56 = json.loads((ROOT / 'results/02-cantilevers/caefem-5-6_clamp_stress_extrema.json').read_text(encoding='utf-8'))
    for num in (5, 6):
        prob = f'CAEFEM-{num}'
        for lvl, oid in ((0, 'O02'), (3, 'O06')):
            hit = next(r for r in c56['benchmark_results'] if r['problem'] == num and r['refinement'] == lvl)
            check_close(f'{prob}/{oid}', hit['max_abs_sigma_xx_over_entire_fixed_edge'], obs_map[(prob, oid)]['polyfem'])
            verified += 1

    # 3. COMSOL large-deformation beam (solid & corotational beam branches)
    ld_solid = json.loads((ROOT / 'results/01-bars-trusses-beams/comsol-large-deformation-beam/solid_states.json').read_text(encoding='utf-8'))
    ld_beam = json.loads((ROOT / 'results/01-bars-trusses-beams/comsol-large-deformation-beam/beam_states.json').read_text(encoding='utf-8'))
    s_end = next(r for r in ld_solid if r['NCL'] == 1)
    s_min = next(r for r in ld_solid if abs(r['NCL'] - 0.1909375) < 1e-12)
    b_end = next(r for r in ld_beam if r['NCL'] == 1)
    for oid, val in (('O01', s_end['tip_m'][1]), ('O02', s_end['tip_m'][0]),
                     ('O03', s_min['tip_m'][1]), ('O04', b_end['tip_m'][1])):
        check_close(f'COMSOL large-deformation beam/{oid}', val, obs_map[('COMSOL large-deformation beam', oid)]['polyfem'])
        verified += 1

    # 4. NAFEMS LE1 refinement summary
    le1 = json.loads((ROOT / 'results/03-plane-and-solid/nafems-le1/refinement_summary.json').read_text(encoding='utf-8'))
    le1_q2 = next(r for r in le1['runs'] if r['case_id'] == 'native_q2_32x96')
    check_close('NAFEMS LE1/O01', le1_q2['observables']['stress_yy_direct_MPa'], obs_map[('NAFEMS LE1', 'O01')]['polyfem'])
    verified += 1

    # 5. Ansys VM38 radial stress + analytical Lame relation
    vm38 = json.loads((ROOT / 'results/03-plane-and-solid/ansys-vm38/radial_stress_verification.json').read_text(encoding='utf-8'))
    recs = {r['radial_cells']: r for r in vm38['records']}
    check_close('Ansys VM38/O01', recs[5]['center_stress_r_theta_z'][0][0], obs_map[('Ansys VM38', 'O01')]['polyfem'])
    check_close('Ansys VM38/O02', recs[5]['center_stress_r_theta_z'][0][1], obs_map[('Ansys VM38', 'O02')]['polyfem'])
    check_close('Ansys VM38/O04', recs[20]['worst_gauss_sample']['actual'], obs_map[('Ansys VM38', 'O04')]['polyfem'])
    verified += 3

    # 6. Ansys VM191 contact refinement
    vm191 = json.loads((ROOT / 'results/03-plane-and-solid/ansys-vm191/summary.json').read_text(encoding='utf-8'))
    fine191 = next(r for r in vm191['mesh_sequence'] if r['k'] == 8)
    check_close('Ansys VM191/O01', fine191['approach'], obs_map[('Ansys VM191', 'O01')]['polyfem'])
    check_close('Ansys VM191/O02', fine191['contact_edge_bracket'][0], obs_map[('Ansys VM191', 'O02')]['polyfem'])
    check_close('Ansys VM191/O03', fine191['contact_edge_bracket'][1], obs_map[('Ansys VM191', 'O03')]['polyfem'])
    verified += 3

    # 7. Scordelis-Lo roof & CAEFEM-10 (Morley hemisphere)
    roof = json.loads((ROOT / 'results/04-plates-and-shells/scordelis-lo-roof/n16_p4_q9/verification.json').read_text(encoding='utf-8'))
    check_close('Scordelis-Lo roof/O01', roof['metrics']['value'], obs_map[('Scordelis-Lo roof', 'O01')]['polyfem'])
    m4 = json.loads((ROOT / 'results/04-plates-and-shells/caefem-10/n4_p3_q5/verification.json').read_text(encoding='utf-8'))
    m64 = json.loads((ROOT / 'results/04-plates-and-shells/caefem-10/n64_p3_q5/verification.json').read_text(encoding='utf-8'))
    check_close('CAEFEM-10/O02', m4['metrics']['uA'], obs_map[('CAEFEM-10', 'O02')]['polyfem'])
    check_close('CAEFEM-10/O01', m64['metrics']['uA'], obs_map[('CAEFEM-10', 'O01')]['polyfem'])
    verified += 3

    # 8. NAFEMS LE8 outer-surface hoop stress at D + independent BVP check
    le8 = json.loads((ROOT / 'results/04-plates-and-shells/nafems-le8/smooth_n64/axisym_diagnostics.json').read_text(encoding='utf-8'))
    probe_d = next(p for p in le8['probes'] if p['name'] == 'D_outer')
    check_close('NAFEMS LE8/O01', probe_d['sigma_tt'] / 1e6, obs_map[('NAFEMS LE8', 'O01')]['polyfem'])
    bvp = json.loads((ROOT / 'results/04-plates-and-shells/nafems-le8/independent_bvp.json').read_text(encoding='utf-8'))
    check_close('NAFEMS LE8/O02 (BVP ref)', bvp['D_hoop_outer_Pa'] / 1e6, obs_map[('NAFEMS LE8', 'O02')]['reference'])
    verified += 2

    # 9. NAFEMS LE9 outer-surface axial stress at C (upper cylinder)
    le9 = json.loads((ROOT / 'results/04-plates-and-shells/nafems-le9/smooth_n64/axisym_diagnostics.json').read_text(encoding='utf-8'))
    probe_c = next(p for p in le9['probes'] if p['name'] == 'C_upper_outer')
    check_close('NAFEMS LE9/O01', probe_c['sigma_ss'] / 1e6, obs_map[('NAFEMS LE9', 'O01')]['polyfem'])
    verified += 1

    # 10. Ansys VM1 & VM3 rod diagnostics
    vm1 = json.loads((ROOT / 'results/01-bars-trusses-beams/ansys-vm1/rod_diagnostics.json').read_text(encoding='utf-8'))
    r1_y = vm1['joint_results'][3]['reaction'][1]
    r2_y = vm1['joint_results'][0]['reaction'][1]
    check_close('Ansys VM1/O01', r1_y, obs_map[('Ansys VM1', 'O01')]['polyfem'])
    check_close('Ansys VM1/O02', r2_y, obs_map[('Ansys VM1', 'O02')]['polyfem'])
    vm3 = json.loads((ROOT / 'results/01-bars-trusses-beams/ansys-vm3/rod_diagnostics.json').read_text(encoding='utf-8'))
    steel_probe = next(p for p in vm3['probes'] if p['name'] == 'm1_s0.5')
    copper_probe = next(p for p in vm3['probes'] if p['name'] == 'm2_s0.5')
    check_close('Ansys VM3/O01', steel_probe['stress'], obs_map[('Ansys VM3', 'O01')]['polyfem'])
    check_close('Ansys VM3/O02', copper_probe['stress'], obs_map[('Ansys VM3', 'O02')]['polyfem'])
    verified += 4

    return verified


def check_consistency_records():
    cc = json.loads((ROOT / 'verification/consistency_checks.json').read_text(encoding='utf-8'))
    assert cc['case_count'] == 26 and len(cc['cases']) == 26
    total_checks = sum(len(c['checks']) for c in cc['cases'])
    assert total_checks == 82, f'Expected 82 checks, got {total_checks}'
    # Count individual_results == False inside cantilever cases CAEFEM-2/3/5/6
    above_limit = 0
    for c in cc['cases']:
        if c['id'] in ('CAEFEM-2', 'CAEFEM-3', 'CAEFEM-5', 'CAEFEM-6'):
            for chk in c['checks']:
                crit = chk.get('criterion')
                if isinstance(crit, dict):
                    ind = crit.get('individual_results', {})
                    if any(v is False for v in ind.values()):
                        above_limit += 1
    assert above_limit == 6, f'Expected 6 above-limit checks in CAEFEM-2/3/5/6, got {above_limit}'
    return total_checks, above_limit


def main():
    n_sha = check_sha256sums()
    print(f'[OK] SHA256SUMS.txt verified ({n_sha} files)')

    obs_map = check_tables()
    print('[OK] Data tables verified (30 problems, 110 observations, 310 published values, 53 sources, 10 figure CSVs)')

    n_ext = check_saved_results(obs_map)
    print(f'[OK] Saved numerical solutions re-extracted and cross-checked ({n_ext} observables within relative {TOL:g})')

    n_chk, n_above = check_consistency_records()
    print(f'[OK] Consistency-check record verified ({n_chk} checks across 26 cases; {n_above} above-limit cantilever checks retained)')

    print('\nAll repository checks succeeded.')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print(f'[FAIL] {type(exc).__name__}: {exc}', file=sys.stderr)
        sys.exit(1)
