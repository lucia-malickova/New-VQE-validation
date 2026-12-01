#!/usr/bin/env python3
"""Reproduce the additional R3 benchmarks without changing archived inputs."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
A = ROOT / '01_OH_Cu'
B = ROOT / '02_Cu_followup'
C = ROOT / '03_Hubbard'
D = ROOT / '04_truncation'
REF = A / 'runs/20261127_124228_871'


def verify():
    seen = set()
    for line in (ROOT / 'SHA256SUMS.txt').read_text(encoding='utf-8').splitlines():
        digest, name = line.split('  ', 1)
        f = ROOT / name
        if f.resolve().is_relative_to(ROOT) and f.is_file() and hashlib.sha256(f.read_bytes()).hexdigest() == digest:
            seen.add(name)
        else:
            raise RuntimeError(f'ARCHIVE_HASH_MISMATCH: {name}')
    print(f'ARCHIVE_SHA256_PASS ({len(seen)} files)', flush=True)


def run(script, *args):
    env = os.environ.copy()
    for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        env[name] = '1'
    env['PYTHONDONTWRITEBYTECODE'] = '1'
    cmd = [sys.executable, str(script), *map(str, args)]
    print('RUN', *cmd, flush=True)
    subprocess.run(cmd, check=True, env=env)


def compare(actual, archived, keys, fields):
    def index(path):
        with path.open(newline='') as f:
            rows = list(csv.DictReader(f))
        result = {tuple(r[k] for k in keys):r for r in rows}
        if len(result) != len(rows):
            raise RuntimeError(f'DUPLICATE_KEYS: {path}')
        return result
    got, ref = index(actual), index(archived)
    if got.keys() != ref.keys():
        raise RuntimeError(f'ROW_KEYS_DIFFER: {actual}')
    for k in got:
        for field, tol in fields.items():
            x, y = float(got[k][field]), float(ref[k][field])
            if not (math.isfinite(x) and math.isfinite(y) and abs(x-y) <= tol):
                raise RuntimeError(f'NUMERICAL_REVIEW_REQUIRED: {actual.name} {k} {field} {x} vs {y} tol={tol}')
    print('REFERENCE_COMPARISON_PASS', actual.name, len(got), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--verify-only', action='store_true')
    p.add_argument('--mode', choices=['quick', 'all'], default='quick')
    p.add_argument('--output', type=Path)
    a = p.parse_args()
    verify()
    if a.verify_only:
        return
    if a.output is None:
        p.error('--output is required for a rerun')
    out = a.output.resolve()
    if out.is_relative_to(ROOT):
        p.error('Use a new output directory outside the archived evidence directory')
    out.mkdir(parents=True, exist_ok=False)
    run(A/'calculations/verify_inputs.py', '--repo', A/'input_repo_snapshot', '--manifest', A/'inputs_manifest.json', '--output', out/'verified_inputs.json')
    run(A/'calculations/oh_length_audit.py', '--repo', A/'input_repo_snapshot', '--output', out/'OH')
    run(A/'calculations/check_oh.py', out/'OH')
    compare(out/'OH/oh_length_audit.csv', REF/'OH/oh_length_audit.csv', ['factors'], {'Eproj_mEh':0.005, 'Eparent_mEh':0.005, 'F_parent':5e-6, 'Dseq':5e-4})
    run(C/'parity_audit.py', '--output', out/'parity')
    compare(out/'parity/endpoints.csv', C/'results/endpoints.csv', ['U_over_t'], {'projected_error_t':1e-8, 'parent_error_t':1e-5, 'parent_fidelity':1e-6, 'parity_weight':1e-6, 'positive_fidelity':1e-10})
    run(C/'hubbard_correlation.py', '--output', out/'hubbard_correlation.csv')
    compare(out/'hubbard_correlation.csv', C/'results/hubbard_correlation.csv', ['U_over_t'], {'E_exact_t':1e-9, 'F_noninteracting':1e-9, 'Tr_gamma_minus_gamma2':1e-9})
    run(D/'truncation_audit.py', '--repo', B/'input_repo_snapshot', '--endpoints', B/'followup_results/tightened_order_endpoints.json', '--output', out/'truncation')
    # The per-script assertions also verify local mathematical and numerical identities.
    compare(out/'truncation/summary.csv', D/'results/summary.csv', ['K'], {'E_truncated_mEh':1e-6, 'E_exact_mEh':1e-7, 'F':1e-9, 'F_lower':1e-8})
    if a.mode == 'all':
        run(A/'calculations/cu_optimizer_audit.py', '--repo', A/'input_repo_snapshot', '--output', out/'Cu', '--order-test')
        run(B/'followup.py', '--repo', B/'input_repo_snapshot', '--endpoints', B/'original_endpoints.json', '--output', out/'Cu_followup')
        run(C/'site_pool_audit.py', '--output', out/'site_pool')
        # Optimizer basins may differ between platforms. Do not silently classify
        # a different set of stationary endpoints as identical to the archive.
        rows = json.loads((out/'Cu/endpoints.json').read_text())
        if len(rows) != 13:
            raise RuntimeError('Expected 13 Cu endpoints, including failures')
        print('CU_OPTIMIZER_RERUN_COMPLETE: compare statuses, local basins and all endpoints against the archived record', flush=True)
    print('RERUN_COMPLETED', a.mode, out, flush=True)


if __name__ == '__main__':
    main()
