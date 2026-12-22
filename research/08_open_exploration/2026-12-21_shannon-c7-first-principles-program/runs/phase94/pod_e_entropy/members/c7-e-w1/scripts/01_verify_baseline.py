#!/usr/bin/env python3
"""Phase 94 w1: independent exact baseline audit of the CURRENT n30 record
K30 = blockdiag(K21 D7721, K9=KORDER D47), plus factor audits.
Checks: rank/RREF/pivots, D21=7721, D9=47, D30 product=362887, digest,
histogram convolution, full float metrics on explicit D30 vs additive,
hitting factor bad=0 (n21 823542, n9 342), full direct hitting scan of
7^10-1 (via compiled C helper), Decimal additive from components if present.
"""
from __future__ import annotations
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n30_lib as L

OUT = HERE.parent / 'outputs'
WORK = HERE.parent / 'work'
OUT.mkdir(exist_ok=True)
WORK.mkdir(exist_ok=True)

checks = []


def chk(name, ok, detail=None):
    checks.append(dict(name=name, ok=bool(ok), detail=detail))
    print(('PASS' if ok else 'FAIL'), name, detail if detail is not None else '', flush=True)
    return ok


def main():
    t0 = time.time()
    K = L.K30_BASE
    # ---- rank / RREF / pivots
    Kd = K % 7
    rr, piv = L.rref_mod7(Kd, n=30, r=10)
    chk('rank10_rref_exists', rr is not None)
    chk('rref_self', rr is not None and np.array_equal(np.asarray(rr) % 7, Kd),
        'pivots=' + str(list(piv)))
    chk('pivots_match_brief', list(piv) == [0, 1, 2, 3, 4, 7, 11, 21, 23, 25], list(piv))
    chk('row0_is_K21_padded', np.array_equal(Kd[0], np.concatenate([L.K21_NP[0], np.zeros(9, dtype=np.int64)])))
    chk('bottom_is_K9', np.array_equal(Kd[7:, 21:], L.K9_NP) and (Kd[7:, :21] == 0).all())

    # ---- factors
    rr21, piv21 = L.rref_mod7(L.K21_NP, n=21, r=7)
    rr9, piv9 = L.rref_mod7(L.K9_NP, n=9, r=3)
    chk('K21_rref_self_pivots', rr21 is not None and np.array_equal(np.asarray(rr21) % 7, L.K21_NP) and list(piv21) == [0, 1, 2, 3, 4, 7, 11])
    chk('K9_rref_self_pivots', rr9 is not None and np.array_equal(np.asarray(rr9) % 7, L.K9_NP) and list(piv9) == [0, 2, 4])

    D21, wt21 = L.build_D21_direct()
    D9, wt9 = L.build_D9_direct()
    chk('D21_size_7721', len(D21) == 7721, len(D21))
    chk('D9_size_47', len(D9) == 47, len(D9))
    # all D rows in kernel & unique
    chk('D21_kernel', bool(((D21.astype(np.int64) @ L.K21_NP.T) % 7 == 0).all()))
    chk('D9_kernel', bool(((D9.astype(np.int64) @ L.K9_NP.T) % 7 == 0).all()))
    cat21 = D21.astype(np.int64) + 1
    c21 = cat21 @ np.array([3 ** (20 - i) for i in range(21)], dtype=np.int64)
    cat9 = D9.astype(np.int64) + 1
    c9 = cat9 @ np.array([3 ** (8 - i) for i in range(9)], dtype=np.int64)
    chk('D21_unique', len(np.unique(c21)) == len(D21))
    chk('D9_unique', len(np.unique(c9)) == len(D9))

    t1 = time.time()
    D30, wt30 = L.build_D30_product(D21, wt21, D9, wt9)
    chk('D30_size_362887', len(D30) == 362887, len(D30))
    chk('D30_kernel', bool(((D30.astype(np.int64) @ Kd.T) % 7 == 0).all()))
    cat30 = D30.astype(np.int64) + 1
    c30 = cat30 @ np.array([3 ** (29 - i) for i in range(30)], dtype=np.int64)
    chk('D30_unique', len(np.unique(c30)) == len(D30))
    chk('D30_equals_cartesian', len(D30) == len(D21) * len(D9))
    # histogram convolution
    h21 = L.hist_dict(wt21)
    h9 = L.hist_dict(wt9)
    conv = {}
    for a, ca in h21.items():
        for b, cb in h9.items():
            conv[a + b] = conv.get(a + b, 0) + ca * cb
    h30 = L.hist_dict(wt30)
    chk('weight_hist_convolution', conv == h30, dict(n_weights=len(h30)))
    # digest (lex-sorted rows+1 base3 codes, then raw bytes of rows and weights)
    order = np.argsort(c30, kind='stable')
    Ds = np.ascontiguousarray(D30[order])
    ws = np.ascontiguousarray(wt30[order])
    digest = L.D_digest(Ds, ws)
    chk('D_digest_computed', True, digest)

    # ---- float stats
    r21 = L.stats_D(D21, wt21, n=21)
    r9 = L.stats_D(D9, wt9, n=9)
    r30 = L.stats_D(D30, wt30, n=30)
    add = {k: float(r21[k] + r9[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea')}
    for k in ('R_phi', 'R2', 'R_J', 'R_full'):
        chk('float_additive_' + k, abs(float(r30[k]) - add[k]) < 1e-9,
            dict(full=float(r30[k]), additive=add[k], diff=float(r30[k]) - add[k]))

    # ---- hitting factors
    H21 = L.hitting_report(L.K21_NP)
    H9 = L.hitting_report(L.K9_NP)
    chk('hitting_factor_n21_bad0', H21['bad_nonzero'] == 0 and H21['total_nonzero'] == 823542, H21)
    chk('hitting_factor_n9_bad0', H9['bad_nonzero'] == 0 and H9['total_nonzero'] == 342, H9)

    # ---- full direct hitting scan on n30 baseline via C helper
    with open(WORK / 'K30base.txt', 'w') as f:
        for row in Kd:
            f.write(' '.join(map(str, row.tolist())) + '\n')
    exe = WORK / 'hitting_scan_n30'
    if not exe.exists():
        subprocess.run(['clang', '-O3', '-pthread', '-o', str(exe), str(HERE / 'hitting_scan_n30.c')], check=True)
    cp = subprocess.run([str(exe), str(WORK / 'K30base.txt'), '8'], capture_output=True, text=True, check=True)
    line = cp.stdout.strip()
    chk('hitting_full_direct_n30', 'bad_nonzero=0' in line and 'total_nonzero=282475248' in line, line)

    # ---- Decimal baseline from components if available
    decimal_info = None
    fz = OUT / '05_comp_zero.json'
    fp = OUT / '05_comp_plus.json'
    fm = OUT / '05_comp_minus.json'
    if fz.exists():
        cz = json.loads(fz.read_text())
        cpj = json.loads(fp.read_text())
        cmj = json.loads(fm.read_text())
        decimal_info = dict(note='component Decimal stats present (Rphi baseline = comp_zero R_phi)',
                            R_phi_zero=cz['R_phi'], R2_zero=cz['R2'])

    res = dict(checks=checks, all_pass=all(c['ok'] for c in checks),
               r21_float={k: float(r21[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'Z', 'C_full', 'target')},
               r9_float={k: float(r9[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'Z', 'C_full', 'target')},
               r30_float={k: float(r30[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'Z', 'C_full', 'target')},
               additive_float=add, D_digest_sorted_lex=digest,
               histograms=dict(n21=h21, n9=h9, n30=h30),
               decimal=decimal_info,
               elapsed=round(time.time() - t0, 2))
    with open(OUT / '01_verify_baseline.json', 'w') as f:
        json.dump(res, f, indent=1)
    print('ALL_PASS', res['all_pass'], 'elapsed', res['elapsed'], flush=True)


if __name__ == '__main__':
    main()
