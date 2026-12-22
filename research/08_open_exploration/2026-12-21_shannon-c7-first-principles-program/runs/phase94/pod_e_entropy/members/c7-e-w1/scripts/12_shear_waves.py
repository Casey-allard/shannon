#!/usr/bin/env python3
"""Phase 94 w1: exhaustive hitting-preserving column-shear sweeps around the
NEW n30 record K_new = [[U,K21],[K9,0]] (y-first).

n21 block shear: K21' = K21 with col_tgt += a*col_src.  K' = [[U,K21'],[K9,0]].
  Hitting of K' <=> hitting of K21' (since for every alpha the affine coset
  alpha*e5 + rowspace(K9) contains a safe vector; verified separately).
  => enumerate hitting-preserving shears of K21 (1251 of 2520 ordered shears).
  Cosets A21'(0), A21'(t*) are rebuilt by MITM; stats via explicit D'.
n9 block shear: K9' = K9 M_y, U' = U M_y.
  K' = [[U M_y,K21],[K9 M_y,0]]; hitting <=> hitting of K9' (given K21 hitting).
  130 hitting-preserving shears of K9.
Outputs per-candidate R_phi etc. Any candidate below current record is saved
for exact validation.
"""
from __future__ import annotations
import itertools
import json
import sys
import time
from pathlib import Path
import multiprocessing as mp
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n30_lib as L

OUT = HERE.parent / 'outputs'
WORK = HERE.parent / 'work'
TSTAR = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
TSTAR_CODE = 100989
RECORD = 1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616
RECORD_F = float(1.36563321956745005411152613144783130934270477276549)


def hit_shears(K):
    r, n = K.shape
    Co = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int8)[1:]
    V = (Co.astype(np.int16) @ K.astype(np.int16)) % 7
    H = (V == 3) | (V == 4)
    cnt = H.sum(axis=1)
    valid = []
    for i in range(n):
        for j in range(i + 1, n):
            out = cnt - H[:, i].astype(np.int8) - H[:, j].astype(np.int8)
            sel = out == 0
            need = sel & (~H[:, i])
            if not need.any():
                oks = list(range(1, 7))
            else:
                vi = V[need, i].astype(np.int16)
                vj = V[need, j].astype(np.int16)
                oks = [a for a in range(1, 7) if np.all((((vj + a * vi) % 7) == 3) | (((vj + a * vi) % 7) == 4))]
            if oks:
                valid += [(i, j, a) for a in oks]
            need2 = sel & (~H[:, j])
            if not need2.any():
                oks2 = list(range(1, 7))
            else:
                vj = V[need2, j].astype(np.int16)
                vi = V[need2, i].astype(np.int16)
                oks2 = [a for a in range(1, 7) if np.all((((vi + a * vj) % 7) == 3) | (((vi + a * vj) % 7) == 4))]
            if oks2:
                valid += [(j, i, a) for a in oks2]
    return valid


def shear_K(K, src, tgt, a):
    K2 = K.copy()
    K2[:, tgt] = (K2[:, tgt] + a * K2[:, src]) % 7
    return K2


def build_D21_cosets(K21p, engine=None):
    if engine is None:
        engine = L.N21CosetEngine(K21p)
    X0, w0 = engine.coset(np.zeros(7, dtype=np.int64))
    Xp, wp = engine.coset(TSTAR)
    return X0, w0, Xp, wp


def build_D30_candidate_n21shear(D9, wt9, X0, w0, Xp, wp):
    """D rows y-first: y in D9; target y5*t*; cosets 0, +t*, -t*."""
    # minus coset rows = -Xp (negation), same weights wp
    Xn = (-Xp.astype(np.int16)).astype(np.int8)
    parts = []
    wts = []
    for i in range(len(D9)):
        y5 = int(D9[i, 5])
        if y5 == 0:
            X, wX = X0, w0
        elif y5 == 1:
            X, wX = Xp, wp
        else:
            X, wX = Xn, wp
        m = len(X)
        parts.append(np.concatenate([np.tile(D9[i], (m, 1)), X], axis=1))
        wts.append(wX.astype(np.int32) + int(wt9[i]))
    D = np.concatenate(parts)
    wt = np.concatenate(wts).astype(np.int16)
    return D, wt


def n21_worker(args):
    wid, chunk = args
    D9, wt9 = L.build_D9_direct()
    res = []
    for (src, tgt, a) in chunk:
        K21p = shear_K(L.K21_NP, src, tgt, a)
        t0 = time.time()
        try:
            X0, w0, Xp, wp = build_D21_cosets(K21p)
            D, wt = build_D30_candidate_n21shear(D9, wt9, X0, w0, Xp, wp)
            r = L.stats_D(D, wt, n=30)
            res.append(dict(kind='n21', src=int(src), tgt=int(tgt), a=int(a),
                            R_phi=float(r['R_phi']), R2=float(r['R2']),
                            R_J=float(r['R_J']), R_full=float(r['R_full']),
                            D_size=int(len(D)), seconds=round(time.time() - t0, 2)))
        except Exception as e:
            res.append(dict(kind='n21', src=int(src), tgt=int(tgt), a=int(a), error=str(e)))
    return wid, res


def n9_worker(args):
    wid, chunk = args
    D9, wt9 = L.build_D9_direct()
    # cosets for fixed K21 targets
    E = L.N21CosetEngine()
    X0, w0 = E.coset(np.zeros(7, dtype=np.int64))
    Xp, wp = E.coset(TSTAR)
    Xn = (-Xp.astype(np.int16)).astype(np.int8)
    res = []
    for (src, tgt, a) in chunk:
        t0 = time.time()
        try:
            K9p = shear_K(L.K9_NP, src, tgt, a)
            # M_y: column tgt += a column src.  M_y^{-1}: column tgt -= a column src.
            # old y = M_y y'  => old[tgt] = y'[tgt] + a y'[src]
            Dp, wtp = L.build_D_rref(K9p, 9, 3)
            # map each y' row to old y = M_y y'
            old = Dp.astype(np.int64)
            old[:, tgt] = (old[:, tgt] + a * old[:, src]) % 7
            parts = []
            wts = []
            for i in range(len(Dp)):
                o5 = int(old[i, 5])
                if o5 == 0:
                    X, wX = X0, w0
                elif o5 == 1:
                    X, wX = Xp, wp
                else:  # o5 should be 6 (= -1)
                    X, wX = Xn, wp
                m = len(X)
                parts.append(np.concatenate([np.tile(Dp[i], (m, 1)), X], axis=1))
                wts.append(wX.astype(np.int32) + int(wtp[i]))
            D = np.concatenate(parts)
            wt = np.concatenate(wts).astype(np.int16)
            r = L.stats_D(D, wt, n=30)
            res.append(dict(kind='n9', src=int(src), tgt=int(tgt), a=int(a),
                            R_phi=float(r['R_phi']), R2=float(r['R2']),
                            R_J=float(r['R_J']), R_full=float(r['R_full']),
                            D_size=int(len(D)), seconds=round(time.time() - t0, 2)))
        except Exception as e:
            res.append(dict(kind='n9', src=int(src), tgt=int(tgt), a=int(a), error=str(e)))
    return wid, res


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'n21'
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    t0 = time.time()
    if mode == 'n21':
        valid = hit_shears(L.K21_NP)
        worker, tag = n21_worker, 'n21'
    elif mode == 'n9':
        valid = hit_shears(L.K9_NP)
        worker, tag = n9_worker, 'n9'
    else:
        raise SystemExit('mode n21|n9')
    if limit:
        valid = valid[:limit]
    print(tag, 'valid hitting shears', len(valid), 'nproc', nproc, flush=True)
    chunks = [valid[i::nproc] for i in range(nproc)]
    tasks = [(w, chunks[w]) for w in range(nproc)]
    with mp.get_context('fork').Pool(nproc) as pool:
        out = pool.map(worker, tasks)
    allres = [x for wid, rr in out for x in rr]
    errs = [x for x in allres if 'error' in x]
    good = [x for x in allres if 'error' not in x]
    good.sort(key=lambda x: x['R_phi'])
    print('done', len(good), 'errors', len(errs), 'elapsed', round(time.time() - t0, 1), flush=True)
    for x in good[:10]:
        print('TOP', x['kind'], x['src'], x['tgt'], x['a'], x['R_phi'], 'D', x['D_size'], flush=True)
    lower = [x for x in good if x['R_phi'] < RECORD_F - 1e-12]
    print('LOWER count', len(lower), flush=True)
    with open(OUT / f'12_shear_{tag}_sweep.json', 'w') as f:
        json.dump(dict(mode=mode, valid_count=len(valid), nproc=nproc,
                       elapsed=round(time.time() - t0, 2), record=RECORD,
                       errors=errs, top=good[:200], n_lower=len(lower),
                       all_results=allres), f, indent=1)


if __name__ == '__main__':
    main()
