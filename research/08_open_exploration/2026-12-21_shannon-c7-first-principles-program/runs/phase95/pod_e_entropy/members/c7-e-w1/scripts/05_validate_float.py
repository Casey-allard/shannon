#!/usr/bin/env python3
"""Phase 95 w1: explicit construction + direct float validation of F2 mixed records.

For each candidate:
  K_new = [[U, K_A],[K_B,0]], y=B block first (nB coords), x=A block last (nA).
  U[:, j] = -t_A (single column), so t_y = -U y = y_j * t_A in {0, +-t_A}.
Validates rank, hitting factors, direct explicit D (where memory-feasible),
direct stats_D vs coset-mixture formula, D digest and sizes.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

import lib95 as M
import lib94_copy as L
import mixlib as X

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

DIRECT_LIMIT = 16_000_000  # explicit row materialization limit


def digest_D(D, wt=None):
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(D, dtype=np.int8).tobytes())
    if wt is not None:
        h.update(np.ascontiguousarray(wt, dtype=np.int16).tobytes())
    return h.hexdigest()


def main(only=None):
    t0 = time.time()
    A = {name: X.add_full_A_tables(X.load_A(name)) for name in ("n12", "n21")}
    B = X.load_B_components()
    fpath = OUT / "05_validate_float.json"
    cur = {}
    if fpath.exists():
        try:
            for c in json.loads(fpath.read_text()).get('candidates', []):
                cur[c['tag']] = c
        except Exception:
            cur = {}
    for cand in X.CANDIDATES:
        if only and cand['tag'] not in only:
            continue
        Aname, Bname, j, nout = cand['Aname'], cand['Bname'], cand['j'], cand['nout']
        Aa = A[Aname]
        Bb = B[Bname]
        K_A = {12: M.K12_NP, 21: L.K21_NP}[int(Aname[1:])]
        K_B = Bb['K']
        U = X.build_U(Aname, Bname, B, j)
        K = M.mix_rows(U, K_A, K_B)
        rr, piv = L.rref_mod7(K, n=K.shape[1], r=K.shape[0])
        rank = L.rank_mod7(K)
        hA = L.hitting_report(K_A)
        if K_B.shape[0] <= 7:
            hB = L.hitting_report(K_B)
            hBrec = hB
        else:
            hBrec = dict(note='factor block, hitting follows from factor theorem',
                         r=int(K_B.shape[0]), n=int(K_B.shape[1]))
        rec = dict(tag=cand['tag'], Aname=Aname, Bname=Bname, j=j, nout=nout,
                   K_new_rows=K.astype(int).tolist(),
                   U_rows=U.astype(int).tolist(),
                   rank=int(rank), pivots=list(piv) if piv else None,
                   rref_self=bool(rr is not None and np.array_equal(np.asarray(rr) % 7, K)),
                   factor_hitting=dict(A=hA, B=hBrec,
                                       both_hit=bool(hA['bad_nonzero'] == 0 and
                                                     (hBrec.get('bad_nonzero', 0) == 0))))
        f = X.mix_metrics_float_full(Aa, Bb, U)
        rec['formula_float'] = {k: float(v) for k, v in f.items()
                                if k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'C_full')}
        rec['delta_vs_current'] = float(X.CURRENT[nout] - f['R_phi'])
        rec['improves_current'] = bool(f['R_phi'] < X.CURRENT[nout] - 1e-12)
        rec['current_record'] = X.CURRENT[nout]
        # group counts for single column (y_j = 0,+1,-1)
        D_b, wt_b = Bb['D'], Bb['wt']
        col = D_b[:, j]
        counts = dict(zero=int((col == 0).sum()), plus=int((col == 1).sum()),
                      minus=int((col == -1).sum()))
        sz0 = int(len(M.build_factor_D(Aname)['D']))
        if Aname == 'n21':
            szt = 7517
        else:
            # size of coset t12 via ternary enumeration
            T = L.ternary(12)
            Tm = L.ternary_mod(12).astype(np.int32)
            S = (Tm @ M.K12_NP.T.astype(np.int32)) % 7
            cc = L.encode_mod7(S)
            szt = int((cc == Aa['tA_code']).sum())
        D_size = int(counts['zero'] * sz0 + (counts['plus'] + counts['minus']) * szt)
        rec['coset_sizes'] = dict(A_zero=sz0, A_t=szt)
        rec['counts_by_col'] = counts
        rec['D_size_formula'] = D_size
        # build explicit D if feasible
        if D_size <= DIRECT_LIMIT:
            tb = time.time()
            D, wt = X.build_explicit_D(Aa, Bb, U)
            rec['D_build_sec'] = round(time.time() - tb, 2)
            rec['D_size_direct'] = int(len(D))
            rec['D_unique'] = bool(len(np.unique(D, axis=0)) == len(D))
            rec['D_digest'] = digest_D(D, wt)
            rec['D_weight_hist'] = {int(k): int(v) for k, v in zip(*np.unique(wt, return_counts=True))}
            tb = time.time()
            st = L.stats_D(D, wt, n=nout)
            rec['direct_sec'] = round(time.time() - tb, 2)
            rec['direct_float'] = {k: float(st[k]) for k in
                                   ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'Z', 'C_full')}
            rec['formula_minus_direct'] = {
                k: float(rec['formula_float'][k] - rec['direct_float'][k])
                for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'C_full')}
            # free memory
            del D, wt
        else:
            rec['direct_skipped'] = f"D_size {D_size} > limit {DIRECT_LIMIT}"
        cur[cand['tag']] = rec
        results = [cur[c['tag']] for c in X.CANDIDATES if c['tag'] in cur]
        print(f"{cand['tag']}: rank={rank} improves={rec['improves_current']} "
              f"formula Rphi={f['R_phi']:.15f} delta={rec['delta_vs_current']:.9e} "
              f"D={D_size} " +
              ("direct_diff=" + format(max(abs(v) for v in rec['formula_minus_direct'].values()), '.2e')
               if 'formula_minus_direct' in rec else "direct_skipped"), flush=True)
        # persist incrementally
        (OUT / "05_validate_float.json").write_text(json.dumps(dict(
            elapsed_sec=round(time.time() - t0, 2), candidates=results), indent=1))
    results = [cur[c['tag']] for c in X.CANDIDATES if c['tag'] in cur]
    (OUT / "05_validate_float.json").write_text(json.dumps(dict(
        elapsed_sec=round(time.time() - t0, 2), candidates=results), indent=1))
    print("total elapsed", round(time.time() - t0, 2))


if __name__ == "__main__":
    only = sys.argv[1:] if len(sys.argv) > 1 else None
    main(only)
