#!/usr/bin/env python3
"""Phase 94 w1: construct and exactly validate the NEW lower n30 candidate.

Discovery: full n21 coset spectrum (via FFT convolutions over F7^7) has
  R_phi21(0) = 0.946897810168...
  R_phi21(+-t*) = 0.946302473908...  t* = (0,0,3,0,0,6,0) in F7^7
strictly LOWER than the zero-syndrome (n21 record) coset.

Let K9 = KORDER (3x9, D9=47 rows) and take the B-block-first column order
(y = 9 B-columns first, x = 21 A-columns last):
  K_new = [[ U , K21 ],
           [ K9,  0  ]]          (10 x 30)
with U (7x9) supported on free column 5 of K9:  U[:,5] = -t* = (0,0,4,0,0,1,0).
Then D(K_new) = {(y,x): y in D9, x in A21(-U y)} with -U y = y_5 * t*, so
every y in D9 maps to target 0 (if y_5=0) or +-t* (if y_5=+-1).
The natural-order R_phi (y then x) factors exactly as
  R_phi = R_phi9 + sum_{y in D9} p9(y) R_phi21(y_5 t*).
This is a strict drop below the n30 record 1.365863097384830186889... by
about 2.298778e-4.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n30_lib as L

OUT = HERE.parent / 'outputs'
WORK = HERE.parent / 'work'

TSTAR = np.array([0, 0, 3, 0, 0, 6, 0], dtype=np.int64)
TSTAR_CODE = 100989
TNEG_TSTAR = (-TSTAR) % 7
TNEG_TSTAR_CODE = 17003


def build_candidate():
    Knew = np.zeros((10, 30), dtype=np.int64)
    Knew[:7, :9] = 0
    Knew[:7, 9:] = L.K21_NP
    Knew[7:, :9] = L.K9_NP
    Knew[7:, 9:] = 0
    # U[:,5] = -t*
    Knew[:7, 5] = (-TSTAR) % 7
    return Knew


def build_D_new(coset_engine=None, targets_cache=None):
    """Explicit D rows in natural column order (y first 9, x last 21)."""
    D9, wt9 = L.build_D9_direct()
    if coset_engine is None:
        coset_engine = L.N21CosetEngine()
    tcache = {}
    parts = []
    wts = []
    ys_used = []
    for i in range(len(D9)):
        y = D9[i].astype(np.int64)
        y5 = int(y[5])
        code = 0 if y5 == 0 else (TSTAR_CODE if y5 == 1 else TNEG_TSTAR_CODE)
        if code not in tcache:
            tv = np.array(L.decode_mod7(code, 7), dtype=np.int64)
            tcache[code] = coset_engine.coset(tv)
        X, wX = tcache[code]
        m = len(X)
        yy = np.tile(D9[i], (m, 1))
        parts.append(np.concatenate([yy, X], axis=1))
        wts.append(wX.astype(np.int32) + int(wt9[i]))
    D = np.concatenate(parts)
    wt = np.concatenate(wts).astype(np.int16)
    return D, wt, tcache


def component_stats():
    """Direct stats of the three cosets 0, +t*, -t*."""
    E = L.N21CosetEngine()
    out = {}
    for name, code in (("0", 0), ("plus", TSTAR_CODE), ("minus", TNEG_TSTAR_CODE)):
        tv = np.array(L.decode_mod7(code, 7), dtype=np.int64)
        X, w = E.coset(tv)
        r = L.stats_D(X, w, n=21, want_levels=True)
        out[name] = r
    return out


def additive_formula(comps):
    D9, wt9 = L.build_D9_direct()
    r9 = L.stats_D(D9, wt9, n=9, want_levels=True)
    UWT9 = L.U ** wt9.astype(np.float64)
    p = UWT9 / UWT9.sum()
    ys5 = D9[:, 5].astype(np.int64)
    # y_5 = +1 -> target +t*, y_5=-1 -> target -t*
    # recompute additive components
    EPtot = sum(r9['EP']) + sum(p[i] * sum(comps['plus' if ys5[i] == 1 else 'minus']['EP'] if ys5[i] != 0 else comps['0']['EP']) for i in range(len(p)))
    ELtot = sum(r9['EL']) + sum(p[i] * sum(comps['plus' if ys5[i] == 1 else 'minus']['EL'] if ys5[i] != 0 else comps['0']['EL']) for i in range(len(p)))
    Ea = r9['Ea'] + sum(p[i] * (comps['plus' if ys5[i] == 1 else 'minus']['Ea'] if ys5[i] != 0 else comps['0']['Ea']) for i in range(len(p)))
    target = Ea * L.LN1U
    # EC levels: prefix = r9 EC; suffix = weighted avg of coset EC
    ECs = []
    for lev in range(9):
        ECs.append(float(r9['EC'][lev]))
    for lev in range(21):
        val = sum(p[i] * (comps['plus' if ys5[i] == 1 else 'minus']['EC'][lev] if ys5[i] != 0 else comps['0']['EC'][lev]) for i in range(len(p)))
        ECs.append(float(val))
    RJ = -sum(float(np.log(max(x, 1e-300))) for x in ECs) - target
    Cfull = sum(p[i] ** 2 * (comps['plus' if ys5[i] == 1 else 'minus']['C_full'] if ys5[i] != 0 else comps['0']['C_full']) for i in range(len(p)))
    Rfull = -float(np.log(Cfull)) - target
    return dict(R_phi=float(EPtot - target), R2=float(ELtot - target), R_J=float(RJ),
                R_full=float(Rfull), Ea=float(Ea), target=float(target),
                n_rows=int(sum(len(L.build_D9_direct()[0][i:i + 1]) for i in range(1))))


def main():
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    kdir = OUT / 'candidate_new_best'
    kdir.mkdir(exist_ok=True)
    Knew = build_candidate()
    np.save(WORK / 'Knew.npy', Knew)
    rr, piv = L.rref_mod7(Knew, n=30, r=10)
    rank = L.rank_mod7(Knew)
    rank_ok = (rr is not None)
    rref_self = bool(rr is not None and np.array_equal(np.asarray(rr, dtype=np.int64) % 7, Knew % 7))
    print("rank", rank, "rank_ok", rank_ok, "rref_self", rref_self, "piv", piv, flush=True)

    # hitting: factor-level and outer-OR proof
    h21 = L.hitting_report(L.K21_NP)
    h9 = L.hitting_report(L.K9_NP)
    print("h21", h21, "h9", h9, flush=True)

    comps = component_stats()
    expr = additive_formula(comps)
    print("additive formula metrics", {k: expr[k] for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target')}, flush=True)

    t1 = time.time()
    Dn, wtN, tcache = build_D_new()
    print("built D_new", Dn.shape, "sec", round(time.time() - t1, 2), flush=True)
    # verify every row is in signed kernel of Knew
    Kd = (Dn.astype(np.int64) @ Knew.T) % 7
    ok_kernel = bool((Kd == 0).all())
    uniq = len(np.unique(np.ascontiguousarray((Dn.astype(np.int16) + 1) @
                                              (np.array([3 ** (29 - i) for i in range(29)], dtype=np.int64))).view(np.int64))) if False else None
    # uniqueness via base3 codes
    cat = Dn.astype(np.int64) + 1
    codes = cat @ np.array([3 ** (29 - i) for i in range(30)], dtype=np.int64)
    uniq = int(len(np.unique(codes)))
    print("kernel ok", ok_kernel, "unique rows", uniq, "D_size", len(Dn), flush=True)
    t2 = time.time()
    full = L.stats_D(Dn, wtN, n=30)
    print("full stats", {k: full[k] for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target', 'Z', 'C_full', 'D_size')},
          "sec", round(time.time() - t2, 2), flush=True)
    diff = {k: float(full[k] - expr[k]) for k in ('R_phi', 'R2', 'R_J', 'R_full', 'Ea', 'target')}
    print("full-minus-additive", diff, flush=True)
    print("delta vs record float", float(full['R_phi'] - 1.365863097384830186889), flush=True)

    res = dict(
        candidate_rows=Knew.tolist(),
        column_order="B-first: columns 0..8 are the 9 K9 coordinates y; columns 9..29 are the 21 K21 coordinates x",
        rank=int(rank), rref_self=rref_self, pivots=[int(x) for x in piv],
        hitting_factor_n21=h21, hitting_factor_n9=h9,
        D_size=int(len(Dn)), D_unique=int(uniq), kernel_ok=ok_kernel,
        full_float={k: float(full[k]) for k in full.keys()},
        additive_float=expr,
        full_minus_additive=diff,
        record_baseline=1.365863097384830186889,
        delta=float(full['R_phi'] - 1.365863097384830186889),
        elapsed=round(time.time() - t0, 2),
    )
    with open(OUT / '03_candidate_new_best.json', 'w') as f:
        json.dump(res, f, indent=1)
    print("wrote", OUT / '03_candidate_new_best.json', "elapsed", round(time.time() - t0, 2), flush=True)


if __name__ == '__main__':
    main()
