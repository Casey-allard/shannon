#!/usr/bin/env python3
"""Layered / two-domain construction from two d7 seeds translates.

Layer view: Z7^8 = Z7 (layer coordinate) x Z7^7.  Choose subsets L_t of
Z7^7 for t=0..6; consecutive layers must be cross-separated:
   (L_t - L_{t+1}) cap B = empty   (B = {-1,0,1}^7).
No constraint between non-consecutive layers.

Ansatz: L_t = A_t + phi_t where A_t is a subset of the d7 seed S and
phi_t alternates 0, delta.  Compatibility of an A-layer (phase 0) with a
B-layer (phase delta) is the bipartite relation  a - b in delta + B
forbidden.  Pick A,B as a maximum-weight independent set of this bipartite
graph (LP, totally unimodular; also cross-checked with exact matching).
"""
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import wd_common as wc

MY = HERE.parent
OUT = MY / "outputs"
INPUTS = MY / "inputs"


def bipartite_edges(P_left, P_right, d, delta, box=None):
    if box is None:
        box = wc.offsets_box(d)
    offs = (delta[None, :] + box) % 7
    nR = len(P_right)
    rmap = np.full(7 ** d, -1, dtype=np.int32)
    rmap[wc.encode(P_right)] = np.arange(nR, dtype=np.int32)
    rows = []
    cols = []
    for i in range(len(P_left)):
        q = (P_left[i][None, :] - offs) % 7
        j = rmap[wc.encode(q)]
        js = j[j >= 0]
        if len(js):
            rows.append(np.full(len(js), i, dtype=np.int32))
            cols.append(js)
    if not rows:
        return np.zeros(0, np.int32), np.zeros(0, np.int32)
    return np.concatenate(rows), np.concatenate(cols)


def matching_size(nL, nR, rows, cols):
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    A = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(nL, nR))
    m = maximum_bipartite_matching(A, perm_type="column")
    # perm gives for each row a column or -1
    return int((m >= 0).sum())


def max_weight_indset_bipartite(nL, nR, rows, cols, wL, wR):
    """LP max sum wL_i a_i + wR_j b_j, a_i+b_j<=1 on edges, 0<=a,b<=1."""
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    m = len(rows)
    A = coo_matrix((np.ones(m), (np.arange(m), rows)), shape=(m, nL + nR)).tocsr()
    # add right variable contribution
    A = A + coo_matrix((np.ones(m), (np.arange(m), nL + cols)), shape=(m, nL + nR)).tocsr()
    c = -np.concatenate([np.asarray(wL, dtype=float), np.asarray(wR, dtype=float)])
    bounds = [(0, 1)] * (nL + nR)
    r = linprog(c, A_ub=A, b_ub=np.ones(m), bounds=bounds, method="highs")
    if r.status != 0:
        raise RuntimeError(r.message)
    x = r.x
    A_sel = np.flatnonzero(x[:nL] > 0.5)
    B_sel = np.flatnonzero(x[nL:] > 0.5)
    # verify exact: no edge between selected
    bad = sum(1 for i, j in zip(rows, cols) if x[i] > 0.5 and x[nL + j] > 0.5)
    return A_sel, B_sel, float(-r.fun), bad


def build_layered_code(S, d, delta, A_sel, B_sel, pattern):
    """pattern: list of (phase, side) per layer t.  side in {'A','B',None}."""
    layers = []
    for t, (phase, side) in enumerate(pattern):
        if side is None:
            continue
        base = S[A_sel] if side == "A" else S[B_sel]
        L = (base + np.asarray(phase, dtype=np.int64)[None, :]) % 7
        layer = np.concatenate([np.full((len(L), 1), t, dtype=np.int64), L], axis=1)
        layers.append(layer)
    return np.concatenate(layers, axis=0)


def test_pattern(name, S, d, delta, A_sel, B_sel, pattern):
    P = build_layered_code(S, d, delta, A_sel, B_sel, pattern)
    ok, info = wc.is_independent_exact(P, d + 1)
    return {"name": name, "M": int(len(P)), "independent": bool(ok),
            "beats": wc.beats_baseline(len(P), d + 1),
            "threshold": wc.THRESHOLDS[d + 1]}, P


if __name__ == "__main__":
    t0 = time.time()
    P7 = wc.load_txt(INPUTS / "d7_M3686.txt", 7)
    d = 7
    n = len(P7)
    # candidate shifts: best outside-box conflict counts
    C7 = np.load(OUT / "conflict_d7.npy").astype(np.int64)
    allpts = wc.decode(np.arange(7 ** 7), 7)
    inbox = np.all(np.abs(((allpts + 3) % 7) - 3) <= 1, axis=1)
    C2 = C7.copy(); C2[inbox] = 10 ** 18; C2[0] = 10 ** 18
    order = np.argsort(C2)
    seen = set(); deltas = []
    for i in order:
        dlt = wc.decode(np.array([int(i)]), 7)[0]
        key = tuple(int(x) for x in dlt)
        neg = tuple(int(x) for x in ((-dlt) % 7))
        if key in seen or neg in seen:
            continue
        seen.add(key); deltas.append(dlt)
        if len(deltas) >= 8:
            break
    print("candidate deltas:", [x.tolist() for x in deltas])
    allres = []
    for k, delta in enumerate(deltas):
        rows, cols = bipartite_edges(P7, P7, d, delta)
        nu = matching_size(n, n, rows, cols)
        A1, B1, val1, bad1 = max_weight_indset_bipartite(n, n, rows, cols,
                                                          np.ones(n), np.ones(n))
        A3, B3, val3, bad3 = max_weight_indset_bipartite(n, n, rows, cols,
                                                          np.ones(n), np.ones(n))
        print("delta", delta.tolist(), "edges", len(rows), "max_matching", nu,
              "max |A|+|B|", len(A1) + len(B1), "bad", bad1, flush=True)
        rec = {"delta": delta.tolist(), "edges": int(len(rows)),
               "max_matching": nu, "max_sum": int(len(A1) + len(B1))}
        # patterns:
        # 6-layer alternating A B A B A B with phases 0,d,0,d,0,d; layer6 empty
        pat6 = [(np.zeros(7, dtype=np.int64) if t % 2 == 0 else delta, "A" if t % 2 == 0 else "B") for t in range(6)] + [(np.zeros(7, dtype=np.int64), None)]
        rec6, P6 = test_pattern("alt6_A_B", P7, d, delta, A1, B1, pat6)
        # layer0 full seed + layers 1,6 empty + layers 2..5 A,B,A,B phase 0,d,0,d
        pat_full = [(np.zeros(7, dtype=np.int64), None)] * 7
        L0 = np.concatenate([np.zeros((n, 1), dtype=np.int64), P7], axis=1)
        parts = [L0]
        for t in range(2, 6):
            side = "A" if t % 2 == 0 else "B"
            base = P7[A1] if side == "A" else P7[B1]
            ph = np.zeros(7, dtype=np.int64) if side == "A" else delta
            L = (base + ph[None, :]) % 7
            parts.append(np.concatenate([np.full((len(L), 1), t, dtype=np.int64), L], axis=1))
        Pf = np.concatenate(parts, axis=0)
        okf, infof = wc.is_independent_exact(Pf, 8)
        rec["fullseed_plus_4layers"] = {"M": int(len(Pf)), "independent": bool(okf),
                                        "beats": wc.beats_baseline(len(Pf), 8)}
        print("   alt6 M=", rec6["M"], "indep", rec6["independent"],
              "| fullseed+4 M=", len(Pf), "indep", okf, "beats", rec["fullseed_plus_4layers"]["beats"], flush=True)
        rec["alt6"] = rec6
        allres.append(rec)
        # keep best candidate
        (OUT / "layered_bipartite_results.json").write_text(json.dumps(allres, indent=1))
    print("elapsed", round(time.time() - t0, 1))
