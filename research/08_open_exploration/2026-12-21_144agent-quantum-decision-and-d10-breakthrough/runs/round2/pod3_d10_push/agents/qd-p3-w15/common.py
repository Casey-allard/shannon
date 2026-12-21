#!/usr/bin/env python3
"""Round-2 shared helpers for agent qd-p3-w15 (Pod 3 d=10 push).

Only writes inside the round-2 agent directory.  All exact arithmetic is
integer / numpy int64 / scipy sparse matching; no floating point is used for
any record claim.
"""
from pathlib import Path
import hashlib
import json
import itertools
import time

import numpy as np
from scipy.sparse import csr_matrix, coo_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
ROOT = HERE.parents[7]
R1 = CAMPAIGN / "runs" / "round1" / "pod3_lower_bound" / "agents"
SEEDS = CAMPAIGN / "seeds"
PRIOR = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"

BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16
D10_THRESHOLD = 135093


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_points(points):
    h = hashlib.sha256()
    for p in points:
        h.update((",".join(str(int(x)) for x in p) + "\n").encode())
    return h.hexdigest()


def canonical_hash(points):
    return sha256_points([tuple(int(x) for x in p) for p in sorted(points)])


def beats_baseline(M, d):
    return bool(M * (BASELINE_DEN ** d) > (BASELINE_NUM ** d))


def baseline_gap(M, d):
    return M * (BASELINE_DEN ** d) - (BASELINE_NUM ** d)


def read_points_json(path, key="points"):
    with open(path) as f:
        obj = json.load(f)
    pts = [tuple(int(x) for x in p) for p in obj[key]]
    return obj, pts


def read_seed_txt(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def check_independent_fast(points, d, batch=128, k_override=None):
    """Exact bucketed independence check; returns (ok, detail)."""
    M = len(points)
    if M <= 1:
        return True, {"M": M}
    t0 = time.time()
    arr = np.array(points, dtype=np.int64)
    if len(set(map(tuple, points))) != M:
        return False, {"duplicate": True}
    k = k_override
    if k is None:
        max_k = min(d, 6)
        best = None
        for kk in range(1, max_k + 1):
            score = (3 ** kk) * (np.log2(max(M, 2)) + 1) + M * ((3.0 / 7.0) ** kk) * (d - kk + 1)
            if best is None or score < best[1]:
                best = (kk, score)
        k = best[0]
    pow7 = 7 ** np.arange(k, dtype=np.int64)
    keys = (arr[:, :k] * pow7[None, :]).sum(axis=1)
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    offs = np.asarray(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
    R = offs.shape[0]
    for start in range(0, M, batch):
        stop = min(start + batch, M)
        Q = arr[start:stop, :k]
        nk = (((Q[:, None, :] + offs[None, :, :]) % 7) * pow7[None, None, :]).sum(axis=2).ravel()
        left = np.searchsorted(sorted_keys, nk, side="left")
        right = np.searchsorted(sorted_keys, nk, side="right")
        counts = right - left
        sel = np.flatnonzero(counts > 0)
        if sel.size == 0:
            continue
        cnt = counts[sel]
        rows_local = sel // R
        pair_row = np.repeat(np.arange(start, stop, dtype=np.int64)[rows_local], cnt)
        starts = left[sel]
        cum = np.cumsum(cnt)
        prior = cum - cnt
        within = np.arange(int(cnt.sum()), dtype=np.int64) - np.repeat(prior, cnt)
        cand_pos = np.repeat(starts, cnt) + within
        cand_idx = order[cand_pos]
        if k < d:
            qrem = arr[pair_row, k:]
            crem = arr[cand_idx, k:]
            ad = np.abs(qrem - crem)
            conflict = ((ad <= 1) | (ad == 6)).all(axis=1)
        else:
            conflict = np.ones(pair_row.size, dtype=bool)
        conflict &= pair_row != cand_idx
        if bool(conflict.any()):
            pos = int(np.flatnonzero(conflict)[0])
            return False, {"pair": [int(pair_row[pos]), int(cand_idx[pos])]}
    return True, {"M": M, "d": d, "k_bucket": int(k), "seconds": round(time.time() - t0, 2)}


def conflict_edges(A, B, d=10, k_prefix=5, batch=128, return_parts=False):
    """Exact list of conflict pairs (i,j): A[i] confusable with B[j].

    Uses exact base-7 prefix bucketing on the first k_prefix coordinates and
    direct int64 cyclic coordinate test on the remaining d-k_prefix.
    Returns (rows int32, cols int32).
    """
    A = np.asarray(A, dtype=np.int64)
    B = np.asarray(B, dtype=np.int64)
    nA, nB = len(A), len(B)
    k = k_prefix
    pow7 = 7 ** np.arange(k, dtype=np.int64)
    keysB = (B[:, :k] * pow7[None, :]).sum(axis=1)
    order = np.argsort(keysB, kind="stable")
    sorted_keys = keysB[order]
    offs = np.asarray(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
    R = offs.shape[0]
    out_r = []
    out_c = []
    t0 = time.time()
    for start in range(0, nA, batch):
        stop = min(start + batch, nA)
        Q = A[start:stop, :k]
        nk = (((Q[:, None, :] + offs[None, :, :]) % 7) * pow7[None, None, :]).sum(axis=2).ravel()
        left = np.searchsorted(sorted_keys, nk, side="left")
        right = np.searchsorted(sorted_keys, nk, side="right")
        counts = right - left
        sel = np.flatnonzero(counts > 0)
        if sel.size == 0:
            continue
        cnt = counts[sel]
        rows_local = sel // R
        pair_row = np.repeat(np.arange(start, stop, dtype=np.int64)[rows_local], cnt)
        starts = left[sel]
        cum = np.cumsum(cnt)
        prior = cum - cnt
        within = np.arange(int(cnt.sum()), dtype=np.int64) - np.repeat(prior, cnt)
        cand_pos = np.repeat(starts, cnt) + within
        cand_idx = order[cand_pos]
        if k < d:
            ad = np.abs(A[pair_row, k:] - B[cand_idx, k:])
            conflict = ((ad <= 1) | (ad == 6)).all(axis=1)
        else:
            conflict = np.ones(pair_row.size, dtype=bool)
        if bool(conflict.any()):
            out_r.append(pair_row[conflict].astype(np.int32))
            out_c.append(cand_idx[conflict].astype(np.int32))
    if out_r:
        rows = np.concatenate(out_r)
        cols = np.concatenate(out_c)
    else:
        rows = np.array([], dtype=np.int32)
        cols = np.array([], dtype=np.int32)
    return rows, cols, {"nA": nA, "nB": nB, "edges": int(rows.size), "seconds": round(time.time() - t0, 2)}


def union_alpha(A, B, d=10, verbose=False):
    """Exact maximum independent set of A union B, where A and B are each
    independent d-dimensional codes.  Duplicate points are isolated in the
    conflict graph (belong to both codes), all other edges are bipartite
    between A-only and B-only vertices.  Returns exact alpha and details.
    """
    A = [tuple(p) for p in A]
    B = [tuple(p) for p in B]
    setA = set(A)
    setB = set(B)
    common = setA & setB
    A1 = sorted(setA - common)
    B1 = sorted(setB - common)
    t0 = time.time()
    rows, cols, det = conflict_edges(A1, B1, d=d)
    nL, nR = len(A1), len(B1)
    if rows.size:
        g = csr_matrix((np.ones(rows.size, dtype=np.int8), (rows, cols)), shape=(nL, nR))
        match = maximum_bipartite_matching(g, perm_type="column")
        nu = int((match >= 0).sum())
    else:
        nu = 0
    alpha = len(common) + nL + nR - nu
    res = {"M_A": len(A), "M_B": len(B), "common": len(common),
           "A_only": nL, "B_only": nR, "conflict_edges": int(rows.size),
           "max_matching": nu, "alpha_union": int(alpha),
           "defect": int(min(nL, nR) - nu), "seconds": round(time.time() - t0, 2)}
    if verbose:
        print(res)
    return res, (rows, cols, A1, B1, common)
