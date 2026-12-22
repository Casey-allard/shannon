#!/usr/bin/env python3
r"""search_util.py -- seeds, archive/state helpers, feasible column-replacement
sampler, mixed proposal generator for the Phase72 n21 deep search.
"""
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in __import__("sys").path:
    import sys
    sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402

MEMBER = HERE.parent
OUT = MEMBER / "outputs"
STATES = OUT / "states"
LOGS = OUT / "logs"
for d in (OUT, STATES, LOGS):
    d.mkdir(parents=True, exist_ok=True)

BASELINE_ROWS = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
K_LINE = [[1, 2, 3]]
K6MIN = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]
K15 = [
    [1, 0, 0, 3, 4, 0, 0, 1, 0, 0, 2, 0, 1, 0, 0],
    [0, 1, 0, 2, 0, 0, 0, 3, 0, 0, 0, 0, 6, 0, 3],
    [0, 0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 5, 0, 3, 0],
    [0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 5, 3, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 5, 0, 3],
]
K9 = [
    [1, 0, 4, 3, 5, 1, 0, 6, 0],
    [0, 1, 2, 0, 0, 4, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 1, 2, 3],
]
K12 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]


def block_diag(mats):
    tr = sum(len(M) for M in mats)
    tc = sum(len(M[0]) for M in mats)
    K = np.zeros((tr, tc), dtype=np.int64)
    r = c = 0
    for M in mats:
        M = np.array(M, dtype=np.int64)
        K[r:r + M.shape[0], c:c + M.shape[1]] = M
        r += M.shape[0]
        c += M.shape[1]
    return K


# Phase72 late witness (current n21 record D7317, rank7, pivots [0,1,2,3,4,8,12],
# R_phi 0.9694505041325705).  Phase73 searches start from these rows.
CURRENT_ROWS = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
]

# Phase72 previous baseline D6207 (kept as a diverse product seed / comparison).
OLD_BASELINE_ROWS = [
    BASELINE_ROWS[0] + [0, 0, 0],
    BASELINE_ROWS[1] + [0, 0, 0],
    BASELINE_ROWS[2] + [0, 0, 0],
    BASELINE_ROWS[3] + [0, 0, 0],
    BASELINE_ROWS[4] + [0, 0, 0],
    BASELINE_ROWS[5] + [0, 0, 0],
    [0] * 18 + [1, 2, 3],
]


def baseline_matrix():
    """Current n21 D7317 baseline rows (Phase73 starting point)."""
    return np.array(CURRENT_ROWS, dtype=np.int64) % 7


def old_baseline_matrix():
    return np.array(OLD_BASELINE_ROWS, dtype=np.int64) % 7


def old_baseline_18_matrix():
    K = np.zeros((7 + 0, 21), dtype=np.int64)
    K = np.zeros((7, 21), dtype=np.int64)
    K[:6, :18] = BASELINE_ROWS
    K[6, 18:] = K_LINE[0]
    return K


def eval_R(R, pivots=None):
    """Full stats evaluation of a canonical rank-7 RREF matrix R (no hitting check)."""
    key = R.astype(np.uint8).tobytes()
    if key in L._cache:
        return L._cache[key]
    D, wt = L.buildD(R)
    st = L.stats_from_D(D, wt)
    if pivots is None:
        pivots = L.rref_mod7(R)[1]
    rec = {"K": R.tolist(), "rank": 7, "pivots": list(pivots), "hit_bad": 0}
    rec.update(st)
    L._cache[key] = rec
    return rec


def archive_key(rec):
    return tuple(tuple(int(x) for x in row) for row in rec["K"])


def add_archive(archive, rec, cap=3, maxlen=80):
    """Insert rec (dict with K + stats); dedup by K; diversity-cap by (D,Rphi)."""
    if rec is None:
        return archive
    kk = archive_key(rec)
    archive = [r for r in archive if archive_key(r) != kk]
    archive.append(L.compact(rec))
    archive.sort(key=lambda r: r["R_phi"])
    counts = {}
    out = []
    for r in archive:
        k = (int(r["D"]), round(float(r["R_phi"]), 8))
        counts[k] = counts.get(k, 0) + 1
        if counts[k] <= cap:
            out.append(r)
        if len(out) >= maxlen:
            break
    return out


def save_state(path, state):
    tmp = str(path) + ".tmp"
    with open(tmp, "w") as f:
        json.dump(state, f, indent=1)
    os.replace(tmp, path)


def read_state(path):
    try:
        with open(path) as f:
            return json.load(f)
    except Exception:
        return None


def merge_peer_states(archive, best, own_role, max_import=12):
    """Read other workers' state files; import best/archive records."""
    imported = 0
    mine = archive_key(best) if best else None
    if not STATES.exists():
        return archive, best, imported
    for p in sorted(STATES.glob("state_*.json")):
        if p.name == f"state_{own_role}.json":
            continue
        st = read_state(p)
        if not st:
            continue
        cands = []
        if st.get("best"):
            cands.append(st["best"])
        arc = st.get("archive") or []
        cands.extend(arc[:max_import])
        for r in cands:
            if not r or "K" not in r:
                continue
            kk = archive_key(r)
            if kk == mine:
                continue
            n_old = len(archive)
            archive = add_archive(archive, r)
            if len(archive) != n_old or any(archive_key(q) == kk for q in archive):
                pass
            imported += 1
            if best is None or r["R_phi"] < best["R_phi"] - 1e-12:
                best = r
    return archive, best, imported


def compact_to_np(rec):
    return np.array(rec["K"], dtype=np.int64) % 7


# ------------------------- feasible column replacement ----------------------
def rank_mod7(M):
    A = np.array(M, dtype=np.int64) % 7
    if A.size == 0:
        return 0
    nr, nc = A.shape
    r = 0
    for c in range(nc):
        p = None
        for i in range(r, nr):
            if A[i, c] % 7:
                p = i
                break
        if p is None:
            continue
        if p != r:
            A[[r, p]] = A[[p, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(nr):
            if i != r and A[i, c] % 7:
                A[i] = (A[i] - int(A[i, c]) * A[r]) % 7
        r += 1
        if r == nr:
            break
    return r


def mat_inv_mod7(M):
    A = np.array(M, dtype=np.int64) % 7
    r, c = A.shape
    assert r == c
    aug = np.hstack([A, np.eye(r, dtype=np.int64)])
    for i in range(r):
        p = None
        for k in range(i, r):
            if aug[k, i] % 7:
                p = k
                break
        assert p is not None, "singular matrix"
        if p != i:
            aug[[i, p]] = aug[[p, i]]
        inv = pow(int(aug[i, i]), 5, 7)
        aug[i] = (aug[i] * inv) % 7
        for k in range(r):
            if k != i and aug[k, i] % 7:
                aug[k] = (aug[k] - int(aug[k, i]) * aug[i]) % 7
    return aug[:, r:].copy() % 7


def feasible_structure(Ej):
    """Precompute the solution structure of the exact single-column feasibility
    set {v in F7^7 : for all a in E[j], a.v in S(a)}, where S(a) is the set of
    t for which (cj(a) + t) mod 7 is still in {3,4}:
        cj(a) == 3 : t in {0, 1}
        cj(a) == 4 : t in {0, 6}  (i.e. {0, -1})
    (Phase73 fix: Phase72 w1 used bval = 3-cj for every row, which gave only
    {0} for cj==3 rows and therefore sampled only a restricted subset of the
    truly feasible replacements.  Validity was never affected -- every sampled
    candidate was re-checked with column_replace_bad -- only coverage was.)

    Returns dict with B (r x 7 basis of the row span of E rows), R (its RREF),
    pb (pivot cols), inv (B[:,pb]^-1), Y (list of valid basis-dot value vectors),
    free (non-pivot cols), r.  #solutions = len(Y) * 7^(7-r).
    """
    A = Ej["A"].astype(np.int64) % 7
    cj = Ej["cj"].astype(np.int64)
    m = len(A)
    sel = []
    B = []
    for idx in range(m):
        if not B:
            if np.any(A[idx]):
                B.append(A[idx].copy())
                sel.append(idx)
        else:
            cand = np.vstack([np.array(B), A[idx][None, :]])
            if rank_mod7(cand) > len(B):
                B.append(A[idx].copy())
                sel.append(idx)
    if not B:
        return {"r": 0, "B": np.zeros((0, 7), dtype=np.int64),
                "R": np.zeros((0, 7), dtype=np.int64), "pb": (),
                "inv": np.zeros((0, 0), dtype=np.int64), "Y": [np.zeros(0, dtype=np.int64)],
                "free": list(range(7)), "sel": []}
    B = np.array(B, dtype=np.int64)
    r = len(B)
    R, pb = L.rref_mod7(B)
    pb = tuple(pb)
    Bp = B[:, list(pb)] % 7
    inv = mat_inv_mod7(Bp)
    # coordinates of every E row in basis B: C[i] = A[i][pb] @ inv
    C = (A[:, list(pb)] @ inv) % 7
    # sanity: C @ B == A
    assert np.array_equal((C @ B) % 7, A), "basis coordinates failed"
    bval = np.where(cj == 3, 1, 6).astype(np.int64)  # allowed nonzero a.v for each row
    Y = []
    for mask in range(1 << r):
        y = np.zeros(r, dtype=np.int64)
        for t in range(r):
            if (mask >> t) & 1:
                y[t] = bval[sel[t]]
        vals = (C @ y) % 7
        ok = np.all((vals == 0) | (vals == bval))
        if ok and not any(np.array_equal(y, yy) for yy in Y):
            Y.append(y)
    free = [k for k in range(7) if k not in pb]
    return {"r": r, "B": B, "R": R, "pb": pb, "inv": inv, "Y": Y,
            "free": free, "sel": sel}


def sample_feasible_column(st, rng, allow_zero=False):
    """Uniform-ish random feasible v for the structure from feasible_structure(Ej)."""
    r = st["r"]
    Y = st["Y"]
    if r == 0:
        return rng.integers(0, 7, size=7, dtype=np.int64)
    y = Y[int(rng.integers(0, len(Y)))].copy()
    free = st["free"]
    R = st["R"]
    pb = st["pb"]
    inv = st["inv"]
    v = np.zeros(7, dtype=np.int64)
    if free:
        v[free] = rng.integers(0, 7, size=len(free), dtype=np.int64)
    z = (inv @ y) % 7
    if free:
        v[list(pb)] = (z - (R[:, free] @ v[free])) % 7
    else:
        v[list(pb)] = z % 7
    return v


def enumerate_feasible_columns(st):
    """Enumerate ALL feasible v (int64 length 7) for a corrected feasible_structure."""
    import itertools
    r = st["r"]
    Y = st["Y"]
    if r == 0:
        out = []
        for tup in itertools.product(range(7), repeat=7):
            out.append(np.array(tup, dtype=np.int64))
        return out
    free = st["free"]
    R = st["R"]
    pb = st["pb"]
    inv = st["inv"]
    out = []
    if free:
        for uf in itertools.product(range(7), repeat=len(free)):
            ufv = np.array(uf, dtype=np.int64)
            rhs_base = (R[:, free] @ ufv) % 7
            for y in Y:
                z = (inv @ ((y - rhs_base) % 7)) % 7
                v = np.zeros(7, dtype=np.int64)
                v[free] = ufv
                v[list(pb)] = z % 7
                out.append(v)
    else:
        for y in Y:
            z = (inv @ y) % 7
            out.append(z % 7)
    return out


# ----------------------------- mixed proposals ------------------------------
def propose_mixed(cur, archive, rng, profile="local"):
    """Return (K_new, safe, name). cur: int64 (7,21) canonical RREF."""
    K = cur.copy()
    nr, nc = 7, 21
    u = rng.random()
    if profile == "local":
        # single .24 double .12 shear .22 swap .07 perm .05 row_sparse .13
        # row_replace .04 crossover .05 col_replace .05 multi .03
        cuts = [("single", .24), ("double", .36), ("shear", .58), ("swap", .65),
                ("perm", .70), ("row_sparse_add", .83), ("row_replace", .87),
                ("crossover", .92), ("col_replace", .97), ("multi", 1.0)]
    else:
        # wide: single .08 double .10 triple .08 multi .12 shear .12 multi_shear .10
        # swap .04 perm .04 row_sparse .10 row_replace .06 crossover .10 col_replace .06
        cuts = [("single", .08), ("double", .18), ("triple", .26), ("multi", .38),
                ("shear", .50), ("multi_shear", .60), ("swap", .64), ("perm", .68),
                ("row_sparse_add", .78), ("row_replace", .84), ("crossover", .94),
                ("col_replace", 1.0)]
    name = "single"
    acc = 0.0
    for nm, c in cuts:
        if u <= c + 1e-15:
            name = nm
            break
    safe = False
    if name == "single":
        i = int(rng.integers(0, nr)); j = int(rng.integers(0, nc))
        K[i, j] = (int(K[i, j]) + int(rng.integers(1, 7))) % 7
    elif name == "double":
        for _ in range(2):
            i = int(rng.integers(0, nr)); j = int(rng.integers(0, nc))
            K[i, j] = (int(K[i, j]) + int(rng.integers(1, 7))) % 7
    elif name == "triple":
        for _ in range(3):
            i = int(rng.integers(0, nr)); j = int(rng.integers(0, nc))
            K[i, j] = (int(K[i, j]) + int(rng.integers(1, 7))) % 7
    elif name == "multi":
        k = int(rng.choice([2, 3, 4, 5, 6, 8], p=[.28, .24, .18, .12, .10, .08]))
        for _ in range(k):
            i = int(rng.integers(0, nr)); j = int(rng.integers(0, nc))
            K[i, j] = (int(K[i, j]) + int(rng.integers(1, 7))) % 7
    elif name == "shear":
        j = int(rng.integers(0, nc)); k = int(rng.integers(0, nc - 1))
        if k >= j:
            k += 1
        a = int(rng.integers(1, 7))
        K[:, j] = (K[:, j] + a * K[:, k]) % 7
    elif name == "multi_shear":
        kk = int(rng.choice([2, 3, 4]))
        for _ in range(kk):
            j = int(rng.integers(0, nc)); k = int(rng.integers(0, nc - 1))
            if k >= j:
                k += 1
            a = int(rng.integers(1, 7))
            K[:, j] = (K[:, j] + a * K[:, k]) % 7
    elif name == "swap":
        j, k = rng.choice(nc, size=2, replace=False)
        K[:, [int(j), int(k)]] = K[:, [int(k), int(j)]]
        safe = True
    elif name == "perm":
        p = rng.permutation(nc)
        K = K[:, p]
        safe = True
    elif name == "row_sparse_add":
        i = int(rng.integers(0, nr))
        kk = int(rng.choice([1, 2, 3, 4, 6], p=[.30, .26, .20, .15, .09]))
        for p in rng.choice(nc, size=kk, replace=False):
            K[i, int(p)] = (int(K[i, int(p)]) + int(rng.integers(1, 7))) % 7
    elif name == "row_replace":
        i = int(rng.integers(0, nr))
        if archive and rng.random() < 0.85:
            P = compact_to_np(archive[int(rng.integers(0, len(archive)))])
            K[i] = P[int(rng.integers(0, nr))] % 7
        else:
            K[i] = rng.integers(0, 7, size=nc, dtype=np.int64)
    elif name == "crossover":
        if archive:
            P = compact_to_np(archive[int(rng.integers(0, len(archive)))])
            if len(archive) > 1 and rng.random() < 0.7:
                Q = compact_to_np(archive[int(rng.integers(0, len(archive)))])
            else:
                Q = cur
            k = int(rng.choice([1, 2, 3, 4]))
            rowsP = rng.choice(nr, size=k, replace=False)
            rowsP = set(int(x) for x in rowsP)
            rowsQ = [x for x in range(nr) if x not in rowsP]
            K = np.vstack([P[sorted(rowsP)], Q[rowsQ]])
            if rng.random() < 0.55:
                for _ in range(int(rng.choice([1, 2]))):
                    i = int(rng.integers(0, nr)); j = int(rng.integers(0, nc))
                    K[i, j] = (int(K[i, j]) + int(rng.integers(1, 7))) % 7
        else:
            i = int(rng.integers(0, nr)); j = int(rng.integers(0, nc))
            K[i, j] = (int(K[i, j]) + int(rng.integers(1, 7))) % 7
    elif name == "col_replace":
        j = int(rng.integers(0, nc))
        if rng.random() < 0.6:
            v = rng.integers(0, 7, size=nr, dtype=np.int64)
            K[:, j] = v
        else:
            # replace with a random existing column / sparse combination
            k = int(rng.integers(0, nc - 1))
            if k >= j:
                k += 1
            K[:, j] = (K[:, j] + int(rng.integers(1, 7)) * K[:, k]) % 7
    else:
        i = int(rng.integers(0, nr)); j = int(rng.integers(0, nc))
        K[i, j] = (int(K[i, j]) + int(rng.integers(1, 7))) % 7
    return K, safe, name


def repair_rref(R, b, rng, maxsteps=4):
    """Greedy/annealed single-entry repair of hitting bad-count b."""
    cur = R.copy()
    cb = int(b)
    for st in range(maxsteps):
        i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
        d = int(rng.integers(1, 7))
        R2 = cur.copy()
        R2[i, j] = (int(R2[i, j]) + d) % 7
        rr = L.rref_mod7(R2)
        if rr is None:
            continue
        nb = L.hitting_bad(rr[0])
        if nb <= cb or rng.random() < 0.05:
            cur = rr[0]
            cb = nb
        if cb == 0:
            return cur
    return None
