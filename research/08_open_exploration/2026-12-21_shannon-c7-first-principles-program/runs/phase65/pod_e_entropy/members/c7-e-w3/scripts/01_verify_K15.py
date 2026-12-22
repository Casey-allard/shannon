#!/usr/bin/env python3
"""Phase-65 c7-e-w3: independent exact combinatorial verification of
K15_0 = D153 (padded with 3 zeros) (+) line L=(1,2,3).

Checks (all from scratch, no shared code with w1/w2/w5):
  * GF(7) rank / RREF of the 5x15 generator K15_0
  * hitting: enumerate all 7^5-1 = 16806 nonzero codewords; bad = words with
    no coordinate in {3,4}; plus equivalent projective-line class coverage
  * minimum distance and full weight distribution of the [15,5] code
  * dual K^perp: explicit nullspace basis (dim 10)
  * D = K^perp cap {0,+-1}^15 by THREE independent methods:
      (a) meet-in-the-middle on split 7+8
      (b) exact dynamic programming over the 7^5 syndromes (counts + weights)
      (c) full brute-force scan of all 3^15 = 14,348,907 box offsets
  * weight histogram of D
Outputs: outputs/01_verify_K15.json, outputs/01_run.log
"""
import itertools, json, math, sys, time
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

P = 7
D153 = [
    [1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
    [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
    [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
    [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0],
]
L3 = [1, 2, 3]
K15_0 = [r + [0, 0, 0] for r in D153] + [[0] * 12 + L3]
N = 15
RANK = 5

LOG = []


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def inv7(x):
    x %= P
    assert x != 0
    return pow(x, 5, P)  # x^6 = 1 mod 7


def rref_gf7(rows, ncols):
    """Return (RREF rows, pivot column list). Pure Python, GF(7)."""
    A = [[int(v) % P for v in r] for r in rows]
    A = [r for r in A if any(r)]
    piv = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(A)) if A[i][c] % P), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        iv = inv7(A[r][c])
        A[r] = [(v * iv) % P for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % P:
                f = A[i][c] % P
                A[i] = [(A[i][j] - f * A[r][j]) % P for j in range(ncols)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def rank_gf7(rows, ncols):
    return len(rref_gf7(rows, ncols)[1])


def all_codewords(K):
    """All 7^5 coefficient vectors in base-7 order (row 0 = most significant)."""
    K = np.array(K, dtype=np.int64) % P
    n = 7 ** len(K)
    idx = np.arange(n, dtype=np.int64)
    coeff = np.zeros((n, len(K)), dtype=np.int64)
    z = idx.copy()
    for j in range(len(K) - 1, -1, -1):
        coeff[:, j] = z % P
        z //= P
    V = (coeff @ K) % P
    return coeff, V


def nullspace_gf7(K, ncols):
    """Basis of {x in F7^ncols : K x = 0}, from RREF of K."""
    R, piv = rref_gf7(K, ncols)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        x = [0] * ncols
        x[f] = 1
        for i, pc in enumerate(piv):
            x[pc] = (-R[i][f]) % P
        basis.append(x)
    return basis, R, piv, free


def mitm_D(K):
    """D via meet-in-the-middle on split 7+8; exact."""
    K = np.array(K, dtype=np.int64) % P
    d = K.shape[0]
    n1 = K.shape[1] // 2
    n2 = K.shape[1] - n1
    left = np.array(list(itertools.product((0, 1, -1), repeat=n1)), dtype=np.int64)
    right = np.array(list(itertools.product((0, 1, -1), repeat=n2)), dtype=np.int64)
    Lm = np.where(left == -1, 6, left) % P
    Rm = np.where(right == -1, 6, right) % P
    Ls = (Lm @ K[:, :n1].T) % P
    Rs = (Rm @ K[:, n1:].T) % P
    pw = [P ** (d - 1 - i) for i in range(d)]
    Lkey = np.zeros(len(Ls), dtype=np.int64)
    Rkey = np.zeros(len(Rs), dtype=np.int64)
    for i in range(d):
        Lkey += Ls[:, i] * pw[i]
        Rkey += Rs[:, i] * pw[i]
    need = (-Rs) % P
    Nkey = np.zeros(len(Rs), dtype=np.int64)
    for i in range(d):
        Nkey += need[:, i] * pw[i]
    buckets = {}
    for j, key in enumerate(Rkey.tolist()):
        buckets.setdefault(key, []).append(j)
    # left needs right key = -Ls key. Compute key of (-Ls) mod7
    Lneg = (-Ls) % P
    Lnegkey = np.zeros(len(Ls), dtype=np.int64)
    for i in range(d):
        Lnegkey += Lneg[:, i] * pw[i]
    rows = []
    for i, key in enumerate(Lnegkey.tolist()):
        for j in buckets.get(key, []):
            rows.append(np.concatenate([left[i], right[j]]))
    rows = np.array(rows, dtype=np.int64)
    return rows, (len(left), len(right))


def dp_D(K):
    """Exact DP over syndromes in F7^d (digitwise mod 7):
    dp[s, w] = # box offsets with syndrome s and weight w."""
    K = np.array(K, dtype=np.int64) % P
    d, n = K.shape
    S = P ** d
    dp = np.zeros((S, n + 1), dtype=np.int64)
    dp[0, 0] = 1
    pw = np.array([P ** (d - 1 - i) for i in range(d)], dtype=np.int64)
    # decode every syndrome index into its base-7 digit vector
    allidx = np.arange(S, dtype=np.int64)
    digits = np.zeros((S, d), dtype=np.int64)
    z = allidx.copy()
    for i in range(d - 1, -1, -1):
        digits[:, i] = z % P
        z //= P
    for c in range(n):
        col = K[:, c]
        plus_dig = (digits + col) % P
        minus_dig = (digits - col) % P
        idxp = plus_dig @ pw
        idxm = minus_dig @ pw
        nd = dp.copy()  # digit 0
        for w in range(n):
            colw = dp[:, w]
            if not np.any(colw):
                continue
            np.add.at(nd[:, w + 1], idxp, colw)
            np.add.at(nd[:, w + 1], idxm, colw)
        dp = nd
    return dp[0, :].copy()


def brute_D(K, chunk=400000):
    """Full brute force over all 3^15 offsets, chunked numpy scan."""
    K = np.array(K, dtype=np.int64) % P
    N = 3 ** N_  # noqa: F821  (N_ set in main)
    found = []
    cnt = 0
    t0 = time.time()
    for start in range(0, N, chunk):
        end = min(N, start + chunk)
        idx = np.arange(start, end, dtype=np.int64)
        dig = np.zeros((len(idx), N_), dtype=np.int8)
        z = idx.copy()
        for j in range(N_ - 1, -1, -1):
            dig[:, j] = (z % 3).astype(np.int8)
            z //= 3
        vals = np.where(dig == 2, 6, dig).astype(np.int64)
        syn = (vals @ K.T) % P
        mask = np.all(syn == 0, axis=1)
        if np.any(mask):
            vv = vals[mask]
            vv = np.where(vv == 6, -1, vv)
            found.append(vv.astype(np.int8))
            cnt += int(mask.sum())
        if start and start % (chunk * 8) == 0:
            log("  brute chunk", start, "/", N, "found", cnt, "t", round(time.time() - t0, 1))
    arr = np.vstack(found) if found else np.zeros((0, N_), dtype=np.int8)
    return arr, cnt, round(time.time() - t0, 2)


def main():
    t0 = time.time()
    out = {"member": "c7-e-w3", "phase": 65, "task": "independent exact verification of K15_0 = D153 padded (+) line L=(1,2,3)"}

    # ---- 0. input rows / structure
    K = K15_0
    out["K15_0"] = K
    out["decomposition"] = {"D153_rows": D153, "line_row": [0] * 12 + L3, "line_block": L3}
    R, piv = rref_gf7(K, N)
    rank = len(piv)
    out["rref"] = R
    out["pivots"] = piv
    out["is_rref"] = (R == [[v % P for v in r] for r in K])
    out["rank"] = rank
    log("rank", rank, "pivots", piv, "input_is_RREF", out["is_rref"])
    assert rank == 5 and out["is_rref"] and piv == [0, 1, 2, 3, 12]

    # ---- 1. hitting: all 16806 nonzero codewords
    t1 = time.time()
    coeff, V = all_codewords(K)
    nz = np.any(coeff != 0, axis=1)
    assert int(nz.sum()) == P ** 5 - 1 == 16806
    Vnz = V[nz]
    hitmask = (Vnz == 3) | (Vnz == 4)
    badmask = ~np.any(hitmask, axis=1)
    bad = int(badmask.sum())
    nhit = hitmask.sum(axis=1)
    out["hitting"] = {
        "nonzero_words_checked": int(len(Vnz)),
        "total_including_zero": int(len(V)),
        "bad": bad,
        "hitting_all": bool(bad == 0),
        "hits_per_word_min": int(nhit.min()),
        "hits_per_word_max": int(nhit.max()),
        "hits_per_word_mean": float(nhit.mean()),
        "hitting_wall": round(time.time() - t1, 3),
    }
    log("hitting: words", int(len(Vnz)), "bad", bad, "mean hits", round(float(nhit.mean()), 4))

    # ---- 2. weight distribution / minimum distance of K
    wt = np.sum(Vnz != 0, axis=1)
    wdist = {int(w): int(c) for w, c in sorted(Counter(wt.tolist()).items())}
    out["code_weight_distribution"] = wdist
    out["min_distance"] = int(wt.min())
    log("min distance", int(wt.min()), "weight distribution", wdist)

    # ---- 3. projective-line reformulation: every projective codeword must
    # contain values from all three pairs {+-1},{+-2},{+-3}.
    # canonical reps: first nonzero coefficient = 1 -> (7^5-1)/6 = 2801 lines.
    t1 = time.time()
    reps = []
    for c in coeff[nz].tolist():
        if next(v for v in c if v != 0) == 1:
            reps.append(c)
    assert len(reps) == 2801
    Cm = np.array(reps, dtype=np.int64)
    W = (Cm @ np.array(K, dtype=np.int64)) % P
    def cls(v):
        # 0 -> -1 (no class), +-1 -> 0, +-2 -> 1, +-3 -> 2
        if v == 0:
            return -1
        if v in (1, 6):
            return 0
        if v in (2, 5):
            return 1
        return 2
    clsarr = np.full(W.shape, -1, dtype=np.int64)
    for u in range(P):
        clsarr[W == u] = cls(u)
    present = np.zeros((len(Cm), 3), dtype=bool)
    for k in range(3):
        present[:, k] = np.any(clsarr == k, axis=1)
    line_ok = np.all(present, axis=1)
    out["projective_lines"] = {
        "count": int(len(Cm)),
        "lines_missing_a_class": int((~line_ok).sum()),
        "equivalent_to_hitting": bool(int((~line_ok).sum()) == bad),
        "class_pair_map": "value +-1 -> covers scalar-multiple class {+-3}; +-2 -> {+-2}; +-3 -> {+-1}; all 3 present <=> all 6 nonzero scalars hit",
        "wall": round(time.time() - t1, 3),
    }
    # direct verification of the scalar-multiple equivalence on all 2801 lines
    # (for each projective line, all 6 scalar multiples hit <=> all 3 classes present)
    ok_equiv = True
    for li in range(len(Cm)):
        c0 = Cm[li]
        hits_scalars = []
        for a in range(1, P):
            w = (a * c0) @ np.array(K, dtype=np.int64) % P
            hits_scalars.append(bool(np.any((w == 3) | (w == 4))))
        hits6 = all(hits_scalars)
        # also: scalar a hits iff its class present, class of a determined
        if hits6 != bool(line_ok[li]):
            ok_equiv = False
            break
    out["projective_lines"]["scalar_multiple_equivalence_verified_all_2801"] = bool(ok_equiv)
    log("projective lines", len(Cm), "lines missing a class", int((~line_ok).sum()), "equiv", ok_equiv)

    # ---- 4. dual K^perp basis
    basis, R2_, piv2, free = nullspace_gf7(K, N)
    B = np.array(basis, dtype=np.int64)
    assert len(basis) == 10 and B.shape == (10, 15)
    assert np.all((B @ np.array(K, dtype=np.int64).T) % P == 0)
    assert rank_gf7(basis, N) == 10
    out["dual"] = {"dim": len(basis), "basis": basis, "K_basis_dot_rows_all_zero": True,
                   "basis_rank": rank_gf7(basis, N)}

    # ---- 5. D by three methods
    # (a) MITM
    t1 = time.time()
    Dm, halves = mitm_D(K)
    assert np.all((Dm @ np.array(K, dtype=np.int64).T) % P == 0)
    assert np.all((np.abs(Dm) <= 1))
    set_m = set(map(tuple, Dm.tolist()))
    assert len(set_m) == len(Dm)
    out["D_mitm"] = {"size": int(len(Dm)), "halves": halves, "wall": round(time.time() - t1, 2)}
    log("MITM D size", len(Dm), "wall", out["D_mitm"]["wall"])

    # (b) DP
    t1 = time.time()
    dpw = dp_D(K)
    out["D_dp"] = {"size": int(dpw.sum()), "weight_histogram": {int(w): int(c) for w, c in enumerate(dpw.tolist()) if c},
                   "wall": round(time.time() - t1, 2)}
    log("DP D size", out["D_dp"]["size"], "weight hist", out["D_dp"]["weight_histogram"], "wall", out["D_dp"]["wall"])
    assert out["D_dp"]["size"] == len(Dm) == 459

    # weight histogram from enumerated D
    wtD = np.sum(Dm != 0, axis=1)
    wh_m = {int(w): int(c) for w, c in sorted(Counter(wtD.tolist()).items())}
    assert wh_m == out["D_dp"]["weight_histogram"]

    # (c) full brute force
    global N_
    N_ = 15
    t1 = time.time()
    Db, cntb, wallb = brute_D(K)
    set_b = set(map(tuple, Db.tolist()))
    assert cntb == len(Db)
    assert set_b == set_m
    out["D_brute_3pow15"] = {"size": int(cntb), "equals_mitm_set": True,
                             "N_scanned": 3 ** 15, "wall": wallb}
    log("brute 3^15 D count", cntb, "equals MITM", set_b == set_m, "wall", wallb)

    out["D"] = {
        "size": int(len(Dm)),
        "weight_histogram": wh_m,
        "weight_histogram_matches_dp": True,
        "expected_from_product": "D153 (153) x D3 (3: 0, v=(1,1,-1), -v) = 459",
        "D3_solutions": [d.tolist() for d in Dm if not np.any(d[:12] != 0)],
        "set_sha256_like_summary": {"sum_entries": int(Dm.sum()), "negation_closed": bool(set_b == set(map(tuple, (-Dm).tolist())))},
    }
    # D = D153 x D3 product check: first 12 coords of D in D153; restrictions
    D12_proj = set(map(tuple, Dm[:, :12].tolist()))
    out["D"]["D12_projection_size"] = len(D12_proj)
    out["D"]["D_equals_D12_x_D3"] = bool(len(Dm) == len(D12_proj) * 3 and all(
        tuple(np.concatenate([np.array(x), np.array(y)])) in set_m for x in D12_proj
        for y in [(0, 0, 0), (1, 1, -1), (-1, -1, 1)]))
    out["D"]["D12_projection_equals_D153_of_K12"] = None
    # compute D153 independently from the 4x12 block
    D12_mitm, _ = mitm_D(D153)
    D12set = set(map(tuple, D12_mitm.tolist()))
    out["D"]["D12_from_block_size"] = int(len(D12set))
    out["D"]["D12_projection_equals_D153_of_K12"] = bool(D12_proj == D12set)
    log("D product check: |D12 proj|", len(D12_proj), "=D153?", D12_proj == D12set,
        "D=D12xD3?", out["D"]["D_equals_D12_x_D3"])

    out["assertions"] = {
        "rank_eq_5": rank == 5,
        "hitting_bad_0_of_16806": bad == 0,
        "D_size_459_all_three_methods": bool(len(Dm) == int(dpw.sum()) == cntb == 459),
        "D_sets_mitm_eq_brute": bool(set_b == set_m),
        "D_weight_hist_eq_dp": bool(wh_m == out["D_dp"]["weight_histogram"]),
        "D_product_structure": bool(out["D"]["D_equals_D12_x_D3"] and out["D"]["D12_projection_equals_D153_of_K12"]),
    }
    out["wall"] = round(time.time() - t0, 2)
    with open(OUT / "01_verify_K15.json", "w") as f:
        json.dump(out, f, indent=1)
    with open(OUT / "01_run.log", "w") as f:
        f.write("\n".join(LOG) + "\n")
    log("wrote", OUT / "01_verify_K15.json", "wall", out["wall"])


N_ = 15

if __name__ == "__main__":
    main()
