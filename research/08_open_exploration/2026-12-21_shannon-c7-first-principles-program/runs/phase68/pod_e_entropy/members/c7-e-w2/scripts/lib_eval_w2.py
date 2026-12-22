#!/usr/bin/env python3
"""Independent exact evaluator for rank-d hitting subspaces K <= F_7^n.

Written from scratch for Phase 66 (member c7-e-w2), using only standard
library + numpy.  Definitions (natural logarithms):
  u = 1/(2 cos(pi/7)), u_1 = u.
  D(K) = {d in {-1,0,1}^n : d K^T = 0 mod 7}, weight u^{wt(d)}.
  Z = sum_{d in D} u^{wt(d)}, q_d = u^{wt(d)}/Z.
  C_i = conditional collision probability of coordinate i given the previous
        signed coordinates (order = coordinate order 0..n-1), averaged over q.
  C_full = sum_d q_d^2.
  E_a = sum_d q_d wt(d), target = E_a log(1/u).
  R2 = sum_i E[-log C_i] - target
  R_phi = sum_i E[phi(C_i)] - target, phi = min entropy of a 7-letter law
          with collision probability C (two-valued extremizer).
  R_J = -sum_i log(E[C_i]) - target
  R_full = -log(C_full) - target
  HminusL = sum_i E[H(Y_i | prefix)] - target.
"""
import itertools
import math
import numpy as np

P = 7
U = 1.0 / (2.0 * math.cos(math.pi / 7.0))
LN1U = math.log(1.0 / U)
LN7 = math.log(7.0)


def phi_exact(C):
    """Two-valued extremizer for min H(p) over 7-letter p with sum p_i^2 = C."""
    C = float(C)
    if C <= 1.0 / 7.0 + 1e-15:
        return LN7
    if C >= 1.0 - 1e-15:
        return 0.0
    best = float("inf")
    for m in range(1, 8):
        if abs(C - 1.0 / m) < 1e-12:
            best = min(best, math.log(m) if m > 1 else 0.0)
        for k in range(1, m):
            l = m - k
            v = m * C - 1.0
            if v < -1e-14:
                continue
            v = max(v, 0.0)
            # b=a+d, k b + l a = 1, k b^2 + l a^2 = C
            d = math.sqrt(v / (k * l))
            a = (1.0 - k * d) / m
            b = a + d
            if a < -1e-12 or b > 1.0 + 1e-12:
                continue
            a = max(a, 0.0)
            b = min(b, 1.0)
            h = 0.0
            if b > 0.0:
                h -= k * b * math.log(b)
            if a > 0.0:
                h -= l * a * math.log(a)
            if h < best:
                best = h
    if best == float("inf"):
        best = -math.log(C) if C > 0 else 0.0
    return best


def rref_mod7(rows):
    """RREF over F_7; returns (rows_tuple, pivots_tuple) or None if rank deficient."""
    M = [[int(x) % 7 for x in row] for row in rows]
    nr = len(M)
    nc = len(M[0]) if nr else 0
    piv = []
    r = 0
    for c in range(nc):
        pr = next((i for i in range(r, nr) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = pow(M[r][c], 5, 7)
        M[r] = [(x * iv) % 7 for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % 7 for j in range(nc)]
        piv.append(c)
        r += 1
        if r == nr:
            break
    if r != nr:
        return None
    return tuple(tuple(row) for row in M), tuple(piv)


def rank_mod7(rows):
    rr = rref_mod7(rows)
    return 0 if rr is None else len(rr[0])


def block_diag(A, B):
    """Block diagonal [A 0; 0 B] (rows of A then rows of B)."""
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out = []
    for row in A:
        out.append(list(row) + [0] * cb)
    for row in B:
        out.append([0] * ca + list(row))
    return out


def hitting_bad_brute(K, chunk=200000):
    """Brute count nonzero a in F_7^d giving aK with no coordinate in {3,4}."""
    Karr = np.array([[int(x) % 7 for x in row] for row in K], dtype=np.int16)
    d, n = Karr.shape
    total = P ** d
    bad = 0
    for start in range(1, total, chunk):
        stop = min(start + chunk, total)
        idx = np.arange(start, stop, dtype=np.int64)
        coeff = np.empty((len(idx), d), dtype=np.int16)
        tmp = idx.copy()
        for j in range(d):
            coeff[:, j] = tmp % 7
            tmp //= 7
        V = (coeff @ Karr) % 7
        bad += int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))
    return bad


def signed_kernel_mitm(K, split=None, return_weights=True):
    """Exact D(K) by signed meet-in-the-middle.

    Returns list of (signed_tuple, weight) where signed entries are -1/0/1.
    """
    Kmod = np.array([[int(x) % 7 for x in row] for row in K], dtype=np.int16)
    d, n = Kmod.shape
    n1 = n // 2 if split is None else int(split)
    n2 = n - n1
    powers = [7 ** (d - 1 - i) for i in range(d)]

    def enumerate_half(cols):
        k = len(cols)
        arr = np.array(list(itertools.product((0, 1, -1), repeat=k)), dtype=np.int8)
        mod = np.where(arr == -1, 6, arr).astype(np.int16)
        Kpart = Kmod[:, cols]
        syn = (mod.astype(np.int32) @ Kpart.T.astype(np.int32)) % 7
        code = np.zeros(len(arr), dtype=np.int64)
        for i in range(d):
            code += syn[:, i].astype(np.int64) * powers[i]
        wt = (arr != 0).sum(axis=1).astype(np.int8)
        return arr, code, wt

    Larr, Lcode, Lwt = enumerate_half(list(range(n1)))
    Rarr, Rcode, Rwt = enumerate_half(list(range(n1, n)))
    # key for right half: (-syn) mod 7, so Lsyn + Rsyn = 0 mod 7
    Rneg = np.zeros(len(Rarr), dtype=np.int64)
    tmp = Rcode.copy()
    for i in range(d - 1, -1, -1):
        dig = tmp % 7
        tmp //= 7
        Rneg += ((-dig) % 7).astype(np.int64) * (7 ** (d - 1 - i))
    buckets = {}
    for j, key in enumerate(Rneg.tolist()):
        buckets.setdefault(int(key), []).append(j)
    out = []
    for i, key in enumerate(Lcode.tolist()):
        js = buckets.get(int(key))
        if js is None:
            continue
        la = Larr[i].tolist()
        lw = int(Lwt[i])
        for j in js:
            ra = Rarr[j].tolist()
            wt = lw + int(Rwt[j])
            out.append((tuple(la + ra), (U ** wt) if return_weights else wt))
    return out


def sequential_stats(D, n=None, phi_func=phi_exact):
    """Exact sequential statistics on D list[(signed_tuple,weight)] in order 0..n-1."""
    if n is None:
        n = len(D[0][0])
    leaves = [(d, float(w)) for d, w in D]
    Z = sum(w for _, w in leaves)
    q = [w / Z for _, w in leaves]
    Ea = sum(qi * sum(1 for x in d if x != 0) for qi, (d, w) in zip(q, leaves))
    target = Ea * LN1U
    Cfull = sum(qi * qi for qi in q)
    EC = [0.0] * n
    Elog = [0.0] * n
    Ephi = [0.0] * n
    EH = [0.0] * n

    def rec(idxs, depth, den, prob):
        if depth >= n:
            return
        groups = {}
        gweights = {}
        for j in idxs:
            key = leaves[j][0][depth]
            w = leaves[j][1]
            groups.setdefault(key, []).append(j)
            gweights[key] = gweights.get(key, 0.0) + w
        C = 0.0
        H = 0.0
        for key, w in gweights.items():
            p = w / den
            C += p * p
            if p > 0.0:
                H -= p * math.log(p)
        EC[depth] += prob * C
        Elog[depth] += prob * (-math.log(C))
        Ephi[depth] += prob * phi_func(C)
        EH[depth] += prob * H
        if depth < n - 1:
            for key, ids in groups.items():
                w = gweights[key]
                rec(ids, depth + 1, w, prob * (w / den))

    rec(list(range(len(leaves))), 0, Z, 1.0)
    return {
        "D_size": len(leaves),
        "Z": Z,
        "E_a": Ea,
        "target": target,
        "C_full": Cfull,
        "EC": EC,
        "Elog": Elog,
        "Ephi": Ephi,
        "EH": EH,
        "R2": sum(Elog) - target,
        "R_phi": sum(Ephi) - target,
        "R_J": -sum(math.log(x) for x in EC) - target,
        "R_full": -math.log(Cfull) - target,
        "HminusL": sum(EH) - target,
    }


def product_D(D1, D2, return_weights=True):
    """Signed-kernel product D1 x D2 with additive weights."""
    out = []
    for d1, w1 in D1:
        for d2, w2 in D2:
            out.append((tuple(d1) + tuple(d2), (w1 * w2) if return_weights else (w1 + w2)))
    return out


def additive_metrics(parts):
    """Exact block-diagonal additive metrics from factor sequential_stats dicts.

    The factors are concatenated in list order.  Every stage-level quantity is
    a concatenation of the factor level arrays; targets and H-L add; C_full
    multiplies.  This is exactly the full product leaf trie's value in the
    block-contiguous coordinate order.
    """
    n = sum(len(p["EC"]) for p in parts)
    EC = [x for p in parts for x in p["EC"]]
    Elog = [x for p in parts for x in p["Elog"]]
    Ephi = [x for p in parts for x in p["Ephi"]]
    EH = [x for p in parts for x in p["EH"]]
    Ea = sum(p["E_a"] for p in parts)
    target = sum(p["target"] for p in parts)
    Cf = 1.0
    Z = 1.0
    Dsize = 1
    for p in parts:
        Cf *= p["C_full"]
        Z *= p["Z"]
        Dsize *= p["D_size"]
    return {
        "n": n,
        "D_size": Dsize,
        "Z": Z,
        "E_a": Ea,
        "target": target,
        "C_full": Cf,
        "EC": EC,
        "Elog": Elog,
        "Ephi": Ephi,
        "EH": EH,
        "R2": sum(Elog) - target,
        "R_phi": sum(Ephi) - target,
        "R_J": -sum(math.log(x) for x in EC) - target,
        "R_full": -math.log(Cf) - target,
        "HminusL": sum(EH) - target,
    }


# ---- verified factor rows (Phase 41/61/63/65 records; transcribed in briefs) ----
LINE123 = [[1, 2, 3]]
K6MIN = [[1, 0, 3, 4, 6, 2], [0, 1, 0, 3, 2, 0]]       # RREF; rank2, D11
N9C1 = [[1, 0, 4, 3, 5, 1, 0, 6, 0],
        [0, 1, 2, 0, 0, 4, 0, 5, 3],
        [0, 0, 0, 0, 0, 0, 1, 2, 3]]                  # rank3, D41
D153 = [[1, 0, 0, 0, 2, 2, 0, 0, 0, 3, 0, 0],
        [0, 1, 0, 0, 0, 0, 2, 5, 4, 0, 0, 4],
        [0, 0, 1, 0, 0, 0, 4, 0, 5, 0, 0, 0],
        [0, 0, 0, 1, 0, 4, 6, 5, 6, 0, 2, 0]]          # rank4, D153

# Phase 65 Pod S w1 new n15 record (saved 03_validate_best_n15.json)
N15NEW = [[1, 0, 0, 3, 0, 0, 3, 6, 0, 1, 0, 4, 0, 2, 5],
          [0, 1, 0, 0, 0, 0, 0, 3, 0, 0, 0, 2, 0, 1, 0],
          [0, 0, 1, 0, 0, 0, 6, 2, 2, 5, 0, 6, 0, 3, 0],
          [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 5, 2, 3, 0, 0],
          [0, 0, 0, 0, 0, 1, 2, 0, 0, 3, 0, 0, 0, 0, 0]]
