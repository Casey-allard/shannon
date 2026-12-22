#!/usr/bin/env python3
r"""tensor_lib.py -- exact tensor/product evaluator reused from Phase66 w1.

Provenance: routines are adapted verbatim (same formulas, same float
summation order) from
  runs/phase66/pod_e_entropy/members/c7-e-w1/scripts/01_phase66_w1_tensor.py
and the block-diagonal / full-product-D construction from
  runs/phase66/pod_s_spectral/w1_n18_product/scripts/01_n18_products.py
(c7-e-w1 Phase66 tensor script plus p66 pod_s w1 product script).

All arithmetic is float64; both an independent scalar-prefix-trie
(trie_stats_ref) and a numpy-grouped prefix-trie (trie_stats_np) are kept so
that every reported R_phi/R2/R_J/R_full can be cross-checked.
"""
from __future__ import annotations
import functools
import math
import numpy as np

u1 = 1 / (2 * math.cos(math.pi / 7))
ln1u = math.log(1 / u1)
theta = 7 / (1 + 2 * u1)


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and (math.isnan(o) or math.isinf(o)):
        return str(o)
    return o


# ----------------------------- phi (support m = 2..7) ------------------------
@functools.lru_cache(maxsize=None)
def phi(C):
    C = float(C)
    if C >= 1:
        return 0.0
    if C <= 1 / 7:
        return math.log(7)
    best = 1e9
    for m in range(2, 8):
        V = C - 1 / m
        if V < -1e-14:
            continue
        V = max(0.0, V)
        for k in range(1, m):
            db = math.sqrt(V * (m - k) / (k * m))
            da = math.sqrt(V * k / ((m - k) * m))
            b = 1 / m + db
            a = 1 / m - da
            if a < -1e-12:
                continue
            a = max(0.0, a)
            ent = -k * b * math.log(b) - (m - k) * (a * math.log(a) if a > 0 else 0.0)
            if ent < best:
                best = ent
    return best


def phi_vec(C):
    """Vectorized phi, identical piecewise formula to scalar phi."""
    C = np.asarray(C, dtype=float)
    lo = 1.0 / 7.0
    best = np.full(C.shape, np.inf)
    hi_mask = C >= 1.0
    lo_mask = C <= lo
    mid = ~(hi_mask | lo_mask)
    best[hi_mask] = 0.0
    best[lo_mask] = math.log(7)
    for m in range(2, 8):
        for k in range(1, m):
            V = C - 1.0 / m
            ok = mid & (V >= -1e-14)
            Vp = np.maximum(V, 0.0)
            db = np.sqrt(Vp * (m - k) / (k * m))
            da = np.sqrt(Vp * k / ((m - k) * m))
            b = 1.0 / m + db
            a = 1.0 / m - da
            ok &= a >= -1e-12
            a2 = np.maximum(a, 0.0)
            safe_a = np.where(a2 > 0, a2, 1.0)
            ent = -k * b * np.log(b) - (m - k) * np.where(a2 > 0, a2 * np.log(safe_a), 0.0)
            best = np.where(ok, np.minimum(best, ent), best)
    return best


# ----------------------------- scalar prefix trie ----------------------------
def trie_stats_ref(D, wt, n):
    D = np.asarray(D)
    W = u1 ** np.asarray(wt, float)
    Z = float(W.sum())
    p = W / Z
    mu = float(np.dot(p, wt))
    target = mu * ln1u
    lev = [dict() for _ in range(n + 1)]
    for d, pr in zip(D, p):
        for L in range(n + 1):
            key = tuple(int(x) for x in d[:L])
            lev[L][key] = lev[L].get(key, 0.0) + float(pr)
    EC = [0.0] * n
    EL = [0.0] * n
    EP = [0.0] * n
    for i in range(n):
        child = {}
        for ch, cm in lev[i + 1].items():
            child.setdefault(ch[:i], []).append(cm)
        for par, m in lev[i].items():
            if m <= 0:
                continue
            C = sum((cm / m) ** 2 for cm in child.get(par, []))
            EC[i] += m * C
            EL[i] += m * (-math.log(C))
            EP[i] += m * phi(C)
    cf = float(np.dot(p, p))
    return {
        "D_size": int(len(D)), "Z": Z, "Ea": mu, "target": target, "C_full": cf,
        "R2": float(sum(EL) - target), "R_phi": float(sum(EP) - target),
        "R_J": float(sum(-math.log(x) for x in EC) - target),
        "R_full": float(-math.log(cf) - target),
        "EC": [float(x) for x in EC], "EL": [float(x) for x in EL], "EP": [float(x) for x in EP],
    }


# ----------------------------- numpy prefix trie -----------------------------
def trie_stats_np(D, wt, n):
    """Exact same trie as trie_stats_ref, grouping prefix codes with numpy."""
    D = np.asarray(D, dtype=np.int8)
    W = u1 ** np.asarray(wt, float)
    Z = float(W.sum())
    p = (W / Z).astype(np.float64)
    mu = float(np.dot(p, wt))
    target = mu * ln1u
    EC = np.zeros(n)
    EL = np.zeros(n)
    EP = np.zeros(n)
    code = np.zeros(len(D), dtype=np.int64)
    uniq_prev = np.zeros(1, dtype=np.int64)
    mass_prev = np.ones(1, dtype=np.float64)
    for L in range(1, n + 1):
        code = code * 3 + (D[:, L - 1].astype(np.int64) + 1)
        uniq, inv = np.unique(code, return_inverse=True)
        mass = np.bincount(inv, weights=p, minlength=len(uniq)).astype(np.float64)
        parent_codes = uniq // 3
        idx = np.searchsorted(uniq_prev, parent_codes)
        assert np.all(uniq_prev[idx] == parent_codes)
        ratio_sq = (mass / mass_prev[idx]) ** 2
        C_par = np.bincount(idx, weights=ratio_sq, minlength=len(uniq_prev)).astype(np.float64)
        m = mass_prev
        EC[L - 1] = float(np.sum(m * C_par))
        EL[L - 1] = float(np.sum(m * (-np.log(C_par))))
        EP[L - 1] = float(np.sum(m * phi_vec(C_par)))
        code = uniq[inv]  # canonical
        uniq_prev = uniq
        mass_prev = mass
    cf = float(np.dot(p, p))
    return {
        "D_size": int(len(D)), "Z": Z, "Ea": mu, "target": target, "C_full": cf,
        "R2": float(EL.sum() - target), "R_phi": float(EP.sum() - target),
        "R_J": float(np.sum(-np.log(EC)) - target),
        "R_full": float(-math.log(cf) - target),
        "EC": [float(x) for x in EC], "EL": [float(x) for x in EL], "EP": [float(x) for x in EP],
    }


# ----------------------------- linear algebra over F7 ------------------------
def rref(rows, n=None):
    if n is None:
        n = len(rows[0])
    A = [[int(v) % 7 for v in r] for r in rows if any(int(v) % 7 for v in r)]
    piv = []
    r = 0
    for c in range(n):
        p = next((i for i in range(r, len(A)) if A[i][c] % 7), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c] % 7, 5, 7)
        A[r] = [(v * inv) % 7 for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] % 7:
                f = A[i][c] % 7
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(n)]
        piv.append(c)
        r += 1
        if r == len(A):
            break
    return A[:r], piv


def block_diag(Ks):
    """Contiguous direct sum: K = block_diag(K_1, ..., K_t); columns in factor order."""
    n = sum(len(K[0]) for K in Ks)
    rows = []
    off = 0
    for K in Ks:
        for r in K:
            rows.append([0] * off + [int(x) % 7 for x in r] + [0] * (n - off - len(r)))
        off += len(K[0])
    return rows


# ----------------------------- exact hitting brute ---------------------------
def brute_hitcheck(K, chunk=200000):
    """Exact count of nonzero codewords in rowspace(K) with no coordinate in {3,4}."""
    R, _ = rref(K)
    rk = len(R)
    A = np.array(R, dtype=np.int16)
    total = 7 ** rk
    bad = 0
    hits = 0
    for st in range(1, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        cs = np.empty((en - st, rk), dtype=np.int16)
        t = idx.copy()
        for j in range(rk):
            cs[:, j] = t % 7
            t //= 7
        co = (cs.astype(np.int16) @ A) % 7
        h = np.any((co == 3) | (co == 4), axis=1)
        bad += int(np.sum(~h))
        hits += int(np.sum(h))
    return {"rank": rk, "nonzero_total": total - 1, "bad": bad, "hit": hits, "all_hit": bad == 0}


# ----------------------------- direct kernel enumeration --------------------
def kernel_D(K, chunk=2000000):
    """Direct enumeration of {d in {-1,0,1}^n : K d = 0 mod 7}."""
    R, _ = rref(K)
    rk = len(R)
    n = len(R[0])
    A = np.array(R, dtype=np.int16)
    total = 3 ** n
    out = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        raw = np.empty((en - st, n), dtype=np.int8)
        t = idx.copy()
        for j in range(n):
            raw[:, j] = (t % 3 - 1).astype(np.int8)
            t //= 3
        prod = (raw.astype(np.int16) @ A.T) % 7
        mask = np.all(prod == 0, axis=1)
        if mask.any():
            out.append(raw[mask].copy())
    D = np.vstack(out) if out else np.zeros((0, n), dtype=np.int8)
    return D


if __name__ == "__main__":
    print("tensor_lib: u1=%.17g ln1u=%.17g theta=%.17g" % (u1, ln1u, theta))
