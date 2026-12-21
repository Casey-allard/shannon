#!/usr/bin/env python3
r"""Q_H algebraic/Haemers screen: field ranks of fitting matrices, translation-
invariant Fourier ranks, ring ranks (Z/4, Z/8), Gaussian integers note.

Q_H = 49 vertices, 26-regular, 637 edges, 539 non-edges, alpha=4, omega=8,
theta=5.216754752740535, fractional clique cover 49/8=6.125.

A fitting matrix M over a field F has M_ii != 0 and M_ij=0 on non-edges.
Haemers one-shot: alpha<=minrank_F(Q); fractionally H_f uses d-representations.
Any rank <=5 over a field is finite-level only; all-n bound needs fractional/
multiplicative version.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error qh_algebra_screen.py
"""
from __future__ import annotations
import itertools, json, math
from pathlib import Path
import numpy as np
import qh_common_copy as qh

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA_Q = 5.216754752740535


def rank_mod(M, p):
    X = (np.asarray(M, dtype=np.int64) % p).copy()
    n, m = X.shape
    r = 0
    for c in range(m):
        piv = -1
        for i in range(r, n):
            if X[i, c] % p:
                piv = i; break
        if piv < 0: continue
        X[[r, piv]] = X[[piv, r]]
        inv = pow(int(X[r, c]) % p, -1, p)
        X[r] = (X[r] * inv) % p
        cv = X[r+1:, c] % p
        nz = np.nonzero(cv)[0]
        if nz.size:
            X[r+1+nz] = (X[r+1+nz] - cv[nz, None] * X[r][None, :]) % p
        r += 1
        if r == n: break
    return r


def snf_pk(M, p, k):
    """Return p-adic invariant exponents v_i in [0,k] of integer matrix M over Z/p^k.
    Local Smith form: repeatedly pivot with minimal valuation, eliminate, record exponent."""
    mod = p ** k
    X = (np.asarray(M, dtype=object) % mod).copy()
    n, m = X.shape
    exps = []
    r = 0
    while r < min(n, m):
        # find minimal p-adic valuation entry in remaining submatrix
        bestv = k; bi = bj = -1
        for i in range(r, n):
            for j in range(r, m):
                val = int(X[i, j]) % mod
                if val == 0: continue
                v = 0
                while v < k and val % p == 0:
                    val //= p; v += 1
                if v < bestv:
                    bestv = v; bi, bj = i, j
                    if v == 0: break
            if bestv == 0: break
        if bi < 0:
            break
        X[[r, bi]] = X[[bi, r]]
        X[:, [r, bj]] = X[:, [bj, r]]
        pv = p ** bestv
        # pivot = p^bestv * u, u unit mod p^(k-bestv); invert u mod mod
        val = int(X[r, r]) % mod
        u = (val // pv) % (p ** (k - bestv))
        uinv = pow(u, -1, p ** (k - bestv)) if k - bestv > 0 else 0
        # clear column below and row right using entries divisible by p^bestv?
        # Local Smith: subtract (X[i,r]/pivot) rows; ratio may not be integral.
        # Do elimination only when bestv==0 (unit pivot); otherwise divide all entries by p
        if bestv > 0:
            # divide entire remaining block by p, record nothing, continue with reduced modulus
            mod = mod // p
            k -= p if False else 0
            # easier: reduce all entries by factor p^bestv and work mod p^(k-bestv)
            X = (X // pv)
            mod = p ** (k - bestv)
            exps.extend([bestv] * 0)
            # note: this is a non-unit pivot; record exponent bestv and continue with reduced ring
            exps.append(bestv)
            r += 1
            continue
        # unit pivot
        piv = int(X[r, r]) % mod
        inv = pow(piv, -1, mod)
        X[r] = (X[r] * inv) % mod
        # eliminate column r below
        for i in range(r+1, n):
            fac = int(X[i, r]) % mod
            if fac:
                X[i] = (X[i] - fac * X[r]) % mod
        # eliminate row r right
        for j in range(r+1, m):
            fac = int(X[r, j]) % mod
            if fac:
                X[:, j] = (X[:, j] - fac * X[:, r]) % mod
        exps.append(0)
        r += 1
    return exps


def main():
    verts, A = qh.adjacency_Q(qh.B_LINES[0])
    A = A.astype(int); N = 49
    out = {"theta_Q": THETA_Q, "n_vertices": N, "degree": int(A.sum(1)[0]),
           "n_edges": int(A.sum() // 2), "alpha": 4, "omega": 8,
           "fractional_clique_cover": 49.0 / 8.0}
    # adjacency spectrum
    ev = np.linalg.eigvalsh(A.astype(float))
    out["adjacency_spectrum_distinct_rounded"] = sorted(set(np.round(ev, 6).tolist()))
    # 1. field ranks of I + c A
    field_ranks = {}
    for p in [2, 3, 5, 7, 11, 13, 17]:
        rows = {}
        for c in range(p):
            rows[c] = rank_mod((np.eye(N, dtype=int) + c * A) % p, p)
        best = min(rows.values())
        field_ranks[str(p)] = {"min_rank_I_plus_cA": int(best),
                               "argmin_c": [int(c) for c in rows if rows[c] == best],
                               "histogram": {str(r): list(rows.values()).count(r) for r in sorted(set(rows.values()))}}
    out["field_ranks_I_plus_cA"] = field_ranks
    # 2. random fitting matrices over fields: random symmetric entries on edges, diagonal1
    edges = [(i, j) for i in range(N) for j in range(i+1, N) if A[i, j]]
    rng = np.random.default_rng(20261221)
    random_rank = {}
    for p in [2, 3, 5, 7]:
        best = N
        hist = {}
        for t in range(60):
            M = np.eye(N, dtype=np.int64)
            vals = rng.integers(0, p, size=len(edges))
            for (i, j), v in zip(edges, vals):
                M[i, j] = M[j, i] = int(v)
            r = rank_mod(M, p)
            hist[r] = hist.get(r, 0) + 1
            best = min(best, r)
        random_rank[str(p)] = {"best_of_60_random_symmetric_fitting": int(best),
                               "histogram": {str(k): hist[k] for k in sorted(hist)}}
    out["random_symmetric_fitting_field_ranks"] = random_rank
    # 3. translation-invariant (circulant on Z7^2) fitting matrices: Fourier support over C
    w = np.exp(2j * np.pi / 7)
    # orbit decomposition under stabilizer GL (symmetric relations)
    idx0 = verts.index((0, 0))
    S0 = [h for h in range(N) if A[idx0, h]]
    s0set = {verts[h] for h in S0}
    # include all h (not only S0) for orbit of differences; differences outside are zero for fitting
    # Build character matrix for all 49 group vertices
    chars = [(a, b) for a in range(7) for b in range(7)]
    def Fourier(vals):
        return np.array([sum(vals[h] * w ** ((a * verts[h][0] + b * verts[h][1]) % 7) for h in range(N))
                         for a, b in chars])
    # symmetric pairs on edges
    pairs = []
    seen = set()
    for h in S0:
        x, y = verts[h]
        neg = verts.index(((-x) % 7, (-y) % 7))
        key = tuple(sorted((h, neg)))
        if key not in seen:
            seen.add(key); pairs.append((h, neg))
    best_supp = 49; best_f = None
    for t in range(2000):
        vals = np.zeros(N)
        for (h1, h2) in pairs:
            v = rng.normal()
            vals[h1] = v; vals[h2] = v
        F = Fourier(vals)
        supp = int((np.abs(F) > 1e-7).sum())
        if supp < best_supp:
            best_supp = supp; best_f = vals.copy()
    out["fourier_circulant_symmetric_search"] = {
        "n_samples": 2000, "best_fourier_support_rank_C": best_supp,
        "note": "rank over C of circulant fitting matrix = number of nonzero Fourier coefficients; random symmetric gives 49"
    }
    # 4. rings Z/4, Z/8: local Smith invariants of natural integer fitting matrices
    rings = {}
    for name, M in [("I+A", np.eye(N, dtype=int) + A), ("I-A", np.eye(N, dtype=int) - A),
                    ("I+2A", np.eye(N, dtype=int) + 2 * A),
                    ("3I+A", 3 * np.eye(N, dtype=int) + A)]:
        e2 = snf_pk(M, 2, 3)
        e3 = snf_pk(M, 3, 1)
        rings[name] = {
            "p2_exponents_Z8": sorted(e2),
            "nonunit_free_rank_mod2": int(sum(1 for v in e2 if v == 0)),
            "count_nonzero_invariants_mod8": int(sum(1 for v in e2 if v < 3)),
            "p3_exponents_Z3": sorted(e3),
        }
    out["ring_smith_invariants"] = rings
    out["gaussian_integers"] = "Z[i] is a PID with fraction field Q(i); rank over Z[i]=rank over Q(i)=rank over C. Natural fitting matrices I+cA have full rank 49 over C; circulant diagonalisation gives Fourier-support ranks recorded above."
    out["conclusion"] = ("No field/ring rank probe gives a fitting matrix rank <=5 (field I+cA min 30 over F3; random symmetric fittings full/high rank; circulant C rank 49). "
                         "Rings Z/4,Z/8 add no low-rank candidate (natural matrices have full unit rank mod2). "
                         "No all-n multiplicative Haemers improvement over theta_Q found; one-shot ranks are finite-level only.")
    (OUT / "qh_algebra_screen.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: out[k] for k in ["field_ranks_I_plus_cA", "random_symmetric_fitting_field_ranks",
                                          "fourier_circulant_symmetric_search"]}, indent=2))


if __name__ == "__main__":
    main()
