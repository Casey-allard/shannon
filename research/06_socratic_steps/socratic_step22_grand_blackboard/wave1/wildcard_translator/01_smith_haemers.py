"""01_smith_haemers.py -- first test of the valuation-weighted (Smith-Haemers) candidate.

Seat: wildcard_translator (task-22), Step 22 Wave 1, Round 1.
No commits; writes only inside this seat directory.

Objects
-------
C5, C7: simple cycles; fitting matrix M over Z: M_ii != 0, M_ij = 0 whenever i,j are
non-adjacent (i != j).  (Haemers 1979 convention; equivalent to support on edges+diagonal.)
G27: complement of Schlafli graph, built from the 27 lines on a cubic surface
     (Picard Gram = A - I; adjacency A: lines meet).  This is the G2 positive control.

Functional tested
-----------------
For an integral fitting matrix M with Smith factors d_1,...,d_q (q=rank, d_j != 0):
    e_j = v_p(d_j),    |d_j|_p = p^{-e_j}
    phi_{p,lam}(M) = log sum_j |d_j|_p^{-lam} = log sum_j p^{lam e_j}
    F_{p,lam}(G)  = inf over integral fitting matrices M of exp(phi) = sum_j p^{lam e_j}
    one-shot values, and (in 01b) the asymptotic point lim_n F(C7^n)^{1/n}.

Also: ATG-normalised local functional P_lam = log( (1/q) sum_j p^{lam e_j} ) in [0, log q],
and the adelic ledger  sum_p P_lam <= lam * log ||T||_F.
"""
import itertools
import json
import math
import os

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)


# --------------------------------------------------------------------------- graphs
def cycle_adj(n, step=1):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + step) % n] = 1
        A[i, (i - step) % n] = 1
    return A


def g27_adj():
    """G27 = complement of the Schlafli graph: vertices = 27 lines, adjacent iff they meet."""
    lines = []
    for i in range(6):
        es = [0] * 6
        es[i] = 1
        lines.append((0, es))
    for j in range(6):
        es = [-1] * 6
        es[j] = 0
        lines.append((2, es))
    for i, j in itertools.combinations(range(6), 2):
        es = [0] * 6
        es[i] = -1
        es[j] = -1
        lines.append((1, es))
    Q = np.diag([1] + [-1] * 6)
    n = 27
    A = np.zeros((n, n), dtype=int)
    for x in range(n):
        for y in range(n):
            if x == y:
                continue
            vx = np.array([lines[x][0]] + lines[x][1])
            vy = np.array([lines[y][0]] + lines[y][1])
            ip = int(vx @ Q @ vy)
            assert ip in (0, 1)
            if ip == 1:
                A[x, y] = 1
    return A


def check_fitting(M, A, name):
    n = M.shape[0]
    assert M.shape == (n, n) and A.shape == (n, n)
    assert np.all(np.diag(M) != 0), name + ": zero diagonal"
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 0:
                assert M[i, j] == 0, (name, i, j, M[i, j])
    return True


def cycle_block_matrix(n, blocks):
    """Block-diagonal all-ones fitting matrix from a partition of V(C_n) into cliques."""
    M = np.zeros((n, n), dtype=int)
    for B in blocks:
        for i in B:
            for j in B:
                M[i, j] = 1
    return M


# --------------------------------------------------------------------------- Smith
def smith_and_valuations(M, p):
    """Return (d list, e list, q). d = invariant factors (>0), e = v_p(d) for d!=0."""
    Ms = sp.Matrix(M.tolist())
    S = smith_normal_form(Ms)
    n = M.shape[0]
    ds = []
    for i in range(n):
        v = int(S[i, i])
        assert v >= 0
        if v != 0:
            ds.append(v)
    es = []
    for d in ds:
        e = 0
        dd = d
        while dd % p == 0:
            dd //= p
            e += 1
        es.append(e)
    return ds, es


def phi_scan(es, p, lams):
    out = {}
    for lam in lams:
        s = sum(p ** (lam * e) for e in es)
        out[str(lam)] = {"exp_phi": s, "phi": math.log(s)}
    return out


def main():
    res = {"convention": "fitting: diag != 0; zero on non-adjacent pairs; support edges+diagonal"}
    lams = [0.01, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]
    ps = [2, 3, 5, 7]

    # ---------------- graphs
    A5 = cycle_adj(5)
    A7 = cycle_adj(7)
    G27A = g27_adj()
    assert G27A.sum() == 27 * 10  # srg(27,10,1,5)

    # ---------------- C7 integral fitting matrices
    # (i) block construction from clique partition {0},{1,2},{3,4},{5,6}: rank 4
    M7 = cycle_block_matrix(7, [[0], [1, 2], [3, 4], [5, 6]])
    check_fitting(M7, A7, "C7 block")
    r7 = int(np.linalg.matrix_rank(M7))
    # (ii) full-rank natural fitting matrix I + A
    M7f = np.eye(7, dtype=int) + A7
    check_fitting(M7f, A7, "C7 I+A")
    # (iii) circulant full-rank other choices
    M7g = 2 * np.eye(7, dtype=int) + A7

    # ---------------- C5 fitting matrices
    M5 = cycle_block_matrix(5, [[0, 1], [2, 3], [4]])
    check_fitting(M5, A5, "C5 block")
    r5 = int(np.linalg.matrix_rank(M5))
    M5f = np.eye(5, dtype=int) + A5

    # ---------------- G27 fitting matrix from the record: M = 3(I - A), rank 7
    M27 = 3 * (np.eye(27, dtype=int) - G27A)
    check_fitting(M27, G27A, "G27 3(I-A)")
    r27 = int(np.linalg.matrix_rank(M27))

    mats = {
        "C7_block_rank4": M7,
        "C7_I_plus_A": M7f,
        "C7_2I_plus_A": M7g,
        "C5_block_rank3": M5,
        "C5_I_plus_A": M5f,
        "G27_3I_minus_3A": M27,
    }
    ranks = {"C7_block_rank4": r7, "C7_I_plus_A": 7, "C7_2I_plus_A": 7,
             "C5_block_rank3": r5, "C5_I_plus_A": 5, "G27_3I_minus_3A": r27}
    assert ranks["C7_block_rank4"] == 4 and ranks["C5_block_rank3"] == 3 and r27 == 7

    res["ranks"] = ranks
    res["smith"] = {}
    for name, M in mats.items():
        q = ranks[name]
        res["smith"][name] = {"q": q, "normF": float(np.linalg.norm(M))}
        for p in ps:
            ds, es = smith_and_valuations(M, p)
            assert len(ds) == q
            res["smith"][name]["p%d" % p] = {
                "d": [str(x) for x in ds],
                "e": es,
                "phi_scan": phi_scan(es, p, lams),
            }
        # adelic ledger: sum_p log((1/q) sum_j p^{lam e_j}) <= lam log ||T||_F
        hinf = math.log(float(np.linalg.norm(M)))
        led = {}
        for lam in lams:
            lhs = 0.0
            for p in ps:
                _, es = smith_and_valuations(M, p)
                lhs += math.log(sum(p ** (lam * e) for e in es) / q)
            led[str(lam)] = {
                "lhs_4places": lhs,
                "rhs": lam * hinf,
                "slack": lam * hinf - lhs,
                "ok": lhs <= lam * hinf + 1e-12,
            }
        res["smith"][name]["adelic_ledger_log_normF"] = hinf
        res["smith"][name]["adelic_ledger"] = led

    # ---------------- tensor multiplicativity of the Smith weights (exact)
    # Smith valuations of M (x) M are pairwise sums (DVR argument).
    # verify on C7_block: exp phi(C7^2 tensor) = (exp phi(C7))^2 = 16 exactly.
    M7sq = np.kron(M7, M7)  # 49x49 tensor; block diag all-ones -> rank 16
    r7sq = int(np.linalg.matrix_rank(M7sq))
    res["tensor_C7"] = {"rank_kron": r7sq, "exp_phi_at_lam0": r7sq}
    assert r7sq == 16

    # ---------------- F2 / F3 exact one-shot minrank (enumerate small field fitting matrices)
    def rank_mod_p(M, p):
        A = (M % p).astype(np.int64).copy()
        n = A.shape[0]
        r = 0
        for c in range(n):
            piv = None
            for i in range(r, n):
                if A[i, c] % p:
                    piv = i
                    break
            if piv is None:
                continue
            A[[r, piv]] = A[[piv, r]]
            inv = pow(int(A[r, c] % p), p - 2, p)
            A[r] = (A[r] * inv) % p
            for i in range(n):
                if i != r and A[i, c] % p:
                    A[i] = (A[i] - A[i, c] * A[r]) % p
            r += 1
        return r

    def enum_minrank(A, p):
        n = A.shape[0]
        edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
        best = n + 1
        bestM = None
        # diagonal entries in F_p^*; for p=2 only 1
        diag_choices = range(1, p) if p > 2 else [1]
        for dd in itertools.product(diag_choices, repeat=n):
            for ee in itertools.product(range(p), repeat=len(edges)):
                M = np.zeros((n, n), dtype=int)
                for i, v in enumerate(dd):
                    M[i, i] = v
                for (i, j), v in zip(edges, ee):
                    M[i, j] = M[j, i] = v
                r = rank_mod_p(M, p)
                if r < best:
                    best = r
                    bestM = M.copy()
                    if best == 1:
                        break
            if best == 1:
                break
        return best, None if bestM is None else bestM.tolist()

    enum = {}
    for p in (2, 3):
        for nm, A in (("C5", A5), ("C7", A7)):
            b, _ = enum_minrank(A, p)
            enum["%s_F%d" % (nm, p)] = b
            print("one-shot Haemers %s over F%d = %d" % (nm, p, b), flush=True)
    res["enum_oneshot_Haemers"] = enum

    # ---------------- stringify numpy types before dump
    def sanitize(o):
        if isinstance(o, dict):
            return {k: sanitize(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [sanitize(v) for v in o]
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        return o

    with open(os.path.join(OUT, "01_smith_haemers.json"), "w") as fh:
        json.dump(sanitize(res), fh, indent=1)

    print("\n=== SUMMARY ===")
    for name in mats:
        print(name, "rank", ranks[name])
        for p in ps:
            es = res["smith"][name]["p%d" % p]["e"]
            print("   p=%d e=%s" % (p, es))
            for lam in ("0.01", "1.0", "10.0"):
                print("      lam=%s exp_phi=%s" % (lam, res["smith"][name]["p%d" % p]["phi_scan"][lam]["exp_phi"]))
    print("enum:", enum)


if __name__ == "__main__":
    main()
