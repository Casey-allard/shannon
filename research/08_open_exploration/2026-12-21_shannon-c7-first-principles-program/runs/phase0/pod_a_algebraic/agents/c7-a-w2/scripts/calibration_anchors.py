#!/usr/bin/env python3
"""Calibration anchors for c7-a-w2 (association-scheme / representation / group-algebra lane).

Standalone, deterministic.  Verifies:
  * graph constants C5, C7, G27 = SRG(27,10,1,5) from the 27 lines;
  * vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7));
  * exact ranks over Q of two explicit fitting matrices:
      - M_2 = 2x2 block-circulant odd-cycle matrix with diagonal blocks I_2,
        non-edge blocks 0, edge blocks A,B  (rank(C_{2m+1} fitted in 2-block form) = 2m+1);
      - I - A(G27) (rank 7 over Q, non-edge entries 0, diagonal 1).
  * numerical vartheta(G27) = 9 via CLARABEL (theta SDP).
Output: JSON to stdout (caller captures into outputs/).

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
import json
import math
import sys

import numpy as np


def build_cycle(q):
    A = np.zeros((q, q), dtype=np.int64)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return verts, A


def exact_rank_Q(M):
    """Bareiss fraction-free Gaussian elimination on an integer matrix; returns rank."""
    A = [list(map(int, row)) for row in M]
    n = len(A)
    if n == 0:
        return 0
    m = len(A[0])
    rank = 0
    prev = 1
    col = 0
    for col in range(m):
        if rank >= n:
            break
        piv = None
        for r in range(rank, n):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        pivval = A[rank][col]
        for r in range(rank + 1, n):
            factor = A[r][col]
            for c in range(col + 1, m):
                num = A[r][c] * pivval - factor * A[rank][c]
                assert num % prev == 0, "Bareiss division failed"
                A[r][c] = num // prev
            A[r][col] = 0
        prev = pivval
        rank += 1
    return rank


def odd_cycle_block_fitting(q):
    """2q x 2q integer fitting matrix for C_q (q odd) with 2x2 blocks.

    Block(x,y) depends on x-y mod q:
      diff 0   -> I_2
      diff +-1 -> A (for +1), B (for -1)
      otherwise -> 0.
    A = [[1,1],[-1,-1]], B = [[0,0],[1,0]], which satisfy
    det(z I + A z^2 + B) == 0 identically, so every Fourier block is singular.
    """
    A = np.array([[1, 1], [-1, -1]], dtype=np.int64)
    B = np.array([[0, 0], [1, 0]], dtype=np.int64)
    M = np.zeros((2 * q, 2 * q), dtype=np.int64)
    for x in range(q):
        for y in range(q):
            d = (x - y) % q
            if d == 0:
                blk = np.eye(2, dtype=np.int64)
            elif d == 1:
                blk = A
            elif d == q - 1:
                blk = B
            else:
                blk = np.zeros((2, 2), dtype=np.int64)
            M[2 * x:2 * x + 2, 2 * y:2 * y + 2] = blk
    return M


def theta_sdp_cvxpy(A):
    import cvxpy as cp

    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere((A > 0) & (~np.eye(n, dtype=bool)))
    for i, j in edges:
        if i < j:
            cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value)


def main():
    out = {}
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    theta5 = math.sqrt(5.0)
    out["theta_C5"] = theta5
    out["theta_C7_formula"] = theta7
    out["theta_C7_expected"] = 3.3176672073940954
    out["theta_C7_absdiff"] = abs(theta7 - 3.3176672073940954)

    # G27 structure
    _, G = build_g27()
    deg = G.sum(axis=1)
    G2 = G.astype(int) @ G.astype(int)
    A2 = G.astype(int) @ G.astype(int)
    lam_ok = bool(np.all(A2[G == 1] == 1))
    mu_ok = bool(np.all(A2[(G == 0) & (~np.eye(27, dtype=bool))] == 5))
    out["G27"] = {
        "n": 27,
        "degree": int(deg[0]),
        "regular": bool(np.all(deg == 10)),
        "lambda_ok": lam_ok,
        "mu_ok": mu_ok,
    }

    # exact rank I - A(G27)
    M27 = np.eye(27, dtype=np.int64) - G
    out["rankQ_I_minus_A_G27"] = exact_rank_Q(M27)
    # fitting checks: diagonal nonzero, zero on non-edges
    off = ~np.eye(27, dtype=bool)
    out["G27_fitting_ok"] = bool(
        np.all(np.diag(M27) != 0) and np.all(M27[(G == 0) & off] == 0)
    )

    # odd-cycle 2-block fractional-Haemers witnesses
    for q in (5, 7, 9, 11):
        M = odd_cycle_block_fitting(q)
        C = build_cycle(q)
        diag_blocks_ok = all(
            np.array_equal(M[2 * x:2 * x + 2, 2 * x:2 * x + 2], np.eye(2, dtype=np.int64))
            for x in range(q)
        )
        nonedge_zero = True
        for x in range(q):
            for y in range(q):
                if x != y and C[x, y] == 0:
                    if not np.array_equal(M[2 * x:2 * x + 2, 2 * y:2 * y + 2], np.zeros((2, 2), dtype=np.int64)):
                        nonedge_zero = False
        rk = exact_rank_Q(M)
        out[f"odd_cycle_block_fit_q{q}"] = {
            "size": 2 * q,
            "rankQ": rk,
            f"H_f_upper_bound_on_C{q}": rk / 2.0,
            "diag_blocks_I2": bool(diag_blocks_ok),
            "nonedge_blocks_zero": bool(nonedge_zero),
        }

    # vartheta G27 via CLARABEL
    try:
        out["theta_G27_clarabel"] = theta_sdp_cvxpy(G)
    except Exception as e:  # pragma: no cover
        out["theta_G27_clarabel_error"] = repr(e)

    # theta C7 via CLARABEL for cross-check
    out["theta_C7_clarabel"] = theta_sdp_cvxpy(build_cycle(7))
    out["theta_C5_clarabel"] = theta_sdp_cvxpy(build_cycle(5))
    return out


if __name__ == "__main__":
    res = main()
    print(json.dumps(res, indent=2))
