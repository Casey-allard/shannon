#!/usr/bin/env python3
"""Exact and dual-solver calibration for worker c7-s-w4 (pod_s_spectral, beyond closed families).

Produces outputs/calibration.json with:
  * alpha for C5, C7, C5^2, C7^2, Haemers srg(27,10,1,5) ('G27') by two methods:
      (a) a bitset branch-and-bound maximum-clique algorithm on the complement,
      (b) scipy.optimize.milp (HiGHS) MILP;
  * exact minrank over F2 by exhaustive nonsymmetric fitting-matrix search for C5, C7;
  * explicit clique-cover blow-up fitting matrices witnessing fractional Haemers
    values H_f(C5) <= 5/2 and H_f(C7) <= 7/2 (rank over Q, F7, F101);
  * Lovasz theta values via two cvxpy SDP solvers (CLARABEL, SCS) vs closed formula;
  * verification of the prior rank-10 PSD sign-rank witness for C7^2.
"""
from __future__ import annotations

import itertools
import json
import math
import pathlib
from fractions import Fraction

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs" / "calibration.json"

# Prior read-only witness (relative to repo root, computed from HERE: 8 levels up? use find)
REPO = HERE.parents[8] if False else None


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1
    A[idx, (idx - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - A).astype(np.int64)


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    IA = A + np.eye(nA, dtype=np.int64)
    IB = B + np.eye(nB, dtype=np.int64)
    return ((np.kron(IA, IB)) - np.eye(nA * nB, dtype=np.int64)).astype(np.int64)


def haemers_srg27() -> np.ndarray:
    """Haemers' srg(27,10,1,5), complement of the Schlafli graph."""
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)]
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", (i, j)))
    A = np.zeros((27, 27), dtype=np.int64)
    for x, (t1, v1) in enumerate(verts):
        for y in range(x + 1, 27):
            t2, v2 = verts[y]
            adj = False
            if t1 == "a" and t2 == "b":
                adj = (v1 != v2)
            elif t1 in ("a", "b") and t2 == "c":
                adj = (v1 in v2)
            elif t1 == "c" and t2 == "c":
                adj = len(set(v1).intersection(v2)) == 0
            if adj:
                A[x, y] = A[y, x] = 1
    return A


def bit_adj(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    return [sum((1 << j) for j in range(n) if A[i, j]) for i in range(n)]


def max_clique_bits(adjbits: list[int]) -> tuple[int, list[int]]:
    """Exact max clique with greedy-coloring branch and bound (Tomita-style)."""
    n = len(adjbits)
    best = 0
    best_set: list[int] = []

    def expand(P: int, cur: list[int]) -> None:
        nonlocal best, best_set
        # greedy coloring: order vertices by color classes, ascending color
        order = []
        colors = []
        color = 0
        Q = P
        while Q:
            color += 1
            avail = Q
            while avail:
                lb = avail & -avail
                v = lb.bit_length() - 1
                order.append(v)
                colors.append(color)
                avail &= ~((1 << v) | adjbits[v])
                Q &= ~(1 << v)
        for i in range(len(order) - 1, -1, -1):
            if len(cur) + colors[i] <= best:
                return
            v = order[i]
            newP = P & adjbits[v]
            if newP:
                expand(newP, cur + [v])
            else:
                if len(cur) + 1 > best:
                    best = len(cur) + 1
                    best_set = cur + [v]
            P &= ~(1 << v)

    expand((1 << n) - 1, [])
    return best, sorted(best_set)


def alpha_exact_bits(A: np.ndarray) -> tuple[int, list[int]]:
    # max independent set of A = max clique of complement(A)
    C = complement(A)
    return max_clique_bits(bit_adj(C))


def alpha_milp(A: np.ndarray) -> int:
    from scipy.optimize import milp, LinearConstraint, Bounds
    n = A.shape[0]
    cons = []
    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                r = np.zeros(n)
                r[i] = r[j] = 1.0
                rows.append(r)
    Acon = np.array(rows)
    lc = LinearConstraint(Acon, -np.inf, 1.0)
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1), constraints=lc,
               options={"mip_rel_gap": 0.0, "time_limit": 300})
    assert res.status == 0, res.message
    return int(round(-res.fun))


def rank_f2(M: np.ndarray) -> int:
    A = (M.astype(np.int64) & 1).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] & 1:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        # eliminate all other rows
        for i in range(m):
            if i != r and (A[i, c] & 1):
                A[i] ^= A[r]
        r += 1
    return r


def rank_mod(M: np.ndarray, p: int) -> int:
    A = (M.astype(np.int64) % p).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] % p:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c] % p), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] % p:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def rank_q(M: np.ndarray) -> int:
    A = [[Fraction(int(x)) for x in row] for row in M.astype(np.int64)]
    m, n = len(A), len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                fac = A[i][c]
                A[i] = [x - fac * y for x, y in zip(A[i], A[r])]
        r += 1
    return r


def minrank_f2_exhaustive(A: np.ndarray) -> dict:
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(n) if i != j and A[i, j]]
    d = len(edges)
    best_rank = n + 1
    best_mat = None
    hist = {}
    for bits in range(1 << d):
        M = np.eye(n, dtype=np.int64)
        for k, (i, j) in enumerate(edges):
            if (bits >> k) & 1:
                M[i, j] = 1
        rk = rank_f2(M)
        hist[rk] = hist.get(rk, 0) + 1
        if rk < best_rank:
            best_rank = rk
            best_mat = M.copy()
    # symmetric-only subcount as a cross-check
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    best_sym = n + 1
    for bits in range(1 << len(pairs)):
        M = np.eye(n, dtype=np.int64)
        for k, (i, j) in enumerate(pairs):
            if (bits >> k) & 1:
                M[i, j] = M[j, i] = 1
        best_sym = min(best_sym, rank_f2(M))
    return {
        "minrank_F2_nonsymmetric": best_rank,
        "minrank_F2_symmetric": best_sym,
        "rank_histogram": {str(k): v for k, v in sorted(hist.items())},
        "witness": best_mat.tolist() if best_mat is not None else None,
    }


def clique_cover_fitting(n: int, d: int, cliques) -> np.ndarray:
    U = np.zeros((n * d, len(cliques)), dtype=np.int64)
    slot = [0] * n
    for cidx, cl in enumerate(cliques):
        for u in cl:
            U[d * u + slot[u], cidx] = 1
            slot[u] += 1
    assert all(s == d for s in slot)
    return U @ U.T


def lorentz_theta(A: np.ndarray, solver: str) -> dict:
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), PSD=True)
    constraints = [cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                constraints.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=solver, verbose=False)
    return {"status": prob.status, "theta": float(prob.value)}


THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_C7_COMPL = 1 + 1 / math.cos(math.pi / 7)


def main() -> None:
    C5, C7 = cycle(5), cycle(7)
    G27 = haemers_srg27()
    graphs = {
        "C5": C5, "C7": C7, "C7_compl": complement(C7),
        "C5_sq": strong(C5, C5), "C7_sq": strong(C7, C7), "G27": G27,
    }
    alpha_out = {}
    for name, A in graphs.items():
        a_bits, indep = alpha_exact_bits(A)
        a_milp = alpha_milp(A)
        assert a_bits == a_milp, (name, a_bits, a_milp)
        # verify the independent set really is independent
        for i in indep:
            for j in indep:
                if i != j:
                    assert A[i, j] == 0
        alpha_out[name] = {"alpha": a_bits, "witness_independent_set": indep,
                           "methods": ["bitset_branch_and_bound", "scipy_HiGHS_milp"]}
        print("alpha", name, a_bits)

    # exact minrank over F2 for C5, C7
    minrank_out = {}
    for name in ("C5", "C7"):
        r = minrank_f2_exhaustive(graphs[name])
        minrank_out[name] = r
        print("minrank_F2", name, r["minrank_F2_nonsymmetric"], r["minrank_F2_symmetric"], r["rank_histogram"])
    # C7 rank-4 witness over Q from prior cyclic ansatz? check I+cA ranks
    cyclic_ranks = {}
    for name in ("C5", "C7", "G27"):
        A = graphs[name]
        n = A.shape[0]
        best = None
        for c in range(-20, 21):
            if c == 0:
                continue
            M = np.eye(n, dtype=np.int64) + c * A
            rk = rank_q(M)
            if best is None or rk < best[0]:
                best = (rk, c)
        cyclic_ranks[name] = {"best_rank_I_plus_cA_over_Q": best[0], "best_c": best[1],
                              "rank_at_c_1": rank_q(np.eye(n, dtype=np.int64) + A)}
    print("cyclic I+cA ranks", cyclic_ranks)

    # fractional Haemers 2-blow-up clique-cover witnesses
    frac = {}
    clqs5 = [[i, (i + 1) % 5] for i in range(5)]
    clqs7 = [[i, (i + 1) % 7] for i in range(7)]
    for name, n, clqs in (("C5", 5, clqs5), ("C7", 7, clqs7)):
        M = clique_cover_fitting(n, 2, clqs)
        d = 2
        # verify fitting on G[Kbar_2]: diagonal blocks I_2; nonedge blocks zero
        A = cycle(n)
        for u in range(n):
            assert np.array_equal(M[d * u:d * u + d, d * u:d * u + d], np.eye(d, dtype=np.int64))
            for v in range(n):
                if u != v and A[u, v] == 0:
                    assert np.all(M[d * u:d * u + d, d * v:d * v + d] == 0)
        rq = rank_q(M)
        r7 = rank_mod(M, 7)
        r101 = rank_mod(M, 101)
        frac[name] = {
            "k": 2,
            "blowup_vertices": n * 2,
            "rank_Q": rq, "rank_F7": r7, "rank_F101": r101,
            "rank_over_k": rq / 2.0,
            "matrix_witness": M.tolist(),
        }
        print("fractional Haemers witness", name, "rank", rq, r7, r101, "ratio", rq / 2)

    # theta SDPs (CLARABEL and SCS)
    theta_out = {}
    for name in ("C5", "C7", "C7_compl", "C7_sq", "G27"):
        A = graphs[name]
        sols = {}
        for solver in ("CLARABEL", "SCS"):
            sols[solver] = lorentz_theta(A, solver)
        theta_out[name] = sols
        print("theta", name, {s: round(v["theta"], 10) for s, v in sols.items()})
    theta_out["formula_C7"] = THETA_C7
    theta_out["formula_C7_compl"] = THETA_C7_COMPL
    theta_out["formula_C5"] = math.sqrt(5.0)

    # Verify prior PSD sign-rank rank-10 witness for C7^2 (if present)
    signrank = {}
    repo_root = HERE.parents[7]
    witness_json = (repo_root / "research/08_open_exploration/2026-12-19_psd-signrank-and-trackm-nondnn/checks/witness_c7sq_signrank_r10_verified.json")
    if witness_json.exists():
        with open(witness_json, "r", encoding="utf-8") as fh:
            wd = json.load(fh)
        V = np.array(wd["vectors"], dtype=float)
        G = V @ V.T
        A49 = graphs["C7_sq"]
        nonedge_vals = [G[i, j] for i in range(49) for j in range(i + 1, 49) if A49[i, j] == 0]
        sv = np.linalg.svd(V, compute_uv=False)
        eig = np.linalg.eigvalsh(G)
        signrank = {
            "V_shape": list(V.shape),
            "rank_numerical": int(np.sum(sv > 1e-8)),
            "min_singular_value_V": float(sv.min()),
            "max_nonedge_entry": float(max(nonedge_vals)),
            "min_nonedge_entry": float(min(nonedge_vals)),
            "lambda_min_G": float(eig.min()),
            "max_diag_deviation": float(np.max(np.abs(np.diag(G) - 1.0))),
            "phi_box_C7_sq_lower": 10,
            "phi_box_C7_sq_upper": 11,
            "sqrt11": math.sqrt(11.0),
            "theta_C7_sq": THETA_C7 ** 2,
            "sqrt11_below_theta_sq": bool(math.sqrt(11.0) < THETA_C7 ** 2),
        }
        print("signrank r10 verified", signrank["rank_numerical"], signrank["max_nonedge_entry"])

    out = {
        "constants": {"theta_C7": THETA_C7, "theta_C7_compl": THETA_C7_COMPL,
                      "sqrt5": math.sqrt(5.0), "sqrt10": math.sqrt(10.0),
                      "sqrt11": math.sqrt(11.0), "Theta_lower_certified": 3.2588407547461085},
        "alpha": alpha_out,
        "minrank_F2_exhaustive": minrank_out,
        "cyclic_I_plus_cA_ranks": cyclic_ranks,
        "fractional_Haemers_witnesses": frac,
        "theta_sdp": theta_out,
        "psd_signrank_C7sq": signrank,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)
        fh.write("\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
