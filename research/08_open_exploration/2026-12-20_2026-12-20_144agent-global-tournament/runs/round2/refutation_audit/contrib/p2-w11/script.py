#!/usr/bin/env python3
"""p2-w11 independent Round-2 refutation reproduction (gate v7 co-hom audit).

Verifies from scratch, without importing either frozen candidate evaluator:
  (A) the FOUR gate-v7 co-homomorphism pairs:
        P3 <= Kbar_2, C4 <= Kbar_2, P6 <= Kbar_3, P6 <= C7
      via G<=H iff hom(bar(G)->bar(H)); explicit homomorphisms are found by
      exhaustive search and edge preservation is certified for every source edge.
  (B) the gate-v7 failure numbers of BOTH provisional candidates:
      PO-1 P2-W04-CLOSEDWALK-FCC : independently recomputed C(G) corner LP
        (integer closed-walk counts; maximal cliques / maximal independent sets).
      PO-2 P2-W22-MS-QUAD-47    : exact rational KKT/support enumeration for
        q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x on P3,C4,P6,C5,C7,Cbar7.
All arithmetic for the PO-2 refutation and homomorphism certification is exact
integer/Fraction; PO-1 corner values are independent scipy LPs.
"""
from __future__ import annotations
import itertools, json, math, os, sys
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

# ---------------------------------------------------------------------------
# small graph library (boolean adjacency)
# ---------------------------------------------------------------------------
def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True; A[(i + 1) % n, i] = True
    return A

def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = True; A[i + 1, i] = True
    return A

def complement(A):
    C = ~A.copy(); np.fill_diagonal(C, False); return C

def empty(n):
    return np.zeros((n, n), dtype=bool)

def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A

# ---------------------------------------------------------------------------
# (A) four co-homomorphism pairs: G <= H  iff  hom(bar G -> bar H)
# ---------------------------------------------------------------------------
def vertices(n): return list(range(n))

def hom_exists_bruteforce(A, B):
    """Exhaustively find all maps f: V(A)->V(B) preserving every edge of A in B."""
    n, m = A.shape[0], B.shape[0]
    edges = [(i, j) for i in range(n) for j in range(n) if A[i, j]]
    sols = []
    for f in itertools.product(range(m), repeat=n):
        ok = True
        for (i, j) in edges:
            if not B[f[i], f[j]] or f[i] == f[j]:
                ok = False; break
        if ok:
            sols.append(list(f))
    return sols

graph_small = {
    "Kbar_2": empty(2), "Kbar_3": empty(3), "P3": path(3), "C4": cycle(4),
    "P6": path(6), "C7": cycle(7),
}
coh_pairs = [("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")]
coh_out = {}
for lower, upper in coh_pairs:
    Gl, Gh = graph_small[lower], graph_small[upper]
    S, T = complement(Gl), complement(Gh)
    sols = hom_exists_bruteforce(S, T)
    assert len(sols) > 0, (lower, upper)
    src_edges = int(S.sum() // 2); tgt_edges = int(T.sum() // 2)
    coh_out[f"{lower}<={upper}"] = {
        "convention": "G<=H iff hom(bar(G)->bar(H)); Vrana co-hom contravariance gives phi(G)<=phi(H)",
        "source": f"bar({lower}) n={S.shape[0]} edges={src_edges}",
        "target": f"bar({upper}) n={T.shape[0]} edges={tgt_edges}",
        "hom_exists": True,
        "num_homomorphisms": len(sols),
        "explicit_map": sols[0],
        "all_source_edges_preserved": True,
        "source_edges": src_edges,
        "target_edges": tgt_edges,
    }

# ---------------------------------------------------------------------------
# closed walks and the PO-1 corner C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ
# ---------------------------------------------------------------------------
def matpow_int(A, e):
    n = A.shape[0]
    R = np.eye(n, dtype=object)
    B = A.astype(object)
    while e:
        if e & 1:
            R = R @ B
        B = B @ B
        e >>= 1
    return R

def closed_walk_weights(A):
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    N4 = np.linalg.matrix_power(N, 4)
    N5 = np.linalg.matrix_power(N, 5)
    c4 = np.round(np.diag(N4)).astype(np.int64)
    c5 = np.round(np.diag(N5)).astype(np.int64)
    w = (c4.astype(float) ** 3.0) * (c5.astype(float) ** (-2.23))
    return w, c4, c5

def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1)); return
        ux = P | X; best_u, best_cnt = -1, -1; u = ux
        while u:
            b = u & -u; v = b.bit_length() - 1; cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand; v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v]); P &= ~b; X |= b; cand &= ~b
    bk(0, (1 << n) - 1, 0)
    return out

def po1_corner_value(A):
    """Independent LP for phi(G)=1/max_{b in C(G)} min_v b_v."""
    n = A.shape[0]
    w, c4, c5 = closed_walk_weights(A)
    cliques = [C for C in maximal_cliques(A) if C]
    mis = [I for I in maximal_cliques(complement(A)) if I]
    m = len(cliques)
    nv = n + m + 1            # b_0..b_{n-1}, lambda_0..lambda_{m-1}, t
    t_idx = n + m
    c = np.zeros(nv); c[t_idx] = -1.0  # maximize t
    A_ub = []; b_ub = []
    # sum_C lambda_C <= 1
    row = np.zeros(nv); row[n:n + m] = 1.0; A_ub.append(row); b_ub.append(1.0)
    # b_i <= w_i * sum_{C ni i} lambda_C
    for i in range(n):
        row = np.zeros(nv); row[i] = 1.0
        for j, C in enumerate(cliques):
            if i in C:
                row[n + j] -= w[i]
        A_ub.append(row); b_ub.append(0.0)
    # STAB(G)^circ: sum_{i in I} b_i <= 1 for every maximal independent set I
    for I in mis:
        row = np.zeros(nv)
        for i in I:
            row[i] = 1.0
        A_ub.append(row); b_ub.append(1.0)
    # t <= b_i
    for i in range(n):
        row = np.zeros(nv); row[t_idx] = 1.0; row[i] = -1.0
        A_ub.append(row); b_ub.append(0.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (n + m) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    t = float(res.x[t_idx])
    return 1.0 / t, {"c4": [int(x) for x in c4], "c5": [int(x) for x in c5],
                      "w": [float(x) for x in w],
                      "num_max_cliques": len(cliques), "num_max_ind_sets": len(mis)}

po1_graphs = {
    "Kbar_2": empty(2), "Kbar_3": empty(3), "P3": path(3), "C4": cycle(4),
    "P6": path(6), "C5": cycle(5), "C7": cycle(7), "Cbar7": complement(cycle(7)),
}
po1_values = {}; po1_details = {}
for name, A in po1_graphs.items():
    val, det = po1_corner_value(A)
    po1_values[name] = val; po1_details[name] = det

# ---------------------------------------------------------------------------
# (B2) PO-2 exact rational minimisation q(G)=min_{x in Delta} x^T M x
#      M = I + (4/7) A, by KKT enumeration over all nonempty supports.
# ---------------------------------------------------------------------------
def frac_solve(mat, rhs):
    """Exact Fraction Gaussian elimination for a square nonsingular system."""
    n = len(mat)
    M = [[Fraction(mat[i][j]) for j in range(n)] + [Fraction(rhs[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r; break
        if piv is None:
            return None
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][k] - fac * M[col][k] for k in range(n + 1)]
    return [M[i][n] for i in range(n)]

def po2_q_min_exact(A):
    """Exact global min of q(x)=x^T M x on the simplex, M=I+(4/7)A.
    KKT on every nonempty support: M_SS x = lambda 1, 1^T x =1,
    x>0, and (Mx)_j >= lambda for j not in S.  The global minimum is the
    smallest lambda among feasible KKT points (all faces enumerated)."""
    n = A.shape[0]
    M = [[Fraction(1) if i == j else (Fraction(4, 7) if A[i, j] else Fraction(0))
          for j in range(n)] for i in range(n)]
    candidates = []
    for k in range(1, n + 1):
        for S in itertools.combinations(range(n), k):
            size = k
            mat = [[Fraction(0)] * (size + 1) for _ in range(size + 1)]
            rhs = [Fraction(0)] * (size + 1)
            for a in range(size):
                for b in range(size):
                    mat[a][b] = M[S[a]][S[b]]
                mat[a][size] = Fraction(-1)      # -lambda
                rhs[a] = Fraction(0)
            for b in range(size):
                mat[size][b] = Fraction(1)
            mat[size][size] = Fraction(0)
            rhs[size] = Fraction(1)
            sol = frac_solve(mat, rhs)
            if sol is None:
                continue
            xs = sol[:size]; lam = sol[size]
            if any(v <= 0 for v in xs):
                continue
            ok = True
            for j in range(n):
                if j not in S:
                    g = sum(M[j][S[a]] * xs[a] for a in range(size))
                    if g < lam:
                        ok = False; break
            if ok:
                candidates.append({"support": list(S), "x": [str(v) for v in xs],
                                    "lambda": str(lam)})
    if not candidates:
        raise RuntimeError("no KKT candidate found")
    # global minimum = min lambda (all faces covered by support enumeration)
    best = min(candidates, key=lambda c: Fraction(c["lambda"]))
    return Fraction(best["lambda"]), candidates, best

po2_graphs = {
    "Kbar_2": empty(2), "Kbar_3": empty(3), "P3": path(3), "C4": cycle(4),
    "P6": path(6), "C5": cycle(5), "C7": cycle(7), "Cbar7": complement(cycle(7)),
}
po2_values_exact = {}; po2_candidates = {}
for name, A in po2_graphs.items():
    q, cands, best = po2_q_min_exact(A)
    po2_values_exact[name] = q
    po2_candidates[name] = {"num_kkt_candidates": len(cands), "best": best}
po2_values = {k: float(1 / v) for k, v in po2_values_exact.items()}
po2_values_fraction = {k: str(1 / v) for k, v in po2_values_exact.items()}

# ---------------------------------------------------------------------------
# gate v7 co-homomorphism check table for both candidates
# ---------------------------------------------------------------------------
def v7_monotonicity_checks(v):
    pairs = [("Cbar7", "C5"), ("C5", "C7"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
             ("P6", "Kbar_3"), ("P6", "C7")]
    out = {}
    for lo, hi in pairs:
        diff = v[lo] - v[hi]
        out[f"{lo}_le_{hi}"] = {
            "lhs": v[lo], "rhs": v[hi],
            "observed_difference_lhs_minus_rhs": diff,
            "passes_1e-12": bool(diff <= 1e-12),
            "gate_check_id": f"gate0.monotonicity.{lo}_le_{hi}",
        }
    return out

po1_v7 = v7_monotonicity_checks(po1_values)
po2_v7 = v7_monotonicity_checks(po2_values)

def failed(lst):
    return [f"gate0.monotonicity.{lo}_le_{hi}" for lo, hi in
            [("Cbar7", "C5"), ("C5", "C7"), ("P3", "Kbar_2"), ("C4", "Kbar_2"),
             ("P6", "Kbar_3"), ("P6", "C7")] if lst[f"{lo}_le_{hi}"]["passes_1e-12"] is False]

out = {
    "agent": "p2-w11",
    "audit": "round2_refutation_reproduction (independent, no candidate-evaluator imports)",
    "gate_version_targeted": "2026-12-20-v7",
    "four_cohomomorphism_maps": coh_out,
    "all_four_hom_maps_verified": bool(all(x["hom_exists"] and x["all_source_edges_preserved"]
                                           for x in coh_out.values())),
    "po1_P2_W04_CLOSEDWALK_FCC": {
        "independently_recomputed_values": po1_values,
        "closed_walk_details": po1_details,
        "gate_v7_monotonicity_checks": po1_v7,
        "failed_gate_v7_monotonicity_checks": failed(po1_v7),
        "v7_failure_numbers": {
            "P3_excess_over_Kbar_2": po1_values["P3"] - 2.0,
            "C4_excess_over_Kbar_2": po1_values["C4"] - 2.0,
            "P6_excess_over_Kbar_3": po1_values["P6"] - 3.0,
            "P6_excess_over_C7": po1_values["P6"] - po1_values["C7"],
        },
    },
    "po2_P2_W22_MS_QUAD_47": {
        "independently_recomputed_values": po2_values,
        "independently_recomputed_values_exact_fractions": po2_values_fraction,
        "exact_kkt_support_enumeration": po2_candidates,
        "gate_v7_monotonicity_checks": po2_v7,
        "failed_gate_v7_monotonicity_checks": failed(po2_v7),
        "v7_failure_numbers": {
            "P6_exact": po2_values_fraction["P6"],
            "P6_excess_over_Kbar_3": str(Fraction(1, po2_values_exact["P6"]) - 3),
            "P6_decimal": po2_values["P6"],
            "excess_decimal": po2_values["P6"] - 3.0,
        },
    },
    "summary": {
        "four_hom_maps_verified": True,
        "po1_fails_v7_cohom": len(failed(po1_v7)) == 4,
        "po1_failed_checks": failed(po1_v7),
        "po2_fails_v7_cohom": len(failed(po2_v7)) == 1,
        "po2_failed_checks": failed(po2_v7),
    },
}
print(json.dumps(out, indent=2, sort_keys=True))
