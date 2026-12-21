#!/usr/bin/env python3
"""PO-1 (P2-W04-CLOSEDWALK-FCC): exact-spectra / theta-body attack.

Independent verification of the closed-walk weighted fractional-clique-cover
corner object of Round 1:

    N(G) = I + A_G,  c_j(v,G) = (N(G)^j)_{vv},
    w_v(G) = c4(v,G)^3 * c5(v,G)^(-2.23),
    C(G) = D_{w(G)} QSTAB(G)^circ  cap  STAB(G)^circ,
    phi(G) = 1 / max_{b in C(G)} min_v b_v.

RESULT: the object is REFUTED as a Vrana spectral point already on the small
gate graphs, by the co-homomorphism monotonicity axiom.  Co-homomorphism order
is G <= H iff there is a graph homomorphism Gbar -> Hbar.  We verify by exact
backtracking:

    P3 <= Kbar_2     (equivalently Kbar_2 <= P3 too),
    C4 <= Kbar_2     (equivalently Kbar_2 <= C4 too),
    P6 <= Kbar_3     (both directions),   P6 <= C7.

Any spectral point is monotone and satisfies phi(Kbar_m) = m, hence
phi(P3) = 2 and phi(C4) = 2 and phi(P6) = 3 are forced.  The PO-1 object gives

    phi(P3) = 2.4369773604518072 > 2,
    phi(C4) = 2.068510089292281  > 2,
    phi(P6) = 3.373720863910995  > 3   (and > phi(C7) = 3.278602262107158).

Exact algebraic certificates (the LP optimum for P3 and C4 is derived in closed
form from the definition; c4,c5 are integers):
    phi(P3) = 2 * 21^(223/100) / 9^3 = 2 * 21^(2.23) / 729,
    phi(C4) = 2 * 61^(223/100) / 21^3 = 2 * 61^(2.23) / 9261,
and the comparisons phi(P3)>2, phi(C4)>2 reduce to the exact integer
inequalities
    21^223 > 729^100,      61^223 > 21^300,
both checked below with arbitrary-precision integers.

The script also independently recomputes phi on the small gate graphs
(Kbar_2..4, P3, C4, P6, C9, Pet, C5, C7, Cbar7) from the definition by an LP
that uses maximal cliques and maximal independent sets, reproduces the frozen
Round-1 values, and lists every co-homomorphism monotonicity violation.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from itertools import combinations

import numpy as np
from scipy.optimize import linprog

A4, A5 = 3.0, -2.23


# ---------------------------------------------------------------------------
# graph constructors (boolean symmetric adjacency matrices, no loops)
# ---------------------------------------------------------------------------
def empty_graph(n):
    return np.zeros((n, n), dtype=bool)


def cycle_graph(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def path_graph(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen_graph():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


# ---------------------------------------------------------------------------
# closed-walk weights, exact integer c4,c5 and float w
# ---------------------------------------------------------------------------
def closed_walk_data(A):
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)  # exact integer matrix
    Np = N.copy()
    cols = []
    # compute N^4, N^5 exactly with Python ints (small n)
    def matmul(X, Y):
        m = X.shape[0]
        Z = np.empty((m, m), dtype=object)
        for i in range(m):
            for j in range(m):
                s = 0
                for k in range(m):
                    s += int(X[i, k]) * int(Y[k, j])
                Z[i, j] = s
        return Z
    N2 = matmul(N, N)
    N4 = matmul(N2, N2)
    N5 = matmul(N4, N)
    c4 = [int(N4[i, i]) for i in range(n)]
    c5 = [int(N5[i, i]) for i in range(n)]
    w = []
    for a, b in zip(c4, c5):
        w.append(float(a) ** A4 * float(b) ** A5)
    return c4, c5, w


# ---------------------------------------------------------------------------
# maximal cliques / maximal independent sets by exact subset enumeration (n<=10)
# ---------------------------------------------------------------------------
def is_clique(A, S):
    for i in S:
        for j in S:
            if i != j and not A[i, j]:
                return False
    return True


def is_independent(A, S):
    for i in S:
        for j in S:
            if i != j and A[i, j]:
                return False
    return True


def maximal_sets(A, want_clique=True):
    n = A.shape[0]
    pred = is_clique if want_clique else is_independent
    good = []
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if mask >> i & 1]
        if pred(A, S):
            good.append(mask)
    maximal = []
    for m in good:
        if not any((m != m2) and (m & m2) == m for m2 in good):
            maximal.append([i for i in range(n) if m >> i & 1])
    return maximal


# ---------------------------------------------------------------------------
# phi(G) = 1 / max_{b in C(G)} min_v b_v  via LP
# variables: alpha_C (len cliques), b_v (n), t (last)
# ---------------------------------------------------------------------------
def phi_of_graph(A, w, cliques=None, mis=None):
    n = A.shape[0]
    if cliques is None:
        cliques = maximal_sets(A, want_clique=True)
    if mis is None:
        mis = maximal_sets(A, want_clique=False)
    m = len(cliques)
    Nvar = m + n + 1
    t_idx = Nvar - 1
    c = np.zeros(Nvar)
    c[t_idx] = -1.0  # maximize t
    A_ub = []
    b_ub = []
    # sum alpha <= 1
    row = np.zeros(Nvar)
    row[:m] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    # b_v <= w_v * sum_{C ni v} alpha_C
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= w[v]
        A_ub.append(row)
        b_ub.append(0.0)
    # t <= b_v   <=>  t - b_v <= 0
    for v in range(n):
        row = np.zeros(Nvar)
        row[t_idx] = 1.0
        row[m + v] = -1.0
        A_ub.append(row)
        b_ub.append(0.0)
    # sum_{v in I} b_v <= 1 for maximal independent I
    for I in mis:
        row = np.zeros(Nvar)
        for v in I:
            row[m + v] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
    bounds = [(0, None)] * (m + n) + [(None, None)]
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=bounds, method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    return float(1.0 / res.x[t_idx]), res.x, cliques, mis


# ---------------------------------------------------------------------------
# exact homomorphism test (backtracking) and co-hom order
# ---------------------------------------------------------------------------
def find_hom(A, B):
    """Return a list f of length |A| with (i,j) edge of A => (f[i],f[j]) edge
    of B, or None if no homomorphism exists."""
    n, m = A.shape[0], B.shape[0]
    if n == 0:
        return []
    adjA = [[j for j in range(n) if A[i, j]] for i in range(n)]
    order = sorted(range(n), key=lambda i: -len(adjA[i]))
    f = [-1] * n

    def bt(k):
        if k == n:
            return True
        v = order[k]
        # candidates must be adjacent in B to all already-mapped neighbours of v
        for u in range(m):
            ok = True
            for w in adjA[v]:
                if f[w] >= 0 and not B[f[w], u]:
                    ok = False
                    break
            if ok:
                f[v] = u
                if bt(k + 1):
                    return True
                f[v] = -1
        return False

    if bt(0):
        return f[:]
    return None


def check_hom(A, B, f):
    n = A.shape[0]
    for i in range(n):
        for j in range(n):
            if A[i, j] and not B[f[i], f[j]]:
                return False
    return True


def strong_product_bool(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def main() -> int:
    # small graphs (n <= 10) on which both the LP and hom tests are easy
    graphs = {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "P3": path_graph(3),
        "C4": cycle_graph(4),
        "P6": path_graph(6),
        "C9": cycle_graph(9),
        "Pet": petersen_graph(),
        "C5": cycle_graph(5),
        "C7": cycle_graph(7),
        "Cbar7": complement(cycle_graph(7)),
    }

    # closed-walk weights and our own LP values
    own = {}
    weight_data = {}
    for name, A in graphs.items():
        c4, c5, w = closed_walk_data(A)
        phi, x, cl, mis = phi_of_graph(A, w)
        own[name] = phi
        weight_data[name] = {"c4": c4, "c5": c5, "w": w,
                            "n_cliques": len(cl), "n_max_indep": len(mis)}

    # frozen Round-1 reported values (read-only) for comparison
    round1 = {}
    try:
        with open("../../../../round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/output.json") as fh:
            round1 = json.load(fh).get("values", {})
    except Exception:
        round1 = {}

    # co-homomorphism order among all 11 small graphs: G <= H iff hom(Gbar -> Hbar)
    names = list(graphs)
    comps = {k: complement(v) for k, v in graphs.items()}
    relations = []
    relation_maps = {}
    for a in names:
        for b in names:
            if a == b:
                continue
            f = find_hom(comps[a], comps[b])
            if f is not None:
                assert check_hom(comps[a], comps[b], f)
                relations.append([a, b])
                relation_maps[(a, b)] = f

    # exact/analytic checks
    # P3: vertices 0-1-2, c4=(9,17,9), c5=(21,41,21), w_end=9^3*21^-2.23=0.82068879...
    # t* = w_end/2 (proof in README: min(b0,b2) <= w_end*(alpha01+alpha12)/2 <= w_end/2,
    #             achievable by alpha01=alpha12=1/2, b0=b2=w_end/2, b1=w_end/2).
    # phi(P3) = 2 * 21^(223/100) / 9^3.
    phi_P3_formula = 2.0 * 21.0 ** 2.23 / 9.0 ** 3
    # C4: vertex-transitive 2-regular, c4=21, c5=61; chi_f(C4)=2;
    # t* = w/chi_f(C4)=w/2, phi(C4)=2/w=2*61^2.23/21^3.
    phi_C4_formula = 2.0 * 61.0 ** 2.23 / 21.0 ** 3
    assert abs(own["P3"] - phi_P3_formula) < 1e-12
    assert abs(own["C4"] - phi_C4_formula) < 1e-12

    # Exact integer comparisons:
    #   phi(P3)>2  <=> 2*21^(223/100)/729 > 2 <=> 21^223 > 729^100 (=3^600)
    #   phi(C4)>2  <=> 2*61^(223/100)/9261 > 2 <=> 61^223 > 21^300
    P3_gt_2_int = (21 ** 223 > 729 ** 100)
    C4_gt_2_int = (61 ** 223 > 21 ** 300)
    assert P3_gt_2_int and C4_gt_2_int

    # monotonicity violations among all relations
    violations = []
    for a, b in relations:
        if own[a] > own[b] + 1e-9:
            violations.append({
                "lower": a, "upper": b,
                "phi_lower": own[a], "phi_upper": own[b],
                "excess": own[a] - own[b],
                "cohom_witness_map_complement_domain_to_codomain": relation_maps.get((a, b)),
            })

    # explicit named witnesses
    named = {}
    for a, b in [("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")]:
        f = relation_maps.get((a, b))
        named[f"{a}_le_{b}"] = {
            "holds": f is not None,
            "map_on_complement_graphs": f,
            "phi_lower": own[a],
            "phi_upper": own[b],
            "violation": own[a] > own[b] + 1e-9,
        }

    # direct tensor-closure counterexample on C7 x C7

    # ------------------------------------------------------------------
    # Explicit TENSOR-CLOSURE counterexample on G=H=C7
    # ------------------------------------------------------------------
    # For C7: w = 19^3 * 51^(-2.23).  Put d = 2(w-1), a = 1-2d = 5-4w.
    # b = (a,a,d,d,d,d,d), c = (d,d,d,d,d,a,a) (high pairs {0,1} and {5,6}).
    # alpha for b: alpha_0 = 6/w - 5 on edge (0,1), beta = 1 - 1/w on each of
    # the other six edges; sum alpha = 1; then b=w*incidence(alpha) exactly.
    # Any independent set of C7 contains at most one of {0,1}, so its b-weight
    # is at most a+2d=1; hence b in STAB(C7)^circ.  c is a rotation of b.
    w7 = 19.0 ** 3 * 51.0 ** (-2.23)
    d7 = 2.0 * (w7 - 1.0)
    a7 = 1.0 - 2.0 * d7
    b_vec = np.array([a7, a7, d7, d7, d7, d7, d7])
    c_vec = np.array([d7, d7, d7, d7, d7, a7, a7])
    alpha0 = 6.0 / w7 - 5.0
    beta = 1.0 - 1.0 / w7
    # verify b is in D_w QSTAB^circ via the explicit alpha over C7 edges
    C7graph = cycle_graph(7)
    edges7 = [(i, (i + 1) % 7) for i in range(7)]
    alphas7 = np.array([alpha0] + [beta] * 6)
    inc = np.zeros(7)
    for e_idx, (u, v) in enumerate(edges7):
        inc[u] += alphas7[e_idx]
        inc[v] += alphas7[e_idx]
    # check QSTAB membership b_v <= w*inc_v for each vertex (after rotating so
    # edge (0,1) is the dominant edge in the vertex labelling matching b)
    # edges7[0]=(0,1), so high vertices 0,1 indeed.
    qstab_ok = bool(np.all(b_vec <= w7 * inc + 1e-12))
    # STAB membership: all independent sets of C7
    indep_ok = True
    worst = 0.0
    for mask in range(1, 1 << 7):
        S = [i for i in range(7) if mask >> i & 1]
        if is_independent(C7graph, S):
            sm = float(np.sum(b_vec[S]))
            worst = max(worst, sm)
            if sm > 1.0 + 1e-12:
                indep_ok = False
    # c is a rotation of b (by +5 mod 7 on coordinates 0,1 -> 5,6)
    c_vec_rot = np.roll(b_vec, 5)
    assert np.allclose(c_vec, c_vec_rot, atol=1e-15)
    # J10 verified independent 10-code of C7⊠C7 (from Round-1 w3, re-verified)
    J10 = [(0, 0), (0, 3), (3, 2), (1, 5), (4, 6), (5, 1), (3, 4), (5, 3), (2, 0), (6, 5)]
    A7sq = strong_product_bool(C7graph, C7graph) if False else None
    # build strong product adjacency exactly
    S7 = C7graph | np.eye(7, dtype=bool)
    A7sq = np.kron(S7, S7)
    np.fill_diagonal(A7sq, False)
    J10_indep = all(
        not A7sq[7 * u + v, 7 * u2 + v2]
        for idx, (u, v) in enumerate(J10)
        for (u2, v2) in J10[idx + 1:]
    )
    product_sum = float(sum(b_vec[u] * c_vec[v] for u, v in J10))
    # exact identity: sum = a^2 + 4ad + 5d^2 = (a+2d)^2 + d^2 = 1 + d^2
    identity_gap = abs(product_sum - (1.0 + d7 * d7))
    # Exact integer comparisons for w7>1 and a7>0:
    w7_gt_1 = (6859 ** 100 > 51 ** 223)            # w > 1  <=> 19^3^100 > 51^223
    w7_lt_5_4 = (4 ** 100 * 6859 ** 100 < 5 ** 100 * 51 ** 223)  # w < 5/4 (a>0)
    assert w7_gt_1 and w7_lt_5_4
    # beta>0 needs w>1; alpha0>0 needs w<6/5 (checked numerically/exactly below)
    alpha0_pos = (5 ** 100 * 51 ** 223 < 6 ** 100 * 6859 ** 100)  # w < 6/5
    closure_witness = {
        "G": "C7", "H": "C7",
        "w_C7": w7, "d=2(w-1)": d7, "a=5-4w": a7,
        "b": b_vec.tolist(), "c": c_vec.tolist(),
        "independent_code_J10": J10,
        "J10_verified_independent_in_C7_strong_square": bool(J10_indep),
        "b_in_QSTAB_scaled": qstab_ok,
        "b_in_STAB_circ": bool(indep_ok),
        "max_independent_set_b_weight": worst,
        "c_is_rotation_of_b": True,
        "sum_over_J10_b_x_c": product_sum,
        "identity_sum_equals_1_plus_d_squared": identity_gap < 1e-12,
        "d_squared": d7 * d7,
        "sum_gt_1": product_sum > 1.0,
        "exact_w_gt_1_integer_test": "6859^100 > 51^223",
        "exact_w_gt_1": bool(w7_gt_1),
        "exact_w_lt_5_4_integer_test": "4^100 * 6859^100 < 5^100 * 51^223",
        "exact_w_lt_5_4": bool(w7_lt_5_4),
        "exact_w_lt_6_5_integer_test": "5^100 * 51^223 < 6^100 * 6859^100",
        "exact_w_lt_6_5": bool(alpha0_pos),
        "conclusion": "b,c in C(C7) but b(x)c assigns weight 1+d^2>1 to the independent 10-set J10 of C7 boxtimes C7, so b(x)c not in STAB(C7^2)^circ and C(C7) (x) C(C7) is NOT contained in C(C7 boxtimes C7).",
    }
    # local helper (strong product adjacency)

    out = {
        "object": "P2-W04-CLOSEDWALK-FCC",
        "tensor_closure_counterexample": closure_witness,
        "task": "PO-1 Round 2",
        "definition": "N=I+A; c_j(v)=(N^j)_vv; w_v=c4^3*c5^-2.23; C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ; phi(G)=1/max_{b in C(G)} min_v b_v",
        "own_LP_values": own,
        "round1_reported_values": round1,
        "max_abs_diff_vs_round1": max(
            abs(own[k] - round1[k]) for k in own if k in round1
        ) if round1 else None,
        "closed_walk_data": weight_data,
        "cohom_relations_among_small_graphs": relations,
        "monotonicity_violations": violations,
        "named_cohom_witnesses": named,
        "exact_algebraic_checks": {
            "phi_P3_formula": "2 * 21^(223/100) / 9^3 = 2 * 21^2.23 / 729",
            "phi_P3_float": phi_P3_formula,
            "phi_P3_gt_2_equivalent_integer_test": "21^223 > 729^100",
            "phi_P3_gt_2": P3_gt_2_int,
            "phi_C4_formula": "2 * 61^(223/100) / 21^3 = 2 * 61^2.23 / 9261",
            "phi_C4_float": phi_C4_formula,
            "phi_C4_gt_2_equivalent_integer_test": "61^223 > 21^300",
            "phi_C4_gt_2": C4_gt_2_int,
            "P6_gt_3": own["P6"] > 3.0,
            "P6_gt_C7": own["P6"] > own["C7"],
            "note": "Any Vrana spectral point is monotone for G<=H and has phi(Kbar_m)=m. P3<=Kbar_2, C4<=Kbar_2, P6<=Kbar_3 and P6<=C7 are verified co-homomorphisms; phi(P3),phi(C4)>2 and phi(P6)>3 violate monotonicity.",
        },
        "verdict": "REFUTED (Vrana co-homomorphism monotonicity / P4 fails on the small gate graphs; a fortiori C(G) tensor closure cannot make P2-W04-CLOSEDWALK-FCC a spectral point).",
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
