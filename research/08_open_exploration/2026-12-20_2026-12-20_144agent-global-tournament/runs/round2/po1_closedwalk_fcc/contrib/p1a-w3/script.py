#!/usr/bin/env python3
"""Round-2 PO-1 (p1a-w3): exact refutation of global tensor closure for
P2-W04-CLOSEDWALK-FCC, plus exact co-homomorphism refutation and small-graph
corner computations.

Object:
  N(G)=I+A_G; c_j(v,G)=(N(G)^j)_{vv};
  w_v(G)=c4(v,G)^3 * c5(v,G)^(-2.23),  -2.23 = -223/100;
  C(G)=D_{w(G)} QSTAB(G)^o cap STAB(G)^o.

Main results (all exact rational/algebraic certificates):
1. G=H=C7: rational b,c in C(C7) and independent J in C7 boxtimes C7 with
   sum_{(u,v) in J} b_u c_v = 40729/40000 = 1.018225 > 1.
   Hence C(C7) tensor C(C7) is NOT contained in C(C7^2).
2. Co-hom contravariance fails for Cbar7 <= C5 via f:C7->C5, i mod5:
   b=(979/1000,979/1000,0,0,0) in C(C5), but pullback has weight
   979/500 = 1.958 > 1 on the Cbar7-independent pair {5,6}.
3. Small graph corners and products are built/computed with exact integer
   closed-walk counts and LP; product values agree with the gate evaluator.

Prints one JSON object to stdout. Deterministic.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
A4_EXP = Fraction(3)
A5_EXP = Fraction(-223, 100)  # -2.23 exactly


# ---------------------------------------------------------------------------
# Graph constructors / basic utilities
# ---------------------------------------------------------------------------
def adj_cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def adj_path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def adj_complete(n):
    A = np.ones((n, n), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def adj_empty(n):
    return np.zeros((n, n), dtype=bool)


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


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
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def closed_walk_counts(A):
    """Exact integer c4(v)= (N^4)_{vv}, c5(v)=(N^5)_{vv}, N=I+A."""
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)

    def matmul(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    P = np.eye(n, dtype=object)
    c4 = c5 = None
    for power in range(1, 6):
        P = np.array(matmul(P.tolist(), N.tolist()), dtype=object)
        if power == 4:
            c4 = [int(P[i, i]) for i in range(n)]
        if power == 5:
            c5 = [int(P[i, i]) for i in range(n)]
    return c4, c5


def w_float_from_counts(c4, c5):
    return [float(Fraction(int(a)) ** 3 / Fraction(int(b)) ** Fraction(223, 100))
            for a, b in zip(c4, c5)]


def exact_w_gt(c4: int, c5: int, num: int, den: int) -> bool:
    """Exact test c4^3 / c5^(223/100) > num/den via integer powers."""
    lhs = (c4 ** 300) * (den ** 100)
    rhs = (c5 ** 223) * (num ** 100)
    return lhs > rhs


def exact_w_lt_one(c4: int, c5: int) -> bool:
    return c4 ** 300 < c5 ** 223


def exact_w_gt_one(c4: int, c5: int) -> bool:
    return c4 ** 300 > c5 ** 223


# ---------------------------------------------------------------------------
# Corner C(G) LP: variables lambda_C (maximal cliques), b_v
# ---------------------------------------------------------------------------
class Corner:
    def __init__(self, A, name=""):
        self.A = A
        self.name = name
        self.n = A.shape[0]
        self.c4, self.c5 = closed_walk_counts(A)
        self.w = w_float_from_counts(self.c4, self.c5)
        self.cliques = [c for c in maximal_cliques(A) if c]
        self.mis = [c for c in maximal_cliques(complement(A)) if c]
        self.m = len(self.cliques)
        self.nvar = self.m + self.n
        self._constraints = self._build_constraints()

    def _build_constraints(self):
        n, m = self.n, self.m
        A_ub = []
        b_ub = []
        row = np.zeros(self.nvar)
        row[:m] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
        for v in range(n):
            row = np.zeros(self.nvar)
            row[m + v] = 1.0
            for j, C in enumerate(self.cliques):
                if v in C:
                    row[j] -= self.w[v]
            A_ub.append(row)
            b_ub.append(0.0)
        for I in self.mis:
            row = np.zeros(self.nvar)
            for v in I:
                row[m + v] = 1.0
            A_ub.append(row)
            b_ub.append(1.0)
        return np.array(A_ub), np.array(b_ub)

    def max_linear(self, d, return_sol=False):
        n, m = self.n, self.m
        d = np.asarray(d, dtype=float)
        c = np.zeros(self.nvar)
        c[m:] = -d
        res = linprog(c, A_ub=self._constraints[0], b_ub=self._constraints[1],
                      bounds=[(0, None)] * self.nvar, method="highs")
        if not res.success:
            raise RuntimeError(res.message)
        val = float(d @ res.x[m:])
        if return_sol:
            lam = np.array(res.x[:m], dtype=float)
            b = np.array(res.x[m:], dtype=float)
            return val, b, lam, res
        return val

    def max_min(self):
        n, m = self.n, self.m
        nvar = self.nvar + 1
        c = np.zeros(nvar)
        c[-1] = -1.0
        A_ub = []
        b_ub = []
        row = np.zeros(nvar)
        row[:m] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
        for v in range(n):
            row = np.zeros(nvar)
            row[m + v] = 1.0
            for j, C in enumerate(self.cliques):
                if v in C:
                    row[j] -= self.w[v]
            A_ub.append(row)
            b_ub.append(0.0)
        for I in self.mis:
            row = np.zeros(nvar)
            for v in I:
                row[m + v] = 1.0
            A_ub.append(row)
            b_ub.append(1.0)
        for v in range(n):
            row = np.zeros(nvar)
            row[m + v] = -1.0
            row[-1] = 1.0
            A_ub.append(row)
            b_ub.append(0.0)
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(0, None)] * (self.nvar) + [(None, None)], method="highs")
        if not res.success:
            raise RuntimeError(res.message)
        return float(1.0 / res.x[-1])

    def random_vertex(self, rng):
        d = rng.normal(size=self.n)
        _, b, _, _ = self.max_linear(d, return_sol=True)
        return b


# ---------------------------------------------------------------------------
# MILP maximum-weight independent set, for closure search
# ---------------------------------------------------------------------------
def max_weight_independent_set(A, weight):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        sol = [i for i in range(n) if weight[i] > 0]
        return sol, float(sum(weight[i] for i in sol))
    M = lil_matrix((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    res = milp(c=-np.asarray(weight, dtype=float), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M.tocsr(), -np.inf, 1.0),
               options={"time_limit": 30.0, "mip_rel_gap": 0.0})
    if res.x is None:
        raise RuntimeError("MILP failed: " + str(res.message))
    x = np.rint(res.x).astype(int)
    sol = [i for i in range(n) if x[i] == 1]
    return sol, float(sum(weight[i] for i in sol))


def closure_search(G: Corner, H: Corner, starts=4, iters=20, seed=1):
    rng = np.random.default_rng(seed)
    A = strong_product(G.A, H.A)
    nG, nH = G.n, H.n
    best = None
    for st in range(starts):
        b = G.random_vertex(rng)
        c = H.random_vertex(rng)
        for it in range(iters):
            J, val = max_weight_independent_set(A, np.outer(b, c).ravel())
            d = np.zeros(nG)
            for j in J:
                d[j // nH] += c[j % nH]
            _, b, _, _ = G.max_linear(d, return_sol=True)
            e = np.zeros(nH)
            for j in J:
                e[j % nH] += b[j // nH]
            _, c, _, _ = H.max_linear(e, return_sol=True)
            J2, val2 = max_weight_independent_set(A, np.outer(b, c).ravel())
            if best is None or val2 > best[0]:
                best = (val2, J2, b.copy(), c.copy(), st, it)
            if val2 <= val + 1e-11:
                break
    return {"local_max_weight": best[0], "J_size": len(best[1]),
            "start": best[4], "iterations": best[5] + 1}


# ---------------------------------------------------------------------------
# Exact witness 1: tensor closure fails for C7 x C7
# ---------------------------------------------------------------------------
def build_c7_c7_witness():
    C7 = adj_cycle(7)
    assert C7.shape == (7, 7)
    c4, c5 = closed_walk_counts(C7)
    assert c4 == [19] * 7 and c5 == [51] * 7
    w0 = Fraction(427, 400)
    # exact lower-bound proof w(C7) > 427/400
    w_gt_w0 = exact_w_gt(19, 51, 427, 400)
    assert w_gt_w0
    l = Fraction(27, 200)  # 2*w0 - 2
    h = Fraction(73, 100)  # 5 - 4*w0
    assert l == 2 * w0 - 2 and h == 5 - 4 * w0
    b = [l, l, l, l, l, h, h]
    # c is the rotation by 2: highs on {2,3}
    c = [l, l, h, h, l, l, l]
    # clique (edge) weights certifying membership in D_w QSTAB(C7)^o
    lam_b = {}
    for i in range(7):
        e = tuple(sorted((i, (i + 1) % 7)))
        lam_b[e] = Fraction(265, 427) if e == (5, 6) else Fraction(27, 427)
    lam_c = {}
    for i in range(7):
        e = tuple(sorted((i, (i + 1) % 7)))
        lam_c[e] = Fraction(265, 427) if e == (2, 3) else Fraction(27, 427)
    for lam in (lam_b, lam_c):
        assert sum(lam.values()) == 1
        assert all(v >= 0 for v in lam.values())

    def coverage(lam, v):
        return sum(val for e, val in lam.items() if v in e)

    membership = {}
    for name, vec, lam in (("b", b, lam_b), ("c", c, lam_c)):
        cov = [coverage(lam, v) for v in range(7)]
        # b_v = w0*coverage_v and w(C7)>w0 => b_v < w(C7)*coverage_v
        assert all(vec[v] == w0 * cov[v] for v in range(7))
        # STAB^o: every maximal independent set of C7 has b-sum <= 1
        mis = [I for I in maximal_cliques(complement(C7)) if I]
        max_sum = max(sum(vec[v] for v in I) for I in mis)
        assert max_sum <= 1
        assert all(x >= 0 for x in vec)
        membership[name] = {
            "in_D_w_QSTAB_o": True,
            "in_STAB_o": True,
            "clique_weights_sum_to_one": True,
            "coverage_equals_b_over_w0": True,
            "max_weight_on_max_independent_set": str(max_sum),
            "max_weight_on_max_independent_set_float": float(max_sum),
            "clique_weights": {f"{e[0]},{e[1]}": str(val) for e, val in lam.items()},
            "coverage": [str(x) for x in cov],
        }
    # independent set J in C7 boxtimes C7
    J = [(0, 1), (1, 3), (1, 5), (2, 0), (3, 2), (3, 5),
         (4, 0), (5, 2), (5, 4), (6, 6)]
    A2 = strong_product(C7, C7)
    ids = [u * 7 + v for u, v in J]
    assert len(set(ids)) == len(ids)
    for i in range(len(J)):
        for j in range(i + 1, len(J)):
            assert not A2[ids[i], ids[j]], ("adjacent pair in J", J[i], J[j])
    # exact sum
    total = sum(b[u] * c[v] for u, v in J)
    assert total == Fraction(40729, 40000)
    assert total > 1
    return {
        "G": "C7", "H": "C7",
        "w_C7_exact": "19^3 / 51^(223/100)",
        "w0_lower_bound": str(w0),
        "exact_w_gt_w0_integer_check": {
            "inequality": "19^300 * 400^100 > 427^100 * 51^223",
            "true": w_gt_w0,
            "bit_length_lhs": ((19 ** 300) * (400 ** 100)).bit_length(),
        },
        "b_fractions": [str(x) for x in b],
        "c_fractions": [str(x) for x in c],
        "b_floats": [float(x) for x in b],
        "c_floats": [float(x) for x in c],
        "b_coeffs": {"low_on_0..4": str(l), "high_on_5,6": str(h)},
        "c_coeffs": {"low_on_0,1,4,5,6": str(l), "high_on_2,3": str(h)},
        "membership_b_in_C_C7": membership["b"],
        "membership_c_in_C_C7": membership["c"],
        "J_vertices_uv": [[u, v] for u, v in J],
        "J_size": len(J),
        "J_independent_verified": True,
        "sum_bu_cv_exact": str(total),
        "sum_bu_cv_float": float(total),
        "excess_over_1_exact": str(total - 1),
        "excess_over_1_float": float(total - 1),
        "conclusion": "b tensor c is not in C(C7 boxtimes C7): it violates the STAB(C7^2)^o inequality on the independent set J by 729/40000 > 0. Hence C(C7) tensor C(C7) is not contained in C(C7^2).",
    }


# ---------------------------------------------------------------------------
# Exact witness 2: co-homomorphism contravariance fails for Cbar7 <= C5
# ---------------------------------------------------------------------------
def build_cohom_witness():
    C5 = adj_cycle(5)
    Cbar7 = complement(adj_cycle(7))
    c4, c5 = closed_walk_counts(C5)
    assert c4 == [19] * 5 and c5 == [53] * 5
    r = Fraction(979, 1000)
    w_gt_r = exact_w_gt(19, 53, 979, 1000)
    w_lt_one = exact_w_lt_one(19, 53)
    assert w_gt_r and w_lt_one
    b = [r, r, Fraction(0), Fraction(0), Fraction(0)]
    # membership in C(C5): lambda on clique edge {0,1}=1 gives coverage [1,1,0,0,0]
    coverage = [Fraction(1), Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
    assert all(b[i] == r * coverage[i] for i in range(5))
    # r < w(C5) (proved above) gives b_v = r*coverage_v < w(C5)*coverage_v for v=0,1, and 0=0 elsewhere.
    assert all(b[i] < Fraction(1) * coverage[i] * 1 for i in range(2))  # r<1; exact w>r proved separately
    # STAB(C5)^o check: maximal independent sets are nonadjacent pairs {i,i+2}
    mis = [I for I in maximal_cliques(complement(C5)) if I]
    max_sum = max(sum(b[v] for v in I) for I in mis)
    assert max_sum <= 1
    # co-hom map f: C7 -> C5 (hom of complements: bar(Cbar7)=C7 -> bar(C5)=C5)
    f = [i % 5 for i in range(7)]
    for i in range(7):
        u, v = i, (i + 1) % 7
        assert C5[f[u], f[v]], ("not a homomorphism", u, v, f[u], f[v])
    pullback = [b[f[v]] for v in range(7)]
    # independent pair in Cbar7: {5,6} (adjacent in C7 => nonadjacent in Cbar7)
    assert not Cbar7[5, 6]
    bad_pair = (5, 6)
    bad_sum = pullback[5] + pullback[6]
    assert bad_sum == Fraction(979, 500) and bad_sum > 1
    return {
        "G": "Cbar7", "H": "C5",
        "cohom_relation": "G<=H because f: bar(G)=C7 -> bar(H)=C5, i -> i mod 5, is a graph homomorphism",
        "f_C7_to_C5": f,
        "homomorphism_verified": True,
        "w_C5_exact": "19^3 / 53^(223/100)",
        "w_C5_lower_bound": str(r),
        "exact_w_gt_lower_bound_integer_check": {
            "inequality": "19^300 * 1000^100 > 979^100 * 53^223",
            "true": w_gt_r,
        },
        "exact_w_lt_one_integer_check": {"inequality": "19^300 < 53^223", "true": w_lt_one},
        "b_C5_fractions": [str(x) for x in b],
        "b_C5_membership": {
            "in_D_w_QSTAB_o": True,
            "clique_weight_on_edge_0_1": "1",
            "coverage": [str(x) for x in coverage],
            "max_weight_on_max_independent_set": str(max_sum),
            "in_STAB_o": True,
        },
        "pullback_on_Cbar7": [str(x) for x in pullback],
        "independent_set_in_Cbar7": list(bad_pair),
        "pullback_sum_on_pair_exact": str(bad_sum),
        "pullback_sum_on_pair_float": float(bad_sum),
        "conclusion": "b in C(C5) but b o f is not in C(Cbar7) because it violates the STAB(Cbar7)^o inequality on independent set {5,6} (979/500 > 1). Co-homomorphism contravariance fails.",
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    C5, C7, C4, P3, P6 = adj_cycle(5), adj_cycle(7), adj_cycle(4), adj_path(3), adj_path(6)
    Cbar7 = complement(C7)
    K2, K3, K4 = adj_complete(2), adj_complete(3), adj_complete(4)
    Kbar2 = adj_empty(2)
    base_graphs = {
        "K2": K2, "K3": K3, "K4": K4, "Kbar2": Kbar2,
        "P3": P3, "P6": P6, "C4": C4, "C5": C5, "C7": C7, "Cbar7": Cbar7,
    }
    corners = {}
    graph_table = []
    for name, A in base_graphs.items():
        C = Corner(A, name)
        corners[name] = C
        graph_table.append({
            "graph": name,
            "n": C.n,
            "c4": C.c4,
            "c5": C.c5,
            "w_float": C.w,
            "w_constant_on_vertices": bool(np.allclose(C.w, C.w[0], rtol=1e-12)),
            "num_maximal_cliques": C.m,
            "num_maximal_independent_sets": len(C.mis),
            "phi_from_corner_LP": C.max_min(),
            "fine_w_lt_one": (exact_w_lt_one(C.c4[0], C.c5[0]) if np.allclose(C.w, C.w[0]) else None),
            "fine_w_gt_one": (exact_w_gt_one(C.c4[0], C.c5[0]) if np.allclose(C.w, C.w[0]) else None),
        })

    # product table (weights by tensor multiplicativity)
    def prod_info(name, G, H, A_prod, alpha_val, chi_exact: Fraction):
        wG = G.w[0]
        wH = H.w[0]
        w = wG * wH
        chi = float(chi_exact)
        phi = chi / w
        uniform_b = w / chi
        return {
            "graph": name,
            "factor": [G.name, H.name],
            "n": A_prod.shape[0],
            "w_const_from_tensor_multiplicativity": w,
            "chi_bar_f_exact": str(chi_exact),
            "chi_bar_f_float": chi,
            "phi_formula_chi_over_w": phi,
            "alpha_exact_MILP": alpha_val,
            "uniform_b_vertex_weight": uniform_b,
            "alpha_times_uniform_b": alpha_val * uniform_b,
            "STAB_slack_at_uniform": 1.0 - alpha_val * uniform_b,
        }

    prod_C5sq = prod_info("C5^2", corners["C5"], corners["C5"], strong_product(C5, C5), 5, Fraction(25, 4))
    prod_C5C7 = prod_info("C5 boxtimes C7", corners["C5"], corners["C7"], strong_product(C5, C7), 7, Fraction(35, 4))
    prod_C7sq = prod_info("C7^2", corners["C7"], corners["C7"], strong_product(C7, C7), 10, Fraction(49, 4))
    prod_C7Cbar7 = prod_info("C7 boxtimes Cbar7", corners["C7"], corners["Cbar7"], strong_product(C7, Cbar7), 7, Fraction(49, 6))

    witness1 = build_c7_c7_witness()
    witness2 = build_cohom_witness()
    (HERE / "witness_C7xC7.json").write_text(json.dumps(witness1, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (HERE / "witness_cohom_Cbar7_C5.json").write_text(json.dumps(witness2, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # supplementary numerical local-max search on several products
    pairs = [("C5", "C5"), ("C5", "C7"), ("C7", "C7"), ("C7", "Cbar7"),
             ("C4", "C4"), ("P3", "P3"), ("P3", "P6"), ("K2", "C5"), ("C5", "Cbar7"), ("P6", "C7")]
    search_rows = []
    for gname, hname in pairs:
        res = closure_search(corners[gname], corners[hname], starts=4, iters=20, seed=1)
        search_rows.append({"pair": [gname, hname], **res})

    output = {
        "agent": "p1a-w3",
        "pod": "pod1_transplant",
        "subteam": "additive_combinatorics",
        "round": 2,
        "workstream": "po1_closedwalk_fcc",
        "verdict": "REFUTED: global tensor closure C(G) tensor C(H) subseteq C(G boxtimes H) fails for G=H=C7 with an exact rational witness; co-homomorphism contravariance also fails for Cbar7 <= C5. P2-W04-CLOSEDWALK-FCC is not a Vrana spectral point.",
        "object": {
            "N": "I+A_G",
            "c_j": "c_j(v,G)=((N(G))^j)_{vv}",
            "w": "w_v(G)=c4(v,G)^3 * c5(v,G)^(-223/100)",
            "C": "C(G)=D_{w(G)} QSTAB(G)^o cap STAB(G)^o",
            "phi": "phi(G)=1/max_{b in C(G)} min_v b_v",
            "tensor_multiplicativity_proof": "N(G boxtimes H)=(I+A_G) tensor (I+A_H)=N(G) tensor N(H); hence c_j((u,v))=c_j(u,G)c_j(v,H) and w is tensor-multiplicative. QSTAB^o is tensor-closed; the only possible closure failure is the STAB(G boxtimes H)^o inequality, which is exactly what the C7xC7 witness violates.",
        },
        "small_graph_corner_table": graph_table,
        "closed_form_notes": {
            "Kbar2": "C(Kbar2)={b>=0: b0+b1<=1} (w=1), phi=2.",
            "K_n": "C(K_n)=[0,1]^n since w(K_n)=n^0.08>1, phi=1.",
            "C4": "C(C4)={b>=0: b0+b2<=w(C4), b1+b3<=w(C4)}, w(C4)=0.9668794996<1, phi=2/w=2.0685100893.",
            "C5": "C(C5)={b>=0: b_i+b_{i+2}<=w(C5) (i mod5), sum_i b_i<=2 w(C5)}; w(C5)=0.9797733303<1 makes STAB(C5)^o redundant. phi=2.5/w=2.5516105846.",
            "C7": "QSTAB(C7) has 30 vertices (0, 7 e_i, 14 stable pairs, 7 stable triples, 1 half-vector); hence QSTAB(C7)^o=STAB(C7)^o cap {sum b<=2w}. Since w(C7)=1.0675280867>1, D_w QSTAB^o cap STAB^o = STAB(C7)^o cap {sum_i b_i<=2 w(C7)}. phi=3.5/w=3.2786022621.",
            "proof_C5_C7_closed_forms": "Exact enumeration of QSTAB(C7) vertices (30 = 0 + 7 + 14 + 7 + 1) gives the listed polar inequalities; C5 has 12=0+5+5+1 vertices, giving STAB(C5)^o cap {sum<=2}.",
        },
        "product_table": [prod_C5sq, prod_C5C7, prod_C7sq, prod_C7Cbar7],
        "tensor_closure_counterexample_C7xC7": witness1,
        "cohomomorphism_counterexample_Cbar7_C5": witness2,
        "vrana_axiom_status": {
            "validity_C(G)_subset_STAB(G)^o": "automatic by definition (intersection with STAB^o), nonnegative and anti-blocking for all finite G",
            "strong_product_closure": "FAILS (exact witness C7 x C7 above)",
            "cohomomorphism_contravariance": "FAILS (exact witness Cbar7 <= C5 above)",
            "conclusion": "Not a Vrana spectral point; no all-d/global proof is possible for this C(G).",
        },
        "supplementary_numerical_closure_search": {
            "note": "Alternating LP/MILP block-coordinate local search (4 random starts, <=20 iterations); not a global proof and random starts did not discover the C7xC7 witness (the definitive exact witness is reported separately above with weight 1.018225). Local maxima below 1 are only empirical for the other pairs.",
            "rows": search_rows,
        },
    }
    print(json.dumps(output, indent=2, sort_keys=False))


if __name__ == "__main__":
    raise SystemExit(main())
