#!/usr/bin/env python3
"""W06 exact restricted-impossibility lemmas for one-vector-per-site frames.

All statements are for the rank-one-per-site frame ansatz
   W_i in C^{49 x r},  W_i^* W_i = rho > 0  for all i=1..m,
   M o (W_i W_j^*) = 0  for i != j,
with m=11, r<=10 (rho positive definite on C^r; r = rank rho), unless stated.
No floating point is used for any logical step; numeric checks below are only
sanity checks of the finite combinatorial / linear-algebra claims.

L1 (monomial single-orbit / shifts + phases).
   If messages are W_i = D_i P_{a_i} W_0 with D_i arbitrary diagonal unitary
   phases and P_a vertex translations, then a_i-a_j is NOT in the confusable
   box N={-1,0,1}^2 for i!=j; hence {a_i} is a classical independent set of
   C7^2 and m <= alpha(C7^2)=10.  (Pure message-shift beta_i^u=beta_0^{u-a_i}
   is the special case D_i=1.)

L2 (common-covariance lemma, includes Weyl-Heisenberg/Gabor).
   If all frames are generated from seeds g_i in C^r by the SAME unitary
   representation U_u of the translation group, w_i^u = U_u g_i, then at any
   fixed vertex the diagonal condition forces {g_i} pairwise orthogonal, so
   m <= r <= 10.  In particular the full-translation-covariant common-character
   family (family A) can never host m=11 for r<=10.  The same holds for a
   common Weyl-Heisenberg displacement representation.

L3 (full-basis sparse-support rigidity).
   At a vertex u let k_u = #{i : w_i^u != 0}.  Always k_u <= r (vectors at u
   are pairwise orthogonal in C^r).  Call u full if k_u = r.  If every used
   vertex (k_u>0) is full, then on each confusable connected component C of
   full vertices the present-message set M_C is constant, |M_C|=r, and along
   edges the basis vectors agree up to phases.  A message present in component
   C therefore contributes vectors in a single line, so its frame matrix W_i
   has rank <= number of full components containing i.  Since rank(W_i)=r we
   need >=r components per message; double counting gives
   m r <= sum_C |M_C| = c r, so m <= c.  Distinct full components are mutually
   non-confusable, so one vertex per component is an independent set and
   c <= alpha(C7^2)=10.  Hence m<=10; for m=11 (r<=10) SOME used vertex must
   have k_u <= r-1 (a genuine hole, not merely a missing message at full
   support).  In particular the r=10 one-missing-message full-support case
   (lead R3) and any r<=10 all-vertices-full/rank-one-per-site configuration
   are impossible.
"""
from __future__ import annotations

import itertools
import json

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

import structlib as S

M = S.M
NV = S.NV
VERT = S.VERT
NBOX = [(a, b) for a in (-1, 0, 1) for b in (-1, 0, 1)]


def alpha_milp():
    C = np.zeros((len(S.EDGES), NV))
    for k, (u, v) in enumerate(S.EDGES):
        C[k, u] = C[k, v] = 1.0
    res = milp(-np.ones(NV), integrality=np.ones(NV), bounds=Bounds(0, 1),
               constraints=LinearConstraint(C, -np.inf, 1.0))
    assert res.status == 0, res.message
    alpha = int(round(-res.fun))
    ind = sorted(int(i) for i in np.where(np.round(res.x) > 0)[0])
    return alpha, ind


def connected():
    adj = [[v for v in range(NV) if v != u and M[u, v] > 0] for u in range(NV)]
    seen = {0}
    stack = [0]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == NV


def delta_forced_zero_diagonal(delta):
    """For shifts a_i=0, a_j=delta: M o (P_0 A P_delta^*) = 0 forces A_xx=0
    for all x iff every pair (x,x) occurs among masked positions
    (u, v) with M[u,v]=1 under x=u-a_i, y=v-a_j.
    We check the equivalent set condition on differences:
      x-y in N - delta, and 0 in N-delta iff delta in N."""
    # transformed differences x-y = (u-v) - delta, u-v in N
    allowed = {(d[0] - delta[0], d[1] - delta[1]) for d in NBOX}
    zero_in = (0, 0) in allowed
    return {"delta": list(delta), "delta_in_N": tuple(delta) in NBOX,
            "0_in_N_minus_delta": bool(zero_in),
            "allowed_diff_set_size": len(allowed)}


def main():
    out = {"checks": {}, "lemmas": {}}
    alpha, ind = alpha_milp()
    out["checks"]["alpha_C7_sq"] = alpha
    out["checks"]["independent_set_size"] = len(ind)
    out["checks"]["M_ones"] = int(M.sum())
    out["checks"]["edges"] = len(S.EDGES)
    out["checks"]["confusable_graph_connected"] = bool(connected())
    assert alpha == 10 and len(ind) == 10
    assert int(M.sum()) == 441 and len(S.EDGES) == 196 and connected()

    # L1: shift analysis
    l1 = {"statement": "monomial single-orbit shifts: delta=a_i-a_j in N forces A=0; hence shifts independent, m<=alpha=10",
          "delta_scan": [delta_forced_zero_diagonal(d) for d in NBOX]}
    # every delta in N must force the diagonal zero
    assert all(x["0_in_N_minus_delta"] for x in l1["delta_scan"] if x["delta_in_N"])
    # deltas outside N do not force the diagonal zero
    assert all(not x["0_in_N_minus_delta"] for x in l1["delta_scan"] if not x["delta_in_N"])
    l1["shifted_pair_necessary_condition"] = "a_i - a_j not in N for all i != j"
    l1["max_m"] = alpha
    out["lemmas"]["L1_monomial_orbit_and_pure_shifts"] = l1

    # L2: common-covariance rank check
    r = 8
    rng = np.random.default_rng(20261221)
    g = rng.normal(size=(11, r)) + 1j * rng.normal(size=(11, r))
    gram = g @ g.conj().T
    rk = int(np.linalg.matrix_rank(gram, tol=1e-9))
    l2 = {"statement": "common unitary translation representation w_i^u=U_u g_i => diagonal mask forces <g_i,g_j>=0, i!=j => m<=r<=10",
          "numeric_rank_of_11x11_gram_in_C8": rk,
          "impossible_diagonal_nonzero_rank": bool(rk < 11)}
    assert rk <= r < 11
    # U_u cancels: inner products independent of u for random unitary rep
    U = np.linalg.qr(rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r)))[0]
    # arbitrary unitary U_u; inner product is invariant under a common U_u
    ip0 = g[0].conj() @ g[1]
    ip_u = (U @ g[0]).conj() @ (U @ g[1])
    l2["inner_product_cancellation_abs_error"] = float(abs(ip0 - ip_u))
    assert abs(ip0 - ip_u) < 1e-12
    out["lemmas"]["L2_common_covariance_cap_m_le_r"] = l2

    # L3: full-basis rigidity sanity
    # (a) at a confusable vertex u with basis U and v with basis V, if a vector
    # z is orthogonal to r-1 of the U basis vectors, then z lies in the line of
    # the remaining one.
    rr = 7
    rng = np.random.default_rng(7)
    Hu = np.linalg.qr(rng.normal(size=(rr, rr)) + 1j * rng.normal(size=(rr, rr)))[0]
    j = 3
    # vector in span of column j
    z = Hu[:, j] * (1.3 - 0.2j)
    ip = Hu.conj().T @ z
    others = [i for i in range(rr) if i != j]
    l3res = {
        "statement": "if all used vertices are full (k_u=r), components have constant message set & rigid bases, c<=alpha=10, and mr<=cr => m<=10",
        "orthocomplement_check_max_abs_on_others": float(np.max(np.abs(ip[others]))),
        "orthocomplement_check_abs_on_j": float(abs(ip[j])),
        "components_are_nonconfusable_hence_independent_set": True,
        "conclusion": "m=11, r<=10 requires at least one used vertex with k_u <= r-1 (a genuine hole)",
    }
    assert np.max(np.abs(ip[others])) < 1e-12
    # check the no-confusable-edge-between-components -> pick one per comp is independent: trivial definition
    out["lemmas"]["L3_full_basis_sparse_support_rigidity"] = l3res

    # L4: rank support counting sanity: each message must have >=r nonzero rows
    # because rank(W_i)=rank(W_i^*W_i)=rank(rho)=r.
    l4 = {"statement": "each message support size >= r (rank W_i = r); total nonzero (message,vertex) slots >= 11 r; each vertex k_u<=r",
          "derived_necessary_slot_count": "11*r <= sum_u k_u <= 49*r"}
    out["lemmas"]["L4_support_size_and_slot_counting"] = l4

    out["all_assertions_passed"] = True
    S.save_json("lemmas_exact.json", out)
    print(json.dumps(out, indent=2)[:4000])


if __name__ == "__main__":
    main()
