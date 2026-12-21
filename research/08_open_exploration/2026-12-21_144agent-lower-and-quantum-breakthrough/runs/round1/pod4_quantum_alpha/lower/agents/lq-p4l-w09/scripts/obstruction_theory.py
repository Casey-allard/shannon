#!/usr/bin/env python3
"""W09 -- exact obstruction / negative-certificate theory for the
entanglement-assisted zero-error POVM problem on C7 strong-square.

Everything is CPU-only and deterministic.  The script

  (A) rebuilds the confusability graph C7 xstrong C7 from scratch and verifies
      its combinatorial counts; computes alpha(G) and alpha(G[U]) by an exact
      bitmask branch-and-bound (integer arithmetic);
  (B) computes the Lovasz theta SDP of the induced subgraph U = V \\ N[0] and
      turns the CLARABEL dual into an exact rational positive-definite
      certificate proving theta(G[U]) <= 39/4 = 9.75 < 10;
  (C) checks the linear-algebra steps in the lead's rigidity lemmas R2 (r=11,
      full support, one vector per site) and R3 (r=10, exactly ten vectors per
      site) on random orthonormal bases;
  (D) verifies rank-budget / clique-defect identities on explicit full-rank
      m=10 classical calibration codes for r=2..6;
  (E) records the rank-one-per-site vs general-PSD separation examples and the
      proof-level facts used in the README.

Run:
  CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/obstruction_theory.py
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
os.makedirs(OUT, exist_ok=True)

# ----------------------------------------------------------------------------
# (A) graph, exact independence numbers
# ----------------------------------------------------------------------------
N7 = 7
NV = 49
VERT = [(i, j) for i in range(N7) for j in range(N7)]


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
ADJ = [0] * NV
for u in range(NV):
    for v in range(NV):
        if u != v and M[u, v] > 0:
            ADJ[u] |= 1 << v
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV) if M[u, v] > 0]

CLIQUES = []
for a in range(7):
    for b in range(7):
        Q = [VERT.index(((a + da) % 7, (b + db) % 7))
             for da in (0, 1) for db in (0, 1)]
        assert all(M[u, v] > 0 for u in Q for v in Q)
        CLIQUES.append(Q)
assert len(CLIQUES) == 49
CLIQUE_MEMBERSHIP = [sum(1 for Q in CLIQUES if u in Q) for u in range(NV)]
assert all(c == 4 for c in CLIQUE_MEMBERSHIP)

assert int(M.sum()) == NV * 9 and len(EDGES) == 196

# closed neighbourhood of vertex 0; U = vertices non-confusable with 0
N0 = [v for v in range(NV) if M[0, v] > 0]
U = [v for v in range(NV) if M[0, v] == 0]
assert len(N0) == 9 and len(U) == 40


def _mis_exact(S):
    """Exact maximum independent set on the induced subgraph on vertex list S.
    Returns (size, list of global vertex ids, search nodes)."""
    S = list(S)
    n = len(S)
    A = [0] * n
    for i, v in enumerate(S):
        m = ADJ[v]
        a = 0
        for j, w in enumerate(S):
            if (m >> w) & 1:
                a |= 1 << j
        A[i] = a
    best = [0, 0]
    nodes = [0]

    def rec(cand, cur, curset):
        nodes[0] += 1
        if cur > best[0]:
            best[0], best[1] = cur, curset
        if cand == 0:
            return
        if cur + cand.bit_count() <= best[0]:
            return
        cc = cand
        pick = -1
        bestd = -1
        while cc:
            lb = cc & -cc
            i = lb.bit_length() - 1
            cc ^= lb
            d = (A[i] & cand).bit_count()
            if d > bestd:
                bestd, pick = d, i
        rec(cand & ~(A[pick] | (1 << pick)), cur + 1, curset | (1 << pick))
        rec(cand & ~(1 << pick), cur, curset)

    rec((1 << n) - 1, 0, 0)
    sol = [S[i] for i in range(n) if (best[1] >> i) & 1]
    return best[0], sol, nodes[0]


t0 = time.time()
alpha_G, indep_G, nodes_G = _mis_exact(range(NV))
alpha_U, indep_U, nodes_U = _mis_exact(U)
assert alpha_G == 10 and alpha_U == 9
assert all(M[u, v] == 0 for i, u in enumerate(indep_G) for v in indep_G[i + 1:])
assert all(M[u, v] == 0 for i, u in enumerate(indep_U) for v in indep_U[i + 1:])
assert all(M[0, u] == 0 for u in indep_U)

# ----------------------------------------------------------------------------
# (B) theta(G[U]) dual SDP + exact rational PD certificate
# ----------------------------------------------------------------------------
import cvxpy as cp  # noqa: E402


def theta_dual_certificate():
    n = len(U)
    eU = [(i, j) for i in range(n) for j in range(i + 1, n)
          if M[U[i], U[j]] > 0]
    y = cp.Variable()
    lam = cp.Variable(len(eU))
    P = y * np.eye(n) - np.ones((n, n))
    for k, (i, j) in enumerate(eU):
        E = np.zeros((n, n))
        E[i, j] = 1.0
        E[j, i] = 1.0
        P = P - lam[k] * E
    prob = cp.Problem(cp.Minimize(y), [P >> 0])
    val = prob.solve(solver=cp.CLARABEL)
    assert prob.status in ("optimal", "optimal_inaccurate")
    lam_v = np.array(lam.value)
    Y = Fraction(39, 4)
    lam_r = [Fraction(float(v)).limit_denominator(10 ** 4) for v in lam_v]
    A = [[(Y if i == j else Fraction(0)) - Fraction(1) for j in range(n)]
         for i in range(n)]
    for k, (i, j) in enumerate(eU):
        A[i][j] -= lam_r[k]
        A[j][i] -= lam_r[k]
    # exact rational positive-definiteness by symmetric elimination
    m = [row[:] for row in A]
    min_piv = None
    for k in range(n):
        p = None
        for i in range(k, n):
            if m[i][i] > 0:
                p = i
                break
        if p is None:
            return None
        if p != k:
            m[k], m[p] = m[p], m[k]
            for row in m:
                row[k], row[p] = row[p], row[k]
        piv = m[k][k]
        if min_piv is None or piv < min_piv:
            min_piv = piv
        for i in range(k + 1, n):
            f = m[i][k] / piv
            if f:
                for j in range(k + 1, n):
                    m[i][j] -= f * m[k][j]
                m[i][k] = Fraction(0)
    Af = np.array([[float(x) for x in row] for row in A])
    ev = np.linalg.eigvalsh((Af + Af.T) / 2)
    return {
        "theta_U_solver_value": float(val),
        "solver_status": str(prob.status),
        "n_vertices": n,
        "n_edges": len(eU),
        "y_rational": f"{Y.numerator}/{Y.denominator}",
        "y_value": float(Y),
        "lambda_denominator": 10 ** 4,
        "lambda_rational": [f"{x.numerator}/{x.denominator}" for x in lam_r],
        "exact_rational_positive_definite": True,
        "exact_min_pivot_float": float(min_piv),
        "float_min_eigenvalue_of_slack": float(ev.min()),
        "float_max_eigenvalue_of_slack": float(ev.max()),
        "certificate_P_sha256": hashlib.sha256(
            json.dumps([[str(x) for x in row] for row in A]).encode()).hexdigest(),
        "conclusion": "theta(G[U]) <= 39/4 = 9.75 < 10 exactly (rational dual certificate with strictly positive pivots)",
    }


theta_cert = theta_dual_certificate()
assert theta_cert is not None

# ----------------------------------------------------------------------------
# (C) R2 / R3 linear algebra checks
# ----------------------------------------------------------------------------
rng = np.random.default_rng(20261221)


def random_unitary(n):
    Z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Z)
    ph = np.diag(R) / np.abs(np.diag(R))
    return Q * ph[None, :]


r2_runs = []
for trial in range(5):
    r = 11
    Umat = random_unitary(r)
    u = [Umat[:, i] for i in range(r)]
    # for each j, solutions v orthogonal to u_i (i != j) form span(u_j)
    dims = []
    overlaps = []
    for j in range(r):
        Other = np.stack([u[i].conj() for i in range(r) if i != j], axis=0)  # 10 x 11
        # nullspace
        _, s, Vh = np.linalg.svd(Other)
        ns = Vh[10:].conj().T  # 11 x 1
        dims.append(int(ns.shape[1]))
        overlaps.append(float(abs(np.vdot(u[j], ns[:, 0]))))
    r2_runs.append({"nullspace_dim": dims, "abs_overlap_with_u_j": overlaps})
assert all(all(d == 1 for d in x["nullspace_dim"]) for x in r2_runs)
assert all(all(abs(o - 1.0) < 1e-12 for o in x["abs_overlap_with_u_j"]) for x in r2_runs)

# R3: r=10, same missing message at both sites -> shared vectors parallel
r3_runs = []
for trial in range(5):
    r = 10
    Vmat = random_unitary(r)
    S = list(range(r))  # present messages, common missing message = 10
    dims = []
    overlaps = []
    for j in S:
        Other = np.stack([Vmat[:, i].conj() for i in S if i != j], axis=0)  # 9 x 10
        _, s, Vh = np.linalg.svd(Other)
        ns = Vh[9:].conj().T
        dims.append(int(ns.shape[1]))
        overlaps.append(float(abs(np.vdot(Vmat[:, j], ns[:, 0]))))
    # different missing message: message b present at u, missing at v is
    # orthogonal to all 10 basis vectors at v => rank of 10x10 cross matrix is 10
    r3_runs.append({"nullspace_dim": dims, "abs_overlap": overlaps})
assert all(all(d == 1 for d in x["nullspace_dim"]) for x in r3_runs)
assert all(all(abs(o - 1.0) < 1e-12 for o in x["abs_overlap"]) for x in r3_runs)

# abstract frame contradiction: orthonormal e_i, positive alpha_i, alpha_i |e_i><e_i|
# equal for all i => trace rho must be both positive and zero.
e = [np.zeros(11, dtype=complex) for _ in range(11)]
for i in range(11):
    e[i][i] = 1.0
alphas = rng.uniform(0.1, 1.0, size=11)
Gm = np.array([[abs(np.vdot(e[i], e[j])) ** 2 for j in range(11)] for i in range(11)])
assert float(np.max(np.abs(Gm - np.eye(11)))) < 1e-15
r2_contradiction = {
    "orthonormal_basis_gram_error": float(np.max(np.abs(Gm - np.eye(11)))),
    "statement": "alpha_i |e_i><e_i| = rho for all i with e_i orthonormal and alpha_i>0 forces rho=0; impossible since Tr rho=1.",
}

# ----------------------------------------------------------------------------
# (D) rank budget / clique defect identities on explicit m=10 calibration codes
# ----------------------------------------------------------------------------
def classical_m10_frames(indep, r):
    m = 10
    W = np.zeros((m, NV, r), dtype=complex)
    for i in range(m):
        for j in range(r):
            W[i, indep[(i + j) % 10], j] = 1.0 / np.sqrt(r)
    return W


calib = []
for r in (2, 3, 4, 5, 6):
    W = classical_m10_frames(indep_G, r)
    rho = np.einsum("uk,ul->kl", W[0], W[0].conj())
    # frames
    fr_err = max(float(np.max(np.abs(np.einsum("uk,ul->kl", W[i], W[i].conj()) - rho)))
                 for i in range(10))
    # residual Fo
    Fo = 0.0
    for i in range(10):
        for j in range(i + 1, 10):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
    # ranks of rank-one effects: 1 when nonzero
    ranks = np.abs(W) > 1e-15
    # rank budget per vertex: number of messages present <= r
    present_per_vertex = ranks.sum(axis=(0, 2))  # (NV,)
    # per message number of nonzero sites == r
    sites_per_message = ranks.sum(axis=(1, 2))
    # clique defect identity: d(Q)=Tr(rho - sum_i B_i(Q)), total = (49-4m)Tr rho
    total_def = 0.0
    min_def = np.inf
    Trrho = float(np.real(np.trace(rho)))
    for Q in CLIQUES:
        B = sum(np.einsum("uk,ul->kl", W[i][Q], W[i][Q].conj())
                for i in range(10))
        dQ = float(np.real(np.trace(rho - B)))
        total_def += dQ
        min_def = min(min_def, dQ)
    calib.append({
        "r": r, "m": 10, "frame_error": fr_err, "Fo": Fo,
        "max_messages_present_at_a_vertex": int(present_per_vertex.max()),
        "min_messages_present_at_a_vertex": int(present_per_vertex.min()),
        "tight_vertices_rank_sum_equals_r": int((present_per_vertex == r).sum()),
        "slack_vertices_rank_sum_less_than_r": int((present_per_vertex < r).sum()),
        "sites_per_message": [int(x) for x in sites_per_message],
        "Tr_rho": Trrho,
        "sum_Q_dQ": total_def,
        "sum_Q_dQ_over_Trrho": total_def / Trrho,
        "predicted_49_minus_4m": 49 - 40,
        "min_dQ_over_Trrho": min_def / Trrho,
    })
    assert fr_err < 1e-14 and Fo < 1e-24
    assert abs(total_def / Trrho - 9.0) < 1e-12
    assert present_per_vertex.max() <= r

# ----------------------------------------------------------------------------
# (E) restricted subclass: r=2, every message uses exactly two orthogonal
#     rank-one vectors, rho = I_2.  Key line fact: for lines L,M in C^2,
#     L perp M iff M = L^perp; two distinct unordered orthogonal pairs
#     {L,L^perp}, {M,M^perp} have NO orthogonal pair across them.
# ----------------------------------------------------------------------------
def rand_line():
    z = rng.normal(size=2) + 1j * rng.normal(size=2)
    return z / np.linalg.norm(z)


line_fact_ok = True
for _ in range(200):
    L = rand_line()
    Lp = np.array([-np.conj(L[1]), np.conj(L[0])])
    # random different line not in {L,Lp}
    while True:
        Mv = rand_line()
        ov = [abs(np.vdot(Mv, L)), abs(np.vdot(Mv, Lp))]
        if min(ov) > 1e-3:
            break
    # every vector on M or Mperp is non-orthogonal to every vector on L or Lperp
    # (inner products nonzero); the only orthogonalities are within the pair.
    Mp = np.array([-np.conj(Mv[1]), np.conj(Mv[0])])
    for a in (Mv, Mp):
        for b in (L, Lp):
            if abs(np.vdot(a, b)) < 1e-12:
                line_fact_ok = False
assert line_fact_ok

out = {
    "agent": "lq-p4l-w09",
    "pod": "pod4_lower",
    "graph": {
        "vertices": NV, "edges": len(EDGES), "closed_neighborhood": int(M.sum() / NV),
        "two_by_two_cliques": len(CLIQUES), "cliques_per_vertex": 4,
        "alpha_G_exact": alpha_G,
        "alpha_G_witness_vertices": [list(VERT[u]) for u in indep_G],
        "alpha_G_search_nodes": nodes_G,
        "U_equals_V_minus_N0": len(U),
        "alpha_GU_exact": alpha_U,
        "alpha_GU_witness_vertices": [list(VERT[u]) for u in indep_U],
        "alpha_GU_search_nodes": nodes_U,
    },
    "theta_GU_rational_certificate": theta_cert,
    "R2_checks": {"runs": r2_runs, "frame_contradiction": r2_contradiction,
                  "statement": "R2 holds: r=11, one vector per site, full support => no m=11 code."},
    "R3_checks": {"runs": r3_runs,
                  "statement": "R3 holds: r=10, one vector per site, exactly 10 present vectors per site => no m=11 code."},
    "m10_rank_budget_calibration": calib,
    "restricted_subclass_line_fact_ok": line_fact_ok,
    "tight_vertex_theorem": {
        "statement": "If every vertex u of the connected confusability graph is rank-tight, sum_i rank(beta_i^u)=r=rank(rho), then every range(beta_j^u) is constant in u and range(rho) lies in it for every j; hence m=1. Therefore any m>=2 ensemble has at least one slack vertex with sum_i rank(beta_i^u) <= r-1.",
        "consequences": [
            "R2 (r=m=11, one vector per site, full support): every vertex is tight, impossible.",
            "R3 (r=10, one vector per site, exactly 10 present messages at every vertex): every vertex is tight, impossible (and presence would be constant).",
            "Any m=11 code, in any dimension and with general PSD effects, must have a slack vertex and cannot have all effects of rank r; moreover if a single effect has rank r then m<=10.",
        ],
    },
    "runtime_sec": round(time.time() - t0, 2),
}

with open(os.path.join(OUT, "obstruction_theory.json"), "w") as fh:
    json.dump(out, fh, indent=2)
# also persist the compact theta certificate on its own
with open(os.path.join(OUT, "theta_GU_certificate.json"), "w") as fh:
    json.dump(theta_cert, fh, indent=2)

print(json.dumps({
    "alpha_G": alpha_G, "alpha_GU": alpha_U,
    "theta_GU_solver": theta_cert["theta_U_solver_value"],
    "theta_GU_certificate_y": theta_cert["y_value"],
    "theta_GU_exact_PD": theta_cert["exact_rational_positive_definite"],
    "theta_GU_min_eig": theta_cert["float_min_eigenvalue_of_slack"],
    "R2_R3_ok": True,
    "runtime_sec": out["runtime_sec"],
}, indent=2))
