"""Phase-2 equality-target quotient graphs Q_H on Z7^2 (Pod L phase 1).

For each of the eight independent lines H=<(1,b,c)> in Z7^3 with
b,c in {2,3,4,5} and bc = +-1 mod 7:
  S_H = { (x1 - x0*b, x2 - x0*c) mod 7 : x in {-1,0,1}^3 \\ {0} }   (|S|=26)
  Q_H = Cayley graph on Z7^2 with connection set S_H (|V|=49, degree 26, 637 edges).

Exact facts certified here (all in Q(y), y=2cos(pi/7)):
  * spectrum of Q_H: exact Fourier eigenvalues in Q(y), lambda_min = -1-3y;
  * alpha(Q_H) = 4 by exact branch-and-bound + independent witness;
  * theta(Q_H) = theta(C7)^3 / 7 = (-35 + 98y - 42y^2) in Q(y), via an
    exact rational-algebraic circulant primal/dual SDP certificate reduced to
    a 11-variable / 14-variable LP over Q(y) (Fourier diagonalisation of the
    translation-invariant SDP), independently re-verified eigenvalue-wise.
  * hence the 49-coset weight-7 block system has weighted theta = 7*theta(Q_H)
    = theta(C7)^3 exactly (saturating Pod L's universal ceiling).
"""
from __future__ import annotations

import itertools
from fractions import Fraction

from .exact_search import max_independent_set
from .fields import QSeven, solve_field_linear
from .graphs import Graph
from .psdsignrank import _two_cos_2pi_k_over_7

F = Fraction


def qh_lines():
    return [(1, b, c) for b in (2, 3, 4, 5) for c in (2, 3, 4, 5)
            if (b * c) % 7 in (1, 6)]


def reduce_line(x, B):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)


def quotient_S(B):
    S = set()
    for x in itertools.product((6, 0, 1), repeat=3):
        if all(v == 0 for v in x):
            continue
        S.add(reduce_line(x, B))
    return sorted(S)


def build_QH(B) -> Graph:
    S = set(quotient_S(B))
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    adj = [0] * 49
    for i, (a, b) in enumerate(verts):
        for (da, db) in S:
            j = idx[((a + da) % 7, (b + db) % 7)]
            adj[i] |= 1 << j
    G = Graph(adj, f"Q_H{B}")
    return G


def two_cos_2pi_k_over_7_dot(k, d) -> QSeven:
    return _two_cos_2pi_k_over_7((k[0] * d[0] + k[1] * d[1]) % 7)


def cayley_eigenvalues(B):
    """Exact eigenvalues of Q_H in Q(y) with multiplicities, via Fourier."""
    S = quotient_S(B)
    vals = []
    for u in range(7):
        for v in range(7):
            k = (u, v)
            lam = QSeven(0)
            for d in S:
                lam = lam + two_cos_2pi_k_over_7_dot(k, d) * QSeven(F(1, 2))
            vals.append(((u, v), lam))
    groups = []
    for k, lam in vals:
        found = False
        for g in groups:
            if g["value"] == lam:
                g["multiplicity"] += 1
                g["characters"].append(k)
                found = True
                break
        if not found:
            groups.append({"value": lam, "multiplicity": 1, "characters": [k]})
    groups_sorted = sorted(groups, key=lambda g: g["value"].approx())
    # exact checks
    n = 49
    assert sum(g["multiplicity"] for g in groups_sorted) == n
    tr = sum((g["value"] * QSeven(g["multiplicity"]) for g in groups_sorted), QSeven(0))
    assert tr == QSeven(0)
    # exact min/max by sign comparisons
    lam_min = groups_sorted[0]["value"]
    lam_max = groups_sorted[-1]["value"]
    return {
        "groups": [{"value": g["value"].to_triple(), "approx": g["value"].approx(),
                    "multiplicity": g["multiplicity"],
                    "characters": g["characters"][:6]} for g in groups_sorted],
        "lambda_min_triple": lam_min.to_triple(),
        "lambda_min_approx": lam_min.approx(),
        "lambda_min_multiplicity": groups_sorted[0]["multiplicity"],
        "lambda_max_triple": lam_max.to_triple(),
        "lambda_max_approx": lam_max.approx(),
        "lambda_max_multiplicity": groups_sorted[-1]["multiplicity"],
        "exact_trace_zero": tr == QSeven(0),
        "lambda_min_equals_minus_1_minus_3y": lam_min == QSeven(-1, -3, 0),
    }


def _pairs(vals):
    seen = set()
    out = []
    for d in vals:
        if d in seen:
            continue
        neg = ((-d[0]) % 7, (-d[1]) % 7)
        out.append(d)
        seen.add(d)
        seen.add(neg)
    return out


def _char_reps():
    reps = []
    seen = set()
    for u in range(7):
        for v in range(7):
            k = (u, v)
            neg = ((-u) % 7, (-v) % 7)
            if k in seen:
                continue
            reps.append(k)
            seen.add(k)
            seen.add(neg)
    return reps


def _solve_exact_system(rows, rhs):
    """rows: list of list[QSeven], rhs list[QSeven]; choose independent square subset."""
    import numpy as np
    # convert to float for rank/selection
    Mnum = np.array([[float(x.approx()) for x in row] for row in rows])
    ncol = len(rows[0])
    idxs = []
    for i in range(len(rows)):
        cand = idxs + [i]
        if np.linalg.matrix_rank(Mnum[cand]) == len(cand):
            idxs.append(i)
        if len(idxs) == ncol:
            break
    if len(idxs) != ncol:
        raise RuntimeError("could not select independent active constraints")
    sol = solve_field_linear([rows[i] for i in idxs], [rhs[i] for i in idxs],
                             zero=QSeven(0))
    if sol is None:
        raise RuntimeError("exact active system singular")
    return sol


def theta_QH_certificate(B) -> dict:
    """Exact primal/dual Fourier-LP certificate for theta(Q_H) in Q(y)."""
    import numpy as np
    from scipy.optimize import linprog
    B = tuple(B)
    S = set(quotient_S(B))
    allv = [(a, b) for a in range(7) for b in range(7)]
    N = [d for d in allv if d != (0, 0) and d not in S]
    Sp, Np = _pairs(sorted(S)), _pairs(N)
    creps = _char_reps()
    # numeric primal LP (variables x_p for non-edge pairs)
    A = np.array([[-float(two_cos_2pi_k_over_7_dot(k, d).approx()) for d in Np]
                  for k in creps])
    b = np.full(len(creps), 1.0 / 49.0)
    res = linprog([-98.0] * len(Np), A_ub=A, b_ub=b,
                  bounds=[(None, None)] * len(Np), method="highs")
    assert res.success
    sl = b - A @ res.x
    active = [i for i in range(len(creps)) if abs(sl[i]) < 1e-8]
    rows = [[two_cos_2pi_k_over_7_dot(creps[i], d) for d in Np] for i in active]
    rhs = [QSeven(F(-1, 49))] * len(active)
    xs = _solve_exact_system(rows, rhs)
    # exact verification of primal constraints over all 49 characters
    x0 = QSeven(F(1, 49))
    prim_eigs = []
    for u in range(7):
        for v in range(7):
            k = (u, v)
            val = x0 + sum((x * two_cos_2pi_k_over_7_dot(k, d) for x, d in zip(xs, Np)),
                           QSeven(0))
            prim_eigs.append(val)
    primal_ok = all(v >= QSeven(0) for v in prim_eigs)
    obj_p = QSeven(1) + QSeven(98) * sum(xs, QSeven(0))
    # numeric dual LP (c0, c_p for edge pairs)
    A2 = np.array([[-1.0] + [-float(two_cos_2pi_k_over_7_dot(k, d).approx()) for d in Sp]
                   for k in creps])
    b2 = np.array([-sum(float(two_cos_2pi_k_over_7_dot(k, d).approx()) for d in Np)
                   for k in creps])
    res2 = linprog([1.0] + [0.0] * len(Sp), A_ub=A2, b_ub=b2,
                   bounds=[(None, None)] * (1 + len(Sp)), method="highs")
    assert res2.success
    mu = b2 - A2 @ res2.x
    active2 = [i for i in range(len(creps)) if abs(mu[i]) < 1e-8]
    rows2 = []
    rhs2 = []
    for i in active2:
        k = creps[i]
        rows2.append([QSeven(1)] + [two_cos_2pi_k_over_7_dot(k, d) for d in Sp])
        rhs2.append(sum((two_cos_2pi_k_over_7_dot(k, d) for d in Np), QSeven(0)))
    sol2 = _solve_exact_system(rows2, rhs2)
    c0, cps = sol2[0], sol2[1:]
    dual_eigs = []
    for u in range(7):
        for v in range(7):
            k = (u, v)
            val = c0 + sum((cp * two_cos_2pi_k_over_7_dot(k, d) for cp, d in zip(cps, Sp)),
                           QSeven(0)) - sum((two_cos_2pi_k_over_7_dot(k, d) for d in Np),
                                            QSeven(0))
            dual_eigs.append(val)
    dual_ok = all(v >= QSeven(0) for v in dual_eigs)
    obj_d = c0 + QSeven(1)
    y = QSeven(0, 1, 0)
    theta = QSeven(7) * y / (QSeven(2) + y)
    target = theta ** 3 / QSeven(7)
    return {
        "H_generator": list(B),
        "S_size": len(S), "nonedge_pairs": len(Np), "edge_pairs": len(Sp),
        "primal": {
            "x0": x0.to_triple(),
            "pair_reps": [list(d) for d in Np],
            "x_pair_values": [v.to_triple() for v in xs],
            "all_49_fourier_eigenvalues_nonnegative": primal_ok,
            "min_eigenvalue_exact_approx": min(v.approx() for v in prim_eigs),
            "objective_triple": obj_p.to_triple(), "objective_approx": obj_p.approx(),
        },
        "dual": {
            "c0": c0.to_triple(), "c0_approx": c0.approx(),
            "pair_reps": [list(d) for d in Sp],
            "c_pair_values": [v.to_triple() for v in cps],
            "all_49_fourier_eigenvalues_nonnegative": dual_ok,
            "min_eigenvalue_exact_approx": min(v.approx() for v in dual_eigs),
            "objective_triple": obj_d.to_triple(), "objective_approx": obj_d.approx(),
        },
        "primal_dual_equal": obj_p == obj_d,
        "equals_theta_cubed_over_7": obj_p == target and obj_d == target,
        "theta_triple": obj_p.to_triple(),
        "theta_approx": obj_p.approx(),
        "certified": bool(primal_ok and dual_ok and obj_p == obj_d and obj_p == target),
    }


def QH_calibration(verify_theta=True) -> dict:
    """All eight Q_H: degree, alpha, exact spectrum, exact theta (optional certificates)."""
    lines = qh_lines()
    rows = []
    for B in lines:
        G = build_QH(B)
        a = max_independent_set(G)
        spec = cayley_eigenvalues(B)
        row = {
            "H_generator": list(B),
            "S_size": len(quotient_S(B)), "n": G.n, "m": G.m,
            "degree": G.degrees[0], "is_regular": G.is_regular,
            "alpha": a["alpha"], "alpha_witness": a["witness"], "alpha_nodes": a["nodes"],
            "spectrum": spec,
            "theta_approx_expected": 5.216754752740542,
        }
        if verify_theta:
            cert = theta_QH_certificate(B)
            row["theta_certificate"] = cert
            row["theta_certified"] = cert["certified"]
        rows.append(row)
    return {
        "lines": rows,
        "n_lines": len(lines),
        "all_S_size_26": all(r["S_size"] == 26 for r in rows),
        "all_degree_26": all(r["degree"] == 26 for r in rows),
        "all_alpha_4": all(r["alpha"] == 4 for r in rows),
        "all_theta_certified": all(r.get("theta_certified", False) for r in rows) if verify_theta else None,
        "theta_exact_relation": "theta(Q_H) = theta(C7)^3 / 7 = -35 + 98y - 42y^2 in Q(y)",
        "weighted_theta_coset_block_system": "weights 7 on 49 cosets: theta_w = 7*theta(Q_H) = theta(C7)^3 exactly",
        "capacity_status": "Theta(Q_H) is OPEN: theta-tightness of Q_H would imply Theta(C7)=theta(C7); no proof/refutation obtained in phase 1; phase 2 audits new certificates as they land.",
    }
