#!/usr/bin/env python3
"""p2-w04 / vertex_weighted: orbit-wise and vertex-weighted theta-body / anti-blocking
cone search for the 144-agent Theta(C7) tournament (Species 2, gate v5 / 14 keys).

Deterministic; depends only on the read-only shared graphlib and the standard
scientific stack (numpy, scipy, cvxpy+CLARABEL).  Writes output.json next to
this file and prints the same JSON.  Run with

    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

Status labels follow COMMON_BRIEF §B.  Passing the finite gate is provisional.
"""
from __future__ import annotations

import os

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
SHARED = HERE.parent.parent / "shared"
if str(SHARED) not in sys.path:
    sys.path.insert(0, str(SHARED))

import graphlib as gl  # noqa: E402

KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
LOWER_BOUND_EPS = 1e-14

# gate0 known independent-set / Theta lower bounds (v5)
FLOORS = {
    "P3": 2.0,
    "C4": 2.0,
    "P6": 3.0,
    "C9": 4.0,
    "Pet": 4.0,
    "C5_sq": 5.0,
    "C7": THETA_LOWER_LEAN,
    "C7_sq": 10.0,
    "C7_x_Cbar7": 7.0,
}

# Exact fractional clique cover numbers chi_bar_f on the 14 gate graphs.
CHI_F_EXACT = {
    "Kbar_2": Fraction(2, 1),
    "Kbar_3": Fraction(3, 1),
    "Kbar_4": Fraction(4, 1),
    "P3": Fraction(2, 1),
    "C4": Fraction(2, 1),
    "P6": Fraction(3, 1),
    "C9": Fraction(9, 2),
    "Pet": Fraction(5, 1),
    "C5": Fraction(5, 2),
    "C7": Fraction(7, 2),
    "Cbar7": Fraction(7, 3),
    "C5_sq": Fraction(25, 4),
    "C7_sq": Fraction(49, 4),
    "C7_x_Cbar7": Fraction(49, 6),
}

G = gl.gate_graphs()
G.update({
    "P3": gl.path(3),
    "C4": gl.cycle(4),
    "P6": gl.path(6),
    "C9": gl.cycle(9),
    "Pet": gl.petersen(),
})
ALPHA = {k: int(gl.alpha_exact(G[k])) for k in KEYS}
INFO = {
    k: (
        G[k],
        [c for c in gl.maximal_cliques(G[k]) if c],
        [c for c in gl.maximal_cliques(gl.complement(G[k])) if c],
    )
    for k in KEYS
}


# ---------------------------------------------------------------------------
# Primitives
# ---------------------------------------------------------------------------
def fcc_uniform(A: np.ndarray) -> float:
    n = A.shape[0]
    cliques = [c for c in gl.maximal_cliques(A) if c]
    M = np.zeros((n, len(cliques)))
    for j, C in enumerate(cliques):
        for v in C:
            M[v, j] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.ones(n),
                  bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"fcc LP failed: {res.message}")
    return float(res.fun)


def fcc_weighted(k: str, w: np.ndarray) -> float:
    """chi_bar_f(G,w) = min sum_C y_C  s.t. sum_{C ni v} y_C >= w_v."""
    _, cliques, _ = INFO[k]
    n = G[k].shape[0]
    M = np.zeros((n, len(cliques)))
    for j, C in enumerate(cliques):
        for v in C:
            M[v, j] = 1.0
    res = linprog(np.ones(len(cliques)), A_ub=-M, b_ub=-np.asarray(w, dtype=float),
                  bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"weighted fcc LP failed: {res.message}")
    return float(res.fun)


def corner_value(k: str, w: np.ndarray) -> float:
    """Scalar value 1/max t of C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ.

    LP: max t  s.t. y>=0, sum_C y_C <= 1, x_v <= sum_{C ni v} y_C,
    x_v >= t/w_v, sum_{v in I} w_v x_v <= 1 for every maximal independent set I.
    """
    A, cliques, mis = INFO[k]
    n = A.shape[0]
    m = len(cliques)
    Nvar = m + n + 1
    c = np.zeros(Nvar)
    c[-1] = -1.0
    A_ub = []
    b_ub = []
    row = np.zeros(Nvar)
    row[:m] = 1.0
    A_ub.append(row)
    b_ub.append(1.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = -float(w[v])
        row[-1] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for I in mis:
        row = np.zeros(Nvar)
        for v in I:
            row[m + v] = float(w[v])
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(f"corner LP failed: {res.message}")
    return float(1.0 / res.x[-1])


def theta_sdp(A: np.ndarray) -> float:
    import cvxpy as cp

    n = A.shape[0]
    if n == 1:
        return 1.0
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ii, jj = np.where(np.triu(A, 1))
    if len(ii):
        cons.append(X[ii, jj] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta SDP status {prob.status}")
    return float(prob.value)


def exact_theta_values() -> dict[str, float]:
    vt = VARTHETA_C7
    c9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
    return {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": c9, "Pet": 4.0,
        "C5": SQRT5, "C7": vt, "Cbar7": 7.0 / vt,
        "C5_sq": 5.0, "C7_sq": vt * vt, "C7_x_Cbar7": 7.0,
    }


def max_is_lex(A: np.ndarray) -> list[int]:
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    best: list = [None, -1]

    def rec(cand: int, chosen: list[int]) -> None:
        if len(chosen) + cand.bit_count() < best[1]:
            return
        if cand == 0:
            if len(chosen) > best[1] or (
                len(chosen) == best[1] and tuple(chosen) < best[0]
            ):
                best[0] = tuple(chosen)
                best[1] = len(chosen)
            return
        b = cand & -cand
        v = b.bit_length() - 1
        rec(cand & ~nbr[v] & ~b, chosen + [v])
        rec(cand & ~b, chosen)

    rec((1 << n) - 1, [])
    return list(best[0])


def closed_walk_weights(k: str) -> np.ndarray:
    """c_j(v) = ((I+A)^j)_{vv}, j=4,5; w_v = c4(v)^3 * c5(v)^(-2.23)."""
    A = G[k]
    n = A.shape[0]
    N = A.astype(float) + np.eye(n)
    c4 = np.round(np.diag(np.linalg.matrix_power(N, 4)), 9)
    c5 = np.round(np.diag(np.linalg.matrix_power(N, 5)), 9)
    return (c4 ** 3.0) * (c5 ** (-2.23))


# ---------------------------------------------------------------------------
# Gate v5 mirror (same inequalities as checks/verify_candidate.py)
# ---------------------------------------------------------------------------
def gate_report(values: dict[str, float]) -> dict:
    v = {k: float(values[k]) for k in KEYS}
    checks: dict[str, dict] = {}
    for key, floor in FLOORS.items():
        checks[f"gate0.known_lower_bound.{key}"] = {
            "passed": bool(v[key] >= floor - LOWER_BOUND_EPS),
            "observed": v[key],
            "required": f">= {floor:g}",
        }
    checks["gate0.monotonicity.Cbar7_le_C5"] = {
        "passed": bool(v["Cbar7"] <= v["C5"] + 1e-12),
        "observed": {"Cbar7": v["Cbar7"], "C5": v["C5"]},
        "required": "Cbar7 <= C5",
    }
    checks["gate0.monotonicity.C5_le_C7"] = {
        "passed": bool(v["C5"] <= v["C7"] + 1e-12),
        "observed": {"C5": v["C5"], "C7": v["C7"]},
        "required": "C5 <= C7",
    }
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        checks[f"gate1.validity.{key}"] = {
            "passed": bool(v[key] >= m - 1e-12),
            "observed": v[key],
            "required": f">= {m}",
        }
    for lhs, a, b in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        rhs = v[a] * v[b]
        checks[f"gate1.submultiplicative.{lhs}"] = {
            "passed": bool(v[lhs] <= rhs + 1e-12),
            "observed": {"lhs": v[lhs], "rhs": rhs, "excess": v[lhs] - rhs},
            "required": f"{lhs} <= {a} * {b}",
        }
    checks["gate2.C5"] = {
        "passed": bool(v["C5"] >= SQRT5 - 1e-12),
        "observed": v["C5"],
        "required": f">= sqrt(5) = {SQRT5:.16f}",
    }
    checks["gate3.C7_below_vartheta"] = {
        "passed": bool(v["C7"] < VARTHETA_C7 - STRICT_MARGIN * max(1.0, abs(VARTHETA_C7))),
        "observed": {
            "value": v["C7"],
            "vartheta": VARTHETA_C7,
            "margin": VARTHETA_C7 - v["C7"],
            "required_margin": STRICT_MARGIN * max(1.0, abs(VARTHETA_C7)),
        },
        "required": f"< vartheta(C7) - {STRICT_MARGIN:g}",
    }
    checks["gate3.Cbar7_above_vartheta"] = {
        "passed": bool(v["Cbar7"] > VARTHETA_CBAR7 + STRICT_MARGIN * max(1.0, abs(VARTHETA_CBAR7))),
        "observed": {
            "value": v["Cbar7"],
            "threshold": VARTHETA_CBAR7,
            "margin": v["Cbar7"] - VARTHETA_CBAR7,
            "required_margin": STRICT_MARGIN * max(1.0, abs(VARTHETA_CBAR7)),
        },
        "required": f"> vartheta(Cbar7) + {STRICT_MARGIN:g}",
    }
    prod = v["C7"] * v["Cbar7"]
    checks["complement_duality.C7_Cbar7"] = {
        "passed": bool(prod >= 7.0 - 1e-9),
        "observed": {"product": prod, "deficit": 7.0 - prod},
        "required": ">= 7",
    }
    return {
        "passed": all(c["passed"] for c in checks.values()),
        "failed_checks": [k for k, c in checks.items() if not c["passed"]],
        "checks": checks,
    }


def validity_vs_alpha(values: dict[str, float]) -> dict:
    rows = {}
    for k in KEYS:
        diff = float(values[k]) - ALPHA[k]
        rows[k] = {
            "value": float(values[k]),
            "alpha": ALPHA[k],
            "diff": diff,
            "valid": bool(diff >= -1e-9),
        }
    return {
        "all_valid": all(r["valid"] for r in rows.values()),
        "min_diff": min(r["diff"] for r in rows.values()),
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# Candidate 1 (SURVIVOR, v5): closed-walk weighted fractional-clique-cover corner
# ---------------------------------------------------------------------------
def candidate_closedwalk_fcc() -> dict:
    vals = {}
    for k in KEYS:
        A = G[k]
        n = A.shape[0]
        deg = A.sum(axis=1)
        if np.all(deg == deg[0]):
            chi_lp = fcc_uniform(A)
            chi_exact = float(CHI_F_EXACT[k])
            assert abs(chi_lp - chi_exact) < 1e-8, (k, chi_lp, chi_exact)
            w = closed_walk_weights(k)
            assert np.allclose(w, w[0], rtol=1e-9), k
            vals[k] = chi_exact / float(w[0])
        else:
            vals[k] = corner_value(k, closed_walk_weights(k))
    rep = gate_report(vals)
    val = validity_vs_alpha(vals)
    return {
        "candidate_id": "P2-W04-CLOSEDWALK-FCC",
        "mechanism": (
            "vertex-weighted fractional-clique-cover anti-blocking corner with "
            "tensor-multiplicative local closed-walk weights "
            "w_v(G)=c4(v,G)^3 c5(v,G)^(-2.23), c_j(v,G)=((I+A_G)^j)_{vv}; "
            "C(G)=D_{w(G)} QSTAB(G)^circ cap STAB(G)^circ"
        ),
        "parameter": {"a4": 3.0, "a5": -2.23,
                      "weights": "w_v = c4(v)^3 * c5(v)^(-2.23)"},
        "values": vals,
        "chi_bar_f_exact": {k: str(CHI_F_EXACT[k]) for k in KEYS},
        "gate": rep,
        "validity_vs_alpha": val,
        "status": "numerical finite-gate survivor (provisional)" if rep["passed"] else "killed",
    }


# ---------------------------------------------------------------------------
# Candidate 2 (KILL, v5): degree-scaled fcc gamma=1/20 (was v4-era candidate)
# ---------------------------------------------------------------------------
def candidate_deg_fcc() -> dict:
    gamma = 0.05
    vals = {}
    chi_lp = {}
    degrees = {}
    for k in KEYS:
        A = G[k]
        n = A.shape[0]
        deg = A.sum(axis=1)
        d = deg.astype(float)
        if np.all(deg == deg[0]):
            chi = fcc_uniform(A)
            chi_lp[k] = chi
            assert abs(chi - float(CHI_F_EXACT[k])) < 1e-8
            degrees[k] = int(deg[0])
            vals[k] = float(CHI_F_EXACT[k]) / ((int(deg[0]) + 1.0) ** gamma)
        else:
            vals[k] = corner_value(k, (d + 1.0) ** gamma)
    rep = gate_report(vals)
    val = validity_vs_alpha(vals)
    return {
        "candidate_id": "P2-W04-DEG-FCC",
        "mechanism": (
            "degree-scaled fractional-clique-cover corner diag((deg+1)^gamma) "
            "with gamma=1/20; passes every gate inequality except the v5 "
            "gate0.C4 lower bound (phi(C4)=1.893 < 2)"
        ),
        "parameter": {"gamma": gamma, "weights": "w_v = (deg_G(v)+1)^gamma"},
        "values": vals,
        "chi_bar_f_lp": chi_lp,
        "degrees": degrees,
        "gate": rep,
        "validity_vs_alpha": val,
        "smallest_falsifying_witness": {
            "check": "gate0.known_lower_bound.C4",
            "statement": "phi(C4)=2/3^0.05=1.893102 < 2 = alpha(C4)",
            "value": vals["C4"], "required": 2.0, "deficit": 2.0 - vals["C4"],
        },
        "status": "killed",
    }


# ---------------------------------------------------------------------------
# Candidate 3 (KILL): single distinguished vertex weighted fcc, lambda=1/2
# ---------------------------------------------------------------------------
def candidate_pinned_fcc() -> dict:
    lam = 0.5
    vals = {}
    for k in KEYS:
        n = G[k].shape[0]
        w = np.ones(n)
        w[0] = lam
        vals[k] = fcc_weighted(k, w)
    rep = gate_report(vals)
    val = validity_vs_alpha(vals)
    return {
        "candidate_id": "P2-W04-PINNED-FCC-050",
        "mechanism": (
            "root-pinned weighted fractional clique cover: w_0=lambda=1/2, "
            "w_v=1 for v!=0; phi(G)=chi_bar_f(G,w)"
        ),
        "parameter": {"lambda": lam, "root": 0},
        "values": vals,
        "gate": rep,
        "validity_vs_alpha": val,
        "smallest_falsifying_witness": {
            "check": "gate1.validity.Kbar_2",
            "statement": "phi(Kbar_2) = 1.5 < 2 = alpha(Kbar_2)",
            "value": vals["Kbar_2"], "required": 2.0,
            "deficit": 2.0 - vals["Kbar_2"],
        },
        "status": "killed",
    }


# ---------------------------------------------------------------------------
# Candidate 4 (KILL): max-independent-set boosted fcc, lambda=28/25
# ---------------------------------------------------------------------------
def candidate_maxis_fcc() -> dict:
    lam = 28.0 / 25.0
    vals = {}
    chosen = {}
    for k in KEYS:
        A = G[k]
        n = A.shape[0]
        S = max_is_lex(A)
        chosen[k] = S
        w = np.ones(n)
        w[S] = lam
        vals[k] = fcc_weighted(k, w) / lam
    rep = gate_report(vals)
    val = validity_vs_alpha(vals)
    ex = {
        "C5_sq": vals["C5_sq"] - vals["C5"] ** 2,
        "C7_sq": vals["C7_sq"] - vals["C7"] ** 2,
        "C7_x_Cbar7": vals["C7_x_Cbar7"] - vals["C7"] * vals["Cbar7"],
    }
    smallest = min(ex, key=lambda k: ex[k])
    return {
        "candidate_id": "P2-W04-MAXIS-FCC-112",
        "mechanism": (
            "maximum-independent-set boosted weighted fractional clique cover: "
            "w_v=lambda=1.12 on a lexicographically first maximum independent "
            "set S, w_v=1 otherwise; phi(G)=chi_bar_f(G,w)/lambda"
        ),
        "parameter": {"lambda": lam, "S": {k: chosen[k] for k in KEYS}},
        "values": vals,
        "submultiplicativity_excess": ex,
        "gate": rep,
        "validity_vs_alpha": val,
        "smallest_falsifying_witness": {
            "check": f"gate1.submultiplicative.{smallest}",
            "statement": (
                f"phi({smallest}) - phi(factor1)*phi(factor2) = {ex[smallest]:.12f} > 0"
            ),
            "excess": ex[smallest],
            "details": {k: ex[k] for k in ex},
        },
        "status": "killed",
    }


# ---------------------------------------------------------------------------
# Candidate 5 (KILL): rooted walk weights, mean-normalized
# ---------------------------------------------------------------------------
def candidate_rootwalk_fcc_mean() -> dict:
    vals = {}
    for k in KEYS:
        A = G[k]
        n = A.shape[0]
        N = A.astype(float) + np.eye(n)
        tot = 0.0
        for s in range(n):
            w = N[:, s]
            tot += fcc_weighted(k, w) / float(w.mean())
        vals[k] = tot / n
    rep = gate_report(vals)
    val = validity_vs_alpha(vals)
    return {
        "candidate_id": "P2-W04-ROOTWALK-FCC-MEAN",
        "mechanism": (
            "rooted closed-neighbourhood walk weights w^(s)_v=(I+A)_{vs}, "
            "weighted fcc averaged over roots and normalized by mean(w)"
        ),
        "values": vals,
        "gate": rep,
        "validity_vs_alpha": val,
        "smallest_falsifying_witness": {
            "check": "gate3.C7_below_vartheta",
            "statement": (
                f"phi(C7) = {vals['C7']:.12f} >= vartheta(C7) = {VARTHETA_C7:.12f}"
            ),
            "excess_over_vartheta": vals["C7"] - VARTHETA_C7,
        },
        "status": "killed",
    }


# ---------------------------------------------------------------------------
# Candidate 6 (KILL): orbit-uniform weighted theta = theta
# ---------------------------------------------------------------------------
def candidate_orbit_theta() -> dict:
    vals = exact_theta_values()
    rep = gate_report(vals)
    val = validity_vs_alpha(vals)
    return {
        "candidate_id": "P2-W04-ORBIT-THETA",
        "mechanism": (
            "orbit/vertex-uniform weighted theta: on a vertex-transitive graph "
            "every Aut-invariant weight vector is constant c*1 and by "
            "homogeneity theta_{c1}(G)=c theta(G); normalized this is theta(G)"
        ),
        "values": vals,
        "gate": rep,
        "validity_vs_alpha": val,
        "smallest_falsifying_witness": {
            "check": "gate3.C7_below_vartheta",
            "statement": (
                "normalized orbit-weighted theta gives phi(C7)=vartheta(C7) "
                "exactly and phi(Cbar7)=vartheta(Cbar7) exactly; strict margins 0"
            ),
            "exact_margin_C7": 0.0,
            "exact_margin_Cbar7": 0.0,
        },
        "status": "killed",
    }


# ---------------------------------------------------------------------------
# Candidate 7 (KILL): normalized vertex-deleted theta
# ---------------------------------------------------------------------------
def candidate_deleted_theta() -> dict:
    vals = {}
    for k in KEYS:
        A = G[k]
        n = A.shape[0]
        if n == 1:
            vals[k] = 1.0
            continue
        keep = list(range(1, n))
        B = A[np.ix_(keep, keep)]
        if not bool(np.any(A)):
            # empty graph Kbar_n: theta(Kbar_n - v) = n-1 exactly
            vals[k] = float(n)
        elif len(keep) == 1:
            vals[k] = round((n / (n - 1.0)) * 1.0, 9)
        else:
            vals[k] = round((n / (n - 1.0)) * theta_sdp(B), 9)
    rep = gate_report(vals)
    val = validity_vs_alpha(vals)
    return {
        "candidate_id": "P2-W04-DELETED-THETA",
        "mechanism": (
            "vertex-deleted theta with size normalization: phi(G)=n/(n-1)*theta(G-v)"
        ),
        "values": vals,
        "gate": rep,
        "validity_vs_alpha": val,
        "smallest_falsifying_witness": {
            "check": "gate3.C7_below_vartheta",
            "statement": "phi(C7)=7/6*theta(P6)=3.5 >= vartheta(C7); also P3 deleted =1.5 <2",
            "excess_over_vartheta": vals["C7"] - VARTHETA_C7,
        },
        "status": "killed",
    }


# ---------------------------------------------------------------------------
# Structural no-go checks
# ---------------------------------------------------------------------------
def automorphisms_small(A: np.ndarray, limit_n: int = 7) -> list[tuple[int, ...]]:
    n = A.shape[0]
    assert n <= limit_n
    out = []
    for perm in itertools.permutations(range(n)):
        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                if bool(A[i, j]) != bool(A[perm[i], perm[j]]):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(perm)
    return out


def weighted_theta_sqrt(A: np.ndarray, w: np.ndarray) -> float:
    import cvxpy as cp

    n = A.shape[0]
    sw = np.sqrt(np.asarray(w, dtype=float))
    W = np.outer(sw, sw)
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    ii, jj = np.where(np.triu(A, 1))
    if len(ii):
        cons.append(X[ii, jj] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"weighted theta SDP status {prob.status}")
    return float(prob.value)


def structural_no_go() -> dict:
    trans = {}
    for name, n in (("C5", 5), ("C7", 7), ("Cbar7", 7)):
        A = G[name]
        aut = automorphisms_small(A, limit_n=7)
        orbit = sorted({p[0] for p in aut})
        trans[name] = {
            "automorphism_group_order": len(aut),
            "orbit_of_0": orbit,
            "vertex_transitive": orbit == list(range(n)),
        }

    local = {}
    for k in KEYS:
        A = G[k]
        deg = A.sum(axis=1).astype(int)
        tri = (np.diag(np.linalg.matrix_power(A.astype(int), 3)) // 2).tolist()
        closed_nb = (deg + 1).tolist()
        local[k] = {
            "degrees": sorted(set(map(int, deg))),
            "triangles_per_vertex": sorted(set(map(int, tri))),
            "closed_neighborhood_sizes": sorted(set(closed_nb)),
            "orbit_uniform": len(set(map(int, deg))) == 1 and len(set(tri)) == 1,
        }

    # Convexity obstruction for symmetrized weighted theta on C7.
    A = G["C7"]
    n = A.shape[0]
    N = A.astype(float) + np.eye(n)
    theta_unif = theta_sdp(A)
    theta_roots = [weighted_theta_sqrt(A, N[:, s]) for s in range(n)]
    mean_w = float(np.mean(N, axis=0)[0])
    convexity = {
        "graph": "C7",
        "theta_uniform": theta_unif,
        "walk_k": 1,
        "mean_weight": mean_w,
        "avg_s_theta_rooted": float(np.mean(theta_roots)),
        "theta_of_average_weight": mean_w * theta_unif,
        "convexity_holds": bool(np.mean(theta_roots) >= mean_w * theta_unif - 1e-8),
        "normalized_avg_rooted": float(np.mean(theta_roots)) / mean_w,
        "note": "normalized value >= theta(G); strict gap shown on C7",
    }

    diag = {
        "statement": (
            "validity of D_w TH(G) requires w_v <= 1 for all v; then "
            "D_w TH(G) subset TH(G) and f_w(G) >= theta(G) on every "
            "vertex-transitive graph"
        ),
        "theta_C7": theta_unif,
        "uniform_radius_1_over_theta": 1.0 / theta_unif,
        "max_coordinate_of_TH_reaches_1": True,
    }

    type_weight = {
        "statement": (
            "for vertex-transitive G the uniform distribution maximizes "
            "F_theta(G,P); hence any probability-type weighting of theta has "
            "2^{F(Cbar7,P)} <= theta(Cbar7), never strictly above"
        ),
        "theta_Cbar7": VARTHETA_CBAR7,
        "Gate3_threshold": VARTHETA_CBAR7,
    }

    return {
        "vertex_transitivity_small": trans,
        "orbit_local_weights": local,
        "symmetrized_weighted_theta_convexity": convexity,
        "diagonal_scaled_theta_corner": diag,
        "type_weighted_theta_Cbar7": type_weight,
    }


def main() -> int:
    candidates = [
        candidate_closedwalk_fcc(),
        candidate_deg_fcc(),
        candidate_pinned_fcc(),
        candidate_maxis_fcc(),
        candidate_rootwalk_fcc_mean(),
        candidate_orbit_theta(),
        candidate_deleted_theta(),
    ]
    cand = {c["candidate_id"]: c for c in candidates}
    survivor = cand["P2-W04-CLOSEDWALK-FCC"]
    out = {
        "agent": "p2-w04",
        "pod": "pod2_vrana",
        "subteam": "vertex_weighted",
        "gate_version": "2026-12-20-v6",
        "description": (
            "Orbit-wise and vertex-weighted theta-body / anti-blocking cone "
            "candidates on the 14 Species-2 gate-v5 graphs."
        ),
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "theta_lower_lean": THETA_LOWER_LEAN,
            "strict_margin": STRICT_MARGIN,
            "lower_bound_eps": LOWER_BOUND_EPS,
            "alpha": ALPHA,
        },
        "candidates": cand,
        "survivor": {
            "candidate_id": "P2-W04-CLOSEDWALK-FCC",
            "gate_passed": survivor["gate"]["passed"],
            "values": survivor["values"],
            "margins": {
                "C7_below_vartheta": VARTHETA_C7 - survivor["values"]["C7"],
                "C7_above_lean_floor": survivor["values"]["C7"] - THETA_LOWER_LEAN,
                "Cbar7_above_vartheta": survivor["values"]["Cbar7"] - VARTHETA_CBAR7,
                "C5_above_sqrt5": survivor["values"]["C5"] - SQRT5,
                "complement_product_minus_7": (
                    survivor["values"]["C7"] * survivor["values"]["Cbar7"] - 7.0
                ),
                "C4_minus_2": survivor["values"]["C4"] - 2.0,
                "P3_minus_2": survivor["values"]["P3"] - 2.0,
                "P6_minus_3": survivor["values"]["P6"] - 3.0,
                "C9_minus_4": survivor["values"]["C9"] - 4.0,
                "Pet_minus_4": survivor["values"]["Pet"] - 4.0,
            },
            "status": survivor["status"],
            "caveat": (
                "finite-gate survivor only. QSTAB(G)^circ is tensor-closed and "
                "w is tensor-multiplicative, so D_w QSTAB^circ is tensor-closed; "
                "intersecting with STAB(G)^circ gives a globally valid corner but "
                "global tensor-closure of the intersection is not proved. Scalar "
                "values on vertex-transitive products are multiplicative with "
                "equality. Adversarial verification required."
            ),
        },
        "kills": [
            {
                "candidate_id": c["candidate_id"],
                "failed_checks": c["gate"]["failed_checks"],
                "smallest_falsifying_witness": c.get("smallest_falsifying_witness"),
            }
            for c in candidates
            if not c["gate"]["passed"]
        ],
        "structural_no_go": structural_no_go(),
        "falsifier": (
            "P2-W04-CLOSEDWALK-FCC: find any graph or strong product where "
            "C(G)=D_w QSTAB^circ cap STAB^circ violates validity or tensor-closure, "
            "or any of the 14 gate inequalities with a strict reverse margin; "
            "recompute with candidates/P2-W04-CLOSEDWALK-FCC/evaluate.py and the "
            "shared v5 verifier."
        ),
    }
    text = json.dumps(out, indent=2, sort_keys=True)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
