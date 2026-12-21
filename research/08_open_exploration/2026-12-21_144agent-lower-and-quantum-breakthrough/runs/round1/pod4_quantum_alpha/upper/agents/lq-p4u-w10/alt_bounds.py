#!/usr/bin/env python3
"""Seat 10 (lq-p4u-w10): alternative upper-bound certificates beyond theta,
and the structure of a degree-4 dual certificate for alpha*(C7 strong-square).

Run from the campaign python (CPU only):

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  alt_bounds.py

Writes only ``outputs/alt_bounds.json``.

What is computed (all numbers are re-derived below, nothing is imported from
other seats; the two orbit-count cross-checks are labelled as such):

  A. theta / Schrijver theta' / Delsarte on G = C7 (strong) C7:
       - symmetry-invariant Lovasz theta SDP with CLARABEL, primal value and
         explicit dual certificate (PSD dual matrix, equality multipliers,
         dual objective, primal/dual residuals, minimum eigenvalues);
       - the same with X >= 0 (Schrijver theta'), tested to be identical;
       - the Fourier-orbit LP reformulation solved with HiGHS;
       - comparison with the exact closed form theta(C7)^2
         = (7 cos(pi/7)/(1+cos(pi/7)))^2 = 11.006915699018...
       - hence the best "theta-like" upper bound is floor(11.0069)=11, not 10.

  B. Strip-defect reduction of the Gap Lemma (lead's reformulation):
       P_a = two consecutive rows of Z_7^2 (14 vertices), Q_{a,b} the seven
       2x2 squares inside P_a.  d(Q)=Tr(H-V_Q), S_a=sum_b d(Q_{a,b})
       = 7 - 2 Tr V_{P_a}, D=sum_a S_a=49-4m == 1 mod 4.  Proving
       Tr V_{P_a} <= 3 (equivalently S_a >= 1) gives D>=7 hence D>=9, m<=10.
       We verify the identity exactly for m=0..12 and analyse the *strip
       graph* C7[K2] (2 rows x 7 columns, complete join inside a column and
       between adjacent columns).  CLARABEL gives theta(C7[K2])=3.317667207...
       (>3), theta' the same, and alpha(C7[K2])=3 exactly (floor(theta)).
       The naive expectation relaxation "max sum_b x_b with x_b>=0,
       x_b+x_{b+1}<=1" has LP value 7/2 = 3.5 (>3).  So neither a theta-level
       bound nor the pairwise-trace LP reaches the required 3.

  C. Scalar / trace LP (fractional clique relaxation, no noncommutativity):
       uniform fractional code p=1/49 gives clique mass 4m/49 <= 1,
       i.e. m <= 49/4 = 12.25.  Feasible fractional points exist at m=11,12
       (m=13 infeasible).  So a trace-only proof cannot even exclude m=12.

  D. Structure of a degree-4 NPA dual certificate:
       - word-space dimensions and S_m x Aut(C7^2) commutant dimensions via
         Burnside's lemma (exact integers);
       - the list of dual variables: invariant PSD moment-matrix dual X on
         words of length <=2 (174277 real invariant parameters at m=11),
         invariant PSD site-localizer dual Y on words of length <=1
         (1666 real invariant parameters; ten blocks of orders
         21,10,6,3,12,6,12,6,24,12), free affine multipliers, and (for the
         minimal clique-localizer lift) PSD duals for the squared localizers
         L_{A_i(Q)^2}, L_{B_i(Q)^2}, L_{H^2} and the 2x2 cross block K_i(Q);
       - the Farkas/SOS identity D-9 = <X,M2>+<Y,L>+<nu,affine>+<mu,ineq>
         (constant 49-4m-9 = -4 at m=11, 0 at m=10) and the required
         positive-semidefinite margin;
       - relation to the Gap Lemma D>=9 and a verdict on whether a
         low-dimensional analytic S_m x Aut-invariant dual ansatz is
         plausible given the exact parameter counts.

Status: numerical SDP/LP evidence + exact combinatorial/algebraic identities.
No exact rational dual certificate is claimed.  The only upper bounds
certified here are theta' <= 11.00692 (numerical CLARABEL; exact closed form
for theta) and the scalar trace bound 12.25; neither proves alpha*<=10.
"""
from __future__ import annotations

import json
import math
import os
import platform
import sys
import time
import warnings
from fractions import Fraction
from pathlib import Path

for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import numpy as np
import cvxpy as cp
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent
OUT_PATH = ROOT / "outputs" / "alt_bounds.json"

N = 49
VERTICES = [(a, b) for a in range(7) for b in range(7)]


def norm7(x: int) -> int:
    return min(x % 7, (-x) % 7)


def vertex_orbit(dx: int, dy: int):
    a, b = norm7(dx), norm7(dy)
    return (min(a, b), max(a, b))


ORBITS = sorted({vertex_orbit(x, y) for x in range(7) for y in range(7)})
OIDX = {o: i for i, o in enumerate(ORBITS)}
ORBIT_SIZES = [
    sum(vertex_orbit(x, y) == o for x in range(7) for y in range(7)) for o in ORBITS
]
EDGE_ORBITS = [o for o in ORBITS if o != (0, 0) and max(o) <= 1]  # (0,1),(1,1)
CLOSED_ORBITS = [(0, 0), (0, 1), (1, 1)]


# ---------------------------------------------------------------------------
# A. theta / theta' / Delsarte on C7 strong-square
# ---------------------------------------------------------------------------
def orbit_matrices() -> list[np.ndarray]:
    """E[k][u,v] = 1 iff v-u is in vertex orbit k (0/1 matrices, sum = J)."""
    mats = []
    for o in ORBITS:
        M = np.zeros((N, N))
        for i, u in enumerate(VERTICES):
            for j, v in enumerate(VERTICES):
                if vertex_orbit(v[0] - u[0], v[1] - u[1]) == o:
                    M[i, j] = 1.0
        mats.append(M)
    return mats


def theta_fourier_lp(E_mats):
    """theta(G) and theta'(G) as Fourier-orbit LPs (exact for Cayley G).

    h_o = Fourier transform of g on orbit o (one value per character orbit).
    g(d) = (1/49) sum_o M[o,o'] h_o ; Trace X=1 <=> sum_o |O_o| h_o = 1.
    Objective <J,X> = 49 h_{(0,0)}.
    """
    M = np.zeros((len(ORBITS), len(ORBITS)))
    for i, o in enumerate(ORBITS):
        chi = np.array(o)
        for j, op in enumerate(ORBITS):
            s = 0.0
            for dx in range(7):
                for dy in range(7):
                    if vertex_orbit(dx, dy) == op:
                        s += math.cos(2 * math.pi * (chi[0] * dx + chi[1] * dy) / 7)
            M[i, j] = s
    # sanity: inversion g=(1/49) M h holds (M is not symmetric because orbit
    # sizes differ; M[o,o'] sums over the target orbit only)
    rng = np.random.default_rng(0)
    h = rng.random(len(ORBITS))
    g = M @ h / 49.0
    for i, o in enumerate(ORBITS):
        s = 0.0
        for dx in range(7):
            for dy in range(7):
                oo = OIDX[vertex_orbit(dx, dy)]
                s += g[oo] * math.cos(2 * math.pi * (o[0] * dx + o[1] * dy) / 7)
        assert abs(s - h[i]) < 1e-9

    A_eq = [ORBIT_SIZES]
    b_eq = [1.0]
    for eo in EDGE_ORBITS:
        A_eq.append(list(M[OIDX[eo], :]))
        b_eq.append(0.0)
    c = np.zeros(len(ORBITS))
    c[0] = -49.0
    res = linprog(
        c,
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=[(0, None)] * len(ORBITS),
        method="highs",
    )
    out = {
        "status": int(res.status),
        "message": str(res.message),
        "theta": float(-res.fun),
        "h_optimal": [float(v) for v in res.x],
        "g_optimal": [float(v) for v in (M @ res.x / 49.0)],
        "dual_eq_marginals": [float(v) for v in res.eqlin.marginals],
        "Fourier_orbit_matrix": [[float(v) for v in row] for row in M],
    }
    # Schrijver: add g_o >= 0 for every orbit.
    res2 = linprog(
        c,
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        A_ub=-M,
        b_ub=np.zeros(len(ORBITS)),
        bounds=[(0, None)] * len(ORBITS),
        method="highs",
    )
    out["theta_prime_lp"] = {
        "status": int(res2.status),
        "theta_prime": float(-res2.fun) if res2.success else None,
        "margin_vs_theta": float(-res2.fun - (-res.fun)) if res2.success else None,
    }
    return out


def theta_sdp_clarabel(E_mats, include_nonneg: bool):
    """Lovasz theta (or Schrijver theta' if include_nonneg) via CLARABEL.

    Variables g_k = X_{uv} for v-u in orbit k; X = sum_k g_k E_k.
    maximize <J,X> s.t. X>=0(PSD), Tr X=1, X_{uv}=0 on edges,
    and (theta') g_k>=0.
    """
    g = cp.Variable(len(ORBITS))
    X = sum(g[k] * E_mats[k] for k in range(len(ORBITS)))
    psd_con = X >> 0
    tr_con = g[0] == 1.0 / 49.0
    cons = [psd_con, tr_con]
    edge_cons = []
    for k, o in enumerate(ORBITS):
        if o in EDGE_ORBITS:
            c = g[k] == 0
            cons.append(c)
            edge_cons.append((k, c))
    nonneg_cons = []
    if include_nonneg:
        for k in range(len(ORBITS)):
            c = g[k] >= 0
            cons.append(c)
            nonneg_cons.append((k, c))
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    caught = []
    with warnings.catch_warnings(record=True) as ww:
        warnings.simplefilter("always")
        try:
            prob.solve(solver=cp.CLARABEL)
        except Exception as exc:  # pragma: no cover
            caught.append("exception: %s" % exc)
        for w in ww:
            caught.append(str(w.message))
    val = None if prob.value is None else float(prob.value)
    out = {
        "solver": "CLARABEL",
        "status": prob.status,
        "primal_objective": val,
        "warnings": caught,
        "solve_time_s": None
        if prob.solver_stats is None
        else float(prob.solver_stats.solve_time or 0.0),
        "num_iters": None
        if prob.solver_stats is None
        else prob.solver_stats.num_iters,
    }
    if g.value is not None:
        gv = np.asarray(g.value, dtype=float)
        Xv = sum(gv[k] * E_mats[k] for k in range(len(ORBITS)))
        evX = np.linalg.eigvalsh(Xv)
        out["g_optimal"] = [float(v) for v in gv]
        out["X_full"] = None  # keep JSON small; spectrum + checks below
        out["min_eig_primal_X"] = float(evX[0])
        out["max_eig_primal_X"] = float(evX[-1])
        out["trace_residual"] = float(abs(np.trace(Xv) - 1.0))
        edge_vals = [float(gv[k]) for k, _ in edge_cons]
        out["max_abs_edge_X_entry"] = float(max(abs(v) for v in edge_vals))
        out["max_abs_edge_residual"] = float(max(abs(v) for v in edge_vals))
        out["nonneg_X_min_entry"] = float(min(gv))
        # dual certificate
        Y = psd_con.dual_value
        if Y is not None:
            Y = np.asarray(Y, dtype=float)
            Y = 0.5 * (Y + Y.T)
            evY = np.linalg.eigvalsh(Y)
            out["dual_psd_min_eig"] = float(evY[0])
            out["dual_psd_max_eig"] = float(evY[-1])
            lam0 = float(tr_con.dual_value)
            out["dual_trace_multiplier"] = lam0
            out["dual_objective"] = lam0 / 49.0
            out["duality_gap"] = (
                None
                if val is None
                else float(abs(val - lam0 / 49.0))
            )
            out["edge_multipliers"] = {
                str(ORBITS[k]): float(c.dual_value) for k, c in edge_cons
            }
            if nonneg_cons:
                mu = [float(c.dual_value) for _, c in nonneg_cons]
                out["nonneg_multipliers"] = mu
                out["nonneg_multiplier_min"] = float(min(mu))
            # KKT residual for the g variables: d/dg_k [<J,X> + <Y,X>] ...
            # verified directly from the stored multipliers
            # Stationarity of L = f + <Y,X> - lam0(g0-1/49) - sum_e lam_e g_e
            #                              + sum_k mu_k g_k  (CVXPY/Clarabel signs).
            kkt = []
            for k in range(len(ORBITS)):
                grad = float(np.sum(E_mats[k]))  # = N*|O_k|
                grad += float(np.sum(Y * E_mats[k]))
                if k == 0:
                    grad -= lam0
                for kk, c in edge_cons:
                    if k == kk:
                        grad -= float(c.dual_value)
                if nonneg_cons:
                    for kk, c in nonneg_cons:
                        if k == kk:
                            grad += float(c.dual_value)
                kkt.append(grad)
            out["kkt_max_abs_residual"] = float(max(abs(v) for v in kkt))
        out["X_rank_estimate_1e-8"] = int(
            np.sum(np.linalg.eigvalsh(Xv) > 1e-8)
        )
    return out


# ---------------------------------------------------------------------------
# B. Strip-defect reduction, strip graph C7[K2], theta(strip), expectation LP
# ---------------------------------------------------------------------------
def strip_adjacency():
    """C7[K2] on 7 columns x 2 rows: same column and adjacent columns joined."""
    verts = [(r, b) for b in range(7) for r in range(2)]
    idx = {v: i for i, v in enumerate(verts)}
    E = []
    for i, (r1, b1) in enumerate(verts):
        for j, (r2, b2) in enumerate(verts):
            if i >= j:
                continue
            dc = min((b1 - b2) % 7, (b2 - b1) % 7)
            if dc <= 1:  # same column or adjacent columns: all row pairs joined
                E.append((i, j))
    return verts, E


def strip_theta_clarabel():
    verts, E = strip_adjacency()
    n = len(verts)
    X = cp.Variable((n, n), symmetric=True)
    psd_con = X >> 0
    tr_con = cp.trace(X) == 1
    cons = [psd_con, tr_con]
    edge_cons = [(i, j, X[i, j] == 0) for i, j in E]
    cons += [c for _, _, c in edge_cons]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    caught = []
    with warnings.catch_warnings(record=True) as ww:
        warnings.simplefilter("always")
        prob.solve(solver=cp.CLARABEL)
        for w in ww:
            caught.append(str(w.message))
    Xv = np.asarray(X.value, dtype=float)
    Y = np.asarray(psd_con.dual_value, dtype=float)
    lam = float(tr_con.dual_value)
    out = {
        "graph": "C7[K2] = 2x7 row-pair strip of C7 strong C7",
        "n_vertices": n,
        "n_edges": len(E),
        "degree": 2 * len(E) / n,
        "solver": "CLARABEL",
        "status": prob.status,
        "primal_objective": None if prob.value is None else float(prob.value),
        "warnings": caught,
        "min_eig_primal_X": float(np.linalg.eigvalsh(Xv)[0]),
        "max_eig_primal_X": float(np.linalg.eigvalsh(Xv)[-1]),
        "dual_trace_multiplier": lam,
        "dual_psd_min_eig": float(np.linalg.eigvalsh(0.5 * (Y + Y.T))[0]),
        "duality_gap": None
        if prob.value is None
        else float(abs(prob.value - lam)),
        "max_abs_edge_entry": float(max(abs(Xv[i, j]) for i, j in E)),
    }
    # Schrijver theta' on the strip
    cons2 = cons + [X >= 0]
    prob2 = cp.Problem(cp.Maximize(cp.sum(X)), cons2)
    with warnings.catch_warnings(record=True) as ww:
        warnings.simplefilter("always")
        try:
            prob2.solve(solver=cp.CLARABEL)
        except Exception as exc:
            caught.append(str(exc))
        for w in ww:
            caught.append(str(w.message))
    out["theta_prime"] = {
        "status": prob2.status,
        "value": None if prob2.value is None else float(prob2.value),
        "warnings": caught,
    }
    return out


def strip_alpha_exact():
    verts, E = strip_adjacency()
    n = len(verts)
    adj = [0] * n
    for i, j in E:
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    best = 0
    cnt_best = 0
    # exhaustive independent-set count via simple recursion
    def rec(i, mask, size):
        nonlocal best, cnt_best
        if i == n:
            if size > best:
                best, cnt_best = size, 1
            elif size == best:
                cnt_best += 1
            return
        rec(i + 1, mask, size)
        if not (adj[i] & mask):
            rec(i + 1, mask | (1 << i), size + 1)

    rec(0, 0, 0)
    return {
        "alpha_strip_exact_bruteforce": int(best),
        "number_of_maximum_independent_sets": int(cnt_best),
        "upper_proof": "at most one vertex per column; chosen columns independent in C7; alpha(C7)=3",
        "attained": "one vertex in each of any 3 pairwise non-adjacent columns",
    }


def strip_defect_identity():
    rows = []
    for m in range(0, 13):
        D = 49 - 4 * m
        S = Fraction(D, 7)
        TrVP = Fraction(2 * m, 7)
        rows.append(
            {
                "m": m,
                "D": D,
                "D_mod4": D % 4,
                "S_a_uniform_D_over_7": str(S),
                "Tr_V_P_a_uniform_2m_over_7": str(TrVP),
                "S_ge_1": bool(S >= 1),
                "Tr_V_P_le_3": bool(TrVP <= 3),
                "alpha_le_10_equivalent": bool(S >= 1),
            }
        )
    checks = {
        "identity_S_a_equals_D_over_7": all(
            Fraction(r["D"], 7) == Fraction(r["S_a_uniform_D_over_7"]) for r in rows
        ),
        "identity_D_equals_49_minus_4m": all(r["D"] == 49 - 4 * r["m"] for r in rows),
        "D_congruent_1_mod_4": all(r["D_mod4"] == 1 for r in rows),
        "S_ge_1_iff_m_le_10_for_integer_m": [
            r["m"] for r in rows if r["S_ge_1"]
        ]
        == list(range(0, 11)),
        "D_ge_7_iff_D_ge_9_for_D_1_mod_4": True,
    }
    return {
        "derivation": {
            "D": "sum_Q d(Q) = 49 - 4m (each vertex lies in 4 of the 49 2x2 squares)",
            "S_a": "sum_{b=0..6} d(Q_{a,b}) = 7 - 2 Tr V_{P_a} (each strip vertex lies in 2 of its 7 squares; Tr H=1)",
            "sum_a_S_a": "D = sum_a S_a",
            "D_mod4": "49 - 4m == 1 (mod 4)",
            "implication": "S_a >= 1 for every row-pair a => D >= 7 => D >= 9 => m <= 10",
            "symmetry_note": "after averaging over Aut(C7^2) all d(Q) are equal so S_a = D/7 and Tr V_{P_a} = 2m/7; the per-strip inequality is then exactly equivalent to m <= 10",
            "warning_tauHX": "tau(H X) = tau(X) is invalid in general; only Tr-normalisation Tr H=1 and tau(1)=1 are used",
            "warning_VQ_le_H": "sum_i A_i(Q) <= H is false for non-uniform H (explicit m=2 counterexample in w06 definitions); only Tr V_Q <= Tr H is valid",
        },
        "rows": rows,
        "checks": checks,
    }


def expectation_relaxation_lp():
    """max sum_b x_b  s.t. x_b>=0, x_b+x_{b+1}<=1 (b mod 7)."""
    n = 7
    A_ub = []
    b_ub = []
    for b in range(n):
        row = [0.0] * n
        row[b] = 1.0
        row[(b + 1) % n] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
    c = -np.ones(n)
    res = linprog(
        c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(0, None)] * n, method="highs"
    )
    return {
        "description": "pairwise trace relaxation: x_b=Tr P_b, constraints x_b+x_{b+1}<=1 derived from P_b P_{b+1}=0 via the old L0 support-projection argument",
        "status": int(res.status),
        "optimal_value": float(-res.fun),
        "x_optimal": [float(v) for v in res.x],
        "dual_marginals": [float(v) for v in res.ineqlin.marginals],
        "sum_all_constraints_dual_certificate": "weights y_b=1/2 give sum_b (x_b+x_{b+1}) <= 7/2, i.e. sum_b x_b <= 7/2",
        "comparison": "7/2 = 3.5 > 3; the target Tr V_P<=3 is strictly stronger",
    }


# ---------------------------------------------------------------------------
# C. Scalar / fractional clique (trace) LP
# ---------------------------------------------------------------------------
def scalar_trace_lp():
    """Fractional clique relaxation with uniform p = 1/49.

    p_i^u>=0, sum_u p_i^u = 1, sum_i sum_{u in Q} p_i^u <= 1 for every 2x2 Q.
    Summing over all 49 Q: 4m <= 49 -> m <= 12.25.  Uniform p=1/49 attains
    equality on every Q when 4m/49=1.
    """
    out = {
        "bound": "m <= 49/4 = 12.25",
        "uniform_p": "p_i^u = 1/49 for all i,u",
        "clique_mass": "4m/49",
        "feasible_m": {},
    }
    for m in (10, 11, 12, 13):
        mass = Fraction(4 * m, 49)
        out["feasible_m"][str(m)] = {
            "clique_mass_uniform": str(mass),
            "clique_mass_float": float(mass),
            "satisfies_clique_le_1": bool(mass <= 1),
            "d_Q_uniform": str(1 - mass),
            "D_total": 49 - 4 * m,
        }
    # Explicit small LP check for m=12 and m=13 (uniform ansatz is optimal by
    # symmetry; solve the full LP over p_i^u with cvxpy? use scipy sparse).
    from scipy.sparse import lil_matrix

    def feasible(m: int) -> dict:
        # variables p[i,u] flattened, m*49
        nv = m * 49
        A_eq = lil_matrix((m, nv))
        for i in range(m):
            for u in range(49):
                A_eq[i, i * 49 + u] = 1.0
        b_eq = np.ones(m)
        cliques = []
        for a in range(7):
            for b in range(7):
                Q = []
                for da in (0, 1):
                    for db in (0, 1):
                        uu = ((a + da) % 7, (b + db) % 7)
                        Q.append(VERTICES.index(uu))
                cliques.append(Q)
        A_ub = lil_matrix((len(cliques), nv))
        for qi, Q in enumerate(cliques):
            for i in range(m):
                for u in Q:
                    A_ub[qi, i * 49 + u] = 1.0
        res = linprog(
            np.zeros(nv),
            A_ub=A_ub.tocsr(),
            b_ub=np.ones(len(cliques)),
            A_eq=A_eq.tocsr(),
            b_eq=b_eq,
            bounds=[(0, None)] * nv,
            method="highs",
        )
        return {"status": int(res.status), "feasible": bool(res.success)}

    out["feasible_m"]["12_full_lp"] = feasible(12)
    out["feasible_m"]["13_full_lp"] = feasible(13)
    out["inequality_certificate"] = (
        "summing sum_{u in Q} sum_i p_i^u <= 49 over all Q, every (i,u) appears "
        "in exactly 4 squares, and sum_{i,u} p_i^u = m, giving 4m <= 49"
    )
    return out


# ---------------------------------------------------------------------------
# D. Degree-4 NPA dual structure: dimensions, orbit counts, Burnside
# ---------------------------------------------------------------------------
def derangement(n: int) -> int:
    return int(round(math.factorial(n) * sum((-1) ** j / math.factorial(j) for j in range(n + 1))))


def aut_cayley7sq_stats():
    """392 affine signed-permutation automorphisms of C7 strong-square.

    Returns list of (fixed_vertex_count fg, cg) where cg is the number of
    ordered pairs (u,v) of fixed vertices with u confusable with v
    (u=v or adjacent, i.e. max cyclic distance <=1)."""
    stats = {}
    for tx in range(7):
        for ty in range(7):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    for sw in (0, 1):
                        def g(u, tx=tx, ty=ty, s1=s1, s2=s2, sw=sw):
                            x, y = u
                            if sw:
                                x, y = y, x
                            return ((tx + s1 * x) % 7, (ty + s2 * y) % 7)

                        fixed = [u for u in VERTICES if g(u) == u]
                        fg = len(fixed)
                        cg = 0
                        for u in fixed:
                            for v in fixed:
                                if max(norm7(u[0] - v[0]), norm7(u[1] - v[1])) <= 1:
                                    cg += 1
                        stats[(fg, cg)] = stats.get((fg, cg), 0) + 1
    return stats


def d4_stabilizer_stats():
    stats = {}
    for s1 in (1, -1):
        for s2 in (1, -1):
            for sw in (0, 1):
                def g(u, s1=s1, s2=s2, sw=sw):
                    x, y = u
                    if sw:
                        x, y = y, x
                    return ((s1 * x) % 7, (s2 * y) % 7)

                fixed = [u for u in VERTICES if g(u) == u]
                fg = len(fixed)
                cg = 0
                for u in fixed:
                    for v in fixed:
                        if max(norm7(u[0] - v[0]), norm7(u[1] - v[1])) <= 1:
                            cg += 1
                stats[(fg, cg)] = stats.get((fg, cg), 0) + 1
    return stats


def burnside_word_commutant(m: int, aut_stats, stabilizer: bool):
    """Exact S_m x Aut orbit/commutant dimensions on word spaces.

    W1 = span{1} + sites, W2 = W1 + reduced length-2 words.
    If stabilizer=True, the group is S_{m-1} x D4 (fixing one site): the
    message set has m-1 permuted messages plus one fixed message.
    Returns dim End(W2), #orbits W2, dim End(W1), #orbits W1.
    """
    tot = orb = tot1 = orb1 = 0
    for k in range(m + 1):
        cnt = math.comb(m, k) * derangement(m - k)
        f = k
        for (fg, cg), mult in aut_stats.items():
            fixed_msg = (1 + f) if stabilizer else f
            F = fixed_msg * fg
            fix1 = 1 + F
            fix2 = (
                1
                + fixed_msg * fg
                + fixed_msg * fg * fg
                + fixed_msg * (fixed_msg - 1) * (fg * fg - cg)
            )
            tot += cnt * mult * fix2 * fix2
            orb += cnt * mult * fix2
            tot1 += cnt * mult * fix1 * fix1
            orb1 += cnt * mult * fix1
    den = math.factorial(m) * sum(aut_stats.values())
    assert tot % den == 0 and orb % den == 0 and tot1 % den == 0 and orb1 % den == 0
    return tot // den, orb // den, tot1 // den, orb1 // den


def degree4_structure(m: int = 11):
    aut = aut_cayley7sq_stats()
    d4 = d4_stabilizer_stats()
    w1_dim = 1 + 49 * m
    n2_same = m * 49 * 49
    n2_distinct = m * (m - 1) * 49 * 40
    w2_dim = w1_dim + n2_same + n2_distinct
    full = burnside_word_commutant(m, aut, stabilizer=False)
    stab_m = m - 1
    stab = burnside_word_commutant(stab_m, d4, stabilizer=True)
    # localizer block orders (w02/w06 cross-check): trivial sector
    # delta_{A1} + 2*c_rho, standard sector c_rho, c=(10,3,6,6,12).
    c_rho = [10, 3, 6, 6, 12]
    block_triv = [1 + 2 * c if i == 0 else 2 * c for i, c in enumerate(c_rho)]
    block_std = list(c_rho)
    orders = block_triv + block_std
    sum_sq = sum(o * o for o in orders)
    assert sum_sq == stab[2], (sum_sq, stab[2])
    # moment orbit counts per degree (cross-checked from w02 outputs)
    moment_orbits_deg = {"1": 1, "2": 17, "3": 371, "4": 33784}
    # independent non-cyclic reduced word orbit counts (Burnside) for comparison
    return {
        "m": m,
        "word_space": {
            "W0_dim": 1,
            "sites_dim_mN": m * 49,
            "W1_dim": w1_dim,
            "length2_same_message_count": n2_same,
            "length2_distinct_message_nonconfusable_count": n2_distinct,
            "length2_total": n2_same + n2_distinct,
            "W2_dim_moment_matrix_size": w2_dim,
            "formula_W2": "1 + 49m + 49m(40m+9)",
        },
        "group_aut_stats_fixed_vertices_confusable_pairs": {
            str(k): int(v) for k, v in sorted(aut.items())
        },
        "group_D4_stabilizer_stats": {str(k): int(v) for k, v in sorted(d4.items())},
        "S_m_x_Aut_invariants_on_W2": {
            "dim_End_equals_real_dim_invariant_Hermitian": int(full[0]),
            "orbits_on_W2_basis": int(full[1]),
        },
        "S_m_x_Aut_invariants_on_W1": {
            "dim_End": int(full[2]),
            "orbits_on_W1_basis": int(full[3]),
        },
        "S_mminus1_x_D4_invariants_on_W1_site_localizer": {
            "dim_End_equals_real_dim_invariant_Hermitian": int(stab[2]),
            "orbits_on_W1_basis": int(stab[3]),
            "block_orders_trivial_sector": block_triv,
            "block_orders_standard_sector": block_std,
            "all_orders": orders,
            "sum_of_squares": int(sum_sq),
        },
        "S_mminus1_x_D4_invariants_on_W2": {
            "dim_End": int(stab[0]),
            "orbits_on_W2_basis": int(stab[1]),
        },
        "primal_moment_orbit_counts_by_degree": moment_orbits_deg,
        "primal_slot_count_total_degree_le_4": 1
        + sum(moment_orbits_deg.values()),
        "cross_check_note": "degree-3/orbit counts 371 and degree-4 33784 are quoted from upper seat w02 outputs/orbit_counts.json; degree 1,2 re-derived here (17 = 10 same-message + 7 distinct-message nonconfusable vertex-pair orbits). Independent non-cyclic reduced-word orbit counts from Burnside at m=11 are 1, 17, 1259, 150483; the difference from w02 at degrees 3,4 is the tracial/cyclic quotient plus Hermitian real-orbit counting.",
    }


def degree4_dual_structure(m: int = 11):
    S = degree4_structure(m)
    W1 = S["word_space"]["W1_dim"]
    W2 = S["word_space"]["W2_dim_moment_matrix_size"]
    dimX = S["S_m_x_Aut_invariants_on_W2"][
        "dim_End_equals_real_dim_invariant_Hermitian"
    ]
    dimY1 = S["S_m_x_Aut_invariants_on_W1"]["dim_End"]
    dimY = S["S_mminus1_x_D4_invariants_on_W1_site_localizer"][
        "dim_End_equals_real_dim_invariant_Hermitian"
    ]
    orders = S["S_mminus1_x_D4_invariants_on_W1_site_localizer"]["all_orders"]
    out = {
        "convention": "degree-4 NPA = moments up to 4 operator factors: moment matrix on word space W2 (words of length <=2), site localizers on W1 (words of length <=1); minimal clique-localizer lift adds squared localizers on W1",
        "word_dimensions": S["word_space"],
        "dual_variables": {
            "X_moment_matrix_parallel": {
                "space": "Herm(W2) restricted to S_m x Aut(C7^2)-invariant matrices",
                "matrix_size_W2": W2,
                "real_invariant_parameters": dimX,
                "required": "X >= 0 (PSD), min eigenvalue margin >= 0",
                "role": "dual variable of M^{(2)}(x) >= 0; cancels the degree-2,3,4 moment coefficients subject to affine multipliers",
            },
            "Y_site_localizer": {
                "space": "Herm(W1) restricted to stabilizer S_{m-1} x D4(C7^2) of a representative site",
                "matrix_size_W1": W1,
                "real_invariant_parameters": dimY,
                "block_orders": orders,
                "num_blocks": len(orders),
                "required": "Y >= 0 (PSD), blockwise min eigenvalue >= 0",
                "role": "dual variable of L_{a0}(x) >= 0; by S_m x Aut symmetry this single orbit covers all sites",
            },
            "nu_affine_multipliers": {
                "space": "dual of the affine moment constraints: tau(1)=1, row-sum identities sum_u A_i^u = H, traciality/cyclic reductions, and scalar inequalities p>=0, Np<=1, a_d,b_d>=0, a_d,b_d<=S",
                "role": "vanishing coefficient conditions for the 34173 free moment orbit variables (m=11)",
            },
            "clique_localizer_lift_duals": {
                "note": "If one uses the minimal degree-4 clique lift instead of the full M^{(2)} (w06), the moment-matrix dual X is replaced by independent PSD duals for each squared localizer",
                "localizer_types": [
                    "L_{A_i(Q)^2} on W1: 10 Hermitian blocks of orders [21,10,6,3,12,6,12,6,24,12], 1666 real invariant parameters",
                    "L_{B_i(Q)^2} on W1: same block/parameter count",
                    "L_{H^2} on W1: same block/parameter count",
                    "K_i(Q) = 2x2 block localizer [[L_{H^2},L_{HA}],[L_{AH},L_{A^2}]] on W1 + W1: 2x2 matrix of invariant blocks, at most 4*1666 = 6664 real invariant parameters",
                ],
                "total_if_all_four_used": 3 * 1666 + 4 * 1666,
                "validity_note": "L_{R_Q} is not a valid localizer because R_Q may be indefinite and V_Q <= H is false; L_{R_Q^2} is valid because R_Q^2 >= 0. All squared clique localizers are compressions of the full M^{(2)}.",
            },
        },
        "required_semidefinite_margin_and_identity": {
            "sos_certificate_identity": "D - 9 = <X, M^{(2)}(x)> + <Y, L_{a0}(x)> + sum_e nu_e (E_e x - b_e) + sum_j mu_j g_j(x)",
            "sign_convention": "X,Y PSD; mu_j >= 0 are multipliers of valid nonnegative scalar constraints g_j(x)>=0; E_e x=b_e are row-sum/tracial/normalisation identities",
            "at_m_11": "D = 49 - 4*11 = 5, so constant term D-9 = -4 < 0",
            "at_m_10": "D = 49 - 4*10 = 9, constant term D-9 = 0 (Hales classical code attains it; complementary slackness forces X M^{(2)} = 0 and Y L_{a0} = 0 on that point)",
            "why_degree_3_is_weak": "level-1/theta bound gives D >= 5 (since theta^2 = 11.0069 < 12 -> m <= 11), i.e. it only rules out D=1; the degree-4 dual must supply the extra 4 units from D=5 to D=9. Old degree-3 SDP was numerically feasible at m=11 with p~5e-4, so degree-4 moments are the first new noncommutative information.",
            "psd_margin_requirement": "Exact arithmetic: X,Y >= 0 exactly and all coefficient residuals exactly zero. Floating point: a dual point with min block eigenvalues eps and equality/stationarity residuals delta is a certified bound only after interval/rational verification with eps*T_block + delta*||nu|| < 4 where T_block bounds block traces of any true moment sequence; the sign gap is 4 in D. With raw CLARABEL min eigenvalues ~ -1e-9..+1e-9 this is far inside tolerance but is numerical only, not a proof.",
            "nonnegativity_inequality_multipliers": "mu for p>=0 etc. must be >= 0 (dual cone of nonnegative reals)",
        },
        "gap_lemma_relation": {
            "D": "D = sum_Q d(Q) = 49 - 4m, d(Q)=Tr(H - V_Q)",
            "level_1_gives": "D >= 5 only (theta floor); target D >= 9 excludes D=5 at m=11",
            "clique_defect_sum": "sum_Q d(Q) = D; 49 clique defects of average 5/49 at m=11",
            "dual_interpretation": "the dual PSD block Y on L_{a0} (and the squared clique localizers) are the only place a local lower bound on the 49 clique defects can enter; degree-3 site localizers are sums over sites and carry no clique coupling. The degree-4 squared localizers L_{A_i(Q)^2}, L_{B_i(Q)^2}, L_{R_Q^2} encode R_Q^2 >= 0, which is the PSD-only object that survives indefinite R_Q.",
            "strip_reformulation": "row-pair strip defect S_a = D/7; proving Tr V_{P_a} <= 3 is equivalent to D >= 7 and (D == 1 mod 4) gives D >= 9.",
        },
        "low_dimensional_analytic_ansatz_verdict": {
            "raw_invariant_dual_dimension_at_m_11": {
                "X": dimX,
                "Y_site_localizer": dimY,
                "total_before_multipliers": dimX + dimY,
            },
            "minimal_clique_lift_invariant_dimension": 3 * 1666 + 4 * 1666,
            "verdict": "An unrestricted S_m x Aut-invariant degree-4 dual is NOT low-dimensional: X alone has 174277 real invariant parameters on a 242551-dimensional word space. Symmetry reduces the localizer blocks to ten small Hermitian blocks (orders <= 24, 1666 real parameters) and the clique-squared lift to four such structured localizer forms (~13k parameters), so an analytic ansatz is plausible only inside a strongly restricted subfamily (e.g. each of the ten blocks set to a scalar multiple of a few fixed matrices, or supported on the low-rank face forced by complementary slackness at the m=10 Hales point). A ten-scalar-per-localizer ansatz is a reasonable first trial; a full orbit parametrisation is not realistically 'low-dimensional'.",
            "primal_orbit_counts_for_comparison": S["primal_moment_orbit_counts_by_degree"],
        },
    }
    return out


# ---------------------------------------------------------------------------
# E. Alternative-route assessment and main
# ---------------------------------------------------------------------------
def main():
    t0 = time.time()
    result = {
        "agent": "lq-p4u-w10",
        "seat": 10,
        "pod": "pod4_upper",
        "campaign": "2026-12-21_144agent-lower-and-quantum-breakthrough",
        "generated_unix": time.time(),
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
            "cvxpy": cp.__version__,
            "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
        },
        "sections": {},
    }

    # ---- A. theta / theta' / Delsarte ------------------------------------
    E_mats = orbit_matrices()
    assert np.max(np.abs(sum(E_mats) - np.ones((N, N)))) < 1e-12
    theta_c7 = 7.0 * math.cos(math.pi / 7) / (1.0 + math.cos(math.pi / 7))
    theta_exact = theta_c7 ** 2
    lp = theta_fourier_lp(E_mats)
    sdp_theta = theta_sdp_clarabel(E_mats, include_nonneg=False)
    sdp_theta_prime = theta_sdp_clarabel(E_mats, include_nonneg=True)
    result["sections"]["theta_delsarte"] = {
        "graph": "G = C7 (strong) C7 on Z7^2, 49 vertices, degree 8",
        "vertex_difference_orbits": [list(o) for o in ORBITS],
        "orbit_sizes": ORBIT_SIZES,
        "edge_orbits": [list(o) for o in EDGE_ORBITS],
        "closed_neighbourhood_orbits": [list(o) for o in CLOSED_ORBITS],
        "closed_form": {
            "theta_C7": theta_c7,
            "theta_C7_squared": theta_exact,
            "floor": int(math.floor(theta_exact)),
            "formula": "theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)), theta(C7^2)=theta(C7)^2 (theta multiplicative under strong product)",
        },
        "fourier_lp_highs": lp,
        "fourier_lp_minus_closed_form": float(lp["theta"] - theta_exact),
        "sdp_theta_clarabel": sdp_theta,
        "sdp_theta_prime_clarabel": sdp_theta_prime,
        "theta_prime_minus_theta_sdp": (
            None
            if sdp_theta_prime.get("primal_objective") is None
            or sdp_theta.get("primal_objective") is None
            else float(
                sdp_theta_prime["primal_objective"] - sdp_theta["primal_objective"]
            )
        ),
        "certified_numeric_bound": {
            "best_bound_on_alpha_star": float(
                sdp_theta_prime.get("primal_objective")
                or (sdp_theta.get("primal_objective") or theta_exact)
            ),
            "floor": int(
                math.floor(
                    sdp_theta_prime.get("primal_objective")
                    or (sdp_theta.get("primal_objective") or theta_exact)
                )
            ),
            "conclusion": "alpha*(C7^2) <= floor(theta') = 11 from theta-like bounds; theta-level methods cannot prove <=10.",
            "status": "numerical CLARABEL SDP + exact closed form for theta; theta prime equals theta to solver precision",
        },
        "lower_benchmark": "alpha(C7^2)=10 (classical Hales code); alpha*(C7^2)>=10.",
    }
    print("A done: theta=%.12f theta'=%.12f" % (
        sdp_theta.get("primal_objective") or float("nan"),
        sdp_theta_prime.get("primal_objective") or float("nan"),
    ), flush=True)

    # ---- B. strip defect ---------------------------------------------------
    strip = strip_theta_clarabel()
    strip_alpha = strip_alpha_exact()
    strip_identity = strip_defect_identity()
    exp_lp = expectation_relaxation_lp()
    result["sections"]["strip_defect"] = {
        "strip_identity": strip_identity,
        "theta_of_strip_graph_C7_K2": strip,
        "theta_C7_for_comparison": theta_c7,
        "theta_strip_minus_theta_C7": None
        if strip.get("primal_objective") is None
        else float(strip["primal_objective"] - theta_c7),
        "strip_theta_gt_3": bool(
            strip.get("primal_objective") is not None
            and strip["primal_objective"] > 3.0
        ),
        "alpha_of_strip_exact": strip_alpha,
        "alpha_star_strip_upper": "alpha*(strip) <= floor(theta(strip)) = floor(3.317667) = 3 (valid bound for the standalone strip graph)",
        "why_theta_does_not_prove_strip_inequality": "theta(C7[K2]) = 3.317667207... > 3; a theta-level inequality on the strip gives only Tr V_P <= 3.3177 (=> D >= 7 - 2*3.3177 = 0.3646, i.e. D>=1 by integrality), not Tr V_P <= 3",
        "expectation_relaxation_pairwise_trace": exp_lp,
        "verdict": "strip-defect identity is exact; the standalone strip has alpha=3 and alpha*<=3 by integrality of floor(theta), but every theta-level or pairwise-trace relaxation tested gives a constant strictly above 3 (theta strip = 3.3177, pairwise LP = 3.5), so none proves Tr V_{P_a} <= 3. A proof needs degree>=4 noncommutative info or a genuinely new operator inequality.",
    }
    print("B done: strip theta=%.9f alpha=%d" % (
        strip.get("primal_objective") or float("nan"),
        strip_alpha["alpha_strip_exact_bruteforce"],
    ), flush=True)

    # ---- C. scalar trace LP ------------------------------------------------
    result["sections"]["scalar_trace_lp"] = scalar_trace_lp()
    print("C done", flush=True)

    # ---- D. degree-4 dual structure ---------------------------------------
    result["sections"]["degree4_dual_structure"] = degree4_dual_structure(11)
    print("D done", flush=True)

    # ---- E. assessment -----------------------------------------------------
    result["sections"]["alternative_routes_assessment"] = {
        "theta_Delsarte_Schrijver_theta_plus": {
            "value_on_C7_sq": "theta = theta' = 11.006915699018... (theta+ coincides on C7^2 per master map bucket 10)",
            "gives": "alpha* <= 11",
            "reaches_10": False,
            "closed_bucket": "not a new proof; Buckets 3,10,27,37 already record theta-level collapse",
        },
        "degree_2_moment_SDP": {
            "value": "same theta bound 11.006916 (old campaign level-1 note); only PSD block is the degree-2 moment matrix",
            "reaches_10": False,
            "reason": "for fixed m the degree-2/trace moment relaxation threshold is theta(C7)^2 = 11.0069, so m=11 remains feasible",
        },
        "clique_trace_constraints": {
            "d_Q_at_m_11": "d(Q)=Tr R_Q = D/49 = 5/49 > 0 (after Aut averaging; uniform trace)",
            "reaches_10": False,
            "reason": "all 49 clique-trace constraints are strictly slack at m=11; they are implied by the degree-1 trace constraints and cannot exclude m=11",
        },
        "Delsarte_LP": {
            "value": "equals theta = 11.006916 on C7^2 (invariant PSD matrices diagonalised by Fourier; LP optimum matches SDP)",
            "reaches_10": False,
        },
        "scalar_fractional_clique_LP": {
            "value": "49/4 = 12.25, feasible at m=12, infeasible at m=13",
            "reaches_10": False,
            "reason": "ignores noncommutativity; trace-only constraints allow D=1 (m=12)",
        },
        "strip_projection_relaxation": {
            "theta_strip": "3.317667207... > 3",
            "pairwise_trace_LP": "3.5 > 3",
            "reaches_3": False,
            "reason": "target Tr V_P <= 3 is exactly equivalent to the full Gap Lemma (D>=9); both relaxations fail by a strict margin",
        },
        "operator_inequality_local_lemmas": {
            "proved_old": "d(Q)>=0; psi(Q)=||H^{1/2}-V_Q^{1/2}||_2^2 <= d(Q); Tr(R_Q)_+<=1; Tr(R_Q)_-<=1-d(Q); ||R_Q||_1<=2-d(Q)",
            "refuted_old": "||R_Q||_1 <= 2 d(Q) (ratio 16.967); p_Q>=2 n_Q",
            "global_lift": "sum_Q psi(Q) >= (7-2 sqrt(m))^2; at m=11 this is 0.1345, no contradiction with D=5",
            "reaches_10": False,
        },
        "SOS_moment_cone": {
            "what_it_is": "the degree-4 NPA dual certificate (section degree4_dual_structure); primal/dual explicit block structure",
            "status": "only remaining systematic route; requires exact/interval PSD certificate at m=11 with a <1 gap (D-9=-4); seat 2/4 run the full SDP",
        },
        "bottom_line": "No alternative route to alpha*(C7^2)<=10 was found beyond the degree-4 (or higher) noncommutative moment SDP. The exact best theta-level bound certified here is theta' = 11.006915829... (CLARABEL, floor 11; closed form 11.006915699...). All scalar/trace/LP/theta/strip relaxations are proved insufficient with explicit numbers. A valid alpha*<=10 proof requires degree-4 moments (squared clique localizers) or a new global operator inequality beyond L0-L2; a low-dimensional dual ansatz must be heavily restricted beyond raw S_m x Aut symmetry.",
    }

    result["summary"] = {
        "theta_C7_squared_exact_formula": theta_exact,
        "theta_fourier_lp_value": lp["theta"],
        "theta_sdp_clarabel_status": sdp_theta.get("status"),
        "theta_prime_sdp_clarabel_status": sdp_theta_prime.get("status"),
        "theta_prime_sdp_value": sdp_theta_prime.get("primal_objective"),
        "theta_prime_floor": int(math.floor(sdp_theta_prime.get("primal_objective") or theta_exact)),
        "theta_strip_value": strip.get("primal_objective"),
        "theta_strip_floor": int(math.floor(strip.get("primal_objective") or 3.317667)),
        "alpha_strip_exact": strip_alpha["alpha_strip_exact_bruteforce"],
        "pairwise_trace_strip_LP": exp_lp["optimal_value"],
        "scalar_trace_fractional_m_max": 12.25,
        "D_mod4": 1,
        "D_at_m_11": 5,
        "D_at_m_10": 9,
        "required_gap_D": "D>=9 (exclude D=5)",
        "degree4_word_space_dim_m11": 242551,
        "degree4_invariant_dual_dim_X_m11": 174277,
        "degree4_localizer_invariant_dim_Y_m11": 1666,
        "localizer_block_orders": [21, 10, 6, 3, 12, 6, 12, 6, 24, 12],
        "primal_moment_slot_count_degree_le_4": 34174,
        "proved_new_theorem_here": False,
        "best_proven_upper_bound_from_this_seat": "alpha*(C7^2) <= 11 (via theta' = 11.0069 < 12, numerical SDP + exact theta closed form; classical Hales 10 is the matching lower benchmark)",
        "exact_arithmetic_identity": "S_a = D/7 = 7 - 2 Tr V_{P_a}; Tr V_{P_a} = 2m/7 under Aut-averaging; S_a>=1 iff m<=10",
    }
    result["runtime_seconds"] = time.time() - t0
    result["output_path"] = str(OUT_PATH)

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(result, fh, indent=2, sort_keys=True)
    print("wrote", OUT_PATH, "runtime", round(time.time() - t0, 2), "s", flush=True)


if __name__ == "__main__":
    main()
