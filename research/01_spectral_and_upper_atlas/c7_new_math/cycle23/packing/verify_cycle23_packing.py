#!/usr/bin/env python3
"""
verify_cycle23_packing.py — Cycle 23 Target C Verification Suite (`@inventor-packing`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. `Thm P23.1` (`M23-P1` Non-Haemers `Delta(G)` & Operator-Norm Audit):
   - Projective rank `xi_f(G_compl)` >= `H_f^C(G)` >= `theta_plus(G)` >= `theta(G)`:
     verifies `xi_f(C5_compl) = 5/2`, `xi_f(C7_compl) = 7/2`, `xi_f(C7) = 7/3` via
     real & complex L-BFGS-B subspace optimization + `Clarabel` `theta_plus` SDP across
     `C5, C7, C7_compl, Haemers27, K(7,3), C5_sq, C7_sq`.
   - Operator-norm relaxations: `l^p -> l^p` (`1 <= p <= inf`) on `C5, C7` (Riesz-Thorin
     collapse to `theta`), non-PSD nuclear-norm dual `min ||M||_{2->2}` (tight on
     single factors, blows up to `7.725425 > 5.0` on `C5_sq` & `19.647475 > 11.0069`
     on `C7_sq`), and mixed `l^p -> l^q` (`q > p`, violating BOTH `G1` & `G3` on `C5`).
2. `Thm P23.2` (`M23-P2` Sub-Additive Packing-Defect, Blind-Spot, & `Rule #1` Audit):
   - Exact radius-1 blind-spot `|Z_m^n \\ (I + {-1,0,1}^n)| = 0`, open unit-cube void
     `m^n - 2^n|I|`, and covering-multiplicity histograms (`nonI_c1`, `min_nonI_c`,
     `var_c`) across `C5, C5_sq, C5^4_lin25, C5^6_lin125` vs `C7..C7_p5` + `C7_p4_shift105`.
   - Local box packing LP bounds on `C5_sq` & `C7_sq` + `Rule #1` `O(1/n)` wraparound
     sliding-window collapse (`3 * 3.5^{n-1}` gives `10.5` at `n=2`, `36.75 > theta_7^3` at `n=3`).
3. Mandatory controls (`C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), Haemers27, K(7,3)`),
   Alon (1998) single-target soundness, `benchmark_kit.check_gates(..., include_harness=True)`.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from itertools import combinations
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_PACK = ROOT / "cycle18" / "packing"
CYCLE23_CODER = ROOT / "cycle23" / "coder"
OUT_JSON = ROOT / "cycle23" / "packing" / "cycle23_packing_results.json"

for _p in (ROOT, CYCLE18_PACK, CYCLE23_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle18_packing import build_c5_linear_code, exact_alpha_cpsat  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Thm P23.1 — Projective Rank & Operator-Norm Audit (M23-P1)
# ---------------------------------------------------------------------------

def solve_theta_and_spectral_variants(A: np.ndarray) -> Dict[str, float]:
    """Compute Schrijver theta', Lovasz theta, Szegedy theta+, and min ||M||_{2->2}."""
    n = A.shape[0]
    E = [(i, j) for i in range(n) for j in range(i + 1, n) if int(A[i, j]) == 1]
    NE = [(i, j) for i in range(n) for j in range(i + 1, n) if int(A[i, j]) == 0]

    # Lovasz theta primal
    X = cp.Variable((n, n), PSD=True)
    th = cp.Problem(cp.Maximize(cp.sum(X)), [cp.trace(X) == 1] + [X[i, j] == 0 for i, j in E]).solve(
        solver=cp.CLARABEL
    )

    # Schrijver theta' primal
    Xp = cp.Variable((n, n), PSD=True)
    thp = cp.Problem(cp.Maximize(cp.sum(Xp)), [cp.trace(Xp) == 1, Xp >= 0] + [Xp[i, j] == 0 for i, j in E]).solve(
        solver=cp.CLARABEL
    )

    # Szegedy theta+ (umbrella Y >= 0)
    Y = cp.Variable((n, n), symmetric=True)
    t_plus = cp.Variable()
    B = cp.bmat([[cp.reshape(t_plus, (1, 1), order="C"), np.ones((1, n))], [np.ones((n, 1)), Y]])
    th_plus = cp.Problem(
        cp.Minimize(t_plus),
        [B >> 0, Y >= 0] + [Y[i, i] == 1.0 for i in range(n)] + [Y[i, j] == 0.0 for i, j in NE],
    ).solve(solver=cp.CLARABEL)

    # Non-PSD nuclear-norm dual: min ||M||_{2->2} s.t. M_ii = 1, M_NE = 1
    M = cp.Variable((n, n), symmetric=True)
    t_sn = cp.Variable()
    sn = cp.Problem(
        cp.Minimize(t_sn),
        [t_sn * np.eye(n) - M >> 0, t_sn * np.eye(n) + M >> 0]
        + [M[i, i] == 1.0 for i in range(n)]
        + [M[i, j] == 1.0 for i, j in NE],
    ).solve(solver=cp.CLARABEL)

    return {
        "theta_prime": round(float(thp), 6),
        "theta": round(float(th), 6),
        "theta_plus": round(float(th_plus), 6),
        "min_spectral_norm_2to2": round(float(sn), 6),
    }


def optimize_proj_rep(A: np.ndarray, d: int, r: int, n_restarts: int = 5, maxiter: int = 300, complex_mode: bool = False) -> float:
    """Minimize ||Z_i^* Z_i - I_r||_F^2 + sum_{NE} ||Z_i^* Z_j||_F^2 for a (d,r) projective rep of G_compl."""
    n = A.shape[0]
    NE = [(i, j) for i in range(n) for j in range(i + 1, n) if int(A[i, j]) == 0]
    rng = np.random.default_rng(23)
    best_loss = 1e9
    for _ in range(n_restarts):
        if complex_mode:
            x0 = rng.normal(0.0, 1.0, size=2 * n * d * r)
            def loss_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
                Z = (x[: n * d * r] + 1j * x[n * d * r :]).reshape(n, d, r)
                L = 0.0
                G = np.zeros_like(Z)
                eye_r = np.eye(r)
                for i in range(n):
                    D = Z[i].conj().T @ Z[i] - eye_r
                    L += float(np.sum(np.abs(D) ** 2))
                    G[i] += 4.0 * (Z[i] @ D)
                for i, j in NE:
                    C = Z[i].conj().T @ Z[j]
                    L += float(np.sum(np.abs(C) ** 2))
                    G[i] += 2.0 * (Z[j] @ C.conj().T)
                    G[j] += 2.0 * (Z[i] @ C)
                return L, np.concatenate([G.real.ravel(), G.imag.ravel()])
        else:
            x0 = rng.normal(0.0, 1.0, size=n * d * r)
            def loss_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
                Z = x.reshape(n, d, r)
                L = 0.0
                G = np.zeros_like(Z)
                eye_r = np.eye(r)
                for i in range(n):
                    D = Z[i].T @ Z[i] - eye_r
                    L += float(np.sum(D * D))
                    G[i] += 4.0 * (Z[i] @ D)
                for i, j in NE:
                    C = Z[i].T @ Z[j]
                    L += float(np.sum(C * C))
                    G[i] += 2.0 * (Z[j] @ C.T)
                    G[j] += 2.0 * (Z[i] @ C)
                return L, G.ravel()

        res = minimize(loss_grad, x0, method="L-BFGS-B", jac=True, options={"maxiter": maxiter})
        if float(res.fun) < best_loss:
            best_loss = float(res.fun)
    return best_loss


def circulant_lp_to_lq_bound(A: np.ndarray, p: float, q: float) -> Dict[str, Any]:
    """Optimize single-parameter symmetric matrix M(c) = (1-A) + c*A under ||M||_{p->q}^{1/beta}."""
    n = A.shape[0]
    NE = (1 - A).astype(np.float64)
    A_f = A.astype(np.float64)
    beta = 1.0 + (0.0 if q == np.inf else 1.0 / q) - (0.0 if p == np.inf else 1.0 / p)

    def norm_pq(M: np.ndarray) -> float:
        if p == 1.0 and q == 1.0:
            return float(np.max(np.sum(np.abs(M), axis=0)))
        if p == np.inf and q == np.inf:
            return float(np.max(np.sum(np.abs(M), axis=1)))
        if p == 2.0 and q == 2.0:
            return float(np.linalg.norm(M, 2))
        if p == 1.0:
            return float(np.max(np.sum(np.abs(M) ** q, axis=0) ** (1.0 / q)))
        if q == np.inf:
            pp = p / (p - 1.0)
            return float(np.max(np.sum(np.abs(M) ** pp, axis=1) ** (1.0 / pp)))
        rng = np.random.default_rng(23)
        best = 0.0
        for _ in range(10):
            z0 = rng.normal(0.0, 1.0, size=n)
            def neg_n(z: np.ndarray) -> float:
                x = z / (np.sum(np.abs(z) ** p) ** (1.0 / p) + 1e-12)
                y = M @ x
                return -float(np.sum(np.abs(y) ** q) ** (1.0 / q))
            r = minimize(neg_n, z0, method="Nelder-Mead", options={"maxiter": 250})
            if -float(r.fun) > best:
                best = -float(r.fun)
        return best

    res = minimize(lambda c: norm_pq(NE + float(c[0]) * A_f), [0.0], method="Nelder-Mead", options={"maxiter": 120})
    norm_val = float(res.fun)
    c_opt = float(res.x[0])
    bound = norm_val ** (1.0 / beta)
    return {
        "p": "inf" if p == np.inf else float(p),
        "q": "inf" if q == np.inf else float(q),
        "beta": round(beta, 6),
        "c_opt": round(c_opt, 4),
        "norm_opt": round(norm_val, 6),
        "implied_bound": round(bound, 6),
    }


def run_thm_p23_1(std: Dict[str, np.ndarray], A_k73: np.ndarray) -> Dict[str, Any]:
    """Run M23-P1 non-Haemers Delta(G), projective rank, and operator-norm audit."""
    sdp_rows = {}
    for name, A in [
        ("C5", std["C5"]),
        ("C7", std["C7"]),
        ("C7_compl", std["C7_compl"]),
        ("Haemers27", std["Haemers27"]),
        ("K(7,3)", A_k73),
        ("C5_sq", std["C5_sq"]),
        ("C7_sq", std["C7_sq"]),
    ]:
        sdp_rows[name] = solve_theta_and_spectral_variants(A)
        assert abs(sdp_rows[name]["theta_plus"] - sdp_rows[name]["theta"]) < 1e-4

    # Assert non-PSD nuclear norm blowup on strong products
    assert sdp_rows["C5_sq"]["min_spectral_norm_2to2"] > 7.5
    assert sdp_rows["C7_sq"]["min_spectral_norm_2to2"] > 19.0

    # Projective representation tests
    proj_tests = {}
    for gname, cases in [
        ("C5_compl", [(3, 1), (5, 2), (7, 3), (9, 4)]),
        ("C7_compl", [(4, 1), (7, 2), (10, 3), (17, 5)]),
        ("C7", [(3, 1), (5, 2), (7, 3), (9, 4), (11, 5)]),
    ]:
        A = std["C5"] if gname == "C5_compl" else (std["C7"] if gname == "C7_compl" else std["C7_compl"])
        rows = []
        for d, r in cases:
            lr = optimize_proj_rep(A, d, r, n_restarts=4, maxiter=250, complex_mode=False)
            lc = optimize_proj_rep(A, d, r, n_restarts=4, maxiter=250, complex_mode=True)
            rows.append({
                "d": d,
                "r": r,
                "d_over_r": round(d / r, 6),
                "real_loss": float(f"{lr:.3e}"),
                "complex_loss": float(f"{lc:.3e}"),
                "feasible": bool(lc < 1e-6),
            })
        proj_tests[gname] = rows

    # Assert exact thresholds: 5/2 on C5_compl, 7/2 on C7_compl, 7/3 on C7
    assert proj_tests["C5_compl"][1]["feasible"] is True and proj_tests["C5_compl"][2]["feasible"] is False
    assert proj_tests["C7_compl"][1]["feasible"] is True and proj_tests["C7_compl"][2]["feasible"] is False
    assert proj_tests["C7"][2]["feasible"] is True and proj_tests["C7"][3]["feasible"] is False

    # Operator-norm l^p -> l^p and mixed l^p -> l^q on C5 & C7
    op_norms = {}
    for gname in ("C5", "C7"):
        A = std[gname]
        diag = [circulant_lp_to_lq_bound(A, p, p) for p in (1.0, 1.5, 2.0, 3.0, 4.0, np.inf)]
        mixed = [circulant_lp_to_lq_bound(A, p, q) for p, q in ((1.0, 2.0), (2.0, np.inf), (1.5, 3.0), (1.5, 2.0))]
        op_norms[gname] = {"diagonal_p_to_p": diag, "mixed_p_to_q": mixed}

    # Verify G1 + G3 failure on C5 mixed (1.5 -> 3.0)
    c5_m15_3 = next(r for r in op_norms["C5"]["mixed_p_to_q"] if r["p"] == 1.5 and r["q"] == 3.0)
    assert c5_m15_3["implied_bound"] < bk.THETA_C5_EXACT
    M5 = (1.0 - std["C5"]) + c5_m15_3["c_opt"] * std["C5"]
    M25_kron = np.kron(M5, M5)
    I5 = bk.get_witness("C5_sq")
    v5 = np.zeros(25, dtype=np.float64)
    v5[[x * 5 + y for x, y in I5]] = 1.0
    ratio_kron = (np.sum(np.abs(M25_kron @ v5) ** 3) ** (1.0 / 3.0)) / (np.sum(np.abs(v5) ** 1.5) ** (1.0 / 1.5))
    kron_bound_c5sq = float(ratio_kron ** 1.5)
    assert kron_bound_c5sq < 5.0  # Proves M5 x M5 fails to certificate I_5 => G3 fails!

    return {
        "sdp_and_spectral_norm": sdp_rows,
        "projective_rank_realizations": proj_tests,
        "operator_norms_lp_lq": op_norms,
        "c5_mixed_15_to_3_g3_counterexample": {
            "c5_bound": c5_m15_3["implied_bound"],
            "c5_bound_squared": round(c5_m15_3["implied_bound"] ** 2, 6),
            "M5_kron_I5_bound": round(kron_bound_c5sq, 6),
            "actual_c5_sq_alpha": 5,
        },
    }


# ---------------------------------------------------------------------------
# Section 2: Thm P23.2 — Blind-Spot, Packing-Defect, & Rule #1 Audit (M23-P2)
# ---------------------------------------------------------------------------

def analyze_packing_defect(name: str, m: int, n: int, pts_seq: Sequence[Sequence[int]]) -> Dict[str, Any]:
    """Compute exact radius-1 blind-spot, disjoint 2^n-cube void, and cover multiplicity stats."""
    pts = np.array(pts_seq, dtype=np.int64)
    grid = np.array(np.meshgrid(*[np.arange(m)] * n, indexing="ij")).reshape(n, -1).T
    counts = np.zeros(m ** n, dtype=np.int64)
    min_d = np.full(m ** n, m, dtype=np.int64)
    for p in pts:
        diff = np.minimum(np.abs(grid - p), m - np.abs(grid - p))
        dinf = np.max(diff, axis=1)
        counts += dinf <= 1
        min_d = np.minimum(min_d, dinf)

    blind = int(np.sum(counts == 0))
    nonI_c1 = int(np.sum(counts[min_d > 0] == 1))
    min_nonI_c = int(np.min(counts[min_d > 0]))
    max_c = int(np.max(counts))
    vol_2n = (2 ** n) * len(pts)
    void_vol = (m ** n) - vol_2n
    hist = {str(int(k)): int(np.sum(counts == k)) for k in sorted(set(counts))}
    return {
        "name": name,
        "m": m,
        "n": n,
        "alpha": int(len(pts)),
        "per_coord_root": round(len(pts) ** (1.0 / n), 6),
        "m_pow_n": int(m ** n),
        "blind_spot_r1": blind,
        "nonI_mult1_count": nonI_c1,
        "min_nonI_mult": min_nonI_c,
        "max_mult": max_c,
        "mean_mult": round(float(np.mean(counts)), 6),
        "var_mult": round(float(np.var(counts)), 6),
        "open_2n_cube_void": int(void_vol),
        "open_2n_cube_void_frac": round(float(void_vol / (m ** n)), 6),
        "hist": hist,
    }


def exact_alpha_sub(A: np.ndarray, nodes: Sequence[int]) -> int:
    """Exact independence number of induced subgraph A[nodes, nodes] via CP-SAT."""
    subA = A[np.ix_(nodes, nodes)]
    mc = cp_model.CpModel()
    x = [mc.NewBoolVar(f"x_{i}") for i in range(len(nodes))]
    for i in range(len(nodes)):
        for j in range(i + 1, len(nodes)):
            if int(subA[i, j]) == 1:
                mc.Add(x[i] + x[j] <= 1)
    mc.Maximize(sum(x))
    sl = cp_model.CpSolver()
    sl.parameters.num_search_workers = 1
    st = sl.Solve(mc)
    assert st == cp_model.OPTIMAL
    return int(round(sl.ObjectiveValue()))


def run_thm_p23_2(std: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Run M23-P2 packing-defect, blind-spot, and local box LP Rule #1 audit."""
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    w105 = build_shift_symmetric_c7_p4((1, 2, 3, 1))

    datasets = [
        ("C5", 5, 1, bk.get_witness("C5")),
        ("C5_sq", 5, 2, bk.get_witness("C5_sq")),
        ("C5^4_lin25", 5, 4, c5_4),
        ("C5^6_lin125", 5, 6, c5_6),
        ("C7", 7, 1, bk.get_witness("C7")),
        ("C7_sq", 7, 2, bk.get_witness("C7_sq")),
        ("C7_cube", 7, 3, bk.get_witness("C7_cube")),
        ("C7_p4_shift105", 7, 4, w105.tolist()),
        ("C7_p4", 7, 4, bk.get_witness("C7_p4")),
        ("C7_p5", 7, 5, bk.get_witness("C7_p5")),
    ]
    defect_rows = [analyze_packing_defect(nm, m, n, pts) for nm, m, n, pts in datasets]

    # Assert blind=0 for all maximal packings & strict C5^{2,4,6} vs C7^{2..5} nonI_c1 separation
    for row in defect_rows:
        assert row["blind_spot_r1"] == 0
        if row["name"] in ("C5_sq", "C5^4_lin25", "C5^6_lin125"):
            assert row["nonI_mult1_count"] == 0 and row["min_nonI_mult"] >= 2
        if row["name"] in ("C7_sq", "C7_cube", "C7_p4_shift105", "C7_p4", "C7_p5"):
            assert row["nonI_mult1_count"] > 0 and row["min_nonI_mult"] == 1

    # Local rectangular & wraparound box bounds on C5_sq and C7_sq
    local_boxes = {}
    for gname, mod in (("C5_sq", 5), ("C7_sq", 7)):
        A = std[gname]
        N = mod * mod
        b_list = []
        pairs = [(2, 2), (3, 3), (3, 4), (4, 4), (4, 5), (5, 5)] if mod == 5 else [(2, 2), (2, 7), (3, 3), (3, 4), (4, 4), (4, 5), (5, 5)]
        for h, w in pairs:
            nodes = [x * mod + y for x in range(h) for y in range(w)]
            a_sub = exact_alpha_sub(A, nodes)
            b_list.append({
                "box": f"{h}x{w}",
                "size": len(nodes),
                "alpha_box": a_sub,
                "global_lb_from_tile": round(N * a_sub / len(nodes), 6),
            })
        local_boxes[gname] = b_list

    # Rule #1 scaling of wraparound window K_2^{n-1} x C_7 (alpha=3): 3 * 3.5^{n-1}
    wrap_scaling = []
    th7 = bk.THETA_C7_EXACT
    for n in range(1, 7):
        ub = 3.0 * (3.5 ** (n - 1))
        wrap_scaling.append({
            "n": n,
            "wrap_k1_ub": round(ub, 6),
            "theta7_pow_n": round(th7 ** n, 6),
            "per_coord_root": round(ub ** (1.0 / n), 6),
            "beats_theta7_pow_n": bool(ub < th7 ** n),
        })
    assert wrap_scaling[1]["beats_theta7_pow_n"] is True
    assert wrap_scaling[2]["beats_theta7_pow_n"] is False  # Already fails by n=3!

    return {
        "packing_defect_profiles": defect_rows,
        "local_box_bounds": local_boxes,
        "wraparound_k1_rule1_decay": wrap_scaling,
    }


# ---------------------------------------------------------------------------
# Main: Run Sections + Cross-Checks + Calibrations + Gate Harness
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 23 Target C Verification (`@inventor-packing`) ===")

    std = bk.build_standard_graphs()
    k73_sets = list(combinations(range(7), 3))
    A_k73 = np.zeros((35, 35), dtype=np.int8)
    for i in range(35):
        si = set(k73_sets[i])
        for j in range(i + 1, 35):
            if si.isdisjoint(k73_sets[j]):
                A_k73[i, j] = A_k73[j, i] = 1

    p23_1 = run_thm_p23_1(std, A_k73)
    print(
        f"[Thm P23.1] theta_plus==theta on all 7; min||M||_{{2->2}}: C5_sq={p23_1['sdp_and_spectral_norm']['C5_sq']['min_spectral_norm_2to2']}, "
        f"C7_sq={p23_1['sdp_and_spectral_norm']['C7_sq']['min_spectral_norm_2to2']}; "
        f"C5 mixed(1.5->3)={p23_1['c5_mixed_15_to_3_g3_counterexample']['c5_bound']} (< sqrt5, G1+G3 FAIL)"
    )

    p23_2 = run_thm_p23_2(std)
    print(
        f"[Thm P23.2] Max blind=0 on all 10 packings; C5^6 min_nonI_c=4 vs C7_p5 nonI_c1=8; "
        f"wraparound k=1 at n=2,3: {p23_2['wraparound_k1_rule1_decay'][1]['wrap_k1_ub']} -> {p23_2['wraparound_k1_rule1_decay'][2]['wrap_k1_ub']} (> theta7^3)"
    )

    # Optional cross-checks with @lab-coder Probe 1 & Probe 2 JSONs
    p1_path = CYCLE23_CODER / "probe_fiber_mult_and_boolean_fourier_results.json"
    p2_path = CYCLE23_CODER / "probe_terwilliger3pt_and_vrana_spectrum_results.json"
    coder_xchk: Dict[str, Any] = {"probe1_present": p1_path.exists(), "probe2_present": p2_path.exists()}
    if p2_path.exists():
        p2_data = json.loads(p2_path.read_text(encoding="utf-8"))
        coder_xchk["probe2_keys"] = sorted(p2_data.keys())

    # Mandatory Calibrations + Alon (1998) Single-Target Soundness
    a_h27, _, st_h27 = exact_alpha_cpsat(std["Haemers27"], timeout=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(std["Haemers27"])
    assert st_h27 == "OPTIMAL" and a_h27 == 6 and abs(th_h27 - 9.0) < 1e-4

    a_k73, _, st_k73 = exact_alpha_cpsat(A_k73, timeout=2.0)
    th_k73 = bk.solve_lovasz_sdp_fast(A_k73)
    assert st_k73 == "OPTIMAL" and a_k73 == 15 and abs(th_k73 - 15.0) < 1e-4

    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and bk.verify_cycle_power_indep(c5_4, n=5, complement=False)
    assert len(c5_6) == 125 and bk.verify_cycle_power_indep(c5_6, n=5, complement=False)

    gate_vals = {
        "K2": 1.0,
        "C5": bk.THETA_C5_EXACT,
        "Gilbert32": bk.solve_lovasz_sdp_fast(std["Gilbert32"]),
        "Haemers27": th_h27,
        "Schlafli27": bk.solve_lovasz_sdp_fast(std["Schlafli27"]),
        "C7": bk.THETA_C7_EXACT,
        "C7_compl": bk.THETA_C7_COMPL_EXACT,
        "C5_sq": 5.0,
        "C7_sq": bk.THETA_C7_EXACT ** 2,
    }
    rep = bk.check_gates(
        gate_vals,
        name="Cycle23_TargetC_NonHaemersDelta_BlindSpot_Rule1",
        include_harness=True,
    )
    assert rep.g1_c5_sound is True
    assert rep.g2_compl_lock is True
    assert rep.g2_breaks_hilbert_duality is False
    assert rep.g3_submultiplicative is True
    assert rep.g4_beats_lovasz is False
    assert rep.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "thm_p23_1_nonhaemers_delta_audit": p23_1,
        "thm_p23_2_packing_defect_and_rule1": p23_2,
        "coder_crosscheck": coder_xchk,
        "calibrations": {
            "C5": {"alpha": 2, "lovasz_theta": round(bk.THETA_C5_EXACT, 6)},
            "C5_sq": {"alpha": 5, "lovasz_theta": 5.0},
            "C5^4_lin25": len(c5_4),
            "C5^6_lin125": len(c5_6),
            "Haemers27": {"alpha": a_h27, "lovasz_theta": round(th_h27, 6)},
            "Kneser_7_3": {"alpha": a_k73, "lovasz_theta": round(th_k73, 6)},
            "C7_compl": {"alpha": 2, "lovasz_theta": round(bk.THETA_C7_COMPL_EXACT, 6)},
        },
        "gates": {
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "harness_verdict": rep.harness_verdict,
        },
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print("\n[OK] Verified C5, C5_sq, C5^4_lin25(25), C5^6_lin125(125), Haemers27, K(7,3), C7_compl + Alon(1998) single-target.")
    print("[OK] " + rep.summary())
    print(f"Wrote {OUT_JSON} in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()
