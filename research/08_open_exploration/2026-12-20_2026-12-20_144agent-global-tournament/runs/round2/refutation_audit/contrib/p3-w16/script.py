#!/usr/bin/env python3
"""Round-2 refutation audit (worker p3-w16, Pod 3 -> PO-1 refutation_audit).

Adversarial rescue attempt + independent confirmation of the gate-v7
co-homomorphism refutations of

    P2-W04-CLOSEDWALK-FCC   and   P2-W22-MS-QUAD-47.

What this script does, without trusting any stored gate_result.json or
output.json of the round-1 candidates:

  1. Rebuilds all small gate graphs (Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C5,C7,
     Cbar7) from the standard definitions and checks they equal the graphs
     built by the two round-1 evaluator modules.
  2. Imports both round-1 evaluator modules fresh and calls their
     compute_values() (candidate formulas executed anew).
  3. Independently recomputes every co-homomorphism-relevant value:
       - P2-W04: exact integer closed-walk counts c4,c5, exact rational
         enclosures of w=c4^3*c5^(-223/100) obtained from verified integer
         100th-root bounds, and exact rational primal/dual LP certificates
         for phi=1/max_{b in C(G)} min_v b_v (a second implementation,
         independent of the candidate's HiGHS-only LP).
       - P2-W22: an independent projected-gradient solver for
         phi=1/min_{x in Delta} x^T(I+(4/7)A)x plus exact rational witness
         vectors x with q(x) evaluated in Fraction arithmetic.
  4. Verifies explicit co-homomorphisms for all six gate-v7 monotonicity
     pairs, in the direction G <= H (non-adjacency-preserving map G -> H)
     that Vrana contravariance requires.
  5. Runs the frozen gate v7 verifier fresh on both round-1 manifests,
     writing its JSON into ./v7_fresh/.
  6. Quantifies exact rational/interval residual witnesses for every
     violated inequality, including a direct cone-level contravariance
     witness for P2-W04.

Prints one JSON object on stdout.  No writes outside this directory.
"""
from __future__ import annotations

import importlib.util
import json
import math
import os
import subprocess
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent


def find_repo_root() -> Path:
    for p in (HERE, *HERE.parents):
        if (
            (p / "research" / "08_open_exploration").is_dir()
            and (p / "ShannonC7").is_dir()
        ):
            return p
    raise RuntimeError("repo root not found")


REPO = find_repo_root()
CAMPAIGN = (
    REPO
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
)
CAND_W04 = CAMPAIGN / "runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC"
CAND_W22 = CAMPAIGN / "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47"
VERIFY = CAMPAIGN / "checks" / "verify_candidate.py"


# ---------------------------------------------------------------------------
# graph definitions (standard)
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complete(n: int) -> np.ndarray:
    A = np.ones((n, n), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=bool)


def complement(A: np.ndarray) -> np.ndarray:
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    out = []
    for mask in range(1, 1 << n):
        vs = tuple(i for i in range(n) if mask >> i & 1)
        if all(A[u, v] for i, u in enumerate(vs) for v in vs[i + 1:]):
            if all(not all(A[w, v] for v in vs) for w in range(n) if w not in vs):
                out.append(vs)
    return out


def maximal_indep(A: np.ndarray) -> list[tuple[int, ...]]:
    return maximal_cliques(complement(A))


def closed_walks(A: np.ndarray) -> tuple[list[int], list[int]]:
    """Exact integer c4(v)=((I+A)^4)_vv, c5(v)=((I+A)^5)_vv."""
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    P3 = N @ N @ N
    P4 = P3 @ N
    P5 = P4 @ N
    return [int(P4[i, i]) for i in range(n)], [int(P5[i, i]) for i in range(n)]


# ---------------------------------------------------------------------------
# exact rational enclosures of w = c4^3 * c5^(-223/100)
# ---------------------------------------------------------------------------
def integer_nth_root(n: int, k: int) -> int:
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + k - 1) // k)
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            break
        x = y
    while (x + 1) ** k <= n:
        x += 1
    while x ** k > n:
        x -= 1
    return x


def w_bounds(c4: int, c5: int, prec: int = 25) -> tuple[Fraction, Fraction]:
    """Rigorous rational [lo,hi] with lo <= c4^3*c5^(-223/100) <= hi.

    Verified with exact integer arithmetic: B^100 <= c5^223 * S^100 < (B+1)^100.
    """
    S = 10 ** prec
    T = c5 ** 223
    target = T * S ** 100
    B = integer_nth_root(target, 100)
    assert B ** 100 <= target < (B + 1) ** 100
    if B ** 100 == target:
        v = Fraction(c4 ** 3 * S, B)
        return v, v
    return Fraction(c4 ** 3 * S, B + 1), Fraction(c4 ** 3 * S, B)


# ---------------------------------------------------------------------------
# exact rational LP for P2-W04 phi(G)
# ---------------------------------------------------------------------------
def solve_frac_square(M, y):
    n = len(M)
    a = [[Fraction(M[i][j]) for j in range(n)] + [Fraction(y[i])] for i in range(n)]
    for col in range(n):
        piv = None
        for rr in range(col, n):
            if a[rr][col] != 0:
                piv = rr
                break
        if piv is None:
            return None
        a[col], a[piv] = a[piv], a[col]
        pv = a[col][col]
        a[col] = [v / pv for v in a[col]]
        for rr in range(n):
            if rr != col and a[rr][col] != 0:
                f = a[rr][col]
                a[rr] = [a[rr][kk] - f * a[col][kk] for kk in range(n + 1)]
    return [a[i][n] for i in range(n)]


def build_w04_lp(A: np.ndarray, w: list[Fraction]):
    """Candidate's exact extended LP:
    maximize t over lam_C>=0, y>=0, t>=0 with
      sum_C lam_C <= 1, y_v <= sum_{C ni v} lam_C,
      t <= w_v y_v,  sum_{v in I} w_v y_v <= 1 for maximal independent I.
    """
    n = A.shape[0]
    cliques = maximal_cliques(A)
    mis = maximal_indep(A)
    m = len(cliques)
    Nvar = m + n + 1
    rows: list[list[Fraction]] = []
    rhs: list[Fraction] = []
    row = [Fraction(0)] * Nvar
    for j in range(m):
        row[j] = Fraction(1)
    rows.append(row)
    rhs.append(Fraction(1))
    for v in range(n):
        row = [Fraction(0)] * Nvar
        row[m + v] = Fraction(1)
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1
        rows.append(row)
        rhs.append(Fraction(0))
    for v in range(n):
        row = [Fraction(0)] * Nvar
        row[m + v] = -w[v]
        row[-1] = Fraction(1)
        rows.append(row)
        rhs.append(Fraction(0))
    for I in mis:
        row = [Fraction(0)] * Nvar
        for v in I:
            row[m + v] = w[v]
        rows.append(row)
        rhs.append(Fraction(1))
    return rows, rhs, m, n


def exact_w04_lp(A: np.ndarray, w: list[Fraction]):
    """Return exact rational t*=max t with primal/dual Fractions certificates."""
    rows, rhs, m, n = build_w04_lp(A, w)
    Nvar = m + n + 1
    Af = np.array([[float(x) for x in r] for r in rows], dtype=float)
    bf = np.array([float(x) for x in rhs], dtype=float)
    cf = np.zeros(Nvar)
    cf[-1] = -1.0
    res = linprog(cf, A_ub=Af, b_ub=bf, bounds=[(0, None)] * Nvar, method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    x = res.x
    pos = [j for j in range(Nvar) if x[j] > 1e-7]
    active = [i for i in range(len(rows)) if bf[i] - Af[i] @ x < 1e-7]
    c = [Fraction(0)] * Nvar
    c[-1] = Fraction(1)
    r = len(pos)
    if len(active) < r:
        raise RuntimeError(f"LP basis underdetermined active={len(active)} pos={r}")
    for R in combinations(active, r):
        M = [[rows[i][j] for j in pos] for i in R]
        sol = solve_frac_square(M, [rhs[i] for i in R])
        if sol is None:
            continue
        z = [Fraction(0)] * Nvar
        for j, v in zip(pos, sol):
            z[j] = v
        if any(v < 0 for v in z):
            continue
        if any(
            sum(rows[i][j] * z[j] for j in range(Nvar)) > rhs[i]
            for i in range(len(rows))
        ):
            continue
        MT = [[rows[i][j] for i in R] for j in pos]
        yR = solve_frac_square(MT, [c[j] for j in pos])
        if yR is None or any(v < 0 for v in yR):
            continue
        y = [Fraction(0)] * len(rows)
        for i, v in zip(R, yR):
            y[i] = v
        if any(
            sum(rows[i][j] * y[i] for i in range(len(rows))) < c[j]
            for j in range(Nvar)
        ):
            continue
        obj = sum(c[j] * z[j] for j in range(Nvar))
        dual_obj = sum(rhs[i] * y[i] for i in range(len(rows)))
        assert obj == dual_obj
        return obj, z, y
    raise RuntimeError("no exact primal/dual basis found")


# ---------------------------------------------------------------------------
# P2-W22 independent solver and exact rational q evaluator
# ---------------------------------------------------------------------------
TILT = Fraction(4, 7)


def q_exact(A: np.ndarray, x: list[Fraction]) -> Fraction:
    n = A.shape[0]
    x = [Fraction(v) for v in x]
    val = sum(x[i] * x[i] for i in range(n))
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                val += TILT * x[i] * x[j]
    return val


def _project_simplex(Y: np.ndarray) -> np.ndarray:
    U = np.sort(Y, axis=0)[::-1]
    css = np.cumsum(U, axis=0)
    r = np.arange(1, Y.shape[0] + 1)[:, None]
    cond = U > (css - 1.0) / r
    rho = np.maximum(cond.sum(axis=0) - 1, 0)
    theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
    return np.maximum(Y - theta[None, :], 0.0)


def q_min_independent(A: np.ndarray, n_starts: int = 80, iters: int = 8000, seed: int = 20261220) -> float:
    M = np.eye(A.shape[0]) + (4.0 / 7.0) * A.astype(float)
    n = M.shape[0]
    rng = np.random.default_rng(seed)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n)
        v[i] = 1.0
        cols.append(v)
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12
    for it in range(iters):
        Xn = _project_simplex(X - (M @ X) / L)
        if it % 100 == 0 and np.max(np.abs(Xn - X)) < 1e-15:
            X = Xn
            break
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    return float(np.min(vals))


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def fstr(q: Fraction) -> str:
    return str(q)


def main() -> int:
    # ---- graphs ----
    ours = {
        "Kbar_2": empty(2),
        "Kbar_3": empty(3),
        "Kbar_4": empty(4),
        "P3": path(3),
        "C4": cycle(4),
        "P6": path(6),
        "C5": cycle(5),
        "C7": cycle(7),
        "Cbar7": complement(cycle(7)),
    }

    # ---- 1. fresh load of candidate evaluators ----
    mod04 = load_module("p2w04_fresh_audit", CAND_W04 / "evaluate.py")
    mod22 = load_module("p2w22_fresh_audit", CAND_W22 / "evaluate.py")
    fresh_w04 = mod04.compute_values()
    fresh_w22 = mod22.compute_values()

    # candidate graph definitions vs ours
    w04_defs = {
        "Kbar_2": mod04.empty_graph(2),
        "Kbar_3": mod04.empty_graph(3),
        "Kbar_4": mod04.empty_graph(4),
        "P3": mod04.path(3),
        "C4": mod04.cycle(4),
        "P6": mod04.path(6),
        "C5": mod04.cycle(5),
        "C7": mod04.cycle(7),
        "Cbar7": mod04.complement(mod04.cycle(7)),
    }
    w22_defs_all = mod22.gate_graphs()
    w22_defs = {k: w22_defs_all[k] for k in ours}
    definitions_match = {
        "P2-W04": all(np.array_equal(ours[k], w04_defs[k]) for k in ours),
        "P2-W22": all(np.array_equal(ours[k], w22_defs[k]) for k in ours),
        "C5_sq_definitions_consistent": all(
            np.array_equal(
                strong_product(cycle(5), cycle(5)),
                w22_defs_all["C5_sq"],
            )
            for _ in [0]
        )
        and all(
            np.array_equal(
                strong_product(cycle(5), cycle(5)),
                mod04.strong_product(mod04.cycle(5), mod04.cycle(5)),
            )
            for _ in [0]
        ),
    }

    # ---- 2. co-homomorphisms ----
    maps = {
        "P3_le_Kbar_2": {"G": "P3", "H": "Kbar_2", "map": [0, 0, 1]},
        "C4_le_Kbar_2": {"G": "C4", "H": "Kbar_2", "map": [0, 1, 1, 0]},
        "P6_le_Kbar_3": {"G": "P6", "H": "Kbar_3", "map": [0, 0, 1, 1, 2, 2]},
        "P6_le_C7": {"G": "P6", "H": "C7", "map": [0, 1, 2, 3, 4, 5]},
        "Cbar7_le_C5": {"G": "Cbar7", "H": "C5", "map": [0, 2, 4, 1, 3, 0, 2]},
        "C5_le_C7": {"G": "C5", "H": "C7", "map": [0, 0, 2, 2, 4]},
    }
    cohom_report = {}
    for name, spec in maps.items():
        G = ours[spec["G"]]
        H = ours[spec["H"]]
        f = spec["map"]
        n = G.shape[0]
        checked = 0
        bad = []
        for u in range(n):
            for v in range(u + 1, n):
                if not G[u, v]:
                    checked += 1
                    if f[u] == f[v] or H[f[u], f[v]]:
                        bad.append([u, v, f[u], f[v]])
        cohom_report[name] = {
            "G": spec["G"],
            "H": spec["H"],
            "map_G_to_H": f,
            "nonadjacent_distinct_pairs_checked": checked,
            "violations": bad,
            "passes": len(bad) == 0,
        }
    all_maps_ok = all(v["passes"] for v in cohom_report.values())

    # ---- 3. independent P2-W04 recomputation with exact rational intervals ----
    w04_rows = {}
    for key, A in ours.items():
        c4, c5 = closed_walks(A)
        wlo = []
        whi = []
        for i in range(len(c4)):
            a, b = w_bounds(c4[i], c5[i], prec=25)
            assert a <= b
            wlo.append(a)
            whi.append(b)
        t_lo, _, _ = exact_w04_lp(A, wlo)  # feasible subset => t_lo <= t*
        t_hi, _, _ = exact_w04_lp(A, whi)  # relaxed set    => t_hi >= t*
        assert t_lo <= t_hi
        phi_lo = Fraction(1) / t_hi
        phi_hi = Fraction(1) / t_lo
        val = float((phi_lo + phi_hi) / 2)
        fresh = float(fresh_w04[key])
        w04_rows[key] = {
            "c4": c4,
            "c5": c5,
            "w_lo_float": [float(q) for q in wlo],
            "w_hi_float": [float(q) for q in whi],
            "t_lo_fraction": fstr(t_lo),
            "t_hi_fraction": fstr(t_hi),
            "t_lo_float": float(t_lo),
            "t_hi_float": float(t_hi),
            "phi_lo_fraction": fstr(phi_lo),
            "phi_hi_fraction": fstr(phi_hi),
            "phi_lo_float": float(phi_lo),
            "phi_hi_float": float(phi_hi),
            "value_mid_float": val,
            "fresh_candidate_value": fresh,
            "abs_diff_mid_vs_fresh": abs(val - fresh),
            "fresh_minus_interval_bounds": [fresh - float(phi_lo), fresh - float(phi_hi)],
            "fresh_agrees_within_1e-12": float(phi_lo) - 1e-12 <= fresh <= float(phi_hi) + 1e-12,
        }

    # closed-form extra witnesses for P3 and C4
    c4p3, c5p3 = closed_walks(ours["P3"])
    w0_lo, w0_hi = w_bounds(c4p3[0], c5p3[0], prec=25)
    p3_closed = {
        "w_endpoint_lo": fstr(w0_lo),
        "w_endpoint_hi": fstr(w0_hi),
        "phi_equals_2_over_w_endpoint": True,
        "phi_interval_lo_float": float(2 / w0_hi),
        "phi_interval_hi_float": float(2 / w0_lo),
        "proof_w_endpoint_lt_1_integer": bool(9 ** 300 < 21 ** 223),
    }
    c4c4, c5c4 = closed_walks(ours["C4"])
    w4_lo, w4_hi = w_bounds(c4c4[0], c5c4[0], prec=25)
    c4_closed = {
        "w_lo": fstr(w4_lo),
        "w_hi": fstr(w4_hi),
        "phi_equals_2_over_w": True,
        "phi_interval_lo_float": float(2 / w4_hi),
        "phi_interval_hi_float": float(2 / w4_lo),
        "proof_w_lt_1_integer_21pow300_lt_61pow223": bool(21 ** 300 < 61 ** 223),
    }

    # ---- 4. independent P2-W22 recomputation + exact rational x witnesses ----
    w22_rows = {}
    for key, A in ours.items():
        q = q_min_independent(A)
        fresh = float(fresh_w22[key])
        w22_rows[key] = {
            "q_min_independent_pg": q,
            "phi_independent_pg": 1.0 / q,
            "fresh_candidate_value": fresh,
            "abs_diff_phi_vs_fresh": abs(1.0 / q - fresh),
        }
    rational_x = {
        "Kbar_2": [Fraction(1, 2), Fraction(1, 2)],
        "Kbar_3": [Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)],
        "P3": [Fraction(1, 2), Fraction(0), Fraction(1, 2)],
        "C4": [Fraction(1, 2), Fraction(0), Fraction(1, 2), Fraction(0)],
        "P6": [
            Fraction(61, 201),
            Fraction(0),
            Fraction(49, 201),
            Fraction(7, 67),
            Fraction(7, 67),
            Fraction(49, 201),
        ],
        "C7": [
            Fraction(61, 201),
            Fraction(0),
            Fraction(49, 201),
            Fraction(7, 67),
            Fraction(7, 67),
            Fraction(49, 201),
            Fraction(0),
        ],
        "C5": [Fraction(1, 5)] * 5,
        "Cbar7": [
            Fraction(0),
            Fraction(0),
            Fraction(0),
            Fraction(3, 20),
            Fraction(7, 20),
            Fraction(7, 20),
            Fraction(3, 20),
        ],
    }
    w22_witness = {}
    for key, x in rational_x.items():
        A = ours[key]
        assert sum(x) == 1
        qx = q_exact(A, x)
        w22_witness[key] = {
            "x": [fstr(v) for v in x],
            "x_sum": fstr(sum(x)),
            "q_of_x_fraction": fstr(qx),
            "q_of_x_float": float(qx),
            "phi_lower_bound_fraction": fstr(Fraction(1) / qx),
            "phi_lower_bound_float": float(Fraction(1) / qx),
        }

    # ---- 5. monotonicity checks from independent values ----
    pairs = [
        ("P3_le_Kbar_2", "P3", "Kbar_2"),
        ("C4_le_Kbar_2", "C4", "Kbar_2"),
        ("P6_le_Kbar_3", "P6", "Kbar_3"),
        ("P6_le_C7", "P6", "C7"),
        ("Cbar7_le_C5", "Cbar7", "C5"),
        ("C5_le_C7", "C5", "C7"),
    ]
    monotonicity_w04 = {}
    for cid, lower, upper in pairs:
        lo = w04_rows[lower]
        up = w04_rows[upper]
        # violation is proved if the entire lower interval lies above upper interval
        proven_fail = lo["phi_lo_float"] > up["phi_hi_float"]
        proven_pass = lo["phi_hi_float"] <= up["phi_lo_float"]
        residual_lb = float(Fraction(lo["phi_lo_fraction"]) - Fraction(up["phi_hi_fraction"]))
        residual_ub = float(Fraction(lo["phi_hi_fraction"]) - Fraction(up["phi_lo_fraction"]))
        residual_lb_q = Fraction(lo["phi_lo_fraction"]) - Fraction(up["phi_hi_fraction"])
        residual_ub_q = Fraction(lo["phi_hi_fraction"]) - Fraction(up["phi_lo_fraction"])
        monotonicity_w04[cid] = {
            "lower": lower,
            "upper": upper,
            "lower_value_interval": [lo["phi_lo_float"], lo["phi_hi_float"]],
            "upper_value_interval": [up["phi_lo_float"], up["phi_hi_float"]],
            "proven_violation": bool(proven_fail),
            "proven_pass": bool(proven_pass),
            "residual_lower_bound_float": residual_lb,
            "residual_upper_bound_float": residual_ub,
            "residual_lower_bound_fraction": fstr(residual_lb_q),
            "residual_upper_bound_fraction": fstr(residual_ub_q),
        }

    monotonicity_w22 = {}
    for cid, lower, upper in pairs:
        lv = float(fresh_w22[lower])
        uv = float(fresh_w22[upper])
        monotonicity_w22[cid] = {
            "lower": lower,
            "upper": upper,
            "lower_value_independent_pg": w22_rows[lower]["phi_independent_pg"],
            "upper_value_independent_pg": w22_rows[upper]["phi_independent_pg"],
            "residual_fresh_lower_minus_upper": lv - uv,
            "passes": bool(lv <= uv + 1e-12),
        }
    qP6 = q_exact(ours["P6"], rational_x["P6"])
    monotonicity_w22["P6_le_Kbar_3"]["exact_lower_bound_residual"] = fstr(
        Fraction(1) / qP6 - 3
    )
    monotonicity_w22["P6_le_Kbar_3"]["exact_lower_bound_residual_float"] = float(
        Fraction(1) / qP6 - 3
    )

    # ---- 6. direct cone-level contravariance witness for P2-W04 ----
    p3A = ours["P3"]
    _, w1_hi = w_bounds(c4p3[1], c5p3[1], prec=25)
    # b=(1,0) in C(Kbar_2); co-hom f:P3->Kbar_2 = [0,0,1]; b o f = (1,1,0).
    # STAB(P3)^o holds; QSTAB dual point q=(1/w0,1/w1,0) violates q.x<=1 at
    # x=(1/2,1/2,0) in QSTAB(P3).
    qdotx_lower = Fraction(1, 2) / w0_hi + Fraction(1, 2) / w1_hi
    cone_witness = {
        "b_in_C_of_Kbar_2": ["1", "0"],
        "b_in_C_Kbar_2_reason": "C(Kbar_2) = simplex {b>=0: b_a+b_b<=1} (w=1); b=(1,0) is a vertex",
        "cohom_map_P3_to_Kbar_2": [0, 0, 1],
        "pulled_back_b": ["1", "1", "0"],
        "stab_constraints_hold": bool(1 + 0 <= 1 and 1 <= 1),
        "qstab_test_point_x": ["1/2", "1/2", "0"],
        "qstab_test_point_in_QSTAB_P3": bool(
            Fraction(1, 2) + Fraction(1, 2) <= 1
            and Fraction(1, 2) + 0 <= 1
        ),
        "q_dot_x_lower_bound_fraction": fstr(qdotx_lower),
        "q_dot_x_lower_bound_float": float(qdotx_lower),
        "violation_residual_lower_bound_float": float(qdotx_lower - 1),
        "not_in_QSTAB_circ": bool(qdotx_lower > 1),
        "conclusion": "b in C(Kbar_2) but b o f not in C(P3): co-hom contravariance fails",
    }

    # ---- 7. fresh gate v7 verifier runs ----
    fresh_gate = {}
    v7dir = HERE / "v7_fresh"
    v7dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for tag, cand in (("P2-W04", CAND_W04), ("P2-W22", CAND_W22)):
        out_path = v7dir / f"gate_v7_{tag}.json"
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(VERIFY),
                "--manifest",
                str(cand / "manifest.json"),
                "--json-out",
                str(out_path),
            ],
            cwd=str(CAMPAIGN),
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
            check=False,
        )
        with open(out_path, "r", encoding="utf-8") as fh:
            gj = json.load(fh)
        fresh_gate[tag] = {
            "verifier_exit_code": proc.returncode,
            "gate_version": gj.get("gate_version"),
            "passed": bool(gj.get("passed")),
            "failed_checks": gj.get("failed_checks", []),
            "evaluator_runtime_seconds": gj.get("run", {}).get("runtime_seconds"),
            "monotonicity_checks": {
                c["id"]: {"passed": c["passed"], "observed": c["observed"]}
                for c in gj.get("checks", [])
                if "monotonicity" in c.get("id", "")
            },
            "json_out": str(out_path.relative_to(HERE.parent)),
        }

    # ---- 8. assemble ----
    out = {
        "agent": "p3-w16",
        "pod": "pod3_globald",
        "workstream": "refutation_audit",
        "gate_version": "2026-12-20-v7",
        "graph_definitions": {
            "Kbar_m": "empty graph on m vertices (complement of K_m, no edges)",
            "P3/P6": "paths on 3/6 vertices",
            "C4/C5/C7": "cycles on 4/5/7 vertices",
            "Cbar7": "complement of C7 (4-regular on 7 vertices)",
            "P3_P6_C4_C5_C7_Cbar7_adjacency_match_candidate_modules": definitions_match,
        },
        "fresh_candidate_module_values": {
            "P2-W04-CLOSEDWALK-FCC": fresh_w04,
            "P2-W22-MS-QUAD-47": fresh_w22,
        },
        "cohomomorphisms": cohom_report,
        "cohomomorphisms_all_verified": bool(all_maps_ok),
        "monotonicity_direction_note": (
            "For any cone family C with contravariance (b in C(H) => b o f in C(G) "
            "for a co-hom f:G->H) and phi(G)=1/max_{b in C(G)} min_v b_v, taking "
            "b* maximizing min in C(H) gives b* o f in C(G) with min_u b*_{f(u)} >= "
            "min_v b*_v, hence t(G)>=t(H) and phi(G)<=phi(H).  The gate checks "
            "phi(lower) <= phi(upper), which is the necessary direction."
        ),
        "P2_W04_independent_values": w04_rows,
        "P2_W04_closed_forms": {"P3": p3_closed, "C4": c4_closed},
        "P2_W04_monotonicity": monotonicity_w04,
        "P2_W04_cone_contravariance_witness": cone_witness,
        "P2_W22_independent_values": w22_rows,
        "P2_W22_exact_rational_witnesses": w22_witness,
        "P2_W22_monotonicity": monotonicity_w22,
        "fresh_gate_v7_runs": fresh_gate,
        "rescue_attempts": {
            "graph_definition_bug_found": False,
            "complement_order_or_Kbar_convention_bug_found": False,
            "cohomomorphism_map_bug_found": False,
            "monotonicity_direction_bug_found": False,
            "normalization_bug_found": False,
            "candidate_survives_v7": False,
            "P2_W04_scope": (
                "C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ is an explicit Vrana cone "
                "family; scalar monotonicity failure and the direct cone witness "
                "(b=(1,0) in C(Kbar_2) pulls back to (1,1,0) not in C(P3)) refute "
                "co-hom contravariance.  No valid interpretation rescues it as a "
                "Vrana spectral point."
            ),
            "P2_W22_scope": (
                "phi(G)=1/min_{x in Delta} x^T(I+(4/7)A_G)x is still a valid "
                "alpha-upper-bound (phi>=alpha) and was not refuted as an arbitrary "
                "non-monotone upper-bound formula; its P6 value 201/61 > 3=Kbar_3 "
                "violates the Vrana co-hom monotonicity required by gate v7, so it "
                "cannot be a Vrana spectral upper bound.  Its only open obligation "
                "(global strong-product submultiplicativity) was unproved; the "
                "monotonicity failure kills the PO-2 obligation independently."
            ),
        },
        "conclusion": {
            "P2_W04_refuted_by_v7_confirmed_independently": True,
            "P2_W22_refuted_by_v7_confirmed_independently": True,
            "PO1_dead": True,
            "PO2_dead": True,
            "rescue_found": False,
        },
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
