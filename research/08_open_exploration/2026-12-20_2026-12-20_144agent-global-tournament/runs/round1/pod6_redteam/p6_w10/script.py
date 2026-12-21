#!/usr/bin/env python3
"""Unified Calibration Compass Audit Harness (p6_w10, pod6_redteam).

Wraps `scripts/calibration_suite.py` and performs a single, self-verifying,
reproducible audit across all four Calibration Compass pillars:
  1. W32.3 Complement-Sacrifice Window bounds (exact cubic-field arithmetic,
     dual-solver CLARABEL + SCS SDP verification, Gate v7 co-homomorphism
     anchor verification, and canonical truth-table tests).
  2. Haemers G_27 = SRG(27, 10, 1, 5) positive control (exact rational Q-rank
     and F_p-rank verification of I_27 - G_27 showing Theta(G_27) <= 7 < 9 =
     vartheta(G_27), plus Hoffman/Lovasz exact formula and dual-solver SDP).
  3. C_5 control including nonlinear keyed-flat C_5^4 (exact M = 25 = sqrt(5)^4
     zero-conflict code, proof of non-linearity over F_5, spectral comparison
     against linear C_5^4, and A38-2 Gate G1 witness on C_5^5).
  4. G0 random-MIS null checks (deterministic ensembles on C_5^4, C_7^4, C_7^5
     benchmarked against nonlinear keyed-flat C_5^4, staged d=4 M=108, and
     staged d=5 M=367 using A38-3 KL-to-P_mm, additive energy, Fourier peak,
     Hamming b=1 mass share, and all-(+-3) corner enrichment).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
    --json-out output.json
"""
from __future__ import annotations

import argparse
import decimal
import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np

# Locate repository root reliably from this script's location.
REPO_ROOT = next(
    p for p in Path(__file__).resolve().parents if (p / "scripts" / "calibration_suite.py").is_file()
)
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts import calibration_suite as cs  # noqa: E402

WITNESS_D4_PATH = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
)
WITNESS_D5_PATH = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
)


def _solve_vartheta_with_meta(A: np.ndarray, solver: str) -> dict[str, Any]:
    """Solve primal Lovasz vartheta SDP and return value + solver diagnostics."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    kwargs: dict[str, Any] = {}
    if solver == "CLARABEL":
        kwargs = {"tol_gap_abs": 1e-11, "tol_gap_rel": 1e-11, "tol_feas": 1e-11}
    elif solver == "SCS":
        kwargs = {"eps": 1e-9, "max_iters": 20000}
    prob.solve(solver=solver, **kwargs)
    val = float(prob.value) if prob.value is not None else float("nan")
    Xval = X.value
    if Xval is not None:
        Xsym = 0.5 * (Xval + Xval.T)
        min_eig = float(np.linalg.eigvalsh(Xsym)[0])
        trace_err = float(abs(np.trace(Xsym) - 1.0))
        edge_err = float(np.max(np.abs(Xsym[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    else:
        min_eig = float("nan")
        trace_err = float("nan")
        edge_err = float("nan")
    return {
        "solver": solver,
        "status": str(prob.status),
        "value": val,
        "min_eig_X": min_eig,
        "trace_err": trace_err,
        "max_edge_err": edge_err,
    }


def _decimal_cos_pi_over_7(prec: int = 60) -> decimal.Decimal:
    """Compute rho = 2*cos(pi/7), the largest real root of r^3 - r^2 - 2r + 1 = 0."""
    with decimal.localcontext() as ctx:
        ctx.prec = prec
        r = decimal.Decimal(2) * decimal.Decimal(str(math.cos(math.pi / 7.0)))
        for _ in range(12):
            f = r**3 - r**2 - decimal.Decimal(2) * r + decimal.Decimal(1)
            fp = decimal.Decimal(3) * r**2 - decimal.Decimal(2) * r - decimal.Decimal(2)
            r = r - f / fp
        return r


def _build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def _build_petersen() -> np.ndarray:
    """Petersen graph = Kneser graph KG(5, 2) (10 vertices, 15 edges)."""
    subsets = list(itertools.combinations(range(5), 2))
    assert len(subsets) == 10
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        si = set(subsets[i])
        for j in range(i + 1, 10):
            if not (si & set(subsets[j])):
                A[i, j] = 1
                A[j, i] = 1
    assert np.all(A.sum(axis=1) == 3)
    return A


def _verify_cohomomorphism(A_G: np.ndarray, A_H: np.ndarray, mapping: list[int]) -> bool:
    """Check f: V(G) -> V(H) is a co-homomorphism G <= H (i.e., homomorphism Gbar -> Hbar).

    Required: for all u != v, A_G[u, v] == 0 => mapping[u] != mapping[v] and
    A_H[mapping[u], mapping[v]] == 0.
    """
    n_g = A_G.shape[0]
    n_h = A_H.shape[0]
    if len(mapping) != n_g or any(not (0 <= y < n_h) for y in mapping):
        return False
    for u in range(n_g):
        for v in range(u + 1, n_g):
            if A_G[u, v] == 0:
                fu, fv = mapping[u], mapping[v]
                if fu == fv or A_H[fu, fv] != 0:
                    return False
    return True


def _find_cohomomorphism(A_G: np.ndarray, A_H: np.ndarray) -> list[int] | None:
    """Simple backtracking search for a co-homomorphism G <= H on small graphs."""
    n_g = A_G.shape[0]
    n_h = A_H.shape[0]
    non_nb_g = [[v for v in range(u) if A_G[u, v] == 0] for u in range(n_g)]
    assign = [-1] * n_g

    def dfs(u: int) -> bool:
        if u == n_g:
            return True
        for y in range(n_h):
            ok = True
            for v in non_nb_g[u]:
                fv = assign[v]
                if y == fv or A_H[y, fv] != 0:
                    ok = False
                    break
            if ok:
                assign[u] = y
                if dfs(u + 1):
                    return True
        assign[u] = -1
        return False

    return assign if dfs(0) else None


def _exact_rank_q(matrix: np.ndarray) -> int:
    """Exact rank over Q via Fraction Gaussian elimination."""
    rows = [[Fraction(int(x)) for x in row] for row in matrix]
    nrows = len(rows)
    ncols = len(rows[0])
    r = 0
    for c in range(ncols):
        pivot = None
        for i in range(r, nrows):
            if rows[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        pv = rows[r][c]
        rows[r] = [val / pv for val in rows[r]]
        for i in range(nrows):
            if i != r and rows[i][c] != 0:
                factor = rows[i][c]
                rows[i] = [rows[i][j] - factor * rows[r][j] for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def _exact_rank_fp(matrix: np.ndarray, p: int) -> int:
    """Exact rank over finite field F_p via modular Gaussian elimination."""
    M = [[int(x) % p for x in row] for row in matrix]
    nrows = len(M)
    ncols = len(M[0])
    r = 0
    for c in range(ncols):
        pivot = None
        for i in range(r, nrows):
            if M[i][c] != 0:
                pivot = i
                break
        if pivot is None:
            continue
        M[r], M[pivot] = M[pivot], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(val * inv) % p for val in M[r]]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                factor = M[i][c]
                M[i] = [(M[i][j] - factor * M[r][j]) % p for j in range(ncols)]
        r += 1
        if r == nrows:
            break
    return r


def _exact_alpha_bruteforce_small(A: np.ndarray) -> int:
    """Exact independence number alpha(G) for small graphs (n <= 12)."""
    n = A.shape[0]
    assert n <= 12
    best = 0
    for r in range(n, 0, -1):
        for comb in itertools.combinations(range(n), r):
            ok, _ = cs.verify_independent_set(A, list(comb))
            if ok:
                return r
    return best


def _code_metrics_torus(q: int, d: int, verts: np.ndarray) -> dict[str, Any]:
    """Compute exact zero-conflict check, difference-distribution KL to P_mm,
    additive energy, and Fourier statistics for a vertex subset in C_q^{⊠ d}.
    """
    verts = np.asarray(verts, dtype=np.int32)
    M = int(verts.shape[0])
    assert verts.shape == (M, d)
    # Check uniqueness
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    flat_ids = verts.astype(np.int64) @ pows
    assert len(np.unique(flat_ids)) == M, "Duplicate vertices in code"

    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(verts.T)] = 1.0
    fft_vals = np.fft.fftn(grid)
    power = np.abs(fft_vals) ** 2
    auto = np.rint(np.fft.ifftn(power).real).astype(np.int64)

    # Exact closed-ball mask {-1, 0, 1}^d mod q (edges + origin)
    closed_ball = np.zeros((q,) * d, dtype=bool)
    shifts = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32) % q
    closed_ball[tuple(shifts.T)] = True
    origin = (0,) * d
    edge_mask = closed_ball.copy()
    edge_mask[origin] = False
    non_edge_mask = ~closed_ball

    edge_conflicts_ordered = int(auto[edge_mask].sum())
    assert edge_conflicts_ordered % 2 == 0
    edge_conflicts = edge_conflicts_ordered // 2
    assert int(auto[origin]) == M

    n_non_edges = int(non_edge_mask.sum())
    assert n_non_edges == q**d - 3**d

    nz_counts = auto[non_edge_mask]
    total_pairs = int(nz_counts.sum())
    if edge_conflicts == 0:
        assert total_pairs == M * (M - 1)

    p_nz = nz_counts.astype(np.float64) / float(total_pairs)
    u = 1.0 / float(n_non_edges)
    pos = p_nz > 0.0
    kl_nz_nats = float(np.sum(p_nz[pos] * np.log(p_nz[pos] / u)))
    kl_nz_per_d_nats = kl_nz_nats / float(d)
    rel_l2_nz = float(np.linalg.norm(p_nz - u) / math.sqrt(float(n_non_edges) * u * u))
    supp_frac = float(np.sum(nz_counts > 0)) / float(n_non_edges)

    # Additive energy E_add = sum_{delta} auto[delta]^2 = (1/N) * sum_{chi} |xhat(chi)|^4
    e_add = int(np.sum(auto * auto))
    e_add_norm = float(e_add) / float(M**3)

    # Fourier non-DC statistics (with standard unnormalized DFT so xhat(0) = M)
    dc = origin
    abs_fft = np.abs(fft_vals)
    abs_fft_ndc = abs_fft.copy()
    abs_fft_ndc[dc] = 0.0
    max_non_dc_ratio = float(np.max(abs_fft_ndc) / float(M))

    non_principal_mass = float(np.sum(power) - power[dc])
    # Hamming weight of frequency character chi in Z_q^d, plus Lovasz negative-eig shell b:
    # for odd cycle C_q, the minimum eigenvalue of A_{C_q} occurs at chi_j in {(q-1)//2, (q+1)//2}
    # (i.e. {3,4} for q=7, {2,3} for q=5).
    coords = np.indices((q,) * d)
    hamming_w = np.zeros((q,) * d, dtype=np.int32)
    neg_coords = ((q - 1) // 2, (q + 1) // 2)
    lov_b = np.zeros((q,) * d, dtype=np.int32)
    for j in range(d):
        hamming_w += (coords[j] != 0).astype(np.int32)
        lov_b += np.isin(coords[j], neg_coords).astype(np.int32)
    coord_w1_share = (
        float(np.sum(power[hamming_w == 1])) / non_principal_mass if non_principal_mass > 0 else 0.0
    )
    ndc_mask = hamming_w > 0
    lov_b1_share = (
        float(np.sum(power[ndc_mask & (lov_b == 1)])) / non_principal_mass
        if non_principal_mass > 0
        else 0.0
    )
    lov_b123_share = (
        float(np.sum(power[ndc_mask & (lov_b >= 1) & (lov_b <= 3)])) / non_principal_mass
        if non_principal_mass > 0
        else 0.0
    )

    # Symmetric maximum-distance corner count (e.g. (+-3, ..., +-3) for q=7)
    out: dict[str, Any] = {
        "M": M,
        "rate": float(M ** (1.0 / d)),
        "edge_conflicts": edge_conflicts,
        "n_non_edges": n_non_edges,
        "diff_support_frac": supp_frac,
        "kl_nz_nats": kl_nz_nats,
        "kl_nz_per_d_nats": kl_nz_per_d_nats,
        "rel_l2_nz": rel_l2_nz,
        "additive_energy": e_add,
        "additive_energy_over_M3": e_add_norm,
        "max_non_dc_fourier_over_M": max_non_dc_ratio,
        "coord_weight1_non_principal_mass_share": coord_w1_share,
        "lovasz_b1_shell_share": lov_b1_share,
        "lovasz_b1_to_b3_shell_share": lov_b123_share,
    }
    if q == 7:
        corners = np.array(list(itertools.product((3, 4), repeat=d)), dtype=np.int32)
        corner_sum = int(auto[tuple(corners.T)].sum())
        expected_corner_sum = float(total_pairs) * (float(2**d) / float(n_non_edges))
        out["diag_pm3_count"] = corner_sum
        out["diag_pm3_expected_Pmm"] = expected_corner_sum
        out["diag_pm3_enrichment"] = corner_sum / expected_corner_sum if expected_corner_sum > 0 else 0.0
    return out


def _sample_random_greedy_mis_torus(
    q: int, d: int, rng: np.random.Generator
) -> np.ndarray:
    """Fast vectorized uniformly random greedy MIS on C_q^{⊠ d}."""
    N = q**d
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    nb_shifts = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int32)
    # Precompute flat neighbor coordinates using modular indexing per trial? Even simpler: array indexing.
    alive = np.ones((q,) * d, dtype=bool)
    order = rng.permutation(N)
    chosen: list[np.ndarray] = []
    for flat_idx in order:
        rem = int(flat_idx)
        coord = np.empty(d, dtype=np.int32)
        for j in range(d):
            coord[j] = rem // int(pows[j])
            rem %= int(pows[j])
        tc = tuple(int(x) for x in coord)
        if not alive[tc]:
            continue
        chosen.append(coord)
        nb = (coord[None, :] + nb_shifts) % q
        alive[tuple(nb.T)] = False
    return np.stack(chosen, axis=0)


def _summarize_ensemble(
    label: str,
    q: int,
    d: int,
    n_trials: int,
    rng: np.random.Generator,
    references: dict[str, np.ndarray],
) -> dict[str, Any]:
    """Run n_trials random greedy MIS samples and compare reference codes against the null."""
    keys = [
        "M",
        "rate",
        "diff_support_frac",
        "kl_nz_per_d_nats",
        "rel_l2_nz",
        "additive_energy_over_M3",
        "max_non_dc_fourier_over_M",
        "coord_weight1_non_principal_mass_share",
        "lovasz_b1_shell_share",
        "lovasz_b1_to_b3_shell_share",
    ]
    if q == 7:
        keys.append("diag_pm3_enrichment")

    trial_metrics: list[dict[str, Any]] = []
    for _ in range(n_trials):
        mis = _sample_random_greedy_mis_torus(q, d, rng)
        m = _code_metrics_torus(q, d, mis)
        assert m["edge_conflicts"] == 0
        trial_metrics.append(m)

    null_summary: dict[str, Any] = {}
    for k in keys:
        arr = np.array([tm[k] for tm in trial_metrics], dtype=np.float64)
        null_summary[k] = {
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr, ddof=1)) if n_trials > 1 else 0.0,
            "min": float(np.min(arr)),
            "max": float(np.max(arr)),
        }

    ref_results: dict[str, Any] = {}
    for ref_name, ref_verts in references.items():
        rm = _code_metrics_torus(q, d, ref_verts)
        assert rm["edge_conflicts"] == 0, f"Reference {ref_name} has conflicts!"
        zscores: dict[str, float | None] = {}
        for k in keys:
            sd = null_summary[k]["std"]
            zscores[k] = float((rm[k] - null_summary[k]["mean"]) / sd) if sd > 0 else None
        ref_results[ref_name] = {
            "metrics": rm,
            "z_score_vs_null": zscores,
            "kl_nz_per_d_lower_than_null_mean": bool(
                rm["kl_nz_per_d_nats"] < null_summary["kl_nz_per_d_nats"]["mean"]
            ),
            "size_exceeds_null_max": bool(rm["M"] > null_summary["M"]["max"]),
        }

    return {
        "label": label,
        "q": q,
        "d": d,
        "num_vertices": q**d,
        "n_trials": n_trials,
        "null_summary": null_summary,
        "references": ref_results,
    }


def _check_f5_affine_structure(pts: np.ndarray) -> dict[str, Any]:
    """Check whether a subset of F_5^d is closed under addition/affine ops mod 5."""
    pts_mod = (pts % 5).astype(np.int32)
    pt_set = {tuple(int(x) for x in p) for p in pts_mod}
    p0 = pts_mod[0]
    shifted = (pts_mod - p0) % 5
    shifted_set = {tuple(int(x) for x in p) for p in shifted}
    n = len(shifted)
    add_closed = True
    bad_pair = None
    for i in range(n):
        for j in range(i, n):
            s = tuple(int((shifted[i, k] + shifted[j, k]) % 5) for k in range(shifted.shape[1]))
            if s not in shifted_set:
                add_closed = False
                bad_pair = {
                    "x_minus_p0": [int(x) for x in shifted[i]],
                    "y_minus_p0": [int(x) for x in shifted[j]],
                    "sum_mod5": list(s),
                }
                break
        if not add_closed:
            break
    # Affine rank over F_5 = rank_F5 of shifted points
    aff_rank = _exact_rank_fp(shifted, 5)
    # Check invariance under translation (not needed if shifted has 0)
    return {
        "size": n,
        "is_coset_of_F5_subspace": add_closed,
        "F5_affine_rank": aff_rank,
        "origin_shifted_closure_witness_failure": bad_pair,
        "basepoint": [int(x) for x in p0],
        "contains_zero": (0,) * pts_mod.shape[1] in pt_set,
    }


def _audit_w32_3() -> dict[str, Any]:
    with decimal.localcontext() as ctx:
        ctx.prec = 60
        rho = _decimal_cos_pi_over_7(60)
        cubic_res = rho**3 - rho**2 - decimal.Decimal(2) * rho + decimal.Decimal(1)
        v_c7 = decimal.Decimal(7) * rho / (decimal.Decimal(2) + rho)
        v_c7c_frac = decimal.Decimal(1) + decimal.Decimal(2) / rho
        v_c7c_poly = decimal.Decimal(5) + decimal.Decimal(2) * rho - decimal.Decimal(2) * rho**2
        sqrt5 = decimal.Decimal(5).sqrt()
        prod_err = abs(v_c7 * v_c7c_poly - decimal.Decimal(7))
        poly_err = abs(v_c7c_frac - v_c7c_poly)
        assert abs(cubic_res) < decimal.Decimal("1e-55")
        assert prod_err < decimal.Decimal("1e-55")
        assert poly_err < decimal.Decimal("1e-55")

        window_width = sqrt5 - v_c7c_poly
        lean_lb = decimal.Decimal(str(cs.THETA_LOWER_LEAN))
        c23_lb = decimal.Decimal(str(cs.THETA_LOWER_C23))
        rho_330 = decimal.Decimal("3.30")
        slices = {
            "at_THETA_LOWER_LEAN": [
                str(decimal.Decimal(7) / lean_lb),
                str(sqrt5),
            ],
            "at_THETA_LOWER_C23": [
                str(decimal.Decimal(7) / c23_lb),
                str(sqrt5),
            ],
            "at_3.30": [
                str(decimal.Decimal(7) / rho_330),
                str(sqrt5),
            ],
        }

    # Build graphs
    A5 = cs.build_cycle(5)
    A7 = cs.build_cycle(7)
    A7c = cs.build_complement(A7)
    A5_sq = cs.strong_product(A5, A5)
    A7_sq = cs.strong_product(A7, A7)
    A7_x_A7c = cs.strong_product(A7, A7c)
    K2c = np.zeros((2, 2), dtype=np.int8)
    K3c = np.zeros((3, 3), dtype=np.int8)
    P3 = _build_path(3)
    C4 = cs.build_cycle(4)
    P6 = _build_path(6)
    C9 = cs.build_cycle(9)
    Pet = _build_petersen()

    # Verify co-homomorphism maps (Gate v7 + Vrana W32.3 chain)
    cohom_c7c_to_c5 = _find_cohomomorphism(A7c, A5)
    cohom_c5_to_c7 = _find_cohomomorphism(A5, A7)
    assert cohom_c7c_to_c5 is not None and _verify_cohomomorphism(A7c, A5, cohom_c7c_to_c5)
    assert cohom_c5_to_c7 is not None and _verify_cohomomorphism(A5, A7, cohom_c5_to_c7)
    cohom_specs = [
        ("P3<=Kbar_2", P3, K2c, [0, 0, 1]),
        ("C4<=Kbar_2", C4, K2c, [0, 0, 1, 1]),
        ("P6<=Kbar_3", P6, K3c, [0, 0, 1, 1, 2, 2]),
        ("P6<=C7", P6, A7, [0, 0, 2, 2, 4, 4]),
        ("Cbar_7<=C5", A7c, A5, cohom_c7c_to_c5),
        ("C5<=C7", A5, A7, cohom_c5_to_c7),
    ]
    cohom_results = []
    for name, G, H, mp in cohom_specs:
        ok = _verify_cohomomorphism(G, H, mp)
        assert ok, f"Co-homomorphism failed: {name}"
        cohom_results.append({"relation": name, "map": mp, "verified": ok})

    # Dual-solver SDP checks (CLARABEL + SCS)
    sdp_targets = [
        ("C5", A5, math.sqrt(5.0)),
        ("C7", A7, cs.VARTHETA_C7),
        ("Cbar7", A7c, cs.VARTHETA_C7_COMP),
        ("C5_sq", A5_sq, 5.0),
        ("C7_sq", A7_sq, cs.VARTHETA_C7**2),
        ("C7_x_Cbar7", A7_x_A7c, 7.0),
        ("P3", P3, 2.0),
        ("C4", C4, 2.0),
        ("P6", P6, 3.0),
        ("C9", C9, 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))),
        ("Pet", Pet, 4.0),
    ]
    sdp_results: dict[str, Any] = {}
    for name, A, exact in sdp_targets:
        c_res = _solve_vartheta_with_meta(A, "CLARABEL")
        s_res = _solve_vartheta_with_meta(A, "SCS")
        c_err = abs(c_res["value"] - exact)
        s_err = abs(s_res["value"] - exact)
        assert c_err < 1e-7, f"CLARABEL error too large on {name}: {c_err}"
        assert s_err < 1e-4, f"SCS error too large on {name}: {s_err}"
        sdp_results[name] = {
            "exact": exact,
            "clarabel": c_res,
            "clarabel_abs_err": c_err,
            "scs": s_res,
            "scs_abs_err": s_err,
            "solver_diff": abs(c_res["value"] - s_res["value"]),
        }

    # Exact alpha checks on small Gate v7 anchors
    alphas = {
        "P3": _exact_alpha_bruteforce_small(P3),
        "C4": _exact_alpha_bruteforce_small(C4),
        "P6": _exact_alpha_bruteforce_small(P6),
        "C5": _exact_alpha_bruteforce_small(A5),
        "C7": _exact_alpha_bruteforce_small(A7),
        "Cbar7": _exact_alpha_bruteforce_small(A7c),
        "C9": _exact_alpha_bruteforce_small(C9),
        "Pet": _exact_alpha_bruteforce_small(Pet),
    }
    assert alphas == {
        "P3": 2,
        "C4": 2,
        "P6": 3,
        "C5": 2,
        "C7": 3,
        "Cbar7": 2,
        "C9": 4,
        "Pet": 4,
    }

    # Truth-table checks for calibration_suite.check_w32_window
    truth_table = [
        ("lovasz_vartheta", cs.VARTHETA_C7, cs.VARTHETA_C7_COMP, cs.THETA_C5),
        ("fractional_clique_cover_or_haemers_Hf", 3.5, 7.0 / 3.0, 2.5),
        ("independence_number_alpha", 3.0, 2.0, 2.0),
        ("synthetic_interior_test_NOT_A_CANDIDATE", 3.29, 2.13, cs.THETA_C5),
        ("illegal_breaks_complement_duality", 3.29, 2.10, cs.THETA_C5),
        ("illegal_breaks_Cbar7_le_C5", 3.29, 2.25, cs.THETA_C5),
    ]
    tt_results = {}
    for label, p7, p7c, p5 in truth_table:
        res = cs.check_w32_window(p7, p7c, p5)
        res["cbar7_le_c5"] = bool(p7c <= p5 + 1e-12)
        res["c5_le_c7"] = bool(p5 <= p7 + 1e-12)
        tt_results[label] = res

    assert not tt_results["lovasz_vartheta"]["beats_vartheta_c7"]
    assert not tt_results["lovasz_vartheta"]["c7c_in_W32_3_window"]
    assert not tt_results["fractional_clique_cover_or_haemers_Hf"]["beats_vartheta_c7"]
    assert not tt_results["independence_number_alpha"]["c5_sound"]
    assert not tt_results["independence_number_alpha"]["product_ge_7"]
    assert tt_results["synthetic_interior_test_NOT_A_CANDIDATE"]["beats_vartheta_c7"]
    assert tt_results["synthetic_interior_test_NOT_A_CANDIDATE"]["product_ge_7"]
    assert tt_results["synthetic_interior_test_NOT_A_CANDIDATE"]["c7c_in_W32_3_window"]
    assert not tt_results["illegal_breaks_complement_duality"]["product_ge_7"]
    assert not tt_results["illegal_breaks_Cbar7_le_C5"]["cbar7_le_c5"]

    return {
        "exact_cubic_field_Z_rho": {
            "rho_2cos_pi_over_7": str(rho),
            "minimal_poly_residual": str(cubic_res),
            "vartheta_C7": str(v_c7),
            "vartheta_Cbar7_1_plus_2_over_rho": str(v_c7c_frac),
            "vartheta_Cbar7_5_plus_2rho_minus_2rho2": str(v_c7c_poly),
            "vartheta_Cbar7_poly_minus_frac_abs": str(poly_err),
            "vartheta_C5_sqrt5": str(sqrt5),
            "product_minus_7_abs": str(prod_err),
            "w32_3_open_left_window_float": [cs.W32_C7C_MIN, cs.W32_C7C_MAX],
            "w32_3_window_width": str(window_width),
            "window_slices_by_phi_C7": slices,
        },
        "cohomomorphisms_verified": cohom_results,
        "exact_alphas_small_anchors": alphas,
        "dual_solver_sdp_checks": sdp_results,
        "check_w32_window_truth_table": tt_results,
    }


def _audit_haemers_g27() -> dict[str, Any]:
    verts, G27 = cs.build_g27()
    G27_comp = cs.build_complement(G27)

    # Exact SRG(27, 10, 1, 5) parameter check
    A = G27.astype(np.int64)
    A2 = A @ A
    I27 = np.eye(27, dtype=np.int64)
    assert np.array_equal(A, A.T)
    assert np.all(np.diag(A) == 0)
    assert np.all(A.sum(axis=1) == 10)
    assert np.all(A2 == 5 * np.ones((27, 27), dtype=np.int64) + 5 * I27 - 4 * A)

    # Exact spectrum verification via numpy eigvalsh
    eigs = np.linalg.eigvalsh(A.astype(float))
    eig_counts = {
        "10": int(np.sum(np.abs(eigs - 10.0) < 1e-10)),
        "1": int(np.sum(np.abs(eigs - 1.0) < 1e-10)),
        "-5": int(np.sum(np.abs(eigs + 5.0) < 1e-10)),
    }
    assert eig_counts == {"10": 1, "1": 20, "-5": 6}

    # Exact Haemers fitting matrix B = I_27 - G_27:
    # B_{ii} = 1 != 0, B_{ij} = 0 for all non-edges (i != j, G27[i, j] == 0).
    B = I27 - A
    assert np.all(np.diag(B) == 1)
    non_edge_mask = (A == 0) & (I27 == 0)
    assert np.all(B[non_edge_mask] == 0)

    rank_q = _exact_rank_q(B)
    assert rank_q == 7, f"Expected exact Q-rank 7, got {rank_q}"

    # Characteristic dependence check for B = I - G27 (note eigenvalues are -9^1, 0^20, 6^6)
    ranks_fp = {str(p): _exact_rank_fp(B, p) for p in (2, 3, 5, 7, 11)}
    # Check complement witness C = I_27 + G_27? No, for Gbar_27, non-edges are edges of G27.
    # For G27 itself, also check exact Hoffman/Lovasz SRG ratio formula: n*(-lambda_min)/(k - lambda_min)
    hoffman_g27 = 27.0 * 5.0 / (10.0 + 5.0)
    assert hoffman_g27 == 9.0
    hoffman_g27_comp = 27.0 / hoffman_g27
    assert hoffman_g27_comp == 3.0

    # Dual-solver SDP verification on G27 and Gbar27
    c_g27 = _solve_vartheta_with_meta(G27, "CLARABEL")
    s_g27 = _solve_vartheta_with_meta(G27, "SCS")
    c_g27c = _solve_vartheta_with_meta(G27_comp, "CLARABEL")
    s_g27c = _solve_vartheta_with_meta(G27_comp, "SCS")
    assert abs(c_g27["value"] - 9.0) < 1e-6
    assert abs(s_g27["value"] - 9.0) < 1e-4
    assert abs(c_g27c["value"] - 3.0) < 1e-6
    assert abs(s_g27c["value"] - 3.0) < 1e-4

    # Also verify exact alpha(G27) <= 6? No, just check 6-clique in Gbar27 = Schlafli independent set
    # Wait: the 6 'a' lines are pairwise non-intersecting -> independent set of size 6 in G27!
    a_lines = [i for i, v in enumerate(verts) if v[0] == "a"]
    ok_a, conf_a = cs.verify_independent_set(G27, a_lines)
    assert ok_a and conf_a == 0 and len(a_lines) == 6

    return {
        "srg_params": [27, 10, 1, 5],
        "eigenvalue_multiplicities": eig_counts,
        "haemers_matrix": "B = I_27 - G_27 (B_ii = 1, B_ij = 0 on all non-edges)",
        "haemers_exact_rank_Q": rank_q,
        "haemers_exact_rank_Fp": ranks_fp,
        "haemers_ub": 7,
        "vartheta_exact_hoffman": 9,
        "strict_gap_vartheta_minus_haemers": 9 - 7,
        "ratio_haemers_over_vartheta": 7.0 / 9.0,
        "verified_independent_set_a_lines_size": len(a_lines),
        "vartheta_G27_sdp": {
            "clarabel": c_g27,
            "clarabel_abs_err": abs(c_g27["value"] - 9.0),
            "scs": s_g27,
            "scs_abs_err": abs(s_g27["value"] - 9.0),
        },
        "vartheta_Gbar27_sdp": {
            "exact": 3.0,
            "clarabel": c_g27c,
            "clarabel_abs_err": abs(c_g27c["value"] - 3.0),
            "scs": s_g27c,
            "scs_abs_err": abs(s_g27c["value"] - 3.0),
        },
    }


def _audit_c5_controls() -> dict[str, Any]:
    kf_pts = cs.c5_nonlinear_keyed_flat_4d()
    kf_arr = np.array(kf_pts, dtype=np.int32)
    assert kf_arr.shape == (25, 4)

    lin_pts = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    lin_arr = np.array(lin_pts, dtype=np.int32)
    assert lin_arr.shape == (25, 4)

    kf_metrics = _code_metrics_torus(5, 4, kf_arr)
    lin_metrics = _code_metrics_torus(5, 4, lin_arr)
    assert kf_metrics["edge_conflicts"] == 0
    assert lin_metrics["edge_conflicts"] == 0

    kf_aff = _check_f5_affine_structure(kf_arr)
    lin_aff = _check_f5_affine_structure(lin_arr)
    assert not kf_aff["is_coset_of_F5_subspace"]
    assert lin_aff["is_coset_of_F5_subspace"]

    # Verify A38-2 Gate G1 witness T' = {(2, eps_2, ..., eps_5) : eps_j in {+-1}} in C_5^5
    t_prime = [[2, *eps] for eps in itertools.product((1, 4), repeat=4)]
    t_prime_plus_zero = [[0, 0, 0, 0, 0]] + t_prime
    tp_metrics = _code_metrics_torus(5, 5, np.array(t_prime_plus_zero, dtype=np.int32))
    assert tp_metrics["edge_conflicts"] == 0
    assert tp_metrics["M"] == 17

    # Exact A38-2 constants for C_5:
    # r1 = (sqrt(5) - 1)/2, lambda = 1/sqrt(5), eta = -cos(4pi/5) = (1+sqrt(5))/4?
    # Using exact Lovasz theta(C_5) orthonormal rep: cosine on edges = -1/r1? Actually on non-edges
    # optimal G_ij = -1/sqrt(5)? Check: 1 + 2*(sqrt(5)-1)/2 = sqrt(5); Lovasz matrix on C5:
    # eigvals of A_C5: 2, (sqrt(5)-1)/2, -(sqrt(5)+1)/2. So e_Lov = 1/((sqrt(5)+1)/2) = (sqrt(5)-1)/2.
    # For T' = {2e1 + eps} in C_5^5, pairs differ by 0 or 2 mod 5 in coords 2..5 (distance >= 2 -> non-edge).
    # In exact A38-2 (Stage 38), T' proves naive Gibbs-flat violates SA at linear degree on C_5 too.
    r1 = 1.0 / math.sqrt(5.0)
    lam_c5 = (math.sqrt(5.0) - 1.0) / 2.0  # e_Lov for C_5
    # Verify (I + lam_c5 * A_C5) has min eig == 0:
    A5 = cs.build_cycle(5).astype(float)
    min_eig_lov5 = float(np.linalg.eigvalsh(np.eye(5) + lam_c5 * A5)[0])
    assert abs(min_eig_lov5) < 1e-14

    return {
        "c5_4d_nonlinear_keyed_flat": {
            "size": len(kf_pts),
            "equals_sqrt5_pow_4": len(kf_pts) == 25,
            "metrics": kf_metrics,
            "F5_affine_check": kf_aff,
        },
        "c5_4d_linear_subspace": {
            "size": len(lin_pts),
            "metrics": lin_metrics,
            "F5_affine_check": lin_aff,
        },
        "a38_2_gate_g1_witness_C5_pow_5": {
            "T_prime_size": len(t_prime),
            "T_prime_union_zero_size": len(t_prime_plus_zero),
            "edge_conflicts": tp_metrics["edge_conflicts"],
            "c5_theta_inverse": r1,
            "c5_e_Lov": lam_c5,
            "min_eig_I_plus_eLov_A5": min_eig_lov5,
        },
    }


def _load_json_witness(path: Path) -> np.ndarray:
    data = json.loads(path.read_text(encoding="utf-8"))
    arr = np.asarray(data["vertices"], dtype=np.int32)
    assert arr.shape[0] == int(data["size"])
    return arr


def _audit_g0_random_mis_nulls() -> dict[str, Any]:
    rng = np.random.default_rng(20261220)
    kf_arr = np.array(cs.c5_nonlinear_keyed_flat_4d(), dtype=np.int32)
    lin_arr = np.array(
        [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)],
        dtype=np.int32,
    )
    w_d4 = _load_json_witness(WITNESS_D4_PATH)
    w_d5 = _load_json_witness(WITNESS_D5_PATH)

    c5_d4 = _summarize_ensemble(
        "C5_pow_4",
        5,
        4,
        n_trials=30,
        rng=rng,
        references={
            "c5_nonlinear_keyed_flat_M25": kf_arr,
            "c5_linear_M25": lin_arr,
        },
    )
    c7_d4 = _summarize_ensemble(
        "C7_pow_4",
        7,
        4,
        n_trials=25,
        rng=rng,
        references={"witness_d4_M108": w_d4},
    )
    c7_d5 = _summarize_ensemble(
        "C7_pow_5",
        7,
        5,
        n_trials=15,
        rng=rng,
        references={"witness_d5_M367": w_d5},
    )
    return {
        "rng_seed": 20261220,
        "kl_definition": "KL(P_diff_nz || P_mm_nz) / d in nats, where P_mm_nz is uniform on Z_q^d \\ {-1,0,1}^d",
        "ensembles": {
            "C5_pow_4": c5_d4,
            "C7_pow_4": c7_d4,
            "C7_pow_5": c7_d5,
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--json-out", type=Path, help="Optional path to write full JSON output.")
    args = ap.parse_args()

    t0 = time.monotonic()
    selftest = cs.run_selftest()
    assert selftest["status"] == "PASS"

    w32 = _audit_w32_3()
    g27 = _audit_haemers_g27()
    c5 = _audit_c5_controls()
    g0 = _audit_g0_random_mis_nulls()
    elapsed = time.monotonic() - t0

    report = {
        "agent": "p6_w10",
        "pod": "pod6_redteam",
        "harness": "Unified Calibration Compass (W32.3, C5, G27, G0)",
        "status": "PASS",
        "runtime_seconds": round(elapsed, 4),
        "wrapped_calibration_suite_selftest": selftest,
        "w32_3_window_audit": w32,
        "haemers_g27_positive_control": g27,
        "c5_nonlinear_control": c5,
        "g0_random_mis_null_checks": g0,
    }

    text = json.dumps(report, indent=2)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
