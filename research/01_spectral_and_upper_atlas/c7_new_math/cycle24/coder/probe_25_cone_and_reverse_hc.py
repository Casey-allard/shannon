#!/usr/bin/env python3
"""
probe_25_cone_and_reverse_hc.py — Cycle 24 `@lab-coder` Probe 2 (Targets C & D)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Target D (`M24-S1, M24-S2`):
   - Exact 4-type (w_{34}, w_{25}, w_{16}, w_0) Fourier composition histograms across
     C7..C7_p6(1109), C7^4_shift105, C7_sq^{1,2,3}, and C5^{2,4,6} (lin & nonlin).
   - Exact n=1 (exhaustive 2^7) and n=2 (exact HiGHS MILP on 49 vtx, k=1..14) Boolean
     minimum Lovasz residual min_{|f|=k} sum_{P_n} Lambda(xi) |fhat(xi)|^2.
2. Target C (`M24-P1, M24-P2`):
   - Exact cover-multiplicity moments E[c_I(z)^r] (r=1..4), var(c_I), cover entropy,
     and Parseval duality cross-check with |hat(1_{-1,0,1})|^2 = {9, 5.0489, 0.3080, 0.6431}.
   - Reverse hypercontractivity ||P_c f||_q / ||f||_p (0 < q <= p <= 1) across
     C5, C7, C7_compl, Haemers27, C5_sq for P_c = (I + c A)/(1 + c d).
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

import gc
import json
import time
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp, minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle24" / "coder" / "probe_25_cone_and_reverse_hc_results.json"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Witness Construction & Verification
# ---------------------------------------------------------------------------

def verify_words_indep(words: np.ndarray, m: int) -> None:
    diffs = np.abs(words[:, None, :] - words[None, :, :])
    cyc = np.minimum(diffs, m - diffs)
    adj_pair = np.all(cyc <= 1, axis=2)
    np.fill_diagonal(adj_pair, False)
    if np.any(adj_pair):
        bad = np.argwhere(adj_pair)[0]
        raise AssertionError(f"Non-independent pair in C_{m}^{words.shape[1]}: {bad}")


def build_shift_symmetric_c7_p4(shift_vec: Tuple[int, int, int, int] = (1, 2, 3, 1)) -> np.ndarray:
    m = 7
    s = np.array(shift_vec, dtype=np.int64)
    reps = np.array([(0, b, c, d) for b in range(m) for c in range(m) for d in range(m)], dtype=np.int64)
    t_vals = np.arange(m, dtype=np.int64)[:, None] * s[None, :]
    d = (reps[:, None, :] - reps[None, :, :]) % m
    bad = np.zeros((len(reps), len(reps)), dtype=bool)
    for t in range(m):
        dt = (d - t_vals[t][None, None, :]) % m
        lee = np.minimum(dt, m - dt)
        bad |= np.all(lee <= 1, axis=2)
    cp = cp_model.CpModel()
    x = [cp.NewBoolVar(f"x{i}") for i in range(len(reps))]
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            if bad[i, j]:
                cp.Add(x[i] + x[j] <= 1)
    cp.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = 3.0
    solver.Solve(cp)
    chosen = [i for i in range(len(reps)) if solver.Value(x[i]) == 1]
    words = np.array([tuple(((reps[i] + t * s) % m).tolist()) for i in chosen for t in range(m)], dtype=np.int64)
    verify_words_indep(words, m)
    return words


def build_c5_linear(gen_rows: Sequence[Sequence[int]]) -> np.ndarray:
    G = np.array(gen_rows, dtype=np.int64) % 5
    coeffs = np.array(list(product(range(5), repeat=G.shape[0])), dtype=np.int64)
    words = (coeffs @ G) % 5
    verify_words_indep(words, 5)
    return words


def build_c5_nonlinear(n: int) -> np.ndarray:
    """Shift the first I_5 coset fiber by (0, 1) mod 5 to construct verified nonlinear optimal C5^n set."""
    I5 = np.array(bk.get_witness("C5_sq"), dtype=np.int64)
    assert n in (4, 6)
    if n == 4:
        words = np.array([tuple(a.tolist() + b.tolist()) for a in I5 for b in I5], dtype=np.int64)
        # Shift all 5 points whose first block is I5[0]
        words[:5, 3] = (words[:5, 3] + 1) % 5
    else:
        words = np.array([tuple(a.tolist() + b.tolist() + c.tolist()) for a in I5 for b in I5 for c in I5], dtype=np.int64)
        words[:5, 5] = (words[:5, 5] + 1) % 5
    verify_words_indep(words, 5)
    return words


def tensor_power_words(base_words: np.ndarray, k: int, m: int) -> np.ndarray:
    cur = base_words
    for _ in range(k - 1):
        cur = np.array([tuple(a.tolist() + b.tolist()) for a in cur for b in base_words], dtype=np.int64)
    verify_words_indep(cur, m)
    return cur


# ---------------------------------------------------------------------------
# Part 1: 4-Type Fourier Histograms & Exact n=1,2 Boolean Residual Minimum
# ---------------------------------------------------------------------------

def lovasz_eigs_1d(m: int) -> np.ndarray:
    theta_m = bk.THETA_C7_EXACT if m == 7 else bk.THETA_C5_EXACT
    c_lov = -1.0 / (2.0 * np.cos(2.0 * np.pi * (m // 2) / m))
    eigs = 1.0 + 2.0 * c_lov * np.cos(2.0 * np.pi * np.arange(m) / m)
    eigs[np.abs(eigs) < 1e-12] = 0.0
    assert abs(eigs[0] - float(m) / theta_m) < 1e-10
    return eigs


def analyze_4type_and_cover_moments(name: str, words: np.ndarray, m: int) -> Dict[str, Any]:
    verify_words_indep(words, m)
    n = words.shape[1]
    N = m ** n
    K = len(words)
    pows = m ** np.arange(n - 1, -1, -1, dtype=np.int64)
    I_idx = words @ pows
    ind = np.zeros(N, dtype=np.float64)
    ind[I_idx] = 1.0
    f_hat = (np.fft.fftn(ind.reshape((m,) * n)) / float(N)).ravel()
    power = np.abs(f_hat) ** 2

    freqs = np.indices((m,) * n).reshape(n, N).T
    is_dc = np.all(freqs == 0, axis=1)
    lam_1d = lovasz_eigs_1d(m)
    lam_n = np.prod(lam_1d[freqs], axis=1)
    theta_m = bk.THETA_C7_EXACT if m == 7 else bk.THETA_C5_EXACT

    # Exact Lovasz residual check: (N / |I|) * sum_{xi != 0} Lambda(xi) * |fhat(xi)|^2 == 1 - |I|/theta^n
    res_lov = (float(N) / float(K)) * float(np.sum(lam_n[~is_dc] * power[~is_dc]))
    expected_res = 1.0 - float(K) / (theta_m ** n)
    assert abs(res_lov - expected_res) < 1e-10, f"{name} res_lov={res_lov} != {expected_res}"

    E_nondc = float(np.sum(power[~is_dc]))
    nondc_pow = power[~is_dc] / E_nondc
    nondc_freqs = freqs[~is_dc]

    if m == 7:
        w34 = np.sum((nondc_freqs == 3) | (nondc_freqs == 4), axis=1)
        w25 = np.sum((nondc_freqs == 2) | (nondc_freqs == 5), axis=1)
        w16 = np.sum((nondc_freqs == 1) | (nondc_freqs == 6), axis=1)
        w0 = np.sum(nondc_freqs == 0, axis=1)
        in_P = w34 == 0
        in_pure25 = w25 == n
        in_sub_unit = in_P & (w16 == 0)
        mean_comp = {
            "w34": float(np.sum(w34 * nondc_pow) / n),
            "w25": float(np.sum(w25 * nondc_pow) / n),
            "w16": float(np.sum(w16 * nondc_pow) / n),
            "w0": float(np.sum(w0 * nondc_pow) / n),
        }
        hist: Dict[str, float] = {}
        types = np.column_stack([w34, w25, w16, w0])
        uniq_t, inv = np.unique(types, axis=0, return_inverse=True)
        weights_t = np.bincount(inv, weights=nondc_pow)
        order = np.argsort(-weights_t)
        top_hist = [
            {"type_34_25_16_0": [int(x) for x in uniq_t[idx]], "frac": float(weights_t[idx])}
            for idx in order[:6]
        ]
        cone_breakdown = {
            "frac_P_cone": float(np.sum(nondc_pow[in_P])),
            "frac_N_cone": float(np.sum(nondc_pow[~in_P])),
            "frac_pure_25": float(np.sum(nondc_pow[in_pure25])),
            "frac_subunit_025": float(np.sum(nondc_pow[in_sub_unit])),
            "mean_w25_inside_P": float(np.sum(w25[in_P] * nondc_pow[in_P]) / max(1e-18, float(np.sum(nondc_pow[in_P])) * n)),
        }
    else:
        w23 = np.sum((nondc_freqs == 2) | (nondc_freqs == 3), axis=1)
        w14 = np.sum((nondc_freqs == 1) | (nondc_freqs == 4), axis=1)
        w0 = np.sum(nondc_freqs == 0, axis=1)
        in_P = w23 == 0
        mean_comp = {
            "w23": float(np.sum(w23 * nondc_pow) / n),
            "w14": float(np.sum(w14 * nondc_pow) / n),
            "w0": float(np.sum(w0 * nondc_pow) / n),
        }
        types = np.column_stack([w23, w14, w0])
        uniq_t, inv = np.unique(types, axis=0, return_inverse=True)
        weights_t = np.bincount(inv, weights=nondc_pow)
        order = np.argsort(-weights_t)
        top_hist = [
            {"type_23_14_0": [int(x) for x in uniq_t[idx]], "frac": float(weights_t[idx])}
            for idx in order[:6]
        ]
        cone_breakdown = {
            "frac_P_cone": float(np.sum(nondc_pow[in_P])),
            "frac_N_cone": float(np.sum(nondc_pow[~in_P])),
            "frac_pure_25": 0.0,
            "frac_subunit_025": 0.0,
            "mean_w25_inside_P": 0.0,
        }

    # Exact cover multiplicity c_I(z) = |(I + {-1,0,1}^n) cap {z}| + Parseval cross-check
    ball_1d = np.zeros(m, dtype=np.float64)
    ball_1d[0] = 1.0
    ball_1d[1] = 1.0
    ball_1d[-1] = 1.0
    ball_hat_1d = np.fft.fft(ball_1d)
    ball_hat_sq_n = np.prod(np.abs(ball_hat_1d[freqs]) ** 2, axis=1)
    # Also compute exact spatial c_I(z) via FFT convolution (1_ball * 1_I)
    ball_ind = np.ones((1,) * n, dtype=np.float64)
    # Even simpler & exact: spatial FFT product N * ifftn(ball_hat * f_hat)
    ball_hat_n = np.prod(ball_hat_1d[freqs], axis=1)
    c_I = np.round(np.real(np.fft.ifftn((float(N) * ball_hat_n * f_hat).reshape((m,) * n)))).astype(np.int64).ravel()
    assert int(np.sum(c_I)) == (3 ** n) * K

    e_c1 = float(np.mean(c_I))
    e_c2 = float(np.mean(c_I.astype(np.float64) ** 2))
    e_c3 = float(np.mean(c_I.astype(np.float64) ** 3))
    e_c4 = float(np.mean(c_I.astype(np.float64) ** 4))
    var_c = e_c2 - e_c1 ** 2
    # Exact Parseval check: E[c_I^2] = sum_xi |hat_unnorm(1_ball)(xi)|^2 * |f_hat(xi)|^2
    e_c2_parseval = float(np.sum(ball_hat_sq_n * power))
    parseval_err = abs(e_c2 - e_c2_parseval)
    assert parseval_err < 1e-8, f"{name} parseval_err={parseval_err}"

    # Normalized cover entropy H(c_I / sum(c_I)) / ln(N)
    pc = c_I.astype(np.float64) / float((3 ** n) * K)
    pc_pos = pc[pc > 0]
    h_cover_norm = float(-np.sum(pc_pos * np.log(pc_pos)) / np.log(float(N)))

    return {
        "name": name,
        "m": int(m),
        "n": int(n),
        "N": int(N),
        "size_I": int(K),
        "lovasz_residual": res_lov,
        "mean_composition": mean_comp,
        "cone_breakdown": cone_breakdown,
        "top_type_hist": top_hist,
        "cover_moments": {
            "E_c1": e_c1,
            "E_c2": e_c2,
            "var_c": var_c,
            "E_c3": e_c3,
            "E_c4": e_c4,
            "E_c2_over_E_c1_sq": e_c2 / (e_c1 ** 2),
            "parseval_c2_err": parseval_err,
            "H_cover_norm_logN": h_cover_norm,
            "min_cI": int(np.min(c_I)),
            "max_cI": int(np.max(c_I)),
        },
    }


def solve_boolean_min_lovasz_residual_n1_n2() -> Dict[str, Any]:
    """
    Exact minimum Boolean Lovasz residual:
      min_{f: Z_7^n -> {0,1}, |f|=k} sum_{xi in P_n} Lambda(xi) |fhat(xi)|^2
    for n=1 (exhaustive 2^7) and n=2 (exact HiGHS MILP linearization of f^T B_lov^{ox 2} f).
    """
    theta7 = bk.THETA_C7_EXACT
    c_lov = -1.0 / (2.0 * np.cos(6.0 * np.pi / 7.0))
    A7 = bk.adj_cycle(7).astype(float)
    B1 = np.eye(7) + c_lov * A7
    lam_1d = lovasz_eigs_1d(7)

    # n = 1 exhaustive
    n1_rows = {}
    for k in range(1, 8):
        n1_rows[k] = 1e9
    for mask in range(1, 1 << 7):
        f = np.array([(mask >> i) & 1 for i in range(7)], dtype=float)
        k = int(np.sum(f))
        val = float((f @ (B1 @ f) - (k ** 2) / theta7) / 7.0)
        if val < n1_rows[k]:
            n1_rows[k] = val

    # Cross-check n=1 k=3 via FFT
    f3 = np.array([1, 0, 1, 0, 1, 0, 0], dtype=float)
    fh3 = np.fft.fft(f3) / 7.0
    fft_val3 = float(np.sum(lam_1d[1:] * (np.abs(fh3[1:]) ** 2)))
    assert abs(fft_val3 - n1_rows[3]) < 1e-12

    # n = 2 exact MILP on B2 = B1 ox B1 (49 vertices, f_0 = 1 fixed by vertex transitivity)
    B2 = np.kron(B1, B1)
    N2 = 49
    pairs = []
    pair_weights = []
    for u in range(N2):
        for v in range(u + 1, N2):
            if B2[u, v] > 1e-12:
                pairs.append((u, v))
                pair_weights.append(2.0 * float(B2[u, v]))
    n_edges = len(pairs)
    # Variables: f_0..f_48 (binary), y_0..y_{n_edges-1} (continuous in [0,1])
    n_vars = N2 + n_edges
    c_obj = np.zeros(n_vars, dtype=float)
    c_obj[N2:] = np.array(pair_weights, dtype=float)
    integrality = np.zeros(n_vars, dtype=int)
    integrality[:N2] = 1
    lb = np.zeros(n_vars, dtype=float)
    ub = np.ones(n_vars, dtype=float)
    lb[0] = 1.0  # fix f_0 = 1 by vertex transitivity

    # Constraints: y_e >= f_u + f_v - 1  => f_u + f_v - y_e <= 1, PLUS sum(f) == k
    rows_r: List[int] = []
    rows_c: List[int] = []
    rows_v: List[float] = []
    for e_i, (u, v) in enumerate(pairs):
        rows_r.extend([e_i, e_i, e_i])
        rows_c.extend([u, v, N2 + e_i])
        rows_v.extend([1.0, 1.0, -1.0])
    # Last row: sum(f) == k
    for u in range(N2):
        rows_r.append(n_edges)
        rows_c.append(u)
        rows_v.append(1.0)
    A_mat = sparse.csc_matrix((rows_v, (rows_r, rows_c)), shape=(n_edges + 1, n_vars))

    n2_rows = []
    for k in (8, 9, 10, 11, 12, 13, 14):
        l_con = np.concatenate([np.full(n_edges, -np.inf), [float(k)]])
        u_con = np.concatenate([np.ones(n_edges, dtype=float), [float(k)]])
        res = milp(
            c=c_obj,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(A_mat, l_con, u_con),
        )
        assert res.success, f"MILP failed at k={k}: {res.message}"
        min_quad = float(k) + float(res.fun)
        min_res = (min_quad - (float(k) ** 2) / (theta7 ** 2)) / float(N2)
        norm_by_p = min_res / (float(k) / float(N2))
        n2_rows.append({
            "k": int(k),
            "min_fTBf": round(min_quad, 6),
            "min_edge_penalty": round(float(res.fun), 6),
            "min_lov_residual": float(min_res),
            "norm_res_over_k_N": float(norm_by_p),
            "one_minus_k_over_theta2": float(1.0 - float(k) / (theta7 ** 2)),
        })

    # Assert n=2 k=10 hits exact zero edge penalty (independent set)
    k10 = [r for r in n2_rows if r["k"] == 10][0]
    assert k10["min_edge_penalty"] < 1e-9

    return {"n1": {str(k): v for k, v in n1_rows.items()}, "n2": n2_rows}


# ---------------------------------------------------------------------------
# Part 2: Reverse Hypercontractivity ||P_c f||_q / ||f||_p (0 < q <= p <= 1)
# ---------------------------------------------------------------------------

def reverse_hc_constant(A: np.ndarray, c_val: float, p: float, q: float, seed: int = 24) -> Dict[str, Any]:
    """
    Estimate upper bound on reverse hypercontractivity constant:
      C(p, q; P_c) = inf_{f >= 0, f != 0} ||P_c f||_q / ||f||_p
    where ||g||_r = (E[g^r])^{1/r} (probability-normalized L^r norm on V).
    """
    N = len(A)
    deg = float(np.sum(A[0]))
    P_c = (np.eye(N) + c_val * A.astype(float)) / (1.0 + c_val * deg)

    def eval_ratio(x: np.ndarray) -> float:
        f = np.maximum(x, 1e-12)
        g = P_c @ f
        nq = float(np.mean(g ** q) ** (1.0 / q))
        np_val = float(np.mean(f ** p) ** (1.0 / p))
        return nq / max(1e-18, np_val)

    # Analytical candidate 1: Dirac delta at 0 (limit eps->0)
    # ||e_0||_p = (1/N)^{1/p}, ||P_c e_0||_q = (1/N)^{1/q} * ((1 + deg * c^q)^{1/q} / (1 + deg * c))
    dirac_val = float((N ** (1.0 / p - 1.0 / q)) * ((1.0 + deg * (c_val ** q)) ** (1.0 / q)) / (1.0 + deg * c_val))

    rng = np.random.default_rng(seed)
    best = min(1.0, dirac_val)
    best_kind = "dirac_0" if dirac_val < 1.0 else "const"

    # Candidate starts: Dirac smoothed, random subsets, Dirichlet
    starts = [np.eye(N)[0] + 1e-6]
    for sz in (2, 3, max(2, N // 4)):
        v = np.full(N, 1e-6)
        v[rng.choice(N, size=min(N, sz), replace=False)] = 1.0
        starts.append(v)
    for _ in range(6):
        starts.append(rng.dirichlet(np.full(N, 0.3)))

    for x0 in starts:
        res = minimize(
            eval_ratio,
            x0,
            method="L-BFGS-B",
            bounds=[(1e-9, 10.0)] * N,
            options={"maxiter": 60, "ftol": 1e-9},
        )
        if float(res.fun) < best:
            best = float(res.fun)
            best_kind = "opt_LBFGSB"

    return {
        "p": p,
        "q": q,
        "c": round(c_val, 6),
        "dirac_0_ratio": round(dirac_val, 6),
        "min_ratio_ub": round(best, 6),
        "best_kind": best_kind,
    }


def run_part_2_reverse_hc() -> Dict[str, Any]:
    G = bk.build_standard_graphs()
    out: Dict[str, Any] = {}
    pq_pairs = [(0.5, 0.25), (0.8, 0.4), (1.0, 0.5), (0.5, 0.5)]
    for name in ("C5", "C7", "C7_compl", "Haemers27"):
        A = G[name]
        lam_min = float(np.min(np.linalg.eigvalsh(A.astype(float))))
        c_lov = -1.0 / lam_min
        rows = []
        for c_label, c_val in (("c_lov", c_lov), ("c_1.0", 1.0)):
            for p, q in pq_pairs:
                r = reverse_hc_constant(A, c_val, p, q)
                r["c_label"] = c_label
                rows.append(r)
        out[name] = rows
    # Also test exact tensorization on C5_sq at c=c_lov(C5): P_c5^{ox 2} vs P_c5^2
    A5 = G["C5"].astype(float)
    c_lov5 = -1.0 / float(np.min(np.linalg.eigvalsh(A5)))
    P5 = (np.eye(5) + c_lov5 * A5) / (1.0 + 2.0 * c_lov5)
    P25_kron = np.kron(P5, P5)
    # Check Dirac_0 on P5^{ox 2}:
    n2 = 25
    p, q = 0.5, 0.25
    r_base = reverse_hc_constant(G["C5"], c_lov5, p, q)
    # Direct ratio at Dirac_0 on P25_kron:
    f_d = np.eye(25)[0]
    g_d = P25_kron @ f_d
    r_kron_dirac = float((np.mean(g_d ** q) ** (1.0 / q)) / (np.mean(f_d ** p) ** (1.0 / p)))
    out["tensorization_check_C5_kron2"] = {
        "p": p,
        "q": q,
        "base_dirac": r_base["dirac_0_ratio"],
        "base_dirac_sq": round(r_base["dirac_0_ratio"] ** 2, 6),
        "kron_dirac": round(r_kron_dirac, 6),
    }
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("probe_25_cone_and_reverse_hc.py — Cycle 24 Targets C & D")

    with D6_WITNESS_PATH.open("r", encoding="utf-8") as f:
        w6_c7 = np.array(json.load(f)["words"], dtype=np.int64)
    I10 = np.array(bk.get_witness("C7_sq"), dtype=np.int64)
    I5 = np.array(bk.get_witness("C5_sq"), dtype=np.int64)

    datasets: List[Tuple[str, int, np.ndarray]] = [
        ("C7", 7, np.array(bk.get_witness("C7"), dtype=np.int64)),
        ("C7_sq", 7, I10),
        ("C7_cube", 7, np.array(bk.get_witness("C7_cube"), dtype=np.int64)),
        ("C7_p4_shift105", 7, build_shift_symmetric_c7_p4((1, 2, 3, 1))),
        ("C7_p4_best108", 7, np.array(bk.get_witness("C7_p4"), dtype=np.int64)),
        ("C7_p5_best367", 7, np.array(bk.get_witness("C7_p5"), dtype=np.int64)),
        ("C7_p6_best1109", 7, w6_c7),
        ("C7_sq_p2_100", 7, tensor_power_words(I10, 2, 7)),
        ("C7_sq_p3_1000", 7, tensor_power_words(I10, 3, 7)),
        ("C5_sq", 5, I5),
        ("C5_p4_lin25", 5, build_c5_linear([[1, 0, 1, 2], [0, 1, 2, 4]])),
        ("C5_p4_nonlin25", 5, build_c5_nonlinear(4)),
        ("C5_p6_lin125", 5, build_c5_linear([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])),
        ("C5_p6_nonlin125", 5, build_c5_nonlinear(6)),
    ]

    print("\n--- 1. 4-Type Fourier Composition Histograms & Cover-Multiplicity Moments ---")
    hist_cover = []
    for name, m, words in datasets:
        row = analyze_4type_and_cover_moments(name, words, m)
        hist_cover.append(row)
        mc = row["mean_composition"]
        cb = row["cone_breakdown"]
        cm = row["cover_moments"]
        if m == 7:
            cstr = f"w34={mc['w34']:.3f} w25={mc['w25']:.3f} w16={mc['w16']:.3f} w0={mc['w0']:.3f}"
        else:
            cstr = f"w23={mc['w23']:.3f} w14={mc['w14']:.3f} w0={mc['w0']:.3f}"
        print(
            f"  {name:15s} |I|={row['size_I']:4d} | {cstr} | P={cb['frac_P_cone']:.4f} 25^n={cb['frac_pure_25']:.4f} | "
            f"E[c2]={cm['E_c2']:7.2f} var={cm['var_c']:6.2f} H/lnN={cm['H_cover_norm_logN']:.4f}"
        )

    print("\n--- 2. Exact n=1, 2 Boolean Minimum Lovasz Residual (M24-S1) ---")
    bool_min = solve_boolean_min_lovasz_residual_n1_n2()
    print(f"  n=1 exact min residuals: " + ", ".join(f"k={k}:{v:.5f}" for k, v in bool_min["n1"].items()))
    for r in bool_min["n2"]:
        print(
            f"  n=2 k={r['k']:2d}: min_fTBf={r['min_fTBf']:.4f}, edge_pen={r['min_edge_penalty']:.4f}, "
            f"res/(k/N)={r['norm_res_over_k_N']:.6f} vs (1-k/theta^2)={r['one_minus_k_over_theta2']:+.6f}"
        )

    print("\n--- 3. Reverse Hypercontractivity ||P_c f||_q / ||f||_p (0 < q <= p <= 1, M24-P2) ---")
    rev_hc = run_part_2_reverse_hc()
    for nm in ("C5", "C7", "C7_compl", "Haemers27"):
        c_lov_rows = [r for r in rev_hc[nm] if r["c_label"] == "c_lov"]
        print(
            f"  {nm:10s} (c_lov={c_lov_rows[0]['c']:.4f}): "
            + ", ".join(f"({r['p']},{r['q']}):{r['min_ratio_ub']:.4f}" for r in c_lov_rows)
        )
    tc = rev_hc["tensorization_check_C5_kron2"]
    print(f"  [Tensor check C5^2] dirac^2={tc['base_dirac_sq']:.6f} vs kron_dirac={tc['kron_dirac']:.6f}")

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_25_cone_and_reverse_hc.py",
        "elapsed_s": round(elapsed, 3),
        "part1_histograms_and_cover": hist_cover,
        "part2_boolean_min_residual": bool_min,
        "part3_reverse_hypercontractivity": rev_hc,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
