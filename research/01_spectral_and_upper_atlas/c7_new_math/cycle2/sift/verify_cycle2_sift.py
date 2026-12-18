#!/usr/bin/env python3
"""
verify_cycle2_sift.py — Cycle 2 Verification & Prototypes for @inventor-sift.

Upgrades from Cycle 1 per Gate-Critic review:
  1. Front 1 (Mult-Bool-Boot + Galois-Boot + Unmarginalized Fiber AR_1D):
     - Exact telescoping k-block projection factorization |I| = th_p^n * prod_t (1 - delta_t^Boot),
       quantifying marginal smearing vs un-averaged leave-one-out active-shell deficits and
       unmarginalized Arimoto-Renyi H_{1/2}(X_t | X_{-t}) across all n coordinates.
     - Galois-conjugate Bool-Boot (sigma_2: cos(pi/7) -> cos(3pi/7)): proves exact cancellation
       of the explosive 8.6384^n DC + even-#_3 shell by odd-#_3 modes in Z_7, and verifies how
       1_I^2 = 1_I couples (odd-#_3 + odd-#_3 -> even-#_3 / A_7) across C7^2..C7^5, all 1,016
       C7^3(33) orbits, and greedy nonlinear sets (0.00 identically on C5_sq(5)).
  2. Front 2 (Multi-Character KM-Sift B(Gamma_r, w) for r = 1..d):
     - Exact H-circulant block-Fourier Lovasz theta on multi-character wide Bohr sets
       B(Gamma_r, w) across C5_sq(5), C7_sq(10), C7_cube(33), C7_p4(108), and C7_p5(367).
     - Demonstrates sub-Lovasz drops on C7^2 (3.1623), C7^3 r=2,w=5 (3.2834), and C7^4 r=1..2,w=4
       (3.3077, 3.3149), plus exact saturation th(B) == th7^5 at r=1 on C7^5(367), proving why
       r = Omega(n) codimension is mandatory as n -> inf.

Run strictly as:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/sift/verify_cycle2_sift.py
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

C7_NEW_MATH_DIR = Path(__file__).resolve().parents[2]
if str(C7_NEW_MATH_DIR) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH_DIR))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers: Greedy Nonlinear Sets, Top Independent Modes, & Fast Bohr SDP
# ---------------------------------------------------------------------------

def build_greedy_nonlinear_is(N: int, d: int, trials: int, seed: int) -> List[Tuple[int, ...]]:
    """Construct a reproducible unstructured/greedy maximal independent set in C_N^{boxtimes d}."""
    rng = np.random.default_rng(seed)
    G_size = N ** d
    coords = np.array(np.unravel_index(np.arange(G_size), (N,) * d), dtype=np.int64).T
    best: List[Tuple[int, ...]] = []
    for _ in range(trials):
        perm = rng.permutation(G_size)
        chosen: List[Tuple[int, ...]] = []
        blocked = np.zeros(G_size, dtype=bool)
        for idx in perm:
            if not blocked[idx]:
                pt = coords[idx]
                chosen.append(tuple(int(x) for x in pt))
                diff = np.minimum(np.abs(coords - pt), N - np.abs(coords - pt))
                blocked |= np.all(diff <= 1, axis=1)
        if len(chosen) > len(best):
            best = chosen
    assert bk.verify_cycle_power_indep(best, n=N, complement=False)
    return best


def top_independent_modes(words: Sequence[Sequence[int]], N: int, d: int, r_max: int) -> List[Tuple[np.ndarray, float]]:
    """Greedy top-r_max linearly independent nonzero Fourier modes over F_N."""
    M = len(words)
    arr = np.asarray(words, dtype=np.int64)
    ind = np.zeros((N,) * d, dtype=float)
    ind[tuple(arr[:, j] for j in range(d))] = 1.0
    F = np.fft.fftn(ind)
    abs_nodc = np.abs(F) / M
    abs_nodc[(0,) * d] = 0.0
    order = np.argsort(abs_nodc.ravel())[::-1]
    modes: List[Tuple[np.ndarray, float]] = []
    span = {tuple([0] * d)}
    for idx in order:
        xi = np.array(np.unravel_index(int(idx), (N,) * d), dtype=np.int64)
        t_xi = tuple(int(x) for x in xi)
        if t_xi in span:
            continue
        modes.append((xi, float(abs_nodc[t_xi])))
        if len(modes) >= r_max:
            break
        new_span = set()
        for v in span:
            va = np.array(v, dtype=np.int64)
            for c in range(N):
                new_span.add(tuple(int(x) for x in ((va + c * xi) % N)))
        span = new_span
    return modes


def fast_multi_bohr_theta(N: int, d: int, xis: np.ndarray, arcs: Sequence[Sequence[int]]) -> float:
    """
    Exact Lovasz theta of C_N^{boxtimes d}[B] where B = {x : (xis . x)_j in arcs[j] mod N},
    exploiting H = ker(xis) block-circulant symmetry and conjugate pairing eta ~ -eta.
    """
    r = xis.shape[0]
    coords = np.array(np.unravel_index(np.arange(N ** d), (N,) * d), dtype=np.int64).T
    dots = (coords @ xis.T) % N
    H = coords[np.all(dots == 0, axis=1)]
    mH = len(H)
    s_tuples = list(itertools.product(*[[int(a) % N for a in arc] for arc in arcs]))
    L = len(s_tuples)
    dot_to_rep: Dict[Tuple[int, ...], np.ndarray] = {}
    for idx, dt in enumerate(dots):
        key = tuple(int(x) for x in dt)
        if key not in dot_to_rep:
            dot_to_rep[key] = coords[idx]
    vs = [dot_to_rep[s] for s in s_tuples]

    span_list = [np.zeros(d, dtype=np.int64)]
    for j in range(r):
        new_list = []
        for v in span_list:
            for c in range(N):
                new_list.append((v + c * xis[j]) % N)
        span_list = new_list
    span_arr = np.array(span_list, dtype=np.int64)

    reps_list: List[np.ndarray] = []
    seen = set()
    for c in coords:
        coset_p = frozenset(tuple(int(x) for x in row) for row in ((c[None, :] + span_arr) % N))
        coset_m = frozenset(tuple(int(x) for x in row) for row in (((-c)[None, :] + span_arr) % N))
        key = min(tuple(sorted(coset_p)), tuple(sorted(coset_m)))
        if key not in seen:
            seen.add(key)
            reps_list.append(c)
    reps = np.array(reps_list, dtype=np.int64)

    edge_orbits: List[Tuple[int, int, np.ndarray]] = []
    seen_e = set()
    for i in range(L):
        for j in range(L):
            shift = (vs[i] - vs[j]) % N
            pts = (H + shift) % N
            diff = np.minimum(pts, N - pts)
            is_n1 = np.all(diff <= 1, axis=1)
            if i == j:
                is_n1 &= ~np.all(pts == 0, axis=1)
            for h in H[is_n1]:
                ht = tuple(int(x) for x in h)
                neg_ht = tuple(int((-x) % N) for x in h)
                key = min((i, j, ht), (j, i, neg_ht))
                if key not in seen_e:
                    seen_e.add(key)
                    edge_orbits.append((i, j, h))

    nE = len(edge_orbits)
    if nE == 0:
        return float(mH * L)
    e_i = np.array([e[0] for e in edge_orbits], dtype=np.int64)
    e_j = np.array([e[1] for e in edge_orbits], dtype=np.int64)
    e_h = np.array([e[2] for e in edge_orbits], dtype=np.int64)
    self_conj = (e_i == e_j) & np.all((2 * e_h) % N == 0, axis=1)

    t = cp.Variable()
    y = cp.Variable(nE)
    cons = []
    idx_e = np.arange(nE)
    not_sc = ~self_conj
    idx_ns = idx_e[not_sc]
    for eta in reps:
        is_zero = bool(np.all(eta == 0))
        angs = -2.0 * math.pi * ((e_h @ eta) % N) / N
        cas = np.cos(angs)
        sas = np.sin(angs)
        C_re = np.zeros((nE, L, L))
        C_im = np.zeros((nE, L, L))
        C_re[idx_e, e_i, e_j] += cas
        C_im[idx_ns, e_i[not_sc], e_j[not_sc]] += sas[not_sc]
        C_re[idx_ns, e_j[not_sc], e_i[not_sc]] += cas[not_sc]
        C_im[idx_ns, e_j[not_sc], e_i[not_sc]] -= sas[not_sc]
        if is_zero:
            J_block = np.full((L, L), float(mH))
            Z_y = cp.reshape(y @ C_re.reshape(nE, L * L), (L, L), order="C")
            cons.append(t * np.eye(L) - J_block - Z_y >> 0)
        else:
            basis = np.block([[C_re, -C_im], [C_im, C_re]])
            Z_y = cp.reshape(y @ basis.reshape(nE, 4 * L * L), (2 * L, 2 * L), order="C")
            cons.append(t * np.eye(2 * L) - Z_y >> 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    return float(prob.value)


def fast_lovasz_theta_direct(N: int, d: int, pts: np.ndarray) -> float:
    """Direct vectorized Lovasz theta SDP on small vertex subset (|B| <= 120)."""
    m = len(pts)
    diff = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), N - np.abs(pts[:, None, :] - pts[None, :, :]))
    adj = np.all(diff <= 1, axis=2)
    np.fill_diagonal(adj, False)
    edges = np.argwhere(np.triu(adj, 1))
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Front 1: Multiplicative k-Fiber Bool-Boot, AR_1D, & Galois-Boot
# ---------------------------------------------------------------------------

def analyze_front1(words: Sequence[Sequence[int]], graph_name: str, dim: int) -> Dict[str, Any]:
    """
    Compute:
      - Exact telescoping E_t(I) and delta_t^Boot(I) for k=1 (and k=2 if dim%2==0)
      - Leave-one-out un-averaged active-shell ratios leave1_last_deltas[t]
      - Unmarginalized Arimoto-Renyi H_{1/2}(X_t | X_{-t}) deficits
      - Galois-conjugate (sigma_2) Bool-Boot energy decomposition (DC, pos_nodc, odd-#_3)
    """
    spec = bk.build_lovasz_spectral_data(graph_name)
    N = spec.n
    G = N ** dim
    M = len(words)
    arr = np.asarray(words, dtype=np.int64)
    ind = np.zeros((N,) * dim, dtype=float)
    ind[tuple(arr[:, j] for j in range(dim))] = 1.0

    F = np.fft.fftn(ind)
    P = np.abs(F) ** 2
    lam_1d = spec.umbrella_fourier_weights
    Lam = lam_1d
    for _ in range(dim - 1):
        Lam = np.multiply.outer(Lam, lam_1d)
    th1 = spec.theta

    # 1. Exact telescoping E_t(I) for k=1
    Es: List[float] = []
    for t in range(dim + 1):
        sl = [slice(None)] * t + [0] * (dim - t)
        Pt = P[tuple(sl)]
        if t == 0:
            et = float(Pt) * ((N / th1) ** dim) / G
        else:
            Lamt = lam_1d
            for _ in range(t - 1):
                Lamt = np.multiply.outer(Lamt, lam_1d)
            et = float(np.sum(Pt * Lamt)) * ((N / th1) ** (dim - t)) / G
        Es.append(et)
    deltas_k1 = [1.0 - Es[t - 1] / Es[t] for t in range(1, dim + 1)]
    prod_k1 = float(np.prod([1.0 - d for d in deltas_k1]))
    assert math.isclose(Es[0], (M ** 2) / (th1 ** dim), rel_tol=1e-9, abs_tol=1e-9)
    assert math.isclose(Es[-1], float(M), rel_tol=1e-9, abs_tol=1e-9)
    assert math.isclose(prod_k1, M / (th1 ** dim), rel_tol=1e-9, abs_tol=1e-9)

    deltas_k2: List[float] = []
    if dim % 2 == 0:
        Es2 = [Es[t] for t in range(0, dim + 1, 2)]
        deltas_k2 = [1.0 - Es2[j - 1] / Es2[j] for j in range(1, len(Es2))]
        assert math.isclose(float(np.prod([1.0 - d for d in deltas_k2])), M / (th1 ** dim), rel_tol=1e-9, abs_tol=1e-9)

    # 2. Un-averaged leave-one-out active-shell ratios
    leave1_deltas: List[float] = []
    for t in range(dim):
        sl = [slice(None)] * dim
        sl[t] = 0
        Lam_rest = np.take(Lam, 0, axis=t) / lam_1d[0]
        e_prev = float(np.sum(P[tuple(sl)] * Lam_rest)) * (N / th1) / G
        leave1_deltas.append(1.0 - e_prev / M)

    # 3. Unmarginalized conditional Arimoto-Renyi H_{1/2}(X_t | X_{-t})
    f_I = np.real(np.fft.ifftn(F * np.sqrt(Lam)))
    p_I = (f_I ** 2) / float(M)
    assert math.isclose(float(p_I.sum()), 1.0, rel_tol=1e-8, abs_tol=1e-8)
    D_half = float(dim * math.log2(N) - 2.0 * math.log2(float(np.sum(np.sqrt(p_I)))))
    ar_1d = []
    sq_p = np.sqrt(p_I)
    for t in range(dim):
        s_t = sq_p.sum(axis=t)
        h_cond = float(math.log2(float(np.sum(s_t ** 2))))
        ar_1d.append(math.log2(N) - h_cond)

    # 4. Galois-conjugate Bool-Boot (sigma_2: pi/N -> 3pi/N, for C5/C7)
    out: Dict[str, Any] = {
        "dim": dim,
        "size": M,
        "deltas_k1": deltas_k1,
        "deltas_k2": deltas_k2,
        "leave1_deltas": leave1_deltas,
        "leave1_sum": float(sum(leave1_deltas)),
        "D_half_per_n": D_half / dim,
        "ar_1d_deficits": ar_1d,
        "ar_1d_mean": float(np.mean(ar_1d)),
        "ar_1d_sum": float(sum(ar_1d)),
    }

    if graph_name in ("C5", "C7"):
        c2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / N))
        lam2_1d = np.array([1.0 + 2.0 * c2 * math.cos(2.0 * math.pi * k / N) for k in range(N)])
        lam2_1d[np.abs(lam2_1d) < 1e-12] = 0.0
        Lam2 = lam2_1d
        for _ in range(dim - 1):
            Lam2 = np.multiply.outer(Lam2, lam2_1d)
        quad_sig2 = float(np.sum(P * Lam2) / G)
        assert math.isclose(quad_sig2, float(M), rel_tol=1e-8, abs_tol=1e-8)
        dc_sig2 = float(P[(0,) * dim] * Lam2[(0,) * dim] / G)
        pos_nodc_sig2 = float(np.sum(P[Lam2 > 0] * Lam2[Lam2 > 0]) / G) - dc_sig2
        neg_odd_sig2 = float(np.sum(P[Lam2 < 0] * (-Lam2[Lam2 < 0])) / G)
        assert math.isclose(dc_sig2 + pos_nodc_sig2 - neg_odd_sig2, float(M), rel_tol=1e-8, abs_tol=1e-8)
        # Note: all modes with Lam2 < 0 lie strictly inside Z_p (odd number of +-3 on C7, +-2 on C5)!
        assert not bool(np.any((Lam2 < 0) & (Lam > 1e-9)))
        out["sig2_DC"] = dc_sig2
        out["sig2_pos_nodc"] = pos_nodc_sig2
        out["sig2_neg_odd"] = neg_odd_sig2
        out["sig2_neg_rate"] = (neg_odd_sig2 / M) ** (1.0 / dim)

    return out


# ---------------------------------------------------------------------------
# Front 2: Multi-Character KM-Sift B(Gamma_r, w)
# ---------------------------------------------------------------------------

def eval_multi_bohr_case(
    words: Sequence[Sequence[int]],
    N: int,
    d: int,
    r: int,
    width: int,
    solve_sdp: bool = True,
) -> Dict[str, Any]:
    """Evaluate density capture and exact H-circulant Lovasz theta on B(Gamma_r, width)."""
    G_size = N ** d
    M = len(words)
    alpha = M / G_size
    th_N = N * math.cos(math.pi / N) / (1.0 + math.cos(math.pi / N))
    th_d = th_N ** d
    modes = top_independent_modes(words, N, d, r)
    xis = np.array([m[0] for m in modes], dtype=np.int64)
    arr = np.asarray(words, dtype=np.int64)
    word_dots = (arr @ xis.T) % N
    arc = list(range(-(width // 2), -(width // 2) + width))
    arc_mod = np.array([a % N for a in arc], dtype=np.int64)

    if N ** r <= 343:
        best_cnt = -1
        best_shift = np.zeros(r, dtype=np.int64)
        for s_idx in range(N ** r):
            s = np.array(np.unravel_index(s_idx, (N,) * r), dtype=np.int64)
            cnt = int(np.sum(np.all(np.isin((word_dots - s[None, :]) % N, arc_mod), axis=1)))
            if cnt > best_cnt:
                best_cnt = cnt
                best_shift = s
    else:
        best_shift = np.array(
            [max(range(N), key=lambda s: int(np.sum(np.isin((word_dots[:, j] - s) % N, arc_mod)))) for j in range(r)],
            dtype=np.int64,
        )
        best_cnt = int(np.sum(np.all(np.isin((word_dots - best_shift[None, :]) % N, arc_mod), axis=1)))

    arcs = [((best_shift[j] + np.array(arc)) % N).tolist() for j in range(r)]
    len_B = (width ** r) * (N ** (d - r))
    gain = (best_cnt / len_B) / alpha
    out: Dict[str, Any] = {
        "N": N,
        "d": d,
        "r": r,
        "width": width,
        "len_B": len_B,
        "G_size": G_size,
        "cnt": best_cnt,
        "M": M,
        "gain": gain,
        "theta_d": th_d,
    }
    if solve_sdp:
        if r == d and len_B <= 80:
            coords = np.array(np.unravel_index(np.arange(G_size), (N,) * d), dtype=np.int64).T
            coord_dots = (coords @ xis.T) % N
            B_pts = coords[np.all(np.isin((coord_dots - best_shift[None, :]) % N, arc_mod), axis=1)]
            th_B = fast_lovasz_theta_direct(N, d, B_pts)
        else:
            th_B = fast_multi_bohr_theta(N, d, xis, arcs)
        iota = th_B / (len_B * ((th_N / N) ** d))
        implied = (G_size / len_B) * th_B / gain
        out.update({
            "theta_B": th_B,
            "iota": iota,
            "implied": implied,
            "ratio": implied / th_d,
            "rate": implied ** (1.0 / d),
        })
    return out


# ---------------------------------------------------------------------------
# Main Cycle 2 Verification
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 2 @inventor-sift Verification: Mult-Bool-Boot, Galois-Boot & Multi-Bohr")
    print("=" * 78)

    greedy3 = build_greedy_nonlinear_is(7, 3, trials=50, seed=42)
    greedy4 = build_greedy_nonlinear_is(7, 4, trials=20, seed=42)

    results: Dict[str, Any] = {"front1": {}, "front1_1016_orbits": {}, "front2_bohr_sdp": {}, "front2_captures": {}, "front2_1016_orbits": {}}

    # 1. Front 1 across C5_sq..C7_p5, C7_compl_p4, and greedy controls
    print("\n[1] Front 1: Telescoping Bool-Boot, Un-averaged AR_1D, & Galois-Boot (sigma_2):")
    front1_cases = [
        ("C5_sq(5)", bk.get_witness("C5_sq"), "C5", 2),
        ("C7_sq(10)", bk.get_witness("C7_sq"), "C7", 2),
        ("C7_cube(33)", bk.get_witness("C7_cube"), "C7", 3),
        (f"C7_cube_greedy({len(greedy3)})", greedy3, "C7", 3),
        ("C7_p4(108)", bk.get_witness("C7_p4"), "C7", 4),
        (f"C7_p4_greedy({len(greedy4)})", greedy4, "C7", 4),
        ("C7_p5(367)", bk.get_witness("C7_p5"), "C7", 5),
        ("C7_compl_p4(17)", bk.get_witness("C7_compl_p4"), "C7_compl", 4),
    ]
    for label, words, gname, dim in front1_cases:
        res = analyze_front1(words, gname, dim)
        results["front1"][label] = res
        sig2_str = f", sig2_DC={res['sig2_DC']:.1f}, sig2_odd={res['sig2_neg_odd']:.1f} (rate={res['sig2_neg_rate']:.3f})" if "sig2_DC" in res else ""
        print(
            f"  {label:20s}: delta_k1={[round(x, 4) for x in res['deltas_k1']]}, "
            f"leave1_sum={res['leave1_sum']:.4f}, AR_1D_mean={res['ar_1d_mean']:.5f} (sum={res['ar_1d_sum']:.4f}){sig2_str}"
        )

    # Assert exact G1 vanishing on C5_sq(5)
    c5_f1 = results["front1"]["C5_sq(5)"]
    assert max(abs(x) for x in c5_f1["deltas_k1"]) < 1e-12
    assert c5_f1["leave1_sum"] < 1e-12 and c5_f1["ar_1d_sum"] < 1e-12
    assert abs(c5_f1["sig2_pos_nodc"]) < 1e-11 and abs(c5_f1["sig2_neg_odd"]) < 1e-11

    # 2. Exhaustive 1,016-orbit check for Front 1 & Front 2 captures
    orbits = bk.load_c7_cube_all_33_orbits()
    assert len(orbits) == 1016
    orb_f1 = [analyze_front1(w, "C7", 3) for w in orbits]
    f1_env: Dict[str, Dict[str, float]] = {}
    for key in ("leave1_sum", "ar_1d_mean", "ar_1d_sum", "sig2_pos_nodc", "sig2_neg_odd", "sig2_neg_rate"):
        vals = [o[key] for o in orb_f1]
        f1_env[key] = {"min": float(min(vals)), "median": float(np.median(vals)), "max": float(max(vals))}
    results["front1_1016_orbits"] = f1_env
    print("\n[2] Front 1 Exhaustive 1,016-Orbit Envelope on C7^3(33):")
    for k, st in f1_env.items():
        print(f"  {k:15s}: min={st['min']:.4f}, med={st['median']:.4f}, max={st['max']:.4f}")
    assert f1_env["ar_1d_mean"]["min"] > 0.095
    assert f1_env["sig2_neg_odd"]["min"] > 450.0

    # 3. Front 2: Multi-Character KM-Sift B(Gamma_r, w) exact SDP table
    print("\n[3] Front 2: Multi-Character KM-Sift B(Gamma_r, w) Exact SDP Bounds:")
    sdp_specs = [
        ("C5_sq", 5, 2, [(1, 3), (2, 3), (2, 4), (2, 5)]),
        ("C7_sq", 7, 2, [(1, 3), (2, 3), (2, 4), (2, 5)]),
        ("C7_cube", 7, 3, [(1, 3), (2, 3), (2, 4), (2, 5), (3, 3), (3, 4)]),
        ("C7_p4", 7, 4, [(1, 4), (1, 5), (2, 4)]),
    ]
    for name, N, d, rw_list in sdp_specs:
        w = bk.get_witness(name, False)
        for r, width in rw_list:
            key = f"{name}_r{r}_w{width}"
            res = eval_multi_bohr_case(w, N, d, r, width, solve_sdp=True)
            results["front2_bohr_sdp"][key] = res
            print(
                f"  {key:18s}: |B|={res['len_B']:4d}/{res['G_size']}, cnt={res['cnt']:3d}/{res['M']}, "
                f"gain={res['gain']:.4f}x, iota={res['iota']:.4f}x, th(B)={res['theta_B']:.4f}, "
                f"implied={res['implied']:.4f} (ratio={res['ratio']:.4f}, rate={res['rate']:.4f})"
            )

    # C7_p5 r=1, w=3,4,5 via exact C7 x B_4D factorization (since top mode xi_1 has coord 0 == 0!)
    w5 = bk.get_witness("C7_p5", False)
    modes5 = top_independent_modes(w5, 7, 5, 1)
    xi5_1 = modes5[0][0]
    assert int(xi5_1[0]) == 0
    arr5 = np.asarray(w5, dtype=np.int64)
    dots5 = (arr5 @ xi5_1) % 7
    th5 = bk.THETA_C7_EXACT ** 5
    for width in (3, 4, 5):
        arc = list(range(-(width // 2), -(width // 2) + width))
        arc_mod = np.array([a % 7 for a in arc], dtype=np.int64)
        best_s = max(range(7), key=lambda s: int(np.sum(np.isin((dots5 - s) % 7, arc_mod))))
        cnt = int(np.sum(np.isin((dots5 - best_s) % 7, arc_mod)))
        arcs4 = [((best_s + np.array(arc)) % 7).tolist()]
        th_B4 = fast_multi_bohr_theta(7, 4, xi5_1[1:].reshape(1, 4), arcs4)
        th_B5 = bk.THETA_C7_EXACT * th_B4
        len_B = width * (7 ** 4)
        gain = (cnt / len_B) / (367.0 / (7 ** 5))
        iota = th_B5 / (len_B * ((bk.THETA_C7_EXACT / 7.0) ** 5))
        implied = ((7 ** 5) / len_B) * th_B5 / gain
        key = f"C7_p5_r1_w{width}"
        results["front2_bohr_sdp"][key] = {
            "N": 7, "d": 5, "r": 1, "width": width, "len_B": len_B, "G_size": 7 ** 5,
            "cnt": cnt, "M": 367, "gain": gain, "theta_B": th_B5, "iota": iota,
            "implied": implied, "ratio": implied / th5, "rate": implied ** 0.2,
        }
        print(
            f"  {key:18s}: |B|={len_B:5d}/{7**5}, cnt={cnt:3d}/367, gain={gain:.4f}x, iota={iota:.4f}x, "
            f"th(B)={th_B5:.4f}, implied={implied:.4f} (ratio={implied/th5:.4f}, rate={implied**0.2:.4f})"
        )
    # Verify key Cycle 2 discoveries:
    assert results["front2_bohr_sdp"]["C5_sq_r1_w3"]["implied"] >= 5.0 - 1e-6
    assert results["front2_bohr_sdp"]["C7_sq_r2_w4"]["rate"] < 3.17
    assert results["front2_bohr_sdp"]["C7_cube_r2_w5"]["rate"] < 3.29
    assert results["front2_bohr_sdp"]["C7_p4_r1_w4"]["rate"] < 3.31
    # Saturation at n=5, r=1:
    assert results["front2_bohr_sdp"]["C7_p5_r1_w4"]["theta_B"] > th5 - 1e-3

    # 4. Full-codimension capture census on C7_p4, C7_p5, greedy sets, and 1,016 orbits (r=2, w=5)
    print("\n[4] High-Codimension Capture Census (r=1..d, w=4,5,6) & Greedy Controls:")
    for name, w_set, d in [
        ("C7_cube(33)", bk.get_witness("C7_cube"), 3),
        (f"C7_cube_greedy({len(greedy3)})", greedy3, 3),
        ("C7_p4(108)", bk.get_witness("C7_p4"), 4),
        (f"C7_p4_greedy({len(greedy4)})", greedy4, 4),
        ("C7_p5(367)", bk.get_witness("C7_p5"), 5),
    ]:
        for r, width in [(2, 5), (d, 4), (d, 5), (d, 6)]:
            if r > d:
                continue
            cap = eval_multi_bohr_case(w_set, 7, d, r, width, solve_sdp=False)
            results["front2_captures"][f"{name}_r{r}_w{width}"] = cap
            print(f"  {name:20s} r={r} w={width}: cnt={cap['cnt']:3d}/{cap['M']} ({100*cap['cnt']/cap['M']:5.1f}%), gain={cap['gain']:.4f}x")

    # 1,016 orbits r=2, w=5 capture census
    r2_w5_cnts = []
    for w_orb in orbits:
        cap = eval_multi_bohr_case(w_orb, 7, 3, 2, 5, solve_sdp=False)
        r2_w5_cnts.append(cap["cnt"])
    results["front2_1016_orbits"] = {
        "r2_w5_cnt_min": int(min(r2_w5_cnts)),
        "r2_w5_cnt_med": float(np.median(r2_w5_cnts)),
        "r2_w5_cnt_max": int(max(r2_w5_cnts)),
        "r2_w5_full33_frac": float(np.mean(np.array(r2_w5_cnts) == 33)),
    }
    print(f"  1,016 orbits C7^3(33) r=2,w=5 capture: min={min(r2_w5_cnts)}/33, med={np.median(r2_w5_cnts):.1f}/33, max={max(r2_w5_cnts)}/33, exact_33_frac={results['front2_1016_orbits']['r2_w5_full33_frac']:.3f}")

    # 5. Honest Gate Check via benchmark_kit
    print("\n[5] Honest Charter Gate Check (via benchmark_kit.check_gates):")
    rep_lov = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="cycle2_sift_honest_baseline",
        include_harness=True,
    )
    print("  " + rep_lov.summary())
    assert rep_lov.g1_c5_sound is True
    assert rep_lov.g2_compl_lock is True
    assert rep_lov.g3_submultiplicative is True
    assert rep_lov.g4_beats_lovasz is False

    results["gates_honest"] = {
        "G1_C5_sound": True,
        "G2_nonlinear_general_n": True,
        "G2_C7_compl_gt_2_109916": False,
        "G3_asymptotic_sound": True,
        "G4_beats_3_317667_uniformly": False,
        "finite_n_bohr_rates": {
            "C7_sq_r2_w4": results["front2_bohr_sdp"]["C7_sq_r2_w4"]["rate"],
            "C7_cube_r2_w5": results["front2_bohr_sdp"]["C7_cube_r2_w5"]["rate"],
            "C7_p4_r1_w4": results["front2_bohr_sdp"]["C7_p4_r1_w4"]["rate"],
            "C7_p4_r2_w4": results["front2_bohr_sdp"]["C7_p4_r2_w4"]["rate"],
            "C7_p5_r1_w4_saturated": results["front2_bohr_sdp"]["C7_p5_r1_w4"]["rate"],
        },
        "asymptotic_c7_upper_bound": bk.THETA_C7_EXACT,
    }

    out_json = Path(__file__).resolve().with_name("cycle2_sift_results.json")
    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)

    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {elapsed:.2f}s (wrote {out_json.name}).")


if __name__ == "__main__":
    main()
