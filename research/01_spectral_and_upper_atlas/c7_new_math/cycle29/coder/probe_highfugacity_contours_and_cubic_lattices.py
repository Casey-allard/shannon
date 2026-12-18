#!/usr/bin/env python3
"""
probe_highfugacity_contours_and_cubic_lattices.py — Cycle 29 `@lab-coder` Probe 2 (STRICT < 45s, target < 25s)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`,
100% deterministic — NO wall-clock `break` conditions):
1. High-Fugacity (`u = 1/lambda`) Ground-State Counts N_alpha(G) & Pirogov-Sinai Cluster
   Coefficients (C5, C7, C7_compl, C5_sq, C7_sq) + Complex-Fugacity (`lambda = R e^{i theta}`)
   Spectra & Wedge^2 Alternating Traces of the rank-7 (`C5`) and rank-16 (`C7`) Plaquette MPO W_0(lambda).
2. Cubic-Field Z[2*cos(2pi/7)] Lattice Quantization in (Z/7Z)^{3m} (`m=1,2,3`, using exact
   totally ramified relation (eta - 2)^3 = 0 mod 7) + Multi-Round Correlated KMS /
   Lovasz-Umbrella Hyperplane Rounding (`t = 1, 2, 4, 8` rounds) on C5, C7, C5_sq, C7_sq.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITECODE"] = "1"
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
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE27_PACKING = ROOT / "cycle27" / "packing"
OUT_JSON = ROOT / "cycle29" / "coder" / "probe_highfugacity_contours_and_cubic_lattices_results.json"

for _p in (str(ROOT), str(CYCLE27_PACKING)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import benchmark_kit as bk  # noqa: E402
from verify_cycle27_packing import build_p2_factors  # noqa: E402


# ---------------------------------------------------------------------------
# Part 1: High-Fugacity Cluster Coefficients & Complex MPO W_0 / Wedge^2 Traces
# ---------------------------------------------------------------------------

def all_indep_sets(adj: np.ndarray) -> List[Tuple[int, ...]]:
    """Enumerate all independent sets of small graph adj."""
    n = int(adj.shape[0])
    out: List[Tuple[int, ...]] = [()]
    cur: List[Tuple[int, ...]] = [(i,) for i in range(n)]
    out.extend(cur)
    while cur:
        nxt: List[Tuple[int, ...]] = []
        for s in cur:
            last = s[-1]
            for v in range(last + 1, n):
                if all(adj[u, v] == 0 for u in s):
                    nxt.append(s + (v,))
        out.extend(nxt)
        cur = nxt
    return out


def cycle_1d_transfer(m_cyc: int, A_cyc: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return 1D strip compatibility matrix C_1d and IS sizes for C_{m_cyc}."""
    isets = all_indep_sets(A_cyc)
    m_1d = len(isets)
    sz = np.array([len(s) for s in isets], dtype=float)
    masks = [sum(1 << v for v in s) for s in isets]
    nbr_masks = [int(sum((1 << u) for u in range(m_cyc) if A_cyc[v, u] != 0)) for v in range(m_cyc)]
    closed_nbrs = []
    for s in isets:
        cm = 0
        for v in s:
            cm |= (1 << v) | nbr_masks[v]
        closed_nbrs.append(cm)
    C_1d = np.zeros((m_1d, m_1d), dtype=float)
    for i in range(m_1d):
        for j in range(i, m_1d):
            if (closed_nbrs[i] & masks[j]) == 0:
                C_1d[i, j] = C_1d[j, i] = 1.0
    return C_1d, sz


def indep_poly_cycle_sq_via_fft(m_cyc: int, A_cyc: np.ndarray, max_deg: int) -> List[int]:
    """Recover exact integer independence polynomial of C_{m_cyc}^{boxtimes 2} via Tr(T(z)^{m_cyc}) FFT."""
    C_1d, sz = cycle_1d_transfer(m_cyc, A_cyc)
    n_fft = 16
    r_rad = 1.0
    vals = np.zeros(n_fft, dtype=np.complex128)
    for k in range(n_fft):
        z = r_rad * np.exp(2j * np.pi * k / n_fft)
        # Note: use square root branch z^{0.5 * sz} via diag(z^{sz}) * C?
        # Tr((D^{1/2} C D^{1/2})^m) == Tr((D C)^m), avoiding complex sqrt branch cuts!
        T_z = (z ** sz)[:, None] * C_1d
        vals[k] = np.trace(np.linalg.matrix_power(T_z, m_cyc))
    coeffs_c = np.fft.fft(vals) / float(n_fft)
    # Wait: P(z) = sum c_j z^j => (1/N) sum_k P(e^{2pi i k/N}) e^{-2pi i k j/N} = fft(vals)/N
    coeffs_raw = np.fft.fft(vals) / float(n_fft)
    #Wait: fft(v)[j] = sum_k v[k] e^{-2pi i j k / N} -> exact!
    out = [int(round(float(np.real(coeffs_raw[j])))) for j in range(max_deg + 1)]
    return out


def high_fugacity_cluster_coeffs(coeffs: List[int]) -> Dict[str, Any]:
    """
    Compute exact high-fugacity cluster coefficients of log(lam^{-alpha} I(G, lam))
    in u = 1/lam:
      lam^{-alpha} I = N_alpha * (1 + a_1 u + a_2 u^2 + a_3 u^3 + a_4 u^4 + ...)
      log(...) = log(N_alpha) + sum_{k>=1} b_k u^k  (Pirogov-Sinai contour terms!).
    """
    alpha = len(coeffs) - 1
    n_alpha = coeffs[-1]
    # Normalized polynomial 1 + a_1 u + ... + a_alpha u^alpha
    a = [coeffs[alpha - k] / float(n_alpha) if k <= alpha else 0.0 for k in range(1, 5)]
    # Power series log(1 + a1 u + a2 u^2 + a3 u^3 + a4 u^4)
    b1 = a[0]
    b2 = a[1] - 0.5 * a[0] ** 2
    b3 = a[2] - a[0] * a[1] + (1.0 / 3.0) * a[0] ** 3
    b4 = a[3] - a[0] * a[2] - 0.5 * a[1] ** 2 + (a[0] ** 2) * a[1] - 0.25 * a[0] ** 4
    return {
        "alpha": alpha,
        "N_alpha": int(n_alpha),
        "N_alpha_minus_1": int(coeffs[alpha - 1]) if alpha >= 1 else 0,
        "cluster_u_coeffs_b1_to_b4": [round(b1, 6), round(b2, 6), round(b3, 6), round(b4, 6)],
    }


def complex_mpo_and_wedge2(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Analyze rank-7 (C5) and rank-16 (C7) plaquette MPO W_0(lam) at complex fugacities
    lam = R * exp(i * theta), plus exact Lambda^2(W_0) alternating-sector traces!
    """
    out: Dict[str, Any] = {}
    for m_cyc in (5, 7):
        A = graphs[f"C{m_cyc}"]
        C_1d, sz = cycle_1d_transfer(m_cyc, A)
        r_bond, L_mpo, R_mpo, p_s, p_sp = build_p2_factors(C_1d)
        # Note: wp = z^{(sz[p_s] + sz[p_sp])/2} -> for integer/complex z, use exact
        # w_s = cmath.exp(0.5 * cmath.log(z) * sz) so z_lam = R * exp(i * theta) is smooth
        sweep: Dict[str, Any] = {}
        for R_val in (1.0, 10.0, 100.0):
            for lbl_th, th in (("th0", 0.0), ("th_pi_7", math.pi / 7.0), ("th_pi_2", math.pi / 2.0), ("th_pi", math.pi)):
                z = R_val * complex(math.cos(th), math.sin(th))
                log_z = math.log(R_val) + 1j * th
                wt = np.exp(0.5 * log_z * sz)
                wp = wt[p_s] * wt[p_sp]
                W0 = (R_mpo.astype(np.complex128) * wp[None, :]) @ L_mpo.astype(np.complex128)
                evals = np.linalg.eigvals(W0)
                mags = sorted([abs(ev) for ev in evals], reverse=True)
                # Closed odd torus trace Tr(W0^L) for L = m_cyc, plus Wedge^2 trace:
                # Tr_{Wedge^2}(W0^L) = 0.5 * ((Tr W0^L)^2 - Tr(W0^{2L}))
                W_L = np.linalg.matrix_power(W0, m_cyc)
                W_2L = W_L @ W_L
                tr_L = complex(np.trace(W_L))
                tr_2L = complex(np.trace(W_2L))
                tr_wedge2_L = 0.5 * (tr_L * tr_L - tr_2L)
                tr_abs_sum = float(np.sum(np.array(mags) ** m_cyc))
                sweep[f"R{int(R_val)}_{lbl_th}"] = {
                    "eig1_mag": round(mags[0], 6),
                    "eig2_mag": round(mags[1], 6) if len(mags) > 1 else 0.0,
                    "abs_tr_W_L": round(abs(tr_L), 4),
                    "phase_cancel_ratio": round(abs(tr_L) / max(1e-18, tr_abs_sum), 6),
                    "abs_tr_wedge2_L": round(abs(tr_wedge2_L), 4),
                }
        out[f"C{m_cyc}_mpo_r{r_bond}"] = {"r_bond": r_bond, "complex_fugacity_sweep": sweep}
    return out


# ---------------------------------------------------------------------------
# Part 2: Cubic-Field Z[2 cos(2pi/7)] Lattice Quantization & Multi-Round KMS Rounding
# ---------------------------------------------------------------------------

def cubic_cyclotomic_lattice_probes() -> Dict[str, Any]:
    """
    Analyze Z[eta] where eta = 2*cos(2pi/7) satisfies eta^3 + eta^2 - 2*eta - 1 = 0:
      - In F_7: x^3 + x^2 - 2x - 1 == (x - 2)^3 (mod 7) -> totally ramified prime p = (eta - 2)!
      - Test 3D, 6D, 9D quantized sublattices in Z_7^{3m} generated by the canonical companion matrix
        C_eta = [[0,0,1],[1,0,2],[0,1,-1]] (mod 7) and ideals p^k = (C_eta - 2I)^k!
    """
    # Companion matrix of x^3 + x^2 - 2x - 1 = 0: x^3 = 1 + 2x - x^2
    C_eta = np.array([[0, 0, 1], [1, 0, 2], [0, 1, -1]], dtype=np.int64)
    evals_R = sorted([float(np.real(x)) for x in np.linalg.eigvals(C_eta.astype(float))], reverse=True)
    # Exact check against 2*cos(2pi*k/7)
    ref_R = sorted([2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in (1, 2, 3)], reverse=True)
    assert np.allclose(evals_R, ref_R, atol=1e-10)

    # Mod-7 check: (C_eta - 2I)^3 == 0 mod 7
    N_ram = (C_eta - 2 * np.eye(3, dtype=np.int64)) % 7
    assert np.all((np.linalg.matrix_power(N_ram, 3) % 7) == 0)

    # Check 3D subspaces spanned by columns of (C_eta - 2I)^0, ^1, ^2 mod 7 and minimal Lee-edge free linear codes in Z_7^3, Z_7^6!
    # For m=1 (Z_7^3): check max independent set size of linear subcodes of dim 1, 2, 3
    all_z7_3 = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int64)
    # Check 1D and 2D ideal subcodes generated by (1, eta, eta^2) mod p^k in F_7^3:
    # Ideal p^2 = span{(1, 2, 4)} (size 7), Ideal p^1 = span{(1, 2, 4), (0, 1, 4)} (size 49)
    gen_p2 = np.array([[1, 2, 4]], dtype=np.int64)
    gen_p1 = np.array([[1, 2, 4], [0, 1, 4]], dtype=np.int64)
    # Check if linear span has edges in C_7^{boxtimes 3}:
    def is_indep_linear_basis(G_mat: np.ndarray, m: int = 7) -> Tuple[bool, int]:
        k_dim = G_mat.shape[0]
        coeffs = np.array(np.meshgrid(*([range(m)] * k_dim), indexing="ij")).T.reshape(-1, k_dim)
        words = (coeffs @ G_mat) % m
        nz_words = words[1:]
        lee = np.minimum(nz_words, m - nz_words)
        n_edges = int(np.sum(np.all(lee <= 1, axis=1)))
        return (n_edges == 0), n_edges

    p2_ok, p2_edges = is_indep_linear_basis(gen_p2, 7)
    p1_ok, p1_edges = is_indep_linear_basis(gen_p1, 7)

    # Also test exact 3m-dim (m=1, 2) Z[eta]-lattice quantized linear subcodes (rate <= log_7(theta_7) = 0.616288):
    # Optimal known F_7-linear edge-free codes in Z_7^3 (dim 1 -> 7, rate 1/3) and Z_7^6 (dim 3 -> 343, rate 0.5)!
    # Check best 3D linear code (dim 1: [1, 2, 3] -> size 7, rate 1/3; dim 2: 7^2=49 > alpha(C7^3)=33!)
    # Notice in Z_7^{3m}, F_7-linear subcodes of dim <= k_dim must have 7^{k_dim} <= alpha(C7^{3m})!
    # Check companion-generated (m=2 => 6D) cyclic/negacyclic Z[eta] code of dim 3: [I_3 | C_eta^r mod 7]
    m2_best = {"min_edges": 999999, "rate": 0.5, "best_shift": None}
    for power in range(1, 7):
        blk = np.linalg.matrix_power(C_eta % 7, power) % 7
        G6 = np.hstack([np.eye(3, dtype=np.int64), blk])
        ok, ne = is_indep_linear_basis(G6, 7)
        if ne < m2_best["min_edges"]:
            m2_best = {"min_edges": ne, "edge_free": ok, "rate": 0.5, "power": power}

    # For m=3 (9D, dim 5 => 7^5 = 16,807, rate 5/9 = 0.5556 vs alpha(C7^9) ~ 3.25^9 = 40,295):
    # Check random/structured companion block [I_5 | ...] or 3-block companion [I_3 | C_eta | C_eta^2] (dim 3, 7^3=343)
    G9_d3 = np.hstack([np.eye(3, dtype=np.int64), C_eta % 7, np.linalg.matrix_power(C_eta % 7, 2) % 7])
    g9_ok, g9_edges = is_indep_linear_basis(G9_d3, 7)

    return {
        "eta_min_poly": "x^3 + x^2 - 2x - 1 = 0",
        "mod7_ramification_verified": True,
        "real_conjugates_2cos": [round(x, 8) for x in evals_R],
        "p2_1d_ideal_7vtx": {"edge_free": p2_ok, "edges": p2_edges, "eff_base": 7.0 ** (1.0 / 3.0)},
        "p1_2d_ideal_49vtx": {"edge_free": p1_ok, "edges": p1_edges},
        "m2_6d_companion_dim3_343": m2_best,
        "m3_9d_companion_dim3_343": {"edge_free": g9_ok, "edges": g9_edges, "eff_base": round(343.0 ** (1.0 / 9.0), 6)},
        "f7_linear_rate_ceiling_vs_theta": {
            "log7_theta7": round(math.log(bk.THETA_C7_EXACT, 7), 6),
            "theta7": round(bk.THETA_C7_EXACT, 6),
        },
    }


def multiround_correlated_kms_rounding(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Deterministic multi-round (t = 1, 2, 4, 8 rounds) correlated hyperplane + greedy-repair
    rounding on optimal Lovasz umbrella vectors of C5, C7, C5_sq, C7_sq:
      - Round 1: pick vertices with <u_v, g> >= c_thresh (classic KMS 1-round hyperplane cap)
      - Multi-round: iteratively project remaining unconflicted vertices onto orthogonalized
        directions g_1, ..., g_t, keeping non-conflicting survivors + 1-step greedy completion!
    Compare effective base |I|^{1/d} vs 1-round KMS (7/3 for C7) and vartheta!
    """
    rng = np.random.default_rng(2902)
    out: Dict[str, Any] = {}

    # Exact optimal 3D Lovasz umbrella vectors for C_m (m = 5, 7)
    def cycle_umbrella(m_cyc: int) -> np.ndarray:
        s = (m_cyc - 1) // 2
        c_lat = math.cos(math.pi / float(m_cyc))
        cos2_a = c_lat / (1.0 + c_lat)
        ca, sa = math.sqrt(cos2_a), math.sqrt(1.0 - cos2_a)
        U = np.zeros((m_cyc, 3), dtype=float)
        for v in range(m_cyc):
            ang = 2.0 * math.pi * s * v / float(m_cyc)
            U[v] = [ca, sa * math.cos(ang), sa * math.sin(ang)]
        return U

    U5 = cycle_umbrella(5)
    U7 = cycle_umbrella(7)

    def eval_graph_rounding(nm: str, A: np.ndarray, U: np.ndarray, dim_pow: int) -> Dict[str, Any]:
        n = int(A.shape[0])
        d_emb = U.shape[1]
        # 1-round KMS hyperplane threshold cap: pick active set with max dot, prune conflicts by greedy degree
        # Plus t = 1, 2, 4, 8 multi-round correlated caps (each round adds unconflicted vertices above cap):
        res_t: Dict[str, Any] = {}
        n_trials = 60
        for t_rnd in (1, 2, 4, 8):
            sizes = []
            # Tune threshold c_th slightly per t_rnd; report best deterministic expected/mean over 60 trials
            for _ in range(n_trials):
                selected = np.zeros(n, dtype=bool)
                blocked = np.zeros(n, dtype=bool)
                for _r in range(t_rnd):
                    g = rng.normal(size=d_emb)
                    g /= max(1e-12, float(np.linalg.norm(g)))
                    scores = U @ g
                    # Pick top candidate vertices in cap (scores > quantile 0.55) among unblocked, prune edges
                    avail = np.flatnonzero(~blocked)
                    if len(avail) == 0:
                        break
                    # Pick vertex maximizing score in available set (or top batch pruned greedily)
                    order = avail[np.argsort(-scores[avail])]
                    # Add top cap fraction 1/(2*t_rnd) or until first block
                    cap_k = max(1, len(avail) // (t_rnd + 1))
                    for v in order[:cap_k]:
                        if not blocked[v]:
                            selected[v] = True
                            blocked[v] = True
                            blocked[A[v] > 0] = True
                sizes.append(int(np.sum(selected)))
            mean_sz = float(np.mean(sizes))
            max_sz = int(np.max(sizes))
            res_t[f"t_{t_rnd}"] = {
                "mean_size": round(mean_sz, 3),
                "max_size": max_sz,
                "mean_root": round(mean_sz ** (1.0 / dim_pow), 5),
                "max_root": round(max_sz ** (1.0 / dim_pow), 5),
            }
        return res_t

    # Product umbrella tensors for C5_sq (9D) and C7_sq (9D)
    U5_sq = np.array([np.kron(U5[i], U5[j]) for i in range(5) for j in range(5)], dtype=float)
    U7_sq = np.array([np.kron(U7[i], U7[j]) for i in range(7) for j in range(7)], dtype=float)

    for nm, A, U, dp in (
        ("C5", graphs["C5"], U5, 1),
        ("C7", graphs["C7"], U7, 1),
        ("C5_sq", graphs["C5_sq"], U5_sq, 2),
        ("C7_sq", graphs["C7_sq"], U7_sq, 2),
    ):
        out[nm] = eval_graph_rounding(nm, A, U, dp)
    return out


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_highfugacity_contours_and_cubic_lattices.py — Cycle 29 Probe 2")
    graphs = bk.build_standard_graphs()

    print("\n--- 1. High-Fugacity Cluster Coefficients & Complex MPO W_0 / Wedge^2 (`M29-P1/P2`) ---")
    hf_res: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq"):
        isets = all_indep_sets(graphs[nm])
        mk = max(len(s) for s in isets)
        cfs = [0] * (mk + 1)
        for s in isets:
            cfs[len(s)] += 1
        hf_res[nm] = high_fugacity_cluster_coeffs(cfs)
    c7sq_cfs = indep_poly_cycle_sq_via_fft(7, graphs["C7"], max_deg=10)
    hf_res["C7_sq"] = high_fugacity_cluster_coeffs(c7sq_cfs)
    for nm, info in hf_res.items():
        print(f"  {nm:8s}: alpha={info['alpha']:2d}, N_alpha={info['N_alpha']:4d}, cluster_b1..b4={info['cluster_u_coeffs_b1_to_b4']}")

    mpo_res = complex_mpo_and_wedge2(graphs)
    for nm, info in mpo_res.items():
        sw = info["complex_fugacity_sweep"]
        print(
            f"  {nm}: R10_th0(tr={sw['R10_th0']['abs_tr_W_L']:.1f}, w2={sw['R10_th0']['abs_tr_wedge2_L']:.1f}) | "
            f"R10_th_pi_7(cancel={sw['R10_th_pi_7']['phase_cancel_ratio']:.4f}, w2={sw['R10_th_pi_7']['abs_tr_wedge2_L']:.1f}) | "
            f"R100_th_pi(cancel={sw['R100_th_pi']['phase_cancel_ratio']:.4f})"
        )

    print("\n--- 2. Cubic-Field Z[2*cos(2pi/7)] Lattice Quantization & Correlated KMS Rounding (`M29-S1/S2`) ---")
    cubic_res = cubic_cyclotomic_lattice_probes()
    print(
        f"  Z[eta] mod-7 ramified=(eta-2)^3: 1D_ideal7 free={cubic_res['p2_1d_ideal_7vtx']['edge_free']}, "
        f"6D_dim3(343)={cubic_res['m2_6d_companion_dim3_343']}, "
        f"9D_dim3(343) free={cubic_res['m3_9d_companion_dim3_343']['edge_free']} (edges={cubic_res['m3_9d_companion_dim3_343']['edges']})"
    )
    kms_res = multiround_correlated_kms_rounding(graphs)
    for nm, rinfo in kms_res.items():
        s_str = ", ".join(f"{k}:{v['mean_root']:.3f}(max={v['max_root']:.3f})" for k, v in rinfo.items())
        print(f"  KMS {nm:6s}: {s_str}")

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_highfugacity_contours_and_cubic_lattices.py",
        "elapsed_s": round(elapsed, 3),
        "high_fugacity_clusters": hf_res,
        "complex_mpo_and_wedge2": mpo_res,
        "cubic_cyclotomic_lattices": cubic_res,
        "multiround_correlated_kms": kms_res,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
