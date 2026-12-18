#!/usr/bin/env python3
"""
probe_quantum_umbrella_and_subcubes.py — Cycle 15 Targets B & D Probe (`@lab-coder`)

Part (a): Exact umbrella separable projectors Pi_I = sum_{x in I} |u_x><u_x|
  on C5_sq (d=3, dim=9), C5^4_lin25 (d=3, dim=81), C7_sq (d=5, dim=25),
  C7_cube (d=5, dim=125), C7_p4 (d=5, dim=625 — never forming 5^5 x 5^5!):
  - Bipartite partial traces rho_A = Tr_B(Pi_I)/|I|, S(rho_A), S_2(rho_A), rank(rho_A)
  - CCNR/Realignment norm of Pi_I/|I| (<=1) AND of complement (I - Pi_I)/(d^n - |I|) (>1 => entangled!)
  - Complement PPT check (for dim <= 125) and n-partite + bipartite UPB product-vector search
  - Also compares C7_sq with 3D minimal Lovasz umbrella (d=3, dim=9).

Part (b): Exact subcube-occupancy distributions {|I cap F|} across ALL codimensions k = 1..n-1
  on C5^4_lin25, C5^6_lin125, C7_sq, C7_cube, C7_p4, C7_p5, C7_p6_best(1109):
  mean, var, rel_var, min, max, empty_frac, Renyi-2 log excess, Shannon deficit,
  highlighting critical codimension k* = floor(n * ln(th7)/ln(7)).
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

import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE13_CODER = C7_NEW_MATH / "cycle13" / "coder"
D6_WITNESS_PATH = Path("/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json")
for _p in (C7_NEW_MATH, CYCLE13_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_pge1_and_wc3_spectrum import build_c5_linear_code  # noqa: E402


def minimal_3d_umbrella(m: int) -> np.ndarray:
    """Minimal 3D real Lovasz umbrella U in R^{m x 3} for odd cycle C_m."""
    c_pi = math.cos(math.pi / float(m))
    # u_x = (cos alpha, sin alpha cos(2pi x/m), sin alpha sin(2pi x/m)), cos^2 + sin^2 cos(2pi*(m-1)//2 / m) = 0
    # cos^2 alpha = c_pi / (1 + c_pi)
    ca2 = c_pi / (1.0 + c_pi)
    ca = math.sqrt(ca2)
    sa = math.sqrt(1.0 - ca2)
    U = np.zeros((m, 3), dtype=float)
    for x in range(m):
        ang = 2.0 * math.pi * float(x) / float(m)
        U[x, 0] = ca
        U[x, 1] = sa * math.cos(ang)
        U[x, 2] = sa * math.sin(ang)
    return U


def build_product_vectors(pts: np.ndarray, U: np.ndarray, coords: Sequence[int]) -> np.ndarray:
    """Return V of shape (d^{|coords|}, N) with columns tensor_{j in coords} u_{pts[i, j]}."""
    N = pts.shape[0]
    V = np.ones((1, N), dtype=float)
    d = U.shape[1]
    for c in coords:
        Uc = U[pts[:, c]].T  # (d, N)
        V = np.einsum("ai,bi->abi", V, Uc).reshape(V.shape[0] * d, N)
    return V


def ccnr_via_lowrank(A_mat: np.ndarray, B_mat: np.ndarray) -> float:
    """Exact trace norm ||A_mat @ B_mat.T||_1 in O(k^3) via QR of thin matrices."""
    _, Ra = np.linalg.qr(A_mat, mode="reduced")
    _, Rb = np.linalg.qr(B_mat, mode="reduced")
    svs = np.linalg.svd(Ra @ Rb.T, compute_uv=False)
    return float(np.sum(svs))


def min_npartite_upb_overlap(pts: np.ndarray, U: np.ndarray, n_restarts: int = 24, seed: int = 42) -> float:
    """
    Minimize f(a_1..a_n) = sum_{x in I} prod_{k=1}^n <u_{x_k}, a_k>^2 over unit vectors a_k in R^d.
    Positive minimum => genuine n-partite UPB (no product state in ker(Pi_I) = range(I - Pi_I)).
    """
    rng = np.random.default_rng(seed + pts.shape[0] + U.shape[1])
    N, n = pts.shape
    d = U.shape[1]

    def loss_and_grad(z: np.ndarray) -> Tuple[float, np.ndarray]:
        alphas = []
        norms = []
        Z_mat = z.reshape(n, d)
        for k in range(n):
            nrm = float(np.linalg.norm(Z_mat[k]))
            norms.append(nrm)
            alphas.append(Z_mat[k] / max(nrm, 1e-12))
        dots = np.zeros((N, n), dtype=float)
        for k in range(n):
            dots[:, k] = U[pts[:, k]] @ alphas[k]
        d2 = dots * dots
        prod_all = np.prod(d2, axis=1)
        val = float(np.sum(prod_all))

        grad_Z = np.zeros((n, d), dtype=float)
        for k in range(n):
            others = np.ones(N, dtype=float)
            for j in range(n):
                if j != k:
                    others *= d2[:, j]
            w_x = 2.0 * dots[:, k] * others  # (N,)
            g_alpha = U[pts[:, k]].T @ w_x  # (d,)
            # Project onto tangent space of unit sphere & divide by norm
            ak = alphas[k]
            g_tan = g_alpha - float(np.dot(g_alpha, ak)) * ak
            grad_Z[k] = g_tan / max(norms[k], 1e-12)
        return val, grad_Z.ravel()

    best = 1e9
    for _ in range(n_restarts):
        z0 = rng.normal(size=(n * d,))
        res = minimize(loss_and_grad, z0, jac=True, method="L-BFGS-B", options={"maxiter": 250})
        best = min(best, float(res.fun))
        if best < 1e-10:
            return max(0.0, best)
    return max(0.0, best)


def min_bipartite_upb_overlap(VA: np.ndarray, VB: np.ndarray, n_restarts: int = 16, seed: int = 77) -> float:
    """
    Minimize ||Pi_I (|a_A> ox |a_B>)||^2 = sum_x <a_A, u_{xA}>^2 <a_B, u_{xB}>^2
    via alternating spectral minimization: fixing a_B, min_{a_A} = lmin(sum_x <a_B, u_{xB}>^2 |u_{xA}><u_{xA}|).
    """
    rng = np.random.default_rng(seed + VA.shape[0] + VB.shape[0])
    dA, N = VA.shape
    dB, _ = VB.shape
    best = 1e9
    for _ in range(n_restarts):
        b = rng.normal(size=dB)
        b /= np.linalg.norm(b)
        for _it in range(30):
            wb = (b @ VB) ** 2  # (N,)
            MA = (VA * wb[None, :]) @ VA.T
            evA, vecA = np.linalg.eigh(MA)
            a = vecA[:, 0]
            wa = (a @ VA) ** 2
            MB = (VB * wa[None, :]) @ VB.T
            evB, vecB = np.linalg.eigh(MB)
            b = vecB[:, 0]
            val = float(evB[0])
        best = min(best, val)
        if best < 1e-10:
            return max(0.0, best)
    return max(0.0, best)


def analyze_quantum_umbrella(
    name: str,
    pts_seq: Sequence[Sequence[int]],
    m: int,
    use_3d_umbrella: bool = False,
) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    if use_3d_umbrella:
        U = minimal_3d_umbrella(m)
    else:
        lsd = bk.build_lovasz_spectral_data("C5" if m == 5 else "C7")
        U = lsd.U
    d = U.shape[1]
    dim_tot = d ** n
    assert dim_tot <= 625, "Guard against dense 5^5!"

    # Verify pairwise orthogonality of {|u_x>} across I
    G_full = np.ones((N, N), dtype=float)
    UU = U @ U.T
    for k in range(n):
        col = pts[:, k]
        G_full *= UU[np.ix_(col, col)]
    assert float(np.max(np.abs(G_full - np.eye(N)))) < 1e-10

    # Bipartite cuts: cut1 = (0 | 1..n-1), cut_half = (0..n//2-1 | n//2..n-1)
    cutA = list(range(n // 2))
    cutB = list(range(n // 2, n))
    VA = build_product_vectors(pts, U, cutA)  # (d_A, N)
    VB = build_product_vectors(pts, U, cutB)  # (d_B, N)
    dA, dB = VA.shape[0], VB.shape[0]

    # Reduced density rho_A = Tr_B(Pi_I) / N = VA diag(||v_{xB}||^2) VA^T / N = (VA @ VA^T) / N!
    # Wait: because ||v_{xB}||^2 == 1 for ALL x, Tr_B(|u_x><u_x|) == |v_{xA}><v_{xA}| EXACTLY!
    rhoA = (VA @ VA.T) / float(N)
    evA = np.linalg.eigvalsh(rhoA)
    evA_pos = evA[evA > 1e-13]
    S_vN_nats = float(-np.sum(evA_pos * np.log(evA_pos)))
    S_2_nats = float(-math.log(float(np.sum(evA * evA))))

    # Cut 1 | (n-1)
    V1 = build_product_vectors(pts, U, [0])
    rho1 = (V1 @ V1.T) / float(N)
    ev1 = np.linalg.eigvalsh(rho1)
    ev1_pos = ev1[ev1 > 1e-13]
    S1_vN = float(-np.sum(ev1_pos * np.log(ev1_pos)))
    S1_2 = float(-math.log(float(np.sum(ev1 * ev1))))

    # CCNR / Realignment on cut_half:
    # A_mat[i, x] = vec(|v_{xA}><v_{xA}|) of shape (dA^2, N), B_mat[j, x] = vec(|v_{xB}><v_{xB}|) of shape (dB^2, N)
    A_mat = np.einsum("ai,bi->abi", VA, VA).reshape(dA * dA, N)
    B_mat = np.einsum("ai,bi->abi", VB, VB).reshape(dB * dB, N)
    ccnr_Pi_norm = ccnr_via_lowrank(A_mat, B_mat) / float(N)
    assert ccnr_Pi_norm <= 1.0 + 1e-10

    # Complement (I - Pi_I) / (d^n - N)
    dim_comp = dim_tot - N
    vecIA = np.eye(dA, dtype=float).reshape(dA * dA, 1)
    vecIB = np.eye(dB, dtype=float).reshape(dB * dB, 1)
    A_comp = np.hstack([vecIA, A_mat])
    B_comp = np.hstack([vecIB, -B_mat])
    ccnr_comp_norm = ccnr_via_lowrank(A_comp, B_comp) / float(dim_comp)

    # Partial transpose min_eig of complement when dim_tot <= 125
    ppt_comp_lmin = None
    if dim_tot <= 125:
        # Build V_tot of shape (dA*dB, N), Pi = V_tot @ V_tot.T
        V_tot = np.einsum("ai,bi->abi", VA, VB).reshape(dA * dB, N)
        Comp = np.eye(dA * dB, dtype=float) - V_tot @ V_tot.T
        Comp_T = Comp.reshape(dA, dB, dA, dB).transpose(0, 3, 2, 1).reshape(dA * dB, dA * dB)
        ppt_comp_lmin = round(float(np.linalg.eigvalsh(Comp_T)[0]) / float(dim_comp), 6)

    upb_npart = min_npartite_upb_overlap(pts, U)
    upb_bip = min_bipartite_upb_overlap(VA, VB)

    return {
        "name": name,
        "m": m,
        "n": n,
        "d": d,
        "dim_tot": dim_tot,
        "N": N,
        "dA_half": dA,
        "rank_rhoA_half": int(len(evA_pos)),
        "rhoA_half_max": round(float(evA[-1]), 6),
        "S_vN_half": round(S_vN_nats, 6),
        "S_2_half": round(S_2_nats, 6),
        "ln_dA_half": round(math.log(float(dA)), 6),
        "S_vN_1": round(S1_vN, 6),
        "S_2_1": round(S1_2, 6),
        "ccnr_Pi": round(ccnr_Pi_norm, 6),
        "ccnr_comp": round(ccnr_comp_norm, 6),
        "ppt_comp_lmin": ppt_comp_lmin,
        "upb_npartite_min": round(upb_npart, 8),
        "upb_bipartite_min": round(upb_bip, 8),
    }


def analyze_subcubes_all_k(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    k_crit = int(math.floor(float(n) * math.log(th) / math.log(float(m))))

    by_k: Dict[str, Any] = {}
    for k in range(1, n):
        n_cubes_per_set = m ** k
        pows = np.array([m ** (k - 1 - j) for j in range(k)], dtype=np.int64)
        all_counts: List[np.ndarray] = []
        for cols in itertools.combinations(range(n), k):
            codes = pts[:, cols] @ pows
            cnt = np.bincount(codes, minlength=n_cubes_per_set)
            all_counts.append(cnt)
        arr = np.concatenate(all_counts).astype(float)
        mu = float(np.mean(arr))
        var = float(np.var(arr))
        rel_var = var / (mu * mu)
        renyi2_ex = math.log(float(np.mean(arr * arr)) / (mu * mu))
        # Normalized Shannon deficit ln(total_cubes) - H(arr / sum(arr))
        probs = arr / float(np.sum(arr))
        nz = probs[probs > 0]
        H_sh = float(-np.sum(nz * np.log(nz)))
        sh_def = math.log(float(len(arr))) - H_sh

        by_k[f"k={k}"] = {
            "n_subcubes": int(len(arr)),
            "mean": round(mu, 5),
            "var": round(var, 5),
            "rel_var": round(rel_var, 6),
            "min": int(np.min(arr)),
            "max": int(np.max(arr)),
            "empty_frac": round(float(np.mean(arr == 0.0)), 6),
            "renyi2_excess": round(renyi2_ex, 6),
            "shannon_deficit": round(sh_def, 6),
        }

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "k_crit": k_crit,
        "by_k": by_k,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_quantum_umbrella_and_subcubes.py — Cycle 15 Targets B & D")
    print("=" * 108)

    c5_sq = bk.get_witness("C5_sq", False)
    c5_4_lin25 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6_lin125 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    c7_sq = bk.get_witness("C7_sq", False)
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)
    with open(D6_WITNESS_PATH, "r", encoding="utf-8") as f:
        d6_1109 = sorted({tuple(int(c) for c in w) for w in json.load(f)["words"]})

    # Part (a): Quantum Umbrella Projectors & UPB checks
    print("\n--- Part (a): Separable Umbrella Projectors Pi_I, Partial Traces, CCNR, & UPB ---")
    q_specs = [
        ("C5_sq(5,d=3)", c5_sq, 5, False),
        ("C5^4_lin25(25,d=3)", c5_4_lin25, 5, False),
        ("C7_sq(10,d=5)", c7_sq, 7, False),
        ("C7_cube(33,d=5)", c7_cube, 7, False),
        ("C7_p4(108,d=5)", c7_p4, 7, False),
    ]
    q_rows: List[Dict[str, Any]] = []
    for nm, pts, m, u3 in q_specs:
        r = analyze_quantum_umbrella(nm, pts, m, use_3d_umbrella=u3)
        q_rows.append(r)
        print(
            f"  {nm:20s} | dim={r['dim_tot']:3d} N={r['N']:3d} | rhoA(rk={r['rank_rhoA_half']:2d}/{r['dA_half']:2d}) "
            f"S_vN={r['S_vN_half']:.4f} S2={r['S_2_half']:.4f}(ln dA={r['ln_dA_half']:.4f}) | "
            f"CCNR(Pi)={r['ccnr_Pi']:.4f} CCNR(I-Pi)={r['ccnr_comp']:.4f} ppt_min={r['ppt_comp_lmin']} | "
            f"UPB(n)={r['upb_npartite_min']:.6f} UPB(2)={r['upb_bipartite_min']:.6f}"
        )

    # Part (b): Subcube Occupancy Distributions across ALL k = 1..n-1
    print("\n--- Part (b): Exact Subcube-Occupancy {|I cap F|} Across k = 1..n-1 ---")
    sub_specs = [
        ("C5^4_lin25(25)", c5_4_lin25, 5),
        ("C5^6_lin125(125)", c5_6_lin125, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
        ("C7_p6_best(1109)", d6_1109, 7),
    ]
    sub_rows: List[Dict[str, Any]] = []
    for nm, pts, m in sub_specs:
        r = analyze_subcubes_all_k(nm, pts, m)
        sub_rows.append(r)
        kc = r["k_crit"]
        print(f"  {nm:19s} (k*={kc}):")
        for kk, kv in r["by_k"].items():
            mark = " <-- k*" if kk == f"k={kc}" else ""
            print(
                f"    {kk}: mu={kv['mean']:7.3f} var={kv['var']:7.4f} relV={kv['rel_var']:.5f} "
                f"[{kv['min']:3d},{kv['max']:3d}] empty={kv['empty_frac']:.4f} "
                f"R2_ex={kv['renyi2_excess']:.5f} Sh_def={kv['shannon_deficit']:.5f}{mark}"
            )

    out_path = C7_NEW_MATH / "cycle15" / "coder" / "probe_quantum_umbrella_and_subcubes_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part_a_quantum_umbrella": q_rows,
                "part_b_subcubes": sub_rows,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
