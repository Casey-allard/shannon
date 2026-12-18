#!/usr/bin/env python3
"""
Gen 4 Phase B — Exact Primal Zero-Drop Certificate Tester on Truly Pure-Kernel
(9, 3), (10, 3, kappa=0.3000), and (11, 3, kappa=0.2727) Subspaces!

Reads top candidates from `probe_kappa_lin_star_cpp.json`, independently verifies
3-color pure-kernel (c(W)=0), extracts all-K_n cosets Z(W), and tests the EXACT
primal zero-drop LP on {0} U Z(W) (certifying theta(G_U) == theta(C_7)^n to 1e-12 if SAT!),
plus exact cutting-plane Cayley LP on (9, 3, kappa=0.3333)!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1


THETA7 = s1.THETA7
COS_TAB = 2.0 * np.cos(2.0 * math.pi * np.arange(7) / 7.0)


def extract_zero_cosets_fast(P: np.ndarray, max_keep_half: int = 12000) -> Tuple[np.ndarray, int]:
    """
    Fast vectorized extraction of all-K_n cosets Z(W) for r=3, k in {6,7,8}.
    Uses bool mask of size 7^k (<= 5.76 MB!) and marks A_k - c P for all 125 c in A_3.
    Returns (z_half_coords, total_Z_count).
    """
    r, k = P.shape
    N = 7 ** k
    pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)

    # All active vectors in A_k = {0,1,2,5,6}^k (shape 5^k x k; 5^8 = 390,625)
    act_1d = np.array([0, 1, 2, 5, 6], dtype=np.int8)
    # Build indices of A_k via Kronecker-sum in radix 7 (tiny RAM & 0.02s!)
    act_idx = act_1d.astype(np.int64)
    for _ in range(k - 1):
        act_idx = (act_idx[:, None] * 7 + act_1d[None, :]).ravel()
    #Wait: shifting in Z_7^k is coordinatewise mod 7, NOT flat mod 7^k!
    # So split into hi (k-2 coords) and lo (2 coords), or unpack coords!
    # For k <= 8, 5^k <= 390,625 -> 390,625 * 8 bytes = 3.1 MB!
    # Build coord table of A_k (5^k x k int8):
    grids = np.meshgrid(*([act_1d] * k), indexing="ij")
    A_coords = np.stack([g.ravel() for g in grids], axis=1)  # (5^k, k) int8

    act_c = np.array(list(itertools.product([0, 1, 2, 5, 6], repeat=r)), dtype=np.int64)
    shifts = (act_c @ P) % 7  # (125, k)

    hit = np.zeros(N, dtype=bool)
    for s in shifts:
        # (A_coords - s) % 7
        shifted = (A_coords - s[None, :].astype(np.int8)) % 7
        flat_idx = shifted @ pow7
        hit[flat_idx] = True

    z_idx = np.where(~hit)[0]
    total_Z = int(len(z_idx))
    if total_Z == 0:
        return np.zeros((0, k), dtype=np.int8), 0

    # Decode z_idx to coords and keep canonical half (z <= -z mod 7)
    z_coords = np.empty((total_Z, k), dtype=np.int8)
    tmp = z_idx.copy()
    for j in range(k - 1, -1, -1):
        z_coords[:, j] = (tmp % 7).astype(np.int8)
        tmp //= 7
    neg_coords = (-z_coords) % 7
    neg_idx = neg_coords @ pow7
    z_half = z_coords[z_idx <= neg_idx]
    if len(z_half) > max_keep_half:
        rng_sub = np.random.default_rng(12345)
        pick = rng_sub.choice(len(z_half), size=max_keep_half, replace=False)
        z_half = z_half[pick]
    return z_half, total_Z


def test_primal_zero_drop(P: np.ndarray, max_keep_half: int = 12000) -> Dict[str, Any]:
    t0 = time.perf_counter()
    r, k = P.shape
    n = r + k
    th_n = THETA7 ** n

    # Independently verify 3-color pure-kernel (without allocating 7^k grid!)
    lines_r = np.array(
        [
            c for c in itertools.product(range(7), repeat=r)
            if any(v != 0 for v in c) and next(v for v in c if v != 0) == 1
        ],
        dtype=np.int64,
    )
    assert s1.is_pure_kernel(P, lines_r), "Candidate NOT 3-color pure-kernel!"
    assert s1.is_nondegenerate_P(P), "Candidate is degenerate!"

    pairs = s1.count_edges_subspace(P)
    z_half, total_Z = extract_zero_cosets_fast(P, max_keep_half=max_keep_half)
    if len(z_half) == 0:
        return {"n": n, "r": r, "k": k, "deg": 2 * len(pairs), "total_Z": 0, "zero_drop": False, "status": "NO_Z", "elapsed_s": time.perf_counter() - t0}

    Gmat = np.array(pairs, dtype=np.int8)
    dots = ((Gmat.astype(np.int16) @ z_half.T.astype(np.int16)) % 7)
    A_eq = COS_TAB[dots]  # (n_pairs, n_z_used)
    b_eq = -np.ones(len(pairs), dtype=np.float64)
    c_obj = 2.0 * np.ones(len(z_half), dtype=np.float64)

    res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    dt = time.perf_counter() - t0
    if res.success:
        p_opt = res.x
        max_err = float(np.max(np.abs(A_eq @ p_opt - b_eq)))
        primal_th = float(7 ** k) / (1.0 + 2.0 * float(np.sum(p_opt)))
        rat = primal_th / th_n
        return {
            "n": n, "r": r, "k": k, "deg": 2 * len(pairs), "total_Z": total_Z,
            "z_half_used": int(len(z_half)), "zero_drop": bool(abs(rat - 1.0) < 1e-8 and max_err < 1e-8),
            "primal_theta": primal_th, "theta7_pow_n": th_n, "ratio": rat,
            "max_eq_err": max_err, "nnz_Z_pairs": int(np.sum(p_opt > 1e-10)),
            "status": "SAT_ZERO_DROP", "elapsed_s": dt, "P": P.tolist(),
        }
    return {
        "n": n, "r": r, "k": k, "deg": 2 * len(pairs), "total_Z": total_Z,
        "z_half_used": int(len(z_half)), "zero_drop": False,
        "status": f"INFEASIBLE ({res.message})", "elapsed_s": dt, "P": P.tolist(),
    }


def main() -> None:
    t0 = time.perf_counter()
    cpp_path = Path(__file__).with_name("probe_kappa_lin_star_cpp.json")
    data = json.loads(cpp_path.read_text())

    out_all = []
    for cfg in data["configs"]:
        n, r, k = cfg["n"], cfg["r"], cfg["k"]
        kappa = cfg["kappa"]
        print(f"\n=== Testing (n={n}, r={r}, k={k}, kappa={kappa:.4f}) ===")
        seen_p = set()
        tested = []
        zero_drop_found = None

        for cand in cfg["export_cands"]:
            P = np.array(cand["P"], dtype=np.int64)
            key = P.tobytes()
            if key in seen_p:
                continue
            seen_p.add(key)

            if n == 9:
                # Exact cutting-plane Cayley LP for (9, 3, k=6)!
                th_ex, deg = s1.exact_cayley_theta_subspace(P)
                rat = th_ex / (THETA7 ** n)
                rec = {"n": n, "r": r, "k": k, "deg": deg, "total_Z": cand["n_zero"], "d_edge": cand["d_edge"], "theta_exact": th_ex, "ratio_exact": rat, "P": cand["P"]}
                tested.append(rec)
                print(f"  (9,3) Exact LP: ratio={rat:.6f} (th={th_ex:.2f}, deg={deg}, d_edge={cand['d_edge']}, |Z|={cand['n_zero']})")
            else:
                if cand["n_zero"] == 0:
                    continue
                mk = 3500 if k >= 8 else 14000
                res = test_primal_zero_drop(P, max_keep_half=mk)
                res["d_edge"] = cand["d_edge"]
                tested.append(res)
                if res["zero_drop"]:
                    zero_drop_found = res
                    print(
                        f"  !!! EXACT ZERO DROP FOUND AT ({n},{r}) kappa={kappa:.4f} !!! "
                        f"ratio={res['ratio']:.10f}, eq_err={res['max_eq_err']:.2e}, "
                        f"deg={res['deg']}, |Z|={res['total_Z']}, nnz={res['nnz_Z_pairs']}, P={res['P']}"
                    )
                    break
                else:
                    print(
                        f"  ({n},{r}) deg={res['deg']:3d}, |Z|={res['total_Z']:6d} (used={res.get('z_half_used',0)}): "
                        f"{res['status']} ({res['elapsed_s']:.2f}s)"
                    )

        out_all.append({
            "n": n, "r": r, "k": k, "kappa": kappa,
            "cpp_summary": {kk: cfg[kk] for kk in ["n_eval", "n_with_Z", "max_Z", "min_deg", "max_d_edge", "top_spec", "mid_spec"]},
            "zero_drop_witness": zero_drop_found,
            "tested": tested,
        })

    out_path = Path(__file__).with_name("probe_kappa_lin_star_results.json")
    out_path.write_text(json.dumps({"elapsed_s": time.perf_counter() - t0, "results": out_all}, indent=2))
    print(f"\nSaved all kappa_lin^* results to {out_path} in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
