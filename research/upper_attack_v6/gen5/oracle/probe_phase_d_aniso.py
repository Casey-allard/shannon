#!/usr/bin/env python3
"""
Gen 5 Phase D — Probe G5-D1 (`@theorist-spectrum`):
  Coordinate-anisotropic linear (n vars) AND pairwise-anisotropic quadratic (n + pairs)
  zero-diagonal Lovasz duals on:
    - Mandatory Sanity Gate: U_{8,2} exact zero-drop witness (MUST stay == 1.000000!)
    - pk(10,3) d>=5 |Z|>0 (20 cases — vs isotropic Q_U 8/20, Q_U^(3) 10/20)
    - pk(11,3) d>=5 |Z|>0 (10 cases — vs isotropic Q_U 0/12!)
  Memory-safe for k=8 (5.76M cosets) under prlimit --as=2GB:
    - Enumerates {0,1,6}^k directly (3^8 = 6,561 rows, 0.4 MB vs 369 MB!)
    - Uses scipy.fft.fftn float32 (complex64) for k>=8, no CVXPY/OR-Tools loaded.
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import scipy.fft as sfft
from scipy.optimize import linprog

PI = math.pi
THETA7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
C1 = 1.0 / (2.0 * math.cos(PI / 7.0))


def is_3color_pk(P: np.ndarray, enforce_d5: bool = True) -> bool:
    r, k = P.shape
    W = np.hstack([np.eye(r, dtype=np.int64), P])
    # Projective lines in F_7^r: first nonzero entry == 1
    for i in range(r):
        # coeffs with leading 1 at i
        rest = itertools.product(range(7), repeat=r - 1 - i)
        for tail in rest:
            c = np.zeros(r, dtype=np.int64)
            c[i] = 1
            for t_idx, val in enumerate(tail):
                c[i + 1 + t_idx] = val
            v = (c @ W) % 7
            if enforce_d5 and int(np.count_nonzero(v)) < 5:
                return False
            # Must contain ALL THREE Lee classes {1,6}, {2,5}, {3,4}!
            has1 = np.any((v == 1) | (v == 6))
            has2 = np.any((v == 2) | (v == 5))
            has3 = np.any((v == 3) | (v == 4))
            if not (has1 and has2 and has3):
                return False
    return True


def sample_3color_pk(r: int, k: int, n_want: int, rng: np.random.Generator, enforce_d5: bool = True) -> List[np.ndarray]:
    out = []
    for _ in range(30000):
        P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
        if is_3color_pk(P, enforce_d5=enforce_d5):
            out.append(P)
            if len(out) >= n_want:
                break
    return out


def eval_anisotropic_qu(P: np.ndarray, do_pairwise: bool = True, max_pairs_k8: int = 18) -> Dict[str, Any]:
    r, k = P.shape
    n = r + k
    N = 7 ** k
    th_n = THETA7 ** n

    # Fast, tiny-RAM edge enumeration: {0, 1, 6}^k has only 3^k rows (6,561 at k=8)!
    G_edge = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)
    Y_edge = (-G_edge @ P.T) % 7
    ok = np.all((Y_edge <= 1) | (Y_edge == 6), axis=1)
    G_ok = G_edge[ok]
    Y_ok = Y_edge[ok]
    U_full = np.hstack([Y_ok, G_ok])  # (m_e, n) in {0, 1, 6}
    nz_mat = (U_full != 0)
    wt = np.sum(nz_mat, axis=1)
    w_base = C1 ** wt  # M_0[0] == 1.0 exactly!

    idx_flat = np.zeros(len(G_ok), dtype=np.int64)
    for col in range(k):
        idx_flat = idx_flat * 7 + G_ok[:, col]

    use_f32 = (k >= 8)

    def fft_from_weights(w_vec: np.ndarray) -> np.ndarray:
        if use_f32:
            arr = np.zeros(N, dtype=np.float32)
            np.add.at(arr, idx_flat, w_vec.astype(np.float32))
            out = sfft.fftn(arr.reshape((7,) * k), overwrite_x=True).real.ravel().astype(np.float32)
            del arr
            return out
        arr = np.zeros(N, dtype=np.float64)
        np.add.at(arr, idx_flat, w_vec)
        out = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
        del arr
        return out

    ev0 = fft_from_weights(w_base)
    l0_c1 = float(ev0[0])
    assert abs((float(N) / l0_c1) / th_n - 1.0) < 1e-4, f"Not pure kernel: {(N/l0_c1)/th_n}"
    nz_zeros = int(np.sum(ev0[1:] < 1e-5))

    # Coordinate weight-1 pole profile: lambda(3 e_j + W) = sum_{u in U_ok} w_base(u) cos(2pi * 3 * u_j / 7)
    cos3 = np.where(nz_mat, math.cos(2.0 * PI * 3.0 / 7.0), 1.0)
    tau1_vec = np.array([float(np.sum(w_base * cos3[:, j])) for j in range(n)], dtype=np.float64)

    # Zero-diagonal edge-supported basis: A_j[u] = 1[u_j != 0] * c_1^{wt(u)} (A_j[0] == 0!)
    cols = [fft_from_weights(w_base * nz_mat[:, j].astype(np.float64)) for j in range(n)]

    def solve_cp_lp(col_list: List[np.ndarray], box: float = 0.5) -> float:
        m = len(col_list)
        c_obj = np.array([-float(col[0]) for col in col_list], dtype=np.float64)
        # Memory-safe seeding: avoid 44MB argpartition on k=8!
        if use_f32:
            active = set((np.where(ev0[1:] < 0.05)[0] + 1).tolist())
            if len(active) > 800:
                act_arr = np.array(sorted(active), dtype=np.int64)
                ord_sub = np.argsort(ev0[act_arr])[:800]
                active = set(act_arr[ord_sub].tolist())
            if len(active) < 300:
                active.update((np.where(ev0[1:] < 0.3)[0][:400] + 1).tolist())
        else:
            k_seed = min(N - 1, max(350, nz_zeros + 250))
            part_idx = np.argpartition(ev0[1:], k_seed)[:k_seed] + 1
            active = set(part_idx.tolist())
        for col in col_list[:min(m, 15)]:
            active.add(int(np.argmin(col[1:]) + 1))
            active.add(int(np.argmax(col[1:]) + 1))

        a = np.zeros(m, dtype=np.float64)
        for _ in range(18):
            idx_a = np.array(sorted(active), dtype=np.int64)
            A_ub = np.column_stack([-col[idx_a].astype(np.float64) for col in col_list])
            b_ub = ev0[idx_a].astype(np.float64)
            res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-box, box), method="highs")
            if not res.success:
                return 1.0
            a = res.x
            ev_cur = ev0.copy()
            for ci, ai in enumerate(a):
                if abs(ai) > 1e-13:
                    ev_cur += np.float32(ai) * col_list[ci] if use_f32 else ai * col_list[ci]
            min_v = float(np.min(ev_cur[1:]))
            if min_v >= -1e-5:
                del ev_cur
                break
            viol = np.where(ev_cur[1:] < -1e-6)[0] + 1
            if len(viol) > 250:
                sub = np.argpartition(ev_cur[viol], 250)[:250]
                viol = viol[sub]
            del ev_cur
            before = len(active)
            active.update(viol.tolist())
            if len(active) == before:
                break

        ev_fin = ev0.copy()
        for ci, ai in enumerate(a):
            if abs(ai) > 1e-13:
                ev_fin += np.float32(ai) * col_list[ci] if use_f32 else ai * col_list[ci]
        min_v = float(np.min(ev_fin[1:]))
        if use_f32:
            min_v -= 2e-4  # conservative float32 margin for certified PSD bound
        l0_cert = (float(ev_fin[0]) - min_v) / (1.0 - min_v) if min_v < 0.0 else float(ev_fin[0])
        assert l0_cert > 0.0
        del ev_fin
        return min(1.0, (float(N) / l0_cert) / th_n)

    rat_lin = solve_cp_lp(cols, box=0.5)

    rat_quad = rat_lin
    if do_pairwise:
        if use_f32:
            # Pick pairs prioritizing coordinates with positive tau1_j (where perturbations are freer!)
            pair_list = sorted(
                [(j, l) for j in range(n) for l in range(j + 1, n)],
                key=lambda jl: -(tau1_vec[jl[0]] + tau1_vec[jl[1]])
            )[:max_pairs_k8]
        else:
            pair_list = [(j, l) for j in range(n) for l in range(j + 1, n)]
        for (j, l) in pair_list:
            cols.append(fft_from_weights(w_base * (nz_mat[:, j] & nz_mat[:, l]).astype(np.float64)))
        rat_quad = solve_cp_lp(cols, box=0.5)

    del cols, ev0
    gc.collect()
    return {
        "n": n, "r": r, "k": k, "nz_zeros": nz_zeros,
        "tau1_min": float(np.min(tau1_vec)),
        "tau1_med": float(np.median(tau1_vec)),
        "tau1_max": float(np.max(tau1_vec)),
        "n_tau1_pos": int(np.sum(tau1_vec > 1e-6)),
        "rat_aniso_lin": rat_lin,
        "rat_aniso_quad": rat_quad,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Probe G5-D1: Anisotropic Q_U(beta_vec, eta_mat) + Mandatory U_{8,2} Sanity Gate ===")

    # 0. Mandatory Sanity Gate: U_{8,2} exact zero-drop witness (kappa = 0.25) MUST stay == 1.000000!
    P_u82 = np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64)
    r_u82 = eval_anisotropic_qu(P_u82, do_pairwise=True)
    print(
        f"  [SANITY GATE U_{{8,2}}] nz_zeros={r_u82['nz_zeros']}, #(tau1>0)={r_u82['n_tau1_pos']}/8 | "
        f"aniso_lin={r_u82['rat_aniso_lin']:.6f}, aniso_quad={r_u82['rat_aniso_quad']:.6f} (MUST BE 1.000000!)"
    )
    assert abs(r_u82["rat_aniso_lin"] - 1.0) < 1e-5 and abs(r_u82["rat_aniso_quad"] - 1.0) < 1e-5, (
        f"SANITY GATE FAILED ON U_{{8,2}}: {r_u82}"
    )

    rng = np.random.default_rng(5151)
    fams = []
    for label, n, r, target_zpos, n_cand in [
        ("pk(10,3) d>=5 |Z|>0", 10, 3, 20, 55),
        ("pk(11,3) d>=5 |Z|>0", 11, 3, 6, 8),
    ]:
        tc = time.perf_counter()
        Ps = sample_3color_pk(r, n - r, n_cand, rng, enforce_d5=True)
        recs = []
        for P in Ps:
            rec = eval_anisotropic_qu(P, do_pairwise=True, max_pairs_k8=10)
            if rec["nz_zeros"] > 0:
                recs.append(rec)
                if len(recs) >= target_zpos:
                    break
        n_ev = len(recs)
        brk_lin = sum(1 for x in recs if x["rat_aniso_lin"] < 1.0 - 1e-4)
        brk_quad = sum(1 for x in recs if x["rat_aniso_quad"] < 1.0 - 1e-4)
        summary = {
            "label": label, "n": n, "r": r, "n_Zpos": n_ev,
            "broken_aniso_lin": brk_lin,
            "broken_aniso_quad": brk_quad,
            "lin_min_med_max": [float(np.min([x["rat_aniso_lin"] for x in recs])),
                                float(np.median([x["rat_aniso_lin"] for x in recs])),
                                float(np.max([x["rat_aniso_lin"] for x in recs]))] if n_ev else [],
            "quad_min_med_max": [float(np.min([x["rat_aniso_quad"] for x in recs])),
                                 float(np.median([x["rat_aniso_quad"] for x in recs])),
                                 float(np.max([x["rat_aniso_quad"] for x in recs]))] if n_ev else [],
            "tau1_max_med": float(np.median([x["tau1_max"] for x in recs])) if n_ev else 0.0,
            "n_tau1_pos_min_med_max": [int(np.min([x["n_tau1_pos"] for x in recs])),
                                       float(np.median([x["n_tau1_pos"] for x in recs])),
                                       int(np.max([x["n_tau1_pos"] for x in recs]))] if n_ev else [],
            "nz_zeros_min_med_max": [int(np.min([x["nz_zeros"] for x in recs])),
                                     float(np.median([x["nz_zeros"] for x in recs])),
                                     int(np.max([x["nz_zeros"] for x in recs]))] if n_ev else [],
            "elapsed_s": time.perf_counter() - tc,
        }
        fams.append(summary)
        print(
            f"  {label:20s} (n_Z>0={n_ev:2d}): broken lin={brk_lin:2d}/{n_ev}, quad={brk_quad:2d}/{n_ev} | "
            f"lin_med={summary['lin_min_med_max'][1]:.5f} (min={summary['lin_min_med_max'][0]:.5f}) | "
            f"quad_med={summary['quad_min_med_max'][1]:.5f} (min={summary['quad_min_med_max'][0]:.5f}) | "
            f"#(tau1_j>0)={summary['n_tau1_pos_min_med_max']}, |Z|={summary['nz_zeros_min_med_max']} ({summary['elapsed_s']:.2f}s)"
        )

    out = {"elapsed_s": time.perf_counter() - t0, "sanity_U82": r_u82, "families": fams}
    out_path = Path(__file__).with_name("probe_phase_d_aniso_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved G5-D1 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
