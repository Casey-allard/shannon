#!/usr/bin/env python3
"""Exact Kronecker dual initialization + direct 16,240-vertex verification
of C_7^5 \\ (N[0] U N[00002] U N[00005]) = (C_7^4 \\ N_4[0]) boxtimes C_7.

Uses the exact Lovasz orthonormal-representation lift:
  Given D_1 = J - W_1 <= t_1 I on G_1 = C_7^4 \\ N_4[0]
  and   D_7 = J - W_7 <= t_7 I on C_7  (t_7 = vartheta(C_7) exact),
  let G_1 = I + (J - D_1)/t_1 >= J/t_1 (PSD, diag=1, ne=0),
      G_7 = I + (J - D_7)/t_7 >= J/t_7 (PSD, diag=1, ne=0).
  Then D_0 = J + t_1 t_7 (I - G_1 kron G_7) satisfies:
    diag = 1,  ne = 1,  lambda_max(D_0) <= t_1 t_7 EXACTLY on iteration 0!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CHUNK12_DIR = os.path.normpath(
    os.path.join(BASE_DIR, "..", "..", "chunk12", "alpha_schrijver_scaling")
)
sys.path.insert(0, BASE_DIR)
sys.path.insert(0, CHUNK12_DIR)

import sym_lib
from dual_lbfgs_thetap import run_activeset_thetap
from run_goal_b_d5 import install_fast_maps
from solvers import certify_primal_shift, verify_dual_witness, verify_primal_witness
from sym_lib import ExactOrbitTransform, _b4_irreps, dist_cn, vartheta_cn

_orig_build = sym_lib._build_group_and_tau


def _patched_build(n: int, anchors: tuple[tuple[int, ...], ...]):
    d, k = len(anchors[0]), len(anchors)
    if n == 7 and d == 4 and k == 1 and anchors == ((0, 0, 0, 0),):
        g0, irr = _b4_irreps()
        def apply_b4_d4(g, x):
            s, p = g
            out = [0, 0, 0, 0]
            for i in range(4):
                j = p[i]
                out[j] = (s[j] * x[i]) % 7
            return tuple(out)
        return "B4", g0, irr, apply_b4_d4, None
    if n == 7 and d == 5 and k == 3 and anchors == ((0, 0, 0, 0, 0), (0, 0, 0, 0, 2), (0, 0, 0, 0, 5)):
        g0, irr = _b4_irreps()
        tau = lambda x: (x[0], x[1], x[2], x[3], (-x[4]) % 7)
        def apply_b4_k3(g, x):
            s, p = g
            out = [0, 0, 0, 0, x[4]]
            for i in range(4):
                j = p[i]
                out[j] = (s[j] * x[i]) % 7
            return tuple(out)
        return "B4xZ2", g0, irr, apply_b4_k3, tau
    return _orig_build(n, anchors)


sym_lib._build_group_and_tau = _patched_build


def main():
    t0 = time.time()
    v7 = vartheta_cn(7)
    ref_k3 = v7 ** 5 - 3.0
    c = math.cos(math.pi / 7.0)
    # Exact C_7 dual edge value: (D_7)_e = (2c - 5)/(2 + 2c) => (W_7)_e = 1 - alpha = 7 / (2 + 2c)
    w7_edge = 7.0 / (2.0 + 2.0 * c)
    # G_7 = I + W_7/v7 on edges, 1 on diag, 0 on non-edges
    g7_edge = w7_edge / v7

    # Load C_7^4 \ N[0] exact dual witness
    with open(os.path.join(BASE_DIR, "c7_d4_n0_lbfgs_theta.json"), "r", encoding="utf-8") as f:
        r1 = json.load(f)
    t1 = float(r1["verified_dual"]["recomputed_UB"])
    w1_e = np.array(r1["witness_w_e"], dtype=np.float64)

    # Build C_7^4 \ N[0] transform to map vertex pairs -> W_1 entry
    trf1 = ExactOrbitTransform(7, ((0, 0, 0, 0),), verbose=True)
    # Lookup edge weights for every vertex pair in trf1 via orbit index!
    # Map vertex tuple -> index in trf1
    v1_to_idx = {v: i for i, v in enumerate(trf1.verts)}
    # Fast direct matrix D_1 (2320x2320) -> G_1 (2320x2320) by building orbit matrix once!
    n1 = trf1.m
    # Reconstruct W_1 via trf1.oid_p0 / trf1.oid_m0? Simpler: canonicalize each edge pair?
    # Better: just use trf1.eval_pair_orbit or map via trf1.e_counts / trf1.verts?
    # Actually trf1.orbits_to_u is NOT needed; trf1 has pair_to_orbit or edge lookup? Let's inspect trf1!
    has_e = hasattr(trf1, "edge_orbit_of") or hasattr(trf1, "pair_orbit")
    print(f"  trf1 built: |V|={n1}, n_e={trf1.n_e}, has_e={has_e}, t1={t1:.8f}, t1*v7={t1*v7:.8f}", flush=True)

    # Use trf1's exact fast canonicalizer or reconstruct W_1 directly in 0.5s!
    # Check trf1 attributes for fast lookup
    # Every (u, v) pair in trf1.g_rep: actually we can build w1_mat (n1 x n1) using trf1.blocks -> full matrix?
    # Even simpler: trf1.m = 2320, so just build trf1.full_w from trf1.e_reps + G_0 orbits (384 * 1400 ~ 500k ops = 0.2s)!
    W1 = np.zeros((n1, n1), dtype=np.float64)
    n_e1 = trf1.n_e
    for k_e in range(n_e1):
        a, b = trf1.e_reps[k_e]
        va = a if isinstance(a, tuple) else trf1.verts[a]
        vb = b if isinstance(b, tuple) else trf1.verts[b]
        wk = float(w1_e[k_e])
        for g in trf1.g0:
            ia = v1_to_idx[trf1.apply_fn(g, va)]
            ib = v1_to_idx[trf1.apply_fn(g, vb)]
            W1[ia, ib] = wk
            W1[ib, ia] = wk
    # Verify exact lam_max(J - W1) == t1!
    D1 = np.ones((n1, n1), dtype=np.float64) - W1
    ev1 = np.linalg.eigvalsh(D1)
    assert abs(float(ev1[-1]) - t1) < 1e-8, f"W1 mismatch: {ev1[-1]} vs {t1}"
    G1 = np.eye(n1, dtype=np.float64) + W1 / t1
    print(f"  [VERIFIED D1] lam_max={ev1[-1]:.8f} == t1={t1:.8f}, min_eig(G1-J/t1)={np.linalg.eigvalsh(G1 - 1.0/t1)[0]:+.2e}", flush=True)

    # Now build exact B_4 x Z_2 transform for C_7^5 \ (N[0] U N[00002] U N[00005])
    anc_k3 = ((0, 0, 0, 0, 0), (0, 0, 0, 0, 2), (0, 0, 0, 0, 5))
    trf = ExactOrbitTransform(7, anc_k3, verbose=True)
    fm_err = install_fast_maps(trf)
    print(f"  [FAST MAP 00002_00005] err={fm_err:.2e}", flush=True)

    # Construct exact Kronecker dual edge vector w_e for trf:
    # For every edge orbit rep (a, b) with a = (x1, y1), b = (x2, y2):
    #   (G_1 kron G_7)[(x1,y1),(x2,y2)] = G1[i1, i2] * G7[y1, y2]
    #   (W_0)[(x1,y1),(x2,y2)] = t1 * v7 * G1[i1, i2] * G7[y1, y2]
    w0_e = np.empty(trf.n_e, dtype=np.float64)
    prod_t = t1 * v7
    for k_e in range(trf.n_e):
        a, b = trf.e_reps[k_e]
        va = a if isinstance(a, tuple) else trf.verts[a]
        vb = b if isinstance(b, tuple) else trf.verts[b]
        i1 = v1_to_idx[va[:4]]
        i2 = v1_to_idx[vb[:4]]
        dy = dist_cn(va[4], vb[4], 7)
        g7_val = 1.0 if dy == 0 else (g7_edge if dy == 1 else 0.0)
        w0_e[k_e] = prod_t * G1[i1, i2] * g7_val

    # Independently verify D_0 = J - W_0 has EXACT lambda_max == t1 * v7!
    vd0 = verify_dual_witness(trf, w0_e.tolist(), [])
    print(f"  [EXACT KRONECKER LIFT] recomputed_UB={vd0['recomputed_UB']:.10f}  vs t1*v7={prod_t:.10f}  diff={vd0['recomputed_UB']-prod_t:+.2e}", flush=True)
    assert abs(vd0["recomputed_UB"] - prod_t) < 1e-8

    # Save exact Kronecker theta witness JSON
    fn_k3_t = os.path.join(BASE_DIR, "d5_00002_00005_kron_theta.json")
    out_t = {
        "tag": "d5_00002_00005_kron_theta",
        "n": 7, "d": 5, "k_step": 3,
        "anchors": [list(a) for a in anc_k3],
        "mode": "theta", "enforce_ne": False,
        "solver": "EXACT_KRONECKER_LOVASZ_LIFT",
        "factor_C7_4_minus_N0_theta_UB": t1,
        "factor_C7_theta": v7,
        "ref": ref_k3,
        "build": trf.build_stats,
        "fast_map_err": fm_err,
        "best_rigorous_UB": float(vd0["recomputed_UB"]),
        "UB_minus_ref": float(vd0["recomputed_UB"] - ref_k3),
        "witness_w_e": [float(v) for v in w0_e],
        "witness_y_ne_nonzero": [],
        "verified_dual": vd0,
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open(fn_k3_t, "w", encoding="utf-8") as f:
        json.dump(out_t, f, allow_nan=False)
    print(f"  [SAVED {fn_k3_t}] UB={vd0['recomputed_UB']:.8f} (UB-ref={vd0['recomputed_UB']-ref_k3:+.8f})", flush=True)

    # Free W1/D1/G1 before running active-set theta' directly on 16,240 vertices!
    del W1, D1, G1, trf1

    # Now run direct active-set LSE L-BFGS-B for theta' on 00002_00005 warm-started from exact Kronecker theta!
    fn_k3_tp = os.path.join(BASE_DIR, "d5_00002_00005_lbfgs_thetap.json")
    rtp = run_activeset_thetap(
        "d5_00002_00005_thetap", 7, anc_k3, ref_k3, fn_k3_tp,
        [(0.02, 100, 25000), (0.004, 150, 30000), (0.0008, 150, 35000), (0.0003, 150, 35000)],
        init_json=fn_k3_t, init_section="", maxcor=40, log_every=25, save_delta=0.01,
    )
    print(f"=== DONE 00002_00005: theta_UB={vd0['recomputed_UB']:.8f}  thetap_UB={rtp['verified_dual']['recomputed_UB']:.8f}  diff={rtp['verified_dual']['recomputed_UB']-vd0['recomputed_UB']:+.8f} ===", flush=True)


if __name__ == "__main__":
    main()
