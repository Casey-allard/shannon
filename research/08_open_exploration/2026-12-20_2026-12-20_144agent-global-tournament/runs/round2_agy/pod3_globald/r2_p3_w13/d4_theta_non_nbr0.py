#!/usr/bin/env python3
"""
Exact B_d-invariant dual Lovasz theta(C_7^{boxtimes d}[N_non(0)]) for d=1,2,3,4.
Uses the exact Schur-Weyl B_d block-diagonalization in vertex-parity basis (Q_e, Q_o)
and direct Clarabel svec cone packing.

Also checks the exact Bucket-27 lower bound:
    1 + vartheta(H_d) >= 1 + (1 - (3/7)^d) * vartheta(C_7)^d   (wait: theta(H_d) >= (1-(3/7)^d)*theta^d)
and verifies the dual matrix M = t*I - J + sum_k y_k A_k >> 0 across all B_d blocks.
"""
from __future__ import annotations

import json
import math
import time
from itertools import permutations, product
from typing import Any

import clarabel
import numpy as np
import scipy.sparse as sp

import terwilliger_core as tc

THETA7 = tc.THETA7
SQRT2 = tc.SQRT2


def solve_theta_non_nbr0(d: int, use_scs: bool = False) -> dict[str, Any]:
    t0 = time.perf_counter()
    m = 7
    alg = tc.TerwilligerBd(m, d, build_pair_tables=False)
    coords = np.array(list(product(range(m), repeat=d)), dtype=int)
    circ = np.minimum(coords, m - coords)
    is_non0 = np.any(circ >= 2, axis=1)
    sub_c = coords[is_non0]
    ns = len(sub_c)
    pows = m ** np.arange(d - 1, -1, -1, dtype=int)
    sub_idx = sub_c @ pows
    inv_map = np.full(m ** d, -1, dtype=int)
    inv_map[sub_idx] = np.arange(ns, dtype=int)

    # B_d group elements (size 2^d * d!)
    perms = list(permutations(range(d)))
    signs = list(product((-1, 1), repeat=d))
    B_p = np.array(perms, dtype=int)
    B_s = np.array(signs, dtype=int)
    G_ord = len(B_p) * len(B_s)

    def canon_edge_key(u: np.ndarray, v: np.ndarray) -> int:
        ua = (u[B_p][None, :, :] * B_s[:, None, :]) % m
        va = (v[B_p][None, :, :] * B_s[:, None, :]) % m
        uk = ua.reshape(-1, d) @ pows
        vk = va.reshape(-1, d) @ pows
        lo = np.minimum(uk, vk)
        hi = np.maximum(uk, vk)
        return int(np.min(lo * (m ** d) + hi))

    # Enumerate unique edge orbits in H_d = C_7^d[N_non(0)] by scanning vertex-orbit reps
    dirs = np.array([v for v in product((-1, 0, 1), repeat=d) if any(v)], dtype=int)
    v_orbs = sorted({tuple(sorted(np.minimum(c, m - c).tolist())) for c in sub_c})
    edge_orb_keys: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for vo in v_orbs:
        u = np.array(vo, dtype=int)
        for dv in dirs:
            v = (u + dv) % m
            if np.any(np.minimum(v, m - v) >= 2):
                ck = canon_edge_key(u, v)
                if ck not in edge_orb_keys:
                    edge_orb_keys[ck] = (u.copy(), v.copy())
    n_eo = len(edge_orb_keys)
    # Build full orbit edge lists (for exact projection into each B_d block!)
    edge_orbs: list[tuple[np.ndarray, np.ndarray]] = []
    for u, v in edge_orb_keys.values():
        ua = (u[B_p][None, :, :] * B_s[:, None, :]) % m
        va = (v[B_p][None, :, :] * B_s[:, None, :]) % m
        uk = ua.reshape(-1, d) @ pows
        vk = va.reshape(-1, d) @ pows
        lo = np.minimum(uk, vk)
        hi = np.maximum(uk, vk)
        pairs = np.unique(np.stack([lo, hi], axis=1), axis=0)
        edge_orbs.append((inv_map[pairs[:, 0]], inv_map[pairs[:, 1]]))

    # Note: to get exact B_d block diagonalization of H_d on R^{ns},
    # notice M = t*I - J + sum_k y_k A_k commutes with ALL of B_d!
    # Wait: in our 1D vertex-parity basis Q1 = [Qe, Qo], the full matrix M lives on R^{7^d}
    # and we restrict to sub_idx (where Q_slot[sub_idx] is orthogonalized!).
    # IMPORTANT: Because B_d permutes parity slots, a single canonical slot (e..e, o..o)
    # STILL preserves the stabilizer S_ke x S_ko AND captures EVERY irrep (w, lam, mu) exactly!
    # Let's double check! Any vector in R^{ns} transforms identically as in R^{7^d} because N_non(0) is B_d-invariant!
    t_build = time.perf_counter()
    Q1 = np.hstack([alg.Qe, alg.Qo])  # (7, 7)
    par1 = np.array([0, 0, 0, 0, 1, 1, 1], dtype=int)
    # Build tensor power Q_d lazily via factored indexing (fast even for d=4: 2401 x 2401 = 46MB float64)
    # Even better: we ONLY need the columns of each canonical parity slot (w = ko)!
    nz = 1 + n_eo
    cones, A_blocks, b_blocks = [], [], []
    # Precompute 1DQe and 1DQo products per (ke, ko)
    Qe_pow = [np.array([[1.0]])]
    Qo_pow = [np.array([[1.0]])]
    for k in range(1, d + 1):
        Qe_pow.append(np.kron(Qe_pow[-1], alg.Qe))
        Qo_pow.append(np.kron(Qo_pow[-1], alg.Qo))

    for blk in alg.blocks:
        ke, ko = blk["ke"], blk["ko"]
        # Canonical parity basis: first ke coords in Qe @ Be, last ko coords in Qo @ Bo
        Ue_b = Qe_pow[ke] @ blk["Be"]  # (7^ke, se)
        Uo_b = Qo_pow[ko] @ blk["Bo"]  # (7^ko, so)
        # Full vertex matrix Q_slot (shape 7^d x kb) restricted to sub_idx!
        # Factor sub_idx into (idx_e, idx_o): idx_e = sub_idx // 7^ko, idx_o = sub_idx % 7^ko
        mod_o = m ** ko
        ie = sub_idx // mod_o
        io = sub_idx % mod_o
        se, so = blk["se"], blk["so"]
        # Q_sub[i, a*so + b] = Ue_b[ie[i], a] * Uo_b[io[i], b]
        Q_sub = (Ue_b[ie, :, None] * Uo_b[io, None, :]).reshape(ns, se * so)
        # Note: verify orthogonality on R^{ns} — drop N(0) & {0} nullspace via SVD
        U, sv, _ = np.linalg.svd(Q_sub, full_matrices=False)
        U = U[:, sv > 1e-10]
        kp = U.shape[1]
        if kp == 0:
            continue
        rr, cc, sc = tc.triu_cm_idx(kp)
        lut = np.full((kp, kp), -1, dtype=np.int32)
        lut[rr, cc] = np.arange(len(rr), dtype=np.int32)
        rl, cl, vl = [], [], []
        idx_d = lut[np.arange(kp), np.arange(kp)]
        rl.append(idx_d); cl.append(np.zeros(kp, dtype=np.int32)); vl.append(-np.ones(kp))
        for k, (us, vs) in enumerate(edge_orbs):
            Mk = U[us].T @ U[vs]
            Mk = Mk + Mk.T
            nr, nc = np.nonzero(np.abs(Mk) > 1e-13)
            keep = nr <= nc
            nr, nc = nr[keep], nc[keep]
            if len(nr) > 0:
                idx = lut[nr, nc]
                rl.append(idx); cl.append(np.full(len(idx), 1 + k, dtype=np.int32)); vl.append(-Mk[nr, nc] * sc[idx])
        ones_u = np.sum(U, axis=0)
        J_blk = np.outer(ones_u, ones_u)
        b_blk = -J_blk[rr, cc] * sc
        A_blocks.append(sp.csc_matrix((np.concatenate(vl), (np.concatenate(rl), np.concatenate(cl))), shape=(len(rr), nz)))
        b_blocks.append(b_blk)
        cones.append(clarabel.PSDTriangleConeT(kp))

    A_sdp = sp.vstack(A_blocks, format="csc")
    b_sdp = np.concatenate(b_blocks)
    q = np.zeros(nz); q[0] = 1.0
    t_solve = time.perf_counter()
    print(f"d={d}: H_{d} |V|={ns}, edge_orbs={n_eo}, A={A_sdp.shape}, nnz={A_sdp.nnz}, build={t_solve - t_build:.2f}s", flush=True)

    # IMPORTANT: Also verify with the SAME formula that theta(G) >= 1 + theta(H_d)? No, theta(H_d) <= theta(G)!
    s_cfg = clarabel.DefaultSettings()
    s_cfg.verbose = False
    s_cfg.tol_gap_abs = 1e-9
    s_cfg.tol_gap_rel = 1e-9
    sol = clarabel.DefaultSolver(sp.csc_matrix((nz, nz)), q, A_sdp, b_sdp, cones, s_cfg).solve()
    th_h = float(sol.obj_val)
    rc = tc.make_receipt(sol, q, A_sdp, b_sdp, cones)
    return {
        "d": d,
        "N_non0": ns,
        "n_edge_orbs": n_eo,
        "theta_H_d": th_h,
        "one_plus_theta_H_d": 1.0 + th_h,
        "theta_C7_d": THETA7 ** d,
        "gap_vs_theta_d": (1.0 + th_h) - THETA7 ** d,
        "b27_lb_theta_H_d": (1.0 - (3.0 / 7.0) ** d) * (THETA7 ** d),
        "b27_lb_one_plus": 1.0 + (1.0 - (3.0 / 7.0) ** d) * (THETA7 ** d),
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "solve_s": round(time.perf_counter() - t_solve, 3),
        "receipt": rc,
    }


def main() -> None:
    results = []
    for d in (1, 2, 3, 4):
        r = solve_theta_non_nbr0(d)
        results.append(r)
        rc = r["receipt"]
        print(
            f"  d={d}: 1+theta(H_{d})={r['one_plus_theta_H_d']:.8f} "
            f"(theta(H_{d})={r['theta_H_d']:.8f}, b27_lb={r['b27_lb_theta_H_d']:.6f}, "
            f"theta^d={r['theta_C7_d']:.6f}, diff={r['gap_vs_theta_d']:+.6f}) "
            f"status={rc['status']} gap={rc['duality_gap']:.2e} minDeig={rc['min_dual_eig']:.2e} "
            f"solve={r['solve_s']}s",
            flush=True,
        )
    with open(
        "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
        "runs/round2_agy/pod3_globald/r2_p3_w13/d1234_theta_non_nbr0.json",
        "w",
    ) as f:
        json.dump(results, f, indent=2)
    print("SAVED d1234_theta_non_nbr0.json")


if __name__ == "__main__":
    main()
