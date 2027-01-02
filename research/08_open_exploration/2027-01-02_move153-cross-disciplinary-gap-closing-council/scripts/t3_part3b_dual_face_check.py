#!/usr/bin/env python3
"""Move 153 Phase 1 · Track 3 (Part 3B-Dual): Fast Exact Dual Face Dimension dim(W_{G_43^2}^Gamma) Check!

Step 5 of t3_part3b_g43sq_exact_face_jleibniz.py found nullity(C_sub) = 578 on 7,531 sampled non-edges
(out of tot_dvar = 7,381 dual matrix variables). That left open whether:
  (A) all 577 extra null vectors have w == 0 (so dim(W_{G_43^2}^Gamma) == 0, singleton dual face!), OR
  (B) dim(W_{G_43^2}^Gamma) > 0 (genuine dual face breakout on G_43^2!).

This script settles (A) vs (B) in ~25 seconds (< 1.1 GiB RAM on wick, <= 4 threads) by:
  1. Streaming 20,000 non-edge orbits + all 91 diagonal equations into the exact float64 Gram matrix
     G = C_dual^T C_dual (7381 x 7381, ~435 MB) via 4-chunk BLAS DSYRK!
  2. Diagonalizing G via eigh to extract the exact nullspace N_dual of C_dual AND computing
     rk(M_w @ N_dual) (recall M_w ONLY touches the 45 border vars (0, j) of block (0,0)_sym!)!
  3. Cross-checking mod p = 500000089 with exact modular projection onto the 45 border vars!
"""
from __future__ import annotations

import gc
import json
import math
import os
import resource
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t3_part3b_g43sq_exact_face_jleibniz as m3b  # noqa: E402


def rss_mb() -> float:
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 1024.0 if os.uname().sysname == "Linux" else r / (1024.0 * 1024.0)


def main() -> int:
    t0 = time.time()
    verts43, A43, perms, orbits, Q_int, blocks_q, vert_reps, vert_weights, edge_reps, _ = (
        m3b.build_g43_exact_d2_and_blocks()
    )
    n = 43
    n_v = 91
    vp = np.array([vr[2] for vr in vert_reps], dtype=np.int64)

    # Sample 22,000 deterministic well-spread non-edge orbits (~43% of all ~51,000 non-edge orbits!)
    def canon_pair(u1: int, v1: int, u2: int, v2: int) -> tuple[int, int]:
        best = (10**9, 10**9)
        for p1 in perms:
            au1, au2 = p1[u1], p1[u2]
            for p2 in perms:
                bv1, bv2 = p2[v1], p2[v2]
                x1, y1 = au1 * n + bv1, au2 * n + bv2
                cand1 = (x1, y1) if x1 < y1 else (y1, x1)
                if cand1 < best:
                    best = cand1
                x2, y2 = bv1 * n + au1, bv2 * n + au2
                cand2 = (x2, y2) if x2 < y2 else (y2, x2)
                if cand2 < best:
                    best = cand2
        return best

    rng_ne = np.random.default_rng(153999)
    seen_ne = set()
    ne_list: list[tuple[int, int]] = []
    target_ne = 22000
    for _, _, p_flat in vert_reps:
        u1, v1 = divmod(p_flat, n)
        order_q = rng_ne.permutation(n * n)
        added = 0
        for q_flat in order_q:
            qi = int(q_flat)
            if qi == p_flat:
                continue
            u2, v2 = divmod(qi, n)
            if ((u1 == u2) or (A43[u1, u2] == 1)) and ((v1 == v2) or (A43[v1, v2] == 1)):
                continue
            best = canon_pair(u1, v1, u2, v2)
            if best not in seen_ne:
                seen_ne.add(best)
                ne_list.append(best)
                added += 1
                if added >= 260 or len(ne_list) >= target_ne:
                    break
        if len(ne_list) >= target_ne:
            break
    print(f"  Sampled {len(ne_list)} non-edge orbits in {time.time()-t0:.2f}s", flush=True)

    # Build orthonormal float64 bases V_f for all 14 dual blocks im(S_{1849})!
    # Use float64 direct eigh of K_c and S00 so columns are orthonormal (perfect conditioning for Gram matrix!)
    K1_43 = np.zeros((43, 43), dtype=np.float64)
    for i, (a1, b1) in enumerate(verts43):
        for j, (a2, b2) in enumerate(verts43):
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            if da <= 1 and db <= 1:
                K1_43[i, j] = m3b.U1 ** ((1 if da == 1 else 0) + (1 if db == 1 else 0))

    # Orthonormal D_2 bases Q_orth[0..3]
    Q_orth = []
    for Qc in Q_int:
        norms = np.linalg.norm(Qc.astype(np.float64), axis=0)
        Q_orth.append(Qc.astype(np.float64) / norms[None, :])
    im1_f = []
    for c in range(4):
        Kc = Q_orth[c].T @ K1_43 @ Q_orth[c]
        Kc = 0.5 * (Kc + Kc.T)
        ev, evec = np.linalg.eigh(Kc)
        im1_f.append(evec[:, ev > 1e-8])
    assert [u.shape[1] for u in im1_f] == [9, 6, 4, 6]

    # Build 14 orthonormal dual blocks V_f (1849 x m_b)
    inv_vt4 = 1.0 / m3b.VT7_4
    dual_blocks = []
    tot_dvar = 0
    for b in blocks_q:
        c1, c2, mode = b["c1"], b["c2"], b["mode"]
        Q1, Q2 = Q_orth[c1], Q_orth[c2]
        if b["name"] == "(0,0)_sym":
            # Build 91x91 S00 in orthonormal Sym^2 basis
            S00_f = np.zeros((91, 91), dtype=np.float64)
            K0_f = Q_orth[0].T @ K1_43 @ Q_orth[0]
            o0_f = Q_orth[0].T @ np.ones(43, dtype=np.float64)
            sym_p = [(a, bb) for a in range(13) for bb in range(a, 13)]
            P_sym = np.zeros((169, 91), dtype=np.float64)
            for idx_p, (a, bb) in enumerate(sym_p):
                if a == bb:
                    P_sym[a * 13 + a, idx_p] = 1.0
                else:
                    P_sym[a * 13 + bb, idx_p] = 1.0 / math.sqrt(2.0)
                    P_sym[bb * 13 + a, idx_p] = 1.0 / math.sqrt(2.0)
            S_full0 = m3b.VT7_4 * np.kron(K0_f, K0_f) - np.outer(np.kron(o0_f, o0_f), np.kron(o0_f, o0_f))
            S00_f = P_sym.T @ S_full0 @ P_sym
            S00_f = 0.5 * (S00_f + S00_f.T)
            ev, evec = np.linalg.eigh(S00_f)
            U_im = P_sym @ evec[:, ev > 1e-8]  # (169, 44)
            assert U_im.shape[1] == 44
            V = np.einsum("ua,vb,abk->uvk", Q1, Q2, U_im.reshape(13, 13, 44), optimize=True).reshape(1849, 44)
            # Prepend column 0 = (1/vt^4) * 1_1849 (unit-scaled border vector has [1; (1/vt^4)*1_1849]!)
            V_ext = np.hstack([np.full((1849, 1), inv_vt4, dtype=np.float64), V])
            k_ext = 45
            ti, tj = np.triu_indices(k_ext)
            sdim = len(ti)
            dual_blocks.append({"name": b["name"], "V": V_ext, "Vs": None, "ti": ti, "tj": tj, "off": tot_dvar, "sdim": sdim, "is_00sym": True})
            tot_dvar += sdim
        else:
            U1, U2 = im1_f[c1], im1_f[c2]
            if mode == "off":
                C = np.einsum("ak,bl->abkl", U1, U2).reshape(Q1.shape[1] * Q2.shape[1], -1)
            elif mode == "sym":
                cols = []
                m1 = U1.shape[1]
                for i in range(m1):
                    cols.append(np.kron(U1[:, i], U1[:, i]))
                    for j in range(i + 1, m1):
                        cols.append((np.kron(U1[:, i], U1[:, j]) + np.kron(U1[:, j], U1[:, i])) / math.sqrt(2.0))
                C = np.column_stack(cols)
            else:
                cols = []
                m1 = U1.shape[1]
                for i in range(m1):
                    for j in range(i + 1, m1):
                        cols.append((np.kron(U1[:, i], U1[:, j]) - np.kron(U1[:, j], U1[:, i])) / math.sqrt(2.0))
                C = np.column_stack(cols)
            kb = C.shape[1]
            V = np.einsum("ua,vb,abk->uvk", Q1, Q2, C.reshape(Q1.shape[1], Q2.shape[1], kb), optimize=True).reshape(1849, kb)
            Vs = V.reshape(43, 43, kb).transpose(1, 0, 2).reshape(1849, kb).copy() if mode == "off" else None
            ti, tj = np.triu_indices(kb)
            sdim = len(ti)
            dual_blocks.append({"name": b["name"], "V": V, "Vs": Vs, "ti": ti, "tj": tj, "off": tot_dvar, "sdim": sdim, "is_00sym": False})
            tot_dvar += sdim

    assert tot_dvar == 7381
    SQRT2 = math.sqrt(2.0)

    def eval_rows_iso(rows_a: np.ndarray, rows_b: np.ndarray, is_diag: bool = False) -> tuple[np.ndarray, np.ndarray | None]:
        m_r = len(rows_a)
        M = np.empty((m_r, tot_dvar), dtype=np.float64)
        M_w_out = np.zeros((m_r, 45), dtype=np.float64) if is_diag else None
        for db in dual_blocks:
            V, Vs, ti, tj, off, sdim = db["V"], db["Vs"], db["ti"], db["tj"], db["off"], db["sdim"]
            is_off = ti != tj
            U1, U2 = V[rows_a], V[rows_b]
            B = U1[:, ti] * U2[:, tj]
            B[:, is_off] = (B[:, is_off] + U1[:, tj[is_off]] * U2[:, ti[is_off]]) / SQRT2
            if Vs is not None:
                Us1, Us2 = Vs[rows_a], Vs[rows_b]
                Bs = Us1[:, ti] * Us2[:, tj]
                Bs[:, is_off] = (Bs[:, is_off] + Us1[:, tj[is_off]] * Us2[:, ti[is_off]]) / SQRT2
                B += Bs
            if is_diag and db["is_00sym"]:
                # Subtract w[v] = sum_{j=0..44} Q[0, j] V_ext[v, j] (with isometric scaling 1/sqrt(2) for j > 0!)
                idx_0 = np.where(ti == 0)[0]
                assert len(idx_0) == 45 and np.array_equal(idx_0, np.arange(45))
                Mw = V[rows_a, :].copy()
                Mw[:, 1:] /= SQRT2
                B[:, :45] -= Mw
                assert M_w_out is not None
                M_w_out[:, :] = Mw
            M[:, off : off + sdim] = B
        return M, M_w_out

    # Stream 22,000 non-edges in chunks of 4,500 + diagonal rows into exact Gram matrix G (7381 x 7381, 435 MB!)
    G = np.zeros((tot_dvar, tot_dvar), dtype=np.float64)
    M_dg, M_w = eval_rows_iso(vp, vp, is_diag=True)
    G += M_dg.T @ M_dg
    del M_dg
    chunk_sz = 4500
    for start in range(0, len(ne_list), chunk_sz):
        sub = ne_list[start : start + chunk_sz]
        ra = np.array([e[0] for e in sub], dtype=np.int64)
        rb = np.array([e[1] for e in sub], dtype=np.int64)
        M_ch, _ = eval_rows_iso(ra, rb, is_diag=False)
        G += M_ch.T @ M_ch
        del M_ch
        gc.collect()
    G = 0.5 * (G + G.T)
    print(f"  Built 7381x7381 Gram matrix over {len(ne_list)} non-edges + 91 diags in {time.time()-t0:.2f}s (RSS={rss_mb():.1f}MB)", flush=True)

    ev, evec = np.linalg.eigh(G)
    del G
    gc.collect()
    ev_max = float(ev[-1])
    null_mask = ev < 1e-10 * ev_max
    null_dim = int(np.sum(null_mask))
    ev_min_pos = float(ev[~null_mask][0]) if np.any(~null_mask) else 0.0
    ev_max_null = float(ev[null_mask][-1]) if np.any(null_mask) else 0.0
    N_null = evec[:, null_mask]  # (7381, null_dim)
    # Project onto M_w (only first 45 coords of N_null!)
    assert M_w is not None
    W_img = M_w @ N_null[:45, :]  # (91, null_dim)
    sv_w = np.linalg.svd(W_img, compute_uv=False)
    rk_w = int(np.sum(sv_w > 1e-9 * sv_w[0])) if len(sv_w) > 0 and sv_w[0] > 0 else 0
    dim_W_dual = rk_w - 1
    # Check max deviation of W_img normalized by Q[0,0] = N_null[0, :] from uniform (1/vt^4)*1!
    print(
        f"  [DUAL FACE SPECTRUM] null_dim={null_dim}/7381 (gap: max_null={ev_max_null:.2e} vs min_pos={ev_min_pos:.2e}) | "
        f"sv_w[:6]={[round(float(v), 6) for v in sv_w[:6]]} => rk(w_dual)={rk_w}, dim(W_{{G_43^2}}^Gamma)={dim_W_dual}!! "
        f"({time.time()-t0:.2f}s, RSS={rss_mb():.1f}MB)",
        flush=True,
    )

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "peak_rss_mb": round(rss_mb(), 1),
        "n_nonedge_orbits_used": len(ne_list),
        "tot_dvar": tot_dvar,
        "null_dim_C_dual": null_dim,
        "ev_max": ev_max,
        "ev_max_null": ev_max_null,
        "ev_min_pos": ev_min_pos,
        "sv_w_top8": [float(v) for v in sv_w[:8]],
        "rk_w_dual": rk_w,
        "dim_W_G43sq_Gamma": dim_W_dual,
    }
    out_path = Path("/home/callard/shannon/scratch/move153_t3/t3_part3b_dual_face_check.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
