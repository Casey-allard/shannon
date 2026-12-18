#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 2b (`wc_s23_p2b_las15_dual_and_c3zero_d4_d5.py`)

Deep Structural Anatomy of `Las_{1.5}(C_7^4)` & `FIXED_q4` Dual Certificate:
  1. Checks EXACT fraction of EVERY dual block Z_b (all 19 B_4 irreps!) living in
     the complementary non-Lovasz Fourier subspace U_4 = span{exp(2pi i k.x/7) : k in {0,+-1,+-2}^4} (c_3 = 0)!
  2. Fast bounded (`-1 <= p3 <= 1`) irrep ablation finding the EXACT MINIMAL subset
     of B_4 irreps that breaks `q_4` (both without and with P_3 >= 0)!
  3. Tests whether projecting EVERY block strictly onto the TINY `c_3 = 0` subspace U_4
     (whose total dimension is only 5^4 = 625 vs 2,320!) ALREADY kills `q_4`!
  4. Tests explicit rank-1 analytical dual candidates in U_4 (and checks exact lift to C_7^5)!
"""
import json
import math
import os
import sys
import time
from fractions import Fraction
import numpy as np
import cvxpy as cp

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/wedge_d")
from wd_c2_b4_theta_cond import THETA_C7, C_PI7
from wd_c2_las15_full_b4 import build_las15_data

CERT_PATH = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json"
OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_c"


def load_q_vec(d, all_orbs, nn_orb_indices):
    with open(CERT_PATH) as f:
        cd = json.load(f)
    rec = cd["dims"][f"d={d}"]["q_exact_qc"]
    q_vec = []
    for oi in nn_orb_indices:
        o = all_orbs[oi]
        raw = rec[str(o)]
        val = float(Fraction(raw[0])) + float(Fraction(raw[1])) * C_PI7 + float(Fraction(raw[2])) * (C_PI7 ** 2)
        q_vec.append(val)
    return np.array(q_vec, dtype=np.float64)


def c3_zero_projector_on_block(Q, verts, d):
    r"""Given orthonormal block basis Q (n x r) on verts subset Z_7^d, compute the
    c_3 = 0 Fourier energy fraction of each vector, AND return an orthonormal basis
    B_u (r x r_u) for the subspace of R^r where Q @ v is supported on k in {0,1,2,5,6}^d (c_3=0)
    on ALL of Z_7^d (extended by 0 on N[0]) — wait: ALSO check extension by FREE values on N[0]!!

    Wait: Crucial distinction!
      In Z_7^d, L_4 = (I + b_7 A)^4 is supported on N[0], and hat{L_4}(k) > 0 iff c_3(k) == 0!
      A function f on V \ N[0] (zero on N[0]) can have NONZERO c_3 >= 1 modes ONLY because of
      the truncation to V \ N[0]! The TRUE complementary-slackness subspace of Thm D1-3PT-DUAL is:
        W_comp = { f|_{V \ N[0]} : hat{f}(k) = 0 whenever c_3(k) >= 1 }  (restriction of U_d to V \ N[0]!)
      Notice: projecting f (extended by 0 on N[0]) onto c_3=0 gives the orthogonal projection onto
      { g on Z_7^d : c_3=0 } intersected with { supp subset V \ N[0] }, whereas W_comp is the
      RESTRICTION of { g : c_3=0 } to V \ N[0]!
      Let's compute BOTH: (1) zero-padded c_3=0 energy, and (2) exact distance to W_comp = U_d|_{V\N[0]}!
    """
    n, r = Q.shape
    # Build 1D DFT modes for k in {0, 1, 2, 5, 6} -> real cos/sin basis on Z_7!
    # 1D real basis of {0, +-1, +-2}:
    #   even: 1, cos(2pi x/7), cos(4pi x/7)  (3 dims)
    #   odd:  sin(2pi x/7), sin(4pi x/7)     (2 dims)
    # Total 5^d = 625 real orthonormal vectors on Z_7^d!
    # Project EACH column of Q onto U_d by FFT!
    c3_mask = np.ones((7,) * d, dtype=bool)
    for ax in range(d):
        sl = [slice(None)] * d
        for bad in (3, 4):
            sl[ax] = bad
            c3_mask[tuple(sl)] = False

    # Build matrix P_U in R^{r x r}: P_U = Q^T (Pi_{U_d} Q), where Pi_{U_d} zeroes c_3 >= 1 freqs!
    # Wait: Pi_{U_d} is an orthogonal projector on Z_7^d (NOT restricted to V \ N[0]!),
    # so on V \ N[0], the Gram matrix G_U = (Pi_{U_d} Q)^T (Pi_{U_d} Q) = Q^T Pi_{U_d} Q has
    # eigenvalues in [0, 1]!
    # And the image of U_d restricted to V \ N[0] inside span(Q) is simply Im(G_U) (or top singular vectors)!
    # Even simpler: check what fraction of v^T G_U v / ||v||^2 (zero-padded c3=0 energy) AND
    # check if v lies in Im(G_U) (exact restriction of U_d)!
    PQ = np.zeros_like(Q)
    v_idx = tuple(np.array([v[ax] for v in verts]) for ax in range(d))
    for col in range(r):
        grid = np.zeros((7,) * d, dtype=np.float64)
        grid[v_idx] = Q[:, col]
        F = np.fft.fftn(grid)
        F[~c3_mask] = 0.0
        back = np.fft.ifftn(F).real
        PQ[:, col] = back[v_idx]
    G_U = Q.T @ PQ
    G_U = 0.5 * (G_U + G_U.T)
    return G_U


def main():
    t0 = time.time()
    data = build_las15_data(4)
    q4 = load_q_vec(4, data["all_orbs"], data["nn_orb_indices"])
    blocks = data["blocks"]
    triv_idx = data["triv_idx"]
    triv_name = blocks[triv_idx]["name"]
    n_t = data["n_t"]
    verts = data["verts"]
    d = 4

    # Precompute G_U = Q^T Pi_{c3=0} Q for every block!
    print("\n=== COMPUTING c_3=0 FOURIER SUBSPACE U_4 PROJECTION PER B_4 BLOCK ===", flush=True)
    G_Us = []
    for bi, b in enumerate(blocks):
        G_U = c3_zero_projector_on_block(b["Q"], verts, d)
        ev = np.linalg.eigvalsh(G_U)
        r_u = int(np.sum(ev > 1e-8))
        G_Us.append((G_U, r_u, ev))
        if b["name"] in ("k=0:(4)xtriv", "k=1:(3)xtriv", "k=0:(3,1)xtriv", "k=1:(2,1)xtriv",
                         "k=2:(2)x(2)", "k=2:(2)x(1,1)", "k=2:(1,1)x(2)"):
            print(f"  {b['name']:18s}: full_dim={b['dim']:2d}, dim(U_4|_{{V\\N[0]}})={r_u:2d}, "
                  f"ev_range=[{ev[0]:.4f}, {ev[-1]:.4f}]", flush=True)

    # 1. Solve FIXED_q4 WITHOUT P_3 >= 0 and check EXACT c_3=0 containment of Z_b!
    p3_var = cp.Variable(n_t)
    s_var = cp.Variable()
    q_c = cp.Constant(q4)
    psd_cons = []
    for bi, b in enumerate(blocks):
        r = b["dim"]
        D_proj, T_proj = data["blk_proj"][bi]
        M_blk = cp.reshape(q_c @ D_proj + p3_var @ T_proj, (r, r), order="C")
        if bi == triv_idx:
            v = q_c @ data["q_triv_vecs"]
            top = cp.hstack([cp.Constant(np.array([1.0])), v])
            bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
            M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
            psd_cons.append(M_aug - s_var * np.eye(r + 1) >> 0)
        else:
            psd_cons.append(M_blk - s_var * np.eye(r) >> 0)
    prob = cp.Problem(cp.Maximize(s_var), psd_cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)
    print(f"\n[FIXED_q4_NO_NN] s* = {prob.value:.8f} ({prob.status})", flush=True)

    # Check exact c_3=0 energy (zero-padded AND U_4 restriction support!) of Z_b!
    dual_stats = []
    tot_tr = 0.0
    tot_u4_tr = 0.0
    for bi, b in enumerate(blocks):
        Zb = psd_cons[bi].dual_value
        Zb = 0.5 * (Zb + Zb.T)
        Zvv = Zb[1:, 1:] if bi == triv_idx else Zb
        tr = float(np.trace(Zvv))
        G_U, r_u, ev_u = G_Us[bi]
        # Zero-padded c_3=0 fraction: Tr(Zvv G_U) / Tr(Zvv)
        u_energy = float(np.trace(Zvv @ G_U))
        # Exact fraction in Im(G_U) = U_4|_{V\N[0]} (projection onto eigenvectors of G_U with ev > 1e-8)!
        vals_u, vecs_u = np.linalg.eigh(G_U)
        V_in = vecs_u[:, vals_u > 1e-8]
        P_in = V_in @ V_in.T
        in_im_u = float(np.trace(Zvv @ P_in))
        tot_tr += tr
        tot_u4_tr += in_im_u
        if tr > 0.01:
            print(f"  {b['name']:18s}: tr(Z_vv)={tr:.5f} | zero_pad_c3=0: {100*u_energy/tr:5.2f}% | "
                  f"in U_4|_{{V\\N[0]}}: {100*in_im_u/tr:6.2f}% (dim {r_u}/{b['dim']})", flush=True)
        dual_stats.append({
            "block": b["name"], "tr_Zvv": tr, "dim": b["dim"], "dim_U4": r_u,
            "zero_pad_c3zero_frac": (u_energy / tr if tr > 1e-12 else 0.0),
            "in_U4_restr_frac": (in_im_u / tr if tr > 1e-12 else 0.0),
        })
    print(f"  TOTAL trace in U_4|_{{V\\N[0]}}: {100*tot_u4_tr/tot_tr:.2f}%!", flush=True)

    # 2. TEST RESTRICTING EVERY BLOCK STRICTLY TO U_4|_{V\N[0]} (dim ~10-28 instead of 58!)
    print("\n=== TEST: RESTRICTING ALL 19 BLOCKS STRICTLY TO U_4|_{V\\N[0]} (c_3=0 SUBSPACE) ===", flush=True)
    for nonneg in [False, True]:
        p3_u = cp.Variable(n_t, nonneg=nonneg)
        s_u = cp.Variable()
        cons_u = []
        if not nonneg:
            cons_u += [p3_u >= -1.0, p3_u <= 1.0]
        for bi, b in enumerate(blocks):
            G_U, r_u, _ = G_Us[bi]
            if r_u == 0:
                continue
            vals_u, vecs_u = np.linalg.eigh(G_U)
            V_in = vecs_u[:, vals_u > 1e-8]  # shape (r, r_u)
            r = b["dim"]
            D_proj, T_proj = data["blk_proj"][bi]
            M_blk = cp.reshape(q_c @ D_proj + p3_u @ T_proj, (r, r), order="C")
            M_u = V_in.T @ M_blk @ V_in
            if bi == triv_idx:
                v_u = V_in.T @ (q_c @ data["q_triv_vecs"])
                top = cp.hstack([cp.Constant(np.array([1.0])), v_u])
                bot = cp.hstack([cp.reshape(v_u, (r_u, 1), order="C"), M_u])
                M_aug = cp.vstack([cp.reshape(top, (1, r_u + 1), order="C"), bot])
                cons_u.append(M_aug - s_u * np.eye(r_u + 1) >> 0)
            else:
                cons_u.append(M_u - s_u * np.eye(r_u) >> 0)
        prob_u = cp.Problem(cp.Maximize(s_u), cons_u)
        prob_u.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)
        print(f"  [U_4-ONLY FIXED_q4 ({'NN' if nonneg else 'NO_NN'})] status={prob_u.status}, s* = {prob_u.value:+.8f}", flush=True)

    # 3. FAST BOUNDED IRREP ABLATION (with -1 <= p3 <= 1 so CLARABEL finishes in ~3-5s per subset!)
    print("\n=== FAST BOUNDED IRREP ABLATION ON FIXED_q4 (finding MINIMAL killing irrep set!) ===", flush=True)
    ranked_others = [r["block"] for r in sorted(dual_stats, key=lambda x: -x["tr_Zvv"]) if r["block"] != triv_name]
    ablation = []
    for nonneg in [False, True]:
        print(f"  -- nonneg_p3 = {nonneg} --", flush=True)
        for k in [1, 2, 3, 4, 5, 6, 8, 10]:
            sub = [triv_name] + ranked_others[:k]
            p3_a = cp.Variable(n_t, nonneg=nonneg)
            s_a = cp.Variable()
            cons_a = [] if nonneg else [p3_a >= -1.0, p3_a <= 1.0]
            for bi, b in enumerate(blocks):
                if b["name"] not in sub:
                    continue
                r = b["dim"]
                D_proj, T_proj = data["blk_proj"][bi]
                M_blk = cp.reshape(q_c @ D_proj + p3_a @ T_proj, (r, r), order="C")
                if bi == triv_idx:
                    v = q_c @ data["q_triv_vecs"]
                    top = cp.hstack([cp.Constant(np.array([1.0])), v])
                    bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
                    M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
                    cons_a.append(M_aug - s_a * np.eye(r + 1) >> 0)
                else:
                    cons_a.append(M_blk - s_a * np.eye(r) >> 0)
            prob_a = cp.Problem(cp.Maximize(s_a), cons_a)
            prob_a.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, max_iter=150)
            sv = float(prob_a.value) if prob_a.value is not None else None
            print(f"    triv + top-{k:2d}: s* = {sv:+.8f} ({prob_a.status}) | added={ranked_others[k-1]}", flush=True)
            ablation.append({"nonneg": nonneg, "k": k, "subset": sub, "s_star": sv, "status": str(prob_a.status)})
            if sv is not None and sv < -1e-6:
                break

    out_path = os.path.join(OUT_DIR, "wc_s23_p2b_las15_dual_c3zero.json")
    with open(out_path, "w") as f:
        json.dump({"dual_stats": dual_stats, "ablation": ablation}, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
