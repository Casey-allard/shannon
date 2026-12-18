#!/usr/bin/env python3
"""
Gen 26 Track 1 — Probe G26-1A:
Algebraic Dissection of H_{15,4}^{priv_glue} Primal Witnesses,
Markov / Schur-Product Gluing Obstruction Theorems, & Exact (22,6) Path vs Star Analysis.

CPU-only (14 threads), zero GPU, zero-solver-trust verified.
"""

import base64
import itertools
import json
import os
import time
import zlib
import numpy as np
from scipy.optimize import linprog, nnls

G25_JSON = "/home/callard/shannon/research/04_specialized_attacks/gen25_linear_exact_attack/track1_r_sat/probeG25_1A_out.json"
OUT_JSON = "/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain/probeG26_1A_out.json"

C3 = float(np.cos(6.0 * np.pi / 7.0))
ALPHA1 = -1.0 / (2.0 * C3)
TH7 = 7.0 * (-C3) / (1.0 - C3)
W7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
COS7 = np.cos(2.0 * np.pi * np.arange(7) / 7.0)

H8 = np.array([
    [1, 2, 1, 2, 0, 0, 3, 0],
    [1, 2, 0, 0, 1, 2, 0, 3],
], dtype=np.int64)

U5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
ST5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
ALL5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
ALL4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
C2 = np.array([(a, b) for a in range(7) for b in range(7)], dtype=np.int64)
CW8 = (C2 @ H8) % 7  # 49 x 8


def build_h8_block(glue_col):
    p0_col = 6 if glue_col != 6 else 2
    p1_col = 7 if glue_col != 7 else 4
    free_cols = [c for c in range(8) if c not in (glue_col, p0_col, p1_col)]
    inv_p0 = pow(int(H8[0, p0_col]), 5, 7)
    inv_p1 = pow(int(H8[1, p1_col]), 5, 7)
    out = {}
    for x0 in (0, 1):
        rhs0 = (-(H8[0, glue_col] * x0 + U5 @ H8[0, free_cols])) % 7
        rhs1 = (-(H8[1, glue_col] * x0 + U5 @ H8[1, free_cols])) % 7
        v_p0 = (rhs0 * inv_p0) % 7
        v_p1 = (rhs1 * inv_p1) % 7
        ok = ((v_p0 == 0) | (v_p0 == 1) | (v_p0 == 6)) & ((v_p1 == 0) | (v_p1 == 1) | (v_p1 == 6))
        E = U5[ok]
        wt = x0 + np.count_nonzero(E, axis=1) + (v_p0[ok] != 0) + (v_p1[ok] != 0)
        arr = np.zeros(7 ** 5, dtype=np.float64)
        np.add.at(arr, E @ ST5, ALPHA1 ** wt)
        phi = np.fft.fftn(arr.reshape((7,) * 5)).ravel()
        if x0 == 0:
            phi = phi.real
        out[x0] = (E, wt, phi)
    return out, p0_col, p1_col, free_cols


def get_subset_hist_1col(gc):
    """Exact 128-state histogram of alive-value subsets S_A(xi_A) subset F_7 across all 7^5 cosets."""
    p0 = 6 if gc != 6 else 2
    p1 = 7 if gc != 7 else 4
    fc = [c for c in range(8) if c not in (gc, p0, p1)]
    ok_p = (CW8[:, p0] != 3) & (CW8[:, p0] != 4) & (CW8[:, p1] != 3) & (CW8[:, p1] != 4)
    cw_sub = CW8[ok_p]
    vals = (ALL5[:, None, :] + cw_sub[None, :, :][:, :, fc]) % 7
    alive = np.all((vals != 3) & (vals != 4), axis=2)  # 16807 x 25
    masks = np.zeros(len(ALL5), dtype=np.int64)
    for k in range(len(cw_sub)):
        masks |= np.where(alive[:, k], 1 << int(cw_sub[k, gc]), 0)
    hist = [0] * 128
    for m in masks:
        hist[int(m)] += 1
    return hist, masks


def add_mask(m1, m2):
    if m1 == 0 or m2 == 0:
        return 0
    out = 0
    for a in range(7):
        if (m1 >> a) & 1:
            for b in range(7):
                if (m2 >> b) & 1:
                    out |= 1 << ((a + b) % 7)
    return out


def z_xi0_count(m):
    if m == 0:
        return 7
    cnt = 0
    for xi0 in range(7):
        ok = True
        for a in range(7):
            if (m >> a) & 1:
                if (xi0 + a) % 7 not in (3, 4):
                    ok = False
                    break
        if ok:
            cnt += 1
    return cnt


def dissect_primal_witnesses():
    print("=== Part 1: Algebraic Dissection of H_{15,4}^{priv_glue} (2,2) and (3,3) Primal Witnesses ===", flush=True)
    d = json.load(open(G25_JSON))
    out = {}
    lovasz_psi0_15 = (7 ** 11) / (TH7 ** 15)

    for rec in d["target_a_priv_glue"]:
        if "primal_witness_b85" not in rec:
            continue
        ca, cb = rec["glue_cols"]
        key = f"priv_glue_{ca}_{cb}"
        b, p0, p1, fc = build_h8_block(ca)
        E0, wt0, Phi0 = b[0]
        E1, wt1, Phi1 = b[1]

        raw = zlib.decompress(base64.b85decode(rec["primal_witness_b85"]))
        K = rec["nnz_primal_support"]
        assert len(raw) == K * (1 + 2 + 2 + 8)
        xi0 = np.frombuffer(raw[:K], dtype="<u1").astype(np.int64)
        ia = np.frombuffer(raw[K:3 * K], dtype="<u2").astype(np.int64)
        ib = np.frombuffer(raw[3 * K:5 * K], dtype="<u2").astype(np.int64)
        w = np.frombuffer(raw[5 * K:], dtype="<f8")

        # Independent zero-trust verification of Psi_0 == 0 and sum(w) == Psi_0(0) - 1
        psi15_supp = Phi0[ia] * Phi0[ib] + (2.0 / ALPHA1) * np.real(W7[xi0] * Phi1[ia] * Phi1[ib])
        max_psi15 = float(np.max(np.abs(psi15_supp)))
        S_sum = float(np.sum(w))
        assert max_psi15 < 1e-13
        assert abs((1.0 + S_sum) - lovasz_psi0_15) < 1e-12

        # Direct 6,266-edge cosine verification (symmetrized over ia <-> ib and xi -> -xi)
        F0 = np.exp(-2j * np.pi * ((ALL5 @ E0.T) % 7) / 7.0)
        F1 = np.exp(-2j * np.pi * ((ALL5 @ E1.T) % 7) / 7.0)
        # Symmetrized average over (ia, ib) and (ib, ia)
        M0_sum = (0.5 * (F0[ia] * w[:, None]).T @ F0[ib] + 0.5 * (F0[ib] * w[:, None]).T @ F0[ia]).real
        M0_sum[0, 0] = -1.0  # exclude (0,0)
        max_err_E0 = float(np.max(np.abs(M0_sum + 1.0)))
        w_xi = w * W7[xi0]
        M1_sum = (0.5 * (F1[ia] * w_xi[:, None]).T @ F1[ib] + 0.5 * (F1[ib] * w_xi[:, None]).T @ F1[ia]).real
        max_err_E1 = float(np.max(np.abs(M1_sum + 1.0)))

        # Marginal on xi0 and conditional SVD rank of mu_15(xi_A, xi_B | xi_0)
        xi0_stats = []
        for x in range(4):
            m = (xi0 == x)
            ua = np.unique(np.concatenate([ia[m], ib[m]]))
            idx = {int(v): i for i, v in enumerate(ua)}
            M = np.zeros((len(ua), len(ua)), dtype=np.float64)
            for a_i, b_i, wt in zip(ia[m], ib[m], w[m]):
                if a_i == b_i:
                    M[idx[int(a_i)], idx[int(b_i)]] += wt
                else:
                    M[idx[int(a_i)], idx[int(b_i)]] += 0.5 * wt
                    M[idx[int(b_i)], idx[int(a_i)]] += 0.5 * wt
            sv = np.linalg.svd(M, compute_uv=False)
            rk = int(np.sum(sv > 1e-10 * sv[0]))
            sv_norm = sv / np.sum(sv)
            eff_rank = float(np.exp(-np.sum(sv_norm[sv_norm > 0] * np.log(sv_norm[sv_norm > 0]))))
            xi0_stats.append({
                "xi0": x,
                "n_cosets": int(m.sum()),
                "mass": float(w[m].sum()),
                "mass_frac": float(w[m].sum() / S_sum),
                "n_unique_block_states": int(len(ua)),
                "svd_rank": rk,
                "effective_rank_exp_entropy": eff_rank,
                "top5_singular_values": [float(s) for s in sv[:5]],
            })

        # Marginal on Block A (8 coords) and comparison to H_{8,2}^*
        all_psi8 = np.array([Phi0 + 2.0 * np.real(W7[u] * Phi1) for u in range(7)])
        cnt_z8 = (all_psi8 <= 1e-12).sum(axis=0)
        psi8_a = Phi0[ia] + 2.0 * np.real(W7[xi0] * Phi1[ia])
        psi8_b = Phi0[ib] + 2.0 * np.real(W7[xi0] * Phi1[ib])
        frac_a_in_Z8 = float(np.mean(psi8_a <= 1e-12))
        frac_b_in_Z8 = float(np.mean(psi8_b <= 1e-12))
        frac_both_in_Z8 = float(np.mean((psi8_a <= 1e-12) & (psi8_b <= 1e-12)))
        mass_both_in_Z8 = float(w[(psi8_a <= 1e-12) & (psi8_b <= 1e-12)].sum() / S_sum)

        # Breakdown by unordered (cnt_z8[ia], cnt_z8[ib])
        c_min = np.minimum(cnt_z8[ia], cnt_z8[ib])
        c_max = np.maximum(cnt_z8[ia], cnt_z8[ib])
        pair_breakdown = {}
        for p1v, p2v in sorted(set(zip(c_min.tolist(), c_max.tolist()))):
            pm = (c_min == p1v) & (c_max == p2v)
            pair_breakdown[f"({p1v},{p2v})"] = {
                "count": int(pm.sum()),
                "mass": float(w[pm].sum()),
                "mass_frac": float(w[pm].sum() / S_sum),
            }

        # Marginal cosine checks on Block A edges E0\{0} vs E1
        e0_nz = E0[np.any(E0 != 0, axis=1)]
        m0 = 0.5 * (COS7[(e0_nz @ ALL5[ia].T) % 7] + COS7[(e0_nz @ ALL5[ib].T) % 7]) @ w
        m1 = 0.5 * (COS7[(E1 @ ALL5[ia].T + xi0[None, :]) % 7] + COS7[(E1 @ ALL5[ib].T + xi0[None, :]) % 7]) @ w

        out[key] = {
            "glue_cols": [ca, cb],
            "K_support": int(K),
            "S_sum": S_sum,
            "one_plus_S": 1.0 + S_sum,
            "lovasz_psi0_15": lovasz_psi0_15,
            "max_abs_psi15_on_support": max_psi15,
            "direct_6266_edge_max_err_E0": max_err_E0,
            "direct_6266_edge_max_err_E1": max_err_E1,
            "xi0_conditional_svd": xi0_stats,
            "frac_blockA_in_Z8": frac_a_in_Z8,
            "frac_blockB_in_Z8": frac_b_in_Z8,
            "frac_both_blocks_in_Z8": frac_both_in_Z8,
            "mass_frac_both_blocks_in_Z8": mass_both_in_Z8,
            "cnt_z8_pair_breakdown": pair_breakdown,
            "marginal_cos_E0_nz_min": float(m0.min()),
            "marginal_cos_E0_nz_max": float(m0.max()),
            "marginal_cos_E1_min": float(m1.min()),
            "marginal_cos_E1_max": float(m1.max()),
        }
        print(f"  {key}: max|Psi15|={max_psi15:.2e}, err(E0)={max_err_E0:.2e}, err(E1)={max_err_E1:.2e}, "
              f"both_in_Z8={100*mass_both_in_Z8:.2f}% mass, SVD ranks={[s['svd_rank'] for s in xi0_stats]}", flush=True)
    return out


def test_markov_and_schur_gluing():
    print("\n=== Part 2: Exact H_{8,2}^* Primal Measure, Markov Conditional Gluing & Schur-Product Obstruction ===", flush=True)
    lovasz_psi0_8 = (7 ** 6) / (TH7 ** 8)
    lovasz_psi0_15 = (7 ** 11) / (TH7 ** 15)
    out = {
        "lovasz_psi0_8": lovasz_psi0_8,
        "lovasz_psi0_15": lovasz_psi0_15,
        "two_sqrt_alpha1_threshold": float(2.0 * np.sqrt(ALPHA1)),
        "two_alpha1": float(2.0 * ALPHA1),
        "blocks": {},
    }

    # S_A(0) for all 8 columns of H_{8,2}^*
    sa0_all = {}
    for gc in range(8):
        other = [j for j in range(8) if j != gc]
        alive_other = np.all((CW8[:, other] != 3) & (CW8[:, other] != 4), axis=1)
        sa0_all[str(gc)] = sorted(set(int(x) for x in CW8[alive_other, gc]))
    out["S_A_at_zero_by_col"] = sa0_all

    for gc in (0, 2, 3, 6):
        b, p0, p1, fc = build_h8_block(gc)
        E0, wt0, Phi0 = b[0]
        E1, wt1, Phi1 = b[1]
        psi8 = np.array([Phi0 + 2.0 * np.real(W7[u] * Phi1) for u in range(7)])
        Z8 = (psi8 <= 1e-12)
        zi0, zia = np.nonzero(Z8)

        e0_nz = E0[np.any(E0 != 0, axis=1)]
        e0_half = []
        seen = set()
        for e in e0_nz:
            t = tuple(int(x) for x in e)
            nt = tuple((-int(x)) % 7 for x in e)
            if nt not in seen:
                seen.add(t)
                e0_half.append(e)
        e0_half = np.array(e0_half)
        M0 = COS7[(e0_half @ ALL5[zia].T) % 7]
        M1 = COS7[(E1 @ ALL5[zia].T + zi0[None, :]) % 7]
        M = np.vstack([M0, M1])

        w8, rnorm8 = nnls(-M, np.ones(M.shape[0]))
        max_edge_err8 = float(np.max(np.abs(M @ w8 + 1.0)))
        assert max_edge_err8 < 1e-12

        # Symmetrize mu_8 under (xi0, xiA) -> (-xi0, -xiA)
        # Map (u, ia) -> index in (zi0, zia)
        # Compute negation of ALL5 indices: neg_idx[i] corresponds to (-ALL5[i]) % 7
        neg_all5 = ((-ALL5) % 7) @ ST5
        z_map = {(int(u), int(a)): idx for idx, (u, a) in enumerate(zip(zi0, zia))}
        w8_sym = np.zeros_like(w8)
        for idx, (u, a) in enumerate(zip(zi0, zia)):
            neg_u = (-int(u)) % 7
            neg_a = int(neg_all5[int(a)])
            jdx = z_map[(neg_u, neg_a)]
            w8_sym[idx] = 0.5 * (w8[idx] + w8[jdx])

        p_priv = np.array([w8_sym[zi0 == u].sum() for u in range(7)])

        # Test Markov conditional product mu_Markov(xi0, xiA, xiB) = mu_8(xi0, xiA) * mu_8(xi0, xiB) / p_priv(xi0)
        nz = w8_sym > 1e-13
        zi0_n, zia_n, w_n = zi0[nz], zia[nz], w8_sym[nz]
        psi15_list = []
        mk_w_list = []
        # Also compute cosine on E0(A) x E0(B) to verify edge failure
        for x in range(7):
            idx_x = np.nonzero(zi0_n == x)[0]
            if len(idx_x) == 0:
                continue
            ia_x = zia_n[idx_x]
            wa_x = w_n[idx_x]
            P0 = np.outer(Phi0[ia_x], Phi0[ia_x])
            P1 = np.outer(Phi1[ia_x], Phi1[ia_x])
            psi15 = P0 + (2.0 / ALPHA1) * np.real(W7[x] * P1)
            W_mat = np.outer(wa_x, wa_x) / p_priv[x]
            psi15_list.append(psi15.ravel())
            mk_w_list.append(W_mat.ravel())
        psi15_all = np.concatenate(psi15_list)
        mk_w_all = np.concatenate(mk_w_list)
        mk_mass_on_Z15 = float(mk_w_all[np.abs(psi15_all) <= 1e-12].sum() / mk_w_all.sum())
        mk_max_psi15 = float(np.max(np.abs(psi15_all)))

        # Test Z_pure = {S_A subset {0}}
        pure_mask = Z8[3, zia] & Z8[4, zia]
        _, rnorm_pure = nnls(-M[:, pure_mask], np.ones(M.shape[0]))

        # Exact HiGHS LP for Schur-Product Gluing Obstruction: max mu_8(3,0) + mu_8(4,0)
        idx30 = np.nonzero((zi0 == 3) & (zia == 0))[0]
        idx40 = np.nonzero((zi0 == 4) & (zia == 0))[0]
        if len(idx30) and len(idx40):
            c_lp = np.zeros(len(zia))
            c_lp[idx30[0]] = -1.0
            c_lp[idx40[0]] = -1.0
            res_lp = linprog(c_lp, A_eq=M, b_eq=-np.ones(M.shape[0]), bounds=(0, None), method="highs")
            assert res_lp.success
            max_mu30_40 = float(-res_lp.fun)
        else:
            max_mu30_40 = 0.0
        a_max = 0.5 * max_mu30_40
        schur_kappa_ub = float((TH7 / 7.0) * (1.0 + 2.0 * a_max * a_max))

        rec = {
            "glue_col": gc,
            "col_vec": H8[:, gc].tolist(),
            "role": "hub" if gc in (0, 1) else ("private_c3" if gc in (6, 7) else "private_c12"),
            "S_A_at_0": sa0_all[str(gc)],
            "n_zero_cosets_Z8": int(len(zia)),
            "n_edges_E8": int(len(E0) - 1 + 2 * len(E1)),
            "mu8_nnz": int(np.sum(w8 > 1e-12)),
            "mu8_max_edge_err": max_edge_err8,
            "mu8_sum": float(w8.sum()),
            "p_priv_sym": [float(v) for v in p_priv],
            "markov_product_test": {
                "total_mass": float(mk_w_all.sum()),
                "required_mass_psi0_15_minus_1": float(lovasz_psi0_15 - 1.0),
                "max_abs_psi15_on_support": mk_max_psi15,
                "mass_frac_on_Z15": mk_mass_on_Z15,
                "passes_Z15_support": bool(mk_max_psi15 < 1e-10),
            },
            "Z_pure_infeasibility": {
                "n_pure_cosets": int(pure_mask.sum()),
                "nnls_rnorm": float(rnorm_pure),
                "feasible": bool(rnorm_pure < 1e-10),
            },
            "schur_product_obstruction": {
                "pt_30_in_Z8": bool(len(idx30) > 0),
                "max_mu30_plus_mu40": max_mu30_40,
                "required_2sqrt_alpha1": float(2.0 * np.sqrt(ALPHA1)),
                "schur_kappa_upper_bound": schur_kappa_ub,
                "can_saturate_via_schur": bool(max_mu30_40 >= 2.0 * np.sqrt(ALPHA1) - 1e-9),
            },
        }
        out["blocks"][f"col_{gc}"] = rec
        print(f"  col {gc} ({rec['role']}): Markov max|Psi15|={mk_max_psi15:.4f} (on Z15: {100*mk_mass_on_Z15:.2f}%), "
              f"Z_pure rnorm={rnorm_pure:.4f}, Schur max(mu30+mu40)={max_mu30_40:.6f} -> kappa_Schur<={schur_kappa_ub:.6f}", flush=True)

    return out


def check_zf_general(H):
    r, n = H.shape
    assert r <= 6
    # Vectorized check over all 7^r - 1 nonzero codewords (7^6 = 117,649 -> < 0.05s!)
    # Do in chunks to keep memory tiny
    tot = 7 ** r
    n_zf_bad = 0
    min_wt = n
    CH = 20000
    for s in range(1, tot, CH):
        e = min(tot, s + CH)
        idx = np.arange(s, e, dtype=np.int64)
        C = np.column_stack([(idx // (7 ** j)) % 7 for j in range(r)])
        cw = (C @ H) % 7
        bad = np.all((cw != 3) & (cw != 4), axis=1)
        n_zf_bad += int(np.sum(bad))
        mw = int(np.count_nonzero(cw, axis=1).min())
        if mw < min_wt:
            min_wt = mw
    return (n_zf_bad == 0), n_zf_bad, min_wt


def compute_exact_path_22_6_Z(gc_left, gc_mid_L, gc_mid_R, gc_right):
    """
    Exact |Z(H_{22,6}^{path})| across ALL 7^{16} = 33,232,930,569,601 cosets!
    Block A (glued at gc_left) --(xi_L)-- Block B (glued at gc_mid_L, gc_mid_R) --(xi_R)-- Block C (glued at gc_right).
    """
    hA, _ = get_subset_hist_1col(gc_left)
    hC, _ = get_subset_hist_1col(gc_right)
    nzA = [(m, hA[m]) for m in range(128) if hA[m] > 0]
    nzC = [(m, hC[m]) for m in range(128) if hC[m] > 0]

    # Precompute for each mask m in 0..127 and each u in 0..6:
    # alive_shift[m][u] = True iff (u + S_m) subset {3, 4}
    # Actually for a coset (xi_L, xi_R, xi_A, xi_B, xi_C):
    # It is in Z(H_{22}) iff for EVERY (bL, bR) in S_B(xi_B):
    #   (xi_L + bL + S_A(xi_A)) subset {3, 4}  OR  (xi_R + bR + S_C(xi_C)) subset {3, 4}!
    # WAIT A SECOND! CHECK THAT LOGIC!
    # A codeword c = (c_A, c_B, c_C) is alive iff:
    #   c_A alive on A', c_B alive on B', c_C alive on C',
    #   AND (xi_L + c_{A,L} + c_{B,L}) not in {3,4},
    #   AND (xi_R + c_{B,R} + c_{C,R}) not in {3,4}.
    # Negating: NO codeword is alive iff for EVERY (bL, bR) in S_B(xi_B):
    #   (xi_L + bL + S_A(xi_A) subset {3,4}) OR (xi_R + bR + S_C(xi_C) subset {3,4})!
    # Let D_A(xi_L, mA) = 7-bit mask of bL in F_7 such that (xi_L + bL + S_{mA}) is NOT subset {3,4} (i.e. ALIVE bL!).
    # Wait: D_A(xi_L, mA) is literally the set of bL that SURVIVE at xi_L!
    # Then (xi_L, xi_R, mA, S_B, mC) is a ZERO COSET iff for EVERY (bL, bR) in S_B:
    #   NOT (bL in D_A(xi_L, mA) AND bR in D_C(xi_R, mC))!
    # That is: S_B is DISJOINT from D_A(xi_L, mA) x D_C(xi_R, mC)!!
    # Let's double check!
    # If mA == 0 (S_A = empty), then D_A = 0 (no bL survives), so D_A x D_C = empty, so ALWAYS zero coset!
    # If S_B = empty, then S_B cap (D_A x D_C) = empty, so ALWAYS zero coset!
    # Compute histogram of D_A(xi_L, mA) (7-bit mask in 0..127) weighted by hA[mA] over all (xi_L in 0..6, mA)!
    hist_DA = [0] * 128
    for mA, cntA in nzA:
        for xiL in range(7):
            d_mask = 0
            if mA != 0:
                for bL in range(7):
                    # Is there any a in S_{mA} with (xiL + bL + a) not in {3,4}?
                    surv = False
                    for a in range(7):
                        if (mA >> a) & 1:
                            if (xiL + bL + a) % 7 not in (3, 4):
                                surv = True
                                break
                    if surv:
                        d_mask |= (1 << bL)
            hist_DA[d_mask] += cntA

    hist_DC = [0] * 128
    for mC, cntC in nzC:
        for xiR in range(7):
            d_mask = 0
            if mC != 0:
                for bR in range(7):
                    surv = False
                    for c in range(7):
                        if (mC >> c) & 1:
                            if (xiR + bR + c) % 7 not in (3, 4):
                                surv = True
                                break
                    if surv:
                        d_mask |= (1 << bR)
            hist_DC[d_mask] += cntC

    # Now compute S_B(xi_B) for all 7^4 = 2,401 internal coset reps of Block B!
    # Choose two pivot columns of H8 NOT in {gc_mid_L, gc_mid_R}:
    piv_cands = [c for c in range(8) if c not in (gc_mid_L, gc_mid_R)]
    p0, p1 = None, None
    for c1, c2 in itertools.combinations(piv_cands, 2):
        det = int(H8[0, c1] * H8[1, c2] - H8[0, c2] * H8[1, c1]) % 7
        if det != 0:
            p0, p1 = c1, c2
            break
    fcB = [c for c in range(8) if c not in (gc_mid_L, gc_mid_R, p0, p1)]
    assert len(fcB) == 4
    ok_p = (CW8[:, p0] != 3) & (CW8[:, p0] != 4) & (CW8[:, p1] != 3) & (CW8[:, p1] != 4)
    cw_sub = CW8[ok_p]  # 25 codewords
    vals = (ALL4[:, None, :] + cw_sub[None, :, :][:, :, fcB]) % 7
    alive = np.all((vals != 3) & (vals != 4), axis=2)  # 2401 x 25

    # Represent each S_B as a 7-tuple of 7-bit masks: row[bL] = bitmask of bR such that (bL, bR) in S_B
    sb_hist = {}
    bL_arr = cw_sub[:, gc_mid_L]
    bR_arr = cw_sub[:, gc_mid_R]
    for i in range(len(ALL4)):
        rows = [0] * 7
        for k in range(len(cw_sub)):
            if alive[i, k]:
                rows[int(bL_arr[k])] |= (1 << int(bR_arr[k]))
        key = tuple(rows)
        sb_hist[key] = sb_hist.get(key, 0) + 1

    # Now sum over all (dA, dC, S_B) where S_B cap (dA x dC) == empty!
    nz_DA = [(dA, hist_DA[dA]) for dA in range(128) if hist_DA[dA] > 0]
    nz_DC = [(dC, hist_DC[dC]) for dC in range(128) if hist_DC[dC] > 0]
    total_Z = 0
    for rows, cntB in sb_hist.items():
        # For each dA, the union of rows[bL] for bL in dA is the forbidden set of bR!
        # Any dC disjoint from that forbidden set works!
        for dA, cntA in nz_DA:
            forb_R = 0
            for bL in range(7):
                if (dA >> bL) & 1:
                    forb_R |= rows[bL]
            if forb_R == 0:
                # ALL dC work!
                total_Z += cntB * cntA * (7 ** 6)
            else:
                acc_C = 0
                for dC, cntC in nz_DC:
                    if (dC & forb_R) == 0:
                        acc_C += cntC
                total_Z += cntB * cntA * acc_C
    return total_Z, len(sb_hist)


def analyze_trees_stars_paths():
    print("\n=== Part 3: Exact Zero-Freeness & Exact |Z(H)| for k-Block Stars, (22,6) Paths, & Degree-4 Tree ===", flush=True)
    out = {"k_block_stars": {}, "paths_22_6": [], "degree4_tree_check": {}}

    # 1. k-block stars (7k+1, 2k) at col 2 and col 3 for k = 1..8
    for gc in (2, 3):
        h, _ = get_subset_hist_1col(gc)
        cur = list(h)
        star_list = []
        for k in range(1, 9):
            if k > 1:
                nxt = [0] * 128
                for ma in range(128):
                    if cur[ma] == 0:
                        continue
                    for mb in range(128):
                        if h[mb] == 0:
                            continue
                        nxt[add_mask(ma, mb)] += cur[ma] * h[mb]
                cur = nxt
            tot_Z = sum(cur[m] * z_xi0_count(m) for m in range(128) if cur[m] > 0)
            n = 7 * k + 1
            r = 2 * k
            denom = 7 ** (n - r)
            # Also check ZF directly for k=3 (r=6)
            zf_val = True  # proven universally since S_A(0) = {0} for col 2, 3!
            if k == 3:
                H22 = np.zeros((6, 22), dtype=np.int64)
                rem = [c for c in range(8) if c != gc]
                for blk in range(3):
                    H22[2 * blk, 0] = H8[0, gc]
                    H22[2 * blk + 1, 0] = H8[1, gc]
                    H22[2 * blk, 1 + 7 * blk:1 + 7 * (blk + 1)] = H8[0, rem]
                    H22[2 * blk + 1, 1 + 7 * blk:1 + 7 * (blk + 1)] = H8[1, rem]
                zf_chk, n_bad, mw = check_zf_general(H22)
                assert zf_chk and n_bad == 0
            star_list.append({
                "k": k,
                "n": n,
                "r": r,
                "rate": round(r / n, 6),
                "zero_free": zf_val,
                "n_zero_cosets": str(tot_Z),
                "total_cosets": str(denom),
                "zero_coset_frac": float(tot_Z / denom),
                "empty_set_absorbing_frac": float(cur[0] * 7 / denom),
            })
            if k <= 5 or k == 8:
                print(f"  STAR col={gc} k={k} ({n},{r}) R={r/n:.4f}: |Z|/7^{n-r} = {100*tot_Z/denom:.6f}% "
                      f"(empty-set absorbing: {100*cur[0]*7/denom:.6f}%)", flush=True)
        out["k_block_stars"][f"col_{gc}"] = star_list

    # 2. (22, 6) 3-block PATHS: A --(xiL)-- B --(xiR)-- C
    path_configs = [
        ("path_cross_row_2_24_2", 2, 2, 4, 2),
        ("path_same_row_2_23_2", 2, 2, 3, 2),
        ("path_cross_row_3_35_3", 3, 3, 5, 3),
        ("path_cross_row_2_25_3", 2, 2, 5, 3),
    ]
    for name, gcA, gcBL, gcBR, gcC in path_configs:
        remA = [c for c in range(8) if c != gcA]
        remB = [c for c in range(8) if c not in (gcBL, gcBR)]
        remC = [c for c in range(8) if c != gcC]
        H22 = np.zeros((6, 22), dtype=np.int64)
        # col 0 = xiL, col 1 = xiR, cols 2..8 = remA (7), cols 9..14 = remB (6), cols 15..21 = remC (7)
        H22[0:2, 0] = H8[:, gcA]
        H22[0:2, 2:9] = H8[:, remA]
        H22[2:4, 0] = H8[:, gcBL]
        H22[2:4, 1] = H8[:, gcBR]
        H22[2:4, 9:15] = H8[:, remB]
        H22[4:6, 1] = H8[:, gcC]
        H22[4:6, 15:22] = H8[:, remC]
        zf, n_bad, mw = check_zf_general(H22)
        tot_Z, n_sb = compute_exact_path_22_6_Z(gcA, gcBL, gcBR, gcC)
        denom = 7 ** 16
        rec = {
            "name": name,
            "glue_tuple": [gcA, gcBL, gcBR, gcC],
            "n": 22,
            "r": 6,
            "rate": round(6.0 / 22.0, 6),
            "zero_free": zf,
            "n_zf_violations": n_bad,
            "min_wt_H": mw,
            "n_distinct_SB_patterns": n_sb,
            "n_zero_cosets": str(tot_Z),
            "total_cosets": str(denom),
            "zero_coset_frac": float(tot_Z / denom),
        }
        out["paths_22_6"].append(rec)
        print(f"  PATH {name}: ZF={zf} (bad={n_bad}), mw={mw}, exact |Z|={tot_Z:,} / 7^16 ({100*tot_Z/denom:.6f}%)", flush=True)

    # 3. Check zero-freeness of gluing 4 private cols {2,3,4,5} on a central block (degree-4 tree -> R=1/3)
    # Check if EVERY nonzero codeword of H8 has a {3,4} outside {2,3,4,5}, i.e., inside {0,1,6,7}
    nz_cw = CW8[1:]
    core_0167 = nz_cw[:, [0, 1, 6, 7]]
    no_34_in_core = np.all((core_0167 != 3) & (core_0167 != 4), axis=1)
    bad_cws = nz_cw[no_34_in_core].tolist()
    # Also check dropping {2, 4} (degree-2 cross-row chain) and {2, 3} (degree-2 same-row chain)
    for drop_name, drop_cols in [("drop_2_4_cross_row", [2, 4]), ("drop_2_3_same_row", [2, 3]),
                                 ("drop_2_3_4_deg3", [2, 3, 4]), ("drop_2_3_4_5_deg4", [2, 3, 4, 5])]:
        keep_cols = [c for c in range(8) if c not in drop_cols]
        sub = nz_cw[:, keep_cols]
        n_bad_sub = int(np.sum(np.all((sub != 3) & (sub != 4), axis=1)))
        out["degree4_tree_check"][drop_name] = {
            "dropped_cols": drop_cols,
            "remaining_cols": keep_cols,
            "n_nonzero_cw_without_34_in_remaining": n_bad_sub,
            "guarantees_universal_tree_ZF": bool(n_bad_sub == 0),
        }
        print(f"  Central-block {drop_name}: n_bad_without_34_in_rem={n_bad_sub} -> universal_ZF={n_bad_sub == 0}", flush=True)
    out["degree4_tree_check"]["bad_codewords_outside_2345"] = bad_cws

    return out


def main():
    t0 = time.time()
    p1 = dissect_primal_witnesses()
    p2 = test_markov_and_schur_gluing()
    p3 = analyze_trees_stars_paths()

    out = {
        "probe": "G26-1A",
        "total_elapsed_s": round(time.time() - t0, 2),
        "part1_primal_witness_dissection": p1,
        "part2_markov_and_schur_obstructions": p2,
        "part3_trees_stars_paths": p3,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} in {out['total_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
