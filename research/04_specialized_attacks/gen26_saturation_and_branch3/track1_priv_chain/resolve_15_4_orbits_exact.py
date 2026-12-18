#!/usr/bin/env python3
"""
Gen 26 Track 1 — Part 4 Exact Resolution of Remaining (15, 4) Single-Private Orbits:
H_{15,4}^{priv_glue}(2, 3), (2, 6), and (3, 6).
Uses FISTA warm-start column generation followed by exact active-set Lawson-Hanson nnls()
column generation, then updates probeG26_1B_out.json in place.
"""

import base64
import itertools
import json
import os
import time
import zlib
import numpy as np
from scipy import sparse
from scipy.optimize import nnls

TRACK_DIR = "/home/callard/shannon/research/04_specialized_attacks/gen26_saturation_and_branch3/track1_priv_chain"
OUT_JSON = os.path.join(TRACK_DIR, "probeG26_1B_out.json")

C3 = float(np.cos(6.0 * np.pi / 7.0))
ALPHA1 = -1.0 / (2.0 * C3)
TH7 = 7.0 * (-C3) / (1.0 - C3)
W7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
F7_MIN_ALIVE = float(1.0 + 2.0 * ALPHA1 * np.cos(4.0 * np.pi / 7.0))

H8 = np.array([
    [1, 2, 1, 2, 0, 0, 3, 0],
    [1, 2, 0, 0, 1, 2, 0, 3],
], dtype=np.int64)
U5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
ST5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
ALL5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)


def build_h8_block(glue_col):
    p0_col = 6 if glue_col != 6 else 2
    p1_col = 7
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
    return out


def fista_nnls(A, b, alpha0, n_steps=160):
    v = np.ones(A.shape[1], dtype=np.float64)
    v /= np.linalg.norm(v)
    for _ in range(6):
        v = A.T @ (A @ v)
        nv = np.linalg.norm(v)
        if nv < 1e-15:
            break
        v /= nv
    L = float(np.dot(A @ v, A @ v)) * 1.05 + 1e-12
    invL = 1.0 / L
    x = alpha0.copy()
    y = x.copy()
    t = 1.0
    for _ in range(n_steps):
        g = A.T @ (A @ y - b)
        x_new = np.maximum(0.0, y - invL * g)
        if np.dot(y - x_new, x_new - x) > 0:
            t = 1.0
            y = x_new.copy()
        else:
            t_new = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
            y = x_new + ((t - 1.0) / t_new) * (x_new - x)
            t = t_new
        x = x_new
    return x


def solve_orbit_15(ca, cb, blocks):
    t0 = time.time()
    lovasz_psi0 = (7 ** 11) / (TH7 ** 15)
    psi_min_nz = (F7_MIN_ALIVE ** 15) / (7 ** 4)
    ba, bb = blocks[ca], blocks[cb]
    E0A, _, Phi0A = ba[0]
    E1A, _, Phi1A = ba[1]
    E0B, _, Phi0B = bb[0]
    E1B, _, Phi1B = bb[1]
    n0A, n1A, n0B, n1B = len(E0A), len(E1A), len(E0B), len(E1B)
    n_edges = n0A * n0B - 1 + 2 * n1A * n1B

    E0A_idx = {tuple(int(x) for x in e): i for i, e in enumerate(E0A)}
    ng0A = [E0A_idx[tuple((-int(x)) % 7 for x in e)] for e in E0A]
    E0B_idx = {tuple(int(x) for x in e): i for i, e in enumerate(E0B)}
    ng0B = [E0B_idx[tuple((-int(x)) % 7 for x in e)] for e in E0B]

    orb0 = {}
    for i in range(n0A):
        for j in range(n0B):
            if i == 0 and j == 0:
                continue
            k = min((i, j), (ng0A[i], ng0B[j]))
            orb0.setdefault(k, []).append((i, j))
    orb1 = {(i, j): [(i, j)] for i in range(n1A) for j in range(n1B)}
    orb0_l = [orb0[k] for k in sorted(orb0.keys())]
    orb1_l = [orb1[k] for k in sorted(orb1.keys())]
    m0, m1 = len(orb0_l), len(orb1_l)
    m_tot = m0 + m1

    map0 = np.full((n0A, n0B), -1, dtype=np.int32)
    c0 = np.zeros(m_tot, dtype=np.float64)
    for k, pairs in enumerate(orb0_l):
        c0[k] = len(pairs)
        for i, j in pairs:
            map0[i, j] = k
    map1 = np.full((n1A, n1B), -1, dtype=np.int32)
    for k, pairs in enumerate(orb1_l):
        c0[m0 + k] = 2.0 * len(pairs)
        for i, j in pairs:
            map1[i, j] = m0 + k

    nz0 = np.nonzero(map0.ravel() >= 0)[0]
    S0 = sparse.csr_matrix((np.ones(len(nz0)), (map0.ravel()[nz0], nz0)), shape=(m0, n0A * n0B))
    S1 = sparse.csr_matrix((np.ones(n1A * n1B), (map1.ravel() - m0, np.arange(n1A * n1B))), shape=(m1, n1A * n1B))

    F0A = np.exp(-2j * np.pi * ((ALL5 @ E0A.T) % 7) / 7.0)
    F1A = np.exp(-2j * np.pi * ((ALL5 @ E1A.T) % 7) / 7.0)
    F0B = np.exp(-2j * np.pi * ((ALL5 @ E0B.T) % 7) / 7.0)
    F1B = np.exp(-2j * np.pi * ((ALL5 @ E1B.T) % 7) / 7.0)

    z_xi0, z_i, z_j = [], [], []
    for i0 in range(0, 7 ** 5, 500):
        i1 = min(7 ** 5, i0 + 500)
        P0 = np.outer(Phi0A[i0:i1], Phi0B)
        P1 = np.outer(Phi1A[i0:i1], Phi1B)
        for xi0 in range(4):
            psi = P0 + (2.0 / ALPHA1) * np.real(W7[xi0] * P1)
            ii, jj = np.nonzero(psi <= 1e-12)
            if len(ii):
                z_xi0.append(np.full(len(ii), xi0, dtype=np.int8))
                z_i.append((ii + i0).astype(np.int32))
                z_j.append(jj.astype(np.int32))
    z_xi0 = np.concatenate(z_xi0)
    z_i = np.concatenate(z_i)
    z_j = np.concatenate(z_j)

    def vec_for_cosets(xi0_arr, i_arr, j_arr):
        K = len(xi0_arr)
        M0 = np.real(F0A[i_arr][:, :, None] * F0B[j_arr][:, None, :]).reshape(K, n0A * n0B)
        w = W7[xi0_arr][:, None, None]
        M1 = (2.0 * np.real(w * (F1A[i_arr][:, :, None] * F1B[j_arr][:, None, :]))).reshape(K, n1A * n1B)
        return np.vstack([S0 @ M0.T, S1 @ M1.T])

    def eval_dpsi_z_subset(x_raw, idx_sub):
        D0 = np.zeros((n0A, n0B), dtype=np.float64)
        for k, pairs in enumerate(orb0_l):
            v = x_raw[k]
            for a, b in pairs:
                D0[a, b] = v
        D1 = np.zeros((n1A, n1B), dtype=np.float64)
        for k, pairs in enumerate(orb1_l):
            v = x_raw[m0 + k]
            for a, b in pairs:
                D1[a, b] = v
        A0 = F0A @ D0
        A1 = F1A @ D1
        dpsi_z = np.empty(len(idx_sub), dtype=np.float64)
        CH = 200000
        for s in range(0, len(idx_sub), CH):
            e = min(len(idx_sub), s + CH)
            sl = idx_sub[s:e]
            ii, jj, xx = z_i[sl], z_j[sl], z_xi0[sl]
            dpsi_z[s:e] = np.sum(A0[ii] * F0B[jj], axis=1).real + 2.0 * np.real(W7[xx] * np.sum(A1[ii] * F1B[jj], axis=1))
        return dpsi_z

    def eval_dpsi_z(x_raw):
        return eval_dpsi_z_subset(x_raw, np.arange(len(z_xi0), dtype=np.int32))

    inv_sq = 1.0 / np.sqrt(c0)
    target = c0 * inv_sq
    rng = np.random.default_rng(2026 + 10 * ca + cb)

    # Phase 1: Fast FISTA warm-start CG with 300K batch pricing (~1.5s/iter!)
    BATCH_SZ = 300000
    init_sel = rng.choice(len(z_xi0), size=4200, replace=False)
    V_init = -vec_for_cosets(z_xi0[init_sel], z_i[init_sel], z_j[init_sel]) * inv_sq[:, None]
    norms = np.linalg.norm(V_init, axis=0)
    kn = norms > 1e-12
    A_cols = V_init[:, kn] / norms[kn]
    col_ids = init_sel[kn]
    col_norms = norms[kn]
    alpha = fista_nnls(A_cols, target, np.zeros(A_cols.shape[1]), n_steps=140)
    r = target - A_cols @ alpha

    n_fista_iters = 55 if (ca, cb) == (2, 3) else 80
    for it in range(1, n_fista_iters + 1):
        x_raw = r * inv_sq
        batch_ids = rng.integers(0, len(z_xi0), size=BATCH_SZ, dtype=np.int32)
        dpsi_b = eval_dpsi_z_subset(x_raw, batch_ids)
        min_z = float(dpsi_b.min())
        dpsi0 = float(c0 @ x_raw)
        rnorm = float(np.linalg.norm(r))
        if it in (1, 10, 20, 35, 55, 80) or rnorm < 0.08 or min_z > -1e-6:
            print(f"  ({ca},{cb}) FISTA it={it:2d} cols={A_cols.shape[1]} rnorm={rnorm:.5f} dpsi0={dpsi0:.5f} min_b={min_z:.4e} ({time.time()-t0:.1f}s)", flush=True)
        if rnorm < 0.08 or (min_z > -1e-6 and dpsi0 > 1e-5):
            break
        if A_cols.shape[1] > 4800:
            keep = alpha > 1e-13
            A_cols, alpha, col_ids, col_norms = A_cols[:, keep], alpha[keep], col_ids[keep], col_norms[keep]
        neg_local = np.nonzero(dpsi_b < -1e-12)[0]
        if len(neg_local) == 0:
            break
        k_top = min(250, len(neg_local))
        top_local = neg_local[np.argpartition(dpsi_b[neg_local], k_top - 1)[:k_top]] if len(neg_local) > k_top else neg_local
        if len(neg_local) > k_top + 100:
            add_local = np.unique(np.concatenate([top_local, rng.choice(neg_local, size=100, replace=False)]))
        else:
            add_local = top_local
        add_idx = np.unique(batch_ids[add_local])
        V_new = -vec_for_cosets(z_xi0[add_idx], z_i[add_idx], z_j[add_idx]) * inv_sq[:, None]
        nn = np.linalg.norm(V_new, axis=0)
        kn = nn > 1e-12
        A_cols = np.hstack([A_cols, V_new[:, kn] / nn[kn]])
        col_ids = np.concatenate([col_ids, add_idx[kn]])
        col_norms = np.concatenate([col_norms, nn[kn]])
        alpha = np.concatenate([alpha, np.zeros(int(np.sum(kn)))])
        alpha = fista_nnls(A_cols, target, alpha, n_steps=140)
        r = target - A_cols @ alpha

    # Phase 2: Exact Lawson-Hanson nnls() active-set CG polish!
    keep = alpha > 1e-13
    A_cols, col_ids, col_norms = A_cols[:, keep], col_ids[keep], col_norms[keep]
    verdict = "UNRESOLVED"
    alpha_ex = None
    rnorm_ex = 1e9
    min_z = -1e9
    dpsi0 = 0.0
    x_raw_final = None

    for it in range(1, 10):
        alpha_ex, rnorm_ex = nnls(A_cols, target)
        r = target - A_cols @ alpha_ex
        x_raw = r * inv_sq
        dpsi0 = float(c0 @ x_raw)
        if rnorm_ex < 1e-10:
            verdict = "EXACT_SATURATION"
            print(f"  ({ca},{cb}) EXACT-NNLS it={it:2d}: rnorm={rnorm_ex:.3e} -> EXACT_SATURATION ({time.time()-t0:.1f}s)!", flush=True)
            break
        # Batch price first; only do full 10.77M scan if batch min_z > -1e-4!
        batch_ids = rng.integers(0, len(z_xi0), size=500000, dtype=np.int32)
        dpsi_b = eval_dpsi_z_subset(x_raw, batch_ids)
        min_b = float(dpsi_b.min())
        if min_b > -1e-4:
            dpsi_z = eval_dpsi_z(x_raw)
            min_z = float(dpsi_z.min())
            print(f"  ({ca},{cb}) EXACT-NNLS it={it:2d} [FULL]: cols={A_cols.shape[1]}, nnz={np.sum(alpha_ex>1e-14)}, "
                  f"rnorm={rnorm_ex:.6f}, dpsi0={dpsi0:.6f}, min_z={min_z:.4e} ({time.time()-t0:.1f}s)", flush=True)
            if min_z >= -1e-9 * max(dpsi0, 1e-12) and dpsi0 > 1e-6:
                verdict = "STRICT_CONTRACTION_DUAL"
                x_raw_final = x_raw
                break
            neg_idx = np.nonzero(dpsi_z < -1e-12)[0]
            k_top = min(500, len(neg_idx))
            top_idx = neg_idx[np.argpartition(dpsi_z[neg_idx], k_top - 1)[:k_top]] if len(neg_idx) > k_top else neg_idx
        else:
            min_z = min_b
            print(f"  ({ca},{cb}) EXACT-NNLS it={it:2d} [BATCH]: cols={A_cols.shape[1]}, nnz={np.sum(alpha_ex>1e-14)}, "
                  f"rnorm={rnorm_ex:.6f}, dpsi0={dpsi0:.6f}, min_b={min_b:.4e} ({time.time()-t0:.1f}s)", flush=True)
            neg_local = np.nonzero(dpsi_b < -1e-12)[0]
            k_top = min(500, len(neg_local))
            top_local = neg_local[np.argpartition(dpsi_b[neg_local], k_top - 1)[:k_top]] if len(neg_local) > k_top else neg_local
            top_idx = np.unique(batch_ids[top_local])
        keep = alpha_ex > 1e-14
        A_cols, col_ids, col_norms = A_cols[:, keep], col_ids[keep], col_norms[keep]
        V_new = -vec_for_cosets(z_xi0[top_idx], z_i[top_idx], z_j[top_idx]) * inv_sq[:, None]
        nn = np.linalg.norm(V_new, axis=0)
        kn = nn > 1e-12
        A_cols = np.hstack([A_cols, V_new[:, kn] / nn[kn]])
        col_ids = np.concatenate([col_ids, top_idx[kn]])
        col_norms = np.concatenate([col_norms, nn[kn]])

    rec = {
        "glue_cols": [ca, cb],
        "glue_coeffs": [int(H8[0, ca]), int(H8[0, cb])],
        "n_edges": n_edges,
        "n_orbits": m_tot,
        "verdict": verdict,
        "nnls_rnorm": float(rnorm_ex),
        "elapsed_s": round(time.time() - t0, 2),
    }

    if verdict == "EXACT_SATURATION":
        keep2 = alpha_ex > 1e-15
        w_raw = alpha_ex[keep2] / col_norms[keep2]
        ids_w = col_ids[keep2]
        xi0_w, ia_w, ib_w = z_xi0[ids_w], z_i[ids_w], z_j[ids_w]
        psi0_supp = Phi0A[ia_w] * Phi0B[ib_w] + (2.0 / ALPHA1) * np.real(W7[xi0_w] * Phi1A[ia_w] * Phi1B[ib_w])
        max_psi0_supp = float(np.max(np.abs(psi0_supp)))
        V_raw = vec_for_cosets(xi0_w, ia_w, ib_w)
        orb_vals = (V_raw @ w_raw) / c0
        max_orb_err = float(np.max(np.abs(orb_vals + 1.0)))
        S_sum = float(np.sum(w_raw))
        assert max_psi0_supp < 1e-12 and max_orb_err < 1e-11
        blob = (xi0_w.astype("<u1").tobytes() + ia_w.astype("<u2").tobytes()
                + ib_w.astype("<u2").tobytes() + w_raw.astype("<f8").tobytes())
        rec.update({
            "certified_zero_trust": True,
            "kappa": 1.0,
            "nnz_primal_support": int(len(w_raw)),
            "max_abs_psi0_on_support": max_psi0_supp,
            "max_abs_avg_cos_plus_1": max_orb_err,
            "one_plus_S": 1.0 + S_sum,
            "abs_one_plus_S_minus_psi0": abs(1.0 + S_sum - lovasz_psi0),
            "primal_witness_b85": base64.b85encode(zlib.compress(blob, 9)).decode("ascii"),
        })
        print(f"  ==> ({ca},{cb}) ZERO-TRUST CERTIFIED EXACT_SATURATION! nnz={len(w_raw)}, "
              f"max|Psi0|={max_psi0_supp:.2e}, max|cos+1|={max_orb_err:.2e}", flush=True)
    elif verdict == "STRICT_CONTRACTION_DUAL" and x_raw_final is not None:
        W1 = float(np.sum(c0 * np.abs(x_raw_final)))
        # If min_z is tiny negative (-1e-12) or positive, check
        if min_z > 0.0:
            eps_times_dpsi0 = psi_min_nz * (dpsi0 / W1)
            theta_ub = (7 ** 11) / (lovasz_psi0 + eps_times_dpsi0)
            kappa = theta_ub / (TH7 ** 15)
            rec.update({
                "certified_zero_trust": True,
                "eta_shift": 0.0,
                "dpsi0": dpsi0,
                "min_dpsi_on_all_Z": min_z,
                "W1_norm": W1,
                "theta_ub": theta_ub,
                "kappa": kappa,
                "drop_pct": 100.0 * (1.0 - kappa),
            })
        else:
            rec.update({
                "certified_zero_trust": False,
                "dpsi0": dpsi0,
                "min_dpsi_on_all_Z": min_z,
                "W1_norm": W1,
            })
    else:
        rec.update({"certified_zero_trust": False, "dpsi0": dpsi0, "min_dpsi_on_all_Z": min_z})
    return rec


def main():
    t0 = time.time()
    blocks = {c: build_h8_block(c) for c in (2, 3, 6)}
    res_15 = [solve_orbit_15(ca, cb, blocks) for ca, cb in [(2, 3), (2, 6), (3, 6)]]

    with open(OUT_JSON, "r") as f:
        data = json.load(f)
    data["single_private_15_4_resolution"] = res_15
    data["summary"]["single_private_15_4_resolved"] = {
        f"{r['glue_cols'][0]}_{r['glue_cols'][1]}": r["verdict"] for r in res_15
    }
    data["part4_polish_elapsed_s"] = round(time.time() - t0, 2)
    with open(OUT_JSON, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nUpdated {OUT_JSON} in {data['part4_polish_elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
