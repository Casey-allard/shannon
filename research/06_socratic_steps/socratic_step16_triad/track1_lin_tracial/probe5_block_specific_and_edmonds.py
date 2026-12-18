r"""Track 1 — Probe 5:
  Part 1: Block-Specific (u_i, v_i)-Adapted Per-Layer Product Dual:
            y_gamma(x) = prod_{i=1}^t phi_i^{(gamma)}(x_i)   (only ~44*t params!)
          on ALL 4 worst r=6 DenseV shears (testing whether adapting phi_i^{(gamma)} to u_i unlocks
          the exponential beat that symmetric phi^{(gamma)} missed in Probe 4!).
  Part 2: Exact Anatomy of the Edmonds-Swapped r=6 DenseV Cuts from Probe 4 (why did E_neg jump
          from 1.147 -> 1.775 and HubDir/F0^6 crash from 0.891 -> 0.644?! Check wt3, n_sub42, R2,
          exact CoreLP, and distance from M_H5^3!).
  Part 3: Exhaustive/Deep Census of MAX B_3 size m_3 across 40 r=6 DenseV shears (all 4 B_bad vectors),
          checking whether m_3 >= 3 or m_3 >= 4 EVER occurs on r=6 DenseV!
"""

from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial")
TRACK1_S14 = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
sys.path.insert(0, str(TRACK1_S14))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0
TH7 = 7.0 / VBAR7
F0 = TH7 * TH7 / 7.0
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
U1 = (1.0 + 2.0 * BETA0 * COS7[1]) / VBAR7
U2 = (1.0 + 2.0 * BETA0 * COS7[2]) / VBAR7
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)
M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)


def is_ef_2blk(M: np.ndarray) -> bool:
    r = M.shape[0]
    B = np.array(list(product([-1, 0, 1], repeat=r)), dtype=np.int64)
    B = B[np.any(B != 0, axis=1)]
    A = (-B @ M.T) % Q
    return not bool(np.any(np.all((A == 0) | (A == 1) | (A == 6), axis=1)))


def test_block_specific_product_dual(M: np.ndarray, u: np.ndarray, vb: tuple[int, int], lab: str):
    """Optimize y_g(x) = alpha_g * prod_{i=1}^t phi_i^{(g)}(x_i) where EACH block i has its own template!
    Also allow a RANK-K sum of block-products (K=1, 2) on each layer to test exact conditional rank!
    """
    r = M.shape[0]
    t = r // 2
    data = build_soft_tile_and_core(M)
    N = data["N"]
    coords = data["coords"]
    Z_mask = data["Z_mask"]
    gam = (coords @ u) % Q

    pts2 = np.array(list(product(range(Q), repeat=2)), dtype=np.int64)
    neg2 = ((-pts2) % Q) @ np.array([Q, 1], dtype=np.int64)
    va = np.array(vb, dtype=np.int64)
    masks = {}
    for g in range(Q):
        c = (g * va) % Q
        y2 = (pts2 @ M_H5 + c) % Q
        v4 = np.hstack([pts2, y2])
        masks[g] = np.all((v4 != 3) & (v4 != 4), axis=1)

    g0_pairs = [i for i in range(1, 49) if masks[0][i] and i < int(neg2[i])]
    g_idx = {0: g0_pairs}
    for g in [1, 2, 3]:
        g_idx[g] = [i for i in range(49) if masks[g][i]]

    # Per-block parameter layout: block bi in 0..t-1 gets its own parameters for g=0,1,2,3!
    # Note: for g=0, M_tab[bi, 0, 0] = 1.0 fixed (so y(0) = 1 automatically!).
    offsets = {}
    cur = 0
    for bi in range(t):
        for g in [0, 1, 2, 3]:
            offsets[(bi, g)] = (cur, cur + len(g_idx[g]))
            cur += len(g_idx[g])
    n_params = cur

    core_idx = data["core_idx"]
    core_coords = coords[core_idx]
    core_gam = gam[core_idx]
    core_blocks = np.zeros((len(core_idx), t), dtype=np.int64)
    for bi in range(t):
        core_blocks[:, bi] = core_coords[:, 2 * bi] * Q + core_coords[:, 2 * bi + 1]
    core_w = data["core_w"]

    def unpack_m(theta):
        M_tab = np.zeros((t, 7, 49), dtype=np.float64)
        for bi in range(t):
            M_tab[bi, 0, 0] = 1.0
            s0, _ = offsets[(bi, 0)]
            for k_i, idx2 in enumerate(g_idx[0]):
                M_tab[bi, 0, idx2] = theta[s0 + k_i]
                M_tab[bi, 0, neg2[idx2]] = theta[s0 + k_i]
            for g in [1, 2, 3]:
                sg, _ = offsets[(bi, g)]
                for k_i, idx2 in enumerate(g_idx[g]):
                    M_tab[bi, g, idx2] = theta[sg + k_i]
                    M_tab[bi, Q - g, neg2[idx2]] = theta[sg + k_i]
        return M_tab

    def eval_y_and_psi(theta):
        M_tab = unpack_m(theta)
        vals = np.empty((len(core_idx), t), dtype=np.float64)
        for bi in range(t):
            vals[:, bi] = M_tab[bi, core_gam, core_blocks[:, bi]]
        m_prod = np.prod(vals, axis=1)
        y_core = core_w * m_prod
        y_full = np.zeros(N, dtype=np.float64)
        y_full[0] = 1.0
        y_full[core_idx] = y_core
        psi = np.fft.ifftn(y_full.reshape((Q,) * r)).real.ravel() * N
        return y_core, psi, vals

    best_cert = F0**r
    best_th = np.ones(n_params)
    # Try 2 starts: all-ones (exact feasible soft tile!) and slightly shrunk (0.85)
    for init_scale in [1.0, 0.7]:
        theta = np.full(n_params, init_scale, dtype=np.float64)
        for pen in [20.0, 200.0, 2000.0, 20000.0, 100000.0]:
            def obj_grad(th):
                y_core, psi, vals = eval_y_and_psi(th)
                obj_val = 1.0 + float(np.sum(y_core))
                viol = np.maximum(0.0, psi[Z_mask])
                loss = obj_val + 0.5 * pen * float(np.sum(viol * viol))

                viol_full = np.zeros(N, dtype=np.float64)
                viol_full[Z_mask] = pen * viol
                g_y_full = np.fft.ifftn(viol_full.reshape((Q,) * r)).real.ravel() * N
                g_y_core = 1.0 + g_y_full[core_idx]

                grad_th = np.zeros(n_params, dtype=np.float64)
                for bi in range(t):
                    other = np.ones(len(core_idx), dtype=np.float64)
                    for bj in range(t):
                        if bj != bi:
                            other *= vals[:, bj]
                    contrib = g_y_core * core_w * other
                    grad_M_bi = np.zeros((7, 49), dtype=np.float64)
                    np.add.at(grad_M_bi, (core_gam, core_blocks[:, bi]), contrib)
                    s0, _ = offsets[(bi, 0)]
                    for k_i, idx2 in enumerate(g_idx[0]):
                        grad_th[s0 + k_i] = grad_M_bi[0, idx2] + grad_M_bi[0, neg2[idx2]]
                    for g in [1, 2, 3]:
                        sg, _ = offsets[(bi, g)]
                        for k_i, idx2 in enumerate(g_idx[g]):
                            grad_th[sg + k_i] = grad_M_bi[g, idx2] + grad_M_bi[Q - g, neg2[idx2]]
                return loss, grad_th

            opt = minimize(
                obj_grad, theta, jac=True, method="L-BFGS-B",
                bounds=[(0.0, 50.0)] * n_params,
                options={"maxiter": 500, "ftol": 1e-14, "gtol": 1e-10},
            )
            theta = opt.x
            y_c, psi_c, _ = eval_y_and_psi(theta)
            max_v = max(0.0, float(np.max(psi_c[Z_mask])))
            if max_v < 0.999:
                cert_val = 1.0 + float(np.sum(y_c)) / (1.0 - max_v)
                if cert_val < best_cert:
                    best_cert = cert_val
                    best_th = theta.copy()

    y_c, psi_c, _ = eval_y_and_psi(best_th)
    max_v = max(0.0, float(np.max(psi_c[Z_mask])))
    print(
        f"  {lab:18s} (n_params={n_params:3d}/{len(core_idx)//2:4d} pairs): "
        f"CERTIFIED = {best_cert:8.5f} ({best_cert/F0**r:.5f} F0^{r}, rt={(best_cert/F0**r)**(1/r):.5f}) | max_viol={max_v:.2e}",
        flush=True,
    )
    return {
        "n_params": n_params, "cert_val": best_cert, "ratio_F0r": best_cert / (F0**r),
        "rt": (best_cert / (F0**r)) ** (1.0 / r), "max_viol": max_v,
    }


def part1_block_specific():
    print("=== PART 1: BLOCK-SPECIFIC (u_i, v_i)-ADAPTED PER-LAYER PRODUCT DUAL ON r=6 DenseV ===", flush=True)
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)
    out = {}
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        M = (M0_6 + np.outer(u, v)) % Q
        out[vb_str] = test_block_specific_product_dual(M, u, vb, f"r6_min_{vb_str}")
    return out


def analyze_dual_subcodes(H_S: np.ndarray):
    """Check wt3 patterns ([1,1,3], [1,1,2], [1,2,3]), R2, coloop, and exact weight-3 count of V_S!"""
    r, m = H_S.shape
    coords = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
    V_S = (coords @ H_S) % Q
    wt = np.sum(V_S != 0, axis=1)
    wt_counts = {int(k): int(np.sum(wt == k)) // 6 for k in range(1, 5)}  # projective lines!
    # Check specific wt3 patterns in V_S (up to sign and mult!)
    wt3_vecs = V_S[wt == 3]
    # Canonicalize each nonzero entry modulo +-1, sort, take projective orbit min
    pat_counts = {"[1,1,1]": 0, "[1,1,2]": 0, "[1,1,3]": 0, "[1,2,3]": 0}
    seen = set()
    for row in wt3_vecs:
        nz = row[row != 0]
        # normalize first nonzero to 1
        inv = pow(int(nz[0]), Q - 2, Q)
        row_n = tuple(int((x * inv) % Q) for x in row)
        if row_n in seen:
            continue
        seen.add(row_n)
        # Classify projective pattern of 3 nonzero entries up to F_7^* scaling and sign
        best_p = None
        for t in range(1, Q):
            vals = sorted(min(int((t * x) % Q), Q - int((t * x) % Q)) for x in nz)
            tup = tuple(vals)
            if best_p is None or tup < best_p:
                best_p = tup
        key = f"[{best_p[0]},{best_p[1]},{best_p[2]}]"
        pat_counts[key] = pat_counts.get(key, 0) + 1

    ok = np.all((V_S != 3) & (V_S != 4), axis=1)
    ok[0] = False
    w = np.prod(MU_HAT[V_S[ok]], axis=1)
    R2 = float(np.sum(w * w))
    return {"proj_wt1_4": wt_counts, "wt3_pats": pat_counts, "R2": R2}


def part2_and_3_edmonds_anatomy_and_m3_census():
    print("\n=== PART 2: EXACT ANATOMY OF EDMONDS-SWAPPED r=6 DenseV CUTS ===", flush=True)
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)
    with open(OUT_DIR / "probe4_densev_product_dual_out.json") as f:
        p4 = json.load(f)

    coords = np.array(list(product(range(Q), repeat=6)), dtype=np.int64)
    pows = Q ** np.arange(5, -1, -1, dtype=np.int64)
    neg_idx = ((-coords) % Q) @ pows
    N = Q**6

    anat_out = {}
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        M = (M0_6 + np.outer(u, v)) % Q
        H_orig = np.hstack([np.eye(6, dtype=np.int64), M]) % Q
        a_orig = analyze_dual_subcodes(H_orig)

        # Reconstruct the exact same B3 + Edmonds cut from Probe 4
        data = build_soft_tile_and_core(M)
        Z_mask = data["Z_mask"]
        pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
        rng = np.random.default_rng(1699 + vb[1])
        best_B3 = []
        for _ in range(1500):
            cur = [coords[int(rng.choice(pos_z))].copy()]
            cands = pos_z.copy()
            while len(cands) > 0 and len(cur) < 4:
                combs = np.array(list(product([-1, 0, 1], repeat=len(cur))), dtype=np.int64) @ np.array(cur) % Q
                cand_pts = coords[cands]
                ok = np.ones(len(cands), dtype=bool)
                for cmb in combs:
                    ok &= Z_mask[((cand_pts + cmb) % Q) @ pows]
                    if not np.any(ok):
                        break
                cands = cands[ok]
                if len(cands) == 0:
                    break
                cur.append(coords[int(rng.choice(cands))].copy())
            if len(cur) > len(best_B3):
                best_B3 = cur
                if len(best_B3) >= 3:
                    break
        B3 = np.column_stack(best_B3)
        H = np.hstack([np.eye(6, dtype=np.int64), M, B3]) % Q
        drop = p4["part3_edmonds_r6"][vb_str]["drop"]
        S = [c for c in range(H.shape[1]) if c not in drop]
        H_S = H[:, S]
        a_edm = analyze_dual_subcodes(H_S)
        # Check exact CLARABEL CoreLP on H_S!
        V_S = (coords @ H_S) % Q
        ok_S = np.all((V_S != 3) & (V_S != 4), axis=1)
        wS = np.zeros(N, dtype=np.float64)
        wS[ok_S] = np.prod(MU_HAT[V_S[ok_S]], axis=1)
        f0_S = np.fft.ifftn(wS.reshape((Q,) * 6)).real.ravel()
        Z_S = f0_S < 1e-10 / N
        ok_S[0] = False
        ci_S = np.where(ok_S)[0]
        pos_zS = np.array([i for i in range(1, N) if Z_S[i] and i < int(neg_idx[i])], dtype=np.int64)
        pos_cmS = np.array([int(i) < int(neg_idx[int(i)]) for i in ci_S], dtype=bool)
        pos_ciS = ci_S[pos_cmS]
        C_S = 2.0 * COS7[(coords[pos_ciS] @ coords[pos_zS].T) % Q]
        yS = cp.Variable(len(pos_ciS), nonneg=True)
        cp.Problem(cp.Minimize(1.0 + 2.0 * cp.sum(yS)), [1.0 + C_S.T @ yS <= 0.0]).solve(solver=cp.CLARABEL)
        thp_S = float(1.0 + 2.0 * np.sum(yS.value))
        print(
            f"  v={vb_str}^3:\n"
            f"    ORIG: R2={a_orig['R2']:.4f}, wt1..4={a_orig['proj_wt1_4']}, wt3_pats={a_orig['wt3_pats']}\n"
            f"    EDMS: R2={a_edm['R2']:.4f}, wt1..4={a_edm['proj_wt1_4']}, wt3_pats={a_edm['wt3_pats']} | "
            f"EXACT th'_Core={thp_S:.5f} ({thp_S/F0**6:.4f} F0^6, vs vbar^3={VBAR7**3:.4f})",
            flush=True,
        )
        anat_out[vb_str] = {"orig": a_orig, "edm": a_edm, "edm_thp_core": thp_S, "edm_ratio_F06": thp_S / F0**6}

    print("\n=== PART 3: MAX B_3 SIZE m_3 CENSUS ACROSS 40 RANDOM r=6 DenseV SHEARS (ALL 4 B_bad) ===", flush=True)
    rng_c = np.random.default_rng(16999)
    census_m3 = {}
    for vb in [(1, 3), (1, 4), (1, 5), (1, 6)]:
        v = np.array(list(vb) * 3, dtype=np.int64)
        hist = {}
        tested = 0
        for _ in range(400):
            u = rng_c.integers(1, Q, size=6)
            M = (M0_6 + np.outer(u, v)) % Q
            if gf7_rank_and_rref(M)[0] < 6 or not is_ef_2blk(M):
                continue
            tested += 1
            data = build_soft_tile_and_core(M)
            Z_mask = data["Z_mask"]
            pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
            # Check if ANY 3-col B_3 exists: 400 randomized greedy trials
            best_k = 0
            for _t in range(300):
                if len(pos_z) == 0:
                    break
                cur = [coords[int(rng_c.choice(pos_z))].copy()]
                cands = pos_z.copy()
                while len(cands) > 0 and len(cur) < 4:
                    combs = np.array(list(product([-1, 0, 1], repeat=len(cur))), dtype=np.int64) @ np.array(cur) % Q
                    cand_pts = coords[cands]
                    ok = np.ones(len(cands), dtype=bool)
                    for cmb in combs:
                        ok &= Z_mask[((cand_pts + cmb) % Q) @ pows]
                        if not np.any(ok):
                            break
                    cands = cands[ok]
                    if len(cands) == 0:
                        break
                    cur.append(coords[int(rng_c.choice(cands))].copy())
                if len(cur) > best_k:
                    best_k = len(cur)
                if best_k >= 4:
                    break
            hist[best_k] = hist.get(best_k, 0) + 1
            if tested >= 10:
                break
        print(f"  v={vb}^3 ({tested} EF shears): max m_3 histogram = {dict(sorted(hist.items()))}", flush=True)
        census_m3[str(vb)] = hist
    return anat_out, census_m3


def main():
    p1 = part1_block_specific()
    p2, p3 = part2_and_3_edmonds_anatomy_and_m3_census()
    with open(OUT_DIR / "probe5_block_specific_and_edmonds_out.json", "w") as f:
        json.dump({"part1_block_specific": p1, "part2_edmonds_anat": p2, "part3_m3_census": p3}, f, indent=2)
    print("\nSaved probe5_block_specific_and_edmonds_out.json")


if __name__ == "__main__":
    main()
