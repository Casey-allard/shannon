r"""Track 1 — Probe 7: THE ACID TEST OF VECTOR 1A!
  1. Exact r=8 (5,764,801 vertices!) Block-Specific Per-Layer Product Dual (ONLY 176 params!)
     on BOTH RawDenseV_MH5_4_s1 shears from Step 15 probe7 (incl. #2 where 5.76M-var ADMM stalled at 1.0000!!).
  2. Exact All-t Scaling Test (t = 2, 3, 4; r = 4, 6, 8) on IDENTICAL-BLOCK DenseV u = (u_0, ..., u_0), v = (v_0, ..., v_0)
     using the SAME 44-param symmetric per-layer template phi^{(g)}(x_i) AND testing zero-shot t=3 -> t=4 transfer!
  3. Exact audit of the single wt3([1,1,3]) word seen in Probe 5 Part 2 AND exact check of whether ANY
     DenseV shear M_H5^{oplus 3} + u v^T with u_i != 0 can have wt3 = 0!
"""

from __future__ import annotations

import json
import math
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial")
TRACK1_S14 = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
sys.path.insert(0, str(TRACK1_S14))
from exp1_attack1a_l2l4_tiling_xray import gf7_rank_and_rref
from exp5b_thm14_1_r5_r6_r8 import build_core_and_holes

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


def is_ef_fast(M: np.ndarray) -> bool:
    r = M.shape[0]
    B = np.array(list(product([-1, 0, 1], repeat=r)), dtype=np.int64)
    B = B[np.any(B != 0, axis=1)]
    A = (-B @ M.T) % Q
    return not bool(np.any(np.all((A == 0) | (A == 1) | (A == 6), axis=1)))


def optimize_product_dual_fast(
    M: np.ndarray,
    u: np.ndarray,
    vb: tuple[int, int],
    symmetric_blocks: bool = False,
    init_theta: np.ndarray | None = None,
    maxiter_stage: int = 120,
    lab: str = "",
) -> dict:
    """Memory-efficient r-D FFT optimizer for Per-Layer Block-Product Dual up to r = 8 (5.76M vertices!)."""
    t0 = time.time()
    r = M.shape[0]
    t = r // 2
    N = Q**r
    F0r = F0**r

    # Build W_xi and Z_mask using fast r-D FFT engine from Step 14 (no huge coords array!)
    W_xi, Z_mask_nd, R2 = build_core_and_holes(M)
    W_flat = W_xi.ravel()
    Z_flat = Z_mask_nd.ravel()
    nZ = int(np.sum(Z_flat))
    core_idx = np.where(W_flat > 0.0)[0]
    # Remove DC = 0 from core_idx
    core_idx = core_idx[core_idx != 0]
    core_w = W_flat[core_idx]
    assert abs((1.0 + float(np.sum(core_w))) - F0r) / F0r < 1e-8

    # Decode ONLY the core_idx coordinates (at r=8, only ~27,000 ints instead of 5.76M!)
    core_coords = np.zeros((len(core_idx), r), dtype=np.int64)
    tmp = core_idx.copy()
    for ax in range(r - 1, -1, -1):
        core_coords[:, ax] = tmp % Q
        tmp //= Q
    core_gam = (core_coords @ u) % Q
    core_blocks = np.zeros((len(core_idx), t), dtype=np.int64)
    for bi in range(t):
        core_blocks[:, bi] = core_coords[:, 2 * bi] * Q + core_coords[:, 2 * bi + 1]

    # Check if c*u in Z_mask for c = 1, 2, 3
    pows = Q ** np.arange(r - 1, -1, -1, dtype=np.int64)
    u_in_Z = [bool(Z_flat[int(((c * u) % Q) @ pows)]) for c in [1, 2, 3]]

    # Build 1-block Core masks for each gamma in 0..6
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

    n_blk_sets = 1 if symmetric_blocks else t
    offsets = {}
    cur = 0
    for bi in range(n_blk_sets):
        for g in [0, 1, 2, 3]:
            offsets[(bi, g)] = (cur, cur + len(g_idx[g]))
            cur += len(g_idx[g])
    n_params = cur

    def unpack_m(theta):
        M_tab = np.zeros((n_blk_sets, 7, 49), dtype=np.float64)
        for bi in range(n_blk_sets):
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

    # Pre-allocate FFT buffer
    buf = np.zeros(N, dtype=np.float64)

    def eval_y_and_psi(theta):
        M_tab = unpack_m(theta)
        vals = np.empty((len(core_idx), t), dtype=np.float64)
        for bi in range(t):
            src = 0 if symmetric_blocks else bi
            vals[:, bi] = M_tab[src, core_gam, core_blocks[:, bi]]
        m_prod = np.prod(vals, axis=1)
        y_core = core_w * m_prod
        buf.fill(0.0)
        buf[0] = 1.0
        buf[core_idx] = y_core
        psi = np.fft.ifftn(buf.reshape((Q,) * r)).real.ravel() * N
        return y_core, psi, vals

    # If init_theta provided, evaluate zero-shot transfer FIRST!
    zero_shot = None
    if init_theta is not None:
        yc0, psi0, _ = eval_y_and_psi(init_theta)
        mv0 = max(0.0, float(np.max(psi0[Z_flat])))
        cert0 = (1.0 + float(np.sum(yc0)) / (1.0 - mv0)) if mv0 < 0.999 else float("inf")
        zero_shot = {"max_viol": mv0, "raw_sum": 1.0 + float(np.sum(yc0)), "cert_val": cert0, "cert_ratio": cert0 / F0r}

    theta = init_theta.copy() if init_theta is not None else np.ones(n_params, dtype=np.float64)
    best_cert = F0r
    best_th = np.ones(n_params, dtype=np.float64)
    if zero_shot is not None and zero_shot["cert_val"] < best_cert:
        best_cert = zero_shot["cert_val"]
        best_th = init_theta.copy()

    pen_sched = [20.0, 200.0, 2000.0, 20000.0] if r == 8 else [20.0, 200.0, 2000.0, 20000.0, 100000.0]
    for pen in pen_sched:
        def obj_grad(th):
            y_core, psi, vals = eval_y_and_psi(th)
            obj_val = 1.0 + float(np.sum(y_core))
            viol = np.maximum(0.0, psi[Z_flat])
            loss = obj_val + 0.5 * pen * float(np.sum(viol * viol))

            buf.fill(0.0)
            buf[Z_flat] = pen * viol
            g_y_full = np.fft.ifftn(buf.reshape((Q,) * r)).real.ravel() * N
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
                src = 0 if symmetric_blocks else bi
                s0, _ = offsets[(src, 0)]
                for k_i, idx2 in enumerate(g_idx[0]):
                    grad_th[s0 + k_i] += grad_M_bi[0, idx2] + grad_M_bi[0, neg2[idx2]]
                for g in [1, 2, 3]:
                    sg, _ = offsets[(src, g)]
                    for k_i, idx2 in enumerate(g_idx[g]):
                        grad_th[sg + k_i] += grad_M_bi[g, idx2] + grad_M_bi[Q - g, neg2[idx2]]
            return loss, grad_th

        opt = minimize(
            obj_grad, theta, jac=True, method="L-BFGS-B",
            bounds=[(0.0, 50.0)] * n_params,
            options={"maxiter": maxiter_stage, "ftol": 1e-13, "gtol": 1e-9},
        )
        theta = opt.x
        yc, psic, _ = eval_y_and_psi(theta)
        mv = max(0.0, float(np.max(psic[Z_flat])))
        if mv < 0.999:
            cert = 1.0 + float(np.sum(yc)) / (1.0 - mv)
            if cert < best_cert:
                best_cert = cert
                best_th = theta.copy()

    yc, psic, _ = eval_y_and_psi(best_th)
    mv = max(0.0, float(np.max(psic[Z_flat])))
    y_cert = yc / max(1.0 - mv, 1e-12)
    # Double-check certification from scratch!
    buf.fill(0.0)
    buf[0] = 1.0
    buf[core_idx] = y_cert
    psi_check = np.fft.ifftn(buf.reshape((Q,) * r)).real.ravel() * N
    max_z_check = float(np.max(psi_check[Z_flat]))
    assert max_z_check < 1e-9, f"Cert check failed: {max_z_check}"
    cert_sum = float(psi_check[0])
    V_cert = float(np.sum((y_cert * y_cert) / core_w))
    E_cert = (F0r - 1.0) / max(V_cert, 1e-12)
    el = time.time() - t0
    print(
        f"  [{lab:30s}] r={r} |Z|={nZ:6d} uInZ={u_in_Z} params={n_params:3d} ({el:5.1f}s) | "
        f"CERT={cert_sum:8.4f}/{F0r:.4f} ({cert_sum/F0r:.5f}, rt_r={(cert_sum/F0r)**(1/r):.5f}, rt_t={(cert_sum/F0r)**(1/t):.5f}) | "
        f"maxZ={max_z_check:.1e} E_cert={E_cert:.3f}",
        flush=True,
    )
    if zero_shot is not None:
        print(f"    Zero-shot transfer from prev t: raw={zero_shot['raw_sum']:.4f}, max_viol={zero_shot['max_viol']:.4f}, cert_ratio={zero_shot['cert_ratio']:.5f}", flush=True)
    return {
        "r": r, "t": t, "nZ": nZ, "u_in_Z": u_in_Z, "n_params": n_params,
        "F0r": F0r, "cert_val": cert_sum, "ratio_F0r": cert_sum / F0r,
        "rt_r": (cert_sum / F0r) ** (1.0 / r), "rt_t": (cert_sum / F0r) ** (1.0 / t),
        "max_z_check": max_z_check, "E_cert": E_cert, "elapsed_s": el,
        "zero_shot": zero_shot, "theta": best_th.tolist(),
    }


def part1_r8_raw_densev():
    print("=== PART 1: r=8 (5.76M VERTICES!) BLOCK-SPECIFIC PER-LAYER PRODUCT DUAL ON STEP 15 RawDenseV ===", flush=True)
    M0_8 = np.kron(np.eye(4, dtype=np.int64), M_H5) % Q
    v8 = np.array([1, 3] * 4, dtype=np.int64)
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)
    out = {}
    for k_name in ["RawDenseV_MH5_4_s1_#1", "RawDenseV_MH5_4_s1_#2"]:
        u = np.array(p7["r8_raw"][k_name]["u"], dtype=np.int64)
        M = (M0_8 + np.outer(u, v8)) % Q
        res = optimize_product_dual_fast(M, u, (1, 3), symmetric_blocks=False, maxiter_stage=90, lab=k_name)
        res_clean = {k: v for k, v in res.items() if k != "theta"}
        out[k_name] = res_clean
    return out


def part2_identical_block_all_t_scaling():
    print("\n=== PART 2: ALL-t SCALING TEST (t=2, 3, 4; r=4, 6, 8) ON DenseV ===", flush=True)
    # 2A: Check ALL 48 nonzero u0 in F_7^2 \ {0} and ALL 4 v0 in B_bad for identical-block survival at t=2, 3, 4!
    ident_survivors = []
    for vb in [(1, 3), (1, 4), (1, 5), (1, 6)]:
        for a, b in product(range(Q), repeat=2):
            if a == 0 and b == 0:
                continue
            u0 = [a, b]
            ok_all = True
            for t in [2, 3, 4]:
                M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
                u = np.array(u0 * t, dtype=np.int64)
                v = np.array(list(vb) * t, dtype=np.int64)
                M = (M0 + np.outer(u, v)) % Q
                if gf7_rank_and_rref(M)[0] < 2 * t or not is_ef_fast(M):
                    ok_all = False
                    break
            if ok_all:
                ident_survivors.append((vb, u0))
    print(f"  Identical-block (u0, v0) survivors across ALL t=2,3,4: {len(ident_survivors)}/192 -> sample {ident_survivors[:5]}", flush=True)
    out = {"n_ident_survivors": len(ident_survivors), "ident_by_t": {}, "nested_by_t": {}}
    if ident_survivors:
        vb, good_u0 = ident_survivors[0]
        out["chosen_ident"] = {"vb": list(vb), "u0": good_u0}
        prev_th = None
        for t in [2, 3, 4]:
            M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
            u = np.array(good_u0 * t, dtype=np.int64)
            v = np.array(list(vb) * t, dtype=np.int64)
            M = (M0 + np.outer(u, v)) % Q
            res = optimize_product_dual_fast(
                M, u, vb, symmetric_blocks=True,
                init_theta=prev_th, maxiter_stage=(140 if t <= 3 else 75),
                lab=f"IdentBlk_u0={good_u0}_t={t}",
            )
            prev_th = np.array(res["theta"], dtype=np.float64)
            out["ident_by_t"][str(t)] = {k: v for k, v in res.items() if k != "theta"}
    else:
        # Use a nested EF family u[:2t] for t = 2, 3, 4!
        rng = np.random.default_rng(1677)
        vb = (1, 3)
        u_nested = None
        for _ in range(500):
            cand = rng.integers(1, Q, size=8)
            ok = True
            for t in [2, 3, 4]:
                M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
                M = (M0 + np.outer(cand[: 2 * t], [1, 3] * t)) % Q
                if gf7_rank_and_rref(M)[0] < 2 * t or not is_ef_fast(M):
                    ok = False
                    break
            if ok:
                u_nested = cand
                break
        print(f"  Nested EF family u = {u_nested.tolist()} (EF for t=2, 3, 4!)", flush=True)
        out["nested_u"] = u_nested.tolist()
        for t in [2, 3, 4]:
            M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
            u = u_nested[: 2 * t]
            M = (M0 + np.outer(u, [1, 3] * t)) % Q
            res = optimize_product_dual_fast(
                M, u, vb, symmetric_blocks=False,
                maxiter_stage=(140 if t <= 3 else 75),
                lab=f"Nested_t={t}",
            )
            out["nested_by_t"][str(t)] = {k: v for k, v in res.items() if k != "theta"}
    return out


def part3_audit_wt3_on_densev():
    print("\n=== PART 3: WHY DID ALL 4 r=6 DenseV SHEARS HAVE wt3([1,1,3]) == 1? ===", flush=True)
    # Check directly on r6_min_(1,3)^3!
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)
    coords = np.array(list(product(range(Q), repeat=6)), dtype=np.int64)
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        M = (M0_6 + np.outer(u, v)) % Q
        H = np.hstack([np.eye(6, dtype=np.int64), M]) % Q
        V = (coords @ H) % Q
        wt3 = np.where(np.sum(V != 0, axis=1) == 3)[0]
        # Print first projective rep
        if len(wt3) > 0:
            idx = wt3[0]
            x = coords[idx]
            print(f"  v={vb_str}^3 u={u.tolist()}: #wt3_lines={len(wt3)//6} | sample x={x.tolist()} (x.u={(x@u)%Q}), (x,xM)={V[idx].tolist()}")
        else:
            print(f"  v={vb_str}^3 u={u.tolist()}: #wt3_lines=0")
    # Also check how many of 20 random EF r=6 (1,3)^3 shears have #wt3 == 0!
    rng = np.random.default_rng(1777)
    n_zero_wt3 = 0
    n_tot = 0
    for _ in range(300):
        u = rng.integers(1, Q, size=6)
        M = (M0_6 + np.outer(u, [1, 3] * 3)) % Q
        if gf7_rank_and_rref(M)[0] == 6 and is_ef_fast(M):
            n_tot += 1
            V = (coords @ np.hstack([np.eye(6, dtype=np.int64), M])) % Q
            if not np.any(np.sum(V != 0, axis=1) == 3):
                n_zero_wt3 += 1
            if n_tot >= 20:
                break
    print(f"  Random r=6 EF DenseV (1,3)^3 shears with ZERO wt3 dual words: {n_zero_wt3}/{n_tot}")
    return {"zero_wt3_frac": f"{n_zero_wt3}/{n_tot}"}


def main():
    p3 = part3_audit_wt3_on_densev()
    p2 = part2_identical_block_all_t_scaling()
    p1 = part1_r8_raw_densev()
    with open(OUT_DIR / "probe7_r8_and_all_t_out.json", "w") as f:
        json.dump({"part1_r8_raw": p1, "part2_ident_all_t": p2, "part3_wt3": p3}, f, indent=2)
    print("\nSaved probe7_r8_and_all_t_out.json")


if __name__ == "__main__":
    main()
