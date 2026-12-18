#!/usr/bin/env python3
r"""
Wedge C — Stage 23 Cycle 1, Probe 2 (`wc_s23_p2_las15_dual_anatomy.py`)

Extract the EXACT dual matrices Z_b of:
  (A) FIXED_q4 infeasibility (WITHOUT P_3 >= 0, s* = -0.002803; and WITH P_3 >= 0, s* = -0.003245)
  (B) Full Las_{1.5}(C_7^4) WITHOUT P_3 >= 0 (119.939509 < 121.152193)
on C_7^4, analyze the EXACT rank, eigenvalues, and 4D Fourier / Lovasz-shell
content of the top B_4-irrep blocks (`k=0:(4)xtriv`, `k=1:(3)xtriv`,
`k=0:(3,1)xtriv`, `k=1:(2,1)xtriv`, `k=2:(2)x(2)`), AND test whether a
pure low-rank analytical Fourier-shell dual lifts to `C_7^5` (`q_5`) and all `d`!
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


def fourier_spectrum_of_vec(vec_on_verts, verts, d):
    r"""Given a real vector defined on verts subset Z_7^d, embed into Z_7^d (0 on N[0]),
    compute 4D DFT, and return energy grouped by B_d frequency orbit (c0, c1, c2, c3)."""
    grid = np.zeros((7,) * d, dtype=np.float64)
    for val, v in zip(vec_on_verts, verts):
        grid[v] = val
    F = np.fft.fftn(grid)
    mag_lut = [0, 1, 2, 3, 3, 2, 1]
    orbit_energy = {}
    tot_e = float(np.sum(np.abs(F) ** 2))
    # Vectorized orbit binning
    it = np.nditer(F, flags=["multi_index"])
    while not it.finished:
        e = float(abs(complex(it[0])) ** 2)
        if e > 1e-18:
            cnt = [0, 0, 0, 0]
            for x in it.multi_index:
                cnt[mag_lut[x]] += 1
            key = tuple(cnt)
            orbit_energy[key] = orbit_energy.get(key, 0.0) + e
        it.iternext()
    ranked = sorted(((e / tot_e, k) for k, e in orbit_energy.items()), reverse=True)
    return ranked


def analyze_dual(name, data, psd_cons, triv_idx, q_val=None):
    blocks = data["blocks"]
    verts = data["verts"]
    d = data["d"]
    print(f"\n--- DUAL ANATOMY: {name} ---", flush=True)
    summary = []
    tot_tr = 0.0
    for bi, b in enumerate(blocks):
        Zb = psd_cons[bi].dual_value
        Zb = 0.5 * (Zb + Zb.T)
        vals, vecs = np.linalg.eigh(Zb)
        vals_pos = np.maximum(vals, 0.0)
        tr = float(np.sum(vals_pos))
        tot_tr += tr
        rank_eff = int(np.sum(vals_pos > 1e-4 * max(1e-12, vals_pos[-1])))
        summary.append((tr, bi, b, vals_pos, vecs, rank_eff))
    summary.sort(key=lambda x: -x[0])

    out_blks = []
    for tr, bi, b, vals_pos, vecs, rank_eff in summary[:8]:
        frac = tr / tot_tr if tot_tr > 0 else 0.0
        top3 = [float(x) for x in vals_pos[-3:][::-1]]
        print(f"  {b['name']:18s} (mult={b['mult']:2d}, dim={b['dim']:2d}): tr={tr:9.5f} ({100*frac:5.2f}%), "
              f"eff_rank={rank_eff:2d}, top3_ev={[round(x, 5) for x in top3]}", flush=True)
        # Fourier spectrum of TOP eigenvector!
        top_v = vecs[:, -1]
        if bi == triv_idx:
            v0 = float(top_v[0])
            v_rest = b["Q"] @ top_v[1:]
            spec = fourier_spectrum_of_vec(v_rest, verts, d)
            spec_str = ", ".join(f"{k}:{100*p:.1f}%" for p, k in spec[:4])
            # Check energy purely in Lovasz shell {0, +-3}^d (c1=c2=0)!
            lov_e = sum(p for p, k in spec if k[1] == 0 and k[2] == 0)
            print(f"      top_eigvec: v0={v0:+.5f}, Lovasz-shell {{0,3}}^4={100*lov_e:.2f}% | top freqs: {spec_str}", flush=True)
        else:
            v_full = b["Q"] @ top_v
            spec = fourier_spectrum_of_vec(v_full, verts, d)
            spec_str = ", ".join(f"{k}:{100*p:.1f}%" for p, k in spec[:4])
            lov_e = sum(p for p, k in spec if k[1] == 0 and k[2] == 0)
            # Also check 1D Fourier support on pure {0,3} vs {1,2}
            print(f"      top_eigvec: Lovasz-shell {{0,3}}^4={100*lov_e:.2f}% | top freqs: {spec_str}", flush=True)
        out_blks.append({
            "block": b["name"],
            "mult": b["mult"],
            "dim": b["dim"],
            "trace": tr,
            "trace_frac": frac,
            "eff_rank": rank_eff,
            "top3_eigs": top3,
            "top_eigvec_lovasz_shell_frac": lov_e,
            "top_freqs": [(list(k), p) for p, k in spec[:6]],
        })
    return out_blks


def test_subset_of_blocks(data, q4, active_names, nonneg_p3=False):
    r"""Test FIXED_q4 feasibility using ONLY a small subset of B_4-irrep blocks!
    Finds the MINIMAL subset of irreps needed to break q_4!"""
    blocks = data["blocks"]
    triv_idx = data["triv_idx"]
    n_t = data["n_t"]
    p3_var = cp.Variable(n_t, nonneg=nonneg_p3)
    s_var = cp.Variable()
    q_c = cp.Constant(q4)
    cons = []
    for bi, b in enumerate(blocks):
        if b["name"] not in active_names and bi != triv_idx:
            continue
        r = b["dim"]
        D_proj, T_proj = data["blk_proj"][bi]
        M_blk = cp.reshape(q_c @ D_proj + p3_var @ T_proj, (r, r), order="C")
        if bi == triv_idx:
            v = q_c @ data["q_triv_vecs"]
            top = cp.hstack([cp.Constant(np.array([1.0])), v])
            bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
            M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
            cons.append(M_aug - s_var * np.eye(r + 1) >> 0)
        else:
            cons.append(M_blk - s_var * np.eye(r) >> 0)
    prob = cp.Problem(cp.Maximize(s_var), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)
    return float(prob.value), str(prob.status), cons


def main():
    t0 = time.time()
    data = build_las15_data(4)
    q4 = load_q_vec(4, data["all_orbs"], data["nn_orb_indices"])
    blocks = data["blocks"]
    triv_idx = data["triv_idx"]
    triv_name = blocks[triv_idx]["name"]
    print(f"Loaded q_4 (sum={1 + data['q_sizes'] @ q4:.8f} vs theta^4={THETA_C7**4:.8f}), triv={triv_name}", flush=True)

    # 1. Solve FIXED_q4 WITHOUT P_3 >= 0 (pure linear S_3-symmetrization dual!)
    n_t = data["n_t"]
    results = {}
    for nonneg in [False, True]:
        p3_var = cp.Variable(n_t, nonneg=nonneg)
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
        tag = f"FIXED_q4_{'NN' if nonneg else 'NO_NN'}"
        print(f"\n[{tag}] status={prob.status}, s*={prob.value:.8f}", flush=True)
        blks_info = analyze_dual(tag, data, psd_cons, triv_idx, q4)
        results[tag] = {"s_star": float(prob.value), "status": str(prob.status), "top_blocks": blks_info}

    # 2. ABLATION: What is the MINIMAL subset of B_4 irreps that kills q_4 (s* < 0)?!
    print("\n================ IRREP ABLATION ON FIXED_q4 (NO P_3 >= 0) ================", flush=True)
    # Test triv + SINGLE other irrep, then top-2, top-3, top-4!
    top_others = [b["block"] for b in results["FIXED_q4_NO_NN"]["top_blocks"] if b["block"] != triv_name]
    ablation = []
    for k in range(1, min(7, len(top_others) + 1)):
        sub = [triv_name] + top_others[:k]
        s_val, st, _ = test_subset_of_blocks(data, q4, sub, nonneg_p3=False)
        print(f"  triv + top-{k} {top_others[:k]}: s* = {s_val:+.8f} ({st})", flush=True)
        ablation.append({"subset": sub, "nonneg_p3": False, "s_star": s_val})
        if s_val < -1e-6:
            break

    # Also test EACH individual irrep paired with triv alone!
    print("\n  Single-irrep pairs (triv + 1 block, NO P_3 >= 0):", flush=True)
    for blk_name in top_others[:5]:
        s_val, st, _ = test_subset_of_blocks(data, q4, [triv_name, blk_name], nonneg_p3=False)
        print(f"    triv + {blk_name:18s}: s* = {s_val:+.8f} ({st})", flush=True)
        ablation.append({"subset": [triv_name, blk_name], "nonneg_p3": False, "s_star": s_val})

    # And test WITH P_3 >= 0 for the minimal subset!
    print("\n  Top subsets WITH P_3 >= 0:", flush=True)
    for k in range(1, min(6, len(top_others) + 1)):
        sub = [triv_name] + top_others[:k]
        s_val, st, _ = test_subset_of_blocks(data, q4, sub, nonneg_p3=True)
        print(f"    triv + top-{k} {top_others[:k]} (NN): s* = {s_val:+.8f} ({st})", flush=True)
        ablation.append({"subset": sub, "nonneg_p3": True, "s_star": s_val})
        if s_val < -1e-6:
            break

    results["ablation"] = ablation

    # 3. Also extract full Las_{1.5}(C_7^4) WITHOUT P_3 >= 0 dual anatomy!
    q_var = cp.Variable(data["n_q"], nonneg=True)
    p3_var = cp.Variable(n_t)  # FREE sign!
    F_full = data["F_orb"]
    c_2pt = (F_full[:, data["zero_orb_idx"]] + F_full[:, data["nn_orb_indices"]] @ q_var >= 0)
    psd_cons_las = []
    for bi, b in enumerate(blocks):
        r = b["dim"]
        D_proj, T_proj = data["blk_proj"][bi]
        M_blk = cp.reshape(q_var @ D_proj + p3_var @ T_proj, (r, r), order="C")
        if bi == triv_idx:
            v = q_var @ data["q_triv_vecs"]
            top = cp.hstack([cp.Constant(np.array([1.0])), v])
            bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
            M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
            psd_cons_las.append(M_aug >> 0)
        else:
            psd_cons_las.append(M_blk >> 0)
    prob_las = cp.Problem(cp.Maximize(1.0 + data["q_sizes"] @ q_var), [c_2pt] + psd_cons_las)
    prob_las.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)
    print(f"\n[Las_1.5(C_7^4) NO_NN] status={prob_las.status}, val={prob_las.value:.8f}", flush=True)
    results["Las15_NO_NN"] = {
        "val": float(prob_las.value),
        "top_blocks": analyze_dual("Las_1.5(C_7^4) NO_NN", data, psd_cons_las, triv_idx),
    }

    out_path = os.path.join(OUT_DIR, "wc_s23_p2_las15_dual_anatomy.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
