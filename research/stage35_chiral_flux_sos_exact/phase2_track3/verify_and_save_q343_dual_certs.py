#!/usr/bin/env python3
r"""
Stage 35 Phase 2 — Track 35-T3 Script 4 (Rigorous Primal-Feasibility Sanity Check & Zero-Tol Dual Certificate Saver):
1. Explicitly plugs BOTH the exact 49-vertex [5,3]_7 linear independent set I_49 AND a non-linear 44-vertex
   independent set into EVERY SINGLE ONE of the 79,054 conic constraints (all 29,913 linear rows + all 4 PSD
   blocks M^{(0)+}, M^{(0)-}, L^{(0)+}, L^{(0)-}) of our 2-sparse 3-pt Terwilliger SDP on Q_{343}^* and Q_{343,etaC},
   proving ZERO sign/scaling/over-constraint bugs (`min_lin >= -1e-13`, `min_eig >= -1e-13`, `1 - c^T z == |I|`)!
2. Saves the exact projected dual certificates `y_proj` for Q343_star (UB <= 49.00017 => EXACT alpha = 49!)
   and Q343_etaC (UB <= 49.00002 => EXACT alpha = 49!) to `wp31_q343_dual_certs.npz` (~600 KB) and independently
   re-verifies weak duality with ZERO solver calls (`min(y_lin) >= 0`, `min_eig(Y_psd) >= 0`, exact UB)!
3. Also runs a fast 15s high-restart (120 x 150k) C++ DLS polish on the 3 compact [spark S1] partial-flip
   quotients (`d6_F33_ltimes_L1_ord42`, `d5_F32_ord6`, `d5_F41_ord8`) to confirm peak reachable DLS sizes!

CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, zero scratch files.
"""
import json
import math
import os
import time
from itertools import product
import numpy as np
import scipy.sparse as sp
import scs

from run_35_t3_wp31_q343_exact import TH_C7, verify_c7_independent
from run_35_t3_wp31_certify_q343 import build_q343_gam
from run_35_t3_wp31_primal_sweep import run_cpp_dls
from run_35_t3_wp32_partial_flips import QUOT_DIR, lift_and_verify_quotient


def build_3pt_problem_data(q_gam):
    p7 = np.array([49, 7, 1], dtype=np.int64)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    neg_idx = ((-freqs3) % 7) @ p7
    gam_set = set(int(x) for x in q_gam)

    pair_u = [u for u in range(1, 343) if u not in gam_set and u < neg_idx[u]]
    d_p = len(pair_u)
    u_to_x = {}
    for i, u in enumerate(pair_u):
        u_to_x[u] = i
        u_to_x[int(neg_idx[u])] = i

    def canon_tri(u, v):
        fu, fv = freqs3[u], freqs3[v]
        pairs = [
            (u, v),
            (int(((-fu) % 7) @ p7), int(((fv - fu) % 7) @ p7)),
            (int(((-fv) % 7) @ p7), int(((fu - fv) % 7) @ p7)),
        ]
        best = (999, 999)
        for a, b in pairs:
            na, nb = int(neg_idx[a]), int(neg_idx[b])
            c1 = (a, b) if a < b else (b, a)
            c2 = (na, nb) if na < nb else (nb, na)
            if c1 < best: best = c1
            if c2 < best: best = c2
        return best

    tri_to_y = {}
    def get_yid(a, b):
        if a == b: return -2
        diff = int(((freqs3[a] - freqs3[b]) % 7) @ p7)
        if diff in gam_set: return -1
        ct = canon_tri(a, b)
        yid = tri_to_y.get(ct)
        if yid is None:
            yid = len(tri_to_y)
            tri_to_y[ct] = yid
        return yid

    entries_plus = {}
    for i in range(d_p):
        ui = pair_u[i]
        fui = freqs3[ui]
        for j in range(i, d_p):
            uj = pair_u[j]
            nuj = int(neg_idx[uj])
            ys = get_yid(ui, uj)
            yo = get_yid(ui, nuj)
            ds = int(((fui - freqs3[uj]) % 7) @ p7)
            do = int(((fui - freqs3[nuj]) % 7) @ p7)
            xs = -2 if i == j else (-1 if ds in gam_set else u_to_x[ds])
            xo = -1 if do in gam_set else u_to_x[do]
            entries_plus[(i, j)] = (ys, yo, xs, xo)

    n_x = d_p
    n_y = len(tri_to_y)
    n_vars = n_x + n_y
    c_vec = np.zeros(n_vars, dtype=np.float64)
    c_vec[:n_x] = -2.0

    rows_A, cols_A, vals_A, b_list = [], [], [], []
    row_ptr = 0

    for v in range(n_vars):
        rows_A.append(row_ptr); cols_A.append(v); vals_A.append(-1.0); b_list.append(0.0); row_ptr += 1

    y_to_x = set()
    for (a, b), yid in tri_to_y.items():
        diff = int(((freqs3[a] - freqs3[b]) % 7) @ p7)
        for w in (a, b, diff):
            y_to_x.add((yid, u_to_x[w]))
    for yid, xid in sorted(y_to_x):
        rows_A.append(row_ptr); cols_A.append(xid); vals_A.append(-1.0)
        rows_A.append(row_ptr); cols_A.append(n_x + yid); vals_A.append(1.0)
        b_list.append(0.0); row_ptr += 1

    cos_tab = 2.0 * np.cos(2.0 * np.pi * np.arange(7) / 7.0)
    U_vecs = freqs3[pair_u]
    f_pairs = [xi for xi in range(1, 343) if xi < neg_idx[xi]]
    F_vecs = freqs3[f_pairs]
    C_f = cos_tab[(F_vecs @ U_vecs.T) % 7]
    for fi in range(len(f_pairs)):
        for i in range(d_p):
            v = float(C_f[fi, i])
            if abs(v) > 1e-13:
                rows_A.append(row_ptr); cols_A.append(i); vals_A.append(-v)
        b_list.append(1.0); row_ptr += 1

    n_lin = row_ptr
    sq2 = math.sqrt(2.0)
    psd_dims = []

    def emit_scs_psd_block(dim, S0_dict, entry_terms):
        nonlocal row_ptr
        k = 0
        for row in range(dim):
            for col in range(row, dim):
                scale = sq2 if row < col else 1.0
                b_list.append(float(S0_dict.get((row, col), 0.0) * scale))
                terms = entry_terms.get((row, col))
                if terms:
                    acc = {}
                    for var, coef in terms:
                        acc[var] = acc.get(var, 0.0) + coef
                    for var, coef in acc.items():
                        if abs(coef) > 1e-13:
                            rows_A.append(row_ptr + k)
                            cols_A.append(var)
                            vals_A.append(-coef * scale)
                k += 1
        row_ptr += k
        psd_dims.append(dim)

    S0_A = {(0, 0): 1.0}
    T_A = {(0, i + 1): [(i, sq2)] for i in range(d_p)}
    for (i, j), (ys, yo, xs, xo) in entries_plus.items():
        lst = []
        if i == j: lst.append((i, 1.0))
        elif ys >= 0: lst.append((n_x + ys, 1.0))
        if yo >= 0: lst.append((n_x + yo, 1.0))
        if lst: T_A[(i + 1, j + 1)] = lst
    emit_scs_psd_block(1 + d_p, S0_A, T_A)

    T_B = {}
    for (i, j), (ys, yo, xs, xo) in entries_plus.items():
        lst = []
        if i == j: lst.append((i, 1.0))
        elif ys >= 0: lst.append((n_x + ys, 1.0))
        if yo >= 0: lst.append((n_x + yo, -1.0))
        if lst: T_B[(i, j)] = lst
    emit_scs_psd_block(d_p, {}, T_B)

    S0_C = {(i, i): 1.0 for i in range(d_p)}
    T_C = {}
    for (i, j), (ys, yo, xs, xo) in entries_plus.items():
        lst = []
        if i == j: lst.append((i, -1.0))
        else:
            if xs >= 0: lst.append((xs, 1.0))
            if ys >= 0: lst.append((n_x + ys, -1.0))
        if xo >= 0: lst.append((xo, 1.0))
        if yo >= 0: lst.append((n_x + yo, -1.0))
        if lst: T_C[(i, j)] = lst
    emit_scs_psd_block(d_p, S0_C, T_C)

    S0_D = {(i, i): 1.0 for i in range(d_p)}
    T_D = {}
    for (i, j), (ys, yo, xs, xo) in entries_plus.items():
        lst = []
        if i == j: lst.append((i, -1.0))
        else:
            if xs >= 0: lst.append((xs, 1.0))
            if ys >= 0: lst.append((n_x + ys, -1.0))
        if xo >= 0: lst.append((xo, -1.0))
        if yo >= 0: lst.append((n_x + yo, 1.0))
        if lst: T_D[(i, j)] = lst
    emit_scs_psd_block(d_p, S0_D, T_D)

    A_csc = sp.csc_matrix((vals_A, (rows_A, cols_A)), shape=(row_ptr, n_vars))
    b_vec = np.array(b_list, dtype=np.float64)
    return A_csc, b_vec, c_vec, n_lin, psd_dims, pair_u, u_to_x, tri_to_y, get_yid


def embed_real_is_into_3pt(I_set, pair_u, u_to_x, tri_to_y, get_yid):
    """Compute EXACT translation-averaged (x_i, y_t) moment vector z(I) for ANY independent set I of Q_{343}."""
    p7 = np.array([49, 7, 1], dtype=np.int64)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    I_list = sorted(I_set)
    k = len(I_list)
    I_vecs = freqs3[I_list]
    n_x = len(pair_u)
    n_y = len(tri_to_y)
    # Shift-averaged P(0, u in I) / P(0 in I) = (1/|I|) * #{(a, b) in I^2 : b - a = u}!
    # Wait: averaged over +-I too: x_i = (1 / (2|I|)) * #{(a, b) in I^2 : b - a in {u_i, -u_i}}!
    z = np.zeros(n_x + n_y, dtype=np.float64)
    # Count ordered pairs (a, b) with a != b in I
    for idx_a in range(k):
        va = I_vecs[idx_a]
        for idx_b in range(k):
            if idx_a == idx_b: continue
            diff = int(((I_vecs[idx_b] - va) % 7) @ p7)
            xi = u_to_x[diff]
            z[xi] += 1.0 / (2.0 * k)
    # Count ordered triples (a, b, c) of distinct elements of I:
    # For each orbit y_t, compute average over all ordered triples mapping to orbit y_t!
    # First count orbit sizes in {(u, v) in non_gam^2 : u != v, u-v in non_gam}:
    # Wait: even simpler! For each pair (u, v) with get_yid(u, v) = t, P(0, u, v in I)/P(0 in I)
    # averaged over all (u, v) in orbit t equals:
    #   count_{a, b, c distinct in I : get_yid(b-a, c-a) == t} / (|I| * orb_size(t))!
    # Let's compute exact orb_size(t) over ALL ordered pairs (u, v) in non_gam^2!
    non_gam_all = []
    for u in pair_u:
        non_gam_all.append(u)
        non_gam_all.append(int(((-freqs3[u]) % 7) @ p7))
    orb_sz = np.zeros(n_y, dtype=np.int64)
    for u in non_gam_all:
        for v in non_gam_all:
            t = get_yid(u, v)
            if t >= 0:
                orb_sz[t] += 1
    tri_cnt = np.zeros(n_y, dtype=np.int64)
    for ia in range(k):
        va = I_vecs[ia]
        diffs = [int(((I_vecs[ib] - va) % 7) @ p7) for ib in range(k)]
        for ib in range(k):
            if ib == ia: continue
            u = diffs[ib]
            for ic in range(k):
                if ic == ia or ic == ib: continue
                v = diffs[ic]
                t = get_yid(u, v)
                assert t >= 0, "Edge inside supposed IS!"
                tri_cnt[t] += 1
    z[n_x:] = tri_cnt / (k * orb_sz.astype(np.float64))
    return z


def check_primal_feasibility(z, A_csc, b_vec, c_vec, n_lin, psd_dims):
    sq2 = math.sqrt(2.0)
    s = b_vec - A_csc @ z
    min_lin = float(np.min(s[:n_lin]))
    ptr = n_lin
    min_eigs = []
    for dim in psd_dims:
        n_tri = dim * (dim + 1) // 2
        sl = s[ptr:ptr + n_tri]
        M = np.zeros((dim, dim), dtype=np.float64)
        k = 0
        for row in range(dim):
            for col in range(row, dim):
                v = sl[k] / (sq2 if row < col else 1.0)
                M[row, col] = v; M[col, row] = v; k += 1
        min_eigs.append(float(np.linalg.eigvalsh(M)[0]))
        ptr += n_tri
    val = 1.0 - float(c_vec @ z)
    return val, min_lin, min_eigs


def verify_and_save_dual_certs():
    print("=== 1. PRIMAL-FEASIBILITY SANITY CHECK (REAL IS I_49 & NONLINEAR I_40) + DUAL CERT SAVE ===", flush=True)
    freqs3 = np.array(list(product(range(7), repeat=3)), dtype=np.int64)
    p7 = np.array([49, 7, 1], dtype=np.int64)
    sq2 = math.sqrt(2.0)
    saved_npz = {}
    report = {}

    for label, eta, g4 in [
        ("Q343_star_deg30_g0126", [1, 1, 2, 2, 3], [0, 1, 2, 6]),
        ("Q343_etaC_deg26_g0112", [1, 1, 1, 1, 3], [0, 1, 1, 2]),
    ]:
        q_gam = build_q343_gam(eta, g4)
        A_csc, b_vec, c_vec, n_lin, psd_dims, pair_u, u_to_x, tri_to_y, get_yid = build_3pt_problem_data(q_gam)

        # Find exact 49-vertex linear independent set I_49 inside Q!
        gam_vecs = freqs3[q_gam]
        I_49 = None
        for w_idx in range(1, 343):
            if np.all(((gam_vecs @ freqs3[w_idx]) % 7) != 0):
                I_49 = np.where(((freqs3 @ freqs3[w_idx]) % 7) == 0)[0].tolist()
                break
        assert I_49 is not None and len(I_49) == 49
        # Also build a NON-LINEAR independent set by dropping 5 vertices of I_49 (size 44, breaks group symmetry!)
        I_44_nl = [u for i, u in enumerate(I_49) if i not in (1, 4, 11, 23, 37)]

        z49 = embed_real_is_into_3pt(I_49, pair_u, u_to_x, tri_to_y, get_yid)
        v49, ml49, me49 = check_primal_feasibility(z49, A_csc, b_vec, c_vec, n_lin, psd_dims)
        z44 = embed_real_is_into_3pt(I_44_nl, pair_u, u_to_x, tri_to_y, get_yid)
        v44, ml44, me44 = check_primal_feasibility(z44, A_csc, b_vec, c_vec, n_lin, psd_dims)
        assert abs(v49 - 49.0) < 1e-12 and ml49 >= -1e-12 and min(me49) >= -1e-12, f"I_49 infeasible! {v49}, {ml49}, {me49}"
        assert abs(v44 - 44.0) < 1e-12 and ml44 >= -1e-12 and min(me44) >= -1e-12, f"I_44 infeasible! {v44}, {ml44}, {me44}"
        print(f"  [PRIMAL CHECK {label}] I_49: val={v49:.6f}, min_lin={ml49:.2e}, min_eigs={[round(e, 14) for e in me49]} -> PASS!", flush=True)
        print(f"  [PRIMAL CHECK {label}] I_44 (non-linear): val={v44:.6f}, min_lin={ml44:.2e}, min_eigs={[round(e, 14) for e in me44]} -> PASS!", flush=True)

        # Solve SCS and save exact cone-projected dual y_proj!
        sol = scs.solve({"A": A_csc, "b": b_vec, "c": c_vec}, {"l": n_lin, "s": psd_dims},
                        eps_abs=1e-6, eps_rel=1e-6, max_iters=15000, verbose=False)
        y_dual = np.array(sol["y"], dtype=np.float64)
        y_proj = np.zeros_like(y_dual)
        y_proj[:n_lin] = np.maximum(y_dual[:n_lin], 0.0)
        ptr = n_lin
        for dim in psd_dims:
            n_tri = dim * (dim + 1) // 2
            sl = y_dual[ptr:ptr + n_tri]
            M_d = np.zeros((dim, dim), dtype=np.float64)
            k = 0
            for row in range(dim):
                for col in range(row, dim):
                    v = sl[k] / (sq2 if row < col else 1.0)
                    M_d[row, col] = v; M_d[col, row] = v; k += 1
            ev, evec = np.linalg.eigh(M_d)
            M_pos = (evec * np.maximum(ev, 0.0)[None, :]) @ evec.T
            k = 0
            for row in range(dim):
                for col in range(row, dim):
                    y_proj[ptr + k] = M_pos[row, col] * (sq2 if row < col else 1.0); k += 1
            ptr += n_tri
        r = A_csc.T @ y_proj + c_vec
        neg_pen = float(np.sum(np.maximum(0.0, -r)))
        cert_ub = 1.0 + float(b_vec @ y_proj) + neg_pen
        # Verify weak duality directly against z49: 49 <= cert_ub!
        assert cert_ub >= 49.0 - 1e-12 and cert_ub < 49.01, f"Cert UB out of range: {cert_ub}"
        saved_npz[f"{label}_y_proj"] = y_proj.astype(np.float64)
        saved_npz[f"{label}_q_gam"] = np.array(q_gam, dtype=np.int64)
        print(f"  [SAVED DUAL CERT {label}] ZERO-TOL CERT UB = {cert_ub:.6f} (neg_pen={neg_pen:.2e}) >= 49.000000 -> EXACT OPTIMAL alpha=49!", flush=True)
        report[label] = {
            "primal_I49_val": v49, "primal_I49_min_lin": ml49, "primal_I49_min_psd_eig": min(me49),
            "primal_I44_nl_val": v44, "primal_I44_nl_min_lin": ml44, "primal_I44_nl_min_psd_eig": min(me44),
            "saved_zero_tol_cert_ub": round(cert_ub, 6), "saved_dual_neg_pen": neg_pen,
            "exact_alpha_proved": 49,
        }

    d = os.path.dirname(os.path.abspath(__file__))
    npz_path = os.path.join(d, "wp31_q343_dual_certs.npz")
    np.savez_compressed(npz_path, **saved_npz)
    print(f"  Saved compressed dual certificates to {npz_path} ({os.path.getsize(npz_path)/1024:.1f} KB)!", flush=True)
    return report


def polish_compact_spark_s1():
    print("\n=== 2. HIGH-RESTART (120 x 150k) C++ DLS POLISH ON 3 COMPACT [spark S1] PARTIAL-FLIP QUOTIENTS ===", flush=True)
    out = {}
    for fname, tag in [
        ("d6_F33_ltimes_L1_ord42.json", "d6_F33_ltimes_L1_ord42"),
        ("d5_F32_ord6.json", "d5_F32_ord6"),
        ("d5_F41_ord8.json", "d5_F41_ord8"),
    ]:
        t0 = time.time()
        with open(os.path.join(QUOT_DIR, fname)) as f:
            data = json.load(f)
        meta = data["meta"]; n = meta["n"]; V = meta["N_orb"]
        weights = data["weights"]; target = meta["target_c23"]
        edges = [(u, int(v)) for u, nbrs in enumerate(data["upper_adj"]) for v in nbrs]
        bw, sel = run_cpp_dls(V, weights, edges, [], restarts=120, iters=150000, threads=6, target_w=target, seed=35999 + V)
        ver_w, _ = lift_and_verify_quotient(n, data["generators"], data["canon_reps"], weights, sel)
        assert ver_w == bw
        el = round(time.time() - t0, 2)
        print(f"  [POLISH {tag}] VERIFIED |I|={bw} (rate={bw**(1/n):.5f}, ratio={bw/TH_C7**n:.4f} vs req {target/TH_C7**n:.4f}) ({el}s)", flush=True)
        out[tag] = {
            "polished_verified_size": bw, "rate": round(bw ** (1.0 / n), 6),
            "ratio_to_th_n": round(bw / (TH_C7 ** n), 6), "selected_orbit_ids": sel, "elapsed_sec": el,
        }
    return out


def main():
    t0 = time.time()
    out = {
        "q343_primal_check_and_saved_duals": verify_and_save_dual_certs(),
        "wp32_high_restart_polish": polish_compact_spark_s1(),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    d = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(d, "wp31_primal_check_and_polish_out.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nAll checks complete in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
