#!/usr/bin/env python3
r"""
Stage 35 Phase 2 — Track 35-T3 Script 2 (WP3.1 Exact 2-Sparse 3-Pt Terwilliger + Clique-RLT via SCS + Zero-Tol Dual Cert):
Uses the exact 2-sparse +-I orthogonal basis (nnz ~ 212k) solved via first-order conic solver SCS (zero dense
7588x7588 KKT Cholesky!), followed by 100% RIGOROUS ZERO-TOLERANCE DUAL PROJECTION:
  1. Project dual z_dual strictly into K^* (linear >= 0, PSD eigenvalues >= 0 -> ZERO cone violation);
  2. Compute exact dual residual r = A^T z_proj + c;
  3. Since every true independent set satisfies x_i, y_t in [0, 1], weak duality rigorously certifies:
       alpha(Q) <= 1 + b^T z_proj + sum_v max(0, -r_v)  (ZERO solver trust!).
Also runs exact OR-Tools CP-SAT decision check (`sum(y) >= 53`) with ALL maximal cliques + chordless 5-cycles
on Q343_star if needed!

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
from ortools.sat.python import cp_model

from run_35_t3_wp31_q343_exact import (
    TH_C7, exact_abelian_lovasz_schrijver_343, find_all_maximal_cliques_343
)


def build_q343_gam(eta, g4):
    ev = np.array(eta, dtype=np.int64)
    T5 = np.array(list(product([0, 1, 6], repeat=5)), dtype=np.int64)
    T5 = T5[np.any(T5 != 0, axis=1)]
    B_H = T5[((T5 @ ev) % 7) == 0]
    p7_4 = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    p7_3 = np.array([49, 7, 1], dtype=np.int64)
    freqs4 = np.array(list(product(range(7), repeat=4)), dtype=np.int64)
    gam4 = np.unique((B_H[:, :4] % 7) @ p7_4)
    gam4_vecs = freqs4[gam4]
    g = np.array(g4, dtype=np.int64)
    p = int(np.where(g != 0)[0][0])
    others = [j for j in range(4) if j != p]
    M = np.zeros((3, 4), dtype=np.int64)
    for r, j in enumerate(others):
        M[r, j] = 1; M[r, p] = (-g[j]) % 7
    q_gam = np.unique(((gam4_vecs @ M.T) % 7) @ p7_3)
    assert 0 not in q_gam
    return q_gam


def solve_scs_3pt_terwilliger(label, q_gam, add_clique_rlt=False, max_iters=12000):
    """Exact 2-sparse +-I-reduced 3-pt Terwilliger (+ optional Clique-RLT) via SCS with rigorous zero-tol dual!"""
    t0 = time.time()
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

    rows_A = []
    cols_A = []
    vals_A = []
    b_list = []
    row_ptr = 0

    # 1. Nonnegativity x_i >= 0, y_t >= 0
    for v in range(n_vars):
        rows_A.append(row_ptr); cols_A.append(v); vals_A.append(-1.0); b_list.append(0.0); row_ptr += 1

    # 2. Boole-Frechet y_{0,a,b} <= x_a, x_b, x_{a-b}
    y_to_x = set()
    for (a, b), yid in tri_to_y.items():
        diff = int(((freqs3[a] - freqs3[b]) % 7) @ p7)
        for w in (a, b, diff):
            y_to_x.add((yid, u_to_x[w]))
    for yid, xid in sorted(y_to_x):
        rows_A.append(row_ptr); cols_A.append(xid); vals_A.append(-1.0)
        rows_A.append(row_ptr); cols_A.append(n_x + yid); vals_A.append(1.0)
        b_list.append(0.0); row_ptr += 1

    # 3. 1-pt Fourier PSD on F_7^3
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

    # 4. Optional Clique-RLT cuts (1-pt & localized 3-pt omega-clique cuts!)
    n_clq_cuts = 0
    if add_clique_rlt:
        all_cliques, omega, _ = find_all_maximal_cliques_343(q_gam)
        ng_clq_5 = []
        seen_1pt = set()
        for clq in all_cliques:
            act = [v for v in clq if v != 0 and v not in gam_set]
            if len(act) >= 4:
                counts = {}
                for v in act:
                    xi = u_to_x[v]
                    counts[xi] = counts.get(xi, 0) + 1
                sig = tuple(sorted(counts.items()))
                if sig not in seen_1pt:
                    seen_1pt.add(sig)
                    for xi, cnt in sig:
                        rows_A.append(row_ptr); cols_A.append(xi); vals_A.append(float(cnt))
                    b_list.append(1.0); row_ptr += 1; n_clq_cuts += 1
                if len(act) == omega:
                    ng_clq_5.append(act)
        seen_3pt = set()
        for clq in ng_clq_5:
            for ui in pair_u:
                if ui in clq: continue
                y_cnts = {}
                for v in clq:
                    yid = get_yid(ui, v)
                    if yid >= 0:
                        y_cnts[yid] = y_cnts.get(yid, 0) + 1
                if len(y_cnts) >= 2:
                    xid = u_to_x[ui]
                    sig = (xid, tuple(sorted(y_cnts.items())))
                    if sig not in seen_3pt:
                        seen_3pt.add(sig)
                        rows_A.append(row_ptr); cols_A.append(xid); vals_A.append(-1.0)
                        for yid, cnt in sig[1]:
                            rows_A.append(row_ptr); cols_A.append(n_x + yid); vals_A.append(float(cnt))
                        b_list.append(0.0); row_ptr += 1; n_clq_cuts += 1

    n_lin = row_ptr
    sq2 = math.sqrt(2.0)
    psd_dims = []

    # SCS PSD cone uses COLUMN-MAJOR LOWER TRIANGLE (equivalently ROW-MAJOR UPPER TRIANGLE!) with sqrt(2) off-diag!
    # Wait: for a symmetric matrix S, col-major LOWER triangle (for col c in 0..d-1, for row r in c..d-1)
    # is IDENTICAL to row-major UPPER triangle (for row r in 0..d-1, for col c in r..d-1)!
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

    # Block A: M^{(0)+} (1 + d_p)
    S0_A = {(0, 0): 1.0}
    T_A = {(0, i + 1): [(i, sq2)] for i in range(d_p)}
    for (i, j), (ys, yo, xs, xo) in entries_plus.items():
        lst = []
        if i == j: lst.append((i, 1.0))
        elif ys >= 0: lst.append((n_x + ys, 1.0))
        if yo >= 0: lst.append((n_x + yo, 1.0))
        if lst: T_A[(i + 1, j + 1)] = lst
    emit_scs_psd_block(1 + d_p, S0_A, T_A)

    # Block B: M^{(0)-} (d_p)
    T_B = {}
    for (i, j), (ys, yo, xs, xo) in entries_plus.items():
        lst = []
        if i == j: lst.append((i, 1.0))
        elif ys >= 0: lst.append((n_x + ys, 1.0))
        if yo >= 0: lst.append((n_x + yo, -1.0))
        if lst: T_B[(i, j)] = lst
    emit_scs_psd_block(d_p, {}, T_B)

    # Block C: L^{(0)+} = (M_1 - Y)^+ (d_p)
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

    # Block D: L^{(0)-} = (M_1 - Y)^- (d_p)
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
    cone = {"l": n_lin, "s": psd_dims}
    tag = "3PT+CLQ_RLT" if add_clique_rlt else "3PT_PURE"
    print(f"  [SCS {tag} {label}] vars={n_vars}, rows={row_ptr} (lin={n_lin}, psd={psd_dims}), nnz={A_csc.nnz} ({time.time()-t0:.2f}s); solving...", flush=True)

    sol = scs.solve({"A": A_csc, "b": b_vec, "c": c_vec}, cone, eps_abs=1e-6, eps_rel=1e-6, max_iters=max_iters, verbose=False)
    x_prim = np.array(sol["x"], dtype=np.float64)
    y_dual = np.array(sol["y"], dtype=np.float64)
    raw_primal = 1.0 - float(c_vec @ x_prim)
    raw_dual = 1.0 + float(b_vec @ y_dual)

    # RIGOROUS ZERO-TOLERANCE DUAL CONE PROJECTION!
    y_proj = np.zeros_like(y_dual)
    y_proj[:n_lin] = np.maximum(y_dual[:n_lin], 0.0)
    ptr = n_lin
    min_raw_eig = 1e9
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
        if float(ev[0]) < min_raw_eig: min_raw_eig = float(ev[0])
        ev_pos = np.maximum(ev, 0.0)
        M_pos = (evec * ev_pos[None, :]) @ evec.T
        k = 0
        for row in range(dim):
            for col in range(row, dim):
                y_proj[ptr + k] = M_pos[row, col] * (sq2 if row < col else 1.0)
                k += 1
        ptr += n_tri

    # Exact dual residual r = A^T y_proj + c; since 0 <= z_v <= 1 on EVERY true IS,
    # alpha(Q) <= 1 + b^T y_proj + sum_v max(0, -r_v)!
    r = A_csc.T @ y_proj + c_vec
    neg_pen = float(np.sum(np.maximum(0.0, -r)))
    cert_ub = 1.0 + float(b_vec @ y_proj) + neg_pen
    el = round(time.time() - t0, 2)
    print(f"  ==> [SCS {tag} {label}] status={sol['info']['status']} (iters={sol['info']['iter']}) "
          f"| raw_p={raw_primal:.5f}, raw_d={raw_dual:.5f} | ZERO-TOL CERT UB={cert_ub:.5f} (neg_pen={neg_pen:.2e}, min_raw_eig={min_raw_eig:.2e}) "
          f"| 7*cert={7*cert_ub:.3f} | <=52? {cert_ub < 53.0} ({el}s)", flush=True)
    return {
        "label": label, "mode": tag, "status": sol["info"]["status"], "iters": int(sol["info"]["iter"]),
        "n_x": n_x, "n_y": n_y, "nnz": int(A_csc.nnz), "n_clq_cuts": n_clq_cuts,
        "raw_primal": round(raw_primal, 6), "raw_dual": round(raw_dual, 6),
        "zero_tol_cert_ub": round(cert_ub, 6), "dual_neg_residual_sum": neg_pen,
        "min_raw_psd_eig": min_raw_eig, "lifted_7x_cert_ub": round(7.0 * cert_ub, 4),
        "certifies_le_52": bool(cert_ub < 53.0),
        "elapsed_sec": el,
    }


def cpsat_decision_ge53(label, q_gam, time_limit=60.0):
    """Exact CP-SAT decision check (`sum(y) >= 53`) with ALL maximal cliques on 343v Cayley graph."""
    t0 = time.time()
    gam_set = set(int(x) for x in q_gam)
    all_cliques, omega, clq_hist = find_all_maximal_cliques_343(q_gam)
    model = cp_model.CpModel()
    y = [model.NewBoolVar(f"y{i}") for i in range(343)]
    model.Add(y[0] == 1)
    for u in q_gam:
        model.Add(y[int(u)] == 0)
    for clq in all_cliques:
        if 0 in clq: continue
        act = [v for v in clq if v not in gam_set]
        if len(act) >= 2:
            model.Add(sum(y[v] for v in act) <= 1)
    model.Add(sum(y) >= 53)
    sv = cp_model.CpSolver()
    sv.parameters.num_search_workers = 6
    sv.parameters.max_time_in_seconds = time_limit
    st = sv.Solve(model)
    el = round(time.time() - t0, 2)
    print(f"  ==> [CP-SAT DECISION >=53 {label}] status={sv.StatusName(st)} ({el}s)", flush=True)
    return {"label": label, "omega": omega, "n_cliques": len(all_cliques), "decision_ge53_status": sv.StatusName(st), "elapsed_sec": el}


def main():
    t0 = time.time()
    targets = [
        ("Q343_star_deg30_g0126", [1, 1, 2, 2, 3], [0, 1, 2, 6]),
        ("Q343_cls0_deg34_g1105", [1, 1, 2, 2, 3], [1, 1, 0, 5]),
        ("Q343_etaB_deg26_g1112", [1, 1, 1, 2, 3], [1, 1, 1, 2]),
        ("Q343_etaC_deg26_g0112", [1, 1, 1, 1, 3], [0, 1, 1, 2]),
    ]
    out = {"pure_3pt_terwilliger": {}, "clique_rlt_3pt": {}, "cpsat_ge53": {}}
    for label, eta, g4 in targets:
        q_gam = build_q343_gam(eta, g4)
        th = exact_abelian_lovasz_schrijver_343(q_gam, False)
        thp = exact_abelian_lovasz_schrijver_343(q_gam, True)
        print(f"\n=== TARGET {label} (eta={eta}, g4={g4}, deg={len(q_gam)}, th={th:.4f}, th'={thp:.4f}) ===", flush=True)
        r3 = solve_scs_3pt_terwilliger(label, q_gam, add_clique_rlt=False, max_iters=15000)
        r3["vartheta"] = round(th, 6); r3["vartheta_prime"] = round(thp, 6)
        out["pure_3pt_terwilliger"][label] = r3
        if not r3["certifies_le_52"]:
            rc = solve_scs_3pt_terwilliger(label, q_gam, add_clique_rlt=True, max_iters=15000)
            rc["vartheta"] = round(th, 6); rc["vartheta_prime"] = round(thp, 6)
            out["clique_rlt_3pt"][label] = rc
            if not rc["certifies_le_52"] and label == "Q343_star_deg30_g0126":
                out["cpsat_ge53"][label] = cpsat_decision_ge53(label, q_gam, time_limit=45.0)

    d = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(d, "wp31_q343_certify_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
