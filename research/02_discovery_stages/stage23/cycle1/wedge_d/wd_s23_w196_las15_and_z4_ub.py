r"""Stage 23 Cycle 1 - Wedge D Strike D1-B:
  1. Exact Las_{1.5}(W_{196}) (196v, alpha=32, theta'=36.502, theta'_clq=35.327, 2-vtx=35.430)
     exploiting full S_3 x Aut(W_{196}) (98 automorphisms: 2 vertex orbits, 226 pair orbits,
     10,055 independent-triple orbits, 49 tiny 4x4 2-pt Fourier blocks + two 182x182 3-pt PSD blocks!),
     both pure Las_{1.5} and Las_{1.5} + ALL maximal cliques!
  2. Exact Schrijver theta'(Z4_H150_152_4D) and theta'_clq(Z4_H150_152_4D) (566v, |N/H|=16,
     exact Wedderburn halved blocks max_blk=73, ALL 890 maximal cliques, testing < 27 to close
     the last two Order-8 Theorem B2-1M classes cls 150, 152!).
"""

import itertools
import json
import math
import os
import time
import numpy as np
import scipy.sparse as sp
import cvxpy as cp


def is_adj_c7(u, v):
    return u != v and all(((a - b) % 7) in (0, 1, 6) for a, b in zip(u, v))


def bron_kerbosch_all_max_cliques(adj_sets, n):
    r"""Fast bitmask Bron-Kerbosch with Tomita pivot for all maximal cliques."""
    masks = [0] * n
    for i in range(n):
        m = 0
        for j in adj_sets[i]:
            m |= 1 << j
        masks[i] = m
    cliques = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            cliques.append(R)
            return
        PX = P | X
        best_u, best_deg = -1, -1
        tmp = PX
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            deg = (masks[u] & P).bit_count()
            if deg > best_deg:
                best_deg, best_u = deg, u
        cands = P & ~masks[best_u]
        while cands:
            lsb = cands & -cands
            v = lsb.bit_length() - 1
            cands ^= lsb
            bk(R | lsb, P & masks[v], X & masks[v])
            P &= ~lsb
            X |= lsb

    bk(0, (1 << n) - 1, 0)
    return cliques


# =============================================================================
# PART 1: EXACT Las_{1.5}(W_{196}) (S_3 x Aut(W_{196}) = 98 automorphisms!)
# =============================================================================
def solve_las15_w196():
    t0 = time.time()
    w196 = [
        v for v in itertools.product(range(7), repeat=3)
        if (v[0] + 2 * v[1] + 3 * v[2]) % 7 in (0, 1, 2, 3)
    ]
    assert len(w196) == 196
    v_to_idx = {v: i for i, v in enumerate(w196)}

    def layer(v):
        return (v[0] + 2 * v[1] + 3 * v[2]) % 7

    def canon_pair(a, b):
        cands = []
        for x, y in ((a, b), (b, a)):
            rx = layer(x)
            if rx in (2, 3):
                x = ((3 - x[0]) % 7, (-x[1]) % 7, (-x[2]) % 7)
                y = ((3 - y[0]) % 7, (-y[1]) % 7, (-y[2]) % 7)
                rx = 3 - rx
            dx, dy, dz = x[0] - rx, x[1], x[2]
            y2 = ((y[0] - dx) % 7, (y[1] - dy) % 7, (y[2] - dz) % 7)
            cands.append((rx, y2))
        return min(cands)

    def canon_triple(a, b, c):
        cands = []
        for x, y, z in itertools.permutations((a, b, c)):
            rx = layer(x)
            if rx in (2, 3):
                x = ((3 - x[0]) % 7, (-x[1]) % 7, (-x[2]) % 7)
                y = ((3 - y[0]) % 7, (-y[1]) % 7, (-y[2]) % 7)
                z = ((3 - z[0]) % 7, (-z[1]) % 7, (-z[2]) % 7)
                rx = 3 - rx
            dx, dy, dz = x[0] - rx, x[1], x[2]
            y2 = ((y[0] - dx) % 7, (y[1] - dy) % 7, (y[2] - dz) % 7)
            z2 = ((z[0] - dx) % 7, (z[1] - dy) % 7, (z[2] - dz) % 7)
            if y2 > z2:
                y2, z2 = z2, y2
            cands.append((rx, y2, z2))
        return min(cands)

    # Enumerate exact 226 pair orbits & 10,055 triple orbits
    pair_map = {}
    triple_map = {}
    u_reps = [(0, 0, 0), (1, 0, 0)]
    rem_lists = []
    block_entries = []  # for each r in {0, 1}: list of (row, col, var_type, var_idx)
    for r, u in enumerate(u_reps):
        rem = [v for v in w196 if v != u and not is_adj_c7(u, v)]
        assert len(rem) == 181
        rem_lists.append(rem)
        p_idx_list = []
        for i, vi in enumerate(rem):
            cpair = canon_pair(u, vi)
            if cpair not in pair_map:
                pair_map[cpair] = len(pair_map)
            p_idx_list.append(pair_map[cpair])
        t_entries = []
        for i in range(181):
            vi = rem[i]
            for j in range(i + 1, 181):
                vj = rem[j]
                if not is_adj_c7(vi, vj):
                    ct = canon_triple(u, vi, vj)
                    if ct not in triple_map:
                        triple_map[ct] = len(triple_map)
                    t_entries.append((i + 1, j + 1, triple_map[ct]))
        block_entries.append((p_idx_list, t_entries))

    n_p = len(pair_map)
    n_t = len(triple_map)
    assert n_p == 226 and n_t == 10055
    print(f"[W_196 Las_1.5] n=196, v_orbs=2, pair_orbs={n_p}, triple_orbs={n_t} (setup {time.time()-t0:.2f}s)", flush=True)

    # Build sparse mapping matrices for the two 182x182 3-point PSD blocks M^{(0)}, M^{(1)}!
    # Combined variable vector z = [y_0, y_1, p_0..p_{225}, t_0..t_{10054}] (length 2 + 226 + 10055 = 10,283)!
    n_vars = 2 + n_p + n_t
    m_blk = 182
    S_blks = []
    for r in (0, 1):
        p_idx_list, t_entries = block_entries[r]
        rows = [0]
        cols = [r]
        vals = [1.0]
        for i, pid in enumerate(p_idx_list):
            vcol = 2 + pid
            # (0, i+1), (i+1, 0), (i+1, i+1)
            rows.extend([0 * m_blk + (i + 1), (i + 1) * m_blk + 0, (i + 1) * m_blk + (i + 1)])
            cols.extend([vcol, vcol, vcol])
            vals.extend([1.0, 1.0, 1.0])
        for i1, j1, tid in t_entries:
            vcol = 2 + n_p + tid
            rows.extend([i1 * m_blk + j1, j1 * m_blk + i1])
            cols.extend([vcol, vcol])
            vals.extend([1.0, 1.0])
        S_blks.append(sp.csc_matrix((vals, (rows, cols)), shape=(m_blk * m_blk, n_vars)))

    # Build 2-point PSD blocks via exact 2D DFT on H_0 = Z_7^2 (layers r in {0,1,2,3})!
    # Parametrize vertex by (r, a, b) -> v = ((r - 2a - 3b) % 7, a, b).
    def v_from_rab(r, a, b):
        return ((r - 2 * a - 3 * b) % 7, a, b)

    # Precompute for each (r1, r2, da, db) in {0..3}x{0..3}xZ_7^2 which var_col it corresponds to (or None if edge)!
    # Note: X_{u, v} where u = (r1, 0, 0), v = (r2, da, db):
    grid_var = {}
    for r1 in range(4):
        u = v_from_rab(r1, 0, 0)
        for r2 in range(4):
            for da in range(7):
                for db in range(7):
                    v = v_from_rab(r2, da, db)
                    if u == v:
                        grid_var[(r1, r2, da, db)] = 0 if r1 in (0, 3) else 1
                    elif not is_adj_c7(u, v):
                        grid_var[(r1, r2, da, db)] = 2 + pair_map[canon_pair(u, v)]

    # Build exact 2-pt PSD blocks for k=(0,0) (5x5 real with apex 1!) and 24 nonzero pairs {k, -k} (8x8 real equiv of 4x4 Hermitian)!
    k_list = list(itertools.product(range(7), repeat=2))
    seen_k = set()
    fourier_blocks = []  # list of (is_k0, S_real_csc)
    for ka, kb in k_list:
        neg_k = ((-ka) % 7, (-kb) % 7)
        if (ka, kb) in seen_k:
            continue
        seen_k.add((ka, kb))
        seen_k.add(neg_k)
        if ka == 0 and kb == 0:
            # 5x5 real block on [apex=0, r=0,1,2,3]:
            # Entry (0,0) = 1; (0, r+1) = (r+1, 0) = 49 * y_{r} (scaled by 1/49 -> (0,0)=1/49, (0,r+1)=y_r, (r1+1,r2+1)=sum_{da,db} X(r1,r2,da,db))!
            # Wait: check exact Fourier scaling!
            # The k=0 unit eigenvector for layer r is u_r = (1/7) * 1_{layer r} (norm 1!).
            # Then u_{r1}^T X u_{r2} = (1/49) * 49 * sum_{da,db} X((r1,0,0), (r2,da,db)) = sum_{da,db} X(r1,r2,da,db)!
            # And the cross term with apex 1 is x^T u_r = (1/7) * 49 * y_r = 7 * y_r!
            # Check for single IS S with |S cap layer r| = s_r: y_r = s_r / 49, x^T u_r = s_r / 7, u_r^T X u_r = s_r^2 / 49 = (s_r/7)^2 -> EXACT!
            rows, cols, vals = [], [], []
            for r in range(4):
                vc = 0 if r in (0, 3) else 1
                rows.extend([0 * 5 + (r + 1), (r + 1) * 5 + 0])
                cols.extend([vc, vc])
                vals.extend([7.0, 7.0])
            for r1 in range(4):
                for r2 in range(4):
                    for da in range(7):
                        for db in range(7):
                            vc = grid_var.get((r1, r2, da, db))
                            if vc is not None:
                                rows.append((r1 + 1) * 5 + (r2 + 1))
                                cols.append(vc)
                                vals.append(1.0)
            S0 = sp.csc_matrix((vals, (rows, cols)), shape=(25, n_vars))
            fourier_blocks.append((True, 5, S0))
        else:
            # 4x4 Hermitian block H(k) = Re + i*Im -> 8x8 real symmetric [[Re, -Im], [Im, Re]] >> 0!
            # H_{r1, r2}(k) = sum_{da, db} X(r1, r2, da, db) * exp(-2pi i (ka*da + kb*db)/7)
            rows, cols, vals = [], [], []
            for r1 in range(4):
                for r2 in range(4):
                    for da in range(7):
                        for db in range(7):
                            vc = grid_var.get((r1, r2, da, db))
                            if vc is None:
                                continue
                            ang = -2.0 * math.pi * (ka * da + kb * db) / 7.0
                            cr, ci = math.cos(ang), math.sin(ang)
                            # Top-left Re: (r1, r2), Bot-right Re: (r1+4, r2+4)
                            # Top-right -Im: (r1, r2+4), Bot-left +Im: (r1+4, r2)
                            if abs(cr) > 1e-14:
                                rows.extend([r1 * 8 + r2, (r1 + 4) * 8 + (r2 + 4)])
                                cols.extend([vc, vc])
                                vals.extend([cr, cr])
                            if abs(ci) > 1e-14:
                                rows.extend([r1 * 8 + (r2 + 4), (r1 + 4) * 8 + r2])
                                cols.extend([vc, vc])
                                vals.extend([-ci, ci])
            Sk = sp.csc_matrix((vals, (rows, cols)), shape=(64, n_vars))
            fourier_blocks.append((False, 8, Sk))

    # Also find ALL maximal cliques of W_196 to test Las_{1.5} + Clq!
    adj_w = [set() for _ in range(196)]
    for i in range(196):
        for j in range(i + 1, 196):
            if is_adj_c7(w196[i], w196[j]):
                adj_w[i].add(j)
                adj_w[j].add(i)
    clqs = bron_kerbosch_all_max_cliques(adj_w, 196)
    # Build unique 2-pt clique rows: for each clique C not containing u_r, sum_{v in C \ N[u_r]} y_{u_r, v} <= y_r!
    # Wait: also 1-pt clique bound: sum_{v in C} y_{v} <= 1!
    clq_rows_set = set()
    for mask in clqs:
        verts_c = [i for i in range(196) if (mask & (1 << i))]
        n0 = sum(1 for i in verts_c if layer(w196[i]) in (0, 3))
        n1 = len(verts_c) - n0
        clq_rows_set.add((n0, n1))
    print(f"  W_196 maximal cliques: {len(clqs)} (max size={max(m.bit_count() for m in clqs)}, 1-pt profiles={sorted(clq_rows_set)})", flush=True)

    # Solve pure Las_{1.5}(W_196) AND Las_{1.5} + 1-pt/2-pt maximal clique cuts!
    results = {}
    for mode in ["Las1.5_pure", "Las1.5_plus_clq"]:
        t_s = time.time()
        z = cp.Variable(n_vars, nonneg=True)
        cons = []
        # Two 182x182 3-pt PSD blocks!
        for r in (0, 1):
            Mr = cp.reshape(S_blks[r] @ z, (m_blk, m_blk), order="C")
            cons.append(Mr >> 0)
        # 25 2-pt Fourier PSD blocks!
        for is_k0, dim_f, Sf in fourier_blocks:
            Mf = cp.reshape(Sf @ z, (dim_f, dim_f), order="C")
            if is_k0:
                E00 = np.zeros((5, 5))
                E00[0, 0] = 1.0
                cons.append(E00 + Mf >> 0)
            else:
                cons.append(Mf >> 0)
        if mode == "Las1.5_plus_clq":
            # Add ALL 1-pt clique inequalities (n0*y0 + n1*y1 <= 1) AND ALL 2-pt clique inequalities
            # sum_{v in C \ N[u_r]} y_{u_r, v} <= y_r for r in {0, 1}!
            for n0, n1 in clq_rows_set:
                cons.append(n0 * z[0] + n1 * z[1] <= 1.0)
            # Deduplicate 2-pt clique rows on z!
            c2_rows_r = []
            c2_cols_c = []
            c2_vals = []
            seen_c2 = set()
            row_id = 0
            for r, u in enumerate(u_reps):
                u_idx = v_to_idx[u]
                for mask in clqs:
                    if mask & (1 << u_idx):
                        continue
                    # Collect non-neighbors of u in clique C
                    pids = []
                    tmp = mask
                    while tmp:
                        lsb = tmp & -tmp
                        vi = lsb.bit_length() - 1
                        tmp ^= lsb
                        if not is_adj_c7(u, w196[vi]):
                            pids.append(pair_map[canon_pair(u, w196[vi])])
                    if len(pids) >= 2:
                        key = (r, tuple(sorted(pids)))
                        if key not in seen_c2:
                            seen_c2.add(key)
                            # sum p_id - y_r <= 0
                            c2_rows_r.append(row_id); c2_cols_c.append(r); c2_vals.append(-1.0)
                            for pid in pids:
                                c2_rows_r.append(row_id); c2_cols_c.append(2 + pid); c2_vals.append(1.0)
                            row_id += 1
            if row_id > 0:
                C2_mat = sp.csc_matrix((c2_vals, (c2_rows_r, c2_cols_c)), shape=(row_id, n_vars))
                cons.append(C2_mat @ z <= 0.0)
                print(f"  Added {row_id} distinct 2-pt maximal-clique inequalities to W_196 Las_1.5!", flush=True)

        obj = cp.Maximize(98.0 * z[0] + 98.0 * z[1])
        prob = cp.Problem(obj, cons)
        prob.solve(solver=cp.SCS, eps=1e-6, max_iters=12000, verbose=False)

        # Independently check primal min eigenvalue & rigorous dual UB!
        zv = z.value
        min_ev = 1e9
        if zv is not None:
            for r in (0, 1):
                Mr_val = (S_blks[r] @ zv).reshape(m_blk, m_blk)
                Mr_val = 0.5 * (Mr_val + Mr_val.T)
                min_ev = min(min_ev, float(np.min(np.linalg.eigvalsh(Mr_val))))

        # Compute rigorous dual UB for Las1.5_pure (and +clq):
        # Lagrangian: obj = c^T z + sum_i <Z_i, M_i(z)> + sum_j mu_j (b_j - A_j z)
        # Constant term = (Z_{k0})_{0,0} + sum_{1-pt clq} mu_1pt!
        c_vec = np.zeros(n_vars)
        c_vec[0] = 98.0
        c_vec[1] = 98.0
        const_dual = 0.0
        idx_c = 0
        for r in (0, 1):
            Zr = cons[idx_c].dual_value
            Zr = 0.5 * (Zr + Zr.T)
            vals, vecs = np.linalg.eigh(Zr)
            Zr_psd = (vecs * np.maximum(vals, 0.0)) @ vecs.T
            c_vec += S_blks[r].T @ Zr_psd.reshape(-1)
            idx_c += 1
        for is_k0, dim_f, Sf in fourier_blocks:
            Zf = cons[idx_c].dual_value
            Zf = 0.5 * (Zf + Zf.T)
            vals, vecs = np.linalg.eigh(Zf)
            Zf_psd = (vecs * np.maximum(vals, 0.0)) @ vecs.T
            if is_k0:
                const_dual += float(Zf_psd[0, 0])
            c_vec += Sf.T @ Zf_psd.reshape(-1)
            idx_c += 1
        if mode == "Las1.5_plus_clq":
            for n0, n1 in clq_rows_set:
                mu = max(float(cons[idx_c].dual_value), 0.0)
                const_dual += mu
                c_vec[0] -= mu * n0
                c_vec[1] -= mu * n1
                idx_c += 1
            if idx_c < len(cons):
                mu2 = np.maximum(cons[idx_c].dual_value, 0.0)
                c_vec -= C2_mat.T @ mu2
        # Every variable z_k in a valid IS satisfies 0 <= z_k <= 1!
        # Wait: z[0], z[1] <= 1, p <= 1, t <= 1! So pad = sum(max(c_vec, 0)) gives 100% rigorous UB!
        max_viol = float(np.max(c_vec))
        dual_ub = const_dual + float(np.sum(np.maximum(c_vec, 0.0)))
        results[mode] = {
            "status": str(prob.status),
            "primal_val": None if prob.value is None else float(prob.value),
            "dual_cert_ub": dual_ub,
            "max_dual_viol": max_viol,
            "min_eig_3pt": min_ev,
            "y0_outer": None if zv is None else float(zv[0]),
            "y1_inner": None if zv is None else float(zv[1]),
            "elapsed_s": time.time() - t_s,
        }
        print(
            f"  [W_196 {mode}] status={prob.status}, val={prob.value:.6f}, dual_cert_ub={dual_ub:.6f} "
            f"(max_viol={max_viol:.2e}, min_eig={min_ev:.2e}, y0={zv[0]:.5f}, y1={zv[1]:.5f}) [{time.time()-t_s:.1f}s]",
            flush=True,
        )
    return results


# =============================================================================
# PART 2: Z4_H150_152_4D (566v, |N/H|=16) Exact theta', theta'_clq, 1-vtx UB!
# =============================================================================
def solve_z4_h150_152_suite():
    t0 = time.time()

    def compose(g1, g2):
        p1, s1 = g1; p2, s2 = g2
        return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))

    def inv_el(g):
        p, s = g; ip = [0] * 4; is_ = [0] * 4
        for k in range(4): ip[p[k]] = k; is_[p[k]] = s[k]
        return (tuple(ip), tuple(is_))

    def apply_el(pt, g):
        p, s = g
        return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))

    def gen_group(gens):
        G = {((0, 1, 2, 3), (1, 1, 1, 1))}
        while True:
            add = {compose(a, b) for a in G for b in gens} - G
            if not add:
                break
            G |= add
        return sorted(G)

    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    H = gen_group([g_z4])
    H_set = set(H)
    B4 = [(p, tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))) for p in itertools.permutations(range(4)) for fm in range(16)]
    N_elems = [g for g in B4 if all(compose(compose(g, h), inv_el(g)) in H_set for h in H)]
    cosets, cov = [], set()
    for g in N_elems:
        if g not in cov:
            cosets.append(g)
            for h in H:
                cov.add(compose(g, h))

    pts4 = list(itertools.product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    d4 = [dt for dt in itertools.product((-1, 0, 1), repeat=4) if any(dt)]
    vis = [-1] * len(pts4)
    orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0:
            continue
        oid = len(orbs)
        orb = sorted({p2i[apply_el(p, h)] for h in H})
        for qi in orb:
            vis[qi] = oid
        orbs.append(orb)
    valid, omap = [], {}
    for oid, orb in enumerate(orbs):
        if len(orb) != 4:
            continue
        oset = set(orb)
        p0 = pts4[orb[0]]
        if all(p2i[tuple((p0[k] + dt[k]) % 7 for k in range(4))] not in oset for dt in d4):
            omap[oid] = len(valid)
            valid.append(oid)
    n = len(valid)
    assert n == 566
    adj = [set() for _ in range(n)]
    for u, oid in enumerate(valid):
        for vi in orbs[oid]:
            p = pts4[vi]
            for dt in d4:
                v = omap.get(vis[p2i[tuple((p[k] + dt[k]) % 7 for k in range(4))]])
                if v is not None and v != u:
                    adj[u].add(v)
    N_perms = [[omap[vis[p2i[apply_el(pts4[orbs[oid][0]], g)]]] for oid in valid] for g in cosets]
    assert len(N_perms) == 16

    # Build ALL maximal cliques of Z4_H150_152_4D!
    clqs = bron_kerbosch_all_max_cliques(adj, n)
    print(f"\n[Z4_H150_152_4D] n={n}, |N/H|=16, max_cliques={len(clqs)}, max_omega={max(m.bit_count() for m in clqs)} ({time.time()-t0:.2f}s)", flush=True)

    # Solve EXACT Schrijver theta' AND theta'_clq (with ALL 890 maximal cliques + 2-pt clique cuts!)
    # Directly in N/H-symmetrized inhomogeneous moment form X >> 0 (567x567 -> halved Wedderburn blocks max_blk=73!)
    # Wait: even simpler! Under N/H (16 elements), every N/H-invariant matrix X (566x566) has
    # X_{uu} = y_{orb(u)} (52 vertex orbits!) and X_{uv} = p_{orb(u,v)} (non-edge orbits)!
    # Let's build the exact N/H Wedderburn blocks (including apex 1 in trivial block!) cleanly!
    pm_to_idx = {tuple(pm): i for i, pm in enumerate(N_perms)}
    id_idx = next(i for i in range(16) if all(N_perms[i][u] == u for u in range(n)))
    G_mul = [[pm_to_idx[tuple(N_perms[i][N_perms[j][u]] for u in range(n))] for j in range(16)] for i in range(16)]
    G_inv = [next(j for j in range(16) if G_mul[i][j] == id_idx) for i in range(16)]
    cclasses, seen_g = [], set()
    for g in range(16):
        if g in seen_g:
            continue
        cc = sorted({G_mul[G_mul[h][g]][G_inv[h]] for h in range(16)})
        for x in cc:
            seen_g.add(x)
        cclasses.append(cc)

    P_mats = []
    for pm in N_perms:
        P = np.zeros((n, n), dtype=np.float64)
        for u in range(n):
            P[pm[u], u] = 1.0
        P_mats.append(P)
    rng = np.random.default_rng(12345)
    C_rand = np.zeros((n, n), dtype=np.float64)
    for cc in cclasses:
        Ck = sum(P_mats[g] for g in cc)
        C_rand += rng.normal() * (Ck + Ck.T)
    evals, evecs = np.linalg.eigh(C_rand)
    raw_blocks = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and abs(evals[j] - evals[i]) < 1e-5:
            j += 1
        raw_blocks.append(evecs[:, i:j])
        i = j

    # Halve the 2D irrep blocks (146 -> 73, 128 -> 64) using a non-central involution!
    blocks = []
    triv_idx = None
    for B in raw_blocks:
        db = B.shape[1]
        if db >= 100:
            for gi in range(16):
                if G_mul[gi][gi] != id_idx or gi == id_idx:
                    continue
                M_inv = B.T @ P_mats[gi] @ B
                ev_i, ec_i = np.linalg.eigh(0.5 * (M_inv + M_inv.T))
                n_pos = int(np.sum(ev_i > 0.5))
                if 0 < n_pos < db and n_pos * 2 == db:
                    blocks.append((2, B @ ec_i[:, ev_i > 0.5]))
                    break
        else:
            # Check if trivial block (contains all-ones vector)
            ones = np.ones(n)
            if np.max(np.abs(ones - B @ (B.T @ ones))) < 1e-9:
                triv_idx = len(blocks)
            blocks.append((1, B))
    assert triv_idx is not None
    print("  N/H Wedderburn blocks (mult, dim):", [(m, B.shape[1]) for m, B in blocks], flush=True)

    # Enumerate vertex orbits (52) and non-edge pair orbits under N/H!
    v_orb_id = {}
    v_orb_verts = []
    for u in range(n):
        if u in v_orb_id:
            continue
        oid = len(v_orb_verts)
        orb = sorted({pm[u] for pm in N_perms})
        for w in orb:
            v_orb_id[w] = oid
        v_orb_verts.append(orb)
    n_vo = len(v_orb_verts)
    assert n_vo == 52

    ne_orb_map = {}
    ne_orb_pairs = []
    for u in range(n):
        for v in range(u + 1, n):
            if v in adj[u]:
                continue
            key = min((min(pm[u], pm[v]), max(pm[u], pm[v])) for pm in N_perms)
            if key not in ne_orb_map:
                ne_orb_map[key] = len(ne_orb_pairs)
                ne_orb_pairs.append([])
            ne_orb_pairs[ne_orb_map[key]].append((u, v))
    n_ne = len(ne_orb_pairs)
    print(f"  Z4 vertex orbits={n_vo}, non-edge pair orbits={n_ne}", flush=True)

    # Project diagonal & non-edge orbits onto every halved Wedderburn block!
    # Solve in INHOMOGENEOUS PRIMAL form:
    #   max sum_vo |O_vo| * y_vo  s.t. X_triv_aug >> 0, X_b >> 0, y >= 0, p_ne >= 0,
    #   + ALL 890 maximal 1-pt clique inequalities sum_{u in C} y_{orb(u)} <= 1,
    #   + ALL 2-pt maximal clique inequalities sum_{v in C \ N[u]} p_{orb(u,v)} <= y_{orb(u)}!
    Q_triv = blocks[triv_idx][1]
    v_triv_vecs = np.zeros((n_vo, Q_triv.shape[1]), dtype=np.float64)
    for oid, vs in enumerate(v_orb_verts):
        ind = np.zeros(n)
        ind[vs] = 1.0
        v_triv_vecs[oid] = Q_triv.T @ ind

    blk_projs = []
    for bi, (mult, Q) in enumerate(blocks):
        r = Q.shape[1]
        triu_r, triu_c = np.triu_indices(r)
        D_t = np.zeros((n_vo, len(triu_r)), dtype=np.float64)
        for oid, vs in enumerate(v_orb_verts):
            idx = np.array(vs, dtype=np.int32)
            M = Q[idx].T @ Q[idx]
            D_t[oid] = M[triu_r, triu_c]
        P_t = np.zeros((n_ne, len(triu_r)), dtype=np.float64)
        for pid, pairs in enumerate(ne_orb_pairs):
            ii = np.array([p[0] for p in pairs], dtype=np.int32)
            jj = np.array([p[1] for p in pairs], dtype=np.int32)
            M = Q[ii].T @ Q[jj]
            M += M.T
            P_t[pid] = M[triu_r, triu_c]
        blk_projs.append((r, triu_r, triu_c, D_t, P_t))

    def unpack_triu_cvx(vec, r, tr, tc):
        rows, cols = [], []
        for k, (i, j) in enumerate(zip(tr.tolist(), tc.tolist())):
            rows.append(i * r + j); cols.append(k)
            if i != j:
                rows.append(j * r + i); cols.append(k)
        S = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r * r, len(tr)))
        return cp.reshape(S @ vec, (r, r), order="C")

    # Build deduplicated 1-pt maximal clique rows & 2-pt maximal clique rows!
    c1_set = set()
    for mask in clqs:
        row = [0] * n_vo
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            row[v_orb_id[u]] += 1
        c1_set.add(tuple(row))
    C1 = np.array(sorted(c1_set), dtype=np.float64)

    # Deduplicated 2-pt maximal clique rows: for each vertex orbit rep u0 and each clique C not containing u0:
    # sum_{v in C \ N[u0]} p_{u0, v} <= y_{u0}!
    c2_rows, c2_cols, c2_vals = [], [], []
    seen_c2 = set()
    n_c2 = 0
    for oid, vs in enumerate(v_orb_verts):
        u0 = vs[0]
        for mask in clqs:
            if mask & (1 << u0):
                continue
            pids = []
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                v = lsb.bit_length() - 1
                tmp ^= lsb
                if v not in adj[u0]:
                    key = min((min(pm[u0], pm[v]), max(pm[u0], pm[v])) for pm in N_perms)
                    pids.append(ne_orb_map[key])
            if len(pids) >= 2:
                ck = (oid, tuple(sorted(pids)))
                if ck not in seen_c2:
                    seen_c2.add(ck)
                    c2_rows.append(n_c2); c2_cols.append(oid); c2_vals.append(-1.0)
                    for pid in pids:
                        c2_rows.append(n_c2); c2_cols.append(n_vo + pid); c2_vals.append(1.0)
                    n_c2 += 1
    C2 = sp.csc_matrix((c2_vals, (c2_rows, c2_cols)), shape=(n_c2, n_vo + n_ne))
    print(f"  Z4 clique cuts: {len(C1)} distinct 1-pt cliques, {n_c2} distinct 2-pt clique-conditioned cuts", flush=True)

    vo_sizes = np.array([len(vs) for vs in v_orb_verts], dtype=np.float64)
    z4_res = {}
    active_c2_idx = np.array([], dtype=np.int32)
    last_yp = None
    for mode in ["theta", "theta_prime", "theta_prime_1pt_clq", "theta_prime_1pt_2pt_clq_r1", "theta_prime_1pt_2pt_clq_r2"]:
        ts = time.time()
        if mode.startswith("theta_prime_1pt_2pt_clq"):
            # Find top violated 2-pt clique cuts from previous solution!
            assert last_yp is not None
            viols = C2 @ last_yp
            bad = np.nonzero(viols > 1e-4)[0]
            if bad.size == 0:
                print(f"  [Z4 {mode}] ZERO violated 2-pt clique cuts (max_viol={float(np.max(viols)):.2e}) — converged!", flush=True)
                z4_res[mode] = {"converged_zero_viol": True, "max_2pt_clq_viol": float(np.max(viols))}
                break
            top_k = bad[np.argsort(-viols[bad])[:600]]
            active_c2_idx = np.unique(np.concatenate([active_c2_idx, top_k]))
            print(f"  [Z4 {mode}] violated={bad.size}, max_viol={float(np.max(viols)):.4f}, active_2pt_cuts={active_c2_idx.size}", flush=True)

        y_var = cp.Variable(n_vo, nonneg=True)
        p_var = cp.Variable(n_ne, nonneg=(mode != "theta"))
        cons = []
        psd_cons = []
        for bi, (r, tr, tc, Dt, Pt) in enumerate(blk_projs):
            M_blk = unpack_triu_cvx(y_var @ Dt + p_var @ Pt, r, tr, tc)
            if bi == triv_idx:
                v = y_var @ v_triv_vecs
                top = cp.hstack([cp.Constant(np.array([1.0])), v])
                bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
                cb = (cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot]) >> 0)
            else:
                cb = (M_blk >> 0)
            psd_cons.append(cb)
            cons.append(cb)
        if "1pt_clq" in mode:
            cons.append(C1 @ y_var <= 1.0)
        C2_act = None
        if mode.startswith("theta_prime_1pt_2pt_clq") and active_c2_idx.size > 0:
            C2_act = C2[active_c2_idx]
            cons.append(C2_act @ cp.hstack([y_var, p_var]) <= 0.0)
        prob = cp.Problem(cp.Maximize(vo_sizes @ y_var), cons)
        prob.solve(solver=cp.SCS, use_indirect=True, eps=1e-6, max_iters=10000, verbose=False)
        if y_var.value is not None and p_var.value is not None:
            last_yp = np.concatenate([y_var.value, p_var.value])

        # Rigorous dual UB certification!
        c_y = vo_sizes.copy()
        c_p = np.zeros(n_ne)
        const_d = 0.0
        for bi, (r, tr, tc, Dt, Pt) in enumerate(blk_projs):
            Zb = psd_cons[bi].dual_value
            Zb = 0.5 * (Zb + Zb.T)
            vals, vecs = np.linalg.eigh(Zb)
            Zb_psd = (vecs * np.maximum(vals, 0.0)) @ vecs.T
            w_triu = np.where(tr == tc, 1.0, 2.0)
            if bi == triv_idx:
                const_d += float(Zb_psd[0, 0])
                z_vec = Zb_psd[1:, 1:][tr, tc] * w_triu
                c_y += 2.0 * (v_triv_vecs @ Zb_psd[0, 1:]) + (Dt @ z_vec)
                c_p += Pt @ z_vec
            else:
                z_vec = Zb_psd[tr, tc] * w_triu
                c_y += Dt @ z_vec
                c_p += Pt @ z_vec
        idx_c = len(blk_projs)
        if "1pt_clq" in mode:
            mu1 = np.maximum(cons[idx_c].dual_value, 0.0)
            const_d += float(np.sum(mu1))
            c_y -= C1.T @ mu1
            idx_c += 1
        if C2_act is not None:
            mu2 = np.maximum(cons[idx_c].dual_value, 0.0)
            grad2 = C2_act.T @ mu2
            c_y -= grad2[:n_vo]
            c_p -= grad2[n_vo:]
        pad_y = float(np.sum(np.maximum(c_y, 0.0)))
        pad_p = float(np.sum(np.maximum(c_p, 0.0))) if mode != "theta" else float(np.sum(np.abs(c_p)))
        dual_ub = const_d + pad_y + pad_p

        z4_res[mode] = {
            "status": str(prob.status),
            "primal_val": float(prob.value),
            "dual_cert_ub": dual_ub,
            "max_y_viol": float(np.max(c_y)),
            "max_p_viol": float(np.max(c_p)) if mode != "theta" else float(np.max(np.abs(c_p))),
            "n_active_2pt_cuts": int(active_c2_idx.size),
            "elapsed_s": time.time() - ts,
        }
        print(
            f"  [Z4 {mode:26s}] status={prob.status}, val={prob.value:.6f}, dual_ub={dual_ub:.6f} [{time.time()-ts:.1f}s]",
            flush=True,
        )

    return z4_res


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "2"
    os.environ["OMP_NUM_THREADS"] = "2"
    out = {}
    out["W_196_Las15"] = solve_las15_w196()
    out["Z4_H150_152_4D_suite"] = solve_z4_h150_152_suite()
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d/wd_s23_w196_las15_and_z4_ub.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved W_196 Las_1.5 & Z4 suite to {out_path}", flush=True)


if __name__ == "__main__":
    main()
