import os
os.environ["OMP_NUM_THREADS"] = "10"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import math
import time
from collections import deque
import numpy as np
from scipy.fft import rfftn
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from ortools.sat.python import cp_model

DIR = "/home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate2_hc1"
PI_ORTHO = np.array([0, 3, 6, 1, 5, 4, 2], dtype=np.int32)
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_LOV = (7.0 - THETA) / 2.0
LAM_1D = np.array([THETA + 2.0 * C_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
LAM_1D[3] = 0.0
LAM_1D[4] = 0.0
W26 = 3.258840066218353


def decode_id_vec(cid, dim_q):
    v = np.zeros(dim_q, dtype=np.int32)
    t = int(cid)
    for j in range(dim_q - 1, -1, -1):
        v[j] = t % 7
        t //= 7
    return v


def build_g310_flavors():
    R = np.array([
        [1,0,0, 6,1,4,0,2,4,5],
        [0,1,0, 1,2,6,3,2,3,4],
        [0,0,1, 0,4,5,6,2,2,0]
    ], dtype=np.int32)
    U3 = np.array(np.meshgrid(*([range(7)] * 3), indexing="ij")).reshape(3, -1).T
    base = (U3 @ R) % 7
    t05 = (U3[:, 1] + 5 * U3[:, 2]) % 7
    t18 = (U3[:, 0] + 2 * U3[:, 2]) % 7
    b05 = (t05 == 0).astype(np.int32)
    b18 = (t18 == 0).astype(np.int32)
    p05 = PI_ORTHO[t05]
    p18 = PI_ORTHO[t18]

    flavs = [base.copy() for _ in range(5)]
    flavs[1][:, 0] = (flavs[1][:, 0] + b05) % 7
    flavs[1][:, 5] = (flavs[1][:, 5] + 2 * b05) % 7
    flavs[2][:, 1] = (flavs[2][:, 1] + b18) % 7
    flavs[2][:, 8] = (flavs[2][:, 8] + b18) % 7
    flavs[3][:, 0] = (flavs[3][:, 0] + p05) % 7
    flavs[3][:, 5] = (flavs[3][:, 5] + 2 * p05) % 7
    flavs[4][:, 1] = (flavs[4][:, 1] + p18) % 7
    flavs[4][:, 8] = (flavs[4][:, 8] + p18) % 7
    return flavs


def build_g28_flavors():
    R = np.array([
        [1,0,4,2,1,2,5,2],
        [0,1,5,3,1,5,3,1]
    ], dtype=np.int32)
    U2 = np.array(np.meshgrid(*([range(7)] * 2), indexing="ij")).reshape(2, -1).T
    base = (U2 @ R) % 7
    t = (U2[:, 0] + U2[:, 1]) % 7
    b = (t == 0).astype(np.int32)
    p = PI_ORTHO[t]

    flavs = [base.copy() for _ in range(5)]
    flavs[1][:, 0] = (flavs[1][:, 0] + b) % 7
    flavs[2][:, 1] = (flavs[2][:, 1] + b) % 7
    flavs[3][:, 0] = (flavs[3][:, 0] + p) % 7
    flavs[4][:, 1] = (flavs[4][:, 1] + p) % 7
    return flavs


def decode_cf_points(cf_list, flavs, d, k):
    L_sz = flavs[0].shape[0]
    dim_q = d - k
    pts_list = []
    for cid, fl in cf_list:
        rep = np.zeros(d, dtype=np.int32)
        rep[k:] = decode_id_vec(cid, dim_q)
        pts_list.append((flavs[fl] + rep) % 7)
    if not pts_list:
        return np.zeros((0, d), dtype=np.int32)
    return np.vstack(pts_list)


def find_all_edges_spatial(pts, d):
    """Exact collision graph in C_7^d via 3D (x0, x1, x2) spatial bucketing (<1s)."""
    M = pts.shape[0]
    if M <= 1:
        return []
    b_ids = pts[:, 0] * 49 + pts[:, 1] * 7 + pts[:, 2]
    buckets = [[] for _ in range(343)]
    for idx, bid in enumerate(b_ids):
        buckets[int(bid)].append(idx)
    b_arrs = [np.array(b, dtype=np.int32) for b in buckets]

    edges = []
    nbr_offsets = [-1, 0, 1]
    for b0 in range(7):
        for b1 in range(7):
            for b2 in range(7):
                ba = b0 * 49 + b1 * 7 + b2
                idx_a = b_arrs[ba]
                if len(idx_a) == 0:
                    continue
                pa = pts[idx_a]
                # Compare within same bucket and against unordered >= neighbor buckets
                seen_bb = set()
                for d0 in nbr_offsets:
                    for d1 in nbr_offsets:
                        for d2 in nbr_offsets:
                            bb = ((b0 + d0) % 7) * 49 + ((b1 + d1) % 7) * 7 + ((b2 + d2) % 7)
                            if bb < ba or bb in seen_bb:
                                continue
                            seen_bb.add(bb)
                            idx_b = b_arrs[bb]
                            if len(idx_b) == 0:
                                continue
                            pb = pts[idx_b]
                            # Vectorized sequential check on remaining coords 3..d-1
                            d3 = np.abs(pa[:, None, 3] - pb[None, :, 3])
                            m = (d3 <= 1) | (d3 == 6)
                            for ax in range(4, d):
                                if not np.any(m):
                                    break
                                da = np.abs(pa[:, None, ax] - pb[None, :, ax])
                                m &= ((da <= 1) | (da == 6))
                            if ba == bb:
                                m = np.triu(m, k=1)
                            rs, cs = np.nonzero(m)
                            for r, c in zip(rs, cs):
                                u = int(idx_a[r])
                                v = int(idx_b[c])
                                if u < v:
                                    edges.append((u, v))
                                else:
                                    edges.append((v, u))
    return edges


def extract_exact_mis(M, edges, L_sz):
    adj = [[] for _ in range(M)]
    coll_pairs = set()
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
        ca, cb = u // L_sz, v // L_sz
        if ca < cb:
            coll_pairs.add((ca, cb))
        elif cb < ca:
            coll_pairs.add((cb, ca))

    visited = np.zeros(M, dtype=bool)
    keep = np.zeros(M, dtype=bool)
    n_bip = 0
    n_nonbip = 0

    for root in range(M):
        if visited[root]:
            continue
        if not adj[root]:
            visited[root] = True
            keep[root] = True
            continue
        # BFS component + bipartiteness check
        comp = []
        color = {}
        q = deque([root])
        visited[root] = True
        color[root] = 0
        is_bip = True
        while q:
            u = q.popleft()
            comp.append(u)
            for v in adj[u]:
                if not visited[v]:
                    visited[v] = True
                    color[v] = 1 - color[u]
                    q.append(v)
                elif color[v] == color[u]:
                    is_bip = False

        if is_bip:
            n_bip += 1
            L_nodes = [u for u in comp if color[u] == 0]
            R_nodes = [u for u in comp if color[u] == 1]
            l_map = {u: i for i, u in enumerate(L_nodes)}
            r_map = {u: i for i, u in enumerate(R_nodes)}
            rows, cols = [], []
            for u in L_nodes:
                li = l_map[u]
                for v in adj[u]:
                    rows.append(li)
                    cols.append(r_map[v])
            mat = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)),
                             shape=(len(L_nodes), len(R_nodes)))
            match_L = maximum_bipartite_matching(mat, perm_type="column")
            # Construct reverse matching R -> L
            match_R = np.full(len(R_nodes), -1, dtype=np.int32)
            for li, rj in enumerate(match_L):
                if rj >= 0:
                    match_R[rj] = li
            # Alternating BFS from unmatched L_nodes for Konig MIS
            vis_L = np.zeros(len(L_nodes), dtype=bool)
            vis_R = np.zeros(len(R_nodes), dtype=bool)
            bq = deque()
            for li in range(len(L_nodes)):
                if match_L[li] == -1:
                    vis_L[li] = True
                    bq.append(li)
            while bq:
                li = bq.popleft()
                u = L_nodes[li]
                for v in adj[u]:
                    rj = r_map[v]
                    if rj != match_L[li] and not vis_R[rj]:
                        vis_R[rj] = True
                        nxt_l = match_R[rj]
                        if nxt_l >= 0 and not vis_L[nxt_l]:
                            vis_L[nxt_l] = True
                            bq.append(nxt_l)
            # Konig MIS = (L \cap vis_L) \cup (R \ vis_R)
            mis_cnt = 0
            for li, u in enumerate(L_nodes):
                if vis_L[li]:
                    keep[u] = True
                    mis_cnt += 1
            for rj, v in enumerate(R_nodes):
                if not vis_R[rj]:
                    keep[v] = True
                    mis_cnt += 1
            exp_sz = len(comp) - int(np.sum(match_L >= 0))
            assert mis_cnt == exp_sz, f"Konig mismatch: {mis_cnt} vs {exp_sz}"
        else:
            n_nonbip += 1
            nc = len(comp)
            cmap = {u: i for i, u in enumerate(comp)}
            # Fast greedy min-degree baseline (used both as hint and fallback for huge percolating comps)
            degs = np.array([len(adj[u]) for u in comp], dtype=np.int32)
            order = np.argsort(degs)
            greedy_keep = np.zeros(nc, dtype=bool)
            blocked = np.zeros(nc, dtype=bool)
            for idx in order:
                if not blocked[idx]:
                    greedy_keep[idx] = True
                    blocked[idx] = True
                    for v in adj[comp[idx]]:
                        blocked[cmap[v]] = True

            if nc <= 2500:
                model = cp_model.CpModel()
                xs = [model.NewBoolVar(f"x_{i}") for i in range(nc)]
                for i, u in enumerate(comp):
                    for v in adj[u]:
                        if v > u:
                            model.AddBoolOr([xs[i].Not(), xs[cmap[v]].Not()])
                    model.AddHint(xs[i], 1 if greedy_keep[i] else 0)
                model.Maximize(sum(xs))
                solver = cp_model.CpSolver()
                solver.parameters.max_time_in_seconds = 5.0
                solver.parameters.num_search_workers = 8
                st = solver.Solve(model)
                if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                    picked = [i for i in range(nc) if solver.Value(xs[i])]
                    if len(picked) >= int(np.sum(greedy_keep)):
                        for i in picked:
                            keep[comp[i]] = True
                        continue
            # Fallback if nc > 2500 or CP-SAT didn't beat greedy: quick (1,2) polish on greedy_keep!
            # Fast local (1,2) polish in Python for large component
            in_g = greedy_keep.copy()
            tight_g = np.zeros(nc, dtype=np.int32)
            loc_adj = [[cmap[v] for v in adj[u]] for u in comp]
            for i in range(nc):
                if in_g[i]:
                    for j in loc_adj[i]:
                        tight_g[j] += 1
            for _ in range(min(nc, 2000)):
                ones = np.flatnonzero((~in_g) & (tight_g == 1))
                if len(ones) < 2:
                    break
                # Group by unique blocker
                improved = False
                by_blk = {}
                for v in ones[:512]:
                    blk = next(j for j in loc_adj[v] if in_g[j])
                    by_blk.setdefault(blk, []).append(int(v))
                for blk, cands in by_blk.items():
                    if len(cands) >= 2:
                        s_c = set(cands)
                        for a_i in range(len(cands)):
                            va = cands[a_i]
                            adj_va = set(loc_adj[va])
                            for b_i in range(a_i + 1, len(cands)):
                                vb = cands[b_i]
                                if vb not in adj_va:
                                    in_g[blk] = False
                                    for j in loc_adj[blk]: tight_g[j] -= 1
                                    in_g[va] = True
                                    for j in loc_adj[va]: tight_g[j] += 1
                                    in_g[vb] = True
                                    for j in loc_adj[vb]: tight_g[j] += 1
                                    # Fill any remaining tight==0
                                    for z in np.flatnonzero((~in_g) & (tight_g == 0)):
                                        if tight_g[z] == 0:
                                            in_g[z] = True
                                            for j in loc_adj[z]: tight_g[j] += 1
                                    improved = True
                                    break
                            if improved: break
                    if improved: break
                if not improved:
                    break
            for i in range(nc):
                if in_g[i]:
                    keep[comp[i]] = True

    return keep, len(coll_pairs), n_bip, n_nonbip


def cpsat_hc1_coset_lns(cf_list, flavs, d, k, N, time_budget=30.0):
    """30s CP-SAT coset-flavor LNS on G310 maximizing exact H-C1 Score(S)."""
    t0 = time.time()
    L_sz = flavs[0].shape[0]
    dim_q = d - k
    pows_q = np.array([7 ** (dim_q - 1 - j) for j in range(dim_q)], dtype=np.int32)
    coords = np.array(np.unravel_index(np.arange(N, dtype=np.int32), (7,) * dim_q)).T.astype(np.int32)

    # Helper: compute bipartite vc(A + shift_d, B) quickly using 3D coord prune!
    def pair_vc(fa, fb, shift_q):
        A = flavs[fa].copy()
        A[:, k:] = (A[:, k:] + shift_q) % 7
        B = flavs[fb]
        d0 = np.abs(A[:, None, 0] - B[None, :, 0])
        m = (d0 <= 1) | (d0 == 6)
        for ax in range(1, d):
            if not np.any(m):
                return 0
            da = np.abs(A[:, None, ax] - B[None, :, ax])
            m &= ((da <= 1) | (da == 6))
        rs, cs = np.nonzero(m)
        if len(rs) == 0:
            return 0
        if len(np.unique(rs)) == len(rs) and len(np.unique(cs)) == len(cs):
            return len(rs)
        mat = csr_matrix((np.ones(len(rs), dtype=np.int8), (rs, cs)), shape=(L_sz, L_sz))
        return int(np.sum(maximum_bipartite_matching(mat, perm_type="column") >= 0))

    vc_cache = {}
    def get_vc(fa, fb, cid_a, cid_b):
        if cid_a == cid_b:
            return L_sz
        if fa > fb:
            fa, fb = fb, fa
            cid_a, cid_b = cid_b, cid_a
        dq = tuple(int(x) for x in ((coords[cid_a] - coords[cid_b]) % 7))
        key = (fa, fb, dq)
        if key not in vc_cache:
            vc_cache[key] = pair_vc(fa, fb, np.array(dq, dtype=np.int32))
        return vc_cache[key]

    cur_cf = list(cf_list)
    def score_cf(cfl):
        tot = 0
        for i in range(len(cfl)):
            ci, fi = cfl[i]
            for j in range(i + 1, len(cfl)):
                cj, fj = cfl[j]
                tot += get_vc(fi, fj, ci, cj)
        return L_sz * len(cfl) - tot, tot

    best_cf = list(cur_cf)
    best_sc, best_vc = score_cf(best_cf)
    rng = np.random.default_rng(777)
    rnd = 0
    print(f"[CP-SAT-HC1] Start LNS: K={len(best_cf)}, Score={best_sc}, sum_vc={best_vc}, budget={time_budget:.1f}s")

    while time.time() - t0 < time_budget - 1.5:
        rnd += 1
        K_cur = len(cur_cf)
        k_unf = min(K_cur, 16)
        # Unfreeze highest-conflict cosets + random neighbors
        if rnd % 2 == 1:
            pen_i = []
            for i in range(K_cur):
                ci, fi = cur_cf[i]
                p = sum(get_vc(fi, cur_cf[j][1], ci, cur_cf[j][0]) for j in range(K_cur) if j != i)
                pen_i.append((p, i))
            pen_i.sort(reverse=True)
            unf_idx = [idx for _, idx in pen_i[:k_unf // 2]]
            rem = [i for i in range(K_cur) if i not in set(unf_idx)]
            unf_idx.extend(rng.choice(rem, size=min(len(rem), k_unf - len(unf_idx)), replace=False).tolist())
        else:
            unf_idx = rng.choice(K_cur, size=k_unf, replace=False).tolist()

        unf_set = set(unf_idx)
        fixed = [cur_cf[i] for i in range(K_cur) if i not in unf_set]
        unfrozen = [cur_cf[i] for i in unf_idx]
        fixed_ids = {c for c, _ in fixed}

        # Sample 280 random cosets + unfrozen locations, pick top 24 locations with lowest fixed penalty
        cand_ids = [c for c, _ in unfrozen]
        extra = rng.integers(0, N, size=240, dtype=np.int32)
        seen_c = set(cand_ids) | fixed_ids
        scored_extra = []
        # Fast filter via direct point/min-coord check: only evaluate get_vc against fixed!
        # Wait: 240 * 300 = 72k checks with memoized cache takes ~0.5s? Limit extra to 80 per round!
        for c in extra[:80]:
            c = int(c)
            if c in seen_c:
                continue
            seen_c.add(c)
            # Check min over f=0..4 (or f=0,1,2) quickly
            best_pf = min(sum(get_vc(f, fj, c, cj) for cj, fj in fixed) for f in range(5))
            scored_extra.append((best_pf, c))
        scored_extra.sort()
        pool_c = list(cand_ids) + [c for _, c in scored_extra[:18]]
        npool = len(pool_c)

        model = cp_model.CpModel()
        x = {}
        fixed_pen = {}
        for i, cid in enumerate(pool_c):
            vars_i = []
            for f in range(5):
                pf = sum(get_vc(f, fj, cid, cj) for cj, fj in fixed)
                if pf < L_sz * 2:
                    v = model.NewBoolVar(f"x_{i}_{f}")
                    x[(i, f)] = v
                    fixed_pen[(i, f)] = pf
                    vars_i.append(v)
            if len(vars_i) > 1:
                model.Add(sum(vars_i) <= 1)

        edge_terms = []
        for i in range(npool):
            for j in range(i + 1, npool):
                for fi in range(5):
                    if (i, fi) not in x:
                        continue
                    for fj in range(5):
                        if (j, fj) not in x:
                            continue
                        w = get_vc(fi, fj, pool_c[i], pool_c[j])
                        if w > 0:
                            if w >= L_sz:
                                model.AddBoolOr([x[(i, fi)].Not(), x[(j, fj)].Not()])
                            else:
                                eij = model.NewBoolVar(f"e_{i}_{fi}_{j}_{fj}")
                                model.AddBoolOr([x[(i, fi)].Not(), x[(j, fj)].Not(), eij])
                                edge_terms.append(w * eij)

        # Add hints for unfrozen
        for idx_u, (cu, fu) in enumerate(unfrozen):
            if (idx_u, fu) in x:
                model.AddHint(x[(idx_u, fu)], 1)

        obj = sum((L_sz - fixed_pen[(i, f)]) * v for (i, f), v in x.items()) - sum(edge_terms)
        model.Maximize(obj)
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = max(0.8, min(3.0, time_budget - (time.time() - t0) - 0.5))
        solver.parameters.num_search_workers = 10
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            new_unf = [(pool_c[i], f) for (i, f), v in x.items() if solver.Value(v)]
            cand_sol = fixed + new_unf
            sc_new, vc_new = score_cf(cand_sol)
            cur_sc, _ = score_cf(cur_cf)
            if sc_new > best_sc:
                best_sc, best_vc = sc_new, vc_new
                best_cf = list(cand_sol)
                cur_cf = list(cand_sol)
                print(f"[CP-SAT-HC1 rnd={rnd} t={time.time()-t0:.1f}s] IMPROVED Score={best_sc} (K={len(best_cf)}, sum_vc={best_vc})")
            elif sc_new >= cur_sc:
                cur_cf = list(cand_sol)

    print(f"[CP-SAT-HC1] Done in {time.time()-t0:.2f}s: best_Score={best_sc} (K={len(best_cf)}, sum_vc={best_vc})")
    return best_cf


def exact_spectral_audit(pts, d):
    M = pts.shape[0]
    grid = np.zeros((7,) * d, dtype=np.float32)
    grid[tuple(pts.T)] = 1.0
    F_half = rfftn(grid, workers=4)  # shape (7,)*{d-1} x (4,)
    P_half = (F_half.real.astype(np.float64) ** 2) + (F_half.imag.astype(np.float64) ** 2)
    P_ac_half = P_half.copy()
    P_ac_half[(0,) * d] = 0.0
    maxF = math.sqrt(float(np.max(P_ac_half))) / M

    # Build weight & masks over half-grid (last axis 0..3 has mults [1, 2, 2, 2])
    shape = P_half.shape
    mult_last = np.array([1.0, 2.0, 2.0, 2.0], dtype=np.float64).reshape([1] * (d - 1) + [4])
    hw = np.zeros(shape, dtype=np.int8)
    n3 = np.zeros(shape, dtype=np.int8)
    nz_1d = np.array([0, 1, 1, 1, 1, 1, 1], dtype=np.int8)
    n3_1d = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)
    for ax in range(d - 1):
        bs = [7 if j == ax else 1 for j in range(d)]
        hw += nz_1d.reshape(bs)
        n3 += n3_1d.reshape(bs)
    hw += np.array([0, 1, 1, 1], dtype=np.int8).reshape([1] * (d - 1) + [4])
    n3 += np.array([0, 0, 0, 1], dtype=np.int8).reshape([1] * (d - 1) + [4])

    P_w = P_half * mult_last
    ac_tot = (7.0 ** d) * M - M * M
    e_12 = float(np.sum(P_w[(hw == 1) | (hw == 2)]))
    e_012 = float(np.sum(P_w[(hw > 0) & (n3 == 0)]))
    lov_exact = (THETA ** d) * M - M * M
    effMult = ((7.0 ** d) * lov_exact / e_012) ** (1.0 / d)
    return {
        "maxF_M": maxF,
        "effMult": effMult,
        "ac_1d2d_pct": 100.0 * e_12 / ac_tot,
        "leak012_pct": 100.0 * e_012 / ac_tot,
    }


def process_candidate(name, cf_list, flavs, d, k):
    L_sz = flavs[0].shape[0]
    pts_raw = decode_cf_points(cf_list, flavs, d, k)
    edges = find_all_edges_spatial(pts_raw, d)
    K_raw = len(cf_list)
    M_raw = pts_raw.shape[0]
    keep, n_coll_pairs, n_bip, n_nonbip = extract_exact_mis(M_raw, edges, L_sz)
    pts_pruned = pts_raw[keep]
    # Independently verify 0 edges AND uniqueness on pruned set!
    post_edges = find_all_edges_spatial(pts_pruned, d)
    assert len(post_edges) == 0, f"FATAL: {name} pruned witness still has {len(post_edges)} edges!"
    assert len(np.unique(pts_pruned, axis=0)) == pts_pruned.shape[0], f"FATAL: {name} duplicate points!"

    M_pruned = int(pts_pruned.shape[0])
    spec = exact_spectral_audit(pts_pruned, d)
    flav_hist = np.bincount([f for _, f in cf_list], minlength=5).tolist()

    # Build deleted local vertex indices per coset
    coset_records = []
    for i, (cid, fl) in enumerate(cf_list):
        loc_keep = keep[i * L_sz : (i + 1) * L_sz]
        del_idx = [int(v) for v in np.flatnonzero(~loc_keep)]
        coset_records.append({"cid": int(cid), "flavor": int(fl), "deleted_local": del_idx})

    res = {
        "name": name,
        "d": d,
        "K_raw": K_raw,
        "M_raw": M_raw,
        "flav_hist": flav_hist,
        "total_edges_before_prune": len(edges),
        "colliding_coset_pairs": n_coll_pairs,
        "d_cos": (2.0 * n_coll_pairs / K_raw) if K_raw else 0.0,
        "d_v": (2.0 * len(edges) / M_raw) if M_raw else 0.0,
        "bip_components": n_bip,
        "nonbip_components": n_nonbip,
        "M_pruned": M_pruned,
        "rate": M_pruned ** (1.0 / d),
        **spec,
    }
    print(f"[MIS {name}] K={K_raw} M_raw={M_raw} edges={len(edges)} d_cos={res['d_cos']:.3f} d_v={res['d_v']:.4f} "
          f"=> M_pruned={M_pruned} rate={res['rate']:.6f} maxF/M={res['maxF_M']:.4f} effMult={res['effMult']:.4f} 1D+2D={res['ac_1d2d_pct']:.6f}%")
    return res, coset_records


def load_cf(path):
    res = []
    with open(path) as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 2:
                res.append((int(parts[0]), int(parts[1])))
    return res


def main():
    t0 = time.time()
    flav10 = build_g310_flavors()
    flav8 = build_g28_flavors()

    g310_best = load_cf(os.path.join(DIR, "g310_best_cf.txt"))
    g310_corr_path = os.path.join(DIR, "g310_corr_cf.txt")
    g310_corr = load_cf(g310_corr_path) if os.path.exists(g310_corr_path) else []

    # Run 30s CP-SAT coset-flavor LNS polish on g310_best
    g310_lns = cpsat_hc1_coset_lns(g310_best, flav10, 10, 3, 7 ** 7, time_budget=30.0)

    cands10 = [("G310_best_LNS", g310_lns)]
    if g310_corr:
        cands10.append(("G310_corr_398", g310_corr))

    best10_res, best10_rec = None, None
    all10_res = []
    for nm, cfl in cands10:
        res, rec = process_candidate(nm, cfl, flav10, 10, 3)
        all10_res.append(res)
        if best10_res is None or res["M_pruned"] > best10_res["M_pruned"]:
            best10_res, best10_rec = res, rec

    with open(os.path.join(DIR, "best_g310_hc1_cosets.json"), "w") as f:
        json.dump({"summary": best10_res, "cosets": best10_rec}, f, indent=2)

    g28_best = load_cf(os.path.join(DIR, "g28_best_cf.txt"))
    g28_corr_path = os.path.join(DIR, "g28_corr_cf.txt")
    g28_corr = load_cf(g28_corr_path) if os.path.exists(g28_corr_path) else []
    cands8 = [("G28_best", g28_best)]
    if g28_corr:
        cands8.append(("G28_corr_263", g28_corr))

    best8_res, best8_rec = None, None
    all8_res = []
    for nm, cfl in cands8:
        res, rec = process_candidate(nm, cfl, flav8, 8, 2)
        all8_res.append(res)
        if best8_res is None or res["M_pruned"] > best8_res["M_pruned"]:
            best8_res, best8_rec = res, rec

    with open(os.path.join(DIR, "best_g28_hc1_cosets.json"), "w") as f:
        json.dump({"summary": best8_res, "cosets": best8_rec}, f, indent=2)

    passed10 = best10_res["M_pruned"] >= 135093
    passed8 = best8_res["M_pruned"] >= 12721
    verdict = "PASS" if (passed10 or passed8) else "PRUNE G310/G28 & STOP"

    summary = {
        "g310_winner": best10_res,
        "g310_all_candidates": all10_res,
        "g28_winner": best8_res,
        "g28_all_candidates": all8_res,
        "wave26_target_d10": 135093,
        "wave26_target_d8": 12721,
        "wave26_rate": W26,
        "kill_switch_2_verdict": verdict,
        "cpu_mis_verify_sec": round(time.time() - t0, 2),
    }
    with open(os.path.join(DIR, "gate2_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\n=== GATE 2 SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
