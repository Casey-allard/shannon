#!/usr/bin/env python3
"""
Cycle 8 Pivot C — Two Decisive Final Probes:
  Probe 1 (Coherent 5D Fiber-Library CP-SAT on Passing P1 & P2 Base Graphs):
    Tests whether ANY assignment of coherent 5D fibers from a rich library L of 48 fibers
    (baseR5 367, baseR5 2/3/4/5-way partitions, H_6 atoms B/N/A/D/H/V, C_5 x C_7^5 759-slices,
    C_7^6 1,118-slices, det=381, and shifted copies) to the orbits of P1_tr21 (362 orbs),
    P1_tr68 (327 orbs), and P2_base_w5 (357 orbs) breaks 134,753 -> 135,093!
  Probe 2 (Direct Triangle-Free High-Excess Subgraph Evolution in C_7^5):
    Escapes baseR5's rigid |V_excess|=10 (H_7 u T_0 = 712v) by running fast triangle-free
    (2,1)-swap / local-search growth inside C_7^5 (starting from H_7 u T_0 AND from disjoint
    2-crystal pairs I_1 u I_2 = 734v) to maximize |V(H)| subject to #triangles(H) == 0,
    then scores the resulting triangle-free H on the exact C_5(<=759) + C_7(<=1,118) LP!
"""
import itertools, json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
N5 = 7 ** 5
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int64)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = _rem // POW7[_c]
    _rem %= POW7[_c]

def to_ids(coords): return (np.asarray(coords, dtype=np.int64) @ POW7).astype(np.int32)
def cnb(ids):
    m = np.zeros(N5, dtype=bool)
    if len(ids): m[list(ids)] = True
    g = m.reshape(7,7,7,7,7)
    for ax in range(5): g = g | np.roll(g, 1, axis=ax) | np.roll(g, -1, axis=ax)
    return g.reshape(-1)

def induced_adj(vids):
    pts = ALL_C[vids]
    diff = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    return adj

def build_fiber_library(res_b):
    """Build a diverse, coherent library of independent sets in C_7^5 (sizes 8..367)."""
    lib = []
    B_ids = sorted(to_ids(res_b["B"]).tolist())
    H_ids = sorted(to_ids(res_b["H"]).tolist())
    V_ids = sorted(to_ids(res_b["V"]).tolist())
    N_ids = sorted(to_ids(res_b["N"]).tolist())
    A_ids = sorted(to_ids(res_b["A"]).tolist())
    D_ids = sorted(to_ids(res_b["D"]).tolist())
    BH = sorted(set(B_ids) | set(H_ids))
    ND = sorted(set(N_ids) | set(D_ids))
    NAD = sorted(set(N_ids) | set(A_ids) | set(D_ids))

    # 1. Full & H_6 atoms
    lib.append(("BH_367", BH))
    lib.append(("B_359", B_ids))
    lib.append(("ND_348", ND))
    lib.append(("NAD_367", NAD))
    lib.append(("A_19", A_ids))
    lib.append(("H_8", H_ids))
    lib.append(("V_8", V_ids))
    # 2. Exact 2-way, 3-way, 4-way, 5-way, 7-way partitions of BH (367) — PAIRWISE SEPARATED!!
    #    (Any two parts of the same partition are automatically mutually separated in C_7^5!)
    for K in (2, 3, 4, 5, 7):
        for r in range(K):
            part = BH[r::K]
            lib.append((f"BH_p{K}_{r}", part))
    # 3. Balanced 5 slices of Cycle-5 C_5 x C_7^5 isotropic 759-vertex witness!
    c5_l1 = json.load(open(f"{PRIMAL_DIR}/c5_c7_5_l1_champion.json"))
    by_t = [[] for _ in range(5)]
    for v in c5_l1["vertices"]:
        by_t[v[0]].append(int(np.asarray(v[1:], dtype=np.int64) @ POW7))
    for t in range(5):
        lib.append((f"C5_759_s{t}", sorted(by_t[t])))
    # 4. Balanced 7 slices of Cycle-1 C_7^6 1,118-vertex witness!
    d6 = json.load(open(f"{PRIMAL_DIR}/d6_chiral_1118_champion.json"))
    by_s7 = [[] for _ in range(7)]
    for v in d6["vertices"]:
        by_s7[v[0]].append(int(np.asarray(v[1:], dtype=np.int64) @ POW7))
    for s in range(7):
        lib.append((f"C7_1118_s{s}", sorted(by_s7[s])))
    # 5. Balanced 5-way partition of NAD (367) as a SECOND separated basis!
    for r in range(5):
        lib.append((f"NAD_p5_{r}", NAD[r::5]))
    return lib

def solve_library_cpsat_on_orbits(tag, vids, base_perm_tab, fib_perm_tab, order, lib, time_lim=12.0):
    """
    Assign each orbit o in 0..M-1 EITHER empty OR one fiber a in 0..L-1 from `lib`!
    Exact constraints:
      - If orbit o has self-edge (o, k) with k != 0, fiber a is forbidden if F_a conflicts with g^{-k}(F_a)!
      - For every cross-orbit edge (o1, o2, inv_k), if F_a conflicts with g^{inv_k}(F_b), add x[o1, a] + x[o2, b] <= 1!
    Maximize order * sum_{o, a} |F_a| * x[o, a]!
    """
    v_set = set(map(int, vids))
    orbits = []
    seen = set()
    for v in sorted(v_set):
        if v in seen: continue
        orb = []; cur = v
        for _ in range(order):
            if cur not in seen and cur in v_set:
                seen.add(cur); orb.append(cur)
            cur = int(base_perm_tab[cur])
        if len(orb) == order: orbits.append(orb)
    M = len(orbits)
    L = len(lib)
    # Build fib_pow[k]
    g_pow = [np.arange(N5, dtype=np.int32)]
    for k in range(1, order): g_pow.append(fib_perm_tab[g_pow[-1]])

    # Precompute masks & closed_nbs for all (k, a)!
    # Conflict matrix conf[inv_k][a, b] = True iff g^{inv_k}(F_a) hits N[F_b]!
    f_sets = [np.array(vs, dtype=np.int32) for _, vs in lib]
    f_nbs = [cnb(vs) for _, vs in lib]
    f_sz = [len(vs) for _, vs in lib]
    conf = np.zeros((order, L, L), dtype=bool)
    for ik in range(order):
        gp = g_pow[ik]
        for a in range(L):
            mapped = gp[f_sets[a]]
            for b in range(L):
                if f_nbs[b][mapped].any():
                    conf[ik, a, b] = True

    # Build orbit edges
    reps = np.array([o[0] for o in orbits], dtype=np.int32)
    rep_c = ALL_C[reps]
    self_ks = [set() for _ in range(M)]
    cross_edges = []
    for k in range(order):
        c2 = ALL_C[np.array([o[k] for o in orbits], dtype=np.int32)]
        diff = (rep_c[:, None, :] - c2[None, :, :]) % 7
        adj_k = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
        if k == 0: np.fill_diagonal(adj_k, False)
        inv_k = (order - k) % order
        for o1, o2 in np.argwhere(adj_k):
            o1, o2 = int(o1), int(o2)
            if o1 == o2: self_ks[o1].add(inv_k)
            elif o1 < o2: cross_edges.append((o1, o2, inv_k))

    # Build CP-SAT model! Note: prune pairs with few compatible fibers via exact adjacency!
    # Actually: for each orbit o, allow variable c[o] in {0..L} where 0=empty, a+1 = fiber a!
    # Use Table constraint (AddAllowedAssignments) on EVERY cross-edge (o1, o2, inv_k)!
    # WAIT: Table constraint on 327 vars with domain 45 is SUPER COMPACT AND BLAZING FAST in OR-Tools!!
    m = cp_model.CpModel()
    # Precompute allowed pair tables per inv_k!
    allowed_tables = []
    for ik in range(order):
        tbl = [(0, 0)]
        for a in range(L):
            tbl.append((a + 1, 0))
            tbl.append((0, a + 1))
        for a in range(L):
            for b in range(L):
                if not conf[ik, a, b]:
                    tbl.append((a + 1, b + 1))
        allowed_tables.append(tbl)

    # Create integer domain variable per orbit, excluding self-conflicting fibers
    c_vars = []
    for o in range(M):
        dom = [0]
        for a in range(L):
            if not any(conf[ik, a, a] for ik in self_ks[o]):
                dom.append(a + 1)
        c_vars.append(m.NewIntVarFromDomain(cp_model.Domain.FromValues(dom), f"c_{o}"))

    # Add pairwise allowed-assignment constraints (merge multiple inv_k between same (o1, o2)!)
    edge_ks = {}
    for o1, o2, ik in cross_edges:
        edge_ks.setdefault((o1, o2), set()).add(ik)
    for (o1, o2), iks in edge_ks.items():
        if len(iks) == 1:
            ik = next(iter(iks))
            m.AddAllowedAssignments([c_vars[o1], c_vars[o2]], allowed_tables[ik])
        else:
            # Intersect allowed pairs across all ik in iks
            tbl = [(0, 0)]
            for a in range(L): tbl.append((a+1, 0)); tbl.append((0, a+1))
            for a in range(L):
                for b in range(L):
                    if all(not conf[ik, a, b] for ik in iks):
                        tbl.append((a+1, b+1))
            m.AddAllowedAssignments([c_vars[o1], c_vars[o2]], tbl)

    # Objective: sum w_vars[o] where w_vars[o] = f_sz[c_vars[o]-1] (or 0 if 0)
    w_table = [0] + f_sz
    w_vars = []
    for o in range(M):
        wv = m.NewIntVar(0, 367, f"w_{o}")
        m.AddElement(c_vars[o], w_table, wv)
        w_vars.append(wv)
    m.Maximize(sum(w_vars))

    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_lim
    s.parameters.num_search_workers = 12
    st = s.Solve(m)
    best_orb_sum = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    best_10d = order * best_orb_sum
    ub_10d = int(round(order * s.BestObjectiveBound())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    # Summarize fiber types used
    used = {}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        for o in range(M):
            val = s.Value(c_vars[o])
            if val > 0:
                nm = lib[val - 1][0]
                used[nm] = used.get(nm, 0) + 1
    top_used = sorted(used.items(), key=lambda x: -x[1])[:6]
    print(f"  [LibCP {tag:22s}] ord={order} M={M:3d} L={L} | best_10d={best_10d:6d} (UB={ub_10d:6d}, {s.StatusName(st)}, {s.WallTime():.1f}s) | top={top_used}", flush=True)
    return {"tag": tag, "order": order, "M": M, "L": L, "best_10d": best_10d, "ub_10d": ub_10d, "status": s.StatusName(st), "top_used": top_used}

def grow_triangle_free_c7_5(seed_vids, n_steps=30000, rng_seed=42):
    """
    Fast exact triangle-free (K_3-free) subgraph evolution in C_7^5!
    Maintains a vertex set H subset C_7^5 with ZERO triangles (#K_3(H) == 0).
    Uses exact closed-neighborhood bit/count tracking: a vertex v outside H is
    triangle-free-admissible iff N(v) cap H has ZERO edges inside it!
    Executes free additions (+1), (1,1)-plateau swaps, and (2,1)-swaps to grow |V(H)| and odd-cycle excess!
    """
    rng = np.random.default_rng(rng_seed)
    # Precompute 242 open neighbors for all 16,807 vertices (16807*242*4 = 16MB -> super fast!)
    offs = np.array([o for o in itertools.product((-1,0,1), repeat=5) if any(o)], dtype=np.int64)
    # Build H adjacency incrementally
    inH = np.zeros(N5, dtype=bool)
    H_list = list(sorted(set(map(int, seed_vids))))
    inH[H_list] = True

    # Verify seed is triangle-free!
    adj_seed = induced_adj(H_list)
    e0 = np.argwhere(np.triu(adj_seed, 1))
    t0_cnt = sum(int((adj_seed[u] & adj_seed[v])[v+1:].sum()) for u, v in e0)
    assert t0_cnt == 0, f"Seed has {t0_cnt} triangles!"

    # Maintain forb_cnt[v] = number of edges (u, w) in H such that v is adjacent to BOTH u and w!
    # A vertex v not in H can be added to H with ZERO triangles iff forb_cnt[v] == 0!!
    # Maintain neighbor list of each vertex in H inside H!
    nb_in_H = {v: set() for v in H_list}
    for u_i, v_i in e0:
        u, v = H_list[int(u_i)], H_list[int(v_i)]
        nb_in_H[u].add(v); nb_in_H[v].add(u)

    def get_open_nbs(v):
        return (((ALL_C[v] + offs) % 7) @ POW7).astype(np.int32)

    forb_cnt = np.zeros(N5, dtype=np.int32)
    # Precompute open_nbs cache on demand
    nb_cache = {}
    def opn(v):
        res = nb_cache.get(v)
        if res is None:
            res = get_open_nbs(v)
            nb_cache[v] = res
        return res

    # Initialize forb_cnt from existing edges of H
    for u_i, v_i in e0:
        u, v = H_list[int(u_i)], H_list[int(v_i)]
        # common neighbors of u and v!
        nu = opn(u); nv = set(opn(v).tolist())
        comm = [int(x) for x in nu if int(x) in nv]
        forb_cnt[comm] += 1

    def add_to_H(v):
        inH[v] = True
        H_list.append(v)
        nv = opn(v)
        # find neighbors of v currently in H
        h_nbs = [int(x) for x in nv if inH[x]]
        nb_in_H[v] = set(h_nbs)
        nv_set = set(nv.tolist())
        for u in h_nbs:
            nb_in_H[u].add(v)
            # edge (u, v) added -> increment forb_cnt on common neighbors of u and v!
            nu = opn(u)
            comm = [int(x) for x in nu if int(x) in nv_set]
            forb_cnt[comm] += 1

    def rem_from_H(v):
        inH[v] = False
        H_list.remove(v)
        nv_set = set(opn(v).tolist())
        h_nbs = list(nb_in_H.pop(v))
        for u in h_nbs:
            nb_in_H[u].remove(v)
            nu = opn(u)
            comm = [int(x) for x in nu if int(x) in nv_set]
            forb_cnt[comm] -= 1

    best_H = list(H_list)
    # Step 1: greedily add all currently free triangle-free vertices!
    while True:
        free = np.where((~inH) & (forb_cnt == 0))[0]
        if len(free) == 0: break
        add_to_H(int(free[int(rng.integers(len(free)))]))
    if len(H_list) > len(best_H): best_H = list(H_list)

    # Step 2: (1,1) and ruin-and-refill swaps preserving 0 triangles!
    t_start = time.time()
    for step in range(n_steps):
        if time.time() - t_start > 8.0: break
        # Drop 1 or 2 vertices from H (preferring high degree in H -> frees more triangle-free candidates!)
        k_drop = 1 if (step % 4 != 0) else 2
        dropped = []
        for _ in range(k_drop):
            # pick from 8 random vertices the one with highest degree in H
            cands = [H_list[int(rng.integers(len(H_list)))] for _ in range(8)]
            pick = max(cands, key=lambda u: len(nb_in_H[u]))
            rem_from_H(pick)
            dropped.append(pick)
        # Refill greedily!
        while True:
            free = np.where((~inH) & (forb_cnt == 0))[0]
            if len(free) == 0: break
            # Prefer vertices NOT in dropped when k_drop == 1
            if len(free) > 1 and int(free[0]) in dropped:
                free2 = [int(x) for x in free if int(x) not in dropped]
                pick_v = free2[int(rng.integers(len(free2)))] if free2 else int(free[0])
            else:
                pick_v = int(free[int(rng.integers(len(free)))])
            add_to_H(pick_v)
        if len(H_list) > len(best_H):
            best_H = list(H_list)
    return sorted(best_H)

def main():
    t0 = time.time()
    print("=" * 112, flush=True)
    print("CYCLE 8 PIVOT C — PROBE 1 (Coherent 5D Fiber-Library CP-SAT) & PROBE 2 (Triangle-Free Evolution)", flush=True)
    print("=" * 112, flush=True)

    res_b = parse_tandon_baseR5()
    lib = build_fiber_library(res_b)
    print(f"Built coherent 5D fiber library: L = {len(lib)} fibers (sizes {min(len(v) for _,v in lib)}..{max(len(v) for _,v in lib)})", flush=True)

    I_base = to_ids(np.vstack([res_b["B"], res_b["H"]]))
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    I_381 = np.array(d381["best_crystal_vids"], dtype=np.int32)
    pi_tab = ((((ALL_C[:, 1]*7 + ALL_C[:, 2])*7 + ALL_C[:, 3])*7 + ALL_C[:, 4])*7 + ALL_C[:, 0]).astype(np.int32)
    rng = np.random.default_rng(202608)
    shifts_p1 = [np.zeros(5, dtype=np.int64)] + [rng.integers(0, 7, size=5, dtype=np.int64) for _ in range(79)]

    def make_p1(crys, tr):
        sh = to_ids((ALL_C[crys] + shifts_p1[tr]) % 7)
        u = set(sh.tolist()); cur = sh
        for _ in range(4): cur = pi_tab[cur]; u.update(cur.tolist())
        return sorted(u)

    def make_p2(crys, sh_vec):
        sh_a = np.array(sh_vec, dtype=np.int64)
        u = set()
        for k in range(7): u.update(to_ids((ALL_C[crys] + k * sh_a) % 7).tolist())
        return sorted(u), to_ids((ALL_C + sh_a) % 7)

    p1_tr68 = make_p1(I_base, 68)
    p1_tr21 = make_p1(I_base, 21)
    p2_base_w5, sh_w5_tab = make_p2(I_base, [1, 1, 1, 1, 1])
    t2_tab = to_ids((ALL_C + np.array([2, 3, 2, 3, 2], dtype=np.int64)) % 7)

    print("\n--- Probe 1: Coherent 5D Fiber-Library CP-SAT on P1 & P2 ---", flush=True)
    lib_res = []
    lib_res.append(solve_library_cpsat_on_orbits("P1_tr68_Q5", p1_tr68, pi_tab, pi_tab, 5, lib, time_lim=12.0))
    lib_res.append(solve_library_cpsat_on_orbits("P1_tr21_Q5", p1_tr21, pi_tab, pi_tab, 5, lib, time_lim=12.0))
    lib_res.append(solve_library_cpsat_on_orbits("P2_base_w5_Q7", p2_base_w5, sh_w5_tab, t2_tab, 7, lib, time_lim=12.0))

    print("\n--- Probe 2: Direct Triangle-Free Subgraph Evolution in C_7^5 ---", flush=True)
    # Seed 2a: baseR5 H_7 u T_0 (712v, 0 triangles!)
    H7_v = sorted(set(to_ids(np.vstack([res_b["B"], res_b["N"], res_b["A"], res_b["D"], res_b["H"], res_b["V"]])).tolist()))
    tf_a = grow_triangle_free_c7_5(H7_v + [12277, 13358], n_steps=600, rng_seed=101)
    # Seed 2b: disjoint pair of baseR5 + shift (2 * 367 = 734v, 0 triangles!)
    # Find a shift s where baseR5 cap (baseR5 + s) == empty! (Check first 200 shifts)
    I_b_set = set(I_base.tolist())
    disj_I2 = None
    for sid in range(1, N5):
        cand = to_ids((ALL_C[I_base] + ALL_C[sid]) % 7)
        if not (I_b_set & set(cand.tolist())):
            disj_I2 = cand; break
    tf_b = grow_triangle_free_c7_5(sorted(I_b_set | set(disj_I2.tolist())), n_steps=600, rng_seed=202)
    # Seed 2c: C_5 x C_7^5 isotropic 759v (0 triangles!)
    c5_l1 = json.load(open(f"{PRIMAL_DIR}/c5_c7_5_l1_champion.json"))
    pts759 = sorted(set(to_ids([v[1:] for v in c5_l1["vertices"]]).tolist()))
    tf_c = grow_triangle_free_c7_5(pts759, n_steps=600, rng_seed=303)

    # Evaluate all 3 evolved triangle-free graphs on exact edge + C_5 (<=759) + C_7 (<=1,118) LP!
    from c8_pivot_c_v2_fixed_and_deep import exact_odd_lp
    tf_res = []
    for nm, hv in [("TF_from_H7uT0", tf_a), ("TF_from_disj734", tf_b), ("TF_from_C5_759", tf_c)]:
        adj_h = induced_adj(hv)
        r = exact_odd_lp(adj_h, name=f"{nm}_V{len(hv)}", max_iters=35, seed_lim=240)
        tf_res.append(r)

    out = {"elapsed_sec": round(time.time() - t0, 2), "probe1_library_cpsat": lib_res, "probe2_trifree_evolution": tf_res}
    with open(f"{PRIMAL_DIR}/c8_coherent_fiber_and_trifree_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted Probes 1 & 2 in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
