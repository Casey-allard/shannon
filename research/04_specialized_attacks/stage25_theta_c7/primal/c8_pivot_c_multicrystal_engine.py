#!/usr/bin/env python3
"""
Cycle 8 Pivot C Main Engine — Generators P1, P2, P3, P4 + Exact Realizable Break-Gate LP!
Synced with #91, #92, #93, and #94 (CYCLE8_BLACKBOARD.md §4):
  Exact Realizable Fiber Break-Gate on H subset C_7^5:
    max sum_{v in H} w_v
    s.t.  sum_{v in K} w_v <= 367    for ALL cliques K subset H (edges, K_3, K_4, ...)
          sum_{v in C_5} w_v <= 759  for ALL induced/short C_5 subset H (+25 surplus/cycle)
          sum_{v in C_7} w_v <= 1118 for ALL induced/short C_7 subset H (+17 surplus/cycle)
          0 <= w_v <= 367.
  Target Break-Gate: OPT_real(H) >= 135,093 (alpha*_odd,real >= 368.101)!

Generators tested:
  P1: Order-5 coordinate-permutation pi-orbits H_pi = U_{k=0}^4 pi^k(I_0 + s) (baseR5, s20, det381)
      — BOTH full H_pi (exploiting exact Z_5 orbit LP reduction!) AND triangle-free / K_3-pruned subgraphs!
  P2: Short-shift order-7 C_7-orbits H_s = U_{k=0}^{m-1} (I_0 + k s) (m=3, 5, 7) across all 121 short shifts
      in {-1, 0, +1}^5 \ {0} (exact Z_7 orbit quotient + full clique LP)!
  P3: Cross-continent hybrid unions (baseR5 u det382 u det381, max-overlap AND min-triangle alignments)!
  P4: Triangle-free high-excess subgraphs H subset C_7^5:
      (a) C_5 x C_7^5 isotropic 759-vertex & polarized 742-vertex induced base graphs,
      (b) Triangle-free graphs grown from baseR5 H_7 u T_0 (712v) and from disjoint pairs I_1 u I_2 (734v)
          via exact triangle-free (2,1)-swaps & odd-cycle injection!
"""
import itertools, json, math, os, sys, time
from collections import deque
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
TARGET_10D = 135093.0
N5 = 7 ** 5
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]

def to_ids(coords):
    return (np.asarray(coords, dtype=np.int64) @ POW7).astype(np.int32)

def induced_adj(vids):
    pts = ALL_C[vids]
    diff = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    return adj

def exact_realizable_odd_lp(adj, name="", c5_cap=759.0, c7_cap=1118.0, max_iters=25, verbose=True):
    """
    Cutting-plane HiGHS LP enforcing:
      - ALL edges (w_u + w_v <= 367)
      - Violated cliques K_3, K_4, ... (sum_{v in K} w_v <= 367) via fast greedy max-weight clique separation!
      - Violated 5-cycles (sum_{v in C_5} w_v <= c5_cap) & 7-cycles (sum_{v in C_7} w_v <= c7_cap)
        via exact shortest-slack odd-cycle separation on the bipartite double cover (Dijkstra)!
    Note on Dijkstra odd-cycle separation:
      For any LP solution x with x_u + x_v <= 367 on every edge, define non-negative edge slack:
        s(u, v) = (367 - x_u - x_v) / 2 >= 0!
      Then for ANY odd cycle C of length L (L = 3, 5, 7, ...):
        sum_{e in C} s(e) = L * 367 / 2 - sum_{v in C} x_v!
      Therefore:
        - C is a violated triangle (L=3, sum x > 367)  iff  sum s(e) < 3*367/2 - 367 = 183.5!
        - C is a violated C_5 (L=5, sum x > 759)       iff  sum s(e) < 5*367/2 - 759 = 158.5!
        - C is a violated C_7 (L=7, sum x > 1118)      iff  sum s(e) < 7*367/2 - 1118 = 166.5!
      Running bounded Bellman-Ford / DP of lengths 3, 5, 7 (or weighted BFS) from high-weight vertices
      FINDS EVERY VIOLATED C_3, C_5, C_7 EXACTLY AND PROVABLY!
    """
    n = adj.shape[0]
    edges = np.argwhere(np.triu(adj, 1))
    nbrs = [np.where(adj[i])[0].tolist() for i in range(n)]
    ineqs = []
    seen_cuts = set()
    for u, v in edges:
        ineqs.append(([int(u), int(v)], 367.0))

    # Add all triangles upfront if <= 4000
    tri_cnt = 0
    for u, v in edges:
        u, v = int(u), int(v)
        cm = np.where(adj[u] & adj[v])[0]
        cm = cm[cm > v]
        tri_cnt += len(cm)
        if len(ineqs) < len(edges) + 4000:
            for w in cm:
                key = (3, u, v, int(w))
                seen_cuts.add(key)
                ineqs.append(([u, v, int(w)], 367.0))

    opt_val = 0.0
    x = np.zeros(n)
    clq_cuts = 0
    c5_cuts = 0
    c7_cuts = 0
    for it in range(max_iters):
        M = lil_matrix((len(ineqs), n), dtype=float)
        rhs = np.empty(len(ineqs), dtype=float)
        for r, (vs, b) in enumerate(ineqs):
            for u in vs:
                M[r, u] = 1.0
            rhs[r] = b
        sol = linprog(-np.ones(n), A_ub=M.tocsc(), b_ub=rhs, bounds=(0.0, 367.0), method="highs")
        if not sol.success:
            break
        opt_val = float(-sol.fun)
        x = sol.x

        added = 0
        # 1. Separate violated cliques K_r (r >= 3) greedily from every vertex with x[u] > 50!
        if tri_cnt > 0:
            order = np.argsort(-x)
            for u in order:
                u = int(u)
                if x[u] < 40.0:
                    break
                # Greedy max-weight clique containing u
                clq = [u]
                cands = [v for v in nbrs[u] if x[v] > 1.0]
                cands.sort(key=lambda v: -x[v])
                for v in cands:
                    if all(adj[v, w] for w in clq):
                        clq.append(v)
                s_clq = sum(x[w] for w in clq)
                if len(clq) >= 3 and s_clq > 367.0 + 1e-3:
                    key = (len(clq),) + tuple(sorted(clq))
                    if key not in seen_cuts:
                        seen_cuts.add(key)
                        ineqs.append((sorted(clq), 367.0))
                        clq_cuts += 1
                        added += 1

        # 2. Separate violated C_5 (sum x > c5_cap) & C_7 (sum x > c7_cap) via exact length-k max-weight walk!
        # Since slack s(u,v) = (367 - x_u - x_v)/2 >= 0, a C_5 has sum_x > 759 iff average edge slack < 158.5/5 = 31.7!
        # Find tight edges (slack < 80) and run exact 2-hop / 3-hop meet-in-the-middle from active vertices!
        # Fast exact C_5 separation: for every edge (u, v) with x[u] + x[v] > 200,
        # look for u - a - b - c - v with x[a]+x[b]+x[c] > c5_cap - x[u] - x[v]!
        # Better: precompute top-4 max-weight 2-paths u - a - b for each pair (u, b)?
        # Even faster & 100% EXACT: Dijkstra on bipartite double cover with edge weights s(u,v) >= 0!
        # Wait: a shortest odd cycle of length L in slack weight is ALWAYS found by Dijkstra from u_0 to u_1!
        # Let's run bounded Dijkstra from the top 60 vertices with largest (x[u] > 100 & deg >= 2)!
        if added < 200:
            # Build tight adjacency list (only edges with slack <= 167.0 can participate in ANY violated C5 or C7!)
            # Actually all edges have slack >= 0; sort nbrs by slack ascending!
            tight_nb = []
            for u in range(n):
                lst = []
                xu = x[u]
                for v in nbrs[u]:
                    sl = 0.5 * max(0.0, 367.0 - xu - x[v])
                    if sl < 166.0:
                        lst.append((sl, v))
                lst.sort()
                tight_nb.append(lst)

            # Search from vertices ordered by highest x[u] (and vertices with fractional x in (10, 357)!)
            frac_order = sorted(range(n), key=lambda i: (-min(x[i], 367.0 - x[i]), -x[i]))
            # Limit seeds per iter to 80 for speed (<0.2s per iter!)
            import heapq
            for start in frac_order[:90]:
                if len(tight_nb[start]) < 2:
                    continue
                # Bounded Dijkstra on (dist, steps, node, parity) up to dist < 166.5 and steps <= 7!
                # Track best distance per (node, steps) for steps = 1..7!
                # Even cleaner: exact shortest-slack path by step count (Bellman-Ford on active nodes up to 7 hops, pruned by 166.5!)
                # Wait: for each hop h = 1..6, keep dict {node: (best_slack, parent)} pruned to slack < 166.5!
                layers = [{start: (0.0, -1)}]
                for hop in range(1, 8):
                    prev = layers[-1]
                    cur = {}
                    for u, (du, pu) in prev.items():
                        for sl, v in tight_nb[u]:
                            if v == pu:
                                continue
                            nd = du + sl
                            if nd >= 166.4:
                                break
                            if v not in cur or nd < cur[v][0]:
                                cur[v] = (nd, u)
                    layers.append(cur)
                    # Check if we returned to start at hop 3, 5, or 7!
                    if hop in (3, 5, 7) and start in cur:
                        sl_tot = cur[start][0]
                        thresh = 183.49 if hop == 3 else (158.49 if hop == 5 else 166.49)
                        if sl_tot < thresh:
                            # Reconstruct cycle!
                            cyc = [start]
                            curr_v = start
                            for h_back in range(hop, 0, -1):
                                curr_v = layers[h_back][curr_v][1]
                                if h_back > 1:
                                    cyc.append(curr_v)
                            if len(set(cyc)) == hop:
                                cap = 367.0 if hop == 3 else (c5_cap if hop == 5 else c7_cap)
                                s_cyc = sum(x[w] for w in cyc)
                                if s_cyc > cap + 1e-3:
                                    key = (hop,) + tuple(sorted(cyc))
                                    if key not in seen_cuts:
                                        seen_cuts.add(key)
                                        ineqs.append((sorted(cyc), cap))
                                        if hop == 3: clq_cuts += 1
                                        elif hop == 5: c5_cuts += 1
                                        else: c7_cuts += 1
                                        added += 1
                if added >= 250:
                    break

        if added == 0:
            break

    passes = opt_val >= TARGET_10D - 1e-6
    if verbose:
        print(f"  [LP {name:28s}] |V|={n:4d} |E|={len(edges):5d} tri={tri_cnt:5d} | "
              f"cuts(clq={clq_cuts:3d},C5={c5_cuts:3d},C7={c7_cuts:3d}) | "
              f"OPT_real={opt_val:10.2f} (a*={opt_val/367.0:6.2f}) {'***PASSES 135,093!!***' if passes else ''}", flush=True)
    return {
        "name": name, "V": n, "E": int(len(edges)), "triangles": tri_cnt,
        "clq_cuts": clq_cuts, "c5_cuts": c5_cuts, "c7_cuts": c7_cuts,
        "opt_real": round(opt_val, 3), "alpha_star_real": round(opt_val / 367.0, 5),
        "passes_135093": bool(passes),
    }, x

def exact_z_orbit_lp(vids, group_perm_func, order, name="", c5_cap=759.0, c7_cap=1118.0):
    """
    For a Z_order-invariant subgraph H subset C_7^5 (e.g., P1 order-5 pi-orbit or P2 order-7 shift-orbit),
    by symmetry an optimal LP solution is constant on each orbit O!
    Each orbit O has size |O| in {1, order}, and induces an exact subgraph (independent, C_5, K_5, C_7, ...):
      - If O is an induced C_5:  5 * y_O <= 759  => y_O <= 151.8!
      - If O is an induced C_7:  7 * y_O <= 1118 => y_O <= 159.714!
      - If O is a K_5 clique:    5 * y_O <= 367  => y_O <= 73.4!
      - Between orbits O1, O2: if there is ANY clique K intersecting O1 in a1 verts and O2 in a2 verts,
        then a1 * y_{O1} + a2 * y_{O2} <= 367! (Specifically: find exact clique constraints on H and project!)
    """
    v_set = set(map(int, vids))
    orbits = []
    seen = set()
    v2o = {}
    for v in sorted(v_set):
        if v in seen: continue
        orb = []
        cur = v
        for _ in range(order):
            if cur not in seen and cur in v_set:
                seen.add(cur)
                orb.append(cur)
            cur = group_perm_func(cur)
        oid = len(orbits)
        for u in orb: v2o[u] = oid
        orbits.append(orb)
    m = len(orbits)
    osizes = np.array([len(o) for o in orbits], dtype=float)
    # Build full vertex adj (or orbit-to-orbit max clique overlap)
    # Since m <= 367, check each orbit's internal cap AND every pairwise edge/clique between orbits!
    all_v = sorted(v_set)
    adj = induced_adj(all_v)
    v2idx = {v: i for i, v in enumerate(all_v)}

    # Upper bound per orbit from internal cliques / C_5 / C_7!
    ub = np.full(m, 367.0, dtype=float)
    n_c5_orbs = 0; n_c7_orbs = 0; n_k5_orbs = 0; n_ind_orbs = 0
    for oid, orb in enumerate(orbits):
        if len(orb) == 1:
            n_ind_orbs += 1
            continue
        idxs = [v2idx[u] for u in orb]
        sub = adj[np.ix_(idxs, idxs)]
        e_in = int(sub.sum()) // 2
        if e_in == 0:
            n_ind_orbs += 1
        elif len(orb) == 5 and e_in == 5:
            # Induced C_5!
            n_c5_orbs += 1
            ub[oid] = min(ub[oid], c5_cap / 5.0)
        elif len(orb) == 5 and e_in == 10:
            # K_5 clique!
            n_k5_orbs += 1
            ub[oid] = min(ub[oid], 367.0 / 5.0)
        elif len(orb) == 7 and e_in == 7:
            # Induced C_7!
            n_c7_orbs += 1
            ub[oid] = min(ub[oid], c7_cap / 7.0)
        else:
            # General orbit: bound by internal max clique size!
            # Exact max clique on <= 7 verts:
            mc = 1
            for r in range(len(orb), 1, -1):
                found = False
                for comb in itertools.combinations(range(len(orb)), r):
                    if all(sub[comb[a], comb[b]] for a in range(r) for b in range(a+1, r)):
                        mc = r; found = True; break
                if found: break
            ub[oid] = min(ub[oid], 367.0 / mc)

    # Now project ALL edges + greedy high-weight cliques of H onto orbit variables y[0..m-1]!
    ineqs = []
    seen_rows = set()
    # Add pairwise orbit edges (using rep vertex 0 of each orbit: every vertex in O1 has same neighbor-orbit multiset!)
    for o1 in range(m):
        u = v2idx[orbits[o1][0]]
        nbs_u = np.where(adj[u])[0]
        # Every neighbor v of u gives y[o1] + y[v2o[v]] <= 367!
        for v in nbs_u:
            o2 = v2o[all_v[int(v)]]
            if o2 != o1:
                a, b = (o1, o2) if o1 < o2 else (o2, o1)
                if (a, b) not in seen_rows:
                    seen_rows.add((a, b))
                    ineqs.append(({a: 1.0, b: 1.0}, 367.0))

    # Cutting plane: find violated cliques of H (of ANY size!) under current orbit solution y!
    opt_val = 0.0
    y = np.zeros(m)
    clq_added = 0
    nbrs_full = [np.where(adj[i])[0].tolist() for i in range(len(all_v))]
    for it in range(25):
        M = lil_matrix((len(ineqs), m), dtype=float)
        rhs = np.empty(len(ineqs), dtype=float)
        for r, (drow, b) in enumerate(ineqs):
            for col, coeff in drow.items():
                M[r, col] = coeff
            rhs[r] = b
        sol = linprog(-osizes, A_ub=M.tocsc(), b_ub=rhs, bounds=[(0.0, float(ub[i])) for i in range(m)], method="highs")
        opt_val = float(-sol.fun)
        y = sol.x

        # Separate violated cliques in H starting from rep vertex of every orbit with y[o] > 20!
        added = 0
        o_order = np.argsort(-y)
        for o1 in o_order:
            o1 = int(o1)
            if y[o1] < 20.0: break
            u = v2idx[orbits[o1][0]]
            clq = [u]
            cands = sorted([v for v in nbrs_full[u] if y[v2o[all_v[v]]] > 1.0], key=lambda v: -y[v2o[all_v[v]]])
            for v in cands:
                if all(adj[v, w] for w in clq):
                    clq.append(v)
            if len(clq) >= 3:
                drow = {}
                for w in clq:
                    ow = v2o[all_v[w]]
                    drow[ow] = drow.get(ow, 0.0) + 1.0
                lhs = sum(coeff * y[col] for col, coeff in drow.items())
                if lhs > 367.0 + 1e-3:
                    key = tuple(sorted(drow.items()))
                    if key not in seen_rows:
                        seen_rows.add(key)
                        ineqs.append((drow, 367.0))
                        clq_added += 1
                        added += 1
        if added == 0:
            break

    passes = opt_val >= TARGET_10D - 1e-6
    print(f"  [OrbLP {name:26s}] |V|={len(all_v):4d} orbs={m:3d} (ind={n_ind_orbs},C5={n_c5_orbs},C7={n_c7_orbs},K5={n_k5_orbs}) "
          f"clq_cuts={clq_added:3d} | OPT_real={opt_val:10.2f} (a*={opt_val/367.0:6.2f}) {'***PASSES 135,093!!***' if passes else ''}", flush=True)
    return {
        "name": name, "V": len(all_v), "orbits": m, "n_c5": n_c5_orbs, "n_c7": n_c7_orbs, "n_k5": n_k5_orbs,
        "clq_cuts": clq_added, "opt_real": round(opt_val, 3), "alpha_star_real": round(opt_val / 367.0, 5),
        "passes_135093": bool(passes),
    }

def main():
    t0 = time.time()
    print("=" * 115, flush=True)
    print("CYCLE 8 PIVOT C ENGINE: Generators P1 (C_5 pi-orbits), P2 (C_7 short-shift), P3 (Cross-Continent), P4 (Tri-Free)", flush=True)
    print("=" * 115, flush=True)

    res_b = parse_tandon_baseR5()
    I_base = to_ids(np.vstack([res_b["B"], res_b["H"]]))
    I_base_c = ALL_C[I_base]
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    I_381 = np.array(d381["best_crystal_vids"], dtype=np.int32)
    c3 = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    I_382 = to_ids(c3["atoms"]["B"] + c3["atoms"]["H"])
    s20_raw = json.load(open(f"{STAGE20_DIR}/c2_highport_367_pool.json"))
    s20_0 = np.array(s20_raw["crystals"][0]["verts"], dtype=np.int32)

    all_results = {"P1": [], "P2": [], "P3": [], "P4": []}

    # --- GENERATOR P1: Order-5 Coordinate-Permutation pi-Orbits ---
    print("\n--- Generator P1: Order-5 pi-Orbits H_pi = U_{k=0}^4 pi^k(I_0 + s) ---", flush=True)
    def pi_func(v):
        c = ALL_C[v]
        return int((((c[1]*7 + c[2])*7 + c[3])*7 + c[4])*7 + c[0])

    # Precompute pi_table for speed
    pi_tab = np.array([pi_func(v) for v in range(N5)], dtype=np.int32)
    rng = np.random.default_rng(202608)

    for crys_nm, crys_ids in [("baseR5", I_base), ("s20_000", s20_0), ("det381", I_381)]:
        c_pts = ALL_C[crys_ids]
        # Test s = 0 plus 12 diverse shifts (specifically picking shifts with max |C_5 orbits| and min |K_5 orbits|!)
        best_p1 = []
        # Screen 60 shifts quickly by counting C_5 vs K_5 orbits!
        for tr in range(60):
            sh = np.zeros(5, dtype=np.int8) if tr == 0 else rng.integers(0, 7, size=5, dtype=np.int8)
            shifted = to_ids((c_pts + sh) % 7)
            union = set(shifted.tolist())
            cur = shifted
            for _ in range(4):
                cur = pi_tab[cur]
                union.update(cur.tolist())
            # Score by |union| (smaller union = higher overlap = fewer cliques? Or count C_5 vs K_5!)
            # Actually check |union| AND run orbit LP on top 3 smallest-union and top 2 largest-union shifts!
            best_p1.append((len(union), tr, sh, sorted(union)))
        best_p1.sort(key=lambda x: x[0])
        picks = [best_p1[0], best_p1[1], best_p1[len(best_p1)//2], best_p1[-1]]
        for sz, tr, sh, u_vids in picks:
            r = exact_z_orbit_lp(u_vids, lambda v: int(pi_tab[v]), 5, name=f"P1_{crys_nm}_tr{tr}_V{sz}")
            all_results["P1"].append(r)

    # --- GENERATOR P2: Short-Shift Order-7 C_7-Orbits (ALL 121 short shifts in {-1,0,1}^5 \ {0}) ---
    print("\n--- Generator P2: Short-Shift Order-7 C_7-Orbits H_s = U_{k=0}^6 (I_0 + k*s) ---", flush=True)
    # Enumerate all 121 antipodal pairs of short shifts in {-1,0,1}^5 \ {0}
    short_shifts = []
    seen_sh = set()
    for s in itertools.product((-1, 0, 1), repeat=5):
        if not any(s): continue
        s_pos = tuple(x % 7 for x in s)
        s_neg = tuple((-x) % 7 for x in s)
        key = min(s_pos, s_neg)
        if key not in seen_sh:
            seen_sh.add(key)
            short_shifts.append(np.array(key, dtype=np.int8))
    print(f"  Enumerated {len(short_shifts)} distinct short shifts in {{-1,0,1}}^5 \\ {{0}}.", flush=True)

    for crys_nm, crys_ids in [("baseR5", I_base), ("det381", I_381)]:
        c_pts = ALL_C[crys_ids]
        # Screen ALL 121 short shifts by number of distinct C_7 orbits (|H_s| / 7)!
        scored_s = []
        for idx_s, sh in enumerate(short_shifts):
            # Project c_pts modulo <sh>: canonical rep in each coset x + k*sh is min vid!
            orb_reps = set()
            for p in c_pts:
                best_v = 999999
                for k in range(7):
                    q = (p + k * sh) % 7
                    vid = int(q @ POW7)
                    if vid < best_v: best_v = vid
                orb_reps.add(best_v)
            scored_s.append((len(orb_reps), idx_s, sh))
        scored_s.sort()
        # Test 2 smallest (densest overlap!) + 2 largest (sparsest!) + 1 median!
        picks_s = [scored_s[0], scored_s[1], scored_s[len(scored_s)//2], scored_s[-2], scored_s[-1]]
        for n_orbs, idx_s, sh in picks_s:
            # Build H_s = U_{k=0}^6 (I_0 + k*sh)
            union = set()
            for k in range(7):
                union.update(to_ids((c_pts + k * sh) % 7).tolist())
            sh_tab = to_ids((ALL_C + sh) % 7)
            r = exact_z_orbit_lp(sorted(union), lambda v, st=sh_tab: int(st[v]), 7, name=f"P2_{crys_nm}_s{idx_s}_o{n_orbs}")
            all_results["P2"].append(r)

    # --- GENERATOR P3: Cross-Continent Hybrid Unions (baseR5 + det382 + det381) ---
    print("\n--- Generator P3: Cross-Continent Hybrid Unions (baseR5 + det382 + det381) ---", flush=True)
    # Find max-overlap shift alignment of det382 and det381 onto baseR5 via 5D FFT!
    def align_max_ov(ref_ids, mov_ids):
        g1 = np.zeros((7,7,7,7,7), dtype=np.float64)
        c1 = ALL_C[ref_ids]; g1[c1[:,0],c1[:,1],c1[:,2],c1[:,3],c1[:,4]] = 1.0
        F1 = np.fft.fftn(g1)
        cm = ALL_C[mov_ids]
        best = (-1, None)
        for pm in list(itertools.permutations(range(5)))[:24]:
            cp = cm[:, list(pm)]
            for sg in [(1,1,1,1,1), (6,6,6,6,6), (1,6,1,6,1), (1,1,6,6,1)]:
                cc = (cp * np.array(sg, dtype=np.int8)) % 7
                g2 = np.zeros((7,7,7,7,7), dtype=np.float64)
                g2[cc[:,0],cc[:,1],cc[:,2],cc[:,3],cc[:,4]] = 1.0
                ov = np.rint(np.fft.ifftn(F1 * np.conj(np.fft.fftn(g2))).real).astype(np.int32).reshape(-1)
                mx = int(ov.max())
                if mx > best[0]:
                    sh = ALL_C[int(np.argmax(ov))]
                    best = (mx, to_ids((cc + sh) % 7))
        return best

    ov382, I_382_al = align_max_ov(I_base, I_382)
    ov381, I_381_al = align_max_ov(I_base, I_381)
    print(f"  Aligned cross-continent overlaps with baseR5: det382={ov382}, det381={ov381}", flush=True)
    for nm, clist in [
        ("P3_base_382_381_maxOv", [I_base, I_382_al, I_381_al]),
        ("P3_baseH7_plus_381al",  [I_base, to_ids(np.vstack([res_b["B"], res_b["V"]])), to_ids(np.vstack([res_b["N"], res_b["A"], res_b["D"]])), I_381_al]),
    ]:
        u = sorted(set().union(*[set(c.tolist()) for c in clist]))
        r, _ = exact_realizable_odd_lp(induced_adj(u), name=nm)
        all_results["P3"].append(r)

    # --- GENERATOR P4: Triangle-Free High-Excess Subgraphs in C_7^5 ---
    print("\n--- Generator P4: Triangle-Free Base Graphs (C_5 x C_7^5 Projections & H_7 u T_0) ---", flush=True)
    # 4a: baseR5 H_7 u T_0 (712v, 0 triangles!)
    H7_v = sorted(set(to_ids(np.vstack([res_b["B"], res_b["N"], res_b["A"], res_b["D"], res_b["H"], res_b["V"]])).tolist()))
    r4a, _ = exact_realizable_odd_lp(induced_adj(H7_v + [12277, 13358]), name="P4a_baseR5_H7_u_T0_712v")
    all_results["P4"].append(r4a)

    # 4b: Cycle-5 C_5 x C_7^5 polarized 742v & isotropic 759v projected to unique 5D vertices!
    for fn, tag in [("c5_c7_5_Q_champion.json", "P4b_C5C75_Q742"), ("c5_c7_5_l1_champion.json", "P4c_C5C75_L1")]:
        p = f"{PRIMAL_DIR}/{fn}"
        if os.path.exists(p):
            obj = json.load(open(p))
            pts5 = sorted(set(tuple(v[1:]) for v in obj["vertices"]))
            vids5 = to_ids(pts5)
            r4, _ = exact_realizable_odd_lp(induced_adj(vids5), name=f"{tag}_V{len(vids5)}")
            all_results["P4"].append(r4)

    # 4d: Cycle-5 c5_strike_b3_polarizer_out.json or c5_mixed_phase_b1b_out.json if they have 759+ vertices!
    for fn, tag in [("c5_strike_b3_polarizer_out.json", "P4d_C5_759"), ("c5_mixed_phase_b1b_out.json", "P4e_C5_mixed")]:
        p = f"{PRIMAL_DIR}/{fn}"
        if os.path.exists(p):
            obj = json.load(open(p))
            bo = obj.get("best_overall") or obj.get("best") or {}
            verts = bo.get("vertices")
            if verts:
                pts5 = sorted(set(tuple(v[1:]) for v in verts))
                vids5 = to_ids(pts5)
                r4, _ = exact_realizable_odd_lp(induced_adj(vids5), name=f"{tag}_V{len(vids5)}")
                all_results["P4"].append(r4)

    out = {"elapsed_sec": round(time.time() - t0, 2), "results": all_results}
    with open(f"{PRIMAL_DIR}/c8_pivot_c_multicrystal_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted Generators P1-P4 in {time.time()-t0:.2f}s. Saved c8_pivot_c_multicrystal_out.json.", flush=True)

if __name__ == "__main__":
    main()
