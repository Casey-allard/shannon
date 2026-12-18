#!/usr/bin/env python3
"""Track C - Attack 1 (Step 1):
Exact geometric cut analysis (3,056 maximal cliques + 1D-tube <= 3 + 2D-slab <= 10 + 3D-slab <= 33),
3-line arithmetic proof alpha(Z4_H150_152_4D) <= 28,
52-orbit LP pruning check, and fast randomized tabu search for >= 27 on Z4_H150_152_4D.
"""
from __future__ import annotations

import json
import os
import random
import time
from collections import Counter
from itertools import permutations, product

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "6"
os.environ["OPENBLAS_NUM_THREADS"] = "6"
os.environ["MKL_NUM_THREADS"] = "6"

Z4_SPEC = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/feeds/Z4_H150_152_4D_spec.json"
OUT_JSON = "/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_c/z4_step1_cuts_out.json"


def build_B4():
    elems = []
    for perm in permutations(range(4)):
        for fm in range(16):
            signs = tuple(-1 if ((fm >> k) & 1) else 1 for k in range(4))
            elems.append((perm, signs))
    return elems


def compose(g1, g2):
    p1, s1 = g1
    p2, s2 = g2
    return (tuple(p2[p1[k]] for k in range(4)), tuple(s1[k] * s2[p1[k]] for k in range(4)))


def inv_el(g):
    p, s = g
    ip = [0] * 4
    is_ = [0] * 4
    for k in range(4):
        ip[p[k]] = k
        is_[p[k]] = s[k]
    return (tuple(ip), tuple(is_))


def apply_el(pt, g):
    p, s = g
    return tuple((s[k] * pt[p[k]]) % 7 for k in range(4))


def gen_group(gens):
    G = {((0, 1, 2, 3), (1, 1, 1, 1))}
    while True:
        add = set()
        for a in G:
            for b in gens:
                c = compose(a, b)
                if c not in G:
                    add.add(c)
        if not add:
            break
        G |= add
    return sorted(G)


def bron_kerbosch_all_maximal_cliques(n: int, adj_bits: list[int]) -> list[tuple[int, ...]]:
    cliques: list[tuple[int, ...]] = []
    all_ones = (1 << n) - 1

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            clq = []
            tmp = R
            while tmp:
                lsb = tmp & -tmp
                clq.append(lsb.bit_length() - 1)
                tmp ^= lsb
            cliques.append(tuple(clq))
            return
        px = P | X
        best_u = -1
        best_deg = -1
        tmp = px
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            deg = (P & adj_bits[u]).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_u = u
            tmp ^= lsb
        cand = P & ~adj_bits[best_u]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            bk(R | lsb, P & adj_bits[v], X & adj_bits[v])
            P ^= lsb
            X |= lsb
            cand ^= lsb

    bk(0, all_ones, 0)
    return cliques


def solve_lp_cuts(n_vars: int, active_idx: list[int], cuts: list[tuple[list[tuple[int, int]], float]]) -> tuple[float, np.ndarray | None]:
    if len(active_idx) == 0:
        return 0.0, np.zeros(0)
    amap = {u: i for i, u in enumerate(active_idx)}
    na = len(active_idx)
    r_idx, c_idx, vals, rhs = [], [], [], []
    ci = 0
    for entries, b in cuts:
        sub = [(amap[u], c) for u, c in entries if u in amap]
        if not sub:
            continue
        if sum(c for _, c in sub) <= b + 1e-9:
            continue
        for idx, c in sub:
            r_idx.append(ci)
            c_idx.append(idx)
            vals.append(float(c))
        rhs.append(float(b))
        ci += 1
    if ci == 0:
        return float(na), np.ones(na)
    A = coo_matrix((vals, (r_idx, c_idx)), shape=(ci, na)).tocsc()
    res = linprog(-np.ones(na), A_ub=A, b_ub=np.array(rhs, dtype=np.float64), bounds=(0.0, 1.0), method="highs")
    if not res.success:
        return 999.0, None
    return -float(res.fun), res.x


def main():
    t0 = time.time()
    spec = json.load(open(Z4_SPEC))
    n_spec = int(spec["n"])
    spec_edges = {(min(u, v), max(u, v)) for u, v in spec["edges"]}

    # Reconstruct Z4_H150_152_4D from scratch and verify exact vertex-by-vertex match with spec!
    g_z4 = ((2, 3, 0, 1), (-1, 1, 1, -1))
    H = gen_group([g_z4])
    H_set = set(H)
    pts4 = list(product(range(7), repeat=4))
    p2i = {p: i for i, p in enumerate(pts4)}
    d4_del = [dt for dt in product((-1, 0, 1), repeat=4) if any(dt)]

    vis = [-1] * len(pts4)
    all_orbs = []
    for i, p in enumerate(pts4):
        if vis[i] >= 0:
            continue
        oid = len(all_orbs)
        orb = sorted({p2i[apply_el(p, h)] for h in H})
        for qi in orb:
            vis[qi] = oid
        all_orbs.append(orb)

    valid = []
    omap = {}
    for oid, orb in enumerate(all_orbs):
        if len(orb) != 4:
            continue
        oset = set(orb)
        p0 = pts4[orb[0]]
        if all(p2i[tuple((p0[k] + dt[k]) % 7 for k in range(4))] not in oset for dt in d4_del):
            omap[oid] = len(valid)
            valid.append(oid)
    n = len(valid)
    assert n == n_spec == 566

    adj = [set() for _ in range(n)]
    adj_bits = [0] * n
    rebuilt_edges = set()
    for u, oid in enumerate(valid):
        for vi in all_orbs[oid]:
            p = pts4[vi]
            for dt in d4_del:
                oid2 = vis[p2i[tuple((p[k] + dt[k]) % 7 for k in range(4))]]
                v = omap.get(oid2)
                if v is not None and v != u:
                    adj[u].add(v)
                    adj_bits[u] |= (1 << v)
                    rebuilt_edges.add((min(u, v), max(u, v)))
    assert rebuilt_edges == spec_edges, f"Edge mismatch! {len(rebuilt_edges)} vs {len(spec_edges)}"
    print(f"[Verified] Exact vertex-by-vertex match with Z4_H150_152_4D_spec.json: n={n}, |E|={len(rebuilt_edges)}", flush=True)

    # Check which weight-4 orbits are adjacent to 0 = (0,0,0,0)!
    zero_nbrs = set()
    for dt in d4_del:
        p = tuple(dt[k] % 7 for k in range(4))
        oid2 = vis[p2i[p]]
        if oid2 in omap:
            zero_nbrs.add(omap[oid2])
    print(f"Weight-4 orbits adjacent to (0,0,0,0): {len(zero_nbrs)} / {n} (non-nbrs of 0: {n - len(zero_nbrs)})", flush=True)

    # Build ALL 3,056 maximal cliques
    cliques = bron_kerbosch_all_maximal_cliques(n, adj_bits)
    print(f"Maximal cliques: {len(cliques)}, size dist: {dict(sorted(Counter(len(c) for c in cliques).items()))}", flush=True)
    clq_cuts = [([(u, 1) for u in clq], 1.0) for clq in cliques]

    # Build ALL exact geometric packing cuts lifted from C_7^4:
    #   3D-slab (K_2 x C_7^3): alpha <= 33
    #   2D-slab (K_2^2 x C_7^2): alpha <= 10
    #   1D-tube (K_2^3 x C_7): alpha <= 3
    orb_pts = [[pts4[vi] for vi in all_orbs[oid]] for oid in valid]

    # 3D-slab cuts (28 raw -> dedup)
    slab3_map = {}
    for ax in range(4):
        for t in range(7):
            t1 = (t + 1) % 7
            entries = []
            for u in range(n):
                cnt = sum(1 for p in orb_pts[u] if p[ax] in (t, t1))
                if cnt > 0:
                    entries.append((u, cnt))
            key = tuple(entries)
            slab3_map[key] = 33.0
    slab3_cuts = [(list(k), v) for k, v in slab3_map.items()]

    # 2D-slab cuts (294 raw -> dedup)
    slab2_map = {}
    for a in range(4):
        for b in range(a + 1, 4):
            for sa in range(7):
                sa1 = (sa + 1) % 7
                for sb in range(7):
                    sb1 = (sb + 1) % 7
                    entries = []
                    for u in range(n):
                        cnt = sum(1 for p in orb_pts[u] if p[a] in (sa, sa1) and p[b] in (sb, sb1))
                        if cnt > 0:
                            entries.append((u, cnt))
                    key = tuple(entries)
                    slab2_map[key] = 10.0
    slab2_cuts = [(list(k), v) for k, v in slab2_map.items()]

    # 1D-tube cuts (1,372 raw -> dedup)
    tube1_map = {}
    for free_ax in range(4):
        fix_axes = [ax for ax in range(4) if ax != free_ax]
        for s0 in range(7):
            for s1 in range(7):
                for s2 in range(7):
                    r0 = (s0, (s0 + 1) % 7)
                    r1 = (s1, (s1 + 1) % 7)
                    r2 = (s2, (s2 + 1) % 7)
                    entries = []
                    for u in range(n):
                        cnt = sum(
                            1 for p in orb_pts[u]
                            if p[fix_axes[0]] in r0 and p[fix_axes[1]] in r1 and p[fix_axes[2]] in r2
                        )
                        if cnt > 0:
                            entries.append((u, cnt))
                    if sum(c for _, c in entries) > 3:
                        key = tuple(entries)
                        tube1_map[key] = 3.0
    tube1_cuts = [(list(k), v) for k, v in tube1_map.items()]

    # Also check: what about C_7^4's 2x2x2x7 tube with weight-2 or weight-4 orbits?
    # Note: if an orbit has cnt >= 4 in a 1D-tube, it would already self-conflict! Let's assert max cnt <= 3.
    max_tube_cnt = max(max(c for _, c in ents) for ents, _ in tube1_cuts)
    print(f"Unique cuts: clq={len(clq_cuts)}, tube1(<=3)={len(tube1_cuts)} (max_c={max_tube_cnt}), slab2(<=10)={len(slab2_cuts)}, slab3(<=33)={len(slab3_cuts)}", flush=True)

    # Verify known 26-IS satisfies EVERY single cut!
    wit26 = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d3_z4_1vtx_and_cpsat.json"))["local_search"]["witness"]
    wset = set(wit26)
    for name, cut_list in [("clq", clq_cuts), ("tube1", tube1_cuts), ("slab2", slab2_cuts), ("slab3", slab3_cuts)]:
        max_lhs = max(sum(c for u, c in ents if u in wset) for ents, _ in cut_list)
        rhs_val = cut_list[0][1]
        assert max_lhs <= rhs_val, f"Cut {name} violated by wit26: {max_lhs} > {rhs_val}!"
        print(f"  Verify wit26 on {name:5s}: max_lhs = {max_lhs} <= {rhs_val:.0f} [PASS]", flush=True)

    # Compute exact Global LP cascade!
    all_v = list(range(n))
    lp_clq, x_clq = solve_lp_cuts(n, all_v, clq_cuts)
    lp_clq_t1, _ = solve_lp_cuts(n, all_v, clq_cuts + tube1_cuts)
    lp_clq_s2, _ = solve_lp_cuts(n, all_v, clq_cuts + slab2_cuts)
    lp_clq_s3, _ = solve_lp_cuts(n, all_v, clq_cuts + slab3_cuts)
    lp_all, x_all = solve_lp_cuts(n, all_v, clq_cuts + tube1_cuts + slab2_cuts + slab3_cuts)
    print(f"\nGlobal LP cascade on Z4_H150_152_4D (566v):")
    print(f"  clq only         : {lp_clq:.6f}")
    print(f"  clq + tube1(<=3) : {lp_clq_t1:.6f}")
    print(f"  clq + slab2(<=10): {lp_clq_s2:.6f}")
    print(f"  clq + slab3(<=33): {lp_clq_s3:.6f}")
    print(f"  ALL cuts combined: {lp_all:.6f}  (already proves <= {int(np.floor(lp_all + 1e-9))}!)", flush=True)

    # Check 1-vertex-conditioned LP on ALL 52 N-orbits with ALL cuts combined!
    N_orbits = sorted(spec["N_orbits"], key=lambda o: (-len(o), -len(adj[o[0]])))
    all_cuts = clq_cuts + tube1_cuts + slab2_cuts + slab3_cuts
    # Wait: when conditioning on u0 in I, we MUST subtract c(u0) from RHS of every cut containing u0!!
    orb_lp_results = []
    forbidden_prefix = set()
    for k, orb in enumerate(N_orbits):
        u0 = orb[0]
        # Pure 1-vtx conditioning (without deleting prefix) vs progressive orbit deletion
        rem_pure = [v for v in range(n) if v != u0 and v not in adj[u0]]
        rem_prog = [v for v in rem_pure if v not in forbidden_prefix]
        # Tighten RHS for cuts containing u0!
        tight_cuts = []
        for ents, b in all_cuts:
            c0 = 0
            for u, c in ents:
                if u == u0:
                    c0 = c
                    break
            if c0 > 0:
                tight_cuts.append(([(u, c) for u, c in ents if u != u0], b - c0))
            else:
                tight_cuts.append((ents, b))
        lp_pure, _ = solve_lp_cuts(n, rem_pure, tight_cuts)
        lp_prog, _ = solve_lp_cuts(n, rem_prog, tight_cuts)
        orb_lp_results.append({
            "k": k, "u0": u0, "orb_sz": len(orb), "deg": len(adj[u0]),
            "n_pure": len(rem_pure), "1+lp_pure": round(1.0 + lp_pure, 4),
            "n_prog": len(rem_prog), "1+lp_prog": round(1.0 + lp_prog, 4),
        })
        forbidden_prefix |= set(orb)

    max_pure = max(r["1+lp_pure"] for r in orb_lp_results)
    min_pure = min(r["1+lp_pure"] for r in orb_lp_results)
    n_prog_lt27 = sum(1 for r in orb_lp_results if r["1+lp_prog"] < 27.0 - 1e-6)
    n_prog_lt28 = sum(1 for r in orb_lp_results if r["1+lp_prog"] < 28.0 - 1e-6)
    print(f"\n52-Orbit LP with ALL geometric cuts:")
    print(f"  1+lp_pure range: [{min_pure:.4f}, {max_pure:.4f}]")
    print(f"  Progressive orbit deletion: {n_prog_lt27}/52 LP < 27 (PRUNED!), {n_prog_lt28}/52 LP < 28")
    for r in orb_lp_results[:15]:
        print(f"    k={r['k']:2d} u0={r['u0']:3d} |O|={r['orb_sz']:2d} deg={r['deg']:2d} rem={r['n_prog']:3d} 1+lp_pure={r['1+lp_pure']:.4f} 1+lp_prog={r['1+lp_prog']:.4f}", flush=True)

    # Also test: what is the global LP with 1D-tube + 2D-slab + 3D-slab + maximal cliques when we ADD
    # odd-5-cycle cuts or check what vertices have fractional values?
    frac_nz = int(np.sum(x_all > 1e-5))
    print(f"  Global LP nonzero vars: {frac_nz}/{n}, max(x)={np.max(x_all):.4f}, min_pos(x)={np.min(x_all[x_all > 1e-5]):.4f}")

    # Fast 10s aggressive plateau-swap (1,2)-swap + tabu primal search for size >= 27!
    t_ls = time.time()
    rng = random.Random(42)
    best_sz = 0
    best_set = []
    hits_26 = 0
    hits_27 = 0
    adj_list = [sorted(adj[u]) for u in range(n)]
    restarts = 0
    while time.time() - t_ls < 10.0:
        restarts += 1
        # Greedy randomized maximal IS
        order = list(range(n))
        rng.shuffle(order)
        in_s = [False] * n
        conf = [0] * n
        cur = []
        for u in order:
            if conf[u] == 0:
                in_s[u] = True
                cur.append(u)
                for w in adj_list[u]:
                    conf[w] += 1
        # (1,2)-swap + plateau walk
        tabu = [0] * n
        for step in range(1, 2500):
            # Free vertices (conf == 0 and not in S)
            free = [u for u in range(n) if not in_s[u] and conf[u] == 0]
            if free:
                u = rng.choice(free)
                in_s[u] = True
                cur.append(u)
                for w in adj_list[u]:
                    conf[w] += 1
                continue
            # Look for (1,2)-swap: remove v in S, find >=2 non-adjacent vertices with conf==1 adjacent to v
            tight = [u for u in range(n) if not in_s[u] and conf[u] == 1]
            by_owner: dict[int, list[int]] = {}
            for u in tight:
                # Find unique neighbor in S
                owner = -1
                for w in adj_list[u]:
                    if in_s[w]:
                        owner = w
                        break
                by_owner.setdefault(owner, []).append(u)
            improved = False
            owners = list(by_owner.keys())
            rng.shuffle(owners)
            for v in owners:
                cands = by_owner[v]
                if len(cands) >= 2:
                    # Check if any non-adjacent pair in cands
                    found_pair = None
                    for i in range(len(cands)):
                        a = cands[i]
                        for j in range(i + 1, len(cands)):
                            b = cands[j]
                            if not ((adj_bits[a] >> b) & 1):
                                found_pair = (a, b)
                                break
                        if found_pair:
                            break
                    if found_pair:
                        a, b = found_pair
                        in_s[v] = False
                        cur.remove(v)
                        for w in adj_list[v]:
                            conf[w] -= 1
                        for x_add in (a, b):
                            in_s[x_add] = True
                            cur.append(x_add)
                            for w in adj_list[x_add]:
                                conf[w] += 1
                        improved = True
                        break
            if improved:
                continue
            # Plateau (1,1)-swap preferring non-tabu
            cands11 = []
            for v, cs in by_owner.items():
                for u in cs:
                    if tabu[u] <= step:
                        cands11.append((v, u))
            if not cands11:
                # Perturb: drop a random vertex from S
                v = rng.choice(cur)
                in_s[v] = False
                cur.remove(v)
                for w in adj_list[v]:
                    conf[w] -= 1
                tabu[v] = step + 7
            else:
                v, u = rng.choice(cands11)
                in_s[v] = False
                cur.remove(v)
                for w in adj_list[v]:
                    conf[w] -= 1
                in_s[u] = True
                cur.append(u)
                for w in adj_list[u]:
                    conf[w] += 1
                tabu[v] = step + rng.randint(5, 12)
            if len(cur) > best_sz:
                best_sz = len(cur)
                best_set = sorted(cur)
        if len(cur) == 26:
            hits_26 += 1
        elif len(cur) >= 27:
            hits_27 += 1

    # Verify best_set has 0 conflicts
    for i in range(len(best_set)):
        for j in range(i + 1, len(best_set)):
            assert not ((adj_bits[best_set[i]] >> best_set[j]) & 1)
    print(f"\nTabu (1,2)-swap search ({restarts} restarts, 10s): best_sz={best_sz}, hits_26={hits_26}, hits_27={hits_27}", flush=True)

    out = {
        "n": n, "edges": len(rebuilt_edges), "zero_nbrs": len(zero_nbrs),
        "n_cliques": len(clq_cuts), "n_tube1": len(tube1_cuts), "n_slab2": len(slab2_cuts), "n_slab3": len(slab3_cuts),
        "lp_cascade": {
            "clq_only": round(lp_clq, 6),
            "clq_tube1": round(lp_clq_t1, 6),
            "clq_slab2": round(lp_clq_s2, 6),
            "clq_slab3": round(lp_clq_s3, 6),
            "all_cuts": round(lp_all, 6),
        },
        "orbit_lp_summary": {
            "min_1plus_pure": min_pure,
            "max_1plus_pure": max_pure,
            "n_prog_pruned_lt27": n_prog_lt27,
            "n_prog_lt28": n_prog_lt28,
        },
        "orbit_lp_details": orb_lp_results,
        "tabu_search": {
            "restarts": restarts, "best_sz": best_sz, "hits_26": hits_26, "hits_27": hits_27, "best_set": best_set,
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved -> {OUT_JSON} ({out['elapsed_sec']}s)", flush=True)


if __name__ == "__main__":
    main()
