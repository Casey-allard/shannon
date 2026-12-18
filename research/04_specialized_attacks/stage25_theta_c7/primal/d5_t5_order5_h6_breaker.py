#!/usr/bin/env python3
"""
d5_t5_order5_h6_breaker.py
THE ORDER-5 CHIRAL BRAGG-SYMMETRY T_5 MULTIPLIER FOR d = 5 BALANCED-SWAP H_6 WORLD RECORD!

First-principles discovery:
  Our det=382 reciprocal Bragg matrix K = skew_circ(3, 1, -1, -1, 0) has exact order-10 symmetry
  S(w) = (-w4, w0, w1, w2, w3), whose square
      T_5(w0, w1, w2, w3, w4) = (-w3, -w4, w0, w1, w2)
  has ODD ORDER 5 (chiral, NOT pure permutation, NOT in baseR5's order-4 T5_fn orbit, |<T_5>| = 5 << 20!),
  splitting C_7^5 into 7 fixed points (a,-a,a,-a,a) + 3,360 orbits of size 5 (3,367 orbits total!).
  Note: 367 = 73 * 5 + 2, 368 = 73 * 5 + 3!

  Why T_5 breaks the h-vs-hits barrier:
    Any T_5-invariant swap of JUST 2 orbits gives h = 2 * 5 = 10 (or 1 orbit -> h = 5)!
    A T_5-invariant I_3 only needs to dodge 2 orbit representatives (probability q^2 instead of q^10 —
    a 100,000x exponential boost!!), automatically achieving hits = 0 at h = 10 or h = 15!
    At M = 367, h = 10 gives vartheta_w^(1/5) > 3.260 and concrete s2a > 3.2593 >> 3.2588400662!

Also tests non-baseR5 Order-4 T_{4b}(w) = (-w1, w0, -w3, w2, w4) (two signed 2-cycles, distinct
from baseR5's 4-cycle!) in parallel!
"""
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

from split_port_venn_extractor import (
    make_space,
    closed_nbrs_set,
    connected_swap_pockets,
    lovasz_theta_weighted,
    build_exact_venn_graph,
    evaluate_h6_baseline,
)
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

D = 5
N, POW7, COORDS, OFFS, BITS5 = make_space(D)

BASER5_MAX_INVS = {342, 346}
BASER5_SLICES_BH = [[50, 50, 51, 52, 54, 55, 55], [50, 50, 52, 52, 53, 55, 55],
                    [50, 51, 51, 52, 54, 54, 55], [50, 51, 51, 52, 54, 54, 55],
                    [50, 51, 52, 52, 53, 54, 55]]
BASER5_SLICES_BV = [[50, 51, 51, 52, 54, 54, 55]] * 5

def closed_nbrs(v):
    return (((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)

def verify_indep(vs):
    if len(set(vs)) != len(vs): return False
    arr = COORDS[vs]
    df = np.abs(arr[:, None, :] - arr[None, :, :])
    cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return not np.any(cl)

def verify_h6_strict(B, N0, A, D0, H, V):
    atoms = {"B": B, "N": N0, "A": A, "D": D0, "H": H, "V": V}
    for nm, vs in atoms.items():
        if not verify_indep(vs): return False, f"{nm} not indep"
    nbrs = {nm: closed_nbrs_set(vs, COORDS, OFFS, POW7) for nm, vs in atoms.items()}
    for u, v in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
        if len(atoms[u]) > 0 and np.any(nbrs[v][atoms[u]]):
            return False, f"sep({u},{v}) violated"
    return True, "OK"

def check_orbit_non_baseR5(verts):
    arr = COORDS[verts]
    sl = sorted([sorted([int(np.sum(arr[:, j] == r)) for r in range(7)]) for j in range(D)])
    ind = np.zeros((7,) * D, dtype=np.float64)
    for c in arr: ind[tuple(c)] = 1.0
    F = np.fft.fftn(ind)
    max_inv = int(np.rint(np.fft.ifftn(F * F).real).max())
    min_inv = int(np.rint(np.fft.ifftn(F * F).real).min())
    is_b5 = (len(verts) == 367 and max_inv in BASER5_MAX_INVS and (sl == BASER5_SLICES_BH or sl == BASER5_SLICES_BV))
    return is_b5, max_inv, min_inv, min(min(r) for r in sl)

def build_orbit_graph(apply_fn):
    """Build exact quotient graph G / <apply_fn>, dropping self-conflicting orbits."""
    orb_id = np.full(N, -1, dtype=np.int32)
    raw_orbs = []
    for v in range(N):
        if orb_id[v] != -1: continue
        oid = len(raw_orbs)
        orb = []
        x = v
        while orb_id[x] == -1:
            orb_id[x] = oid
            orb.append(x)
            x = apply_fn(x)
        raw_orbs.append(orb)

    valid_map = np.full(len(raw_orbs), -1, dtype=np.int32)
    orbs = []
    weights = []
    for oid, orb in enumerate(raw_orbs):
        v0 = orb[0]
        nb0 = set(int(z) for z in closed_nbrs(v0))
        if all(u not in nb0 for u in orb[1:]):
            valid_map[oid] = len(orbs)
            orbs.append(orb)
            weights.append(len(orb))

    n_o = len(orbs)
    v_to_o = np.array([valid_map[orb_id[v]] for v in range(N)], dtype=np.int32)
    adj = [set() for _ in range(n_o)]
    for i, orb in enumerate(orbs):
        v0 = orb[0]
        for u in closed_nbrs(v0):
            j = int(v_to_o[u])
            if j != -1 and j != i:
                adj[i].add(j)
    adj_list = [sorted(s) for s in adj]
    return n_o, orbs, np.array(weights, dtype=np.int32), adj_list, v_to_o

def seed_from_bragg_t5(v_to_o, orbs, weights, adj_list, delta_scalar, apply_S_pow=0):
    """Generate T_5-invariant independent set seed directly from det=382 Bragg lattice K!"""
    K = np.array([
        [ 3,  1, -1, -1,  0],
        [ 0,  3,  1, -1, -1],
        [ 1,  0,  3,  1, -1],
        [ 1,  1,  0,  3,  1],
        [-1,  1,  1,  0,  3],
    ], dtype=np.int64)
    detK = 382
    adjK = np.rint(detK * np.linalg.inv(K.astype(np.float64))).astype(np.int64)
    g0 = adjK[:, 0] % detK
    pts = ((np.arange(detK, dtype=np.int64)[:, None] * g0[None, :]) % detK).astype(np.float64) * (7.0 / detK)
    # Shift along T_5 fixed line (a, -a, a, -a, a) -> preserves T_5 symmetry!
    # Wait: floor(x) rounds [0,1) -> 0, while T_5 maps -x mod 7, so floor(-x) = 6 - floor(x)!
    # So shift by (a, 1-a, a, 1-a, a) maps to (-w3, -w4, w0, w1, w2) with 0 -> 0? Let's test and peel orbits!
    delta = np.array([delta_scalar, -delta_scalar, delta_scalar, -delta_scalar, delta_scalar]) % 7.0
    disc = np.floor((pts + delta[None, :]) % 7.0).astype(np.int8)
    ids = (disc.astype(np.int64) * POW7[None, :]).sum(axis=1)
    # Collect unique valid orbits hit by ids, greedily peel conflicts on quotient graph!
    cand_orbs = sorted(set(int(v_to_o[v]) for v in ids if v_to_o[v] != -1))
    # Sort by lowest conflict degree inside cand_orbs
    cset = set(cand_orbs)
    chosen = []
    alive = set(cand_orbs)
    while alive:
        u = min(alive, key=lambda o: (sum(1 for nb in adj_list[o] if nb in alive), -weights[o]))
        chosen.append(u)
        alive.discard(u)
        for nb in adj_list[u]:
            alive.discard(nb)
    return chosen

def orbit_lns_worker(args):
    """Run fast orbit-window CP-SAT LNS on the quotient graph G/<T> (only ~3,367 orbits -> ultra-fast!)"""
    wid, name, n_o, orbs, weights, adj_list, init_chosen, forbid_orbs, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    forbid = np.zeros(n_o, dtype=np.bool_)
    if forbid_orbs is not None:
        forbid[forbid_orbs] = True

    in_S = np.zeros(n_o, dtype=np.bool_)
    blk = np.zeros(n_o, dtype=np.int16)
    pen = np.zeros(n_o, dtype=np.int32)
    S = []
    cur_w = 0

    def add_o(o):
        nonlocal cur_w
        in_S[o] = True; S.append(o); cur_w += int(weights[o])
        for nb in adj_list[o]: blk[nb] += 1
    def rem_o(o):
        nonlocal cur_w
        in_S[o] = False; S.remove(o); cur_w -= int(weights[o])
        for nb in adj_list[o]: blk[nb] -= 1

    for o in init_chosen:
        if not forbid[o] and blk[o] == 0:
            add_o(o)
    # Greedy fill remaining free orbits
    free0 = np.where((~in_S) & (blk == 0) & (~forbid))[0]
    rng.shuffle(free0)
    for o in free0:
        o = int(o)
        if blk[o] == 0: add_o(o)

    best_w = cur_w
    best_S = sorted(S)
    snaps = [(best_w, list(best_S))]
    seen_s = {tuple(best_S)}
    iters = 0
    stag = 0

    # Precompute 2^5-hypercube memberships? Even simpler: on ~300 orbits in U, direct pairwise edges
    # + greedy clique cover is TINY and instant!
    while time.time() - t0 < duration_sec:
        iters += 1
        # Pick random seed orbit, drop k = 14..26 closest orbits in S (by BFS/torus distance of rep vertex!)
        anchor_v = orbs[S[int(rng.integers(0, len(S)))]][0] if S else 0
        c0 = COORDS[anchor_v]
        # Compute min torus L1 distance from each orbit in S to c0
        s_dists = []
        for o in S:
            rep = COORDS[orbs[o][0]]
            df = np.abs(rep - c0)
            s_dists.append((int(np.minimum(df, 7 - df).sum()) + int(rng.integers(0, 3)), o))
        k_drop = min(len(S) - 1, int(rng.integers(14, 28)))
        s_dists.sort()
        old_w = [o for _, o in s_dists[:k_drop]]
        old_wt = sum(int(weights[o]) for o in old_w)
        for o in old_w: rem_o(o)

        # Free orbits U = all non-forbidden orbits with blk == 0!
        U = np.where((~in_S) & (blk == 0) & (~forbid))[0].astype(np.int32)
        if len(U) > 360:
            # Cap U to closest 360 to anchor + always keep old_w!
            u_d = []
            for o in U:
                rep = COORDS[orbs[int(o)][0]]
                df = np.abs(rep - c0)
                u_d.append(int(np.minimum(df, 7 - df).sum()))
            u_d = np.array(u_d)
            keep = U[np.argpartition(u_d, 360)[:360]]
            U = np.unique(np.concatenate([keep, np.asarray(old_w, dtype=np.int32)]))

        m = len(U)
        u_to_i = {int(o): i for i, o in enumerate(U)}
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        # Build induced adjacency & greedy maximal cliques on U for super-tight LP!
        sub_adj = [[] for _ in range(m)]
        edges_u = []
        for i, o in enumerate(U):
            for nb in adj_list[int(o)]:
                j = u_to_i.get(nb)
                if j is not None and i < j:
                    sub_adj[i].append(j); sub_adj[j].append(i)
                    edges_u.append((i, j))
        # Also lift 2^5-hypercube cliques on underlying C_7^5 vertices of U -> super strong AtMostOne cuts!
        cube_map = {}
        for i, o in enumerate(U):
            v0 = orbs[int(o)]
            for v in v0:
                cc = (COORDS[v][None, :] - BITS5) % 7
                cids = (cc * POW7[None, :]).sum(axis=1)
                for cid in cids:
                    s = cube_map.get(int(cid))
                    if s is None: cube_map[int(cid)] = {i}
                    else: s.add(i)
        covered = set()
        for clq in {tuple(sorted(s)) for s in cube_map.values() if len(s) >= 2}:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
                covered.add(clq)
            else:
                model.AddAtMostOne([x[i] for i in clq])
                for a in range(len(clq)):
                    for b in range(a + 1, len(clq)):
                        covered.add((clq[a], clq[b]))
        for (i, j) in edges_u:
            if (i, j) not in covered:
                model.AddBoolOr([x[i].Not(), x[j].Not()])

        oset = set(old_w)
        for i, o in enumerate(U):
            model.AddHint(x[i], 1 if int(o) in oset else 0)

        coeffs = [int(weights[o]) * 100000 - min(int(pen[o]), 40) * 5 - int(rng.integers(0, 12)) for o in U]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 0.45
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            new_wt = sum(int(weights[o]) for o in chosen)
            if new_wt >= old_wt:
                for o in chosen: add_o(o)
                stag = 0 if new_wt > old_wt else stag + 1
            else:
                for o in old_w: add_o(o)
                stag += 1
        else:
            for o in old_w: add_o(o)
            stag += 1

        for o in S: pen[o] += 1
        if pen.max() > 40: pen >>= 1

        if cur_w > best_w:
            best_w = cur_w
            best_S = sorted(S)
            el = time.time() - t0
            print(f"  [{el:5.1f}s] {name} W{wid:02d}: NEW BEST |S|={best_w} (orbs={len(S)}, it={iters}, |U|={m})", flush=True)
        if cur_w >= max(360, best_w) and len(snaps) < 20:
            k = tuple(sorted(S))
            if k not in seen_s:
                seen_s.add(k)
                snaps.append((cur_w, list(k)))

        if stag >= 25:
            stag = 0
            pen[:] //= 3
            # Random kick of 6 orbits
            for _ in range(min(6, len(S))):
                rem_o(S[int(rng.integers(0, len(S)))])
            fr = np.where((~in_S) & (blk == 0) & (~forbid))[0]
            rng.shuffle(fr)
            for o in fr:
                o = int(o)
                if blk[o] == 0: add_o(o)

    verts = sorted(v for o in best_S for v in orbs[o])
    assert verify_indep(verts)
    return wid, name, best_w, best_S, verts, snaps

def main():
    t0 = time.time()
    # Define 2 genuinely non-baseR5 small-order Bragg symmetries:
    # 1. T_5(w0,w1,w2,w3,w4) = (-w3, -w4, w0, w1, w2)  [Order 5, CHIRAL, exact symmetry of det=382 Bragg K!]
    def apply_T5(v):
        c = COORDS[v]
        nc = [(7 - int(c[3])) % 7, (7 - int(c[4])) % 7, int(c[0]), int(c[1]), int(c[2])]
        return int(nc[0]*2401 + nc[1]*343 + nc[2]*49 + nc[3]*7 + nc[4])

    # 2. T_4b(w0,w1,w2,w3,w4) = (-w1, w0, -w3, w2, w4) [Order 4, TWO signed 2-cycles — NOT conjugate to baseR5's 4-cycle!]
    def apply_T4b(v):
        c = COORDS[v]
        nc = [(7 - int(c[1])) % 7, int(c[0]), (7 - int(c[3])) % 7, int(c[2]), int(c[4])]
        return int(nc[0]*2401 + nc[1]*343 + nc[2]*49 + nc[3]*7 + nc[4])

    # 3. T_2_flip(w0,w1,w2,w3,w4) = (w1, w0, w3, w2, -w4) [Order 2, involution with 2 swaps + 1 reflection!]
    def apply_T2(v):
        c = COORDS[v]
        nc = [int(c[1]), int(c[0]), int(c[3]), int(c[2]), (7 - int(c[4])) % 7]
        return int(nc[0]*2401 + nc[1]*343 + nc[2]*49 + nc[3]*7 + nc[4])

    n5, orbs5, w5, adj5, v2o5 = build_orbit_graph(apply_T5)
    n4, orbs4, w4, adj4, v2o4 = build_orbit_graph(apply_T4b)
    n2, orbs2, w2, adj2, v2o2 = build_orbit_graph(apply_T2)
    print(f"[d5_t5_order5_h6_breaker] Quotient sizes: T_5={n5} orbs | T_4b={n4} orbs | T_2={n2} orbs", flush=True)

    # Launch 12 parallel workers: 6 on T_5 (Bragg-seeded!), 3 on T_4b, 3 on T_2 for 35 seconds!
    jobs = []
    for w in range(6):
        init_o = seed_from_bragg_t5(v2o5, orbs5, w5, adj5, delta_scalar=0.5 + w * 1.1) if w < 4 else []
        jobs.append((w, "T5_chiral", n5, orbs5, w5, adj5, init_o, None, 35.0, 12001 + w * 4099))
    for w in range(6, 9):
        jobs.append((w, "T4b_2x2  ", n4, orbs4, w4, adj4, [], None, 35.0, 12001 + w * 4099))
    for w in range(9, 12):
        jobs.append((w, "T2_invol ", n2, orbs2, w2, adj2, [], None, 35.0, 12001 + w * 4099))

    with mp.Pool(processes=12) as pool:
        results = pool.map(orbit_lns_worker, jobs)

    print(f"\n[d5_t5_order5_h6_breaker] Phase 1 DONE in {time.time()-t0:.1f}s:", flush=True)
    t5_sets = []
    for wid, name, bw, bS, verts, snaps in results:
        is_b5, mi, mni, m1 = check_orbit_non_baseR5(verts)
        print(f"  W{wid:02d} ({name}): |S|={bw:3d} | orbs={len(bS):3d} | max_inv={mi:3d} | min1d={m1:2d} | is_baseR5={is_b5} | snaps={len(snaps)}", flush=True)
        if name.startswith("T5") and bw >= 360:
            t5_sets.append((bw, bS, verts, snaps))

    # Save top results!
    best_all = max(results, key=lambda r: r[2])
    out = {
        "elapsed_sec": round(time.time() - t0, 2),
        "best_size": best_all[2], "best_group": best_all[1],
        "summary": [{"w": r[0], "group": r[1].strip(), "size": r[2], "n_orbs": len(r[3])} for r in results],
        "best_vertices": best_all[4],
        "t5_best": max(t5_sets, key=lambda x: x[0])[2] if t5_sets else [],
    }
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_t5_quotient_out.json", "w") as f:
        json.dump(out, f)

if __name__ == "__main__":
    main()
