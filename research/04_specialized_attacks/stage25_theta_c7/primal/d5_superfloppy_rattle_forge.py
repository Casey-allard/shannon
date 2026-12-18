#!/usr/bin/env python3
"""
d5_superfloppy_rattle_forge.py
THE SUPER-FLOPPY RATTLE-CRYSTAL + RATTLE-SPECTRUM FFT H_6 / V_r WORLD-RECORD FORGE!

Phase 1 (50s, 12 parallel workers):
  Evolves our certified non-baseR5 M=367 full-torus crystals (pool_0..5 + W00_I2) at CONSTANT
  |S| = 367 to MAXIMIZE the number of disjoint (1,1) rattle pockets (tight1 sites with L_1 >= 2!),
  using exact CP-SAT tight1 indicator constraints:
      x_w + t_w <= 1,   sum_{u in U cap N(w)} x_u + (deg_w - 1) * t_w <= deg_w.
  (Also immediately saves any |S| >= 368 direct bonus record if a free vertex opens!)

Phase 2 (30s, Rattle-Spectrum 5D FFT + Exact Sign-Flip Subset CP-SAT):
  For each super-floppy crystal I_1 with L mutually non-conflicting rattle pairs P_1..P_L:
    1. Computes hit_count_p(t) = |(I_3 + t) cap (N[u_p] cap N[v_p])| across ALL 16,807 shifts t
       x 400 D_7 wr S_5 orientations of non-baseR5 367-sets via 5D FFT!
    2. Finds shifts t* with MAXIMUM count of simultaneous ZERO-HIT pockets Z(t*) = {p : hits_p(t*) == 0}!
    3. Solves a 1-millisecond exact Sign-Flip & Subset CP-SAT over Z(t*) choosing orientation
       sigma_p in {0, 1} (which side goes to H vs V!) to eliminate ALL cross-pocket hits while
       maximizing Balanced-Swap H_6 (and also evaluates zero-same-pocket-hit Multi-Pocket Venn V_r!).
    4. Runs exact CLARABEL SDP + exact big-int concrete s2a finite-power projection + zero-trust verification!
"""
import json
import multiprocessing as mp
import sys
import time
import numpy as np
import cvxpy as cp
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
SLICE_VERTS = [[np.where(COORDS[:, c] == r)[0].astype(np.int32) for r in range(7)] for c in range(D)]

BASER5_MAX_INVS = {342, 346}
BASER5_SLICES_BH = [[50, 50, 51, 52, 54, 55, 55], [50, 50, 52, 52, 53, 55, 55],
                    [50, 51, 51, 52, 54, 54, 55], [50, 51, 51, 52, 54, 54, 55],
                    [50, 51, 52, 52, 53, 54, 55]]
BASER5_SLICES_BV = [[50, 51, 51, 52, 54, 54, 55]] * 5

def closed_nbrs(v):
    return (((COORDS[v] + OFFS) % 7) * POW7).sum(axis=1)

def verify_indep(vs):
    if len(set(vs)) != len(vs):
        return False
    arr = COORDS[vs]
    diff = np.abs(arr[:, None, :] - arr[None, :, :])
    dist = np.minimum(diff, 7 - diff)
    cl = np.all(dist <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return not np.any(cl)

def verify_h6_strict(B, N0, A, D0, H, V):
    atoms = {"B": B, "N": N0, "A": A, "D": D0, "H": H, "V": V}
    for nm, vs in atoms.items():
        if not verify_indep(vs):
            return False, f"atom {nm} not indep"
    nbrs = {nm: closed_nbrs_set(vs, COORDS, OFFS, POW7) for nm, vs in atoms.items()}
    for u, v in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
        if len(atoms[u]) > 0 and np.any(nbrs[v][atoms[u]]):
            return False, f"sep({u},{v}) violated"
    return True, "OK"

def is_baseR5_orbit(verts):
    arr = COORDS[verts]
    sl = sorted([sorted([int(np.sum(arr[:, j] == r)) for r in range(7)]) for j in range(D)])
    ind = np.zeros((7,) * D, dtype=np.float64)
    for c in arr:
        ind[tuple(c)] = 1.0
    F = np.fft.fftn(ind)
    max_inv = int(np.rint(np.fft.ifftn(F * F).real).max())
    is_b5 = (len(verts) == 367 and max_inv in BASER5_MAX_INVS and (sl == BASER5_SLICES_BH or sl == BASER5_SLICES_BV))
    return is_b5, max_inv, min(min(r) for r in sl)

def build_cliques(U):
    m = len(U)
    c_coords = (COORDS[U][:, None, :] - BITS5[None, :, :]) % 7
    cube_ids = (c_coords * POW7[None, None, :]).sum(axis=2)
    cubes = {}
    for i in range(m):
        row = cube_ids[i]
        for b in range(32):
            cid = int(row[b])
            lst = cubes.get(cid)
            if lst is None:
                cubes[cid] = [i]
            else:
                lst.append(i)
    return {tuple(lst) for lst in cubes.values() if len(lst) >= 2}

def extract_rattle_pairs(verts):
    """Return all (u, v, l1) tight1 rattle pairs of independent set verts, plus max disjoint subset!"""
    in_S = np.zeros(N, dtype=np.bool_)
    in_S[verts] = True
    blk = np.zeros(N, dtype=np.int16)
    for v in verts:
        blk[closed_nbrs(v)] += 1
    t1 = np.where((~in_S) & (blk == 1))[0]
    by_u = {}
    for v in t1:
        v = int(v)
        nb = closed_nbrs(v)
        bl = nb[in_S[nb]]
        if len(bl) == 1:
            u = int(bl[0])
            df = np.abs(COORDS[u] - COORDS[v])
            l1 = int(np.minimum(df, 7 - df).sum())
            by_u.setdefault(u, []).append((v, l1))
    # For each mobile u, pick its highest-L1 partner v (smallest |N[u] cap N[v]|!)
    pairs = []
    for u, vlist in by_u.items():
        vlist.sort(key=lambda x: -x[1])
        pairs.append((u, vlist[0][0], vlist[0][1]))
    # Sort by L1 descending (L1=3,4,5 first!) and greedily extract mutually non-conflicting rattle pairs
    # (u_i != u_j AND v_i not close to v_j — note u_i already not close to v_j since v_j's unique blocker is u_j!)
    pairs.sort(key=lambda x: -x[2])
    disjoint = []
    for (u, v, l1) in pairs:
        cv = COORDS[v]
        ok = True
        for (_, v2, _) in disjoint:
            df = np.abs(cv - COORDS[v2])
            if np.all(np.minimum(df, 7 - df) <= 1):
                ok = False
                break
        if ok:
            disjoint.append((u, v, l1))
    return len(t1), len(by_u), pairs, disjoint

def floppy_worker(args):
    wid, init_verts, prefer_high_l1, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    S = list(init_verts)
    M = len(S)
    in_S = np.zeros(N, dtype=np.bool_)
    blk = np.zeros(N, dtype=np.int16)
    pen = np.zeros(N, dtype=np.int32)
    for v in S:
        in_S[v] = True
        blk[closed_nbrs(v)] += 1

    def add_vs(vs):
        for v in vs:
            in_S[v] = True; S.append(v); blk[closed_nbrs(v)] += 1
    def rem_vs(vs):
        vset = set(vs)
        for v in vs:
            in_S[v] = False; blk[closed_nbrs(v)] -= 1
        S[:] = [u for u in S if u not in vset]

    t1_0, mob_0, _, disj_0 = extract_rattle_pairs(S)
    best_mob = len(disj_0)
    best_t1 = t1_0
    best_S = sorted(S)
    best_disj = disj_0
    iters = 0
    stag = 0

    while time.time() - t0 < duration_sec:
        iters += 1
        # Choose 2-slice window (65%) or 5D ball (35%)
        if rng.random() < 0.65:
            c = int(rng.integers(0, D))
            r0 = int(rng.integers(0, 7))
            win = np.concatenate([SLICE_VERTS[c][r0], SLICE_VERTS[c][(r0 + 1) % 7]])
            old_w = [int(v) for v in win if in_S[v]]
            rem_vs(old_w)
            U = win[blk[win] == 0]
            tlim = 0.65
        else:
            c0 = COORDS[int(rng.integers(0, N))]
            s_arr = np.asarray(S, dtype=np.int32)
            diff = np.abs(COORDS[s_arr] - c0[None, :])
            l1 = np.minimum(diff, 7 - diff).sum(axis=1) * 3 + np.minimum(diff, 7 - diff).max(axis=1) * 2
            k_drop = min(M - 1, int(rng.integers(32, 52)))
            idx_drop = np.argpartition(l1, k_drop)[:k_drop]
            old_w = [int(s_arr[i]) for i in idx_drop]
            rem_vs(old_w)
            U = np.where(blk == 0)[0].astype(np.int32)
            if len(U) > 520:
                ud = np.abs(COORDS[U] - c0[None, :])
                ul1 = np.minimum(ud, 7 - ud).sum(axis=1)
                U = U[np.argpartition(ul1, 520)[:520]]
                U = np.unique(np.concatenate([U, np.asarray(old_w, dtype=np.int32)]))
            tlim = 0.65

        m = len(U)
        k_old = len(old_w)
        if m == 0:
            add_vs(old_w); continue

        clqs = build_cliques(U)
        # Build neighbor lists inside U for exact tight1 constraints!
        u_coords = COORDS[U]
        diff = np.abs(u_coords[:, None, :] - u_coords[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        adj = np.all(dist <= 1, axis=2)
        np.fill_diagonal(adj, False)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in clqs:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        model.Add(sum(x) >= k_old)

        # Create exact tight1 indicator t[i] for each vertex i in U!
        # t[i] = 1 ==> x[i] = 0 AND sum_{j in N_U(i)} x[j] <= 1!
        # Also discourage adjacent tight1 vertices on the same blocker by letting t be unweighted or L1-weighted!
        t_vars = []
        t_weights = []
        l1_mat = dist.sum(axis=2)
        for i in range(m):
            nbrs = np.where(adj[i])[0]
            deg_i = len(nbrs)
            if deg_i == 0:
                continue
            ti = model.NewBoolVar(f"t{i}")
            model.Add(x[i] + ti <= 1)
            if deg_i >= 2:
                model.Add(sum(x[int(j)] for j in nbrs) + (deg_i - 1) * ti <= deg_i)
            t_vars.append(ti)
            # Optionally prefer vertices whose neighbors in U are at higher L1 distance!
            if prefer_high_l1:
                avg_l1 = float(l1_mat[i, nbrs].mean())
                t_weights.append(int(200 + 80 * avg_l1))
            else:
                t_weights.append(300)

        # Also track vertices OUTSIDE U that had blk == 1 (from fixed S) — wait: vertices with blk_fixed == 0
        # outside win? Only vertices in N[old_w] outside win could become tight1, which is tiny; focusing on U
        # already directly maximizes tight1 inside the window!
        oset = set(old_w)
        for i, u in enumerate(U):
            model.AddHint(x[i], 1 if int(u) in oset else 0)

        obj_v = list(x) + t_vars
        obj_c = [1000000 - min(int(pen[u]), 30) * 6 - int(rng.integers(0, 10)) for u in U] + t_weights
        model.Maximize(cp_model.LinearExpr.WeightedSum(obj_v, obj_c))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = float(tlim)
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)

        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
            if len(chosen) > k_old:
                add_vs(chosen)
                print(f"  🔥🔥🔥 BONUS DIRECT M={len(S)} RECORD ON FLOPPY W{wid:02d}!! 🔥🔥🔥", flush=True)
                with open(f"/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_record_{len(S)}_f{wid}.json", "w") as bf:
                    json.dump({"d": 5, "size": len(S), "vertices": sorted(S)}, bf)
                rem_vs(chosen); add_vs(old_w)
                continue
            elif len(chosen) == k_old:
                add_vs(chosen)
                t1_n, mob_n, _, disj_n = extract_rattle_pairs(S)
                # Accept if disjoint rattle count didn't drop by > 1 (or strictly improved!)
                if len(disj_n) >= best_mob - (2 if stag >= 10 else 1):
                    if len(disj_n) > best_mob or (len(disj_n) == best_mob and t1_n > best_t1):
                        best_mob = len(disj_n)
                        best_t1 = t1_n
                        best_S = sorted(S)
                        best_disj = disj_n
                        stag = 0
                        el = time.time() - t0
                        l1h = {}
                        for _, _, l1v in disj_n:
                            l1h[l1v] = l1h.get(l1v, 0) + 1
                        print(f"  [{el:5.1f}s] FLOPPY W{wid:02d}: NEW MAX RATTLE disj={best_mob:2d} (mob_u={mob_n:2d}, t1={t1_n:2d}) L1={l1h}", flush=True)
                    else:
                        stag += 1
                else:
                    rem_vs(chosen); add_vs(old_w); stag += 1
            else:
                add_vs(old_w); stag += 1
        else:
            add_vs(old_w); stag += 1

        for u in S:
            pen[u] += 1
        if pen.max() > 35:
            pen >>= 1

    assert verify_indep(best_S)
    is_b5, max_inv, min1d = is_baseR5_orbit(best_S)
    return {
        "worker": wid, "size": len(best_S), "is_baseR5": is_b5,
        "max_inv": max_inv, "min_1d_slice": min1d,
        "disj_rattle": len(best_disj), "tight1": best_t1,
        "rattle_pairs": best_disj, "vertices": best_S, "iters": iters,
    }

def solve_optimal_sign_flip_subset(I1, zero_pockets, I3):
    """
    Given k = len(zero_pockets) disjoint rattle pockets (u_p, v_p) that EACH have 0 same-pocket hits
    against I_3, find the subset S subseteq {0..k-1} AND sign flips sigma_p in {0, 1} (which side
    goes to H vs V!) that have ZERO cross-pocket hits (hits_H6 == 0) AND maximize Balanced-Swap H_6!
    """
    k = len(zero_pockets)
    if k == 0:
        return [], [], []
    # Precompute for each p in 0..k-1:
    #   mask_u[p] = indices of I_3 in N[u_p]
    #   mask_v[p] = indices of I_3 in N[v_p]
    # Note: since same-pocket hits == 0, mask_u[p] and mask_v[p] are DISJOINT!
    I3_arr = np.asarray(I3, dtype=np.int32)
    z_map = {int(z): zi for zi, z in enumerate(I3)}
    n_z = len(I3)
    in_u = [[] for _ in range(n_z)]
    in_v = [[] for _ in range(n_z)]
    for p, (u, v, _) in enumerate(zero_pockets):
        for w in closed_nbrs(u):
            zi = z_map.get(int(w))
            if zi is not None:
                in_u[zi].append(p)
        for w in closed_nbrs(v):
            zi = z_map.get(int(w))
            if zi is not None:
                in_v[zi].append(p)

    model = cp_model.CpModel()
    # For each pocket p:
    #   keep_0[p] = 1: pocket active in orientation (H <- u_p, V <- v_p)
    #   keep_1[p] = 1: pocket active in flipped orientation (H <- v_p, V <- u_p)
    #   keep_0[p] + keep_1[p] <= 1 (at most one!)
    k0 = [model.NewBoolVar(f"k0_{p}") for p in range(k)]
    k1 = [model.NewBoolVar(f"k1_{p}") for p in range(k)]
    for p in range(k):
        model.Add(k0[p] + k1[p] <= 1)

    ad_vars = []
    for zi in range(n_z):
        # z hits H iff some p in in_u[zi] has k0[p]=1 OR some p in in_v[zi] has k1[p]=1
        # z hits V iff some p in in_v[zi] has k0[p]=1 OR some p in in_u[zi] has k1[p]=1
        h_lits = [k0[p] for p in in_u[zi]] + [k1[p] for p in in_v[zi]]
        v_lits = [k0[p] for p in in_v[zi]] + [k1[p] for p in in_u[zi]]
        if not h_lits and not v_lits:
            continue
        dz = model.NewBoolVar(f"d_{zi}")
        az = model.NewBoolVar(f"a_{zi}")
        model.Add(dz + az <= 1)  # EXACT ZERO CROSS-POCKET HITS!!
        for lit in h_lits:
            model.Add(dz >= lit)
        for lit in v_lits:
            model.Add(az >= lit)
        ad_vars.append(dz)
        ad_vars.append(az)

    # Maximize 400 * h - 75 * (A + D) (exact Balanced-Swap proxy!)
    model.Maximize(sum(400 * (k0[p] + k1[p]) for p in range(k)) - sum(75 * v for v in ad_vars))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 0.25
    solver.parameters.num_search_workers = 1
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return [], [], []

    H_new, V_new = [], []
    pockets_used = []
    I1_set = set(I1)
    for p, (u, v, _) in enumerate(zero_pockets):
        if solver.Value(k0[p]) == 1:
            H_new.append(u); V_new.append(v); pockets_used.append(([u], [v]))
            I1_set.discard(u)
        elif solver.Value(k1[p]) == 1:
            # Flip: u stays in I2 (so in V!), v goes to I1 (so in H!)
            # Note: since all pockets are mutually disjoint, flipping pocket p gives valid I1' and I2'!
            H_new.append(v); V_new.append(u); pockets_used.append(([v], [u]))
            I1_set.discard(u)
    B_new = sorted(I1_set)
    return B_new, H_new, V_new, pockets_used

def main():
    pool_json = sys.argv[1]
    prev_json = sys.argv[2]
    out_json = sys.argv[3]
    phase1_sec = float(sys.argv[4]) if len(sys.argv) > 4 else 50.0
    t0 = time.time()
    rng = np.random.default_rng(20268888)

    pool_d = json.load(open(pool_json))
    non_b5 = [w for w in pool_d["witnesses"] if not w.get("is_baseR5", False) and w["size"] == 367]
    seeds = [sorted(w["vertices"]) for w in non_b5]
    prev_d = json.load(open(prev_json))
    seeds.append(sorted(prev_d["best_h6"]["I2"]))
    seeds.append(sorted(prev_d["best_h6"]["I3"]))

    print(f"[d5_superfloppy_rattle_forge] Phase 1: Evolving 12 SUPER-FLOPPY non-baseR5 M=367 crystals ({phase1_sec:.0f}s)...", flush=True)
    jobs = [(w, seeds[w % len(seeds)], (w % 2 == 0), phase1_sec, 31001 + w * 6997) for w in range(12)]
    with mp.Pool(processes=12) as pool:
        floppy_res = pool.map(floppy_worker, jobs)

    floppy_res.sort(key=lambda r: (-r["disj_rattle"], -r["tight1"]))
    print(f"\n[d5_superfloppy_rattle_forge] Phase 1 DONE ({time.time()-t0:.1f}s)! Floppy crystal leaderboard:", flush=True)
    for r in floppy_res:
        l1h = {}
        for _, _, l1v in r["rattle_pairs"]:
            l1h[l1v] = l1h.get(l1v, 0) + 1
        print(f"  W{r['worker']:02d}: disj_rattle={r['disj_rattle']:2d} (t1={r['tight1']:2d}) | max_inv={r['max_inv']:3d} | min1d={r['min_1d_slice']:2d} | is_baseR5={r['is_baseR5']} | L1={l1h}", flush=True)

    # Filter strictly non-baseR5 floppy crystals!
    non_b5_floppy = [r for r in floppy_res if not r["is_baseR5"]]

    # Phase 2: RATTLE-SPECTRUM 5D FFT across top 6 super-floppy crystals x 450 oriented non-baseR5 I_3 sets!
    print(f"\n[d5_superfloppy_rattle_forge] Phase 2: Rattle-Spectrum 5D FFT + Exact Sign-Flip Subset CP-SAT...", flush=True)
    # Build 450 oriented non-baseR5 M=367 candidate I_3 sets (from BOTH original seeds AND new floppy crystals!)
    all_367 = [r["vertices"] for r in non_b5_floppy[:6]] + seeds[:6]
    i3_cands = []
    for base in all_367:
        c0 = COORDS[np.asarray(base, dtype=np.int32)]
        for _ in range(36):
            perm = rng.permutation(D)
            signs = rng.choice([-1, 1], size=D)
            cc = (c0[:, perm] * signs[None, :]) % 7
            i3_cands.append(sorted(int(v) for v in (cc * POW7[None, :]).sum(axis=1)))

    print(f"  Precomputing 5D FFTs for {len(i3_cands)} oriented non-baseR5 M=367 I_3 sets ({len(i3_cands)*N/1e6:.2f}M shifts/crystal)...", flush=True)
    i3_ffts = [np.conj(np.fft.fftn(np.isin(np.arange(N), vs).astype(np.float64).reshape((7,)*D))) for vs in i3_cands]

    best_h6 = None
    best_s2a = None
    best_venn = None
    seen_crystals = set()

    for fr in non_b5_floppy[:8]:
        ck = tuple(fr["vertices"])
        if ck in seen_crystals:
            continue
        seen_crystals.add(ck)
        I1 = fr["vertices"]
        s1 = set(I1)
        rpairs = fr["rattle_pairs"]
        L = len(rpairs)
        if L < 4:
            continue

        # Precompute FFT of F_p = N[u_p] cap N[v_p] for EVERY rattle pair p = 0..L-1!
        Fp_ffts = []
        for (u, v, l1) in rpairs:
            fp = closed_nbrs_set([u], COORDS, OFFS, POW7) & closed_nbrs_set([v], COORDS, OFFS, POW7)
            Fp_ffts.append(np.fft.fftn(fp.astype(np.float64).reshape((7,)*D)))

        # Scan all oriented I_3 candidates: count how many pockets have ZERO hits at each shift t!
        top_hits = []  # (zero_pocket_cnt, ic, t)
        for ic, F_ic in enumerate(i3_ffts):
            zero_cnt = np.zeros(N, dtype=np.int16)
            for Fp_f in Fp_ffts:
                hc = np.rint(np.fft.ifftn(Fp_f * F_ic).real).astype(np.int16).ravel()
                zero_cnt += (hc == 0)
            mx = int(zero_cnt.max())
            if mx >= 5:
                # Grab top 3 shifts with max zero_cnt!
                best_ts = np.where(zero_cnt >= max(5, mx - 1))[0]
                if len(best_ts) > 5:
                    best_ts = best_ts[np.argsort(zero_cnt[best_ts])[::-1][:5]]
                for tm in best_ts:
                    top_hits.append((int(zero_cnt[tm]), ic, int(tm)))

        top_hits.sort(reverse=True)
        print(f"  Floppy W{fr['worker']:02d} (L={L:2d} rattle pairs): found {len(top_hits)} shifts with >=5 zero-hit pockets! "
              f"Max simultaneous zero-hit pockets = {top_hits[0][0] if top_hits else 0}!", flush=True)

        # Evaluate top 40 highest zero-pocket shifts with exact Sign-Flip Subset CP-SAT + V_r SDP!
        for zc, ic, tm in top_hits[:45]:
            tc = COORDS[tm]
            I3_sh = sorted(int(v) for v in (((COORDS[i3_cands[ic]] + tc) % 7) * POW7).sum(axis=1))
            if len(s1 & set(I3_sh)) > 150:
                continue
            # Identify the exact subset of zero-hit rattle pairs at this shift!
            i3_mask = np.zeros(N, dtype=np.bool_)
            i3_mask[I3_sh] = True
            zp = []
            for (u, v, l1) in rpairs:
                fp = closed_nbrs_set([u], COORDS, OFFS, POW7) & closed_nbrs_set([v], COORDS, OFFS, POW7)
                if not np.any(i3_mask & fp):
                    zp.append((u, v, l1))
            if len(zp) < 4:
                continue

            # 1. Evaluate ALL len(zp) zero-same-pocket-hit pockets in Multi-Pocket Split-Port Venn V_r!
            B_all = sorted(s1 - {u for u, _, _ in zp})
            pockets_all = [([u], [v]) for u, v, _ in zp]
            n_g, names, edges, weights, atoms = build_exact_venn_graph(B_all, pockets_all, I3_sh, COORDS, OFFS, POW7, merge_cap=16)
            th_v = lovasz_theta_weighted(n_g, edges, weights)
            r_v = th_v ** 0.2

            # 2. Solve EXACT Sign-Flip Subset CP-SAT for ZERO-HIT pure H_6!
            B_h6, H_h6, V_h6, pk_h6 = solve_optimal_sign_flip_subset(I1, zp, I3_sh)
            if not H_h6:
                continue
            th_h6, w6, hits_h6 = evaluate_h6_baseline(B_h6, [(H_h6, V_h6)], I3_sh, COORDS, OFFS, POW7)
            assert hits_h6 == 0, f"BUG: hits={hits_h6}"
            r_h6 = th_h6 ** 0.2
            s2a_info = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
            s2a_r = float(s2a_info["best_rate"])
            s2a_br = bool(s2a_info["breaks_certified_Theta_C7_record"])

            # Verify strict H_6 separation
            nH_m = closed_nbrs_set(H_h6, COORDS, OFFS, POW7)
            nV_m = closed_nbrs_set(V_h6, COORDS, OFFS, POW7)
            N_s = [z for z in I3_sh if not nH_m[z] and not nV_m[z]]
            A_s = [z for z in I3_sh if nV_m[z] and not nH_m[z]]
            D_s = [z for z in I3_sh if nH_m[z] and not nV_m[z]]

            rec = {
                "floppy_worker": fr["worker"], "L_rattle": L, "zero_pockets_raw": len(zp),
                "h_h6": len(H_h6), "h6_weights": [int(x) for x in w6], "h6_hits": 0,
                "h6_vartheta_w": float(th_h6), "h6_rate": float(r_h6),
                "s2a_rate": float(s2a_r), "s2a_breaks_world_record": s2a_br,
                "s2a_best_d": int(s2a_info.get("best_d", 0)),
                "venn_r": len(zp), "venn_nv": int(n_g),
                "venn_vartheta_w": float(th_v), "venn_rate": float(r_v),
                "atom_names": names, "atom_weights": [int(x) for x in weights],
                "edges": [[int(a), int(b)] for a, b in edges],
            }

            updated = False
            if best_h6 is None or th_h6 > best_h6["h6_vartheta_w"] + 1e-6:
                ok_s, msg_s = verify_h6_strict(B_h6, N_s, A_s, D_s, H_h6, V_h6)
                assert ok_s, msg_s
                best_h6 = dict(rec)
                best_h6["h6_atoms"] = {"B": B_h6, "N": N_s, "A": A_s, "D": D_s, "H": H_h6, "V": V_h6}
                best_h6["I1"] = sorted(B_h6 + H_h6); best_h6["I2"] = sorted(B_h6 + V_h6); best_h6["I3"] = I3_sh
                updated = True
            if best_s2a is None or s2a_r > best_s2a["s2a_rate"] + 1e-8:
                ok_s, msg_s = verify_h6_strict(B_h6, N_s, A_s, D_s, H_h6, V_h6)
                assert ok_s, msg_s
                best_s2a = dict(rec)
                best_s2a["h6_atoms"] = {"B": B_h6, "N": N_s, "A": A_s, "D": D_s, "H": H_h6, "V": V_h6}
                best_s2a["I1"] = sorted(B_h6 + H_h6); best_s2a["I2"] = sorted(B_h6 + V_h6); best_s2a["I3"] = I3_sh
                updated = True
            if best_venn is None or th_v > best_venn["venn_vartheta_w"] + 1e-6:
                best_venn = dict(rec)
                best_venn["venn_atoms"] = {nm: [int(v) for v in vs] for nm, vs in atoms}
                best_venn["I3"] = I3_sh
                updated = True

            if updated:
                flag = ""
                if s2a_br:
                    flag = " 🔥🔥🔥 WORLD RECORD BREAK (s2a > 3.2588400662)!! 🔥🔥🔥"
                elif max(r_h6, r_v) > 3.260:
                    flag = " *** PIERCES 3.260!! ***"
                elif max(r_h6, r_v) > 3.259317:
                    flag = " *** PIERCES baseR5 3.259317!! ***"
                print(f"    >>> HIT [W{fr['worker']:02d} zp={len(zp):2d} -> h={len(H_h6):2d}]: w6={w6} | "
                      f"H6={th_h6:.5f}(r={r_h6:.6f}) | V_{len(zp)}={th_v:.5f}(r={r_v:.6f}) | s2a={s2a_r:.8f}{flag}", flush=True)
                if s2a_br:
                    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_h6_WORLD_RECORD_WITNESS.json", "w") as wf:
                        json.dump(best_s2a, wf)

    print(f"\n=== [d5_superfloppy_rattle_forge] FINAL SUMMARY ({time.time()-t0:.1f}s) ===", flush=True)
    if best_h6:
        print(f"  BEST ZERO-HIT H_6 : w6={best_h6['h6_weights']} | th={best_h6['h6_vartheta_w']:.6f} (r={best_h6['h6_rate']:.6f}) | s2a={best_h6['s2a_rate']:.8f}", flush=True)
    if best_venn:
        print(f"  BEST ZERO-HIT V_r : V_{best_venn['venn_r']} (nv={best_venn['venn_nv']}) | th={best_venn['venn_vartheta_w']:.6f} (r={best_venn['venn_rate']:.6f})", flush=True)
    if best_s2a:
        print(f"  BEST CONCRETE s2a : w6={best_s2a['h6_weights']} | s2a={best_s2a['s2a_rate']:.9f} | breaks_WR={best_s2a['s2a_breaks_world_record']}", flush=True)

    out = {
        "d": 5, "elapsed_sec": round(time.time() - t0, 2),
        "floppy_leaderboard": [{k: v for k, v in r.items() if k != "vertices"} for r in floppy_res],
        "best_floppy_crystals": non_b5_floppy[:6],
        "best_h6": best_h6,
        "best_venn": best_venn,
        "best_s2a": best_s2a,
    }
    with open(out_json, "w") as f:
        json.dump(out, f)

if __name__ == "__main__":
    main()
