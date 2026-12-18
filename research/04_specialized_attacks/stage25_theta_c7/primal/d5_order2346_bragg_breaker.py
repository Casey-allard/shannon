#!/usr/bin/env python3
"""
d5_order2346_bragg_breaker.py
Targeted Strike on Non-baseR5 Small-Order Symmetry Multipliers (Order 2, 3, 4, 6) in C_7^5!

Core Mathematical Principle:
  - Cycle 2 proved baseR5's B u V is the unique Order-5 T_5 fixed point of the det=382 Bragg basin,
    while |Stab|=1 non-baseR5 367-crystals hit a q^h probabilistic wall around h=3..5 (3.2585..3.2587).
  - Under a non-baseR5 Order-m symmetry g (m in {2, 3, 4, 6}) shared by (I_1, I_2, I_3), a SINGLE
    clean swap orbit multiplies into m simultaneous zero-hit pockets at probability cost q^1 instead
    of q^m! Thus k=2 clean orbits give h=6 (m=3), h=8 (m=4), or h=12 (m=6) -- shattering BOTH
    s2a > 3.258840 and vartheta_w^(1/5) > 3.259317!
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

N5 = 7 ** 5
POW7 = np.array([7 ** (4 - c) for c in range(5)], dtype=np.int64)
BITS5 = np.array(list(itertools.product((0, 1), repeat=5)), dtype=np.int8)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)

BASER5_MAX_INVS = {342, 346}
BASER5_SLICES_BH = [[50, 50, 51, 52, 54, 55, 55], [50, 50, 52, 52, 53, 55, 55],
                    [50, 51, 51, 52, 54, 54, 55], [50, 51, 51, 52, 54, 54, 55],
                    [50, 51, 52, 52, 53, 54, 55]]
BASER5_SLICES_BV = [[50, 51, 51, 52, 54, 54, 55]] * 5

ALL_COORDS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)


def make_perm_matrix(perm, signs):
    P = np.zeros((5, 5), dtype=np.int64)
    for i in range(5):
        P[i, perm[i]] = signs[i]
    return P


# Non-baseR5 small-order signed permutations (all verified Order 2, 3, 4, 6; NO Order 5!)
SYMMETRIES = [
    ("G6a", (1, 2, 0, 3, 4), (-1, -1, -1,  1,  1)),  # Ord 6: (-w1,-w2,-w0, w3, w4), 49 fix
    ("G6b", (1, 2, 0, 3, 4), ( 1,  1,  1, -1, -1)),  # Ord 6: ( w1, w2, w0,-w3,-w4), 7 fix
    ("G6c", (1, 2, 0, 4, 3), (-1, -1, -1, -1, -1)),  # Ord 6: (-w1,-w2,-w0,-w4,-w3), 7 fix
    ("G4a", (1, 2, 3, 0, 4), ( 1,  1,  1,  1,  1)),  # Ord 4: ( w1, w2, w3, w0, w4), 49 fix
    ("G4b", (1, 0, 3, 2, 4), (-1,  1, -1,  1,  1)),  # Ord 4: (-w1, w0,-w3, w2, w4), 7 fix, all other sz 4!
    ("G4c", (1, 0, 3, 2, 4), (-1,  1,  1,  1, -1)),  # Ord 4: (-w1, w0, w3, w2,-w4), 7 fix
    ("G4d", (1, 2, 3, 0, 4), ( 1,  1,  1,  1, -1)),  # Ord 4: ( w1, w2, w3, w0,-w4), 7 fix
    ("G3a", (1, 2, 0, 3, 4), ( 1,  1,  1,  1,  1)),  # Ord 3: ( w1, w2, w0, w3, w4), 343 fix
    ("G3b", (1, 2, 0, 3, 4), (-1, -1,  1,  1,  1)),  # Ord 3: (-w1,-w2, w0, w3, w4), 49 fix
    ("G2a", (1, 0, 3, 2, 4), ( 1,  1,  1,  1,  1)),  # Ord 2: double swap, 343 fix
    ("G2b", (0, 1, 2, 3, 4), (-1, -1, -1, -1,  1)),  # Ord 2: 4-coord negate, 7 fix
    ("G2c", (1, 0, 3, 2, 4), (-1, -1, -1, -1,  1)),  # Ord 2: double anti-swap, 343 fix
]


def check_baseR5_and_invariants(vids):
    coords = ALL_COORDS[vids]
    slices = sorted([sorted([int(np.sum(coords[:, c] == r)) for r in range(7)]) for c in range(5)])
    min1d = min(min(row) for row in slices)
    ind = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for row in coords:
        ind[tuple(int(x) for x in row)] = 1.0
    F = np.fft.fftn(ind)
    inv_cnt = np.rint(np.fft.ifftn(F * F).real).astype(np.int64)
    max_inv = int(inv_cnt.max())
    min_inv = int(inv_cnt.min())
    vset = set(int(v) for v in vids)
    neg_ids = (((7 - coords) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
    raw_inv = sum(1 for x in neg_ids if int(x) in vset)
    is_b5 = (len(vids) == 367 and max_inv in BASER5_MAX_INVS and
             (slices == BASER5_SLICES_BH or slices == BASER5_SLICES_BV))
    return is_b5, min1d, raw_inv, min_inv, max_inv


def build_quotient(P):
    """Build exact quotient orbits of C_7^5 / <P> (only non-self-conflicting orbits!)."""
    # Compute group order and action table
    nxt = ((ALL_COORDS.astype(np.int64) @ P.T) % 7)
    nxt_id = (nxt * POW7[None, :]).sum(axis=1)

    visited = np.zeros(N5, dtype=np.bool_)
    orbits = []
    vid_to_orb = np.full(N5, -1, dtype=np.int32)

    for v in range(N5):
        if visited[v]:
            continue
        orb = []
        cur = v
        while not visited[cur]:
            visited[cur] = True
            orb.append(cur)
            cur = int(nxt_id[cur])
        # Check self-conflict inside orbit!
        ok = True
        if len(orb) > 1:
            oc = ALL_COORDS[orb]
            df = np.abs(oc[:, None, :].astype(np.int16) - oc[None, :, :].astype(np.int16))
            cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
            np.fill_diagonal(cl, False)
            if np.any(cl):
                ok = False
        if ok:
            oid = len(orbits)
            orbits.append(np.array(orb, dtype=np.int32))
            for u in orb:
                vid_to_orb[u] = oid

    weights = np.array([len(o) for o in orbits], dtype=np.int32)
    return orbits, weights, vid_to_orb


def find_commuting_bragg_seed(P, orbits, weights, vid_to_orb, rng, n_trials=4000):
    """Find integer matrix K commuting with P with det(K) in [355, 425] and high r_min, peel into valid quotient set!"""
    # Exact basis of integer matrices commuting with P: sum_{j=0}^{m-1} P^j E_{ab} P^{-j}
    mats = [np.eye(5, dtype=np.int64)]
    cur = P.copy()
    while not np.array_equal(cur, np.eye(5, dtype=np.int64)):
        mats.append(cur.copy())
        cur = cur @ P
    order = len(mats)
    # P is orthogonal signed permutation, so P^{-1} = P.T
    basis = []
    seen = set()
    for a in range(5):
        for b in range(5):
            E = np.zeros((5, 5), dtype=np.int64)
            E[a, b] = 1
            S = np.zeros((5, 5), dtype=np.int64)
            for M in mats:
                S += M @ E @ M.T
            if np.any(S != 0):
                g = int(np.gcd.reduce(np.abs(S.ravel())))
                S //= g
                # Canonical sign
                nz = S.ravel()[np.flatnonzero(S.ravel())[0]]
                if nz < 0:
                    S = -S
                key = tuple(int(x) for x in S.ravel())
                if key not in seen:
                    seen.add(key)
                    basis.append(S)

    n_basis = len(basis)
    basis_arr = np.array(basis, dtype=np.int64)  # (n_basis, 5, 5)
    # Identify diagonal basis elements to bias diagonal toward ~2..3
    diag_idx = [i for i in range(n_basis) if np.any(np.diag(basis_arr[i]) != 0)]

    best_seed = []
    best_sz = 0
    best_det = 0
    best_rmin = 0.0

    # Sample sparse commuting matrices K
    for _ in range(n_trials):
        c = np.zeros(n_basis, dtype=np.int64)
        for i in diag_idx:
            c[i] = int(rng.choice([2, 3, 3, 4]))
        n_off = int(rng.integers(2, min(n_basis, 7) + 1))
        offs = rng.choice(n_basis, size=n_off, replace=False)
        for i in offs:
            if i not in diag_idx:
                c[i] = int(rng.choice([-2, -1, -1, 1, 1, 2]))
        K = np.tensordot(c, basis_arr, axes=(0, 0))
        det_f = np.linalg.det(K.astype(np.float64))
        det_i = int(round(abs(det_f)))
        if det_i < 355 or det_i > 430:
            continue
        # Quick continuous lattice check via columns of 7 * K^{-1}
        Kinv = 7.0 * np.linalg.inv(K.astype(np.float64))
        # Generate integer lattice points in fundamental domain via Hermite / simple grid?
        # Even simpler & exact: round(Kinv @ m) for m in integer box? No, enumerate exact quotient points via K!
        # Since K is 5x5 integer with |det K| <= 430, exact cosets are found by mapping a small Z^5 box
        # or Smith/HNF! Fast exact enumeration: map mod-det box? Better: sample 5000 integer vectors?
        # Exact HNF takes <0.5ms via sympy or direct elementary column ops! Wait: even simpler!
        # Any point x = K^{-1} m mod 1 corresponds to m in Z^5 / K Z^5. Just check L_inf norm of Kinv columns!
        col_norms = np.max(np.abs(Kinv), axis=0)
        if np.min(col_norms) < 1.65:
            continue
        # Quick check of pairwise combinations of columns of Kinv (mod 7)
        pts_test = Kinv.T  # (5, 5)
        # Generate small combinations (-1, 0, 1)^5 \ {0}
        # Only 242 vectors — check min L_inf distance to 7*Z^5!
        # Vectorized:
        combos = OFFS5[121:]  # skip half by symmetry + 0
        # wait OFFS5 has 243 rows, index 121 is (0,0,0,0,0), take 122:
        vecs = combos[1:].astype(np.float64) @ Kinv.T
        vecs_mod = np.abs(((vecs + 3.5) % 7.0) - 3.5)
        rmin = float(np.min(np.max(vecs_mod, axis=1)))
        if rmin < 1.72:
            continue
        if rmin > best_rmin:
            best_rmin = rmin
            best_det = det_i
            # Enumerate exact lattice points via random-walk BFS over Z^5 / K Z^5 (exact, finds all det_i points in <1ms!)
            pts = {}
            q = [np.zeros(5, dtype=np.int64)]
            # Hash by exact fractional coordinates scaled by det_i: round(det_i * (K^{-1} m mod 1))
            adjK = np.rint(det_f * np.linalg.inv(K.astype(np.float64))).astype(np.int64)
            if det_f < 0:
                adjK = -adjK
            # Now K^{-1} m mod 1 == ((adjK @ m) % det_i) / det_i !
            seen_r = set()
            key0 = (0, 0, 0, 0, 0)
            seen_r.add(key0)
            res_list = [np.zeros(5, dtype=np.int64)]
            idx_q = 0
            while idx_q < len(res_list) and len(seen_r) < det_i:
                cur_r = res_list[idx_q]
                idx_q += 1
                for col in range(5):
                    nr = (cur_r + adjK[:, col]) % det_i
                    kt = (int(nr[0]), int(nr[1]), int(nr[2]), int(nr[3]), int(nr[4]))
                    if kt not in seen_r:
                        seen_r.add(kt)
                        res_list.append(nr)
            pts_arr = np.array(res_list, dtype=np.float64) * (7.0 / det_i)
            # Round to C_7^5 (preserves P-invariance because P is orthogonal signed perm!)
            disc = np.rint(pts_arr).astype(np.int64) % 7
            vids = np.unique((disc * POW7[None, :]).sum(axis=1))
            # Collect valid orbits present in vids and greedily peel conflicts in quotient!
            oids = sorted({int(vid_to_orb[v]) for v in vids if vid_to_orb[v] >= 0})
            # Peel conflicts keeping highest weight / lowest conflict degree
            blk_v = np.zeros(N5, dtype=np.int16)
            chosen = []
            # Sort by descending orbit weight then random
            for oid in oids:
                ov = orbits[oid]
                if np.all(blk_v[ov] == 0):
                    chosen.append(oid)
                    for u in ov:
                        nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
                        blk_v[nb] += 1
            sz = sum(int(weights[o]) for o in chosen)
            if sz > best_sz:
                best_sz = sz
                best_seed = chosen

    return best_seed, best_sz, best_det, best_rmin, order


def quotient_lns_worker(args):
    name, perm, signs, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    P = make_perm_matrix(perm, signs)
    orbits, weights, vid_to_orb = build_quotient(P)
    n_orbs = len(orbits)

    # Precompute representative coordinate (first vertex) of each orbit
    rep_coords = np.array([ALL_COORDS[o[0]] for o in orbits], dtype=np.int8)

    # 1. Try algebraic commuting Bragg seed first!
    seed_oids, bragg_sz, bragg_det, bragg_rmin, order = find_commuting_bragg_seed(
        P, orbits, weights, vid_to_orb, rng, n_trials=4500
    )

    # Maintain vertex-level blocked count for O(1) exact quotient checks!
    blk = np.zeros(N5, dtype=np.int16)
    in_S_orb = np.zeros(n_orbs, dtype=np.bool_)
    pen_orb = np.zeros(n_orbs, dtype=np.int16)

    def add_orb(oid):
        in_S_orb[oid] = True
        for u in orbits[oid]:
            nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk[nb] += 1

    def rem_orb(oid):
        in_S_orb[oid] = False
        nbs = []
        for u in orbits[oid]:
            nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk[nb] -= 1
            nbs.append(nb)
        return np.concatenate(nbs)

    for oid in seed_oids:
        add_orb(oid)

    # Greedily complete maximal quotient set
    perm_o = rng.permutation(n_orbs)
    for oid in perm_o:
        if not in_S_orb[oid] and np.all(blk[orbits[oid]] == 0):
            add_orb(int(oid))

    cur_oids = list(np.flatnonzero(in_S_orb))
    cur_sz = int(weights[cur_oids].sum())
    best_oids = list(cur_oids)
    best_sz = cur_sz
    print(f"  [{name} ord={order}] n_orbs={n_orbs} | Bragg seed={bragg_sz} (det={bragg_det}, rmin={bragg_rmin:.3f}) -> init={cur_sz}",
          flush=True)

    # 2. Quotient Ball / 2-Slice Exact Hypercube-Clique CP-SAT LNS!
    iters = 0
    opt_cnt = 0
    stag = 0
    while time.time() - t0 < duration_sec:
        iters += 1
        cur_oids = list(np.flatnonzero(in_S_orb))
        cur_sz = int(weights[cur_oids].sum())
        cur_arr = np.array(cur_oids, dtype=np.int32)

        # Pick center orbit & drop k_drop neighboring orbits in quotient
        center_v = int(rng.choice(orbits[int(rng.choice(cur_arr))]))
        c_vec = ALL_COORDS[center_v]

        # Distance from each active orbit to center_v (min over orbit vertices)
        if rng.random() < 0.65:
            # Spatial ball in quotient (using rep_coords vs c_vec, or random axis slab)
            rc = rep_coords[cur_arr]
            df = np.abs(rc.astype(np.int16) - c_vec[None, :].astype(np.int16))
            dist = np.minimum(df, 7 - df)
            if rng.random() < 0.5:
                sc = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2 + rng.random(len(cur_arr)) * 0.6
            else:
                ax = int(rng.integers(0, 5))
                rest = [c for c in range(5) if c != ax]
                sc = dist[:, ax] + dist[:, rest].sum(axis=1) * 4 + rng.random(len(cur_arr)) * 0.6
            k_drop = int(rng.integers(14, min(36, len(cur_arr))))
            drop_oids = [int(cur_arr[i]) for i in np.argpartition(sc, k_drop)[:k_drop]]
        else:
            # Random 2-slice in coordinates (0..4)
            c1, c2 = rng.choice(5, size=2, replace=False)
            v1, v2 = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            drop_oids = [int(o) for o in cur_arr
                         if any((ALL_COORDS[u, c1] == v1 or ALL_COORDS[u, c2] == v2) for u in orbits[o])]
            if len(drop_oids) > 42:
                drop_oids = list(rng.choice(drop_oids, size=42, replace=False))
            if len(drop_oids) < 8:
                drop_oids = list(rng.choice(cur_arr, size=min(20, len(cur_arr)), replace=False))

        dropped_w = int(weights[drop_oids].sum())
        cand_v_chunks = []
        for oid in drop_oids:
            cand_v_chunks.append(rem_orb(oid))
        cand_vs = np.unique(np.concatenate(cand_v_chunks))
        # Candidate free orbits: any orbit touching cand_vs whose ALL vertices now have blk == 0!
        cand_oids_raw = np.unique(vid_to_orb[cand_vs])
        cand_oids_raw = cand_oids_raw[cand_oids_raw >= 0]
        U_oids = [int(o) for o in cand_oids_raw if (not in_S_orb[o]) and np.all(blk[orbits[o]] == 0)]

        if len(U_oids) > 420:
            # Keep dropped orbits + closest to center
            drop_set = set(drop_oids)
            extras = [o for o in U_oids if o not in drop_set]
            ec = rep_coords[extras]
            df = np.abs(ec.astype(np.int16) - c_vec[None, :].astype(np.int16))
            el1 = np.minimum(df, 7 - df).sum(axis=1)
            keep_n = max(10, 420 - len(drop_oids))
            chosen_e = [extras[i] for i in np.argpartition(el1, min(keep_n, len(extras) - 1))[:keep_n]]
            U_oids = list(drop_oids) + chosen_e

        m = len(U_oids)
        if m <= len(drop_oids):
            for oid in drop_oids:
                add_orb(oid)
            continue

        # Exact 2^5-hypercube cliques over ALL vertices of orbits in U_oids!
        all_u_v = []
        all_u_oi = []
        for idx_o, oid in enumerate(U_oids):
            for u in orbits[oid]:
                all_u_v.append(int(u))
                all_u_oi.append(idx_o)
        u_coords = ALL_COORDS[all_u_v]
        u_oi = np.array(all_u_oi, dtype=np.int32)
        c_coords = (u_coords[:, None, :] - BITS5[None, :, :]) % 7
        cube_ids = (c_coords.astype(np.int64) * POW7[None, None, :]).sum(axis=2)
        flat_c = cube_ids.ravel()
        flat_i = np.repeat(u_oi, 32)
        order_idx = np.argsort(flat_c, kind="quicksort")
        sc = flat_c[order_idx]
        si = flat_i[order_idx]
        breaks = np.flatnonzero(sc[1:] != sc[:-1]) + 1
        starts = np.r_[0, breaks]
        ends = np.r_[breaks, len(sc)]
        uniq_clq = set()
        for s_i, e_i in zip(starts, ends):
            if e_i - s_i >= 2:
                # Deduplicate orbit indices in the same hypercube (orbit is self-indep so all distinct)
                cl = tuple(sorted(set(int(x) for x in si[s_i:e_i])))
                if len(cl) >= 2:
                    uniq_clq.add(cl)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        drop_set = set(drop_oids)
        # Allow -1..-2 explorer pulse on deep stagnation!
        do_pulse = (stag >= 28)
        if do_pulse:
            old_vars = [x[i] for i, o in enumerate(U_oids) if o in drop_set]
            if len(old_vars) >= 4:
                model.Add(sum(old_vars) <= int(len(old_vars) * 0.5))

        coeffs = []
        for o in U_oids:
            nov = 0 if o in drop_set else 35
            coeffs.append(int(weights[o]) * 10000 + nov - min(int(pen_orb[o]), 40) * 2 + int(rng.integers(0, 15)))
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 0.65
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 1000000))
        st = solver.Solve(model)

        accepted = False
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen = [U_oids[i] for i in range(m) if solver.Value(x[i]) == 1]
            new_w = int(weights[chosen].sum())
            min_w = (dropped_w - order) if do_pulse else dropped_w
            if new_w >= min_w:
                for oid in chosen:
                    add_orb(oid)
                accepted = True
                if do_pulse or new_w > dropped_w:
                    stag = 0
                else:
                    stag += 1
        if not accepted:
            for oid in drop_oids:
                add_orb(oid)
            stag += 1

        pen_orb[in_S_orb] += 1
        if pen_orb.max() > 45:
            pen_orb >>= 1

        new_tot = int(weights[in_S_orb].sum())
        if new_tot > best_sz:
            best_sz = new_tot
            best_oids = list(np.flatnonzero(in_S_orb))
            el = time.time() - t0
            print(f"  [{el:5.1f}s] {name} (ord={order}) NEW BEST |S|={best_sz} (it={iters}, |U_o|={m}, OPT={opt_cnt})",
                  flush=True)

    best_vids = sorted(int(u) for o in best_oids for u in orbits[o])
    is_b5, min1d, raw_inv, min_inv, max_inv = check_baseR5_and_invariants(best_vids)
    return {
        "name": name, "perm": perm, "signs": signs, "order": order,
        "size": best_sz, "is_baseR5": is_b5, "min1d": min1d,
        "raw_inv": raw_inv, "min_inv": min_inv, "max_inv": max_inv,
        "iters": iters, "opt_cnt": opt_cnt,
        "vids": best_vids, "oids": [int(o) for o in best_oids],
    }


def lovasz_theta_sdp(n, edges, weights):
    X = cp.Variable((n, n), symmetric=True)
    sqw = np.sqrt(np.asarray(weights, dtype=np.float64))
    W = np.outer(sqw, sqw)
    cons = [X >> 0, cp.trace(X) == 1]
    for (u, v) in edges:
        cons.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value)


def harvest_symmetric_h6(res):
    """Given a g-invariant M >= 364 non-baseR5 crystal, harvest g-multiplied H_6 triples!"""
    name = res["name"]
    P = make_perm_matrix(res["perm"], res["signs"])
    orbits, weights, vid_to_orb = build_quotient(P)
    oids = set(res["oids"])
    vids = res["vids"]
    M = len(vids)
    order = res["order"]

    # Find ALL 1-for-1 mobile g-orbits (O_u in I -> O_v not in I, |O_u| == |O_v| == order or any equal weight!)
    blk = np.zeros(N5, dtype=np.int16)
    for u in vids:
        nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        blk[nb] += 1

    mobile_pairs = []  # (o_u, o_v, w, F_mask_vids)
    for o_u in sorted(oids):
        w_u = int(weights[o_u])
        if w_u < 2:
            continue
        # Temporarily remove o_u
        nbs = []
        for u in orbits[o_u]:
            nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            blk[nb] -= 1
            nbs.append(nb)
        cand_vs = np.unique(np.concatenate(nbs))
        cand_o = np.unique(vid_to_orb[cand_vs])
        cand_o = cand_o[cand_o >= 0]
        for o_v in cand_o:
            o_v = int(o_v)
            if o_v == o_u or o_v in oids or int(weights[o_v]) != w_u:
                continue
            if np.all(blk[orbits[o_v]] == 0):
                # Compute exact forbidden box F_i = N[O_u] cap N[O_v]
                nb_u = set(int(x) for x in cand_vs)
                nb_v = set()
                for v in orbits[o_v]:
                    nb2 = (((ALL_COORDS[v][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
                    nb_v.update(int(x) for x in nb2)
                F_box = sorted(nb_u & nb_v)
                mobile_pairs.append((o_u, o_v, w_u, F_box))
        # Restore o_u
        for nb in nbs:
            blk[nb] += 1

    print(f"  [harvest {name}] M={M} (ord={order}, max_inv={res['max_inv']}, baseR5={res['is_baseR5']}) | "
          f"mobile g-orbit pairs = {len(mobile_pairs)}", flush=True)
    if not mobile_pairs:
        return None

    # Find ALL B_5 elements S that normalize <P> (S P S^{-1} in <P>)!
    P_pows = [np.eye(5, dtype=np.int64)]
    cur = P.copy()
    while not np.array_equal(cur, np.eye(5, dtype=np.int64)):
        P_pows.append(cur.copy())
        cur = cur @ P
    pow_keys = {tuple(int(x) for x in M_.ravel()) for M_ in P_pows}

    # Also find all translations t in Z_7^5 fixed by P (P t == t mod 7)
    fix_t = [row for row in ALL_COORDS if np.array_equal((row.astype(np.int64) @ P.T) % 7, row)]
    print(f"    -> |Fix_t(P)| = {len(fix_t)}", flush=True)

    # Enumerate normalizing S in B_5 (check all 3840 elements in <0.1s!)
    norm_S = []
    for perm in itertools.permutations(range(5)):
        for signs in itertools.product((-1, 1), repeat=5):
            S = make_perm_matrix(perm, signs)
            conj = S @ P @ S.T
            if tuple(int(x) for x in conj.ravel()) in pow_keys:
                norm_S.append(S)
    print(f"    -> |N_{{B_5}}(<P>)| = {len(norm_S)}, checking {len(norm_S) * len(fix_t)} exact g-invariant I_3 candidates!",
          flush=True)

    # Precompute I_1 coordinates
    I1_coords = ALL_COORDS[vids]
    h6_edges = [(0, 1), (0, 2), (0, 3), (2, 5), (4, 5), (4, 3)]

    best_h6 = None
    best_th = 0.0
    # Deduplicate I_3 sets
    seen_i3 = set()
    # Pre-index mobile_pairs by F_box as numpy arrays
    mp_f = [np.array(p[3], dtype=np.int32) for p in mobile_pairs]
    # Also precompute orbit conflict matrix between mobile_pairs (can two pairs (o_u1,o_v1), (o_u2,o_v2) be swapped simultaneously?)
    n_mp = len(mobile_pairs)
    compat = np.ones((n_mp, n_mp), dtype=np.bool_)
    for i in range(n_mp):
        u1, v1, _, _ = mobile_pairs[i]
        c_v1 = ALL_COORDS[orbits[v1]]
        for j in range(i + 1, n_mp):
            u2, v2, _, _ = mobile_pairs[j]
            if u1 == u2 or v1 == v2 or u1 == v2 or u2 == v1:
                compat[i, j] = compat[j, i] = False
                continue
            c_v2 = ALL_COORDS[orbits[v2]]
            df = np.abs(c_v1[:, None, :].astype(np.int16) - c_v2[None, :, :].astype(np.int16))
            if np.any(np.all(np.minimum(df, 7 - df) <= 1, axis=2)):
                compat[i, j] = compat[j, i] = False

    # Cap fix_t * norm_S check if huge (keep all unique I_3 up to 15,000)
    rng_h = np.random.default_rng(777)
    cand_pairs = [(si, ti) for si in range(len(norm_S)) for ti in range(len(fix_t))]
    if len(cand_pairs) > 12000:
        rng_h.shuffle(cand_pairs)
        cand_pairs = cand_pairs[:12000]

    for si, ti in cand_pairs:
        S = norm_S[si]
        t = fix_t[ti]
        c3 = ((I1_coords.astype(np.int64) @ S.T) + t[None, :]) % 7
        i3_ids = (c3 * POW7[None, :]).sum(axis=1)
        i3_mask = np.zeros(N5, dtype=np.bool_)
        i3_mask[i3_ids] = True

        # Check which mobile g-orbits have ZERO hits in F_box!
        zh_idx = [i for i in range(n_mp) if not np.any(i3_mask[mp_f[i]])]
        if not zh_idx:
            continue
        # Greedily select maximum-weight compatible subset of zero-hit mobile g-orbits!
        zh_idx.sort(key=lambda i: -mobile_pairs[i][2])
        chosen = []
        for idx in zh_idx:
            if all(compat[idx, c] for c in chosen):
                chosen.append(idx)
        # Verify full H_6!
        H_vids = sorted(int(u) for idx in chosen for u in orbits[mobile_pairs[idx][0]])
        V_vids = sorted(int(v) for idx in chosen for v in orbits[mobile_pairs[idx][1]])
        h = len(H_vids)
        if h == 0:
            continue
        # Check cross-pocket hits in N[H] cap N[V] (for pure H_6!)
        nb_H = np.zeros(N5, dtype=np.bool_)
        for u in H_vids:
            nb = (((ALL_COORDS[u][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            nb_H[nb] = True
        nb_V = np.zeros(N5, dtype=np.bool_)
        for v in V_vids:
            nb = (((ALL_COORDS[v][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            nb_V[nb] = True
        hits = int(np.count_nonzero(i3_mask & nb_H & nb_V))
        if hits > 0:
            continue  # require strict zero-hit H_6!
        # Compute exact H_6 weights [B, N, A, D, H, V]
        B_w = M - h
        N_w = int(np.count_nonzero(i3_mask & (~nb_H) & (~nb_V)))
        A_w = int(np.count_nonzero(i3_mask & nb_H & (~nb_V)))
        D_w = int(np.count_nonzero(i3_mask & (~nb_H) & nb_V))
        w6 = [B_w, N_w, A_w, D_w, h, h]
        # Fast lower bound screen before CLARABEL
        if B_w + h + 0.25 * h < best_th - 0.1:
            continue
        th = lovasz_theta_sdp(6, h6_edges, w6)
        if th > best_th + 1e-6:
            best_th = th
            rate = th ** 0.2
            s2a = project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
            B_vids = sorted(set(vids) - set(H_vids))
            N_vids = [int(x) for x in i3_ids if (not nb_H[x]) and (not nb_V[x])]
            A_vids = [int(x) for x in i3_ids if nb_H[x] and (not nb_V[x])]
            D_vids = [int(x) for x in i3_ids if (not nb_H[x]) and nb_V[x]]
            best_h6 = {
                "sym": name, "order": order, "M": M, "h": h, "weights": w6,
                "vartheta_w": th, "rate": rate, "s2a_rate": s2a["best_rate"],
                "breaks_record": s2a["breaks_certified_Theta_C7_record"],
                "is_baseR5": res["is_baseR5"],
                "atoms": {
                    "B": ALL_COORDS[B_vids].tolist(), "N": ALL_COORDS[N_vids].tolist(),
                    "A": ALL_COORDS[A_vids].tolist(), "D": ALL_COORDS[D_vids].tolist(),
                    "H": ALL_COORDS[H_vids].tolist(), "V": ALL_COORDS[V_vids].tolist(),
                },
            }
            print(f"    *** [{name}] ZERO-HIT H_6: w={w6} | vartheta_w={th:.6f} (r={rate:.6f}) | s2a={s2a['best_rate']:.8f} ***",
                  flush=True)

    return best_h6


def main():
    duration = float(sys.argv[1]) if len(sys.argv) > 1 else 100.0
    out_json = sys.argv[2] if len(sys.argv) > 2 else "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_order2346_champions.json"
    t0 = time.time()
    print(f"[d5_order2346_bragg_breaker] Launching {len(SYMMETRIES)} non-baseR5 Order-2/3/4/6 symmetries x {duration:.0f}s (12T)",
          flush=True)

    jobs = [(nm, pm, sg, duration, 20265500 + idx * 7919) for idx, (nm, pm, sg) in enumerate(SYMMETRIES)]
    with mp.Pool(processes=min(12, len(jobs))) as pool:
        results = pool.map(quotient_lns_worker, jobs)

    results.sort(key=lambda r: (-r["size"], r["max_inv"]))
    print(f"\n=== QUOTIENT LNS RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in results:
        print(f"  {r['name']:4s} (ord={r['order']}) | |S|={r['size']:3d} | baseR5={str(r['is_baseR5']):5s} | "
              f"min1d={r['min1d']:2d} | raw_inv={r['raw_inv']:3d} | max_inv={r['max_inv']:3d} | it={r['iters']} OPT={r['opt_cnt']}",
              flush=True)

    print("\n=== SYMMETRY-MULTIPLIED ZERO-HIT H_6 HARVEST ===", flush=True)
    h6_list = []
    for r in results:
        if r["size"] >= 364 and not r["is_baseR5"]:
            h6 = harvest_symmetric_h6(r)
            if h6 is not None:
                h6_list.append(h6)

    h6_list.sort(key=lambda h: -h["vartheta_w"])
    summary = {
        "elapsed_sec": time.time() - t0,
        "crystals": [{k: v for k, v in r.items() if k not in ("vids", "oids")} for r in results],
        "top_crystals_full": [
            {
                "name": r["name"], "order": r["order"], "size": r["size"],
                "is_baseR5": r["is_baseR5"], "min1d": r["min1d"],
                "raw_inv": r["raw_inv"], "max_inv": r["max_inv"],
                "vertices": ALL_COORDS[r["vids"]].tolist(),
            }
            for r in results if r["size"] >= 365 and not r["is_baseR5"]
        ],
        "h6_champions": h6_list,
    }
    with open(out_json, "w") as f:
        json.dump(summary, f)
    print(f"\n[d5_order2346_bragg_breaker] DONE in {time.time()-t0:.1f}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
