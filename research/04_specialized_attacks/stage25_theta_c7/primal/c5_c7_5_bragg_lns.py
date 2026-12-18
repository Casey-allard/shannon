#!/usr/bin/env python3
"""
c5_c7_5_bragg_lns.py
Mechanism L1 (Stage 25 Cycle 3 — Priority #1 Primal Strike):
  Irreducible 6D Mixed-Torus (R/5Z) x (R/7Z)^5 Reciprocal-Bragg Nucleation
  + O(1)-Incremental Anisotropic C_5-Column-Ball 2^6-Box Clique CP-SAT LNS on C_5 ⊠ C_7^5 (84,035v)!

Asymptotic Target (via pure-kernel Stage22C2.lean c5_quadratic_lift):
  - |U| >= 821 -> alpha(C_7^10) >= 134,809 > 134,753 (+56 over 10D record; H_6 lift breaks 3.258840!)
  - |U| >= 822 -> alpha(C_7^10) >= 135,137 -> Theta(C_7) >= 3.25894797 > 3.258840066218353 (WORLD RECORD!)
Pre-Flight Go/Kill Gate:
  - Phase A (Bragg Nucleation + Γ_5/shifted Bragg seeds) + Phase B (3 min C_5-Column-Ball CP-SAT LNS):
  - Must clear > 759 (Stage 22 ceiling); >= 790+ triggers ALL-IN escalation to 822+!
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

MODS = np.array([5, 7, 7, 7, 7, 7], dtype=np.int64)
HALF = MODS.astype(np.float64) * 0.5
STRIDES = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
N_TOT = 5 * (7 ** 5)  # 84,035 vertices!
BITS6 = np.array(list(itertools.product((0, 1), repeat=6)), dtype=np.int8)
OFFS6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int8)
OFFS6_NONZERO = OFFS6[np.any(OFFS6 != 0, axis=1)]
# Half of nonzero (-1,0,1)^6 vectors (first nonzero > 0) for fast r_min screening!
FIRST_NZ = np.argmax(OFFS6_NONZERO != 0, axis=1)
HALF_OFFS = OFFS6_NONZERO[OFFS6_NONZERO[np.arange(len(OFFS6_NONZERO)), FIRST_NZ] > 0].astype(np.float64)


def verify_c5_c7_5(coords):
    arr = np.asarray(coords, dtype=np.int8)
    assert arr.ndim == 2 and arr.shape[1] == 6
    assert np.all((arr[:, 0] >= 0) & (arr[:, 0] < 5))
    assert np.all((arr[:, 1:] >= 0) & (arr[:, 1:] < 7))
    ids = (arr.astype(np.int64) * STRIDES[None, :]).sum(axis=1)
    if len(np.unique(ids)) != len(arr):
        return False
    m = len(arr)
    for i in range(0, m, 256):
        ch = arr[i:i + 256]
        df = np.abs(ch[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
        dist = np.minimum(df, MODS[None, None, :] - df)
        cl = np.all(dist <= 1, axis=2)
        for r in range(len(ch)):
            cl[r, i + r] = False
        if np.any(cl):
            return False
    return True


def make_K5_skew():
    c = [3, 1, -1, -1, 0]
    K5 = np.zeros((5, 5), dtype=np.int64)
    for r in range(5):
        for j in range(5):
            k = (j - r) % 5
            K5[r, j] = (-1 if j < r else 1) * c[k]
    return K5


def enumerate_lattice_and_peel(K, rng):
    """Given 6x6 integer matrix K with det in [815, 960], enumerate exact lattice points
    Lambda_K = diag(5,7,7,7,7,7) K^{-1} Z^6 mod (5,7,7,7,7,7), check exact r_min, and
    peel across 6 phase shifts (floor & round) to get max zero-conflict independent set!"""
    det_f = np.linalg.det(K.astype(np.float64))
    det_i = int(round(abs(det_f)))
    if det_i < 810 or det_i > 965:
        return None
    try:
        Kinv_raw = np.linalg.inv(K.astype(np.float64))
    except np.linalg.LinAlgError:
        return None
    Kinv = MODS[:, None].astype(np.float64) * Kinv_raw  # columns are basis vectors in R^6/(5,7,7,7,7,7)
    # Fast column norm check
    col_linf = np.max(np.abs(((Kinv + HALF[:, None]) % MODS[:, None]) - HALF[:, None]), axis=0)
    if np.min(col_linf) < 1.65:
        return None
    # Check 364 half-combos in (-1, 0, 1)^6 \ {0}
    vecs = HALF_OFFS @ Kinv.T
    vecs_mod = np.abs(((vecs + HALF[None, :]) % MODS[None, :]) - HALF[None, :])
    r_approx = float(np.min(np.max(vecs_mod, axis=1)))
    if r_approx < 1.72:
        return None

    # Exact BFS enumeration of Z^6 / K Z^6 via adjugate integer matrix!
    adjK = np.rint(det_f * Kinv_raw).astype(np.int64)
    if det_f < 0:
        adjK = -adjK
    seen = {(0, 0, 0, 0, 0, 0)}
    res = [np.zeros(6, dtype=np.int64)]
    idx = 0
    while idx < len(res) and len(seen) < det_i:
        cur = res[idx]
        idx += 1
        for col in range(6):
            nr = (cur + adjK[:, col]) % det_i
            kt = (int(nr[0]), int(nr[1]), int(nr[2]), int(nr[3]), int(nr[4]), int(nr[5]))
            if kt not in seen:
                seen.add(kt)
                res.append(nr)
    if len(res) != det_i:
        return None
    pts = np.array(res, dtype=np.float64) * (MODS[None, :].astype(np.float64) / det_i)

    # Exact minimum L_inf distance from origin to all nonzero lattice points (exact because lattice!)
    nz = pts[1:]
    td = np.minimum(nz, MODS[None, :] - nz)
    r_exact = float(np.min(np.max(td, axis=1)))
    if r_exact < 1.74:
        return None

    # Peel across 5 phase shifts (0, half, random) + low-degree greedy peeling!
    best_coords = None
    best_sz = 0
    shifts = [np.zeros(6), np.full(6, 0.5)] + [rng.random(6) for _ in range(4)]
    for sh in shifts:
        disc = np.floor(pts + sh[None, :]).astype(np.int64) % MODS[None, :]
        ids = np.unique((disc * STRIDES[None, :]).sum(axis=1))
        # Decode back to unique coords
        uc = np.zeros((len(ids), 6), dtype=np.int8)
        tmp = ids.copy()
        for c in range(6):
            uc[:, c] = tmp // STRIDES[c]
            tmp %= STRIDES[c]
        # Compute conflict degrees among uc
        m = len(uc)
        df = np.abs(uc[:, None, :].astype(np.int16) - uc[None, :, :].astype(np.int16))
        dist = np.minimum(df, MODS[None, None, :] - df)
        adj = np.all(dist <= 1, axis=2)
        np.fill_diagonal(adj, False)
        deg = adj.sum(axis=1).astype(np.int32)
        alive = np.ones(m, dtype=np.bool_)
        # Peel highest-degree vertices first until conflict-free!
        while True:
            rem_deg = np.where(alive, deg, -1)
            mx = int(rem_deg.max())
            if mx <= 0:
                break
            # Pick random max-degree vertex
            cands = np.flatnonzero(rem_deg == mx)
            drop = int(rng.choice(cands))
            alive[drop] = False
            nbs = np.flatnonzero(adj[drop] & alive)
            deg[nbs] -= 1
        sz = int(alive.sum())
        if sz > best_sz:
            best_sz = sz
            best_coords = uc[alive]
    return r_exact, det_i, best_sz, best_coords, K.tolist()


def bragg_scan_worker(args):
    wid, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    K5 = make_K5_skew()

    best_r = 0.0
    best_sz = 0
    top_seeds = []  # list of (peeled_sz, r_exact, det, coords, K)
    trials = 0
    hits = 0

    while time.time() - t0 < duration_sec:
        trials += 1
        fam = wid % 4
        K = np.zeros((6, 6), dtype=np.int64)
        if fam == 0:
            # Family 0: Coupled to exact det=382 K5 block!
            K[1:, 1:] = K5.copy()
            # Optionally tweak 0..3 entries of K5
            if rng.random() < 0.65:
                for _ in range(int(rng.integers(1, 5))):
                    r, j = int(rng.integers(1, 6)), int(rng.integers(1, 6))
                    K[r, j] += int(rng.choice([-1, 1]))
            K[0, 0] = int(rng.choice([2, 3]))
            # Sparse off-diagonal couplings between C_5 (row/col 0) and C_7^5 (1..5)
            K[0, 1:] = rng.choice([-2, -1, -1, 0, 0, 0, 1, 1, 2], size=5)
            K[1:, 0] = rng.choice([-2, -1, -1, 0, 0, 0, 1, 1, 2], size=5)
        elif fam == 1:
            # Family 1: Purely symmetric / skew-circulant K5 coupled to C_5 with structured vectors!
            c5 = [int(rng.choice([2, 3, 3, 4]))] + list(rng.choice([-2, -1, -1, 0, 0, 1, 1, 2], size=4))
            for r in range(5):
                for j in range(5):
                    k = (j - r) % 5
                    K[r + 1, j + 1] = (-1 if j < r else 1) * c5[k]
            K[0, 0] = int(rng.choice([2, 3]))
            if rng.random() < 0.5:
                # Skew-symmetric / sign-alternating coupling
                b = int(rng.choice([-2, -1, 1, 2]))
                c = int(rng.choice([-2, -1, 1, 2]))
                sgn_pat = rng.choice([-1, 0, 1], size=5)
                K[0, 1:] = b * sgn_pat
                K[1:, 0] = c * rng.choice([-1, 0, 1], size=5)
            else:
                K[0, 1:] = rng.choice([-1, 0, 0, 1], size=5)
                K[1:, 0] = rng.choice([-1, 0, 0, 1], size=5)
        elif fam == 2:
            # Family 2: Full 6x6 skew-circulant / circulant scaled on row 0!
            c6 = [int(rng.choice([2, 3, 3]))] + list(rng.choice([-2, -1, -1, 0, 0, 1, 1, 2], size=5))
            skew = (rng.random() < 0.7)
            for r in range(6):
                for j in range(6):
                    k = (j - r) % 6
                    K[r, j] = ((-1 if (skew and j < r) else 1)) * c6[k]
            K[0, 0] = int(rng.choice([2, 3]))
            for _ in range(int(rng.integers(0, 4))):
                r, j = int(rng.integers(0, 6)), int(rng.integers(0, 6))
                K[r, j] += int(rng.choice([-1, 1]))
        else:
            # Family 3: General sparse irreducible 6x6 matrix with diag (2..3, 3..3)
            K[0, 0] = int(rng.choice([2, 3]))
            for i in range(1, 6):
                K[i, i] = int(rng.choice([3, 3, 3, 4]))
            n_nz = int(rng.integers(8, 17))
            for _ in range(n_nz):
                r, j = int(rng.integers(0, 6)), int(rng.integers(0, 6))
                if r != j:
                    K[r, j] = int(rng.choice([-2, -1, -1, -1, 1, 1, 1, 2]))

        det_f = np.linalg.det(K.astype(np.float64))
        det_i = int(round(abs(det_f)))
        if det_i < 815 or det_i > 955:
            continue
        out = enumerate_lattice_and_peel(K, rng)
        if out is None:
            continue
        r_ex, det_i, sz, coords, K_list = out
        hits += 1
        if r_ex > best_r + 1e-4 or sz > best_sz:
            if r_ex > best_r:
                best_r = r_ex
            if sz > best_sz:
                best_sz = sz
            print(f"  [Scan W{wid:02d} fam={fam} {time.time()-t0:4.1f}s] det={det_i:3d} | r_min={r_ex:.5f} | peeled={sz:3d} (tr={trials}, hits={hits})",
                  flush=True)
            top_seeds.append((sz, r_ex, det_i, coords.tolist(), K_list))
            top_seeds.sort(key=lambda t: (-t[0], -t[1]))
            top_seeds = top_seeds[:6]

    return wid, trials, hits, top_seeds


def build_cliques_fast(u_coords):
    m = len(u_coords)
    c_coords = (u_coords[:, None, :] - BITS6[None, :, :]) % MODS[None, None, :]
    cube_ids = (c_coords.astype(np.int64) * STRIDES[None, None, :]).sum(axis=2)
    flat_c = cube_ids.ravel()
    flat_i = np.repeat(np.arange(m, dtype=np.int32), 64)
    order = np.argsort(flat_c, kind="quicksort")
    sc = flat_c[order]
    si = flat_i[order]
    breaks = np.flatnonzero(sc[1:] != sc[:-1]) + 1
    starts = np.r_[0, breaks]
    ends = np.r_[breaks, len(sc)]
    multi = np.flatnonzero((ends - starts) >= 2)
    uniq = set()
    for idx in multi:
        uniq.add(tuple(int(x) for x in si[int(starts[idx]):int(ends[idx])]))
    return uniq


def lns_worker(args):
    wid, init_coords, explorer, duration_sec, seed, wave_idx = args
    rng = np.random.default_rng(seed)
    t0 = time.time()

    blk = np.zeros(N_TOT, dtype=np.int16)
    in_S = np.zeros(N_TOT, dtype=np.bool_)
    pen = np.zeros(N_TOT, dtype=np.int16)
    slice_cnt = [np.zeros(int(MODS[c]), dtype=np.int32) for c in range(6)]

    def ids_of(coords):
        return (coords.astype(np.int64) * STRIDES[None, :]).sum(axis=1)

    def nb_of(c_vec):
        return (((c_vec[None, :] + OFFS6) % MODS[None, :]).astype(np.int64) * STRIDES[None, :]).sum(axis=1)

    def add_one(c_vec):
        vid = int((c_vec.astype(np.int64) * STRIDES).sum())
        in_S[vid] = True
        blk[nb_of(c_vec)] += 1
        for c in range(6):
            slice_cnt[c][int(c_vec[c])] += 1

    def rem_one_fast(c_vec):
        vid = int((c_vec.astype(np.int64) * STRIDES).sum())
        in_S[vid] = False
        nb = nb_of(c_vec)
        blk[nb] -= 1
        for c in range(6):
            slice_cnt[c][int(c_vec[c])] -= 1
        return nb[blk[nb] == 0]

    def to_coords_batch(vids):
        out = np.zeros((len(vids), 6), dtype=np.int8)
        x = vids.copy()
        for c in range(6):
            out[:, c] = x // STRIDES[c]
            x %= STRIDES[c]
        return out

    S_list = []
    for row in np.array(init_coords, dtype=np.int8):
        vid = int((row.astype(np.int64) * STRIDES).sum())
        if blk[vid] == 0:
            add_one(row)
            S_list.append(row.copy())
    # Greedily add any free vertices in C_5 x C_7^5!
    free0 = np.flatnonzero(blk == 0)
    if len(free0) > 0:
        rng.shuffle(free0)
        for v in free0:
            if blk[v] == 0:
                cv = to_coords_batch(np.array([v], dtype=np.int64))[0]
                add_one(cv)
                S_list.append(cv)

    S_arr = np.array(S_list, dtype=np.int8)
    best_arr = S_arr.copy()
    best_sz = len(S_arr)
    shear_w = 45 if (wid % 3 == 0) else (75 if (wid % 3 == 1) else 25)

    iters = 0
    opt_cnt = 0
    moved_cnt = 0
    stag = 0
    sum_u = 0
    sum_k = 0
    pulse_cd = 0

    while time.time() - t0 < duration_sec:
        iters += 1
        M = len(S_arr)
        center = S_arr[int(rng.integers(0, M))] if rng.random() < 0.85 else np.array(
            [int(rng.integers(0, int(MODS[c]))) for c in range(6)], dtype=np.int8
        )
        diff = np.abs(S_arr.astype(np.int16) - center[None, :].astype(np.int16))
        dist = np.minimum(diff, MODS[None, :] - diff)

        rs = rng.random()
        if rs < 0.48:
            # C_5-Column-Ball: spans ALL 5 slices of C_5 (coord 0) simultaneously!
            score = dist[:, 0] * 0.4 + dist[:, 1:].sum(axis=1) * 6 + dist[:, 1:].max(axis=1) * 4
        elif rs < 0.72:
            # Random 1D column along one of the C_7 coords or 2D (0, b) slab
            if rng.random() < 0.5:
                b = int(rng.integers(1, 6))
                rest = [c for c in range(1, 6) if c != b]
                score = dist[:, 0] * 0.5 + dist[:, b] * 1.0 + dist[:, rest].sum(axis=1) * 6 + dist[:, rest].max(axis=1) * 4
            else:
                ax = int(rng.integers(1, 6))
                rest = [c for c in range(6) if c != ax]
                score = dist[:, ax] * 0.6 + dist[:, rest].sum(axis=1) * 6 + dist[:, rest].max(axis=1) * 4
        else:
            # Isotropic 6D spherical ball
            score = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2

        score_j = score.astype(np.float64) + rng.random(M) * 0.4
        max_drop = 105
        pool_k = min(max_drop + 10, M - 1)
        cand_order = np.argpartition(score_j, pool_k)[:pool_k]
        cand_order = cand_order[np.argsort(score_j[cand_order])]

        do_pulse = explorer and (stag >= 18) and (pulse_cd <= 0) and (len(S_arr) >= best_sz - 1)
        target_U = int(rng.integers(240, 380)) if do_pulse else int(rng.integers(340, 640))

        dropped_idx = []
        freed_chunks = []
        cur_u = 0
        for pos in range(min(max_drop, len(cand_order))):
            idx = int(cand_order[pos])
            dropped_idx.append(idx)
            z = rem_one_fast(S_arr[idx])
            if len(z) > 0:
                freed_chunks.append(z)
                cur_u += len(z)
            if len(dropped_idx) >= 8 and cur_u >= target_U:
                break

        k_drop = len(dropped_idx)
        drop_mask = np.zeros(M, dtype=np.bool_)
        drop_mask[dropped_idx] = True
        dropped_coords = S_arr[dropped_idx]
        kept_coords = S_arr[~drop_mask]
        U = np.concatenate(freed_chunks) if freed_chunks else np.zeros(0, dtype=np.int64)

        if len(U) > 780:
            drop_ids = ids_of(dropped_coords)
            drop_set_tmp = set(int(z) for z in drop_ids)
            extras = np.array([int(u) for u in U if int(u) not in drop_set_tmp], dtype=np.int64)
            keep_n = max(10, 780 - len(drop_ids))
            if len(extras) > keep_n:
                extras = rng.choice(extras, size=keep_n, replace=False)
            U = np.concatenate([drop_ids, extras])

        m = len(U)
        sum_u += m
        sum_k += k_drop
        if m <= k_drop:
            for row in dropped_coords:
                add_one(row)
            continue

        u_coords = to_coords_batch(U)
        uniq_clq = build_cliques_fast(u_coords)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(m)]
        for clq in uniq_clq:
            if len(clq) == 2:
                model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
            else:
                model.AddAtMostOne([x[i] for i in clq])

        drop_id_set = set(int(z) for z in ids_of(dropped_coords))
        if do_pulse:
            old_vars = [x[i] for i, u in enumerate(U) if int(u) in drop_id_set]
            if len(old_vars) >= 6:
                model.Add(sum(old_vars) <= int(len(old_vars) * 0.5))
            coeffs = [100000 + (0 if int(u) in drop_id_set else 120) + int(rng.integers(0, 30)) for u in U]
        else:
            if rng.random() < 0.25:
                for i, u in enumerate(U):
                    model.AddHint(x[i], 1 if int(u) in drop_id_set else 0)
            coeffs = [100000 + (0 if int(u) in drop_id_set else shear_w) - min(int(pen[int(u)]), 40) * 3 + int(rng.integers(0, 22))
                      for u in U]
        model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 1.15
        solver.parameters.num_search_workers = 1
        solver.parameters.random_seed = int(rng.integers(1, 2000000))
        st = solver.Solve(model)

        accepted = False
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            if st == cp_model.OPTIMAL:
                opt_cnt += 1
            chosen_idx = [i for i in range(m) if solver.Value(x[i]) == 1]
            min_accept = (k_drop - 1) if do_pulse else k_drop
            if len(chosen_idx) >= min_accept:
                chosen_coords = u_coords[chosen_idx]
                chosen_ids = set(int(U[i]) for i in chosen_idx)
                n_diff = len(chosen_ids - drop_id_set)
                for row in chosen_coords:
                    add_one(row)
                S_arr = np.vstack([kept_coords, chosen_coords])
                accepted = True
                if n_diff > 0:
                    moved_cnt += 1
                stag = 0 if (do_pulse or len(chosen_idx) > k_drop) else (stag + 1)
                if do_pulse:
                    pulse_cd = 10
        if not accepted:
            for row in dropped_coords:
                add_one(row)
            stag += 1
        if pulse_cd > 0:
            pulse_cd -= 1

        pen[ids_of(S_arr)] += 1
        if pen.max() > 45:
            pen >>= 1

        if len(S_arr) > best_sz:
            best_sz = len(S_arr)
            best_arr = S_arr.copy()
            el = time.time() - t0
            c5_min = int(slice_cnt[0].min())
            d10_lb = (best_sz * best_sz + 4) // 5
            print(f"  [W{wave_idx} {el:5.1f}s] w{wid:02d} ({'exp' if explorer else 'grd'}) NEW BEST |U|={best_sz} "
                  f"(d10>={d10_lb}, rate={d10_lb**0.1:.6f}, c5_min={c5_min}, it={iters}, |U_cav|={m}, OPT={opt_cnt})",
                  flush=True)
        if stag >= 30:
            stag = 0
            pen[:] //= 3

    assert verify_c5_c7_5(best_arr), f"W{wid} verify failed!"
    c5_slices = [int(np.sum(best_arr[:, 0] == r)) for r in range(5)]
    c7_min = min(int(np.sum(best_arr[:, c] == r)) for c in range(1, 6) for r in range(7))
    return {
        "wid": wid, "explorer": explorer, "size": best_sz,
        "d10_lb": (best_sz * best_sz + 4) // 5, "rate": ((best_sz * best_sz + 4) // 5) ** 0.1,
        "c5_slices": c5_slices, "c7_min": c7_min,
        "iters": iters, "opt_cnt": opt_cnt, "moved_cnt": moved_cnt,
        "avg_u": sum_u / max(1, iters), "avg_k": sum_k / max(1, iters),
        "vertices": best_arr.tolist(),
    }


def make_cartesian_759_seed():
    """Exact 23 x 33 = 759 seed in C_5 x C_7^5 using C_5 x C_7^2 (23) x C_7^3 (33)!"""
    # Load our verified d=3 33-set from c7_d3_chiral_best.json
    c3 = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json"))["vertices"]
    # Solve exact alpha(C_5 x C_7^2) = 23 in <0.2s via CP-SAT!
    m = cp_model.CpModel()
    x = [[[m.NewBoolVar(f"x_{a}_{b}_{c}") for c in range(7)] for b in range(7)] for a in range(5)]
    for a in range(5):
        for b in range(7):
            for c in range(7):
                clq = [x[(a + da) % 5][(b + db) % 7][(c + dc) % 7]
                       for da in (0, 1) for db in (0, 1) for dc in (0, 1)]
                m.AddAtMostOne(clq)
    m.Maximize(sum(x[a][b][c] for a in range(5) for b in range(7) for c in range(7)))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = 5.0
    st = s.Solve(m)
    s23 = [[a, b, c] for a in range(5) for b in range(7) for c in range(7) if s.Value(x[a][b][c]) == 1]
    pts = [p + q for p in s23 for q in c3]
    assert verify_c5_c7_5(pts), "759 seed invalid!"
    print(f"  [Seed] Built exact 23x33={len(pts)} baseline in C_5 x C_7^5 (alpha(C_5 x C_7^2)={len(s23)})", flush=True)
    return pts


def main():
    scan_sec = float(sys.argv[1]) if len(sys.argv) > 1 else 75.0
    n_waves = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    wave_sec = float(sys.argv[3]) if len(sys.argv) > 3 else 95.0
    out_json = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c5_c7_5_l1_champion.json"

    t0 = time.time()
    print(f"=== MECHANISM L1 PRE-FLIGHT: 6D MIXED-TORUS C_5 x C_7^5 ({N_TOT}v) ===", flush=True)
    print(f"Phase A: 12T x {scan_sec:.0f}s Irreducible 6x6 Reciprocal-Bragg Scan (det in [815, 955])...", flush=True)
    scan_jobs = [(w, scan_sec, 20263100 + w * 7919) for w in range(12)]
    with mp.Pool(processes=12) as pool:
        scan_res = pool.map(bragg_scan_worker, scan_jobs)

    all_bragg = []
    tot_tr = 0; tot_hits = 0
    for wid, tr, ht, seeds in scan_res:
        tot_tr += tr; tot_hits += ht
        all_bragg.extend(seeds)
    all_bragg.sort(key=lambda t: (-t[0], -t[1]))
    print(f"\nPhase A DONE in {time.time()-t0:.1f}s | trials={tot_tr:,}, valid_hits={tot_hits} | top 8 Bragg seeds:", flush=True)
    for i, (sz, rx, dt, _, _) in enumerate(all_bragg[:8]):
        print(f"  #{i}: peeled={sz:3d} | r_min={rx:.5f} | det={dt:3d}", flush=True)

    # Also build 23x33=759 baseline seed AND 2x367=734 (from our Cycle-2 chiral 367!)
    seed759 = make_cartesian_759_seed()
    pool_seeds = [t[3] for t in all_bragg[:6]] + [seed759]
    if not all_bragg:
        pool_seeds = [seed759]

    print(f"\nPhase B: {n_waves} waves x {wave_sec:.0f}s x 12T Anisotropic C_5-Column-Ball CP-SAT LNS "
          f"(seed sizes={[len(s) for s in pool_seeds]})", flush=True)

    global_best = None
    for wv in range(1, n_waves + 1):
        print(f"\n--- WAVE {wv}/{n_waves} (seeds={[len(s) for s in pool_seeds]}) ---", flush=True)
        jobs = [(w, pool_seeds[w % len(pool_seeds)], (w % 2 == 1), wave_sec,
                 20263500 + wv * 1000 + w * 7919, wv) for w in range(12)]
        with mp.Pool(processes=12) as pool:
            res = pool.map(lns_worker, jobs)
        res.sort(key=lambda r: (-r["size"], -min(r["c5_slices"])))
        for r in res:
            print(f"  w{r['wid']:02d} ({'exp' if r['explorer'] else 'grd'}): |U|={r['size']:3d} "
                  f"(d10>={r['d10_lb']}, rate={r['rate']:.6f}) | c5={r['c5_slices']} c7_min={r['c7_min']} | "
                  f"it={r['iters']} OPT={r['opt_cnt']} mov={r['moved_cnt']} avgU={r['avg_u']:.0f} avgK={r['avg_k']:.1f}",
                  flush=True)
        if global_best is None or res[0]["size"] > global_best["size"]:
            global_best = res[0]
        with open(out_json, "w") as f:
            json.dump({
                "graph": "C_5 x C_7^5", "size": global_best["size"],
                "d10_lb": global_best["d10_lb"], "rate": global_best["rate"],
                "breaks_record": global_best["size"] >= 822,
                "c5_slices": global_best["c5_slices"], "c7_min": global_best["c7_min"],
                "vertices": global_best["vertices"],
                "top_bragg": [{"peeled": t[0], "r_min": t[1], "det": t[2], "K": t[4]} for t in all_bragg[:8]],
            }, f)
        print(f"  >> WAVE {wv} CHECKPOINT: BEST |U|={global_best['size']} (d10>={global_best['d10_lb']}, "
              f"rate={global_best['rate']:.6f}) [elapsed {time.time()-t0:.1f}s]", flush=True)
        # Diverse elitist top-4 seeds for next wave
        next_seeds = [global_best["vertices"]]
        seen_sig = {(global_best["size"], tuple(global_best["c5_slices"]))}
        for r in res:
            sig = (r["size"], tuple(r["c5_slices"]))
            if sig not in seen_sig and len(next_seeds) < 4:
                seen_sig.add(sig)
                next_seeds.append(r["vertices"])
        pool_seeds = next_seeds

    print(f"\n[Mechanism L1 Pre-Flight] DONE in {time.time()-t0:.1f}s | CHAMPION |U|={global_best['size']} "
          f"(d10>={global_best['d10_lb']}, rate={global_best['rate']:.6f})", flush=True)


if __name__ == "__main__":
    main()
