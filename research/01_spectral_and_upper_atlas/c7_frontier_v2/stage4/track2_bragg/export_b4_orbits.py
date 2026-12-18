#!/usr/bin/env python3
"""
Export exact B_4 = 3 + T_4 - T_4^2 (det = 113 = 1 + 14*8) negacyclic Bragg lattice
and its exact T_4-orbit decomposition in Z_7^4 for Track 1 (AC-8) warm-starting.

Convention matching algebra_complexity_pos1.md:
    T_4(x0, x1, x2, x3) = (x1, x2, x3, -x0) mod 7, order 8, det = -1.
    B_4 = 3 I + T_4 - T_4^2, |det(B_4)| = 113.
Because 113 is odd, no coordinate of Lambda_{B_4} = 7 B_4^{-1} Z^4 lies in Z + 1/2,
so nearest-integer rounding round(x) mod 7 is EXACTLY T_4-equivariant!
"""
import json
import math
import numpy as np


def c7_dist(a, b):
    d = np.abs(a - b) % 7
    return np.minimum(d, 7 - d)


def is_c7_adj(u, v):
    """True iff u != v and ||u - v||_{inf, mod 7} <= 1 (edge in C_7^{boxtimes 4})."""
    if np.array_equal(u, v):
        return False
    return int(np.max(c7_dist(u, v))) <= 1


def is_c7_close(u, v):
    """True iff u == v or u ~ v in C_7^{boxtimes 4} (i.e. Sep(u, v) violated)."""
    return int(np.max(c7_dist(u, v))) <= 1


def apply_T4_real(x):
    return np.array([x[1], x[2], x[3], -x[0]], dtype=float)


def apply_T4_z7(u):
    return np.array([u[1] % 7, u[2] % 7, u[3] % 7, (-u[0]) % 7], dtype=int)


def canonical_rep(u):
    cur = u.copy()
    best = tuple(int(c) for c in cur)
    for _ in range(7):
        cur = apply_T4_z7(cur)
        t = tuple(int(c) for c in cur)
        if t < best:
            best = t
    return best


def main():
    T4 = np.array([
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
        [-1, 0, 0, 0],
    ], dtype=int)
    I4 = np.eye(4, dtype=int)
    B4 = 3 * I4 + T4 - (T4 @ T4)
    det_val = int(round(np.linalg.det(B4)))
    assert abs(det_val) == 113, f"Expected |det|=113, got {det_val}"
    assert np.array_equal(B4 @ T4, T4 @ B4), "B4 must commute with T4"

    # Exact integer adjugate: B4 * adj = 113 * I4
    # From hand proof: adj = 31 - 8 T4 + 13 T4^2 - 7 T4^3
    T4_2 = T4 @ T4
    T4_3 = T4_2 @ T4
    adj = 31 * I4 - 8 * T4 + 13 * T4_2 - 7 * T4_3
    assert np.array_equal(B4 @ adj, 113 * I4), "Adjugate check failed"

    # Enumerate all 113 distinct points of Lambda_{B_4} = (7/113) * adj * Z^4 mod 7
    # Since 113 is prime and det(B4) = 113, columns of (7/113)*adj generate a cyclic group Z_113!
    # Verify exact cyclic generation via col 0 of adj:
    col0 = adj[:, 0]  # (31, 7, -13, 8)
    pts_int = []  # exact numerators in (-56, 56] for x = (7/113)*num, mod 113
    pts_real = []
    pts_z7 = []
    seen = set()
    for t in range(113):
        # exact coordinate modulo 113 in [0, 113):
        num = (t * col0) % 113
        key = tuple(int(c) for c in num)
        assert key not in seen
        seen.add(key)
        # Map to [-3.5, 3.5) and [0, 7)
        x_real = (7.0 * num) / 113.0  # in [0, 7)
        # Nearest integer mod 7 (since 113 is odd, 7*num/113 is never k + 0.5!)
        frac = x_real - np.floor(x_real)
        assert np.all(np.abs(frac - 0.5) > 1e-6), "Half-integer hit!"
        u_z7 = np.floor(x_real + 0.5).astype(int) % 7
        pts_int.append(num)
        pts_real.append(x_real)
        pts_z7.append(u_z7)
    assert len(seen) == 113

    # Verify T4-invariance on BOTH continuous Lambda_{B_4} and rounded Z_7^4 set!
    z7_set = {tuple(int(c) for c in u) for u in pts_z7}
    assert len(z7_set) == 113, f"Rounding collided! Only {len(z7_set)} unique Z_7^4 points"
    for u in pts_z7:
        tu = apply_T4_z7(u)
        assert tuple(int(c) for c in tu) in z7_set, "Rounded set not T4-invariant!"

    # Compute exact continuous shortest L_inf norm r_min(Lambda_{B_4})
    r_min = 7.0
    short_vecs = []
    for t in range(1, 113):
        x = pts_real[t]
        d = np.minimum(x, 7.0 - x)
        linf = float(np.max(d))
        if linf < r_min:
            r_min = linf
        if linf < 2.0:
            short_vecs.append((t, linf, [round(float(v), 5) for v in np.where(x <= 3.5, x, x - 7.0)]))

    # Group into exact T_4-orbits!
    orbit_map = {}
    for idx, (num, xr, uz) in enumerate(zip(pts_int, pts_real, pts_z7)):
        rep = canonical_rep(uz)
        orbit_map.setdefault(rep, []).append((idx, num, xr, uz))

    origin_rep = (0, 0, 0, 0)
    assert origin_rep in orbit_map and len(orbit_map[origin_rep]) == 1
    free_reps = sorted([r for r in orbit_map if r != origin_rep])
    assert len(free_reps) == 14
    for r in free_reps:
        assert len(orbit_map[r]) == 8

    # Analyze internal independence and inter-orbit adjacency in C_7^{boxtimes 4}
    orbits_info = []
    # Origin first (id = 0), then 14 free orbits (id = 1..14)
    all_reps = [origin_rep] + free_reps
    orbit_pts_list = []
    for oid, rep in enumerate(all_reps):
        # Generate in exact T_4 order: rep, T4(rep), ..., T4^{k-1}(rep)
        cur = np.array(rep, dtype=int)
        ordered_z7 = [cur.copy()]
        if rep != origin_rep:
            for _ in range(7):
                cur = apply_T4_z7(cur)
                ordered_z7.append(cur.copy())
        # Match continuous coordinates
        z7_to_xr = {tuple(int(c) for c in uz): xr for (_, _, xr, uz) in orbit_map[rep]}
        ordered_real = [z7_to_xr[tuple(int(c) for c in u)] for u in ordered_z7]
        # Internal edges in C_7^4
        int_edges = 0
        for i in range(len(ordered_z7)):
            for j in range(i + 1, len(ordered_z7)):
                if is_c7_adj(ordered_z7[i], ordered_z7[j]):
                    int_edges += 1
        # Check continuous min L_inf distance within orbit
        cont_min = 7.0
        for i in range(len(ordered_real)):
            for j in range(i + 1, len(ordered_real)):
                d = np.abs(ordered_real[i] - ordered_real[j])
                d = np.minimum(d, 7.0 - d)
                cont_min = min(cont_min, float(np.max(d)))
        # Check AC-8 self-loop checks on A1 (u ~ T4^2 u, T4^3 u) and A3 (u ~ T4 u, T4^4 u)
        u0 = ordered_z7[0]
        a1_ok = (len(ordered_z7) == 8) and (not is_c7_close(u0, ordered_z7[2])) and (not is_c7_close(u0, ordered_z7[3]))
        a3_ok = (len(ordered_z7) == 8) and (not is_c7_close(u0, ordered_z7[1])) and (not is_c7_close(u0, ordered_z7[4]))
        orbits_info.append({
            "orbit_id": oid,
            "size": len(ordered_z7),
            "canonical_rep": list(rep),
            "z7_points": [[int(c) for c in u] for u in ordered_z7],
            "real_points": [[round(float(c), 8) for c in xr] for xr in ordered_real],
            "internal_c7_edges": int_edges,
            "is_internally_independent": (int_edges == 0),
            "internal_cont_min_linf": round(cont_min, 6) if len(ordered_real) > 1 else None,
            "ac8_A1_selfloop_free": a1_ok,
            "ac8_A3_selfloop_free": a3_ok,
        })
        orbit_pts_list.append(ordered_z7)

    # Inter-orbit conflict matrix (15 x 15) in C_7^{boxtimes 4}
    n_orb = len(all_reps)
    conflict_mat = [[0] * n_orb for _ in range(n_orb)]
    total_edges_113 = 0
    for i in range(n_orb):
        for j in range(i, n_orb):
            cnt = 0
            for u in orbit_pts_list[i]:
                for v in orbit_pts_list[j]:
                    if i == j and np.array_equal(u, v):
                        continue
                    if is_c7_adj(u, v):
                        cnt += 1
            if i == j:
                cnt //= 2
            conflict_mat[i][j] = cnt
            conflict_mat[j][i] = cnt
            total_edges_113 += cnt

    # Find ALL maximal T_4-invariant independent sets inside the 15 B_4 orbits (exact branch & bound on 15 nodes!)
    valid_oids = [o["orbit_id"] for o in orbits_info if o["is_internally_independent"]]
    best_weight = 0
    best_sets = []
    def dfs(idx, chosen, cur_w):
        nonlocal best_weight, best_sets
        if cur_w > best_weight:
            best_weight = cur_w
            best_sets = [list(chosen)]
        elif cur_w == best_weight and cur_w > 0:
            best_sets.append(list(chosen))
        if idx == len(valid_oids):
            return
        # Upper bound
        rem = sum(orbits_info[o]["size"] for o in valid_oids[idx:])
        if cur_w + rem < best_weight:
            return
        oid = valid_oids[idx]
        if all(conflict_mat[oid][c] == 0 for c in chosen):
            chosen.append(oid)
            dfs(idx + 1, chosen, cur_w + orbits_info[oid]["size"])
            chosen.pop()
        dfs(idx + 1, chosen, cur_w)
    dfs(0, [], 0)

    # Also build explicit AC-8 A_0 warm-starts of exact sizes 24, 25, 32 (subsets of best_sets!)
    valid_free = [o for o in valid_oids if o != 0]
    indep_subsets_24 = []
    indep_subsets_25 = []
    indep_subsets_32 = []
    # Enumerate subsets of valid_free of sizes 3 and 4 that are mutually independent
    from itertools import combinations
    for comb in combinations(valid_free, 3):
        if all(conflict_mat[a][b] == 0 for a, b in combinations(comb, 2)):
            indep_subsets_24.append(list(comb))
            if all(conflict_mat[0][a] == 0 for a in comb):
                indep_subsets_25.append([0] + list(comb))
    for comb in combinations(valid_free, 4):
        if all(conflict_mat[a][b] == 0 for a, b in combinations(comb, 2)):
            indep_subsets_32.append(list(comb))

    out = {
        "description": "Exact B_4 = 3 + T_4 - T_4^2 (|det|=113 = 1 + 14*8) negacyclic Bragg lattice and exact T_4-orbit decomposition in Z_7^4 for AC-8 (P_17 + T_4) warm-starting.",
        "convention": {
            "T4_formula": "T4(x0, x1, x2, x3) = (x1, x2, x3, -x0) mod 7",
            "B4_matrix": B4.tolist(),
            "adjugate_113_B4_inv": adj.tolist(),
            "generator_col0": col0.tolist(),
            "det": det_val,
            "rounding": "nearest-integer floor(x + 0.5) mod 7 (exact odd-symmetric T4-equivariance since 113 is odd)",
        },
        "lattice_geometry": {
            "num_points": 113,
            "continuous_r_min_linf": round(r_min, 8),
            "num_short_vecs_lt_2": len(short_vecs),
            "short_vecs_lt_2": short_vecs,
            "total_z7_c7_edges_in_rounded_113": total_edges_113,
            "num_internally_independent_orbits": len(valid_oids),
            "internally_independent_orbit_ids": valid_oids,
        },
        "orbits": orbits_info,
        "orbit_conflict_matrix": conflict_mat,
        "max_T4_invariant_IS_in_B4": {
            "max_size": best_weight,
            "num_optimal_orbit_sets": len(best_sets),
            "optimal_orbit_sets": best_sets[:20],
        },
        "ac8_A0_warm_starts": {
            "size_24_count": len(indep_subsets_24),
            "size_24_orbit_sets": indep_subsets_24[:30],
            "size_25_count": len(indep_subsets_25),
            "size_25_orbit_sets": indep_subsets_25[:30],
            "size_32_count": len(indep_subsets_32),
            "size_32_orbit_sets": indep_subsets_32[:30],
        },
    }

    out_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/b4_t4_orbits.json"
    with open(out_path, "w") as fp:
        json.dump(out, fp, indent=2)

    print(f"Exported {out_path} successfully!")
    print(f"  |det(B4)| = {abs(det_val)}, continuous r_min = {r_min:.6f} ({len(short_vecs)} short vecs < 2)")
    print(f"  Total C_7^4 edges among all 113 rounded points: {total_edges_113}")
    print(f"  Internally independent T4-orbits: {len(valid_oids)}/15 -> {valid_oids}")
    print(f"  Max T4-invariant IS inside rounded B4: size = {best_weight} ({len(best_sets)} sets), sample = {best_sets[:5]}")
    print(f"  Exact AC-8 A0 warm-starts inside B4: size_24={len(indep_subsets_24)}, size_25={len(indep_subsets_25)}, size_32={len(indep_subsets_32)}")
    for o in orbits_info:
        print(f"    orb {o['orbit_id']:2d} (sz {o['size']}): rep={o['canonical_rep']}, int_edges={o['internal_c7_edges']}, cont_min={o['internal_cont_min_linf']}, A1_ok={o['ac8_A1_selfloop_free']}, A3_ok={o['ac8_A3_selfloop_free']}")


if __name__ == "__main__":
    main()
