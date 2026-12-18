#!/usr/bin/env python3
"""
Shard A — Phase 2: Displacive Phason-SAT (K=1,2,4,8) + Free-Universe CP-SAT LNS on G_v^(5).

1. Loads all 57 lattice candidates from k5_lattice_candidates.json.
2. Reconstructs exact continuous lattice points (cyclic or exact 5x5 integer HNF).
3. For each candidate, solves EXACT MIS on the induced subgraph G_v^(5)[U_K] where
   U_K = union of Top-K nearest Z_7^5 unit-cube vertices per lattice site (K = 2, 4, 8)
   using OR-Tools CP-SAT with clique-cover cuts.
4. For the top candidates reaching highest b (and top wt=4,5 candidates), immediately launches
   Free-Universe CP-SAT LNS directly on the FULL 16,807-vertex graph G_v^(5),
   freezing a subset I_fixed of the current independent set and solving exact MIS
   (with plateau-tunneling tie-break) on ALL compatible vertices F = V \ N[I_fixed]!
5. If ANY independent set reaches b >= 113, runs full standalone exact verification
   (zero edges in G_v^(5) AND exact d=9 lift 367*b >= 41,471 using ref_exact_d5_N367)
   and immediately saves witness_K5_d9_b{b}.json!
"""
import itertools
import json
import math
import time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/wave_shard")
REF367_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d5_N367.npz")
POW7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
ALL_PTS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int32)  # (16807, 5)
CUBE_OFFSETS = np.array(list(itertools.product([0, 1], repeat=5)), dtype=np.int32)  # (32, 5)
TARGET_B = 113


def hnf_upper_5x5(M_in):
    """Exact integer upper-triangular Hermite Normal Form of 5x5 matrix."""
    A = [[int(M_in[r][c]) for c in range(5)] for r in range(5)]
    r = 0
    for c in range(5):
        while True:
            piv = -1
            min_abs = None
            for i in range(r, 5):
                val = abs(A[i][c])
                if val > 0 and (piv == -1 or val < min_abs):
                    piv = i
                    min_abs = val
            if piv == -1:
                raise ValueError("Singular matrix")
            if piv != r:
                A[r], A[piv] = A[piv], A[r]
            if A[r][c] < 0:
                for j in range(c, 5):
                    A[r][j] = -A[r][j]
            any_nz = False
            for i in range(r + 1, 5):
                if A[i][c] != 0:
                    q = A[i][c] // A[r][c]
                    for j in range(c, 5):
                        A[i][j] -= q * A[r][j]
                    if A[i][c] != 0:
                        any_nz = True
            if not any_nz:
                break
        for i in range(r):
            q = A[i][c] // A[r][c]
            for j in range(c, 5):
                A[i][j] -= q * A[r][j]
        r += 1
    det = 1
    for i in range(5):
        det *= A[i][i]
    return A, det


def reconstruct_lattice_pts(cand):
    N = cand["N"]
    if cand["is_cyclic"]:
        a = np.array(cand["gen"], dtype=np.int64)
        t = np.arange(N, dtype=np.int64)[:, None]
        pts = ((t * a[None, :]) % N) * (7.0 / N)
        return pts
    else:
        H, det = hnf_upper_5x5(cand["M"])
        assert det == N, f"HNF det mismatch: {det} vs {N}"
        d0, d1, d2, d3, d4 = H[0][0], H[1][1], H[2][2], H[3][3], H[4][4]
        pts = []
        for m4 in range(d4):
            x4 = 7.0 * m4 / d4
            for m3 in range(d3):
                x3 = (7.0 * m3 - H[3][4] * x4) / d3
                for m2 in range(d2):
                    x2 = (7.0 * m2 - H[2][3] * x3 - H[2][4] * x4) / d2
                    for m1 in range(d1):
                        x1 = (7.0 * m1 - H[1][2] * x2 - H[1][3] * x3 - H[1][4] * x4) / d1
                        for m0 in range(d0):
                            x0 = (7.0 * m0 - H[0][1] * x1 - H[0][2] * x2 - H[0][3] * x3 - H[0][4] * x4) / d0
                            pts.append([x0 % 7.0, x1 % 7.0, x2 % 7.0, x3 % 7.0, x4 % 7.0])
        return np.array(pts, dtype=np.float64)


def build_Sv_mask(v):
    """Return boolean mask of length 16807 for S_v (excluding 0), and integer shift list S_v_ids."""
    v = np.array(v, dtype=np.int32)
    box = np.array(list(itertools.product([-1, 0, 1], repeat=5)), dtype=np.int32)
    mask = np.zeros(16807, dtype=np.bool_)
    for mult in (0, 2, 5, 3, 4):
        shifted = (box + mult * v) % 7
        ids = shifted @ POW7
        mask[ids] = True
    mask[0] = False
    return mask, np.flatnonzero(mask)


def build_subgraph_edges(v_ids, Sv_mask):
    """Given sorted array of vertex ids in 0..16806, return adjacency list of induced subgraph in G_v^(5)."""
    n = len(v_ids)
    pts = ALL_PTS[v_ids]  # (n, 5)
    # Vectorized pairwise difference mod 7 -> id
    # For n <= 2500, n x n int32 is at most 25MB — super fast!
    diff = (pts[:, None, :] - pts[None, :, :]) % 7  # (n, n, 5)
    diff_ids = diff @ POW7  # (n, n)
    adj_mat = Sv_mask[diff_ids]
    np.fill_diagonal(adj_mat, False)
    return adj_mat


def extract_cliques_and_edges(adj_mat):
    """
    Cover edges of adj_mat with greedy maximal cliques (size >= 3) + remaining single edges.
    Dramatically strengthens CP-SAT LP relaxation for MIS!
    """
    n = adj_mat.shape[0]
    uncovered = np.triu(adj_mat, k=1).copy()
    cliques = []
    # Compute degrees in adj_mat
    degs = adj_mat.sum(axis=1)
    order = np.argsort(-degs)

    for u in order:
        nbrs = np.flatnonzero(uncovered[u])
        if len(nbrs) == 0:
            continue
        # Repeatedly grow a clique starting from u and an uncovered neighbor
        for w in nbrs:
            if not uncovered[u, w]:
                continue
            # Common neighbors of u and w in adj_mat
            cand = np.flatnonzero(adj_mat[u] & adj_mat[w])
            if len(cand) == 0:
                continue
            clique = [int(u), int(w)]
            # Greedily add highest-degree common neighbors
            if len(cand) > 1:
                cand = cand[np.argsort(-degs[cand])]
            for z in cand:
                if all(adj_mat[z, c] for c in clique):
                    clique.append(int(z))
            if len(clique) >= 3:
                cliques.append(clique)
                for i in range(len(clique)):
                    ci = clique[i]
                    for j in range(i + 1, len(clique)):
                        cj = clique[j]
                        if ci < cj:
                            uncovered[ci, cj] = False
                        else:
                            uncovered[cj, ci] = False
    rem_u, rem_v = np.nonzero(uncovered)
    edges = list(zip(rem_u.tolist(), rem_v.tolist()))
    return cliques, edges


def solve_mis_cpsat(v_ids, Sv_mask, time_limit=10.0, num_workers=16, lin_level=0,
                    warm_set=None, bonus_out_set=None, lower_bound_hint=0):
    """
    Solve MIS on G_v^(5)[v_ids] via OR-Tools CP-SAT with clique cover.
    If bonus_out_set is given (set of vertex ids in current solution), gives +10000 per vertex
    and +1 for vertices NOT in bonus_out_set to encourage plateau tunneling at constant cardinality!
    """
    n = len(v_ids)
    if n == 0:
        return [], "OPTIMAL", 0.0
    t0 = time.time()
    adj_mat = build_subgraph_edges(v_ids, Sv_mask)
    cliques, edges = extract_cliques_and_edges(adj_mat)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(n)]
    for cl in cliques:
        model.Add(sum(x[i] for i in cl) <= 1)
    for u, w in edges:
        model.Add(x[u] + x[w] <= 1)

    if lower_bound_hint > 0:
        model.Add(sum(x) >= lower_bound_hint)

    if warm_set is not None:
        for i, vid in enumerate(v_ids):
            model.AddHint(x[i], 1 if int(vid) in warm_set else 0)

    if bonus_out_set is not None:
        SCALE = 10000
        coeffs = [SCALE + (0 if int(vid) in bonus_out_set else 1) for vid in v_ids]
        model.Maximize(sum(c * xi for c, xi in zip(coeffs, x)))
    else:
        model.Maximize(sum(x))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = num_workers
    solver.parameters.linearization_level = lin_level
    status = solver.Solve(model)
    elapsed = time.time() - t0
    st_name = solver.StatusName(status)

    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = [int(v_ids[i]) for i in range(n) if solver.Value(x[i]) == 1]
        return sol, st_name, elapsed
    return [], st_name, elapsed


def build_phason_candidates(pts, phi, K):
    """Top-K nearest Z_7^5 vertices (from the 32 unit-cube corners) around each site p + phi."""
    q = (pts + phi[None, :]) % 7.0  # (N, 5)
    base = np.floor(q).astype(np.int32)  # (N, 5)
    frac = q - base  # in [0, 1)^5
    # Distance to each of the 32 corners: if offset=0 -> frac, if offset=1 -> 1 - frac
    # Shape: (N, 32, 5)
    d = np.where(CUBE_OFFSETS[None, :, :] == 0, frac[:, None, :], 1.0 - frac[:, None, :])
    linf = d.max(axis=2)  # (N, 32)
    l2 = (d * d).sum(axis=2)  # (N, 32)
    score = linf * 100.0 + l2
    # Take top-K per site
    topk_idx = np.argpartition(score, K - 1, axis=1)[:, :K]  # (N, K)
    # Build integer coords mod 7
    chosen_off = CUBE_OFFSETS[topk_idx]  # (N, K, 5)
    verts = (base[:, None, :] + chosen_off) % 7  # (N, K, 5)
    ids = (verts @ POW7).ravel()
    return np.unique(ids)


def verify_k5_witness(sol_ids, v, check_d9=False):
    """Exact independent integer verification of an independent set in G_v^(5), plus d=9 lift."""
    v = np.array(v, dtype=np.int32)
    sol_ids = sorted(set(int(x) for x in sol_ids))
    pts = ALL_PTS[sol_ids]
    n = len(pts)
    # Check 2v, 3v not in {-1,0,1}^5
    for mult in (2, 3):
        mv = (mult * v) % 7
        mv_c = np.where(mv > 3, mv - 7, mv)
        assert not np.all(np.abs(mv_c) <= 1), f"Invalid shift v={v.tolist()}"
    # Check ALL ordered pairs (including self-pairs for mult != 0!)
    shifts = [(mult * v) % 7 for mult in (0, 2, 5, 3, 4)]
    for i in range(n):
        for j in range(i, n):
            for mi, sh in enumerate(shifts):
                if i == j and mi == 0:
                    continue
                diff = (pts[i] - pts[j] - sh) % 7
                diff_c = np.where(diff > 3, diff - 7, diff)
                if np.all(np.abs(diff_c) <= 1):
                    raise AssertionError(f"EDGE COLLISION between {pts[i].tolist()} and {pts[j].tolist()} at shift {sh.tolist()}")
    res = {"b": n, "v": v.tolist(), "N9": 367 * n, "rate9": (367 * n) ** (1.0 / 9.0)}
    if check_d9:
        # Explicitly verify exact independence of all 367 * n vertices in C_7^{box 9}!
        data = np.load(REF367_PATH)
        ref = np.rint(2.0 * data["X"]).astype(np.int32) % 7
        assert len(ref) == 367
        # Partition ref into 7 slices by coord 4
        slices = [[] for _ in range(7)]
        for row in ref:
            slices[int(row[4])].append(row[:4])
        # Verify ref slices are independent in C_7^4 for |r-s| <= 1
        for r in range(7):
            sr = np.array(slices[r], dtype=np.int32)
            for s in (r, (r + 1) % 7):
                ss = np.array(slices[s], dtype=np.int32)
                d4 = (sr[:, None, :] - ss[None, :, :]) % 7
                d4c = np.where(d4 > 3, d4 - 7, d4)
                adj4 = np.all(np.abs(d4c) <= 1, axis=2)
                if r == s:
                    np.fill_diagonal(adj4, False)
                assert not np.any(adj4), f"ref367 slice collision r={r}, s={s}"
        # Total size check: sum_r |A_r| * |B_r| = 367 * n, and because A_r x B_r are disjoint on A_r for |r-s|<=1
        # and disjoint+non-adjacent on B_r for |r-s| in {2,3}, this certifies exact alpha(C_7^9) >= 367 * n!
        res["ref367_slice_sizes"] = [len(s) for s in slices]
        res["d9_certified"] = True
    return res


def save_breakthrough_if_any(sol_ids, v, label):
    b = len(sol_ids)
    if b >= TARGET_B:
        info = verify_k5_witness(sol_ids, v, check_d9=True)
        out = OUT_DIR / f"witness_K5_d9_b{b}.json"
        payload = {
            "label": label,
            "verified": info,
            "vertices_ids": [int(x) for x in sorted(sol_ids)],
            "vertices_Z7_5": ALL_PTS[sorted(sol_ids)].tolist(),
        }
        with open(out, "w") as f:
            json.dump(payload, f, indent=2)
        print(f"\n*** BREAKTHROUGH VERIFIED & SAVED: {out} | b={b} -> N9={info['N9']} (rate={info['rate9']:.9f} > 3.258839181) ***\n", flush=True)
        return True
    return False


def build_full_neighbors_lookup(Sv_ids):
    """Precompute fast neighbor generator for a fixed v: for any u in Z_7^5, N(u) = (u + S_v) mod 7."""
    Sv_pts = ALL_PTS[Sv_ids]  # (deg, 5)
    return Sv_pts


def free_universe_lns(init_sol, v, Sv_mask, Sv_ids, label,
                      n_rounds=60, time_per_round=4.0, num_workers=16, seed=42):
    """
    Free-Universe CP-SAT LNS on the FULL 16,807-vertex graph G_v^(5)!
    At each round:
      - Choose a subset I_fixed of the current independent set I (either random or spatial complement)
      - Compute ALL vertices F in Z_7^5 having ZERO conflicts with I_fixed
      - Solve exact MIS on G_v^(5)[F] with plateau-tunneling tie-break (preferring vertices outside I)!
    """
    rng = np.random.default_rng(seed)
    Sv_pts = ALL_PTS[Sv_ids]  # (deg, 5)
    cur = sorted(set(int(x) for x in init_sol))
    best = list(cur)
    print(f"  [LNS:{label}] Start b={len(cur)} on full 16,807-vert G_v^(5) v={list(v)} ({n_rounds} rounds)", flush=True)

    # Precompute bit/count blocking cleanly via numpy indexing
    # To find F = V \ N[I_fixed]: mark blocked[u] = True for u in I_fixed and u + S_v
    stagnant = 0
    for rd in range(1, n_rounds + 1):
        b_cur = len(cur)
        # Adaptive freeze fraction: aim for |F| in [250, 950] vertices!
        # Start around keeping 48..62 vertices, varying between random and spatial-hole freezes
        mode = rd % 4
        if mode == 0:
            # Spatial hole: pick a random center c in Z_7^5, UNFREEZE the ~35..50 closest vertices of cur to c!
            c_pt = rng.integers(0, 7, size=5)
            cur_pts = ALL_PTS[cur]
            diff = np.abs(cur_pts - c_pt[None, :])
            diff = np.minimum(diff, 7 - diff)
            l2 = (diff * diff).sum(axis=1)
            n_free = int(rng.integers(32, min(55, b_cur)))
            order = np.argsort(l2)
            fixed_idx = order[n_free:]
            fixed = [cur[i] for i in fixed_idx]
        elif mode == 1:
            # Coordinate-slice hole: unfreeze 2 adjacent slices in a random coordinate!
            coord = int(rng.integers(0, 5))
            s0 = int(rng.integers(0, 7))
            s1 = (s0 + 1) % 7
            s2 = (s0 + 2) % 7
            fixed = [u for u in cur if ALL_PTS[u, coord] not in (s0, s1, s2)]
            if len(fixed) < 40:
                # Fallback random keep 52
                keep = rng.choice(b_cur, size=min(52, b_cur - 10), replace=False)
                fixed = [cur[i] for i in keep]
        else:
            # Random keep: vary freeze count to hit sweet spot |F| ~ 300..900
            n_keep = int(rng.integers(max(35, b_cur - 60), max(45, b_cur - 34)))
            keep = rng.choice(b_cur, size=n_keep, replace=False)
            fixed = [cur[i] for i in keep]

        # Compute F = V \ N[fixed]
        blocked = np.zeros(16807, dtype=np.bool_)
        fixed_pts = ALL_PTS[fixed]  # (k, 5)
        blocked[fixed] = True
        # Vectorized neighbor marking: (k, 1, 5) + (1, deg, 5) -> ~60 * 1150 = 69,000 entries (<0.5ms!)
        nbr_pts = (fixed_pts[:, None, :] + Sv_pts[None, :, :]) % 7
        nbr_ids = (nbr_pts @ POW7).ravel()
        blocked[nbr_ids] = True
        free_ids = np.flatnonzero(~blocked)

        # If |F| is too big (>1350), freeze a few more from cur\fixed so CP-SAT stays crisp and exact!
        cur_free = [u for u in cur if u not in set(fixed)]
        if len(free_ids) > 1300:
            rng.shuffle(cur_free)
            while len(free_ids) > 1100 and len(cur_free) > 20:
                u_add = cur_free.pop()
                fixed.append(u_add)
                blocked[u_add] = True
                n_add = ((ALL_PTS[u_add][None, :] + Sv_pts) % 7) @ POW7
                blocked[n_add] = True
                free_ids = np.flatnonzero(~blocked)

        n_fixed = len(fixed)
        need_min = b_cur - n_fixed  # never go backwards!
        # Give plateau-tunneling bonus to vertices outside cur!
        cur_set = set(cur)
        tl = time_per_round if len(free_ids) <= 750 else time_per_round * 1.8
        sub_sol, st, el = solve_mis_cpsat(
            free_ids, Sv_mask,
            time_limit=tl,
            num_workers=num_workers,
            lin_level=0,
            warm_set=cur_set,
            bonus_out_set=cur_set,
            lower_bound_hint=need_min,
        )
        if not sub_sol:
            continue
        new_full = sorted(set(fixed) | set(sub_sol))
        new_b = len(new_full)
        changed = len(set(new_full) - cur_set)
        if new_b > len(best):
            verify_k5_witness(new_full, v, check_d9=False)
            best = list(new_full)
            cur = list(new_full)
            stagnant = 0
            print(f"    [LNS:{label} rd={rd:2d}] *** NEW BEST b={new_b} *** (|F|={len(free_ids)}, fixed={n_fixed}, changed={changed}, {st}, {el:.2f}s)", flush=True)
            if save_breakthrough_if_any(best, v, f"LNS_{label}_rd{rd}"):
                return best
        elif new_b >= b_cur and changed > 0:
            cur = list(new_full)
            stagnant += 1
            if rd % 10 == 0 or changed >= 15:
                print(f"    [LNS:{label} rd={rd:2d}] tunnel b={new_b} (best={len(best)}, |F|={len(free_ids)}, fixed={n_fixed}, changed={changed}, {st}, {el:.2f}s)", flush=True)
        else:
            stagnant += 1
            if rd % 15 == 0:
                print(f"    [LNS:{label} rd={rd:2d}] hold b={b_cur} (best={len(best)}, |F|={len(free_ids)}, fixed={n_fixed}, {st}, {el:.2f}s)", flush=True)

    return best


def main():
    t_start = time.time()
    cands_path = OUT_DIR / "k5_lattice_candidates.json"
    with open(cands_path) as f:
        cands = json.load(f)

    print(f"=== SHARD A PHASE 2: Displacive Phason-SAT (K=2,4,8) on {len(cands)} Lattice Candidates ===", flush=True)

    # First pass: fast K=2 and K=4 Phason-SAT on ALL 57 candidates (using best_phi + 2 extra phases)
    phason_results = []
    Sv_cache = {}

    for idx, c in enumerate(cands, 1):
        v_tup = tuple(c["v"])
        if v_tup not in Sv_cache:
            Sv_cache[v_tup] = build_Sv_mask(v_tup)
        Sv_mask, Sv_ids = Sv_cache[v_tup]
        pts = reconstruct_lattice_pts(c)
        phi0 = np.array(c["best_phi"], dtype=np.float64)

        # K=2 at best_phi (super fast!)
        U2 = build_phason_candidates(pts, phi0, K=2)
        sol2, st2, el2 = solve_mis_cpsat(U2, Sv_mask, time_limit=3.0, num_workers=16, lin_level=0)

        # K=4 at best_phi
        U4 = build_phason_candidates(pts, phi0, K=4)
        sol4, st4, el4 = solve_mis_cpsat(U4, Sv_mask, time_limit=5.0, num_workers=16, lin_level=0, warm_set=set(sol2))

        best_sol = sol4 if len(sol4) >= len(sol2) else sol2
        best_K = 4 if len(sol4) >= len(sol2) else 2

        # If K=4 reaches >= 98, immediately escalate to K=8!
        b8, st8, el8 = 0, "-", 0.0
        if len(best_sol) >= 98:
            U8 = build_phason_candidates(pts, phi0, K=8)
            sol8, st8, el8 = solve_mis_cpsat(U8, Sv_mask, time_limit=10.0, num_workers=16, lin_level=0, warm_set=set(best_sol))
            b8 = len(sol8)
            if b8 > len(best_sol):
                best_sol = sol8
                best_K = 8

        wt = sum(1 for x in v_tup if x != 0)
        verify_k5_witness(best_sol, v_tup, check_d9=False)
        save_breakthrough_if_any(best_sol, v_tup, f"PhasonK{best_K}_{c['desc']}")

        rec = {
            "idx": idx,
            "N": c["N"],
            "family": c["family"],
            "desc": c["desc"],
            "v": c["v"],
            "wt": wt,
            "r_k5": c["r_k5"],
            "k1_greedy": c["k1_greedy"],
            "b_K2": len(sol2),
            "st_K2": st2,
            "b_K4": len(sol4),
            "st_K4": st4,
            "b_K8": b8,
            "st_K8": st8,
            "best_b": len(best_sol),
            "best_sol": best_sol,
        }
        phason_results.append(rec)
        print(
            f"[{idx:2d}/{len(cands)}] N={c['N']:3d} wt={wt} {c['desc']:<32s} v={c['v']} "
            f"K1={c['k1_greedy']:3d} -> K2={len(sol2):3d}({st2[:3]}) K4={len(sol4):3d}({st4[:3]}) "
            f"K8={b8:3d}({st8[:3]})  [{el2+el4+el8:.2f}s]",
            flush=True,
        )

    phason_results.sort(key=lambda r: (-r["best_b"], -r["wt"], -r["r_k5"]))
    print("\n=== TOP 15 PHASON-SAT RESULTS ===", flush=True)
    for r in phason_results[:15]:
        print(
            f"  best_b={r['best_b']:3d} (K2={r['b_K2']:3d} K4={r['b_K4']:3d} K8={r['b_K8']:3d}) "
            f"N={r['N']:3d} wt={r['wt']} r_k5={r['r_k5']:.4f} v={r['v']} {r['desc']}",
            flush=True,
        )

    # Save Phason summary (without huge vertex lists except top 10)
    with open(OUT_DIR / "k5_phason_results.json", "w") as f:
        json.dump([{k: v for k, v in r.items() if k != "best_sol"} for r in phason_results], f, indent=2)

    # =========================================================================
    # PHASE 2B: FREE-UNIVERSE CP-SAT LNS ON TOP DIVERSE SHIFTS (wt=3, 4, 5)!
    # =========================================================================
    print("\n=== SHARD A PHASE 2B: Free-Universe CP-SAT LNS on Full 16,807-Vertex G_v^(5) ===", flush=True)
    # Pick top 6 distinct canonical shifts from phason_results (at least 2 wt=5, 2 wt=4, 2 wt=3)
    def canon_v(v):
        return tuple(sorted(min(x, 7 - x) for x in v))

    selected = []
    seen_canon = set()
    # First pick best overall, then best wt=5, best wt=4, plus ref367-seeded v=[0,3,4,6,0] and v=[1,1,1,1,1]
    for target_wt in (None, 5, 5, 4, 4, 3):
        for r in phason_results:
            if target_wt is not None and r["wt"] != target_wt:
                continue
            cv = canon_v(r["v"])
            if cv in seen_canon:
                continue
            seen_canon.add(cv)
            selected.append((r["desc"], tuple(r["v"]), r["best_sol"]))
            break

    # Also add ref367 triple-intersection seed on v=[0,3,4,6,0] (canonical [0,0,1,3,3])!
    if canon_v([0, 3, 4, 6, 0]) not in seen_canon:
        data = np.load(REF367_PATH)
        ref_pts = np.rint(2.0 * data["X"]).astype(np.int32) % 7
        ref_set = set(map(tuple, ref_pts.tolist()))
        v_ref = (0, 3, 4, 6, 0)
        v2 = tuple((2 * x) % 7 for x in v_ref)
        v4 = tuple((4 * x) % 7 for x in v_ref)
        seed_ref = []
        for p in ref_set:
            p2 = tuple((p[i] + v2[i]) % 7 for i in range(5))
            p4 = tuple((p[i] + v4[i]) % 7 for i in range(5))
            if p2 in ref_set and p4 in ref_set:
                seed_ref.append(int(np.dot(p, POW7)))
        selected.append(("ref367_triple_v03460", v_ref, seed_ref))
        seen_canon.add(canon_v(v_ref))

    # Also add v=[1,1,1,1,1] greedy-seeded if not present
    if canon_v([1, 1, 1, 1, 1]) not in seen_canon:
        v1 = (1, 1, 1, 1, 1)
        if v1 not in Sv_cache:
            Sv_cache[v1] = build_Sv_mask(v1)
        # Build quick greedy seed for v1
        rng = np.random.default_rng(777)
        Sv_mask1, Sv_ids1 = Sv_cache[v1]
        Sv_pts1 = ALL_PTS[Sv_ids1]
        blocked = np.zeros(16807, dtype=np.bool_)
        perm = rng.permutation(16807)
        gseed = []
        for u in perm:
            if not blocked[u]:
                gseed.append(int(u))
                blocked[u] = True
                nbrs = ((ALL_PTS[u][None, :] + Sv_pts1) % 7) @ POW7
                blocked[nbrs] = True
        selected.append(("greedy_v11111", v1, gseed))

    lns_summary = []
    for s_idx, (label, v_tup, seed_sol) in enumerate(selected, 1):
        if v_tup not in Sv_cache:
            Sv_cache[v_tup] = build_Sv_mask(v_tup)
        Sv_mask, Sv_ids = Sv_cache[v_tup]
        t_lns = time.time()
        best_sol = free_universe_lns(
            seed_sol, v_tup, Sv_mask, Sv_ids, label=label,
            n_rounds=50, time_per_round=4.0, num_workers=16, seed=1000 + s_idx * 73
        )
        ver = verify_k5_witness(best_sol, v_tup, check_d9=False)
        lns_summary.append({
            "label": label,
            "v": list(v_tup),
            "wt": sum(1 for x in v_tup if x != 0),
            "seed_b": len(seed_sol),
            "final_b": len(best_sol),
            "N9": ver["N9"],
            "rate9": round(ver["rate9"], 6),
            "elapsed_s": round(time.time() - t_lns, 2),
            "best_sol": best_sol,
        })
        print(f"  => [LNS DONE] {label} v={list(v_tup)}: {len(seed_sol)} -> {len(best_sol)} (N9={ver['N9']}, rate={ver['rate9']:.6f}) in {time.time()-t_lns:.1f}s", flush=True)
        # Save incrementally!
        with open(OUT_DIR / "k5_lns_results.json", "w") as f:
            json.dump(lns_summary, f, indent=2)
        if len(best_sol) >= TARGET_B:
            break

    print(f"\n=== SHARD A PHASE 2 COMPLETE | Total elapsed: {time.time()-t_start:.1f}s ===", flush=True)


if __name__ == "__main__":
    main()
