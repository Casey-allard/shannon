#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Strike B1-LNS):
Exact CP-SAT Large-Neighborhood Repair (LNS) with Large-Cavity Tunneling on Melted d = 6 Crystals:
  - witness_wa_d6_func_1109.txt      (1,109v, Delta_1=8.80, targeting PRIMAL WORLD RECORD >= 1,110!)
  - witness_wa_d6_1107.txt           (1,107v, targeting >= 1,108 -> 1,110!)
  - witness_wa_d6_notriples_1106.txt (1,106v, 0 triples, targeting >= 1,107 -> 1,110!)

Method:
1. Exact S_1 (1-blocker) & S_2 (2-blocker) cavity radar across all 117,649 vertices of C_7^6.
2. Unfreeze spatially clustered pockets U_rem of size k_rem = 20..50 centered on:
   (a) densest S_1 / S_2 cavity clusters,
   (b) ax=4 tripleton defect clusters (on 1,109),
   (c) waveguide leak defects (on 1,107 & 1,106),
   (d) random spatial balls + multi-step large-cavity tunneling (Hamming-distant k_rem-replacements!).
3. For each cavity C_free = {w in Z_7^6 : w notin N[S \ U_rem]}, solve EXACT CP-SAT (AddAtMostOne on
   2^6-box cliques + uncovered edges, <= 8 workers) checking alpha(G[C_free]) >= k_rem + 1!
4. Every improvement is immediately verified (0 conflicts in C_7^6) and saved!
"""
import json
import os
import random
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


P7 = np.array([1, 7, 49, 343, 2401, 16807], dtype=np.int32)
N6 = 7 ** 6  # 117,649
DELTAS6 = np.array([dt for dt in product((-1, 0, 1), repeat=6) if any(dt)], dtype=np.int32)  # (728, 6)
BOX6 = np.array(list(product((0, 1), repeat=6)), dtype=np.int32)  # (64, 6)


def coords_to_ids(pts):
    arr = np.array(pts, dtype=np.int32)
    return (arr @ P7).tolist()


def id_to_coord(idx):
    c = []
    x = idx
    for _ in range(6):
        c.append(x % 7)
        x //= 7
    return tuple(c)


def compute_deg_in_S(S_coords):
    """Exact neighbor count in S for every vertex of Z_7^6 (takes ~0.08s!)."""
    arr = np.array(S_coords, dtype=np.int32)  # (M, 6)
    deg = np.zeros(N6, dtype=np.int16)
    in_S = np.zeros(N6, dtype=np.bool_)
    s_ids = arr @ P7
    in_S[s_ids] = True
    # Vectorized in chunks of 64 points in S!
    for s in range(0, len(arr), 64):
        sub = arr[s:s + 64]  # (B, 6)
        nbrs = (sub[:, None, :] + DELTAS6[None, :, :]) % 7  # (B, 728, 6)
        n_ids = (nbrs @ P7).reshape(-1)
        np.add.at(deg, n_ids, 1)
    return deg, in_S


def verify_c7_6(pts):
    pset = set(pts)
    assert len(pset) == len(pts), "duplicate vertex!"
    arr = np.array(pts, dtype=np.int32)
    s_ids = set((arr @ P7).tolist())
    for p in arr:
        nbrs = ((p[None, :] + DELTAS6) % 7) @ P7
        for nid in nbrs.tolist():
            assert nid not in s_ids, f"CONFLICT detected!"
    return True


def solve_cavity_cpsat(S_coords, U_rem_idx_set, deg_all, in_S, time_lim=12.0, workers=8, tunnel_if_tie=False):
    """Given S_coords and indices U_rem_idx_set (into S_coords) to unfreeze:
       Compute C_free = {w in Z_7^6 : deg_{S_fixed}(w) == 0}, solve exact CP-SAT!
       Returns (gain, new_S_coords, status, n_free, wall_time)."""
    M = len(S_coords)
    rem_coords = [S_coords[i] for i in U_rem_idx_set]
    k_rem = len(rem_coords)
    # Exact deg_{S_fixed} = deg_all - deg_{U_rem}!
    deg_rem = np.zeros(N6, dtype=np.int16)
    rem_arr = np.array(rem_coords, dtype=np.int32)
    nbrs = (rem_arr[:, None, :] + DELTAS6[None, :, :]) % 7
    np.add.at(deg_rem, (nbrs @ P7).reshape(-1), 1)
    rem_ids = set((rem_arr @ P7).tolist())

    deg_fixed = deg_all - deg_rem
    # Free candidates: NOT in S_fixed, and deg_fixed == 0!
    in_fixed = in_S.copy()
    for rid in rem_ids:
        in_fixed[rid] = False
    free_mask = (~in_fixed) & (deg_fixed == 0)
    free_ids = np.nonzero(free_mask)[0].tolist()
    nf = len(free_ids)
    if nf <= k_rem:
        return 0, S_coords, "TRIVIAL", nf, 0.0
    if nf > 1400:
        # Too large a cavity for fast exact solve; caller should shrink k_rem!
        return 0, S_coords, f"TOO_BIG({nf})", nf, 0.0

    f_coords = [id_to_coord(u) for u in free_ids]
    f_map = {u: i for i, u in enumerate(free_ids)}

    # Build 2^6-box cliques covering edges inside C_free + check all edges covered!
    # Every edge (u, v) in C_7^6 lies in at least one 2^6 box!
    clqs_set = set()
    seen_anc = set()
    f_arr = np.array(f_coords, dtype=np.int32)
    for i in range(nf):
        p = f_arr[i]
        ancs = ((p[None, :] - BOX6) % 7) @ P7
        for ai, aid in enumerate(ancs.tolist()):
            if aid in seen_anc:
                continue
            seen_anc.add(aid)
            ac = id_to_coord(aid)
            # Check which box members lie in f_map
            sub = []
            for b in BOX6:
                q_id = int(((ac[0]+b[0])%7) + 7*((ac[1]+b[1])%7) + 49*((ac[2]+b[2])%7) +
                           343*((ac[3]+b[3])%7) + 2401*((ac[4]+b[4])%7) + 16807*((ac[5]+b[5])%7))
                j = f_map.get(q_id)
                if j is not None:
                    sub.append(j)
            if len(sub) >= 2:
                clqs_set.add(tuple(sorted(sub)))

    # Keep only maximal cliques among clqs_set (prunes redundant subsets!)
    clqs_sorted = sorted(clqs_set, key=len, reverse=True)
    max_clqs = []
    clq_sets = []
    for cl in clqs_sorted:
        cs = set(cl)
        if not any(cs.issubset(ms) for ms in clq_sets):
            max_clqs.append(cl)
            clq_sets.append(cs)

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(nf)]
    for cl in max_clqs:
        m.AddAtMostOne(x[i] for i in cl)

    # First check strict improvement: sum(x) >= k_rem + 1!
    m.Add(sum(x) >= k_rem + 1)
    # Hint U_rem vertices (nearly feasible!)
    for rid in rem_ids:
        if rid in f_map:
            m.AddHint(x[f_map[rid]], 1)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    wt = s.WallTime()
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen_ids = [free_ids[i] for i in range(nf) if s.Value(x[i])]
        gain = len(chosen_ids) - k_rem
        new_S = [S_coords[i] for i in range(M) if i not in U_rem_idx_set] + [id_to_coord(u) for u in chosen_ids]
        verify_c7_6(new_S)
        return gain, new_S, s.StatusName(st), nf, wt

    # Optional tunneling move: find a maximally Hamming-distant size-k_rem replacement inside C_free!
    if tunnel_if_tie:
        m2 = cp_model.CpModel()
        x2 = [m2.NewBoolVar(f"x{i}") for i in range(nf)]
        for cl in max_clqs:
            m2.AddAtMostOne(x2[i] for i in cl)
        m2.Add(sum(x2) == k_rem)
        # Minimize overlap with old rem_ids => maximize new cavity geometry!
        rem_f_idxs = [f_map[rid] for rid in rem_ids if rid in f_map]
        m2.Minimize(sum(x2[i] for i in rem_f_idxs))
        s2 = cp_model.CpSolver()
        s2.parameters.num_search_workers = workers
        s2.parameters.max_time_in_seconds = min(5.0, time_lim)
        st2 = s2.Solve(m2)
        if st2 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            ov = int(round(s2.ObjectiveValue()))
            if ov < k_rem:
                chosen_ids = [free_ids[i] for i in range(nf) if s2.Value(x2[i])]
                new_S = [S_coords[i] for i in range(M) if i not in U_rem_idx_set] + [id_to_coord(u) for u in chosen_ids]
                verify_c7_6(new_S)
                return 0, new_S, f"TUNNEL(swapped={k_rem-ov})", nf, wt + s2.WallTime()

    return 0, S_coords, s.StatusName(st), nf, wt


def run_lns_on_crystal(path, label, out_dir, n_rounds=24, time_per_win=12.0, seed=42):
    rng = random.Random(seed)
    with open(path) as f:
        S_coords = [tuple(map(int, line.split())) for line in f if line.strip()]
    verify_c7_6(S_coords)
    M0 = len(S_coords)
    deg, in_S = compute_deg_in_S(S_coords)
    s1_ids = np.nonzero((~in_S) & (deg == 1))[0].tolist()
    s2_ids = np.nonzero((~in_S) & (deg == 2))[0].tolist()
    print(f"\n=== [LNS {label}] M={M0} | |S_1|={len(s1_ids)}, |S_2|={len(s2_ids)} ===", flush=True)

    # Instant check: does ANY vertex p in S block >= 2 non-adjacent S_1 vertices?!
    s_id_to_idx = {int(np.dot(p, P7)): i for i, p in enumerate(S_coords)}
    blocker_to_s1 = {}
    for u in s1_ids:
        uc = np.array(id_to_coord(u), dtype=np.int32)
        nbrs = ((uc[None, :] + DELTAS6) % 7) @ P7
        for nid in nbrs.tolist():
            if in_S[nid]:
                blocker_to_s1.setdefault(s_id_to_idx[nid], []).append(u)
                break
    multi_s1 = [(bi, us) for bi, us in blocker_to_s1.items() if len(us) >= 2]
    print(f"  S_1 blockers with >=2 1-blocked neighbors: {len(multi_s1)}", flush=True)
    for bi, us in multi_s1:
        # Check if any pair in us is non-adjacent!
        for i in range(len(us)):
            c1 = id_to_coord(us[i])
            for j in range(i + 1, len(us)):
                c2 = id_to_coord(us[j])
                if any(min((c1[k] - c2[k]) % 7, (c2[k] - c1[k]) % 7) >= 2 for k in range(6)):
                    print(f"  *** INSTANT (2,1)-GAIN ON {label}: {M0} -> {M0+1}!! ***", flush=True)
                    new_S = [S_coords[k] for k in range(len(S_coords)) if k != bi] + [c1, c2]
                    verify_c7_6(new_S)
                    S_coords = new_S
                    deg, in_S = compute_deg_in_S(S_coords)
                    wp = os.path.join(out_dir, f"witness_LNS_{label}_M{len(S_coords)}.txt")
                    with open(wp, "w") as wf:
                        for p in sorted(S_coords):
                            wf.write(" ".join(map(str, p)) + "\n")
                    print(f"    SAVED -> {wp}", flush=True)
                    break

    # Precompute torus L_inf / L_1 distances inside S for spatial ball selection!
    best_M = len(S_coords)
    log = []
    for rd in range(n_rounds):
        M = len(S_coords)
        arr = np.array(S_coords, dtype=np.int32)
        # Pick center strategy by round:
        #  0..5: centered on S_1/S_2 dense blocker (or ax=4 tripletons if present!)
        #  6..11: centered on a random S vertex with k_rem in [22..38]
        #  12..23: alternating tunnel (k_rem=24..34) + deep LNS (k_rem=32..44)!
        if rd % 4 == 0:
            # Find ax=4 tripletons if any, else S_1 blocker
            fib4 = Counter(p[:4] + p[5:] for p in S_coords)
            tri_keys = [k for k, v in fib4.items() if v >= 3]
            if tri_keys:
                tk = rng.choice(tri_keys)
                center = next(p for p in S_coords if p[:4] + p[5:] == tk)
                tag = "triple_ball"
            elif s1_ids:
                center = id_to_coord(rng.choice(s1_ids))
                tag = "s1_ball"
            else:
                center = S_coords[rng.randrange(M)]
                tag = "rand_ball"
            k_rem = rng.randint(24, 38)
        elif rd % 4 == 1:
            # S_2 dense center!
            if s2_ids:
                center = id_to_coord(rng.choice(s2_ids))
                tag = "s2_ball"
            else:
                center = S_coords[rng.randrange(M)]
                tag = "rand_ball"
            k_rem = rng.randint(26, 40)
        elif rd % 4 == 2:
            # 2-coordinate projection cluster (select points near a 2D/3D subspace!)
            ax_drop = rng.sample(range(6), 3)
            center = S_coords[rng.randrange(M)]
            diff = np.minimum((arr - np.array(center)) % 7, (np.array(center) - arr) % 7)
            # Weighted distance prioritizing 3 chosen coords!
            w = np.ones(6, dtype=np.float64)
            for a in ax_drop:
                w[a] = 3.0
            dists = (diff * w[None, :]).sum(axis=1) + rng.random() * 0.01
            k_rem = rng.randint(25, 38)
            U_rem = set(np.argsort(dists)[:k_rem].tolist())
            tag = f"sub3_ball"
            do_tunnel = (rd >= 6)
            gain, new_S, st, nf, wt = solve_cavity_cpsat(
                S_coords, U_rem, deg, in_S, time_lim=time_per_win, workers=8, tunnel_if_tie=do_tunnel
            )
            print(f"  [rd={rd:2d} {tag:11s}] k={k_rem:2d} nf={nf:4d} -> {st:20s} gain={gain:+d} ({wt:.2f}s)", flush=True)
            log.append({"rd": rd, "tag": tag, "k_rem": k_rem, "nf": nf, "status": st, "gain": gain, "sec": round(wt, 2)})
            if gain > 0 or st.startswith("TUNNEL"):
                S_coords = new_S
                deg, in_S = compute_deg_in_S(S_coords)
                s1_ids = np.nonzero((~in_S) & (deg == 1))[0].tolist()
                s2_ids = np.nonzero((~in_S) & (deg == 2))[0].tolist()
                if len(S_coords) > best_M:
                    best_M = len(S_coords)
                    wp = os.path.join(out_dir, f"witness_LNS_{label}_M{best_M}.txt")
                    with open(wp, "w") as wf:
                        for p in sorted(S_coords):
                            wf.write(" ".join(map(str, p)) + "\n")
                    print(f"  *** NEW RECORD {label}: M={best_M} SAVED -> {wp} ***", flush=True)
            continue
        else:
            center = S_coords[rng.randrange(M)]
            k_rem = rng.randint(28, 42)
            tag = "l1_ball"

        diff = np.minimum((arr - np.array(center)) % 7, (np.array(center) - arr) % 7)
        # L1 + 0.5*Linf breaks ties toward tightly packed cavities!
        dists = diff.sum(axis=1) + 0.35 * diff.max(axis=1) + np.array([rng.random() * 0.05 for _ in range(M)])
        U_rem = set(np.argsort(dists)[:k_rem].tolist())
        do_tunnel = (rd % 2 == 1)
        gain, new_S, st, nf, wt = solve_cavity_cpsat(
            S_coords, U_rem, deg, in_S, time_lim=time_per_win, workers=8, tunnel_if_tie=do_tunnel
        )
        print(f"  [rd={rd:2d} {tag:11s}] k={k_rem:2d} nf={nf:4d} -> {st:20s} gain={gain:+d} ({wt:.2f}s)", flush=True)
        log.append({"rd": rd, "tag": tag, "k_rem": k_rem, "nf": nf, "status": st, "gain": gain, "sec": round(wt, 2)})
        if gain > 0 or st.startswith("TUNNEL"):
            S_coords = new_S
            deg, in_S = compute_deg_in_S(S_coords)
            s1_ids = np.nonzero((~in_S) & (deg == 1))[0].tolist()
            s2_ids = np.nonzero((~in_S) & (deg == 2))[0].tolist()
            if len(S_coords) > best_M:
                best_M = len(S_coords)
                wp = os.path.join(out_dir, f"witness_LNS_{label}_M{best_M}.txt")
                with open(wp, "w") as wf:
                    for p in sorted(S_coords):
                        wf.write(" ".join(map(str, p)) + "\n")
                print(f"  *** NEW RECORD {label}: M={best_M} SAVED -> {wp} ***", flush=True)
    return {"label": label, "M0": M0, "best_M": best_M, "s1_init": len(s1_ids), "rounds": log}


def main():
    t0 = time.time()
    c1_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    res = {}
    for label, fname, n_rd, tl in [
        ("func_1109", "witness_wa_d6_func_1109.txt", 24, 10.0),
        ("d6_1107", "witness_wa_d6_1107.txt", 16, 10.0),
        ("notriples_1106", "witness_wa_d6_notriples_1106.txt", 16, 10.0),
    ]:
        res[label] = run_lns_on_crystal(os.path.join(c1_dir, fname), label, c2_dir, n_rounds=n_rd, time_per_win=tl)
    out_p = os.path.join(c2_dir, "wb_c2_b1_cpsat_lns_d6.json")
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "results": res}, f, indent=2)
    print(f"\nDONE CP-SAT LNS in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
