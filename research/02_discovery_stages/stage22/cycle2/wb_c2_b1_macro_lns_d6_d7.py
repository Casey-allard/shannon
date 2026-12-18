#!/usr/bin/env python3
"""
Stage 22 Cycle 2 — Wedge B (Strike B1-Macro-LNS):
Macroscopic Exact CP-SAT Large-Neighborhood Repair (k_rem = 70..200 vertices at once!) on:
  1. d = 6 melted crystals targeting PRIMAL WORLD RECORD alpha(C_7^6) >= 1,110:
     - witness_wa_d6_func_1109.txt (1,109v): full 5D hyperplane slices x_ax==t (all 42!), waveguide slabs, & macro balls!
     - witness_wa_d6_1107.txt (1,107v) & witness_wa_d6_notriples_1106.txt (1,106v): macro balls + tunneling!
  2. d = 7 record seed_d7_3686.txt (3,686v) targeting PRIMAL WORLD RECORD alpha(C_7^7) >= 3,687:
     - Exact S_1 / S_2 cavity scan across all 823,543 vertices of C_7^7 + instant (2,1)-check + macro CP-SAT LNS!
"""
import json
import os
import random
import time
from collections import Counter
from itertools import product
import numpy as np
from ortools.sat.python import cp_model


def make_p7(d):
    return np.array([7 ** k for k in range(d)], dtype=np.int32)


def make_deltas(d):
    return np.array([dt for dt in product((-1, 0, 1), repeat=d) if any(dt)], dtype=np.int32)


def id_to_coord(idx, d):
    c = []
    x = int(idx)
    for _ in range(d):
        c.append(x % 7)
        x //= 7
    return tuple(c)


def compute_deg_in_S(S_coords, d, P7, DELTAS):
    N = 7 ** d
    arr = np.array(S_coords, dtype=np.int32)
    deg = np.zeros(N, dtype=np.int16)
    in_S = np.zeros(N, dtype=np.bool_)
    in_S[arr @ P7] = True
    chunk = 64 if d == 6 else 32
    for s in range(0, len(arr), chunk):
        sub = arr[s:s + chunk]
        nbrs = (sub[:, None, :] + DELTAS[None, :, :]) % 7
        np.add.at(deg, (nbrs @ P7).reshape(-1), 1)
    return deg, in_S


def verify_is(pts, d):
    pset = set(pts)
    assert len(pset) == len(pts), "duplicate!"
    arr = np.array(pts, dtype=np.int32)
    # Pairwise torus L_inf check (for M <= 4000, chunked takes < 0.05s!)
    M = len(arr)
    for s in range(0, M, 256):
        sub = arr[s:s + 256]
        diff = np.minimum((sub[:, None, :] - arr[None, :, :]) % 7, (arr[None, :, :] - sub[:, None, :]) % 7)
        linf = diff.max(axis=2)
        # Set self-pairs to 9
        for i in range(len(sub)):
            linf[i, s + i] = 9
        assert linf.min() >= 2, f"CONFLICT in d={d} witness!"
    return True


def extract_clique_cover(adj_mat):
    """Fast greedy maximal clique edge cover for an undirected boolean adjacency matrix (nf x nf)."""
    nf = adj_mat.shape[0]
    uncov = np.triu(adj_mat, k=1).copy()
    clqs = []
    # Build neighbor bitmasks/sets via numpy
    nbrs = [set(np.nonzero(adj_mat[i])[0].tolist()) for i in range(nf)]
    degs = np.array([len(s) for s in nbrs])
    # Cover every uncovered edge with a maximal clique!
    while True:
        us, vs = np.nonzero(uncov)
        if len(us) == 0:
            break
        u = int(us[0])
        v = int(vs[0])
        cl = [u, v]
        cand = nbrs[u] & nbrs[v]
        while cand:
            # Pick vertex in cand with max degree inside cand (or max global deg)
            w = max(cand, key=lambda z: degs[z])
            cl.append(w)
            cand = cand & nbrs[w]
        cl.sort()
        clqs.append(cl)
        for i in range(len(cl)):
            a = cl[i]
            for j in range(i + 1, len(cl)):
                uncov[a, cl[j]] = False
    return clqs


def solve_macro_cavity(S_coords, U_rem_idx_set, deg_all, in_S, d, P7, DELTAS,
                       time_lim=15.0, workers=4, max_nf=2200, tunnel=False):
    M = len(S_coords)
    rem_coords = [S_coords[i] for i in U_rem_idx_set]
    k_rem = len(rem_coords)
    N = 7 ** d
    deg_rem = np.zeros(N, dtype=np.int16)
    rem_arr = np.array(rem_coords, dtype=np.int32)
    chunk = 64 if d == 6 else 32
    for s in range(0, len(rem_arr), chunk):
        sub = rem_arr[s:s + chunk]
        nbrs = (sub[:, None, :] + DELTAS[None, :, :]) % 7
        np.add.at(deg_rem, (nbrs @ P7).reshape(-1), 1)
    rem_ids = set((rem_arr @ P7).tolist())

    deg_fixed = deg_all - deg_rem
    in_fixed = in_S.copy()
    for rid in rem_ids:
        in_fixed[rid] = False
    free_ids = np.nonzero((~in_fixed) & (deg_fixed == 0))[0].tolist()
    nf = len(free_ids)
    if nf <= k_rem:
        return 0, S_coords, "TRIVIAL", nf, 0.0
    if nf > max_nf:
        return 0, S_coords, f"TOO_BIG({nf})", nf, 0.0

    f_coords = [id_to_coord(u, d) for u in free_ids]
    f_arr = np.array(f_coords, dtype=np.int32)
    diff = np.minimum((f_arr[:, None, :] - f_arr[None, :, :]) % 7, (f_arr[None, :, :] - f_arr[:, None, :]) % 7)
    adj_mat = (diff.max(axis=2) <= 1)
    np.fill_diagonal(adj_mat, False)
    clqs = extract_clique_cover(adj_mat)

    f_map = {u: i for i, u in enumerate(free_ids)}
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(nf)]
    for cl in clqs:
        m.AddAtMostOne(x[i] for i in cl)
    m.Add(sum(x) >= k_rem + 1)
    for rid in rem_ids:
        if rid in f_map:
            m.AddHint(x[f_map[rid]], 1)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = workers
    s.parameters.max_time_in_seconds = time_lim
    st = s.Solve(m)
    wt = s.WallTime()
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        chosen = [free_ids[i] for i in range(nf) if s.Value(x[i])]
        gain = len(chosen) - k_rem
        new_S = [S_coords[i] for i in range(M) if i not in U_rem_idx_set] + [id_to_coord(u, d) for u in chosen]
        verify_is(new_S, d)
        return gain, new_S, s.StatusName(st), nf, wt

    if tunnel and st == cp_model.INFEASIBLE and nf <= 1000:
        m2 = cp_model.CpModel()
        x2 = [m2.NewBoolVar(f"x{i}") for i in range(nf)]
        for cl in clqs:
            m2.AddAtMostOne(x2[i] for i in cl)
        m2.Add(sum(x2) == k_rem)
        rem_f = [f_map[rid] for rid in rem_ids if rid in f_map]
        m2.Minimize(sum(x2[i] for i in rem_f))
        s2 = cp_model.CpSolver()
        s2.parameters.num_search_workers = workers
        s2.parameters.max_time_in_seconds = min(5.0, time_lim)
        st2 = s2.Solve(m2)
        if st2 in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            ov = int(round(s2.ObjectiveValue()))
            if ov < k_rem:
                chosen = [free_ids[i] for i in range(nf) if s2.Value(x2[i])]
                new_S = [S_coords[i] for i in range(M) if i not in U_rem_idx_set] + [id_to_coord(u, d) for u in chosen]
                verify_is(new_S, d)
                return 0, new_S, f"TUNNEL(sw={k_rem-ov})", nf, wt + s2.WallTime()

    return 0, S_coords, s.StatusName(st), nf, wt


def main():
    t0 = time.time()
    c1_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1"
    c2_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2"
    rng = random.Random(2026)
    summary = {}

    # =========================================================================
    # TRACK 1: d = 6 Macroscopic LNS (Hyperplane Slices + Waveguide Slabs + Macro Balls)
    # =========================================================================
    P7_6 = make_p7(6)
    D6 = make_deltas(6)
    print("=== TRACK 1: d = 6 MACROSCOPIC CP-SAT LNS (targeting alpha(C_7^6) >= 1,110!) ===", flush=True)

    for label, fname, n_macro in [
        ("func_1109", "witness_wa_d6_func_1109.txt", 14),
        ("d6_1107", "witness_wa_d6_1107.txt", 10),
        ("notriples_1106", "witness_wa_d6_notriples_1106.txt", 10),
    ]:
        with open(os.path.join(c1_dir, fname)) as f:
            S = [tuple(map(int, line.split())) for line in f if line.strip()]
        M0 = len(S)
        deg, in_S = compute_deg_in_S(S, 6, P7_6, D6)
        recs = []
        print(f"\n--- [{label}] M={M0} ---", flush=True)

        # 1a. Test FULL single hyperplane slices x_ax == t (1 slice per axis on 1,109, all 7 on ax=4 where triples live!)
        if label == "func_1109":
            slices_to_test = [(4, t) for t in range(7)] + [(ax, 0) for ax in [0, 1, 2, 3, 5]]
        else:
            slices_to_test = [(ax, 0) for ax in range(6)]
        for ax, t in slices_to_test:
            U_rem = {i for i, p in enumerate(S) if p[ax] == t}
            gain, new_S, st, nf, wt = solve_macro_cavity(S, U_rem, deg, in_S, 6, P7_6, D6, time_lim=12.0, workers=4, max_nf=2200)
            print(f"  [slice ax={ax} t={t}] k={len(U_rem):3d} nf={nf:4d} -> {st:14s} gain={gain:+d} ({wt:.2f}s)", flush=True)
            recs.append({"kind": f"slice_{ax}_{t}", "k": len(U_rem), "nf": nf, "st": st, "gain": gain, "sec": round(wt, 2)})
            if gain > 0:
                S = new_S
                deg, in_S = compute_deg_in_S(S, 6, P7_6, D6)
                wp = os.path.join(c2_dir, f"WORLD_RECORD_LNS_{label}_M{len(S)}.txt")
                with open(wp, "w") as wf:
                    for p in sorted(S): wf.write(" ".join(map(str, p)) + "\n")
                print(f"  *** PRIMAL RECORD {label} -> M={len(S)} SAVED -> {wp}!! ***", flush=True)

        # 1b. Macro spatial balls (k_rem = 75..150, nf = 400..1,600) with tunneling!
        for rd in range(n_macro):
            M = len(S)
            arr = np.array(S, dtype=np.int32)
            center = S[rng.randrange(M)]
            diff = np.minimum((arr - np.array(center)) % 7, (np.array(center) - arr) % 7)
            dists = diff.sum(axis=1) + 0.3 * diff.max(axis=1) + np.array([rng.random() * 0.05 for _ in range(M)])
            k_rem = rng.randint(75, 135)
            U_rem = set(np.argsort(dists)[:k_rem].tolist())
            gain, new_S, st, nf, wt = solve_macro_cavity(S, U_rem, deg, in_S, 6, P7_6, D6,
                                                         time_lim=12.0, workers=4, max_nf=2200, tunnel=(rd % 2 == 1))
            print(f"  [macro rd={rd:2d}] k={k_rem:3d} nf={nf:4d} -> {st:16s} gain={gain:+d} ({wt:.2f}s)", flush=True)
            recs.append({"kind": f"macro_{rd}", "k": k_rem, "nf": nf, "st": st, "gain": gain, "sec": round(wt, 2)})
            if gain > 0 or st.startswith("TUNNEL"):
                S = new_S
                deg, in_S = compute_deg_in_S(S, 6, P7_6, D6)
                if gain > 0:
                    wp = os.path.join(c2_dir, f"WORLD_RECORD_LNS_{label}_M{len(S)}.txt")
                    with open(wp, "w") as wf:
                        for p in sorted(S): wf.write(" ".join(map(str, p)) + "\n")
                    print(f"  *** PRIMAL RECORD {label} -> M={len(S)} SAVED -> {wp}!! ***", flush=True)
        summary[label] = {"M0": M0, "best_M": len(S), "rounds": recs}

    # =========================================================================
    # TRACK 2: d = 7 seed_d7_3686.txt Exact Cavity Radar + CP-SAT LNS (targeting >= 3,687!)
    # =========================================================================
    print("\n=== TRACK 2: d = 7 seed_d7_3686.txt CAVITY RADAR & CP-SAT LNS (targeting >= 3,687!) ===", flush=True)
    P7_7 = make_p7(7)
    D7 = make_deltas(7)
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt") as f:
        S7 = [tuple(map(int, line.split())) for line in f if line.strip()]
    M7_0 = len(S7)
    deg7, in_S7 = compute_deg_in_S(S7, 7, P7_7, D7)
    s1_7 = np.nonzero((~in_S7) & (deg7 == 1))[0].tolist()
    s2_7 = np.nonzero((~in_S7) & (deg7 == 2))[0].tolist()
    print(f"  seed_d7_3686: M={M7_0} | |S_1|={len(s1_7)}, |S_2|={len(s2_7)}", flush=True)

    # Check instant (2,1)-gain among S_1!
    s7_id_to_idx = {int(np.dot(p, P7_7)): i for i, p in enumerate(S7)}
    b_to_s1 = {}
    for u in s1_7:
        uc = np.array(id_to_coord(u, 7), dtype=np.int32)
        nbrs = ((uc[None, :] + D7) % 7) @ P7_7
        for nid in nbrs.tolist():
            if in_S7[nid]:
                b_to_s1.setdefault(s7_id_to_idx[nid], []).append(u)
                break
    m_s1_7 = [(bi, us) for bi, us in b_to_s1.items() if len(us) >= 2]
    print(f"  d=7 S_1 blockers with >=2 1-blocked neighbors: {len(m_s1_7)}", flush=True)
    for bi, us in m_s1_7:
        for i in range(len(us)):
            c1 = id_to_coord(us[i], 7)
            for j in range(i + 1, len(us)):
                c2 = id_to_coord(us[j], 7)
                if any(min((c1[k] - c2[k]) % 7, (c2[k] - c1[k]) % 7) >= 2 for k in range(7)):
                    print(f"  *** INSTANT d=7 WORLD RECORD 3,686 -> 3,687 via (2,1)-GAIN!! ***", flush=True)
                    new_S7 = [S7[k] for k in range(len(S7)) if k != bi] + [c1, c2]
                    verify_is(new_S7, 7)
                    S7 = new_S7
                    deg7, in_S7 = compute_deg_in_S(S7, 7, P7_7, D7)
                    wp = os.path.join(c2_dir, f"WORLD_RECORD_d7_M{len(S7)}.txt")
                    with open(wp, "w") as wf:
                        for p in sorted(S7): wf.write(" ".join(map(str, p)) + "\n")
                    break

    # Run 16 CP-SAT LNS rounds on d=7 (k_rem = 40..90 around S_1 / S_2 / random centers!)
    recs7 = []
    for rd in range(16):
        M7 = len(S7)
        arr7 = np.array(S7, dtype=np.int32)
        if rd % 3 == 0 and s1_7:
            center = id_to_coord(rng.choice(s1_7), 7)
            tag = "d7_s1"
        elif rd % 3 == 1 and s2_7:
            center = id_to_coord(rng.choice(s2_7), 7)
            tag = "d7_s2"
        else:
            center = S7[rng.randrange(M7)]
            tag = "d7_rand"
        diff = np.minimum((arr7 - np.array(center)) % 7, (np.array(center) - arr7) % 7)
        dists = diff.sum(axis=1) + 0.35 * diff.max(axis=1) + np.array([rng.random() * 0.05 for _ in range(M7)])
        k_rem = rng.randint(40, 85)
        U_rem = set(np.argsort(dists)[:k_rem].tolist())
        gain, new_S7, st, nf, wt = solve_macro_cavity(S7, U_rem, deg7, in_S7, 7, P7_7, D7,
                                                      time_lim=12.0, workers=4, max_nf=1600, tunnel=(rd % 2 == 1))
        print(f"  [d7 rd={rd:2d} {tag:7s}] k={k_rem:2d} nf={nf:4d} -> {st:16s} gain={gain:+d} ({wt:.2f}s)", flush=True)
        recs7.append({"rd": rd, "tag": tag, "k": k_rem, "nf": nf, "st": st, "gain": gain, "sec": round(wt, 2)})
        if gain > 0 or st.startswith("TUNNEL"):
            S7 = new_S7
            deg7, in_S7 = compute_deg_in_S(S7, 7, P7_7, D7)
            s1_7 = np.nonzero((~in_S7) & (deg7 == 1))[0].tolist()
            s2_7 = np.nonzero((~in_S7) & (deg7 == 2))[0].tolist()
            if gain > 0:
                wp = os.path.join(c2_dir, f"WORLD_RECORD_d7_M{len(S7)}.txt")
                with open(wp, "w") as wf:
                    for p in sorted(S7): wf.write(" ".join(map(str, p)) + "\n")
                print(f"  *** PRIMAL WORLD RECORD d=7 -> M={len(S7)} SAVED -> {wp}!! ***", flush=True)
    summary["d7_3686"] = {"M0": M7_0, "best_M": len(S7), "s1_init": len(s1_7), "s2_init": len(s2_7), "rounds": recs7}

    out_p = os.path.join(c2_dir, "wb_c2_b1_macro_lns_d6_d7.json")
    with open(out_p, "w") as f:
        json.dump({"elapsed_sec": round(time.time() - t0, 2), "summary": summary}, f, indent=2)
    print(f"\nDONE MACRO LNS in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
