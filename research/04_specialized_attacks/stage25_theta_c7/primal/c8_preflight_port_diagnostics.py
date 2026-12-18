#!/usr/bin/env python3
"""
Cycle 8 Minute-1 Fast Diagnostic (Track 2 — primal-architect, <= 4T CPU, < 15s).
Measures exact H_6 / port-support structure, (1,1)-swap floppiness, bipartiteness,
odd-cycle excess |V_excess|, and self-shift FFT overlap geometry of ALL existing
non-baseR5 primal champions across d = 5, 6, 7:
  - d = 5: baseR5 (367, reference), det=382 H_6 champion (363+4), det=381 (366)
  - d = 6: chiral 1,118 champion (d6_chiral_1118_champion.json)
  - d = 7: chiral 3,674 champion (d7_chiral_3674_champion.json) & forged 3,682 (strike_c3_softwave_7d_out.json)
"""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
CERT_REC = 3.258840066218353

def decode_vids(vids, d):
    pows = [7**(d - 1 - c) for c in range(d)]
    arr = np.empty((len(vids), d), dtype=np.int8)
    rem = np.array(vids, dtype=np.int64)
    for c in range(d):
        arr[:, c] = (rem // pows[c]).astype(np.int8)
        rem %= pows[c]
    return arr

def analyze_h6_support_graph(name, atoms_dict, d):
    """Analyze exact graph H = union of H_6 atoms: |V|, |E|, #triangles, H\\E(H,V) bipartiteness, |V_excess|, clique LP."""
    sets = {k: set(map(tuple, np.asarray(atoms_dict[k], dtype=int).tolist())) for k in ("B", "N", "A", "D", "H", "V")}
    verts = sorted(set().union(*sets.values()))
    v2i = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    arr = np.array(verts, dtype=np.int8)
    diff = (arr[:, None, :] - arr[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    edges = np.argwhere(np.triu(adj, 1))
    # Count triangles
    tris = 0
    for u, v in edges:
        tris += int((adj[u] & adj[v])[v + 1:].sum())
    # Check H \ E(H, V) bipartiteness
    H_idx = [v2i[v] for v in sets["H"]]
    V_idx = [v2i[v] for v in sets["V"]]
    A_idx = [v2i[v] for v in sets["A"]]
    D_idx = [v2i[v] for v in sets["D"]]
    BN_idx = [v2i[v] for v in (sets["B"] - sets["N"])]
    NB_idx = [v2i[v] for v in (sets["N"] - sets["B"])]
    BiN_idx = [v2i[v] for v in (sets["B"] & sets["N"])]

    hv_edges = int(adj[np.ix_(H_idx, V_idx)].sum()) if H_idx and V_idx else 0
    RED = sorted(set(BN_idx) | set(H_idx) | set(V_idx))
    BLUE = sorted(set(NB_idx) | set(A_idx) | set(D_idx))
    adj_no_hv = adj.copy()
    for h in H_idx:
        for v in V_idx:
            adj_no_hv[h, v] = False
            adj_no_hv[v, h] = False
    red_e = int(adj_no_hv[np.ix_(RED, RED)].sum()) // 2 if RED else 0
    blue_e = int(adj_no_hv[np.ix_(BLUE, BLUE)].sum()) // 2 if BLUE else 0
    # Edge LP alpha*(H)
    M = lil_matrix((len(edges), n), dtype=float)
    for r, (u, v) in enumerate(edges):
        M[r, u] = 1.0; M[r, v] = 1.0
    sol = linprog(-np.ones(n), A_ub=M.tocsc(), b_ub=np.ones(len(edges)), bounds=(0, 1), method="highs")
    alpha_star = float(-sol.fun)
    alpha_I = len(sets["B"] | sets["H"])
    out = {
        "name": name, "d": d,
        "atom_sizes": {k: len(v) for k, v in sets.items()},
        "B_cap_N": len(BiN_idx),
        "V_total": n, "E_total": int(len(edges)), "triangles": tris,
        "hv_edges": hv_edges, "RED": len(RED), "BLUE": len(BLUE),
        "no_hv_bipartite": (red_e == 0 and blue_e == 0),
        "V_excess_bipartite": len(RED) - len(BLUE),
        "alpha_I": alpha_I,
        "alpha_star_edge_LP": round(alpha_star, 4),
        "excess_alpha_star": round(alpha_star - alpha_I, 4),
    }
    print(f"  [H_6 {name:16s} d={d}] |V|={n:4d}, |E|={len(edges):5d}, tri={tris}, H-V_e={hv_edges:2d}, "
          f"noHV_bip={out['no_hv_bipartite']}, RED={len(RED)}/BLUE={len(BLUE)}/iso={len(BiN_idx)}, "
          f"|V_exc|={out['V_excess_bipartite']:2d}, alpha*={alpha_star:.2f} (vs I={alpha_I}, +{alpha_star-alpha_I:.2f})", flush=True)
    return out

def analyze_crystal_floppiness_and_ports(name, coords, d):
    """
    Fast O(7^d) exact convolution diagnostic for any crystal S in C_7^d (d = 5, 6, 7):
      - Exact deg-1 boundary vertices V_1 = {v not in S : |N(v) cap S| == 1}
      - Exact floppy vertices of S: S_flop = {u in S : u has >= 1 deg-1 neighbor}
      - Maximum pairwise-disjoint 1-for-1 pocket swaps b_max (size of maximum independent set in V_1,
        and exact bipartite graph S_flop <-> V_1!)
      - Self-shift FFT max overlap (excluding shift 0) -> natural non-trivial port size b_shift = |S| - max_ov!
      - Check exact |W_B| = |V(C_7^d) \ N[B]| for the largest natural floppy split (B = S \ H, H = S_flop_indep)!
    """
    t0 = time.time()
    arr = np.asarray(coords, dtype=np.int8)
    M = len(arr)
    shape = (7,) * d
    occ = np.zeros(shape, dtype=np.uint8)
    occ[tuple(arr.T)] = 1

    # Closed neighborhood count via axis rolls (takes ~0.002s at d=5, 0.01s at d=6, 0.08s at d=7!)
    deg = occ.astype(np.int16)
    for ax in range(d):
        deg = deg + np.roll(deg, 1, axis=ax) + np.roll(deg, -1, axis=ax)
    # Check independence!
    conf = int((deg[occ == 1] > 1).sum())
    assert conf == 0, f"{name} has {conf} conflicts!"

    # Free vertices (deg == 0) and deg-1 boundary vertices (occ == 0 and deg == 1)
    n_free = int((deg == 0).sum())
    deg1_mask = (occ == 0) & (deg == 1)
    deg1_coords = np.argwhere(deg1_mask).astype(np.int8)
    n_deg1 = len(deg1_coords)

    # Map each deg-1 vertex to its UNIQUE neighbor in S via fast batched diff (if n_deg1 <= 15000)
    # Better: assign each vertex in S a unique ID 1..M, convolve ID grid with [1,1,1]^d!
    # For any vertex with deg == 1, the convolved ID sum IS the EXACT unique neighbor ID in S!!
    id_grid = np.zeros(shape, dtype=np.int32)
    id_grid[tuple(arr.T)] = np.arange(1, M + 1, dtype=np.int32)
    id_sum = id_grid.copy()
    for ax in range(d):
        id_sum = id_sum + np.roll(id_sum, 1, axis=ax) + np.roll(id_sum, -1, axis=ax)
    owner_ids = id_sum[deg1_mask] - 1  # 0..M-1 index in arr!
    uniq_owners, owner_cnts = np.unique(owner_ids, return_counts=True)
    n_floppy_S = len(uniq_owners)

    # Check if V_1 (or one deg-1 partner per floppy owner) forms a large independent set / H_6 seed!
    # Pick 1 representative deg-1 vertex per floppy owner (if n_floppy_S <= 2000), build induced graph on V_1_rep!
    # Wait: if we pick ALL floppy owners H = arr[uniq_owners] and their deg-1 partners V_cand = deg1_coords:
    # Check how many edges exist inside V_1_rep and how large an independent subset of V_1 exists!
    b_indep_v1 = 0
    v1_edges = 0
    if n_deg1 > 0 and n_deg1 <= 4000:
        d1 = deg1_coords
        # Check pairwise adjacency among deg1_coords
        diff = (d1[:, None, :] - d1[None, :, :]) % 7
        adj_v1 = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
        np.fill_diagonal(adj_v1, False)
        v1_edges = int(adj_v1.sum()) // 2
        # Greedy MIS on deg1_coords (also tracking how many distinct owners it uses -> pure simultaneous 1-for-1 swap!)
        alive = np.ones(n_deg1, dtype=bool)
        used_owners = set()
        picked = []
        while alive.any():
            idx = np.where(alive)[0]
            sdeg = adj_v1[np.ix_(idx, idx)].sum(axis=1)
            p = int(idx[int(np.argmin(sdeg))])
            picked.append(p)
            used_owners.add(int(owner_ids[p]))
            alive[p] = False
            alive[adj_v1[p]] = False
        b_indep_v1 = len(picked)
        n_simul_owners = len(used_owners)
    else:
        n_simul_owners = -1

    # Self-shift FFT overlap spectrum (exact in 0.01..0.15s!)
    F = np.fft.fftn(occ.astype(np.float64))
    ov = np.rint(np.fft.ifftn(F * np.conj(F)).real).astype(np.int32).reshape(-1)
    ov[0] = -1
    max_shift_ov = int(ov.max())
    b_min_shift = M - max_shift_ov
    # Also check top 5 distinct self-shift overlaps
    top_ovs = sorted(set(ov.tolist()), reverse=True)[:5]

    # Check natural 3-layer base H_3 = S u (S + s_1) u (S + s_2) for best self-shift s_1 (max_shift_ov)!
    #Wait: for s_1 with max_shift_ov, S_1 = S, S_2 = S + s_1 have symmetric diff b_min_shift!
    best_s1_id = int(np.argmax(ov))
    s1_vec = np.array([(best_s1_id // (7**(d - 1 - c))) % 7 for c in range(d)], dtype=np.int8)
    S2_coords = (arr + s1_vec) % 7
    occ2 = np.zeros(shape, dtype=np.uint8)
    occ2[tuple(S2_coords.T)] = 1
    # Check |U_forb| = |N[H] cap N[V]| for H = S \ S2, V = S2 \ S!
    H_mask = (occ == 1) & (occ2 == 0)
    V_mask = (occ2 == 1) & (occ == 0)
    nbH = H_mask.copy()
    nbV = V_mask.copy()
    for ax in range(d):
        nbH = nbH | np.roll(nbH, 1, axis=ax) | np.roll(nbH, -1, axis=ax)
        nbV = nbV | np.roll(nbV, 1, axis=ax) | np.roll(nbV, -1, axis=ax)
    U_forb_shift = int((nbH & nbV).sum())

    # Also check deg-2 count (vertices blocked by exactly 2 points of S -> 2-layer interstitial candidates!)
    n_deg2 = int(((occ == 0) & (deg == 2)).sum())
    # Exact rate of M
    rate = M ** (1.0 / d)
    out = {
        "name": name, "d": d, "M": M, "rate": round(rate, 8),
        "n_free": n_free, "n_deg1": n_deg1, "n_floppy_S": n_floppy_S,
        "v1_edges": v1_edges, "b_indep_v1": b_indep_v1, "n_simul_owners": n_simul_owners,
        "n_deg2": n_deg2, "max_shift_ov": max_shift_ov, "b_min_shift": b_min_shift,
        "top_shift_ovs": top_ovs, "U_forb_min_shift": U_forb_shift,
        "U_forb_frac": round(U_forb_shift / (7**d), 4),
        "elapsed_s": round(time.time() - t0, 3),
    }
    print(f"  [Crys {name:16s} d={d}] |S|={M:4d} (r={rate:.6f}), free={n_free}, deg1={n_deg1:4d} "
          f"(floppy_S={n_floppy_S:4d}, indep_V1={b_indep_v1:4d}, sim_own={n_simul_owners:4d}), deg2={n_deg2:5d}, "
          f"max_sh_ov={max_shift_ov:4d} (b_sh={b_min_shift:4d}, |U_sh|={U_forb_shift} [{100*U_forb_shift/(7**d):.1f}%])", flush=True)
    return out

def main():
    t0 = time.time()
    print("=" * 100, flush=True)
    print("CYCLE 8 PRE-FLIGHT DIAGNOSTICS: Port Structure, Floppiness & Odd-Cycle Excess (d = 5, 6, 7)", flush=True)
    print("=" * 100, flush=True)

    # 1. Exact H_6 support graph anatomy on d=5 baseR5, d=5 det382, and d=3/4/5/6 H_6 champions in primal/
    print("\n--- Part 1: Exact H_6 Support Graph Anatomy & Odd-Cycle Excess |V_excess| ---", flush=True)
    res_base = parse_tandon_baseR5()
    h6_reports = []
    h6_reports.append(analyze_h6_support_graph("baseR5", res_base, 5))

    c3_nb = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    if "atoms" in c3_nb:
        h6_reports.append(analyze_h6_support_graph("c3_det382", c3_nb["atoms"], 5))
    else:
        # Check h6_d5_nonbase_champion.json
        nb_alt = json.load(open(f"{PRIMAL_DIR}/h6_d5_nonbase_champion.json"))
        if "atoms" in nb_alt:
            h6_reports.append(analyze_h6_support_graph("nb_d5_alt", nb_alt["atoms"], 5))
        print("  (c3_det382 keys:", list(c3_nb.keys()), ")", flush=True)

    b1g = json.load(open(f"{PRIMAL_DIR}/h6_d5_b1gold_champion.json"))
    if "atoms" in b1g:
        h6_reports.append(analyze_h6_support_graph("b1gold_d5", b1g["atoms"], 5))

    # Also check h6_d3_champion & h6_d4_champion!
    for fn, d_h in [("h6_d3_champion.json", 3), ("h6_d4_champion.json", 4)]:
        p = f"{PRIMAL_DIR}/{fn}"
        if os.path.exists(p):
            obj = json.load(open(p))
            if "ports" in obj and all(k in obj["ports"] for k in ("B","N","A","D","H","V")):
                h6_reports.append(analyze_h6_support_graph(fn[:-5], obj["ports"], d_h))

    # 2. Exact crystal floppiness, deg-1/deg-2 boundary pockets, and self-shift port geometry across d = 5, 6, 7!
    print("\n--- Part 2: Crystal Floppiness, Pocket Swaps & Shift-Port Geometry (d = 5, 6, 7) ---", flush=True)
    crys_reports = []
    # d=5 baseR5 (367)
    base_BH = np.vstack([res_base["B"], res_base["H"]])
    crys_reports.append(analyze_crystal_floppiness_and_ports("baseR5_367", base_BH, 5))
    # d=5 det381 (366)
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    crys_reports.append(analyze_crystal_floppiness_and_ports("det381_366", d381["best_crystal_vertices"], 5))
    # d=6 chiral 1,118
    d6_1118 = json.load(open(f"{PRIMAL_DIR}/d6_chiral_1118_champion.json"))
    crys_reports.append(analyze_crystal_floppiness_and_ports("d6_chiral_1118", d6_1118["vertices"], 6))
    # d=6 ball_lns_deep_champion (check size!)
    d6_ball = json.load(open(f"{PRIMAL_DIR}/d6_ball_lns_deep_champion.json"))
    crys_reports.append(analyze_crystal_floppiness_and_ports(f"d6_ball_{len(d6_ball['vertices'])}", d6_ball["vertices"], 6))
    # d=7 chiral 3,674
    d7_3674 = json.load(open(f"{PRIMAL_DIR}/d7_chiral_3674_champion.json"))
    crys_reports.append(analyze_crystal_floppiness_and_ports("d7_chiral_3674", d7_3674["vertices"], 7))
    # d=7 forged 3,682
    d7_3682 = json.load(open(f"{PRIMAL_DIR}/strike_c3_softwave_7d_out.json"))
    crys_reports.append(analyze_crystal_floppiness_and_ports("d7_forged_3682", decode_vids(d7_3682["vertices"], 7), 7))

    out = {
        "elapsed_sec": round(time.time() - t0, 3),
        "h6_support_reports": h6_reports,
        "crystal_port_reports": crys_reports,
    }
    with open(f"{PRIMAL_DIR}/c8_preflight_port_diagnostics_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved c8_preflight_port_diagnostics_out.json in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
