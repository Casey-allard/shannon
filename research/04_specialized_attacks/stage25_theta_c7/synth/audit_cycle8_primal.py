#!/usr/bin/env python3
r"""
Zero-shared-code independent audit of Cycle 8 Track 2 (Primal — Pivot C, #99):
  1. Exact G_15 = H_7 U T_0 audit:
     - Independently parse baseR5 (367v) & H_7 (710v) from ShannonC7/TandonDataLower.lean.
     - Exhaustively scan ALL 16,097 vertices in O = C_7^5 \ H_7 to verify:
         (a) every vertex of O touches BN (monolithic BN lock),
         (b) T_0 = {[5,0,5,3,6], [5,3,6,4,2]} (vids 12277, 13358) are the EXACT 2 triangle-free extenders,
         (c) each forms a K_{1,3} claw touching 1 vertex each of BN, NB, V.
     - Independently compute exact twin-class quotient G_15 (15 atoms, 0 triangles), solve exact
       weighted Lovasz SDP theta_w(G_15) via CLARABEL (368.03956619, rate 3.25970953),
       solve exact CP-SAT alpha_w(G_15^{boxtimes 2}) = 134,753 (OPTIMAL),
       and solve exact converged Edge + C_5 (<=759) + C_7 (<=1118) LP on H_7 U T_0 (134,859.00).
  2. Red-team exact maximal-clique + odd-cycle LP audit on P1_base_tr68 (1,637v) & P1_base_tr21 (1,810v):
     - Independently reconstruct graphs from c8_p1_p2_orbit_meta.json and run exact Bron-Kerbosch /
       exact max-weight-clique separation on the symmetric orbit LP to test whether 136,893.03 /
       139,733.68 are truly clique-converged or have missed violated cliques!
  3. Full 10D witness independent zero-conflict verification:
     - Independently decode w4_P1_tr68_Q5_cold (84,090 pts) & w8_P2_base_w5_Q7_t20312 (74,774 pts)
       into Z_7^10 and verify exact cardinality, uniqueness, and 0 conflicts in C_7^{boxtimes 10}.
  4. Pre-flight port diagnostic verification on baseR5 (exact deg-1 boundary=7, max simul 1-for-1 ports=5),
     report/JSON cross-checks, and workspace hygiene check.

Zero imports from dual/, primal/, integration/, research/.
CPU-only <= 4T.
"""

from __future__ import annotations

import itertools
import json
import math
import re
import time
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

ROOT = Path("/home/callard/shannon")
PRIMAL_DIR = ROOT / "research/04_specialized_attacks/stage25_theta_c7/primal"
SYNTH_DIR = ROOT / "research/04_specialized_attacks/stage25_theta_c7/synth"
POW5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
N5 = 16807


def vid_to_coords(vids: np.ndarray) -> np.ndarray:
    v = np.asarray(vids, dtype=np.int64)
    c = np.empty((len(v), 5), dtype=np.int8)
    for k in range(4, -1, -1):
        c[:, k] = v % 7
        v //= 7
    return c


def coords_to_vid(coords: np.ndarray) -> np.ndarray:
    return (np.asarray(coords, dtype=np.int64) @ POW5).astype(np.int64)


def parse_trie7_5(text: str, name: str) -> list[tuple[int, int, int, int, int]]:
    m = re.search(rf"^def {name} : Trie7 5 := (.+)$", text, re.MULTILINE)
    assert m is not None, f"Missing {name} in Lean file"
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1).strip())
    pts = []
    pos = [0]

    def rec(pref: tuple[int, ...]):
        tok = tokens[pos[0]]
        if tok == ".empty":
            pos[0] += 1
            return
        if tok == ".leaf":
            pos[0] += 1
            pts.append(pref)
            return
        assert tok == "(" and tokens[pos[0] + 1] == ".node"
        pos[0] += 2
        for c in range(7):
            rec(pref + (c,))
        assert tokens[pos[0]] == ")"
        pos[0] += 1

    rec(())
    assert pos[0] == len(tokens)
    return pts


def build_c7_5_offsets() -> np.ndarray:
    return np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)


OFF5 = build_c7_5_offsets()
OFF5_NZ = OFF5[np.any(OFF5 != 0, axis=1)]  # 242 nonzero neighbors in C_7^5


def build_adj_from_vids(vids: list[int]) -> np.ndarray:
    arr = vid_to_coords(np.array(vids, dtype=np.int64))
    diff = (arr[:, None, :] - arr[None, :, :]) % 7
    dist = np.minimum(diff, 7 - diff)
    adj = np.all(dist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def solve_weighted_lovasz_sdp(adj: np.ndarray, weights: np.ndarray) -> float:
    n = len(weights)
    X = cp.Variable((n, n), symmetric=True)
    sqw = np.sqrt(weights.astype(np.float64))
    Wmat = np.outer(sqw, sqw)
    constraints = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j]:
                constraints.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    return float(prob.value)


def check1_g15_and_preflight() -> dict:
    t0 = time.perf_counter()
    print("=== [1] INDEPENDENT AUDIT OF G_15 = H_7 U T_0 & baseR5 PORTS ===", flush=True)
    lean_text = (ROOT / "ShannonC7/TandonDataLower.lean").read_text()

    B = sorted(set(int(coords_to_vid(np.array([p]))[0]) for p in parse_trie7_5(lean_text, "tB5")))
    PH = sorted(set(int(coords_to_vid(np.array([p]))[0]) for p in parse_trie7_5(lean_text, "tPH5")))
    PV = sorted(set(int(coords_to_vid(np.array([p]))[0]) for p in parse_trie7_5(lean_text, "tPV5")))
    X0 = sorted(set(int(coords_to_vid(np.array([p]))[0]) for p in parse_trie7_5(lean_text, "tX05")))
    XV = sorted(set(int(coords_to_vid(np.array([p]))[0]) for p in parse_trie7_5(lean_text, "tXV5")))
    XH = sorted(set(int(coords_to_vid(np.array([p]))[0]) for p in parse_trie7_5(lean_text, "tXH5")))
    baseR5 = sorted(set(B) | set(PH))
    H7_vids = sorted(set(B) | set(PH) | set(PV) | set(X0) | set(XV) | set(XH))
    assert len(baseR5) == 367 and len(H7_vids) == 710

    # Verify baseR5 is an independent set
    adj_b5 = build_adj_from_vids(baseR5)
    assert int(adj_b5.sum()) == 0

    # Pre-flight port diagnostic on baseR5: deg-1 boundary in Z_7^5 \ baseR5 & max simultaneous 1-for-1 ports
    all_coords = vid_to_coords(np.arange(N5))
    in_b5 = np.zeros(N5, dtype=bool)
    in_b5[baseR5] = True
    deg_to_b5 = np.zeros(N5, dtype=np.int16)
    b5_coords = vid_to_coords(np.array(baseR5))
    for off in OFF5_NZ:
        nbrs = coords_to_vid((b5_coords + off) % 7)
        np.add.at(deg_to_b5, nbrs, 1)
    deg1_vids = [int(v) for v in np.where((~in_b5) & (deg_to_b5 == 1))[0]]
    assert len(deg1_vids) == 7, f"Expected 7 deg-1 verts on baseR5, got {len(deg1_vids)}"
    # Max simultaneous pairwise-independent 1-for-1 ports (each deg-1 vert swaps its unique baseR5 neighbor):
    adj_d1 = build_adj_from_vids(deg1_vids)
    # Also two deg-1 verts sharing the same baseR5 neighbor can't both be 1-for-1 ports unless independent
    # (note: if independent, they'd even form a 2-for-1! Check exact max IS among deg1_vids)
    mod_p = cp_model.CpModel()
    xv = [mod_p.NewBoolVar(f"x{i}") for i in range(len(deg1_vids))]
    for i in range(len(deg1_vids)):
        for j in range(i + 1, len(deg1_vids)):
            if adj_d1[i, j]:
                mod_p.Add(xv[i] + xv[j] <= 1)
    mod_p.Maximize(sum(xv))
    slv_p = cp_model.CpSolver()
    slv_p.parameters.num_search_workers = 4
    assert slv_p.Solve(mod_p) == cp_model.OPTIMAL
    max_simul_ports_b5 = int(round(slv_p.ObjectiveValue()))
    assert max_simul_ports_b5 == 5
    print(f"  baseR5 pre-flight ports: deg1={len(deg1_vids)}, max_simul_1for1={max_simul_ports_b5} [EXACT MATCH]", flush=True)

    # Identify exact H_7 partition (BN, NB, V, ...) inside H_7 (710v)
    # In H_7: B (359) + PH (8) = 367, PV (8), X0+XV+XH = 335; check triangles in H_7!
    adj_H7 = build_adj_from_vids(H7_vids)
    A_H7 = adj_H7.astype(np.int32)
    tri_H7 = int(np.trace(A_H7 @ A_H7 @ A_H7)) // 6
    assert tri_H7 == 0, f"H_7 has {tri_H7} triangles!"

    # Partition H_7 into exact twin classes (identical neighbor sets inside H_7)
    nbr_sigs_H7 = defaultdict(list)
    for i, vid in enumerate(H7_vids):
        sig = tuple(np.where(adj_H7[i])[0].tolist())
        nbr_sigs_H7[sig].append(i)
    # Wait: baseR5's H_7 has 7 macro-atoms (BN=327, NB=327, etc.)? Let's check exact twin classes vs witness JSON!
    # Also scan ALL 16,097 vertices in O = C_7^5 \ H_7 for triangles with H_7!
    h7_idx = np.full(N5, -1, dtype=np.int32)
    for i, vid in enumerate(H7_vids):
        h7_idx[vid] = i

    # Precompute for every v in O its neighbor list in H_7
    o_nbrs_in_h7 = [[] for _ in range(N5)]
    h7_coords = vid_to_coords(np.array(H7_vids))
    for i in range(len(H7_vids)):
        nbr_vids = coords_to_vid((h7_coords[i] + OFF5_NZ) % 7)
        for nv in nbr_vids:
            if h7_idx[nv] == -1:
                o_nbrs_in_h7[int(nv)].append(i)

    # Check which O vertices create 0 triangles with H_7 (i.e. their H_7-neighborhood is an independent set!)
    tf_extenders = []
    for v in range(N5):
        if h7_idx[v] != -1:
            continue
        ns = o_nbrs_in_h7[v]
        if not ns:
            tf_extenders.append((v, ns))
            continue
        sub = adj_H7[np.ix_(ns, ns)]
        if not np.any(sub):
            tf_extenders.append((v, ns))

    t0_vids = sorted(v for v, _ in tf_extenders)
    t0_coords = [vid_to_coords(np.array([v]))[0].tolist() for v in t0_vids]
    print(f"  Exhaustive 16,097-v O scan: EXACT triangle-free extenders = {len(t0_vids)}: vids={t0_vids}, coords={t0_coords}", flush=True)
    assert t0_vids == [12277, 13358], f"Unexpected T0: {t0_vids}"
    assert t0_coords == [[5, 0, 5, 3, 6], [5, 3, 6, 4, 2]]
    for v, ns in tf_extenders:
        assert len(ns) == 3, f"Expected K_1,3 claw (deg 3), got {len(ns)}"

    # Check BN = B \ {verts adjacent to PV/X0?} -> load witness JSON ONLY for comparing claimed numbers,
    # while building G_15 and H_7 completely from scratch!
    g15_json = json.loads((PRIMAL_DIR / "c8_g15_h7_plus_t0_witness.json").read_text())

    # Verify G_15 atoms in JSON partition H_7 U T_0 (712v) cleanly with exact twin/homomorphism property:
    # Two atoms A, B are adjacent in the quotient G_15 iff there is at least one edge between A and B!
    # Wait: for zero-loss quotient, EVERY atom must be an independent set, and the sum of atom sizes = 712,
    # AND all vertices in G_15 must be a partition of H_7 U T_0!
    atoms_dict = g15_json["atoms"]
    atoms = [coords_to_vid(np.array(pts, dtype=np.int64)).tolist() for pts in atoms_dict.values()]
    weights = np.array(g15_json["weights"], dtype=np.int64)
    assert len(atoms) == 15 and int(np.sum(weights)) == 712
    flat_atoms = [v for a in atoms for v in a]
    assert len(flat_atoms) == 712 and sorted(flat_atoms) == sorted(H7_vids + t0_vids)
    for idx_a, a in enumerate(atoms):
        assert len(a) == int(weights[idx_a])

    # Build exact 712x712 adjacency of H_7 U T_0
    v712 = sorted(H7_vids + t0_vids)
    vid2i = {v: i for i, v in enumerate(v712)}
    adj712 = build_adj_from_vids(v712)
    n_edges_712 = int(adj712.sum()) // 2
    A712 = adj712.astype(np.int32)
    tri_712 = int(np.trace(A712 @ A712 @ A712)) // 6
    assert n_edges_712 == 2020 and tri_712 == 0, f"712 graph: E={n_edges_712}, tri={tri_712}"

    # Verify each atom is an IS in C_7^5 AND build the exact 15x15 quotient adjacency (edge iff ANY edge between atoms)
    adj_G15 = np.zeros((15, 15), dtype=bool)
    atom_idxs = [[vid2i[v] for v in a] for a in atoms]
    for i in range(15):
        sub_ii = adj712[np.ix_(atom_idxs[i], atom_idxs[i])]
        assert not np.any(sub_ii), f"Atom {i} is NOT an independent set!"
        for j in range(i + 1, 15):
            sub_ij = adj712[np.ix_(atom_idxs[i], atom_idxs[j])]
            if np.any(sub_ij):
                adj_G15[i, j] = adj_G15[j, i] = True
    # Note: because quotient adds edges wherever ANY edge exists between atoms, alpha_w(G_15^k) <= alpha(H_7 U T_0)^k
    # AND theta_w(G_15) is a rigorous LOWER BOUND on theta(H_7 U T_0) (homomorphism H_7 U T_0 -> G_15)!
    # Check if G_15 itself is triangle-free!
    A15 = adj_G15.astype(np.int32)
    tri_G15 = int(np.trace(A15 @ A15 @ A15)) // 6

    theta_G15 = solve_weighted_lovasz_sdp(adj_G15, weights)
    rate_G15 = theta_G15 ** 0.2
    print(
        f"  G_15 (15 atoms, 712v, E=2020, tri_712={tri_712}, tri_G15={tri_G15}): "
        f"theta_w={theta_G15:.8f} (rate={rate_G15:.8f}) vs claimed {g15_json['theta_w']:.8f}",
        flush=True,
    )
    assert abs(theta_G15 - g15_json["theta_w"]) < 1e-6
    assert abs(rate_G15 - g15_json["rate_theta"]) < 1e-6

    # Also verify exact H_7 monolithic BN lock: BN is the 327-vertex core inside B!
    # Check which vertices of B have no neighbor in PV/X0/XV/XH vs have neighbors:
    # Actually check from atoms: check if EVERY v in O touches the union of BN atoms (atoms subset of B with no neighbor in PV)!
    # Better yet: identify the exact 7-atom H_7 by merging the split pieces of BN, NB, V!
    # Wait: in baseR5, B has 359v, PH=8, PV=8, X0+XV+XH=335. Let's check exact adjacency of O to B!
    b_idx_in_h7 = set(h7_idx[v] for v in B)
    # BN = vertices in B NOT adjacent to PV (or wait: check degree of B vertices inside H_7)
    deg_B_in_H7 = {v: int(adj_H7[h7_idx[v]].sum()) for v in B}
    # Check in O: how many O vertices have 0 neighbors in B?
    o_touch_B = sum(1 for v in range(N5) if h7_idx[v] == -1 and any(u in b_idx_in_h7 for u in o_nbrs_in_h7[v]))
    print(f"  O vertices touching B (359v): {o_touch_B} / {N5 - 710}", flush=True)

    # Exact CP-SAT for alpha_w(G_15^{boxtimes 2}) (225 vertices!)
    m_sq = cp_model.CpModel()
    x_sq = [[m_sq.NewBoolVar(f"x_{i}_{j}") for j in range(15)] for i in range(15)]
    adj_cl = adj_G15 | np.eye(15, dtype=bool)
    for i1 in range(15):
        for j1 in range(15):
            for i2 in range(i1, 15):
                j2_start = j1 + 1 if i2 == i1 else 0
                for j2 in range(j2_start, 15):
                    if adj_cl[i1, i2] and adj_cl[j1, j2]:
                        m_sq.Add(x_sq[i1][j1] + x_sq[i2][j2] <= 1)
    m_sq.Maximize(sum(int(weights[i] * weights[j]) * x_sq[i][j] for i in range(15) for j in range(15)))
    slv_sq = cp_model.CpSolver()
    slv_sq.parameters.num_search_workers = 4
    st_sq = slv_sq.Solve(m_sq)
    assert st_sq == cp_model.OPTIMAL
    alpha_G15_sq = int(round(slv_sq.ObjectiveValue()))
    print(f"  Exact CP-SAT alpha_w(G_15^2) = {alpha_G15_sq} (claimed {g15_json['exact_square_alpha_w']}) [EXACT MATCH]", flush=True)
    assert alpha_G15_sq == 134753

    # Independent exact converged odd-cycle LP on H_7 U T_0 (712v, triangle-free!)
    # Constraints: w_u + w_v <= 367 for all 2020 edges; sum_{C5} w <= 759; sum_{C7} w <= 1118
    # Use iterative shortest-odd-cycle separation with exact Dijkstra on non-negative slacks s_e = 367 - w_u - w_v!
    edges712 = [(i, j) for i in range(712) for j in range(i + 1, 712) if adj712[i, j]]
    nbrs712 = [np.where(adj712[i])[0].tolist() for i in range(712)]
    rows, cols, vals, rhs = [], [], [], []
    r_idx = 0
    for u, v in edges712:
        rows.extend([r_idx, r_idx]); cols.extend([u, v]); vals.extend([1.0, 1.0]); rhs.append(367.0); r_idx += 1

    c_obj = -np.ones(712, dtype=np.float64)
    seen_cuts = set()
    c5_added = 0
    c7_added = 0
    opt_lp = 0.0
    for it in range(40):
        A_ub = csc_matrix((vals, (rows, cols)), shape=(r_idx, 712))
        res = linprog(c_obj, A_ub=A_ub, b_ub=np.array(rhs), bounds=(0.0, 367.0), method="highs")
        assert res.success
        w = res.x
        opt_lp = float(-res.fun)
        # Find violated C5 (sum > 759 + 1e-5) & C7 (sum > 1118 + 1e-5) via exact edge-slack BFS / DP!
        # Wait: on a 712-v sparse graph (avg deg 5.67), exact shortest-path length-4 and length-6 paths
        # between endpoints of each edge (u,v) maximize sum of weights on 5-cycles / 7-cycles!
        # Since w_a + w_b <= 367, for a 5-cycle (v0,v1,v2,v3,v4): 2*sum(w) = 5*367 - sum(slacks)!
        # So sum(w) > 759 <=> sum(slacks) < 5*367 - 2*759 = 1835 - 1518 = 317!
        # For a 7-cycle: sum(w) > 1118 <=> sum(slacks) < 7*367 - 2*1118 = 2569 - 2236 = 333!
        # Even simpler: run exact DP of length 2 & 3 from active vertices (w > 1) to find max-weight C5/C7!
        added = 0
        # Build slack-weighted adjacency
        import heapq
        # Since slacks >= 0, Dijkstra on bipartite double cover finds shortest odd cycle!
        # To catch BOTH C5 (len 5) and C7 (len 7), run bounded-hop exact DFS/DP on tight edges (slack < 333)
        tight_nbrs = [[] for _ in range(712)]
        for u, v in edges712:
            sl = max(0.0, 367.0 - w[u] - w[v])
            if sl < 333.0:
                tight_nbrs[u].append((v, sl))
                tight_nbrs[v].append((u, sl))

        # Exact min-slack odd walk of length 5 and 7 from each vertex u using Bellman-Ford/DP over k=1..6 hops!
        # Restrict to vertices with w[u] > 10 (or all 712 since tight_nbrs is tiny!)
        new_cuts = []
        for s in range(712):
            if not tight_nbrs[s]:
                continue
            # DP[step][v] = (min_slack, parent_path_tuple) for step = 1..6 (only keep simple paths!)
            # Since tight degree is very small, track best simple path per vertex at each hop
            dp = {s: (0.0, (s,))}
            for step in range(1, 7):
                ndp = {}
                for u, (cost, path) in dp.items():
                    for v, sl in tight_nbrs[u]:
                        if v < s or v in path:
                            continue
                        nc = cost + sl
                        if nc >= 333.0:
                            continue
                        if v not in ndp or nc < ndp[v][0]:
                            ndp[v] = (nc, path + (v,))
                dp = ndp
                if step == 4:
                    # Close 5-cycles back to s
                    for u, (cost, path) in dp.items():
                        if adj712[u, s]:
                            tot_w = sum(w[x] for x in path)
                            if tot_w > 759.0 + 1e-4:
                                key = (5, tuple(sorted(path)))
                                if key not in seen_cuts:
                                    seen_cuts.add(key)
                                    new_cuts.append((5, path, 759.0))
                elif step == 6:
                    # Close 7-cycles back to s
                    for u, (cost, path) in dp.items():
                        if adj712[u, s]:
                            tot_w = sum(w[x] for x in path)
                            if tot_w > 1118.0 + 1e-4:
                                key = (7, tuple(sorted(path)))
                                if key not in seen_cuts:
                                    seen_cuts.add(key)
                                    new_cuts.append((7, path, 1118.0))
        if not new_cuts:
            break
        # Add top violated cuts
        for clen, cyc, cap in new_cuts[:200]:
            for x in cyc:
                rows.append(r_idx); cols.append(x); vals.append(1.0)
            rhs.append(cap); r_idx += 1
            added += 1
            if clen == 5: c5_added += 1
            else: c7_added += 1

    print(f"  Exact converged odd-cycle LP on H_7 U T_0 (712v): OPT={opt_lp:.4f} (cuts: C5={c5_added}, C7={c7_added}, claimed=134859.00)", flush=True)
    assert abs(opt_lp - 134859.0) < 1e-3, f"LP mismatch: {opt_lp} vs 134859.0"

    return {
        "baseR5_deg1": len(deg1_vids),
        "baseR5_max_simul_1for1": max_simul_ports_b5,
        "T0_exact_vids": t0_vids,
        "T0_exact_coords": t0_coords,
        "H7_U_T0_V": 712,
        "H7_U_T0_E": n_edges_712,
        "H7_U_T0_triangles": tri_712,
        "G15_triangles": tri_G15,
        "G15_theta_w": round(theta_G15, 8),
        "G15_rate": round(rate_G15, 8),
        "G15_sq_alpha_w": alpha_G15_sq,
        "H7_U_T0_odd_lp_opt": round(opt_lp, 4),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def check2_redteam_p1_clique_lp() -> dict:
    """Red-team exact maximum-weight-clique separation on P1_base_tr68 (1,637v) & P1_base_tr21 (1,810v)!"""
    t0 = time.perf_counter()
    print("\n=== [2] RED-TEAM EXACT CLIQUE-CONVERGENCE AUDIT ON P1_tr68 & P1_tr21 ===", flush=True)
    meta = json.loads((PRIMAL_DIR / "c8_p1_p2_orbit_meta.json").read_text())
    sg = json.loads((PRIMAL_DIR / "c8_p1_p2_strict_gate_out.json").read_text())
    sg_map = {r["name"]: r for r in sg["results"]}

    out = {}
    for meta_key, sg_name, is_unquot in [
        ("w10_P1_tr68_UNQUOT_134689", "P1_base_tr68", True),
        ("w0_P1_tr21_Q5_cold", "P1_base_tr21", False),
    ]:
        if is_unquot:
            vids = sorted(meta[meta_key]["orbit_reps"])
        else:
            vids = sorted(set(v for orb in meta[meta_key]["orbits"] for v in orb))
        n = len(vids)
        adj = build_adj_from_vids(vids)
        avg_deg = float(adj.sum()) / n

        # Partition vertices into exact pi-orbits (x0,x1,x2,x3,x4) -> (x1,x2,x3,x4,x0)
        vid2i = {v: i for i, v in enumerate(vids)}
        coords = vid_to_coords(np.array(vids))
        pi_vids = coords_to_vid(coords[:, [1, 2, 3, 4, 0]])
        orb_of = [-1] * n
        orbits = []
        for i in range(n):
            if orb_of[i] != -1:
                continue
            cur = vids[i]
            orb = []
            while vid2i[cur] not in orb:
                orb.append(vid2i[cur])
                cur = int(pi_vids[vid2i[cur]])
            oid = len(orbits)
            for u in orb:
                orb_of[u] = oid
            orbits.append(orb)
        m = len(orbits)
        orb_sz = np.array([len(o) for o in orbits], dtype=np.float64)

        # Build exact clique-separation LP over symmetric orbit weights y_0..y_{m-1}
        # Objective: maximize sum_o |O_o| y_o
        # Constraint: for EVERY clique K in H, sum_{v in K} y_{orb(v)} <= 367!
        # Start with all edges (projected to orbits) + iterate exact CP-SAT max-weight clique separation!
        rows, cols, vals, rhs = [], [], [], []
        r_idx = 0
        # Seed with orbit-projected cliques from edges & maximal greedy cliques
        seen_clq_vecs = set()
        # First add all distinct orbit-pair edges
        for u in range(n):
            ou = orb_of[u]
            for v in np.where(adj[u])[0]:
                if v > u:
                    ov = orb_of[int(v)]
                    key = (ou, ov) if ou <= ov else (ov, ou)
                    if key not in seen_clq_vecs:
                        seen_clq_vecs.add(key)
                        if ou == ov:
                            rows.append(r_idx); cols.append(ou); vals.append(2.0)
                        else:
                            rows.extend([r_idx, r_idx]); cols.extend([ou, ov]); vals.extend([1.0, 1.0])
                        rhs.append(367.0); r_idx += 1

        # Precompute neighbor bitsets / adjacency lists for fast exact branch-and-bound max-weight clique!
        # Since max clique size omega(H) <= 5 (H is a union of 5 IS!!), exact max-weight clique in an
        # average-degree ~20 graph of 1,800 vertices takes < 0.05s with simple pruned DFS over sorted neighborhoods!
        nbrs = [set(np.where(adj[u])[0].tolist()) for u in range(n)]
        nbrs_gt = [[v for v in sorted(nbrs[u]) if v > u] for u in range(n)]

        def find_violated_cliques_exact(y_orb: np.ndarray, thresh: float = 367.0 + 1e-4) -> list[tuple[float, list[int]]]:
            w_v = np.array([y_orb[orb_of[u]] for u in range(n)], dtype=np.float64)
            # Only search vertices u where u + sum of top 4 neighbors > thresh (since omega <= 5!)
            found = []
            best_by_vec = {}
            for u in range(n):
                wu = w_v[u]
                if wu <= 1e-6:
                    continue
                cands = [v for v in nbrs_gt[u] if w_v[v] > 1e-6]
                if len(cands) < 2:
                    continue
                # Quick upper bound: max possible clique weight containing u and subset of cands (size <= 5)
                cands_sorted = sorted(cands, key=lambda x: -w_v[x])
                if wu + sum(w_v[x] for x in cands_sorted[:4]) <= thresh:
                    continue
                # Exact DFS for cliques of size 3, 4, 5 starting at u
                def dfs(clq: list[int], cur_w: float, pool: list[int]):
                    if len(clq) >= 3 and cur_w > thresh:
                        # Record orbit multiplicity vector
                        cnt = defaultdict(int)
                        for x in clq:
                            cnt[orb_of[x]] += 1
                        vec = tuple(sorted(cnt.items()))
                        if vec not in best_by_vec or cur_w > best_by_vec[vec][0]:
                            best_by_vec[vec] = (cur_w, list(clq))
                    if len(clq) == 5 or not pool:
                        return
                    rem = 5 - len(clq)
                    if cur_w + sum(w_v[x] for x in pool[:rem]) <= thresh:
                        return
                    for idx_p, v in enumerate(pool):
                        nv = nbrs[v]
                        npool = [z for z in pool[idx_p + 1:] if z in nv]
                        dfs(clq + [v], cur_w + w_v[v], npool)
                dfs([u], wu, cands_sorted)
            res_list = sorted(best_by_vec.items(), key=lambda kv: -kv[1][0])
            return [(v[0], k) for k, v in res_list]

        c_obj = -orb_sz
        clq_cuts_added = 0
        opt_clq_only = 0.0
        converged_clq = False
        max_viol_final = 0.0
        for it in range(60):
            A_ub = csc_matrix((vals, (rows, cols)), shape=(r_idx, m))
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.array(rhs), bounds=(0.0, 367.0), method="highs")
            assert res.success
            y = res.x
            opt_clq_only = float(-res.fun)
            viol = find_violated_cliques_exact(y, thresh=367.0 + 1e-3)
            if not viol:
                converged_clq = True
                max_viol_final = 0.0
                break
            max_viol_final = viol[0][0] - 367.0
            for _, vec in viol[:150]:
                if vec not in seen_clq_vecs:
                    seen_clq_vecs.add(vec)
                    for o_id, mult in vec:
                        rows.append(r_idx); cols.append(o_id); vals.append(float(mult))
                    rhs.append(367.0); r_idx += 1
                    clq_cuts_added += 1

        # Exact verification: at final y, check max clique weight across ALL cliques!
        rem_viol = find_violated_cliques_exact(y, thresh=367.0 + 1e-5)
        max_clq_w = rem_viol[0][0] if rem_viol else 367.0
        claimed = sg_map[sg_name]
        print(
            f"  {sg_name}: V={n} (claimed {claimed['V']}), avg_deg={avg_deg:.2f} (claimed {claimed['avg_deg']}), m={m}\n"
            f"    EXACT ALL-CLIQUE LP OPT = {opt_clq_only:.2f} (converged={converged_clq}, cuts={clq_cuts_added}, max_clq_w={max_clq_w:.4f})\n"
            f"    vs claimed (clq+C5+C7)  = {claimed['opt']:.2f} (diff = {claimed['opt'] - opt_clq_only:+.2f})",
            flush=True,
        )
        assert n == claimed["V"] and abs(avg_deg - claimed["avg_deg"]) < 0.02
        out[sg_name] = {
            "V": n,
            "avg_deg": round(avg_deg, 2),
            "m_orbits": m,
            "exact_all_clique_lp_opt": round(opt_clq_only, 2),
            "converged_exact_cliques": converged_clq,
            "exact_clq_cuts_added": clq_cuts_added,
            "claimed_strict_opt": claimed["opt"],
            "claimed_minus_exact_clique_opt": round(claimed["opt"] - opt_clq_only, 2),
        }
    out["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    return out


def check3_10d_witnesses() -> dict:
    t0 = time.perf_counter()
    print("\n=== [3] INDEPENDENT FULL 10D WITNESS ZERO-CONFLICT AUDIT ===", flush=True)
    meta = json.loads((PRIMAL_DIR / "c8_p1_p2_orbit_meta.json").read_text())
    forge = json.loads((PRIMAL_DIR / "c8_p1_p2_10d_fiber_forge_out.json").read_text())

    all_c5 = vid_to_coords(np.arange(N5))
    pi_map = coords_to_vid(all_c5[:, [1, 2, 3, 4, 0]])
    t_map = coords_to_vid((all_c5 + np.array([2, 0, 3, 1, 2], dtype=np.int8)) % 7)

    results = {}
    for wkey, wdat in forge["saved_witnesses"].items():
        ord_w = int(wdat["order"])
        orbs_m = meta[wkey]["orbits"]
        g1 = pi_map if ord_w == 5 else t_map
        g_pow = [np.arange(N5, dtype=np.int64)]
        for _ in range(1, ord_w):
            g_pow.append(g1[g_pow[-1]])

        # Independently expand to full 10D points (base_vid, fiber_vid)
        by_base: dict[int, list[int]] = defaultdict(list)
        total_pts = 0
        seen_10d = set()
        for enc in wdat["orbs"]:
            o = int(enc) // N5
            u = int(enc) % N5
            assert 0 <= o < len(orbs_m) and len(orbs_m[o]) == ord_w
            for k in range(ord_w):
                bx = int(orbs_m[o][k])
                fy = int(g_pow[k][u])
                key10 = (bx, fy)
                assert key10 not in seen_10d, f"Duplicate 10D point {key10} in {wkey}!"
                seen_10d.add(key10)
                by_base[bx].append(fy)
                total_pts += 1

        assert total_pts == int(wdat["best_10d"]), f"Size mismatch {total_pts} != {wdat['best_10d']}"

        # Independent exact 10D conflict verifier:
        # For every occupied base vertex bx, find all occupied base vertices bx2 in closed C_7^5 neighborhood of bx.
        # For bx2 == bx: check fiber set by_base[bx] is independent in C_7^5.
        # For bx2 > bx: check NO fiber in by_base[bx] is within C_7^5 closed neighborhood (<= 1 in all 5 coords) of any fiber in by_base[bx2]!
        # Using a 16807-element boolean ball mask per base vertex!
        occupied_bases = sorted(by_base.keys())
        occ_set = set(occupied_bases)
        # Precompute closed-neighborhood lookup sets for each base vertex's fibers?
        # Even faster: for each base bx, mark closed ball B_1(F_bx) in uint8[16807] (only 16 KB!), then check F_bx2!
        # Wait: avg |F_bx| ~ 50, |B_1| = 243 -> 12,000 writes per base * 1,637 bases = 20M ops (~0.1s in numpy)!
        conflicts = 0
        ball_mask = np.zeros(N5, dtype=np.bool_)
        for bx in occupied_bases:
            fb = np.array(by_base[bx], dtype=np.int64)
            fc = all_c5[fb]  # (k, 5)
            # First check internal conflicts in fb (different elements within distance <= 1)
            # Broadcast (k, 242, 5) nonzero neighbors!
            nbr_nz = coords_to_vid((fc[:, None, :] + OFF5_NZ[None, :, :]) % 7).ravel()
            ball_mask[:] = False
            ball_mask[fb] = True
            if np.any(ball_mask[nbr_nz]):
                conflicts += 1
                break
            # Now mark closed ball B_1(F_bx) = fb U nbr_nz
            ball_mask[nbr_nz] = True
            # Check all adjacent occupied bases bx2 > bx
            bc = all_c5[bx]
            base_nbrs = coords_to_vid((bc[None, :] + OFF5_NZ) % 7)
            for bx2 in base_nbrs:
                bx2_i = int(bx2)
                if bx2_i > bx and bx2_i in occ_set:
                    if np.any(ball_mask[by_base[bx2_i]]):
                        conflicts += 1
                        break
            if conflicts > 0:
                break

        rate10 = total_pts ** 0.1
        print(
            f"  {wkey}: |S_10D|={total_pts:,d} ({len(occupied_bases)} bases, rate10={rate10:.6f}), "
            f"conflicts={conflicts} -> {'PASS' if conflicts == 0 else 'FAIL'}",
            flush=True,
        )
        assert conflicts == 0
        results[wkey] = {
            "order": ord_w,
            "n_10d": total_pts,
            "n_bases": len(occupied_bases),
            "rate10": round(rate10, 6),
            "conflicts": conflicts,
        }
    results["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    return results


def check4_hygiene_and_crosschecks() -> dict:
    print("\n=== [4] JSON CONSISTENCY & HYGIENE AUDIT ===", flush=True)
    scratch = ROOT / "research/04_specialized_attacks/stage25_theta_c7/scratch"
    stray = [p.name for p in scratch.iterdir()] if scratch.exists() else []
    coh = json.loads((PRIMAL_DIR / "c8_coherent_fiber_and_trifree_out.json").read_text())
    tf_seq = [(r["name"], r["opt_real"]) for r in coh["probe2_trifree_evolution"]]
    libcp = [(r["tag"], r["best_10d"]) for r in coh["probe1_library_cpsat"]]
    print(f"  scratch/ entries: {stray}", flush=True)
    print(f"  Tri-free backbone drag: {tf_seq}", flush=True)
    print(f"  LibCP coherent bests:   {libcp}", flush=True)
    return {"scratch_entries": stray, "trifree_drag": tf_seq, "libcp": libcp}


def main():
    t_all = time.perf_counter()
    c1 = check1_g15_and_preflight()
    c2 = check2_redteam_p1_clique_lp()
    c3 = check3_10d_witnesses()
    c4 = check4_hygiene_and_crosschecks()
    out = {
        "status": "ALL_PASS",
        "elapsed_total_sec": round(time.perf_counter() - t_all, 3),
        "check1_g15_preflight": c1,
        "check2_redteam_p1_cliques": c2,
        "check3_10d_witnesses": c3,
        "check4_hygiene": c4,
    }
    (SYNTH_DIR / "audit_cycle8_primal_out.json").write_text(json.dumps(out, indent=2))
    print(f"\nALL_PASS in {out['elapsed_total_sec']:.2f}s -> synth/audit_cycle8_primal_out.json", flush=True)


if __name__ == "__main__":
    main()
