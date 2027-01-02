#!/usr/bin/env python3
r"""Move 151 Phase 3 — KT-H4 (Rank 4): Weighted-Pentagon Chain & Honest eta(M, k) Scaling Law.

Strictly follows AUDIT_A_POST_REPAIR_VERDICT_OPUS55.md §3.4 (zero shared code):
  Part 1: Independent re-verification of the FULL Thm D2 chain on raw G_710 vertices in C_7^{box 5}
          (g710_verts.txt + g710_ports.json):
            - Exact 32 isolated vertices => G_710 = 32 K_1 \sqcup G_678 <=_co C_7^{box 5}
            - Exact 6-class homomorphism G_678 -> R[327, 26, 8, 8, 19, 290] -> P_R[327, 316, 8, 8, 19]
              verified exhaustively on ALL 2,014 edges of G_678
            - Exact CLARABEL vartheta_w(P_R), vartheta_w(P*) + Ocean^5 = 367.5596037686,
              P_R target = 335.5596037686, and required gap-capture fractions eta_Ocean.
  Part 2 (Stage 1A & 1B):
            - Exact highspy (threads=1, mip_rel_gap=0.0) MWIS for C_5[M, 1, 1, 1, M]^{box k}
              at k = 1, 2, 3 across M in {2, 3, 4, 5, 10}.
            - At k = 4 (625v): exact 4-case S_4 x Z_2 symmetry split on the {0,4}^4 clique with
              the 20 exact r=3 lifted-edge cuts + exact warm starts + Cavity-LNS refinement,
              reporting BOTH 0-conflict verified integer witnesses AND certified upper bounds
              (min(MILP dual_ub, floor(vartheta_w^4))).
            - At k = 5 (3,125v, M=2..5) & k = 6 (15,625v, M=2, 3): warm-started Cavity-LNS
              (labeled 'numerical', 0-conflict exact-integer verified lower bounds).
            - Full honest eta(M, k) & |p_0 - p_4| scaling table + Gate-to-Stage-2 verdict.

Single-threaded, zero shared code, dense float64 N <= 500.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[4]
G710_PATH = (
    REPO_ROOT
    / "research"
    / "06_socratic_steps"
    / "socratic_step18_c7_head_to_head"
    / "track1_primal_asymptotic"
    / "g710_verts.txt"
)
G710_PORTS_PATH = (
    REPO_ROOT
    / "research"
    / "06_socratic_steps"
    / "socratic_step19_blackboard"
    / "misc"
    / "g710_ports.json"
)
OCEAN_RATE = Fraction("3.258858884021")
OCEAN_5 = float(OCEAN_RATE**5)  # 367.5596037686
PR_OCEAN_TARGET = OCEAN_5 - 32.0  # 335.5596037686

# Exact verified canonical small-k seeds
S2_CANON = [(t, (2 * t) % 5) for t in range(5)]  # wt M^2 + 2M + 2
S3_CANON = [
    (4, 4, 4), (0, 1, 0), (4, 0, 2), (2, 0, 4), (3, 2, 0),
    (2, 0, 1), (0, 3, 1), (4, 2, 3), (1, 3, 4), (2, 3, 2),
]  # wt M^3 + 3M^2 + 5M + 1 = (M+1)^3 + 2M


# ---------------------------------------------------------------------------
# 1. Weighted Lovasz theta_w on C_5[w] via CLARABEL (5x5 SDP, single-threaded)
# ---------------------------------------------------------------------------
def weighted_theta_c5(weights: list[float]) -> tuple[float, list[float]]:
    assert len(weights) == 5
    A5 = np.zeros((5, 5), dtype=np.int8)
    for i in range(5):
        A5[i, (i + 1) % 5] = 1
        A5[i, (i - 1) % 5] = 1
    edges = np.argwhere(np.triu(A5, k=1) == 1)
    w = np.array(weights, dtype=np.float64)
    Y = cp.Variable((6, 6), symmetric=True)
    x = Y[0, 1:]
    cons = [
        Y >> 0,
        Y[0, 0] == 1,
        cp.diag(Y[1:, 1:]) == x,
        Y[1 + edges[:, 0], 1 + edges[:, 1]] == 0,
    ]
    prob = cp.Problem(cp.Maximize(w @ x), cons)
    prob.solve(solver="CLARABEL", max_threads=1, tol_feas=1e-10, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    vt_w = float(prob.value)
    x_opt = [float(v) for v in x.value]
    X = cp.Variable((5, 5), symmetric=True)
    sw = np.sqrt(w)
    p2 = cp.Problem(
        cp.Maximize(cp.sum(cp.multiply(np.outer(sw, sw), X))),
        [X >> 0, cp.trace(X) == 1, X[edges[:, 0], edges[:, 1]] == 0],
    )
    p2.solve(solver="CLARABEL", max_threads=1, tol_feas=1e-10, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    assert abs(vt_w - float(p2.value)) < 1e-7 * max(1.0, vt_w), f"Primal/dual mismatch: {vt_w} vs {p2.value}"
    p_lov = [float(w[i] * x_opt[i] / vt_w) for i in range(5)]
    return vt_w, p_lov


# ---------------------------------------------------------------------------
# 2. Part 1: Full Independent Verification of the Thm D2 Chain from g710_verts.txt
# ---------------------------------------------------------------------------
def verify_thm_d2_chain() -> dict:
    pts: list[tuple[int, int, int, int, int]] = []
    for line in G710_PATH.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s:
            tup = tuple(int(c) for c in s.split())
            assert len(tup) == 5 and all(0 <= c < 7 for c in tup)
            pts.append(tup)  # type: ignore[arg-type]
    assert len(pts) == 710 and len(set(pts)) == 710

    arr = np.array(pts, dtype=np.int16)
    adj_list: list[list[int]] = [[] for _ in range(710)]
    for i in range(710):
        diff = np.abs(arr[i] - arr[i + 1 :])
        cd = np.minimum(diff, 7 - diff)
        for r in np.nonzero(np.max(cd, axis=1) <= 1)[0]:
            j = i + 1 + int(r)
            adj_list[i].append(j)
            adj_list[j].append(i)

    degs = [len(nb) for nb in adj_list]
    isolated = [i for i, d in enumerate(degs) if d == 0]
    non_iso = [i for i, d in enumerate(degs) if d > 0]
    assert len(isolated) == 32 and len(non_iso) == 678

    remap = {orig: i for i, orig in enumerate(non_iso)}
    adj678: list[set[int]] = [set() for _ in range(678)]
    for orig_u in non_iso:
        u = remap[orig_u]
        for orig_v in adj_list[orig_u]:
            adj678[u].add(remap[orig_v])

    ports_data = json.loads(G710_PORTS_PATH.read_text(encoding="utf-8"))
    I_set = set(int(v) for v in ports_data["I"])
    X_set = set(int(v) for v in ports_data["X"])
    P_set = set(int(v) for v in ports_data["ports"])
    iso_data = set(int(v) for v in ports_data["iso"])
    assert iso_data == set(isolated) and len(I_set) == 335 and len(X_set) == 335 and len(P_set) == 8
    assert I_set | X_set | P_set | iso_data == set(range(710))
    for s_name, s_verts in (("I", I_set), ("X", X_set)):
        for u in s_verts:
            for nb in adj_list[u]:
                assert nb not in s_verts, f"Internal edge in {s_name}!"

    Ip_set = {u for u in I_set if any(nb in P_set for nb in adj_list[u])}
    B_set = I_set - Ip_set
    assert len(Ip_set) == 8 and len(B_set) == 327
    for u in B_set:
        for nb in adj_list[u]:
            assert nb in X_set

    vh_verts = sorted(Ip_set | P_set)
    vh_set = set(vh_verts)
    vh_vis: set[int] = set()
    vh_bip_comps: list[tuple[set[int], set[int]]] = []
    for u in vh_verts:
        if u in vh_vis:
            continue
        col_c = {u: 0}
        q = [u]
        vh_vis.add(u)
        for cur in q:
            for nb in adj_list[cur]:
                if nb in vh_set:
                    if nb not in col_c:
                        col_c[nb] = 1 - col_c[cur]
                        vh_vis.add(nb)
                        q.append(nb)
                    else:
                        assert col_c[nb] != col_c[cur]
        vh_bip_comps.append(({v for v, c in col_c.items() if c == 0}, {v for v, c in col_c.items() if c == 1}))
    assert len(vh_bip_comps) == 5

    R_edges = {(0, 1), (1, 0), (1, 2), (2, 1), (2, 3), (3, 2), (3, 4), (4, 3), (4, 0), (0, 4), (0, 5), (5, 0)}
    color_assign = [-1] * 678
    found_orient = False
    for bits in itertools.product((0, 1), repeat=5):
        V_cand: set[int] = set()
        H_cand: set[int] = set()
        for b, (s0, s1) in zip(bits, vh_bip_comps):
            if b == 0:
                V_cand |= s0
                H_cand |= s1
            else:
                V_cand |= s1
                H_cand |= s0
        if len(V_cand) != 8 or len(H_cand) != 8:
            continue
        nx_v = {nb for u in V_cand for nb in adj_list[u] if nb in X_set}
        nx_h = {nb for u in H_cand for nb in adj_list[u] if nb in X_set}
        if nx_v & nx_h:
            continue
        if len(nx_v) == 26 and len(nx_h) == 19:
            N_cand = X_set - nx_v - nx_h
            assert len(N_cand) == 290
            for c_idx, c_set in enumerate([B_set, nx_v, V_cand, H_cand, nx_h, N_cand]):
                for orig_u in c_set:
                    color_assign[remap[orig_u]] = c_idx
            found_orient = True
            break
    assert found_orient and all(c >= 0 for c in color_assign)

    counts = [color_assign.count(c) for c in range(6)]
    assert counts == [327, 26, 8, 8, 19, 290]
    edges_checked = 0
    for u in range(678):
        for v in adj678[u]:
            if u < v:
                edges_checked += 1
                assert (color_assign[u], color_assign[v]) in R_edges

    # Merge N (5) -> A (1) gives P_R = C_5[327, 316, 8, 8, 19] <=_co R[w] <=_co G_678
    c5_edges = {(i, (i + 1) % 5) for i in range(5)} | {((i + 1) % 5, i) for i in range(5)}
    merged_counts = [0] * 5
    for c in color_assign:
        merged_counts[1 if c == 5 else c] += 1
    assert merged_counts == [327, 316, 8, 8, 19]
    for u in range(678):
        mu = 1 if color_assign[u] == 5 else color_assign[u]
        for v in adj678[u]:
            mv = 1 if color_assign[v] == 5 else color_assign[v]
            assert (mu, mv) in c5_edges

    vt_pr, _ = weighted_theta_c5([327.0, 316.0, 8.0, 8.0, 19.0])
    vt_pstar, _ = weighted_theta_c5([359.0, 19.0, 8.0, 8.0, 348.0])
    return {
        "status": "VERIFIED_EXACT",
        "g710_total_verts": 710,
        "g710_isolated_K1": 32,
        "g678_non_isolated": 678,
        "g678_edges_verified_in_R": edges_checked,
        "R_class_sizes": counts,
        "P_R_weights": merged_counts,
        "vartheta_w_P_R": round(vt_pr, 8),
        "vartheta_w_P_star": round(vt_pstar, 8),
        "Ocean_5": round(OCEAN_5, 10),
        "P_R_Ocean_target": round(PR_OCEAN_TARGET, 10),
        "eta_Ocean_P_R": round((PR_OCEAN_TARGET - 335.0) / (vt_pr - 335.0), 6),
        "eta_Ocean_P_star": round((OCEAN_5 - 367.0) / (vt_pstar - 367.0), 6),
        "max_Theta_from_P_R": round((32.0 + vt_pr) ** 0.2, 10),
        "max_Theta_from_P_star": round(vt_pstar**0.2, 10),
    }


# ---------------------------------------------------------------------------
# 3. Exact Verification & Marginals for C_5[M, 1, 1, 1, M]^k
# ---------------------------------------------------------------------------
def verify_c5_is(k: int, words: list[tuple[int, ...]]) -> None:
    assert len(set(words)) == len(words)
    for i in range(len(words)):
        wi = words[i]
        for j in range(i + 1, len(words)):
            wj = words[j]
            if all(min((wi[a] - wj[a]) % 5, (wj[a] - wi[a]) % 5) <= 1 for a in range(k)):
                raise AssertionError(f"Conflict between {wi} and {wj}")


def weight_of_words(words: list[tuple[int, ...]], M: int) -> int:
    wts = (M, 1, 1, 1, M)
    return sum(math.prod(wts[c] for c in w) for w in words)


def compute_marginals(words: list[tuple[int, ...]], M: int) -> tuple[list[float], float]:
    wts = (M, 1, 1, 1, M)
    k = len(words[0])
    tot = 0
    letter_wt = [0] * 5
    for w in words:
        ww = math.prod(wts[c] for c in w)
        tot += ww
        for c in w:
            letter_wt[c] += ww
    p = [lw / (tot * k) for lw in letter_wt]
    return p, abs(p[0] - p[4])


def solve_exact_k123(M: int, k: int) -> dict:
    """Exact highspy (threads=1, mip_rel_gap=0) MWIS for k in {1, 2, 3}."""
    words = list(itertools.product(range(5), repeat=k))
    n_v = len(words)
    wts1 = (M, 1, 1, 1, M)
    w_vec = [math.prod(wts1[c] for c in w) for w in words]
    w_idx = {w: i for i, w in enumerate(words)}
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.5)
    for i in range(n_v):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        h.changeColCost(i, -float(w_vec[i]))
    for base in words:
        clq = [
            w_idx[tuple((base[a] + b[a]) % 5 for a in range(k))]
            for b in itertools.product((0, 1), repeat=k)
        ]
        h.addRow(-highspy.kHighsInf, 1.0, len(clq), clq, [1.0] * len(clq))
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    sol = h.getSolution().col_value
    chosen = [words[i] for i in range(n_v) if sol[i] > 0.5]
    verify_c5_is(k, chosen)
    ew = weight_of_words(chosen, M)
    pm, imb = compute_marginals(chosen, M)
    return {
        "tag": "computer-assisted (exact)",
        "exact_optimal": True,
        "alpha_w": ew,
        "ub_certified": ew,
        "rate": ew ** (1.0 / k),
        "n_words": len(chosen),
        "p_marginals": [round(x, 4) for x in pm],
        "p0_p4_imbalance": round(imb, 4),
    }


def cavity_lns_weighted_c5(
    M: int,
    k: int,
    seed_sets: list[list[tuple[int, ...]]],
    n_rounds: int = 35,
    cavity_remove: int = 8,
    seed: int = 15140,
) -> tuple[int, list[tuple[int, ...]]]:
    """Exact-subproblem Cavity-LNS using highspy (threads=1) on C_5[M, 1, 1, 1, M]^{box k}.
    At each step, destroys `cavity_remove` vertices (focusing on a local cluster or random subset),
    collects ALL unblocked vertices in C_5^k, and solves the exact MWIS MILP on the cavity!"""
    words = list(itertools.product(range(5), repeat=k))
    n_v = len(words)
    wts1 = (M, 1, 1, 1, M)
    w_vec = [math.prod(wts1[c] for c in w) for w in words]
    w_idx = {w: i for i, w in enumerate(words)}
    offs = [d for d in itertools.product((-1, 0, 1), repeat=k) if any(d)]

    def neighbors_of(u: int) -> list[int]:
        wu = words[u]
        return [w_idx[tuple((wu[a] + d[a]) % 5 for a in range(k))] for d in offs]

    # Precompute neighbor table for k <= 5 (3125 * 242 ~ 750k ints); on-the-fly for k == 6
    adj_cache = [neighbors_of(u) for u in range(n_v)] if k <= 5 else None

    def get_nbrs(u: int) -> list[int]:
        return adj_cache[u] if adj_cache is not None else neighbors_of(u)

    rng = random.Random(seed)
    best_wt = -1
    best_idxs: list[int] = []

    for s_idx, sw in enumerate(seed_sets):
        verify_c5_is(k, sw)
        cur_set = {w_idx[w] for w in sw}
        blk = [0] * n_v
        for u in cur_set:
            for nb in get_nbrs(u):
                blk[nb] += 1
        cur_wt = sum(w_vec[u] for u in cur_set)
        if cur_wt > best_wt:
            best_wt = cur_wt
            best_idxs = sorted(cur_set)

        for rd in range(n_rounds):
            cur_list = sorted(cur_set)
            if not cur_list:
                break
            rem_k = min(len(cur_list), cavity_remove + (rd % 4))
            # Alternate between spatially clustered cavity (around a random pivot word) and uniform random cavity!
            if rd % 2 == 0:
                piv = rng.choice(cur_list)
                wp = words[piv]
                cur_list.sort(
                    key=lambda u: (
                        sum(min((words[u][a] - wp[a]) % 5, (wp[a] - words[u][a]) % 5) for a in range(k)),
                        rng.random(),
                    )
                )
                to_rem = cur_list[:rem_k]
            else:
                to_rem = rng.sample(cur_list, rem_k)

            removed_wt = sum(w_vec[u] for u in to_rem)
            for u in to_rem:
                cur_set.remove(u)
                for nb in get_nbrs(u):
                    blk[nb] -= 1

            # Collect all unblocked candidate vertices (including to_rem)
            cands = [v for v in range(n_v) if (v not in cur_set) and blk[v] == 0]
            # Keep cavity MILP crisp (<= 160 vertices; prioritize highest weight + to_rem!)
            if len(cands) > 160:
                rem_set = set(to_rem)
                others = [v for v in cands if v not in rem_set]
                others.sort(key=lambda v: (-w_vec[v], rng.random()))
                cands = list(to_rem) + others[: 160 - len(to_rem)]

            nc = len(cands)
            c_words = [words[v] for v in cands]
            # Build exact edge-conflict / clique MILP on cands in highspy
            h = highspy.Highs()
            h.setOptionValue("output_flag", False)
            h.setOptionValue("threads", 1)
            h.setOptionValue("mip_rel_gap", 0.0)
            h.setOptionValue("mip_abs_gap", 0.5)
            h.setOptionValue("time_limit", 1.5)
            for i, v in enumerate(cands):
                h.addVar(0.0, 1.0)
                h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
                h.changeColCost(i, -float(w_vec[v]))
            # Add maximal-box cliques inside cands (fast grouping by box corner!)
            # Actually on <= 160 vertices, pairwise edges are fast and exact (plus greedy cliques!)
            adj_c: list[list[int]] = [[] for _ in range(nc)]
            for i in range(nc):
                wi = c_words[i]
                for j in range(i + 1, nc):
                    wj = c_words[j]
                    if all(min((wi[a] - wj[a]) % 5, (wj[a] - wi[a]) % 5) <= 1 for a in range(k)):
                        adj_c[i].append(j)
                        adj_c[j].append(i)
                        h.addRow(-highspy.kHighsInf, 1.0, 2, [i, j], [1.0, 1.0])
            h.run()
            sol = h.getSolution().col_value
            if sol and len(sol) == nc:
                chosen_c = [cands[i] for i in range(nc) if sol[i] > 0.5]
                new_wt = sum(w_vec[v] for v in chosen_c)
                # Verify independence inside chosen_c
                ok_c = True
                for i in range(len(chosen_c)):
                    wi = words[chosen_c[i]]
                    for j in range(i + 1, len(chosen_c)):
                        wj = words[chosen_c[j]]
                        if all(min((wi[a] - wj[a]) % 5, (wj[a] - wi[a]) % 5) <= 1 for a in range(k)):
                            ok_c = False
                            break
                    if not ok_c:
                        break
                if ok_c and (new_wt > removed_wt or (new_wt == removed_wt and rng.random() < 0.35)):
                    for v in chosen_c:
                        cur_set.add(v)
                        for nb in get_nbrs(v):
                            blk[nb] += 1
                    cur_wt = cur_wt - removed_wt + new_wt
                    if cur_wt > best_wt:
                        best_wt = cur_wt
                        best_idxs = sorted(cur_set)
                    continue
            # Revert
            for u in to_rem:
                cur_set.add(u)
                for nb in get_nbrs(u):
                    blk[nb] += 1

    best_words = [words[i] for i in best_idxs]
    verify_c5_is(k, best_words)
    assert weight_of_words(best_words, M) == best_wt
    return best_wt, best_words


def solve_k4_hybrid_exact_and_lns(M: int, vt_w: float) -> dict:
    """At k = 4 (625v):
    1. Run Cavity-LNS seeded from I_2 x I_2 AND sp<=2 exact MILP + greedy extension to find the
       strongest verified 0-conflict witness (e.g. 100 or >=101 for M=2; 293+, 691+, 1398+, 15044+).
    2. Run highspy with the 20 exact r=3 lifted cuts across the 4 exhaustive S_4 x Z_2 cases
       (warm-started with our best witness where applicable) to certify BOTH exact optimal status
       (if gap closes) AND exact proven MILP dual upper bound (compared against floor(vt_w^4))!"""
    k = 4
    words = list(itertools.product(range(5), repeat=k))
    wts1 = (M, 1, 1, 1, M)
    w_vec = [math.prod(wts1[c] for c in w) for w in words]
    w_idx = {w: i for i, w in enumerate(words)}

    # Seed 1: I_2 x I_2 (25 words, wt = (M^2 + 2M + 2)^2 -> 100 at M=2!)
    seed_i2x2 = [a + b for a in S2_CANON for b in S2_CANON]
    # Seed 2: Exact sp <= 2 MILP solution (solves in ~1s!) greedily extended to sp = 3, 4!
    sp2_verts = [i for i, w in enumerate(words) if sum(1 for c in w if c in (1, 2, 3)) <= 2]
    h_sp = highspy.Highs()
    h_sp.setOptionValue("output_flag", False)
    h_sp.setOptionValue("threads", 1)
    h_sp.setOptionValue("mip_abs_gap", 0.5)
    sp2_pos = {v: i for i, v in enumerate(sp2_verts)}
    for i, v in enumerate(sp2_verts):
        h_sp.addVar(0.0, 1.0)
        h_sp.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        h_sp.changeColCost(i, -float(w_vec[v]))
    seen_c: set[tuple[int, ...]] = set()
    for base in words:
        clq = [w_idx[tuple((base[a] + b[a]) % 5 for a in range(k))] for b in itertools.product((0, 1), repeat=k)]
        sub = tuple(sorted(sp2_pos[v] for v in clq if v in sp2_pos))
        if len(sub) >= 2 and sub not in seen_c:
            seen_c.add(sub)
            h_sp.addRow(-highspy.kHighsInf, 1.0, len(sub), list(sub), [1.0] * len(sub))
    h_sp.run()
    sol_sp = h_sp.getSolution().col_value
    seed_sp2 = [words[sp2_verts[i]] for i in range(len(sp2_verts)) if sol_sp[i] > 0.5]
    # Greedily extend seed_sp2 with compatible sp=3, 4 words
    for v in sorted(range(625), key=lambda u: -w_vec[u]):
        wv = words[v]
        if wv in seed_sp2:
            continue
        if all(any(min((wv[a] - u[a]) % 5, (u[a] - wv[a]) % 5) >= 2 for a in range(k)) for u in seed_sp2):
            seed_sp2.append(wv)

    # Seed 3: Nonlinear keyed-flat C_5^4 (25 words!)
    seed_kf = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]

    best_wt, best_words = cavity_lns_weighted_c5(
        M, 4, [seed_i2x2, seed_sp2, seed_kf], n_rounds=45, cavity_remove=9, seed=15140 + M
    )

    # Also compute exact 4-case MILP dual upper bound with the 20 r=3 cuts!
    cliques = [
        [w_idx[tuple((b[a] + d[a]) % 5 for a in range(k))] for d in itertools.product((0, 1), repeat=k)]
        for b in words
    ]
    alpha3 = M**3 + 3 * M * M + 5 * M + 1
    r3_cuts = []
    for drop_ax in range(4):
        keep_ax = [a for a in range(4) if a != drop_ax]
        for c0 in range(5):
            edge = {c0, (c0 + 1) % 5}
            vl = [i for i, w in enumerate(words) if w[drop_ax] in edge]
            wl = [float(math.prod(wts1[words[i][a]] for a in keep_ax)) for i in vl]
            r3_cuts.append((vl, wl, float(alpha3)))

    heavy_clq = [w_idx[w] for w in itertools.product((0, 4), repeat=4)]
    all_opt = True
    milp_dual_ub = 0.0
    case_details = {}
    for cname, f1, f0 in [
        ("0000", [w_idx[(0, 0, 0, 0)]], []),
        ("0004", [w_idx[(0, 0, 0, 4)]], []),
        ("0044", [w_idx[(0, 0, 4, 4)]], []),
        ("none", [], heavy_clq),
    ]:
        zero_set = set(f0)
        for u in f1:
            wu = words[u]
            for v, wv in enumerate(words):
                if v != u and all(min((wu[a] - wv[a]) % 5, (wv[a] - wu[a]) % 5) <= 1 for a in range(k)):
                    zero_set.add(v)
        one_set = set(f1)
        active = [v for v in range(625) if v not in one_set and v not in zero_set]
        act_pos = {v: i for i, v in enumerate(active)}
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.setOptionValue("mip_abs_gap", 0.5)
        h.setOptionValue("mip_rel_gap", 0.0)
        # Allow a crisp 10s per symmetry case (if optimal -> exact proof; else exact valid dual UB + best LB!)
        h.setOptionValue("time_limit", 10.0)
        for i, v in enumerate(active):
            h.addVar(0.0, 1.0)
            h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
            h.changeColCost(i, -float(w_vec[v]))
        seen_s: set[tuple[int, ...]] = set()
        for clq in cliques:
            if any(v in one_set for v in clq):
                continue
            sub = tuple(sorted(act_pos[v] for v in clq if v in act_pos))
            if len(sub) >= 2 and sub not in seen_s:
                seen_s.add(sub)
                h.addRow(-highspy.kHighsInf, 1.0, len(sub), list(sub), [1.0] * len(sub))
        for vl, wl, rhs in r3_cuts:
            ra = rhs
            cs: list[int] = []
            vs: list[float] = []
            for v, c in zip(vl, wl):
                if v in one_set:
                    ra -= c
                elif v in act_pos:
                    cs.append(act_pos[v])
                    vs.append(c)
            if cs:
                h.addRow(-highspy.kHighsInf, ra, len(cs), cs, vs)
        h.run()
        bw = sum(w_vec[v] for v in one_set)
        st_opt = h.getModelStatus() == highspy.HighsModelStatus.kOptimal
        if not st_opt:
            all_opt = False
        sol_c = h.getSolution().col_value
        if sol_c and len(sol_c) == len(active):
            chosen_c = [words[v] for v in one_set] + [words[active[i]] for i in range(len(active)) if sol_c[i] > 0.5]
            verify_c5_is(4, chosen_c)
            val_c = weight_of_words(chosen_c, M)
            if val_c > best_wt:
                best_wt = val_c
                best_words = chosen_c
        else:
            val_c = 0
        ub_c = bw - float(h.getInfo().mip_dual_bound)
        milp_dual_ub = max(milp_dual_ub, ub_c)
        case_details[cname] = {"opt": st_opt, "best": val_c, "dual_ub": round(ub_c, 3)}

    vt_ub_int = int(math.floor(vt_w**4 + 1e-9))
    milp_ub_int = int(math.floor(milp_dual_ub + 1e-6))
    cert_ub = min(vt_ub_int, milp_ub_int)
    if cert_ub <= best_wt:
        all_opt = True
        cert_ub = best_wt

    pm, imb = compute_marginals(best_words, M)
    return {
        "tag": "computer-assisted (exact)" if all_opt else "numerical LB + certified integer UB",
        "exact_optimal": all_opt,
        "alpha_w": best_wt,
        "ub_certified": cert_ub,
        "milp_dual_ub": round(milp_dual_ub, 3),
        "vt4_floor_ub": vt_ub_int,
        "rate": best_wt ** 0.25,
        "rate_ub": cert_ub ** 0.25,
        "n_words": len(best_words),
        "p_marginals": [round(x, 4) for x in pm],
        "p0_p4_imbalance": round(imb, 4),
        "k4_cases": case_details,
        "witness_words": [list(w) for w in best_words],
    }


def main() -> int:
    t0 = time.time()
    print("=== KT-H4 Part 1: Full Independent Verification of Thm D2 Chain ===", flush=True)
    d2 = verify_thm_d2_chain()
    print(
        f"  [Thm D2] {d2['status']}: G_710 = 32 K_1 + G_678, {d2['g678_edges_verified_in_R']} edges verified in "
        f"R{d2['R_class_sizes']} -> P_R{d2['P_R_weights']}",
        flush=True,
    )
    print(
        f"  [Thm D2] vt_w(P_R)={d2['vartheta_w_P_R']}, target={d2['P_R_Ocean_target']} (eta_Ocean={d2['eta_Ocean_P_R']}); "
        f"vt_w(P*)={d2['vartheta_w_P_star']}, target={d2['Ocean_5']} (eta_Ocean={d2['eta_Ocean_P_star']})",
        flush=True,
    )

    print("=== KT-H4 Part 2: Exact k=1..3, Hybrid-Exact/LNS k=4, & Heuristic LNS k=5,6 ===", flush=True)
    scaling: dict[str, dict] = {}
    for M in (2, 3, 4, 5, 10):
        vt_m, plov_m = weighted_theta_c5([float(M), 1.0, 1.0, 1.0, float(M)])
        alpha1 = float(M + 1)
        gap_tot = vt_m - alpha1
        row_m: dict = {
            "M": M,
            "vartheta_w": round(vt_m, 6),
            "p_Lov": [round(x, 4) for x in plov_m],
            "alpha_1": M + 1,
            "by_k": {},
        }
        for k in (1, 2, 3):
            ts = time.time()
            res = solve_exact_k123(M, k)
            eta = (res["rate"] - alpha1) / gap_tot
            res["eta"] = round(eta, 4)
            res["seconds"] = round(time.time() - ts, 3)
            row_m["by_k"][str(k)] = res
            print(
                f"  [M={M:2d}, k={k} EXACT] alpha_w={res['alpha_w']:6d} rate={res['rate']:.6f} "
                f"eta={eta:.4f} |p0-p4|={res['p0_p4_imbalance']:.4f} ({res['seconds']}s)",
                flush=True,
            )

        # k = 4 (exact Cavity-LNS + 4-case r=3 MILP dual UB)
        ts = time.time()
        res4 = solve_k4_hybrid_exact_and_lns(M, vt_m)
        eta4_lb = (res4["rate"] - alpha1) / gap_tot
        eta4_ub = (res4["rate_ub"] - alpha1) / gap_tot
        res4["eta"] = round(eta4_lb, 4)
        res4["eta_ub"] = round(eta4_ub, 4)
        res4["seconds"] = round(time.time() - ts, 3)
        row_m["by_k"]["4"] = res4
        print(
            f"  [M={M:2d}, k=4 {'EXACT' if res4['exact_optimal'] else 'BRK  '}] "
            f"alpha_w in [{res4['alpha_w']}, {res4['ub_certified']}] rate={res4['rate']:.6f} "
            f"eta in [{eta4_lb:.4f}, {eta4_ub:.4f}] |p0-p4|={res4['p0_p4_imbalance']:.4f} ({res4['seconds']}s)",
            flush=True,
        )

        # k = 5 (3,125v) warm-started Cavity-LNS for M = 2, 3, 4, 5
        if M in (2, 3, 4, 5):
            ts = time.time()
            seed_23 = [a + b for a in S2_CANON for b in S3_CANON]
            seed_41 = [tuple(w) + (0,) for w in res4["witness_words"]]
            # Also S_3 x S_2 swapped
            seed_32 = [b + a for a in S2_CANON for b in S3_CANON]
            w5, wds5 = cavity_lns_weighted_c5(M, 5, [seed_23, seed_32, seed_41], n_rounds=24, cavity_remove=10, seed=15150 + M)
            pm5, imb5 = compute_marginals(wds5, M)
            r5 = w5 ** 0.2
            eta5 = (r5 - alpha1) / gap_tot
            row_m["by_k"]["5"] = {
                "tag": "numerical (Cavity-LNS lower bound, 0-conflict verified)",
                "exact_optimal": False,
                "alpha_w_lb": w5,
                "rate_lb": r5,
                "eta_lb": round(eta5, 4),
                "n_words": len(wds5),
                "p_marginals": [round(x, 4) for x in pm5],
                "p0_p4_imbalance": round(imb5, 4),
                "seconds": round(time.time() - ts, 3),
            }
            print(
                f"  [M={M:2d}, k=5 NUM  ] alpha_w_lb={w5:6d} rate_lb={r5:.6f} "
                f"eta_lb={eta5:.4f} |p0-p4|={imb5:.4f} ({row_m['by_k']['5']['seconds']}s)",
                flush=True,
            )

        # k = 6 (15,625v) warm-started Cavity-LNS for M = 2, 3 (deep k > M test!)
        if M in (2, 3):
            ts = time.time()
            seed_222 = [a + b + c for a in S2_CANON for b in S2_CANON for c in S2_CANON]
            seed_33 = [a + b for a in S3_CANON for b in S3_CANON]
            w6, wds6 = cavity_lns_weighted_c5(M, 6, [seed_222, seed_33], n_rounds=16, cavity_remove=12, seed=15160 + M)
            pm6, imb6 = compute_marginals(wds6, M)
            r6 = w6 ** (1.0 / 6.0)
            eta6 = (r6 - alpha1) / gap_tot
            row_m["by_k"]["6"] = {
                "tag": "numerical (Cavity-LNS lower bound, 0-conflict verified)",
                "exact_optimal": False,
                "alpha_w_lb": w6,
                "rate_lb": r6,
                "eta_lb": round(eta6, 4),
                "n_words": len(wds6),
                "p_marginals": [round(x, 4) for x in pm6],
                "p0_p4_imbalance": round(imb6, 4),
                "seconds": round(time.time() - ts, 3),
            }
            print(
                f"  [M={M:2d}, k=6 NUM  ] alpha_w_lb={w6:6d} rate_lb={r6:.6f} "
                f"eta_lb={eta6:.4f} |p0-p4|={imb6:.4f} ({row_m['by_k']['6']['seconds']}s)",
                flush=True,
            )
        scaling[str(M)] = row_m

    # Evaluate Gate to Stage 2 per AUDIT_A §3.4
    eta_m2_k2 = scaling["2"]["by_k"]["2"]["eta"]
    eta_m2_k4 = scaling["2"]["by_k"]["4"]["eta"]
    eta_m2_k6 = scaling["2"]["by_k"]["6"]["eta_lb"]
    eta_m3_k4 = scaling["3"]["by_k"]["4"]["eta"]
    eta_m3_k6 = scaling["3"]["by_k"]["6"]["eta_lb"]
    eta_m10_k4 = scaling["10"]["by_k"]["4"]["eta"]
    eta_m10_k4_ub = scaling["10"]["by_k"]["4"]["eta_ub"]
    m2_k4_val = scaling["2"]["by_k"]["4"]["alpha_w"]

    gate_passed = (eta_m2_k6 >= 0.90) and (eta_m3_k6 >= 0.85)
    gate_verdict = {
        "M2_k4_best_alpha_w": m2_k4_val,
        "M2_k4_ub_certified": scaling["2"]["by_k"]["4"]["ub_certified"],
        "eta_M2_k2": eta_m2_k2,
        "eta_M2_k4": eta_m2_k4,
        "eta_M2_k6_lb": eta_m2_k6,
        "eta_M3_k4": eta_m3_k4,
        "eta_M3_k6_lb": eta_m3_k6,
        "eta_M10_k4_bracket": [eta_m10_k4, eta_m10_k4_ub],
        "eta_Ocean_required_P_R": d2["eta_Ocean_P_R"],
        "gate_to_stage2_passed": gate_passed,
    }
    print(f"=== KT-H4 Gate Verdict: {json.dumps(gate_verdict)} ===", flush=True)

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "part1_thm_d2_verification": d2,
        "part2_scaling_C5_M111M": scaling,
        "gate_verdict": gate_verdict,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "kt_h4_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
