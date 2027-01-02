#!/usr/bin/env python3
"""Move 154 DNA/Genomics Scout — Prototype 1:
(1A) Exact Confusable Sardinas-Patterson / Arques-Michel Circular Code Engine on C_5 & C_7
(1B) Exact Exon-Intron Splice-Acceptor Motif Delayed-Separation (Delay=1) Audit & MILP on I_367
(1C) Exact HGP De Bruijn Circulation & Vertex-Potential Dual on B(Z_7, 4) for X_0, U_1352, S_2

Runs strictly single-threaded locally with scipy HiGHS (sparse LP/MILP).
"""
from __future__ import annotations

import json
import math
import time
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
import scipy.sparse as sp

CAMPAIGN_DIR = Path(
    "research/08_open_exploration/2027-01-02_move154-three-door-invention-teams"
)
OUT_JSON = CAMPAIGN_DIR / "data/dna_proto1_splicing_circular_debruijn.json"

U1352_JSON = Path(
    "research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data/t5_dual_cert_U_1352_full.json"
)
D5_M367_TXT = Path(
    "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d5_M367.txt"
)

T_OCEAN = 3.25885888404125
T_367 = 367.0 ** 0.2
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


# ============================================================================
# PART 1A: Exact Confusable Sardinas-Patterson / Circular-Code Automaton
# ============================================================================

def words_confusable(u: tuple[int, ...], v: tuple[int, ...], q: int) -> bool:
    """True iff u and v (same length) are confusable in C_q^{box L}."""
    for a, b in zip(u, v):
        d = abs(a - b)
        if min(d, q - d) > 1:
            return False
    return True


def kraft_perron_rate(lengths: list[int]) -> float:
    """Exact unique positive root r of sum_{L in lengths} r^{-L} = 1."""
    if not lengths:
        return 0.0
    lo, hi = 1.0, float(max(len(lengths), 2))
    while sum(hi ** (-L) for L in lengths) > 1.0:
        hi *= 2.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if sum(mid ** (-L) for L in lengths) > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def check_confusable_sardinas_patterson(words: list[tuple[int, ...]], q: int = 7) -> dict:
    """100% EXACT Confusable Sardinas-Patterson / Flower Automaton verifier.

    Returns:
      - confusably_ud: True iff NO two distinct finite concatenations in words^*
                       of equal total length are confusable in C_q^{box n}.
      - is_circular_dag: True iff confusably_ud AND the reachable overhang graph is a DAG
                         (guaranteed finite synchronization delay max_delay < inf!).
      - max_delay_steps: longest overhang transition path (if DAG), else -1.
      - n_overhang_states: number of reachable overhang states.
      - rate: exact Kraft-Perron root r solving sum r^{-|w|} = 1.
    """
    words = list(words)
    if len(set(words)) != len(words):
        return {"confusably_ud": False, "is_circular_dag": False, "reason": "duplicate_word", "rate": 0.0}

    # Index words by length
    by_len: dict[int, list[tuple[int, ...]]] = defaultdict(list)
    for w in words:
        by_len[len(w)].append(w)

    # Initial overhang states from INIT: distinct u, v with |u| <= |v| and u ~ v[:|u|]
    init_states: set[tuple[int, ...]] = set()
    for i, u in enumerate(words):
        for j in range(i + 1, len(words)):
            v = words[j]
            if len(u) == len(v):
                if words_confusable(u, v, q):
                    return {
                        "confusably_ud": False,
                        "is_circular_dag": False,
                        "reason": "same_len_conflict",
                        "witness": (u, v),
                        "rate": 0.0,
                    }
            else:
                short, long_w = (u, v) if len(u) < len(v) else (v, u)
                if words_confusable(short, long_w[: len(short)], q):
                    init_states.add(long_w[len(short) :])

    # BFS over overhang states r -> r'
    adj: dict[tuple[int, ...], set[tuple[int, ...]]] = defaultdict(set)
    visited: set[tuple[int, ...]] = set(init_states)
    queue: deque[tuple[int, ...]] = deque(init_states)

    while queue:
        r = queue.popleft()
        lr = len(r)
        for w in words:
            lw = len(w)
            m = min(lr, lw)
            if not words_confusable(r[:m], w[:m], q):
                continue
            if lr == lw:
                # Reached ALIGNED_DIFF: two distinct equal-length concatenations are confusable!
                return {
                    "confusably_ud": False,
                    "is_circular_dag": False,
                    "reason": "aligned_diff_reachable",
                    "collision_overhang": r,
                    "collision_word": w,
                    "n_overhang_states": len(visited),
                    "rate": 0.0,
                }
            nxt = r[lw:] if lr > lw else w[lr:]
            adj[r].add(nxt)
            if nxt not in visited:
                visited.add(nxt)
                queue.append(nxt)

    # Check if directed graph (visited, adj) is a DAG (circular finite-delay property!)
    indeg = {u: 0 for u in visited}
    for u in visited:
        for v in adj[u]:
            indeg[v] += 1
    dq = deque([u for u, d in indeg.items() if d == 0])
    topo = []
    depth = {u: 1 for u in visited}
    while dq:
        u = dq.popleft()
        topo.append(u)
        for v in adj[u]:
            if depth[u] + 1 > depth[v]:
                depth[v] = depth[u] + 1
            indeg[v] -= 1
            if indeg[v] == 0:
                dq.append(v)

    is_dag = len(topo) == len(visited)
    max_delay = max(depth.values()) if (is_dag and visited) else (0 if not visited else -1)
    rate = kraft_perron_rate([len(w) for w in words])
    return {
        "confusably_ud": True,
        "is_circular_dag": is_dag,
        "max_delay_steps": max_delay,
        "n_overhang_states": len(visited),
        "n_init_overhangs": len(init_states),
        "rate": rate,
    }


def run_part1a_circular_codes() -> dict:
    print("=== PART 1A: Exact Confusable Sardinas-Patterson / Circular Codes on C_5 & C_7 ===")
    out: dict = {}

    # Calibration self-tests on C_5
    c5_opt = [(t, (2 * t) % 5) for t in range(5)]
    res_c5 = check_confusable_sardinas_patterson(c5_opt, q=5)
    assert res_c5["confusably_ud"] and abs(res_c5["rate"] - math.sqrt(5.0)) < 1e-12
    res_c5_bad = check_confusable_sardinas_patterson([(0,), (0, 2), (2,)], q=5)
    # Check: (0,)(2,) = (0,2) collides with (0,2)!
    assert not res_c5_bad["confusably_ud"]
    print(f"  [Calib C_5] opt_5 rate={res_c5['rate']:.6f} (PASS), bad_ud caught={not res_c5_bad['confusably_ud']} (PASS)")
    out["calib_c5"] = {"opt_5": res_c5, "bad_ud_caught": not res_c5_bad["confusably_ud"]}

    # Test 1: Can a variable-length {1, 2} confusable UD / circular code on C_7 beat sqrt(10) = 3.162278?
    # Build canonical I_10 in C_7^2 (10 words) and test exact Sardinas-Patterson search over {1, 2}
    # Notice: in C_7^2, alpha = 10: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)? check!}
    # Exact optimal 10-IS in C_7^2: (t, floor(7t/3)?) Let's verify exact 10-IS:
    i10 = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (4, 5), (5, 3)]
    # Let's find an exact 10-IS cleanly:
    # Known exact 10-IS in C_7^2: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(5,0)}? Check (5,0)-(0,0) d=(2,0) ok, (5,0)-(4,6) d=(1,1) BAD!
    # Standard exact 10-IS in C_7^2:
    # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,3),(4,5),(5,1) -> check!
    # Better: solve exact 10-IS via MILP or explicit cyclic shift: (0,0),(1,3),(2,6),(3,2),(4,5),(5,1),(6,4) is 7;
    # explicit 10-IS:
    cand10 = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 1), (4, 3), (4, 6), (5, 4)]
    # Verify or pick exact 10-IS via tiny MILP on 49 vertices!
    c_obj = -np.ones(49)
    verts2 = [(i, j) for i in range(7) for j in range(7)]
    edges2 = []
    for a in range(49):
        for b in range(a + 1, 49):
            if words_confusable(verts2[a], verts2[b], 7):
                edges2.append((a, b))
    rows_e = np.repeat(np.arange(len(edges2)), 2)
    cols_e = np.array([x for e in edges2 for x in e])
    A_e = sp.csc_matrix((np.ones(len(rows_e)), (rows_e, cols_e)), shape=(len(edges2), 49))
    sol10 = milp(c=c_obj, integrality=np.ones(49), bounds=Bounds(0, 1), constraints=LinearConstraint(A_e, -np.inf, 1.0))
    i10 = [verts2[i] for i in range(49) if sol10.x[i] > 0.5]
    assert len(i10) == 10
    r10 = check_confusable_sardinas_patterson(i10, q=7)
    assert r10["confusably_ud"] and abs(r10["rate"] - math.sqrt(10.0)) < 1e-12

    # Test ALL non-empty subsets of length-1 words S1 (only 1..3 independent letters, since alpha(C_7)=3!)
    # paired with maximum compatible length-2 words under:
    #   (a) ZERO-DELAY (prefix-free): no w2 starts confusable with any w1 in S1
    #   (b) DELAY >= 1 (CONFUSABLE UD / CIRCULAR CODE): exact Sardinas-Patterson!
    # For each canonical independent set S1 of size 1, 2, 3 in C_7:
    s1_reps = [
        ("S1={0}", [(0,)]),
        ("S1={0,2}", [(0,), (2,)]),
        ("S1={0,3}", [(0,), (3,)]),
        ("S1={0,2,4}", [(0,), (2,), (4,)]),
    ]
    # Also test exact best variable-length {1, 2} code with delay>=1!
    # Key theorem for {1,2} UD with S1 fixed:
    # Suppose S1 is fixed (len 1). Any len-2 word (a, b) with a ~ S1 generates initial overhang (b,)!
    # To avoid ALIGNED_DIFF in 1 step, we MUST forbid (b,) ~ S1!
    # Wait: if (b,) is NOT confusable with S1, then from overhang (b,) what transitions exist?
    # Only to len-2 words (c, d) with c ~ b -> next overhang (d,)!
    # So to stay confusably UD (NO path from INIT_OUT to S1), the safe overhang set R_safe (disjoint from N[S1])
    # can transition only within R_safe!
    # Compute EXACT maximum rate for each S1 via MILP on 49 vertices for BOTH delay=0 AND delay>=1!
    len12_results = {}
    for label, s1_words in s1_reps:
        s1_set = {w[0] for w in s1_words}
        blocked_letters = { (a + d) % 7 for a in s1_set for d in (-1, 0, 1) }
        safe_letters = set(range(7)) - blocked_letters

        # Delay=0 (prefix-free): only len-2 words (a,b) with a in safe_letters
        avail_d0 = [i for i, (a, b) in enumerate(verts2) if a in safe_letters]
        # Solve exact MIS on avail_d0
        if avail_d0:
            sub_map = {v: idx for idx, v in enumerate(avail_d0)}
            sub_edges = [(sub_map[u], sub_map[v]) for u, v in edges2 if u in sub_map and v in sub_map]
            if sub_edges:
                re = np.repeat(np.arange(len(sub_edges)), 2)
                ce = np.array([x for e in sub_edges for x in e])
                Ae = sp.csc_matrix((np.ones(len(re)), (re, ce)), shape=(len(sub_edges), len(avail_d0)))
                sol = milp(-np.ones(len(avail_d0)), integrality=np.ones(len(avail_d0)), bounds=Bounds(0, 1), constraints=LinearConstraint(Ae, -np.inf, 1.0))
                w2_d0 = [verts2[avail_d0[i]] for i in range(len(avail_d0)) if sol.x[i] > 0.5]
            else:
                w2_d0 = [verts2[i] for i in avail_d0]
        else:
            w2_d0 = []
        chk_d0 = check_confusable_sardinas_patterson(s1_words + w2_d0, q=7)

        # Delay>=1 (Confusable UD with safe invariant overhang set R subseteq safe_letters):
        # Any len-2 word (a, b) is legal if:
        #   - a in safe_letters (does not trigger overhang from INIT, UNLESS a ~ R!), OR
        #   - a in blocked_letters AND b in R (triggers overhang b in R!),
        #   AND for every (a, b) with a in N[R], we must have b in R (so R stays invariant and never hits N[S1]!).
        # Enumerate ALL nonempty subsets R subseteq safe_letters! (|safe_letters| <= 4 -> at most 15 subsets!)
        best_ud_rate = chk_d0["rate"]
        best_ud_info = {"R": [], "n_w2": len(w2_d0), "check": chk_d0}
        safe_list = sorted(safe_letters)
        for mask in range(1, 1 << len(safe_list)):
            R = {safe_list[k] for k in range(len(safe_list)) if (mask >> k) & 1}
            N_R = { (r + d) % 7 for r in R for d in (-1, 0, 1) }
            # A len-2 word (a, b) is allowed iff:
            #   (if a in blocked_letters -> b in R) AND (if a in N_R -> b in R)
            avail = [
                i for i, (a, b) in enumerate(verts2)
                if ((a not in blocked_letters) or (b in R)) and ((a not in N_R) or (b in R))
            ]
            if not avail:
                continue
            sub_map = {v: idx for idx, v in enumerate(avail)}
            sub_edges = [(sub_map[u], sub_map[v]) for u, v in edges2 if u in sub_map and v in sub_map]
            if sub_edges:
                re = np.repeat(np.arange(len(sub_edges)), 2)
                ce = np.array([x for e in sub_edges for x in e])
                Ae = sp.csc_matrix((np.ones(len(re)), (re, ce)), shape=(len(sub_edges), len(avail)))
                sol = milp(-np.ones(len(avail)), integrality=np.ones(len(avail)), bounds=Bounds(0, 1), constraints=LinearConstraint(Ae, -np.inf, 1.0))
                w2 = [verts2[avail[i]] for i in range(len(avail)) if sol.x[i] > 0.5]
            else:
                w2 = [verts2[i] for i in avail]
            chk = check_confusable_sardinas_patterson(s1_words + w2, q=7)
            assert chk["confusably_ud"], f"Bug in invariant R={R}: {chk}"
            if chk["rate"] > best_ud_rate + 1e-12:
                best_ud_rate = chk["rate"]
                best_ud_info = {"R": sorted(R), "n_w2": len(w2), "check": chk}

        # Also test strict CIRCULAR (DAG, acyclic overhang graph!) — i.e., if a in N_R, NO transition back to R (b in R_next with strict order)!
        # Check if best_ud_info is already DAG or cyclic:
        print(
            f"  [{label}] delay=0: |W2|={len(w2_d0)} rate={chk_d0['rate']:.6f} | "
            f"delay>=1 (EXACT OPT over R): |W2|={best_ud_info['n_w2']} R={best_ud_info['R']} "
            f"rate={best_ud_rate:.6f} (DAG={best_ud_info['check']['is_circular_dag']}, "
            f"delay={best_ud_info['check']['max_delay_steps']}) [vs sqrt(10)={math.sqrt(10):.6f}]"
        )
        len12_results[label] = {
            "delay0": {"n_w2": len(w2_d0), "rate": chk_d0["rate"]},
            "delay_ge_1_opt": {
                "R": best_ud_info["R"],
                "n_w2": best_ud_info["n_w2"],
                "rate": best_ud_rate,
                "is_circular_dag": best_ud_info["check"]["is_circular_dag"],
                "max_delay_steps": best_ud_info["check"]["max_delay_steps"],
                "n_overhang_states": best_ud_info["check"]["n_overhang_states"],
            },
        }
    out["c7_len12_exact"] = len12_results

    # Test 2: Exact 2-state Splicing on C_7^2 (10-IS + length-1 frameshift to acceptor motif S!)
    # Check if on C_7^2, a 1-pitch frameshift with splice-acceptor motif S beats sqrt(10) = 3.162278!
    best_2d_splice = {"rate": math.sqrt(10.0)}
    for axis in (0, 1):
        in_ax = 1 - axis
        for s_mask in range(1, 128):
            S = {k for k in range(7) if (s_mask >> k) & 1}
            N_S = {(a + d) % 7 for a in S for d in (-1, 0, 1)}
            # For each length-1 frameshift y in Z_7, deletions in i10 are {x in i10 : x[axis] ~ y and x[in_ax] in N_S}
            # Try adding 1 frameshift y transitioning to S (using remaining i10 words starting in S!)
            for y in range(7):
                del_set = {idx for idx, x in enumerate(i10) if min(abs(x[axis] - y), 7 - abs(x[axis] - y)) <= 1 and x[in_ax] in N_S}
                rem = [x for idx, x in enumerate(i10) if idx not in del_set]
                c_S = sum(1 for x in rem if x[0] in S)
                # Characteristic eq: 1 = |rem| r^{-2} + c_S r^{-3}  (1 len-1 edge ALL->S + c_S len-2 edges S->ALL!)
                # Exact root of r^3 - |rem| r - c_S = 0:
                if c_S == 0:
                    continue
                lo, hi = 1.0, 4.0
                for _ in range(80):
                    mid = 0.5 * (lo + hi)
                    if len(rem) * mid**(-2) + c_S * mid**(-3) > 1.0:
                        lo = mid
                    else:
                        hi = mid
                r = 0.5 * (lo + hi)
                if r > best_2d_splice["rate"] + 1e-12:
                    best_2d_splice = {
                        "rate": r,
                        "axis": axis,
                        "y": y,
                        "S": sorted(S),
                        "deleted": len(del_set),
                        "rem": len(rem),
                        "c_S": c_S,
                    }
    print(f"  [2D Splice-Acceptor on I_10] best single-frameshift rate={best_2d_splice['rate']:.6f} vs sqrt(10)={math.sqrt(10):.6f} | {best_2d_splice}")
    out["c7_2d_splice_i10"] = best_2d_splice
    return out


# ============================================================================
# PART 1B: Exact Exon-Intron Splice-Acceptor Motif Delayed-Separation on I_367
# ============================================================================

def load_i367() -> list[tuple[int, int, int, int, int]]:
    pts = []
    for line in D5_M367_TXT.read_text().splitlines():
        s = line.strip()
        if s:
            t = tuple(int(v) for v in s.split())
            assert len(t) == 5
            pts.append(t)
    assert len(pts) == 367
    # Verify exact 0 conflicts in C_7^5!
    arr = np.array(pts, dtype=np.int8)
    adj = np.ones((367, 367), dtype=bool)
    for j in range(5):
        diff = np.abs(arr[:, j : j + 1] - arr[None, :, j])
        dist = np.minimum(diff, 7 - diff)
        adj &= dist <= 1
    np.fill_diagonal(adj, False)
    assert int(adj.sum()) == 0, "I_367 has conflicts!"
    return pts


def run_part1b_splicing_i367() -> dict:
    print("\n=== PART 1B: Exon-Intron Splice-Acceptor Motif Delayed-Separation (Delay=1) on I_367 ===")
    t0 = time.time()
    X0 = load_i367()
    arr = np.array(X0, dtype=np.int8)  # 367 x 5

    # Precompute c_S(in_ax, S) = #{x in X0 : x[in_ax] in S}
    # For each axis ax in 0..4 (the 5th overhang coordinate), enumerate all 2,401 4-pitch prefixes y in Z_7^4!
    # Wait: for each y, compute its hit-list of X0 words (those matching y on the 4 remaining coords)!
    # Note: min degree in Move 153 Probe IIb was 6 across all 12,005 1-star lines. Check here too!
    coords4 = np.array(
        [[(idx // (7**j)) % 7 for j in range(4)] for idx in range(2401)],
        dtype=np.int8,
    )

    # Precompute C_7^4 adjacency for MILP clusters (only needed on active candidate subsets)
    all_single_best = []
    min_deg_total = 999
    deg_hist_ax0: dict[int, int] = defaultdict(int)

    # For each motif size k = 1..6, track the absolute best single (ax, y, S) surplus at r = 367^{1/5}
    best_by_S_size: dict[int, dict] = {}

    # Precompute 127 non-empty masks of Z_7 and their closed neighborhood masks N[S]
    n_mask_table = np.zeros(128, dtype=np.int32)
    pop_table = np.zeros(128, dtype=np.int32)
    for m in range(1, 128):
        pop_table[m] = bin(m).count("1")
        nm = 0
        for a in range(7):
            if (m >> a) & 1:
                for d in (-1, 0, 1):
                    nm |= 1 << ((a + d) % 7)
        n_mask_table[m] = nm

    # Max c_S over all 5 choices of entry axis in_ax (since we can cyclically permute the next block!)
    ax_counts = np.zeros((5, 7), dtype=np.int32)
    for j in range(5):
        for a in range(7):
            ax_counts[j, a] = int(np.sum(arr[:, j] == a))
    # For each mask m, max_cS[m] = max_{in_ax} sum_{a in S} ax_counts[in_ax, a]
    max_cS = np.zeros(128, dtype=np.int32)
    best_in_ax = np.zeros(128, dtype=np.int32)
    for m in range(1, 128):
        best_v, best_a = -1, 0
        for j in range(5):
            v = sum(int(ax_counts[j, a]) for a in range(7) if (m >> a) & 1)
            if v > best_v:
                best_v, best_a = v, j
        max_cS[m] = best_v
        best_in_ax[m] = best_a

    # Evaluate ALL 5 axes x 2,401 4-prefixes = 12,005 1-star lines!
    # Store per-(ax, y) the exact multiset of 5th-coord hits: counts_5th[2401, 7]
    r_base = T_367
    r_base4 = r_base ** 4  # 112.6525
    r_ocean4 = T_OCEAN ** 4  # 112.7897

    # Also collect candidate lists for exact MILP cluster optimization on ax=0..4!
    best_milp_configs = []

    for ax in range(5):
        rem_axes = [j for j in range(5) if j != ax]
        X_rem = arr[:, rem_axes]  # 367 x 4
        X_5th = arr[:, ax]        # 367

        # Compute hit matrix H: (2401, 367) bool where H[y, i] iff X_rem[i] ~ coords4[y]
        H = np.ones((2401, 367), dtype=bool)
        for k in range(4):
            diff = np.abs(coords4[:, k : k + 1] - X_rem[None, :, k])
            dist = np.minimum(diff, 7 - diff)
            H &= dist <= 1
        degs = H.sum(axis=1)
        min_deg_total = min(min_deg_total, int(degs.min()))
        if ax == 0:
            for d in degs:
                deg_hist_ax0[int(d)] += 1

        # Count hits per 5th-coordinate value: C5[y, v] = #{i : H[y, i] and X_5th[i] == v}
        C5 = np.zeros((2401, 7), dtype=np.int32)
        for v in range(7):
            mask_v = X_5th == v
            C5[:, v] = H[:, mask_v].sum(axis=1)

        # For every mask m in 1..127, deletions d(y, m) = sum_{v in N[S]} C5[y, v]!
        # Vectorize across all 127 masks:
        M_ns = np.array([[(n_mask_table[m] >> v) & 1 for v in range(7)] for m in range(1, 128)], dtype=np.int32)  # 127 x 7
        D_mat = C5 @ M_ns.T  # (2401, 127): exact deletion count for every (y, S)!

        # Check min deletion count per motif size!
        for mi in range(127):
            m = mi + 1
            k_sz = int(pop_table[m])
            min_d = int(D_mat[:, mi].min())
            y_best = int(np.argmin(D_mat[:, mi]))
            cS = int(max_cS[m])
            surp_367 = cS / r_base4 - min_d
            surp_ocean = cS / r_ocean4 - min_d
            # Exact deletion-adjusted 2-state Perron root (recomputing exact remaining cS after deleting D(y,S)!):
            del_idx = np.where(H[y_best] & (((n_mask_table[m] >> X_5th) & 1) == 1))[0]
            rem_mask = np.ones(367, dtype=bool)
            rem_mask[del_idx] = False
            in_ax = int(best_in_ax[m])
            cS_exact = int(np.sum(((m >> arr[rem_mask, in_ax]) & 1) == 1))
            n_rem = 367 - len(del_idx)
            # Root of n_rem * r^{-5} + cS_exact * r^{-9} = 1:
            lo, hi = 2.0, 4.0
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                if n_rem * mid**(-5) + cS_exact * mid**(-9) > 1.0:
                    lo = mid
                else:
                    hi = mid
            r_exact = 0.5 * (lo + hi)

            rec = {
                "ax": ax,
                "in_ax": in_ax,
                "y": [int(v) for v in coords4[y_best]],
                "S": [a for a in range(7) if (m >> a) & 1],
                "S_mask": m,
                "S_size": k_sz,
                "min_del": min_d,
                "cS_unadjusted": cS,
                "cS_exact": cS_exact,
                "surplus_at_367": surp_367,
                "surplus_at_ocean": surp_ocean,
                "exact_2state_rate": r_exact,
                "total_hits_y": int(degs[y_best]),
            }
            if k_sz not in best_by_S_size or surp_367 > best_by_S_size[k_sz]["surplus_at_367"]:
                best_by_S_size[k_sz] = rec

        # Save ax=0..4 exact MILP test data!
        if ax == 0:
            H_by_ax = {}
            X5_by_ax = {}
        H_by_ax[ax] = H
        X5_by_ax[ax] = X_5th

    print(f"  Global min 1-star degree on I_367 across all 12,005 lines: {min_deg_total} (Move 153 Probe IIb = 6)")
    print("  Best SINGLE length-4 splice-exon (y, S) across all 12,005 lines x 127 motifs:")
    for k_sz in sorted(best_by_S_size):
        r = best_by_S_size[k_sz]
        print(
            f"    |S|={k_sz} S={r['S']} ax={r['ax']} y={r['y']}: "
            f"min_del={r['min_del']} (of {r['total_hits_y']} hits), cS={r['cS_unadjusted']} (adj {r['cS_exact']}), "
            f"surplus@367={r['surplus_at_367']:+.4f}, exact_rate={r['exact_2state_rate']:.6f} [vs 367^(1/5)={T_367:.6f}]"
        )

    print("\n  Running EXACT Full-Z_7^4 (all 2,401 prefixes, box-disjointness) MILP Cluster Audit:")
    # Precompute 2401 x 2401 sparse box-incidence matrix B4: B4[c, y] = 1 iff c in Q_4(y) = prod (y_k + {0,1} mod 7)
    b_rows, b_cols = [], []
    for yi in range(2401):
        c0, c1, c2, c3 = (int(v) for v in coords4[yi])
        for d0 in (0, 1):
            a0 = (c0 + d0) % 7
            for d1 in (0, 1):
                a1 = (c1 + d1) % 7
                for d2 in (0, 1):
                    a2 = (c2 + d2) % 7
                    for d3 in (0, 1):
                        a3 = (c3 + d3) % 7
                        ci = a0 + 7 * a1 + 49 * a2 + 343 * a3
                        b_rows.append(ci)
                        b_cols.append(yi)
    B4 = sp.csc_matrix((np.ones(len(b_rows), dtype=float), (b_rows, b_cols)), shape=(2401, 2401))

    # Test BOTH ax=0 canonical arcs AND the exact winning (ax, S) motifs for |S|=1,2,3,4!
    test_motifs = [
        ("ax0_arc1_{0}", 0, [0]),
        ("ax0_arc2_{0,1}", 0, [0, 1]),
        ("ax0_arc3_{0,1,2}", 0, [0, 1, 2]),
        ("ax0_arc4_{0,1,2,3}", 0, [0, 1, 2, 3]),
        ("ax0_arc5_{0,1,2,3,4}", 0, [0, 1, 2, 3, 4]),
    ]
    for k_sz in (1, 2, 3, 4):
        r = best_by_S_size[k_sz]
        test_motifs.append((f"best_sz{k_sz}_ax{r['ax']}_S{r['S']}", r["ax"], r["S"]))
    cluster_results = {}
    for m_name, ax_m, S_list in test_motifs:
        m_mask = sum(1 << a for a in S_list)
        nm_mask = int(n_mask_table[m_mask])
        cS_val = int(max_cS[m_mask])
        H_cur = H_by_ax[ax_m]
        X5_cur = X5_by_ax[ax_m]
        active_x = np.where(((nm_mask >> X5_cur) & 1) == 1)[0]
        H_sub = H_cur[:, active_x]  # 2401 x n_act
        n_act = len(active_x)
        ys_idx, xs_idx = np.where(H_sub)
        n_inc = len(ys_idx)

        n_vars = 2401 + n_act
        inc_rows = np.arange(n_inc)
        A_inc = sp.csc_matrix(
            (np.concatenate([np.ones(n_inc), -np.ones(n_inc)]), (np.concatenate([inc_rows, inc_rows]), np.concatenate([ys_idx, 2401 + xs_idx]))),
            shape=(n_inc, n_vars),
        )
        A_box = sp.hstack([B4, sp.csc_matrix((2401, n_act))], format="csc")
        A_all = sp.vstack([A_box, A_inc], format="csc")
        ub_all = np.concatenate([np.ones(2401), np.zeros(n_inc)])

        motif_rec = {"ax": ax_m, "S": S_list, "N_S_size": bin(nm_mask).count("1"), "cS": cS_val, "n_active_X0": int(n_act)}
        for r_label, r_val in [("r_367", T_367), ("r_ocean", T_OCEAN), ("r_vartheta", VARTHETA_C7)]:
            w_y = cS_val / (r_val ** 4)
            c_vec = np.concatenate([-np.full(2401, w_y), np.ones(n_act)])
            res_lp = linprog(c=c_vec, A_ub=A_all, b_ub=ub_all, bounds=(0.0, 1.0), method="highs")
            lp_surplus = float(-res_lp.fun) if res_lp.success else float("nan")
            n_y_frac = float(res_lp.x[:2401].sum()) if res_lp.success else 0.0
            n_z_frac = float(res_lp.x[2401:].sum()) if res_lp.success else 0.0
            entry = {
                "w_y": w_y,
                "lp_max_surplus": lp_surplus,
                "lp_sum_y": n_y_frac,
                "lp_sum_z": n_z_frac,
            }
            if lp_surplus > 1e-6:
                res_mip = milp(
                    c=c_vec,
                    integrality=np.ones(n_vars),
                    bounds=Bounds(0.0, 1.0),
                    constraints=LinearConstraint(A_all, -np.inf, ub_all),
                    options={"mip_rel_gap": 0.0, "time_limit": 20.0},
                )
                mip_surp = float(-res_mip.fun) if res_mip.x is not None else float("nan")
                mip_y = int(round(float(res_mip.x[:2401].sum()))) if res_mip.x is not None else 0
                mip_z = int(round(float(res_mip.x[2401:].sum()))) if res_mip.x is not None else 0
                entry.update({
                    "mip_status": int(res_mip.status),
                    "mip_optimal": bool(res_mip.status == 0),
                    "mip_max_surplus": mip_surp,
                    "mip_count_y": mip_y,
                    "mip_count_z": mip_z,
                })
                if mip_surp > 1e-6 and r_label == "r_367":
                    # Compute EXACT deletion-adjusted 2-state Perron root and save witness!
                    y_sel = np.where(res_mip.x[:2401] > 0.5)[0]
                    z_sel_local = np.where(res_mip.x[2401:] > 0.5)[0]
                    del_global = set(int(active_x[i]) for i in z_sel_local)
                    rem_mask = np.ones(367, dtype=bool)
                    for dg in del_global:
                        rem_mask[dg] = False
                    in_ax = int(best_in_ax[m_mask])
                    cS_adj = int(np.sum(((m_mask >> arr[rem_mask, in_ax]) & 1) == 1))
                    n_rem = 367 - len(del_global)
                    lo, hi = 2.0, 4.0
                    for _ in range(80):
                        mid = 0.5 * (lo + hi)
                        if n_rem * mid**(-5) + len(y_sel) * cS_adj * mid**(-9) > 1.0:
                            lo = mid
                        else:
                            hi = mid
                    r_exact = 0.5 * (lo + hi)
                    entry["exact_adj_cS"] = cS_adj
                    entry["exact_adj_rate"] = r_exact
                    entry["witness_y_coords"] = [[int(v) for v in coords4[yi]] for yi in y_sel[:30]]
            motif_rec[r_label] = entry
        print(
            f"    [{m_name}] |N[S]|={motif_rec['N_S_size']}, cS={cS_val}, w@367={motif_rec['r_367']['w_y']:.4f} | "
            f"LP@367={motif_rec['r_367']['lp_max_surplus']:+.4f}"
            + (
                f" -> MIP={motif_rec['r_367']['mip_max_surplus']:+.4f} (opt={motif_rec['r_367']['mip_optimal']}, |Y|={motif_rec['r_367']['mip_count_y']}, |Z|={motif_rec['r_367']['mip_count_z']}"
                + (f", EXACT_RATE={motif_rec['r_367']['exact_adj_rate']:.6f}!!" if "exact_adj_rate" in motif_rec["r_367"] else "")
                + ")"
                if "mip_max_surplus" in motif_rec["r_367"]
                else ""
            )
            + f" | LP@vt={motif_rec['r_vartheta']['lp_max_surplus']:+.4f}"
        )
        cluster_results[m_name] = motif_rec

    return {
        "min_1star_deg_all_12005": min_deg_total,
        "deg_hist_ax0": dict(sorted(deg_hist_ax0.items())),
        "best_single_by_S_size": best_by_S_size,
        "exact_full_Z7_4_cluster_audit_ax0": cluster_results,
        "elapsed_sec": round(time.time() - t0, 3),
    }


# ============================================================================
# PART 1C: Exact HGP De Bruijn Circulation & Vertex-Potential Dual on B(Z_7, 4)
# ============================================================================

def box5(x: int) -> list[int]:
    out = [x]
    for p in (1, 7, 49, 343, 2401):
        out += [j + (p if j // p % 7 != 6 else -6 * p) for j in out]
    return out


def cyclic_shift5(x: int) -> int:
    # Shift digits: (a0, a1, a2, a3, a4) -> (a1, a2, a3, a4, a0)
    return (x // 7) + (x % 7) * 2401


def solve_debruijn_flow_and_potential(words: list[int], label: str) -> dict:
    """Solve EXACT De Bruijn Circulation LP on B(Z_7, 4) AND extract its exact dual
    (packing alpha_x >= 0 + De Bruijn vertex potential phi(y) on Z_7^4)!

    Primal (Circulation Cover):
      min  sum_{e in Z_7^5} w_e
      s.t. w_e >= 0
           sum_{e in Q(x)} w_e >= 1   for all x in words
           sum_{a} w(a, y) - sum_{b} w(y, b) = 0  for all y in Z_7^4  (Kirchhoff on B(7,4))

    Dual (De Bruijn Potential-Shifted Packing):
      max  sum_{x in words} alpha_x
      s.t. alpha_x >= 0
           sum_{x : e in Q(x)} alpha_x <= 1 + phi(e // 7) - phi(e % 2401)  for all e in Z_7^5
    """
    t0 = time.time()
    m = len(words)
    N = 7**5  # 16,807 edges

    # Build box covering matrix A_cov (m x N): -A_cov @ w <= -1
    cov_rows = np.repeat(np.arange(m), 32)
    cov_cols = np.empty(32 * m, dtype=np.int32)
    for i, x in enumerate(words):
        cov_cols[32 * i : 32 * (i + 1)] = box5(x)
    A_ub = sp.csc_matrix((-np.ones(len(cov_rows)), (cov_rows, cov_cols)), shape=(m, N))
    b_ub = -np.ones(m)

    # Build Kirchhoff flow conservation matrix A_eq (2401 x N):
    # edge e = a0 + 7*a1 + 49*a2 + 343*a3 + 2401*a4
    # prefix4 = e % 2401, suffix4 = e // 7
    # Drop row 0 (redundant since sum of all rows == 0) to keep full row rank!
    edges = np.arange(N, dtype=np.int32)
    pref = edges % 2401
    suff = edges // 7
    eq_r = np.concatenate([pref, suff])
    eq_c = np.concatenate([edges, edges])
    eq_v = np.concatenate([np.ones(N), -np.ones(N)])
    A_eq_full = sp.csc_matrix((eq_v, (eq_r, eq_c)), shape=(2401, N))
    A_eq = A_eq_full[1:, :]  # 2400 x 16807
    b_eq = np.zeros(2400)

    res = linprog(
        c=np.ones(N),
        A_ub=A_ub,
        b_ub=b_ub,
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=(0.0, None),
        method="highs",
    )
    assert res.success, f"LP failed for {label}: {res.message}"

    w = res.x
    # Verify primal feasibility (minimum box coverage and Kirchhoff balance error)
    cov = (-A_ub) @ w
    min_cov = float(cov.min())
    bal_err = float(np.max(np.abs(A_eq_full @ w)))
    primal_ub = float(w.sum()) / min_cov

    # Extract EXACT dual variables from HiGHS marginals!
    # In scipy linprog:
    #   ineqlin.marginals <= 0 for -A_cov w <= -1  => alpha = -ineqlin.marginals >= 0
    #   eqlin.marginals = phi[1:] (with phi[0] = 0)
    alpha = np.maximum(0.0, -res.ineqlin.marginals)
    phi = np.zeros(2401, dtype=float)
    phi[1:] = res.eqlin.marginals

    # Independently verify dual feasibility: load(e) = sum_{x: e in Q(x)} alpha_x <= 1 + (A_eq_full^T phi)_e
    load = ((-A_ub).T) @ alpha
    # Check sign of grad_phi: dual constraint for min c^T w s.t. A_ub w <= b_ub, A_eq w = 0 is:
    # A_ub^T y_ub + A_eq^T y_eq <= c  => -A_cov^T (-alpha) + A_eq^T phi <= 1
    #Wait: y_ub = -alpha <= 0, so A_ub^T y_ub = (-A_cov)^T (-alpha) = +A_cov^T alpha = load!
    # Thus load + A_eq^T phi <= 1  => load <= 1 - (A_eq_full^T phi)!
    grad_phi = -(A_eq_full.T @ phi)
    cap_e = 1.0 + grad_phi
    max_dual_viol = float(np.max(load - cap_e))
    # Rigorous dual LB: scale alpha by 1 / max(1, max(load / cap_e))? Note cap_e can be < 0 on unused edges,
    # so rigorous dual LB uses shifting: sum alpha - max(0, max(load - cap_e)) * sum w? Actually wait:
    # For any dual (alpha, phi) with max_dual_viol <= 1e-9, check sum alpha directly!
    dual_obj = float(alpha.sum())
    # Exact rigorous dual LB without trust: if load(e) <= 1 + grad_phi(e) + eps for all e,
    # then for any primal feasible w: sum alpha <= sum w * (1 + eps) => primal_opt >= dual_obj / (1 + max(0, max_dual_viol))!
    dual_lb = dual_obj / (1.0 + max(0.0, max_dual_viol))

    # Overloaded cell anatomy (cells where load(e) > 1.0 + 1e-6!)
    overloaded = load > 1.0 + 1e-6
    n_overloaded = int(overloaded.sum())
    max_load = float(load.max())
    min_cap = float(cap_e.min())
    max_cap = float(cap_e.max())
    phi_span = float(phi.max() - phi.min())
    # How much total excess load above 1.0 is carried by overloaded cells?
    total_excess_load = float(np.sum(np.maximum(0.0, load - 1.0)))
    # Active words in dual packing alpha > 1e-6
    n_active_alpha = int(np.sum(alpha > 1e-6))
    # Active edges in primal flow w > 1e-9
    n_active_flow = int(np.sum(w > 1e-9))

    # Also compute ALIGNED box cover (no Kirchhoff constraint!) for direct comparison!
    res_aligned = linprog(
        c=np.ones(N),
        A_ub=A_ub,
        b_ub=b_ub,
        bounds=(0.0, None),
        method="highs",
    )
    aligned_val = float(res_aligned.fun)

    info = {
        "label": label,
        "n_words": m,
        "aligned_cover": aligned_val,
        "aligned_root5": aligned_val ** 0.2,
        "debruijn_flow_primal_ub": primal_ub,
        "debruijn_flow_dual_lb": dual_lb,
        "debruijn_flow_root5": primal_ub ** 0.2,
        "jump_over_aligned": primal_ub - aligned_val,
        "primal_bal_err": bal_err,
        "dual_max_viol": max_dual_viol,
        "n_active_flow_edges": n_active_flow,
        "n_active_alpha_words": n_active_alpha,
        "max_alpha": float(alpha.max()),
        "n_overloaded_cells_gt1": n_overloaded,
        "max_cell_load": max_load,
        "total_excess_load_gt1": total_excess_load,
        "phi_span": phi_span,
        "cap_minmax": [min_cap, max_cap],
        "elapsed_sec": round(time.time() - t0, 3),
    }
    print(
        f"  [{label}] |W|={m:4d} | aligned={aligned_val:.6f} ({aligned_val**0.2:.6f}^5) "
        f"-> deBruijn_flow=[{dual_lb:.6f}, {primal_ub:.6f}] ({primal_ub**0.2:.6f}^5, jump={primal_ub-aligned_val:+.6f}) | "
        f"overloaded={n_overloaded} (max_load={max_load:.4f}, excess={total_excess_load:.2f}, phi_span={phi_span:.4f}) [{info['elapsed_sec']}s]"
    )
    return info


def run_part1c_debruijn() -> dict:
    print("\n=== PART 1C: Exact HGP De Bruijn Circulation & Vertex-Potential Dual on B(Z_7, 4) ===")
    u_words = sorted(json.loads(U1352_JSON.read_text())["words"])
    assert len(u_words) == 1352
    s2_words = sorted(set(u_words) | {cyclic_shift5(x) for x in u_words})
    assert len(s2_words) == 2566
    x0_tuples = load_i367()
    x0_words = sorted(sum(t[j] * (7**j) for j in range(5)) for t in x0_tuples)

    res = {}
    res["X0_367"] = solve_debruijn_flow_and_potential(x0_words, "X0_367")
    res["U_1352"] = solve_debruijn_flow_and_potential(u_words, "U_1352")
    res["S2_2566"] = solve_debruijn_flow_and_potential(s2_words, "S2_2566")
    return res


def main() -> None:
    t0 = time.time()
    out = {
        "part1a_circular_codes": run_part1a_circular_codes(),
        "part1b_splicing_i367": run_part1b_splicing_i367(),
        "part1c_debruijn_potential": run_part1c_debruijn(),
        "total_elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {OUT_JSON} in {out['total_elapsed_sec']}s")


if __name__ == "__main__":
    main()
