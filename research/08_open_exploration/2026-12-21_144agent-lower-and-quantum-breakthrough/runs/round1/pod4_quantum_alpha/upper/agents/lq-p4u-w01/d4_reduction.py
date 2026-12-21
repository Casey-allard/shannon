#!/usr/bin/env python3
"""Exact degree-4 NPA formulation and S_m x Aut(C7^2) symmetry reduction for alpha*(C7^2).

Seat 1 (lq-p4u-w01), Pod 4 upper, 2026-12-21 campaign.

Convention (corrected by w06/lead):
  tau = Tr/d on the corner, tau(1)=1, tau(H)=1/d (H is the trace-1 density matrix,
  NOT the identity).  Therefore tau(H X)=tau(X) is NOT imposed.  The only sum-rule
  consequences are that, in any slot, summing over the vertex of message i gives
  the same operator H as summing over the vertex of message j:
      sum_u tau(... A_{i,u} ...) = sum_u tau(... A_{j,u} ...)   for all i,j.
  Relations are homogeneous in word degree.  The model below implements exactly
  this (convention B in the exploratory logs).

Run (bounded, ~1-2 min):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error d4_reduction.py
Writes outputs/reduction.json (relative to this file).
"""
from __future__ import annotations
import json, os, sys, time
from pathlib import Path
from itertools import product
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

N = 7
NVERT = 49
VEC = [(a, b) for a in range(N) for b in range(N)]
D4_ELTS = [(s1, s2, sw) for s1 in (1, -1) for s2 in (1, -1) for sw in (0, 1)]
IRREPS = ["A1", "A2", "B1", "B2", "E"]
IRREP_DIM = {"A1": 1, "A2": 1, "B1": 1, "B2": 1, "E": 2}


def d4_char(name, k, j):
    if name == "A1":
        return 1
    if name == "A2":
        return -1 if j else 1
    if name == "B1":
        return -1 if k % 2 else 1
    if name == "B2":
        return -1 if (k + j) % 2 else 1
    if name == "E":
        return 2 if (k, j) == (0, 0) else (-2 if (k, j) == (2, 0) else 0)
    raise ValueError(name)


def act_vec(g, v):
    s1, s2, sw = g
    a, b = v
    if sw:
        return ((s2 * b) % N, (s1 * a) % N)
    return ((s1 * a) % N, (s2 * b) % N)


def canon_key(tup):
    if len(tup) == 1:
        return ()
    v0 = tup[0]
    diffs = [((v[0] - v0[0]) % N, (v[1] - v0[1]) % N) for v in tup[1:]]
    best = None
    for g in D4_ELTS:
        cand = tuple(act_vec(g, d) for d in diffs)
        if best is None or cand < best:
            best = cand
    return best


def confusable(u, v):
    dx = (u[0] - v[0]) % N
    dy = (u[1] - v[1]) % N
    dx = min(dx, N - dx)
    dy = min(dy, N - dy)
    return max(dx, dy) <= 1


def build_vertex_orbits(k):
    if k == 1:
        return {(): 0}, [((0, 0),)]
    keys = set()
    for ds in product(VEC, repeat=k - 1):
        keys.add(canon_key(((0, 0),) + ds))
    keys = sorted(keys)
    idmap = {c: i for i, c in enumerate(keys)}
    reps = [((0, 0),) + c for c in keys]
    return idmap, reps


def set_partitions(k):
    out = []
    def rec(pos, cur, mx):
        if pos == k:
            out.append(tuple(cur)); return
        for val in range(mx + 2):
            cur.append(val); rec(pos + 1, cur, max(mx, val)); cur.pop()
    rec(0, [], -1)
    return out


def canon_pattern(p):
    mp = {}; out = []
    for v in p:
        if v not in mp:
            mp[v] = len(mp)
        out.append(mp[v])
    return tuple(out)


def rotate_seq(t, r):
    return t[r:] + t[:r]


def orbit_slot_counts(m):
    """Exact G=S_m x Aut orbit counts of trace-cyclic words length k=1..4,
    both all necklace orbits and surviving (zero-product-free) orbits."""
    out = {}
    for k in range(1, 5):
        idmap, reps = build_vertex_orbits(k)
        V = len(reps)
        pats = [p for p in set_partitions(k) if max(p) + 1 <= m]
        pidx = {p: i for i, p in enumerate(pats)}
        rot_v, rot_p = [], []
        for r in range(1, k):
            rot_v.append([idmap[canon_key(rotate_seq(tup, r))] for tup in reps])
            rot_p.append([pidx[canon_pattern(rotate_seq(p, r))] for p in pats])
        killed = {}
        for pi, p in enumerate(pats):
            for vi, tup in enumerate(reps):
                bad = False
                for pos in range(k):
                    q = (pos + 1) % k
                    if p[pos] != p[q] and confusable(tup[pos], tup[q]):
                        bad = True; break
                killed[(pi, vi)] = bad
        seen = set()
        norb = nsurv = 0
        for pi in range(len(pats)):
            for vi in range(V):
                if (pi, vi) in seen:
                    continue
                stack = [(pi, vi)]
                seen.add((pi, vi))
                members = []
                while stack:
                    a, b = stack.pop()
                    members.append((a, b))
                    for r in range(k - 1):
                        nxt = (rot_p[r][a], rot_v[r][b])
                        if nxt not in seen:
                            seen.add(nxt); stack.append(nxt)
                norb += 1
                ks = [killed[x] for x in members]
                if any(ks) and not all(ks):
                    raise RuntimeError("kill not rotation invariant")
                if not any(ks):
                    nsurv += 1
        out[k] = {"rooted_ordered_orbits": len(pats) * V,
                  "necklace_orbits": norb,
                  "surviving_necklace_orbits": nsurv}
    out[0] = {"rooted_ordered_orbits": 1, "necklace_orbits": 1, "surviving_necklace_orbits": 1}
    return out


def d4_space_multiplicities():
    """D4 character decomposition of V, V (x) V, and V (x) V on non-confusable pairs."""
    V = VEC
    idx = {v: i for i, v in enumerate(V)}

    def elt(s1, s2, sw):
        return [idx[((s2 * b) % N, (s1 * a) % N) if sw else ((s1 * a) % N, (s2 * b) % N)]
                for a, b in V]

    def comp(p, q):
        return [p[q[i]] for i in range(NVERT)]
    r = elt(-1, 1, 1)
    s = elt(1, 1, 1)

    def permk(k, j):
        p = list(range(NVERT))
        for _ in range(k):
            p = comp(r, p)
        if j:
            p = comp(p, s)
        return p

    res = {}
    for name in ("V", "VV", "Vnon"):
        vals = {}
        for k in range(4):
            for j in range(2):
                p = permk(k, j)
                fixed = [i for i in range(NVERT) if p[i] == i]
                if name == "V":
                    ch = len(fixed)
                elif name == "VV":
                    ch = len(fixed) ** 2
                else:
                    ch = sum(1 for u in fixed for v in fixed if not confusable(V[u], V[v]))
                vals[(k, j)] = ch
        mul = {}
        for rho in IRREPS:
            tot = sum(d4_char(rho, k, j) * vals[(k, j)] for k in range(4) for j in range(2))
            assert tot % 8 == 0, (name, rho, tot)
            mul[rho] = tot // 8
        res[name] = {"character": {f"{k},{j}": v for (k, j), v in vals.items()}, "multiplicities": mul}
    return res


def clique_stabilizer_multiplicities():
    """H_Q = setwise stabilizer in Aut(C7^2) of the 2x2 clique Q={0,1}^2.
    Computes its action on V=Z7^2 and decomposes V into H_Q irreps (isomorphic to D4)."""
    def perm(f):
        return [VEC.index((f(a, b)[0] % N, f(a, b)[1] % N)) for a, b in VEC]
    a = perm(lambda x, y: (1 - x, y))
    b = perm(lambda x, y: (x, 1 - y))
    c = perm(lambda x, y: (y, x))

    def comp(p, q):
        return [p[q[i]] for i in range(NVERT)]
    elems = {"id": list(range(NVERT)), "a": a, "b": b, "ab": comp(a, b), "c": c,
             "ac": comp(a, c), "bc": comp(b, c), "abc": comp(comp(a, b), c)}
    assert len({tuple(v) for v in elems.values()}) == 8
    r, s = elems["ac"], c
    def inv(p):
        q = [0] * NVERT
        for i, j in enumerate(p):
            q[j] = i
        return q
    assert comp(comp(s, r), s) == inv(r)
    vals = {}
    for k in range(4):
        for j in range(2):
            p = list(range(NVERT))
            for _ in range(k):
                p = comp(r, p)
            if j:
                p = comp(p, s)
            vals[(k, j)] = sum(1 for i in range(NVERT) if p[i] == i)
    mul = {}
    for rho in IRREPS:
        tot = sum(d4_char(rho, k, j) * vals[(k, j)] for k in range(4) for j in range(2))
        assert tot % 8 == 0
        mul[rho] = tot // 8
    return {"order": 8, "isomorphic_to": "D4", "generators_relations": "r=a*c order4, s=c order2, s r s = r^-1",
            "vertex_character": {f"{k},{j}": v for (k, j), v in vals.items()},
            "multiplicities": mul}


def sector_blocks(m, c, vv, vn):
    """Block sizes of the raw word moment matrix M_4 under S_m x D4.
    c=mult_V, vv=mult_{V(x)V}, vn=mult_{V(x)V_nonconf}."""
    def add(*xs):
        return [sum(x[i] for x in xs) for i in range(5)]
    delta = [1, 0, 0, 0, 0]
    triv = add(delta, c, vv, vn)
    std = add(c, vv, [2 * x for x in vn])
    hi = vn[:]
    if m == 2:
        sign = add(c, vv, vn)
        return [{"sector": "triv", "S_m_dim": 1, "D4_irrep_dims": [1, 1, 1, 1, 2],
                 "block_sizes": triv},
                {"sector": "sign", "S_m_dim": 1, "D4_irrep_dims": [1, 1, 1, 1, 2],
                 "block_sizes": sign}]
    if m == 3:
        sign = add(vn)
        return [{"sector": "triv", "S_m_dim": 1, "D4_irrep_dims": [1, 1, 1, 1, 2],
                 "block_sizes": triv},
                {"sector": "sign", "S_m_dim": 1, "D4_irrep_dims": [1, 1, 1, 1, 2],
                 "block_sizes": sign},
                {"sector": "std", "S_m_dim": 2, "D4_irrep_dims": [1, 1, 1, 1, 2],
                 "block_sizes": std}]
    dim_std = m - 1
    dim_22 = m * (m - 3) // 2
    dim_211 = (m - 1) * (m - 2) // 2
    return [{"sector": "triv", "S_m_dim": 1, "D4_irrep_dims": [1, 1, 1, 1, 2],
             "block_sizes": triv},
            {"sector": "std", "S_m_dim": dim_std, "D4_irrep_dims": [1, 1, 1, 1, 2],
             "block_sizes": std},
            {"sector": "[m-2,2]", "S_m_dim": dim_22, "D4_irrep_dims": [1, 1, 1, 1, 2],
             "block_sizes": hi},
            {"sector": "[m-2,1,1]", "S_m_dim": dim_211, "D4_irrep_dims": [1, 1, 1, 1, 2],
             "block_sizes": hi}]


def localizer_blocks(m, c):
    """Blocks of a site localizer (and of any clique localizer, H_Q has the same c)
    on index words of length <= floor((D-deg g)/2) = 1 at D=4 for deg g in {1,2}.
    Stabilizer S_{m-1} x D4 (or H_Q)."""
    triv = [(1 if i == 0 else 0) + 2 * c[i] for i in range(5)]
    std = c[:]
    if m == 2:
        return [{"sector": "triv(S_1)", "block_sizes": triv}]
    if m == 3:
        return [{"sector": "triv(S_2)", "block_sizes": triv},
                {"sector": "sign(S_2)", "block_sizes": std}]
    return [{"sector": f"triv(S_{m-1})", "block_sizes": triv},
            {"sector": f"std(S_{m-1})", "block_sizes": std}]


def cost_of_blocks(sectors):
    bl = [x for s in sectors for x in s["block_sizes"]]
    return {"nblocks": len(bl), "max_block": max(bl), "sum_block_sizes": sum(bl),
            "sum_block_sizes_squared": sum(x * x for x in bl),
            "sum_block_sizes_cubed": sum(x ** 3 for x in bl), "sizes_flat": bl}


def main():
    t0 = time.time()
    out = {"agent": "lq-p4u-w01", "seat": 1, "pod": "pod4_upper", "tree": "tree-cf3b9aaf4be9b9c1",
           "convention": {
               "tau": "tau=Tr/d, tau(1)=1, tau(H)=1/d (H density matrix, NOT identity); tau(HX)=tau(X) is NOT imposed",
               "sum_rules": "sum_u A_i^u = H for every message i; consequence: at every slot, summing over u for message i equals the same sum for message j (homogeneous in degree)",
               "zero_products": "A_i^u A_j^v=0 for i!=j and u~=v in C7 strong-square; a trace-cyclic word is killed iff it has a cyclically adjacent confusable different-message pair",
               "moments": "trace-cyclic words of total degree <= D=4, modulo zero products and sum-rule linear equalities",
               "M_D": "words of length <= floor(D/2)=2 (raw words with zero-product words removed from the index set)",
               "L_g": "index words w with deg(w) <= floor((D-deg g)/2); entries tau(w* g w') for deg(w)+deg(g)+deg(w')<=D (Hermitian blocks)",
               "moment_M4_index": "raw words length<=2 after removing zero-product words; sum-rule equalities imposed as linear rows on the orbit moment variables (old-campaign convention).",
           },
           "provenance": {
               "relation_rank_k4": "exhaustive orbit-level sparse rank over GF(1000000007) with exact deduplication; logs saved in outputs/explore_k4_m2.log, outputs/explore_k4_m3.log, outputs/k4_m4_rank.log; independent prime/float checks in cross_checks",
               "scripts": ["d4_reduction.py", "explore_orbits.py", "explore_relations.py", "explore_k4.py"],
           },
           "outputs_checked_against_old_baseline": {},
           "d4_multiplicities": None,
           "localizers": {},
           "cost_m11": {},
           "moments": {},
           "cross_checks": {},
           "clique_localizer_audit": {}}

    # --- vertex + cyclic orbit counts ---
    vert_counts, cyclo_counts = {}, {}
    for k in range(1, 5):
        idmap, reps = build_vertex_orbits(k)
        V = len(reps)
        vert_counts[k] = V
        rot = [[idmap[canon_key(rotate_seq(tup, r))] for tup in reps] for r in range(1, k)]
        seen = [False] * V
        no = 0
        for i in range(V):
            if seen[i]:
                continue
            no += 1
            st = [i]; seen[i] = True
            while st:
                x = st.pop()
                for r in range(k - 1):
                    y = rot[r][x]
                    if not seen[y]:
                        seen[y] = True; st.append(y)
        cyclo_counts[k] = no
    out["vertex_orbits"] = {"ordered_Aut_orbits_k1_to_4": [vert_counts[k] for k in range(1, 5)],
                            "cyclic_Aut_orbits_k1_to_4": [cyclo_counts[k] for k in range(1, 5)]}
    assert [vert_counts[k] for k in range(1, 5)] == [1, 10, 325, 14878]
    assert [cyclo_counts[k] for k in range(1, 5)] == [1, 10, 109, 3850]

    # --- orbit slot counts for m=2,3,4 (m=10,11 alias 4) ---
    slots = {}
    for mm in (2, 3, 4):
        slots[mm] = orbit_slot_counts(mm)
        print("orbit slots m=", mm, slots[mm], flush=True)
    for mm in (10, 11):
        slots[mm] = slots[4]

    # --- recorded exact equality ranks (sum rules), from exhaustive runs ---
    # relation ranks per degree; R1=0; verified k<=3 in-process, k=4 from logs.
    ranks4 = {2: 1035, 3: 2138, 4: 2340}
    ranks = {mm: {1: 0, 2: 1, 3: (16 if mm == 2 else 23), 4: ranks4[mm if mm <= 4 else 4]}
             for mm in (2, 3, 10, 11)}
    for mm in (2, 3, 10, 11):
        F = slots[mm]
        nontriv = sum(F[k]["surviving_necklace_orbits"] for k in range(1, 5))
        total_eq = sum(ranks[mm].values())
        out["moments"][str(mm)] = {
            "representative_m_used_for_orbit_structure": mm if mm <= 4 else 4,
            "slots_by_degree_including_constant": [F[k]["surviving_necklace_orbits"] for k in range(5)],
            "raw_necklace_orbits_by_degree": [F[k]["necklace_orbits"] for k in range(5)],
            "rooted_ordered_orbits_by_degree": [F[k]["rooted_ordered_orbits"] for k in range(0, 5)] if True else None,
            "relation_ranks_by_degree": {str(k): ranks[mm][k] for k in range(1, 5)},
            "total_relation_rank": total_eq,
            "nontrivial_orbit_slots_excluding_constant": nontriv,
            "free_moment_parameters_after_equalities": nontriv - total_eq,
        }
    # cross-check old degree-3 baseline (m>=3): slots 1+17+371=389 (nontrivial), rank 1+23=24, free 365
    old3 = {}
    for mm in (3, 10, 11):
        F = slots[mm]
        sl = sum(F[k]["surviving_necklace_orbits"] for k in range(1, 4))
        rk = sum(ranks[mm][k] for k in range(1, 4))
        old3[str(mm)] = {"slots": sl, "rank": rk, "free": sl - rk}
        assert (sl, rk, sl - rk) == (389, 24, 365), (mm, sl, rk)
    out["outputs_checked_against_old_baseline"]["degree3_m3_m10_m11"] = old3
    out["outputs_checked_against_old_baseline"]["note"] = (
        "Matches old 2026-12-20_alpha-star-c7-sq-close counts: 392 slots incl 3 closed-orbit b zeros, "
        "rank 27 incl those 3 zeros, 365-dim affine space; here zero products already kill the 3 b orbits.")

    # --- D4 block decomposition of raw M4 ---
    mults = d4_space_multiplicities()
    c = [mults["V"]["multiplicities"][r] for r in IRREPS]
    vv = [mults["VV"]["multiplicities"][r] for r in IRREPS]
    vn = [mults["Vnon"]["multiplicities"][r] for r in IRREPS]
    out["d4_multiplicities"] = {
        "irrep_order": IRREPS, "irrep_dims": [IRREP_DIM[r] for r in IRREPS],
        "V_49": mults["V"]["multiplicities"],
        "V_tensor_V_2401": mults["VV"]["multiplicities"],
        "V_tensor_V_nonconfusable_1960": mults["Vnon"]["multiplicities"],
        "characters": {k: mults[k]["character"] for k in ("V", "VV", "Vnon")},
        "raw_index_dim_check_m11": 1 + 11 * 49 + 11 * 2401 + 11 * 10 * 1960,
    }
    assert c == [10, 3, 6, 6, 12] and vv == [325, 276, 300, 300, 600] and vn == [259, 231, 245, 245, 490]

    M4 = {}
    for mm in (2, 3, 10, 11):
        s = sector_blocks(mm, c, vv, vn)
        cost = cost_of_blocks(s)
        raw_dim = sum(sec["S_m_dim"] * sum(e * b for e, b in zip([1, 1, 1, 1, 2], sec["block_sizes"]))
                      for sec in s)
        M4[str(mm)] = {"sectors": s, "cost": cost, "raw_index_dimension_reconstructed": raw_dim}
    out["M4_raw_blocks"] = M4
    # checks against raw dimensions
    for mm, expect in [(2, 1 + 2 * 49 + 2 * 2401 + 2 * 1 * 1960),
                       (3, 1 + 3 * 49 + 3 * 2401 + 3 * 2 * 1960),
                       (10, 1 + 10 * 49 + 10 * 2401 + 10 * 9 * 1960),
                       (11, 1 + 11 * 49 + 11 * 2401 + 11 * 10 * 1960)]:
        assert M4[str(mm)]["raw_index_dimension_reconstructed"] == expect, (mm, M4[str(mm)]["raw_index_dimension_reconstructed"], expect)

    # --- clique stabilizer and localizer blocks ---
    hq = clique_stabilizer_multiplicities()
    assert hq["multiplicities"] == mults["V"]["multiplicities"]
    loc = {}
    for mm in (2, 3, 10, 11):
        lb = localizer_blocks(mm, c)
        loc[str(mm)] = {"blocks": lb, "cost": cost_of_blocks(lb)}
    out["localizers"] = {
        "index_words_at_D4_for_deg_g_in_{1,2}": "words of length <= floor((4-deg g)/2) = 1: {empty} union all m*49 sites",
        "site_A_a": {"stabilizer": "S_{m-1} x D4", "blocks_by_m": {mm: loc[mm] for mm in ("2", "3", "10", "11")}},
        "site_square_A_a^2": {"stabilizer": "S_{m-1} x D4", "blocks_by_m": {mm: loc[mm] for mm in ("2", "3", "10", "11")},
                              "note": "same index set/size as site localizer; entry = compression of M4, redundant given M4>=0"},
        "clique_sum_B_iQ_and_H_minus_B_iQ": {
            "stabilizer": "S_{m-1} x H_Q (H_Q order 8, isomorphic D4, same multiplicities (10,3,6,6,12))",
            "H_Q": hq, "blocks_by_m": {mm: loc[mm] for mm in ("2", "3", "10", "11")},
            "note": "L_{B} = sum_{u in Q} L_{A_i^u} and L_{H-B}=sum_{u notin Q}L_{A_i^u}; exactly sums of site localizers on the same index set; redundant"},
        "clique_squares_B_iQ^2_and_H_minus_B_iQ^2": {
            "stabilizer": "S_{m-1} x H_Q", "blocks_by_m": {mm: loc[mm] for mm in ("2", "3", "10", "11")},
            "note": "compressions of M4: tau(w* B^2 w') = tau((B w)* (B w')) with B w in degree<=2 word space, so implied by M4>=0; no new independent PSD constraint"},
    }

    # --- cost estimate m=11 ---
    m11 = M4["11"]
    free11 = out["moments"]["11"]["free_moment_parameters_after_equalities"]
    cost11 = {
        "free_moment_parameters": free11,
        "linear_equality_rank": out["moments"]["11"]["total_relation_rank"],
        "nontrivial_orbit_slots": out["moments"]["11"]["nontrivial_orbit_slots_excluding_constant"],
        "M4_blocks": m11["cost"],
        "site_localizer_blocks": loc["11"]["cost"],
        "raw_M4_index_dimension": m11["raw_index_dimension_reconstructed"],
        "dense_entry_count_if_blocks_stored_separately_float64_MB": round(m11["cost"]["sum_block_sizes_squared"] * 8 / 1e6, 2),
        "dense_entry_count_if_blocks_stored_separately_complex128_MB": round(m11["cost"]["sum_block_sizes_squared"] * 16 / 1e6, 2),
        "sum_block_cubes_flops_per_iteration_order": m11["cost"]["sum_block_sizes_cubed"],
        "total_PSD_matrix_dimension_sum_block_sizes": m11["cost"]["sum_block_sizes"],
        "KKT_dimension_order_estimate": free11 + m11["cost"]["sum_block_sizes"],
    }
    # plausible smaller reductions
    def sector_subset_cost(sectors, names):
        return cost_of_blocks([s for s in sectors if s["sector"] in names])
    full = m11["sectors"]
    cost11["sensible_reduced_relaxations"] = {
        "full_exact_D4": cost_of_blocks(full),
        "triv_plus_high_Sm_sectors": sector_subset_cost(full, ["triv", "[m-2,2]", "[m-2,1,1]"]),
        "triv_Sm_sector_only": sector_subset_cost(full, ["triv"]),
        "triv_Sm_sector_D4_A1_only": {"nblocks": 1, "max_block": 595,
                                     "sum_block_sizes_squared": 595 * 595},
        "note": "All restrictions are valid (weaker) relaxations: replacing M4 by its compression to an invariant subspace keeps PSD. Full M4 dominates.",
    }
    out["cost_m11"] = cost11

    # --- small-m brute-force cross-checks ---
    from explore_relations import build_convention_B_rows, rank_sparse_mod
    cc = {"dense_modular_rank_k_le_3": {}, "sparse_modular_rank_k_le_3": {}, "notes": []}
    for mm in (2, 3, 4):
        spaces, rowsB, off = build_convention_B_rows(mm, maxk=3, verbose=False)
        cum = {}
        for k in range(1, 4):
            cols = off[k] + spaces[k].nslots
            allrows = []
            for kk in range(1, k + 1):
                allrows += rowsB[kk]
            rk = rank_sparse_mod(allrows, cols)
            cum[str(k)] = rk
        cc["sparse_modular_rank_k_le_3"][str(mm)] = cum
    # independent dense modular elimination for m=2,3, k<=3
    from explore_relations import rank_mod
    for mm in (2, 3):
        spaces, rowsB, off = build_convention_B_rows(mm, maxk=3, verbose=False)
        d = {}
        for k in range(1, 4):
            cols = off[k] + spaces[k].nslots
            allrows = []
            for kk in range(1, k + 1):
                allrows += rowsB[kk]
            d[str(k)] = rank_mod(allrows, cols, p=1000000007)
        cc["dense_modular_rank_k_le_3"][str(mm)] = d
        for k in range(1, 4):
            assert d[str(k)] == cc["sparse_modular_rank_k_le_3"][str(mm)][str(k)]
    assert cc["dense_modular_rank_k_le_3"]["2"]["3"] == ranks[2][1] + ranks[2][2] + ranks[2][3]
    assert cc["dense_modular_rank_k_le_3"]["3"]["3"] == ranks[3][1] + ranks[3][2] + ranks[3][3]
    cc["notes"].append("dense modular rank (numpy int64 GF(1e9+7)) agrees with sparse rank for m=2,3 and with recorded degree<=3 totals.")
    cc["notes"].append("degree-3 totals: m=2 rank17, m=3,10,11 rank24; old baseline 24 reproduced.")
    cc["k4_recorded_ranks"] = {"m=2": 1035, "m=3": 2138, "m>=4 (10,11)": 2340, "distinct_relation_vectors": {"m=2": 2102, "m=3": 6254, "m>=4": 7502}}
    out["cross_checks"] = cc

    # --- clique localizer audit ---
    out["clique_localizer_audit"] = {
        "degree1_clique_sum_B_iQ": "L_{B_i(Q)}[w,w']=sum_{u in Q} L_{A_i^u}[w,w'] on the SAME index set deg w+deg w'<=3 (deg w<=floor(3/2)=1). PSD iff sum of already imposed site localizers; redundant.",
        "degree1_complement_H_minus_B_iQ": "H-B_i(Q)=sum_{u notin Q} A_i^u; localizer is sum of site localizers for u outside Q; redundant.",
        "degree2_site_square_A_a^2": "index deg w+deg w'<=2 (deg w<=1); entries tau((A_a w)* (A_a w')) = compression of M4 to span{A_a w : deg w<=1}; implied by M4>=0.",
        "degree2_clique_square_B_iQ^2": "entries tau((B_i(Q) w)* (B_i(Q) w')) = compression of M4 to span{B_i(Q) w : deg w<=1} (B w is a degree<=2 word combination); implied by M4>=0, not a sum of site localizers.",
        "degree2_complement_square": "same as B_i(Q)^2 with B'=H-B_i(Q)=sum_{u notin Q} A_i^u; compression of M4; redundant.",
        "genuinely_new_independent_PSD_at_D4": "Only the enlarged moment matrix M4 on words of length<=2 (it is the first level containing degree-4 moments). No 2x2 clique localizer gives an independent PSD constraint beyond M4 + the degree-1 site localizer L_{A_a} (which is unchanged from D=3 in index size/entries; its entries only use degree<=3 moments).",
        "if_M4_dropped": "In a minimised clique-localizer-only SDP (without full M4) the squares B_i(Q)^2 and (H-B_i(Q))^2 do probe degree-4 moments and are then new relative to site localizers; but M4 already dominates them.",
    }

    out["runtime_seconds"] = round(time.time() - t0, 2)
    (HERE / "outputs").mkdir(exist_ok=True)
    with open(HERE / "outputs" / "reduction.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", HERE / "outputs" / "reduction.json", "runtime", out["runtime_seconds"])
    print(json.dumps({mm: out["moments"][str(mm)]["free_moment_parameters_after_equalities"] for mm in (2, 3, 10, 11)}))


if __name__ == "__main__":
    main()
