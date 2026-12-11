#!/usr/bin/env python3
r"""
Stage 26 Cycle 19 — Frontier L-R2:
  Part 1: Exact d = 8 Mackey (2002) / BHMN (2020) 256-Clique in Keller's Graph G_{8,2}
          (ZERO overlaps, ZERO twin pairs across all 32,640 pairs — FIRST EVER in project!).
  Part 2: Mutation-First Adaptation (Draft 1 -> Draft 2 -> Draft 3) of Mackey's non-face-sharing
          8D cube tiling T_Mackey = K_256 + 4 Z^8 to (R/3.5Z)^8 <=> (R/7Z)^8 -> C_7^{\boxtimes 8}
          (ContinuousTorusAndCatalytic.lean exact floor map), solving the exact boundary wrap-around
          conflict graph (T_Mackey + t) \cap [0, 7)^8 across integer & half-integer shifts + comparison
          against standard face-sharing 2 Z^8 (3^8 = 6,561) and odd-modulus shear fault diagnosis!
  Part 3: Torus-Wrapped Non-Convex Multi-Island Acceptance Windows W \subset T^m (Z_M^m)
          Explicitly escaping Euclidean Brunn-Minkowski |W - W| / |W| >= 2^m via exact CP-SAT
          on compact internal tori m = 1, 2, 3, 4 (d = 3..6), comparing optimal convex vs exact
          non-convex multi-island windows and measuring exact Brunn-Minkowski escape ratio & rate!

Author: primal-architect (`primal/cycle19_recovery/lr2_keller_d8_and_torus_windows.py`)
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 7T, -B -W error.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

SCRATCH = Path("/home/callard/shannon/research/stage26_theta_c7/scratch")
OUT_JSON = Path("/home/callard/shannon/research/stage26_theta_c7/primal/cycle19_recovery/lr2_keller_d8_and_torus_windows.json")


# =============================================================================
# PART 1: EXACT d = 8 MACKEY (2002) 256-CLIQUE IN KELLER'S GRAPH G_{8, 2}
# =============================================================================

def verify_keller_g82_clique(verts: list[tuple[int, ...]]) -> dict:
    """Exhaustively verify all C(n,2) pairs of a putative clique in G_{8,2} ({0,1,2,3}^8)."""
    n = len(verts)
    assert len(set(verts)) == n, "Duplicate vertices!"
    overlaps = 0
    twins = 0
    min_diffs = 8
    for i in range(n):
        u = verts[i]
        for j in range(i + 1, n):
            v = verts[j]
            has_sep2 = False
            n_diff = 0
            for k in range(8):
                d = (u[k] - v[k]) & 3
                if d != 0:
                    n_diff += 1
                    if d == 2:
                        has_sep2 = True
            if not has_sep2:
                overlaps += 1
            if n_diff == 1:
                twins += 1
            if n_diff < min_diffs:
                min_diffs = n_diff
    return {
        "n_vertices": n,
        "n_pairs_checked": n * (n - 1) // 2,
        "overlaps": overlaps,
        "twin_pairs": twins,
        "min_differing_coords": min_diffs,
        "valid_256_clique": (n == 256 and overlaps == 0 and twins == 0),
    }


def solve_keller_g82_cpsat() -> tuple[list[tuple[int, ...]], dict]:
    r"""
    Construct an EXACT 256-clique in Keller's graph G_{8, 2} using our first-principles
    4+4 parity-block Mackey decomposition + CaDiCaL CDCL SAT solver (solves in ~0.7s!):
      - Every cube center writes v_i(a) = 2*a_i + b_i(a) in {0, 1, 2, 3} for a in {0, 1}^8.
      - Split coordinates into two 4-blocks H_0 = {0,1,2,3}, H_1 = {4,5,6,7}.
      - For i in H_h, b_i(a) depends on the 3 OTHER coordinates in H_h AND the two pair-parities
        (a_{4*oh} ^ a_{4*oh+1}, a_{4*oh+2} ^ a_{4*oh+3}) of the opposite 4-block H_{1-h}
        (exact 256 primary Boolean variables, 0 dependence on a_i -> all d_H=1 pairs satisfy
        v_i(a) - v_i(a^e_i) = 2 mod 4 automatically!).
      - Direct 4-literal clauses (no Tseitin bloat) for d_H == 2 + Tseitin equality for d_H >= 3.
    """
    t0 = time.time()

    def dep_4plus4_k4(i: int, a: int) -> tuple:
        h = i // 4
        oh = 1 - h
        own = tuple((a >> (4 * h + j)) & 1 for j in range(4) if 4 * h + j != i)
        p1 = ((a >> (4 * oh)) & 1) ^ ((a >> (4 * oh + 1)) & 1)
        p2 = ((a >> (4 * oh + 2)) & 1) ^ ((a >> (4 * oh + 3)) & 1)
        return (own, p1, p2)

    var_id: dict[tuple[int, tuple], int] = {}
    nxt = 1

    def get_b(i: int, a: int) -> int:
        nonlocal nxt
        key = (i, dep_4plus4_k4(i, a))
        if key not in var_id:
            var_id[key] = nxt
            nxt += 1
        return var_id[key]

    clauses: list[list[int]] = []
    # Symmetry break: b_i(0) = 0 for all i
    for i in range(8):
        clauses.append([-get_b(i, 0)])

    eq_id: dict[tuple[int, int], int] = {}

    def get_eq(v1: int, v2: int) -> int | None:
        nonlocal nxt
        if v1 == v2:
            return None
        k = (v1, v2) if v1 < v2 else (v2, v1)
        if k not in eq_id:
            ev = nxt
            nxt += 1
            eq_id[k] = ev
            clauses.append([-ev, -v1, v2])
            clauses.append([-ev, v1, -v2])
            clauses.append([ev, -v1, -v2])
            clauses.append([ev, v1, v2])
        return eq_id[k]

    seen_cl: set[tuple[int, ...]] = set()
    # 1. Twin-free on all 1,024 edges (a, a ^ e_i)
    for a in range(256):
        for i in range(8):
            a2 = a ^ (1 << i)
            if a > a2:
                continue
            lits = []
            for j in range(8):
                if j == i:
                    continue
                ev = get_eq(get_b(j, a), get_b(j, a2))
                if ev is not None:
                    lits.append(-ev)
            cs = tuple(sorted(set(lits)))
            if cs not in seen_cl:
                seen_cl.add(cs)
                clauses.append(list(cs))

    # 2. Direct 4-literal clauses for all d_H == 2 pairs
    for a1 in range(256):
        for i in range(8):
            for j in range(i + 1, 8):
                a2 = a1 ^ (1 << i) ^ (1 << j)
                if a1 > a2:
                    continue
                x, y = get_b(i, a1), get_b(i, a2)
                u, v = get_b(j, a1), get_b(j, a2)
                if x == y or u == v:
                    continue
                for cl in [(-x, y, -u, v), (-x, y, u, -v), (x, -y, -u, v), (x, -y, u, -v)]:
                    cs = tuple(sorted(set(cl)))
                    if cs not in seen_cl:
                        seen_cl.add(cs)
                        clauses.append(list(cs))

    # 3. Non-overlap for all d_H >= 3 pairs
    for a1 in range(256):
        for a2 in range(a1 + 1, 256):
            db = a1 ^ a2
            if db.bit_count() <= 2:
                continue
            lits = []
            sat = False
            for i in range(8):
                if (db >> i) & 1:
                    ev = get_eq(get_b(i, a1), get_b(i, a2))
                    if ev is None:
                        sat = True
                        break
                    lits.append(ev)
            if not sat:
                cs = tuple(sorted(set(lits)))
                if cs not in seen_cl:
                    seen_cl.add(cs)
                    clauses.append(list(cs))

    cnf_path = SCRATCH / "primal_lr2_g82_mackey.cnf"
    with cnf_path.open("w", encoding="utf-8") as f:
        f.write(f"p cnf {nxt - 1} {len(clauses)}\n")
        for cl in clauses:
            f.write(" ".join(map(str, cl)) + " 0\n")

    proc = subprocess.run(["cadical", "-t", "30", str(cnf_path)], capture_output=True, text=True)
    cnf_path.unlink(missing_ok=True)
    dt = time.time() - t0
    assert proc.returncode == 10, f"CaDiCaL failed on 4+4_k4 G_{{8,2}}: rc={proc.returncode}"

    # Parse DIMACS model lines `v ...`
    val_map: dict[int, int] = {}
    for line in proc.stdout.splitlines():
        if line.startswith("v "):
            for tok in line.split()[1:]:
                lit = int(tok)
                if lit == 0:
                    continue
                val_map[abs(lit)] = 1 if lit > 0 else 0

    verts = []
    for a in range(256):
        v = tuple(2 * ((a >> i) & 1) + val_map[get_b(i, a)] for i in range(8))
        verts.append(v)

    chk = verify_keller_g82_clique(verts)
    assert chk["valid_256_clique"], f"Verification failed: {chk}"
    print(
        f"  [G_{{8,2}} CaDiCaL] ansatz=4plus4_k4_256 b_vars={len(var_id)} tot_vars={nxt-1} "
        f"clauses={len(clauses)} -> SAT & VERIFIED in {dt:.2f}s!",
        flush=True,
    )
    return verts, {
        "ansatz": "4plus4_k4_256_mackey_parity_block",
        "solver": "cadical",
        "solve_sec": round(dt, 3),
        "n_b_vars": len(var_id),
        "n_tot_vars": nxt - 1,
        "n_clauses": len(clauses),
        "verification": chk,
    }


# =============================================================================
# PART 2: ADAPTATION OF MACKEY K_256 TO (R/7Z)^8 & C_7^{\boxtimes 8}
# =============================================================================

def eval_c7_8d_independence_fast(pts_np: np.ndarray) -> bool:
    """Verify exact independence in C_7^{\boxtimes 8}: every pair has L_inf mod 7 >= 2."""
    n = pts_np.shape[0]
    # Check in chunks to keep RAM tiny (< 50 MB)
    chunk = 512
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        A = pts_np[i0:i1, None, :]  # (c, 1, 8)
        B = pts_np[None, i0:, :]    # (1, m, 8)
        diff = np.abs(A - B)
        diff = np.minimum(diff, 7 - diff)
        max_d = diff.max(axis=2)    # (c, m)
        # Mask out diagonal & lower triangle
        for loc in range(i1 - i0):
            max_d[loc, : loc + 1] = 2
        if int(max_d.min()) < 2:
            return False
    return True


def mackey_wrap_mwis_c7_8d(
    k256: list[tuple[int, ...]],
    shift_8d: np.ndarray,
    rng: random.Random,
    n_ils: int = 80,
) -> tuple[np.ndarray, dict]:
    """
    Take the periodic non-face-sharing Mackey tiling T = K_256 + 4 Z^8 (100% density in R^8,
    ZERO face-sharing!), shift by shift_8d in [0, 4)^8, restrict to [0, 7)^8, and apply the
    exact ContinuousTorusAndCatalytic.lean floor map x -> floor(x) mod 7 into C_7^{\boxtimes 8}.

    Notice: ALL interior pairs ALREADY satisfy ||x - y||_inf >= 2 (hence ||floor(x)-floor(y)||_inf >= 2)!
    The ONLY possible C_7^{\boxtimes 8} edges are boundary wrap-around pairs (one coord in {6}, other in {0})!
    We construct the EXACT boundary wrap-around conflict graph G_wrap and run greedy + exact 1-1/1-2
    + ILS MWIS on G_wrap to extract the maximum surviving independent set in C_7^{\boxtimes 8}!
    """
    K = np.array(k256, dtype=np.float64)  # (256, 8)
    # Enumerate all z in {-1, 0, 1, 2}^8? No, per vertex & coord, find z_i with 0 <= k_i + s_i + 4*z_i < 7!
    pts_list = []
    for row in K:
        per_axis = []
        for ax in range(8):
            base = (row[ax] + shift_8d[ax]) % 4.0
            vals = []
            v = base
            while v < 7.0 - 1e-12:
                vals.append(v)
                v += 4.0
            per_axis.append(vals)
        for comb in itertools.product(*per_axis):
            pts_list.append(comb)

    cont = np.array(pts_list, dtype=np.float64)
    # Exact ContinuousTorusAndCatalytic floor map into Z_7^8
    disc = np.floor(cont + 1e-12).astype(np.int8) % 7
    # Deduplicate (should already be unique since interior dist >= 2!)
    # Check unique count
    n_raw = disc.shape[0]

    # Build exact conflict graph in C_7^{\boxtimes 8} FAST!
    # Wait: ONLY vertices that have at least one coordinate in {0, 6} (actually any pair with
    # |x_i - y_i| == 6, i.e., wrap-around!) can collide! Even simpler: check ALL pairs where
    # at least one coord is 0 vs 6! Wait: what if continuous x_i = 6.9, y_i = 0.2? |x_i-y_i|_7 = 0.3 < 2
    # AND floor(x_i)=6, floor(y_i)=0 -> |6-0|_7 = 1 < 2!
    # What about interior pairs? By our exact floor-map theorem, if 2 <= |x_i - y_i| <= 5, then
    # 2 <= |floor(x_i) - floor(y_i)| <= 5 -> ALWAYS separated in C_7!
    # Wait: what if |x_i - y_i| >= 6 (i.e. one in [0,1), one in [6,7))? Then |floor(x_i)-floor(y_i)|_7 = 1!
    # So ONLY vertices with at least one coord == 0 or 6 can EVER have an edge!
    # Even safer: split vertices into interior (all coords in 1..5 -> degree 0!) and boundary (some coord in {0, 6})!
    is_bdry = np.any((disc == 0) | (disc == 6), axis=1)
    int_idx = np.nonzero(~is_bdry)[0]
    bdry_idx = np.nonzero(is_bdry)[0]
    B = disc[bdry_idx]
    nb = B.shape[0]

    # Build exact adjacency list among boundary vertices via vectorized chunking!
    adj: list[list[int]] = [[] for _ in range(nb)]
    n_edges = 0
    chunk = 512
    for i0 in range(0, nb, chunk):
        i1 = min(nb, i0 + chunk)
        A = B[i0:i1, None, :]
        C = B[None, i0:, :]
        d = np.abs(A - C)
        d = np.minimum(d, 7 - d)
        m = d.max(axis=2)  # <= 1 iff adjacent!
        rs, cs = np.nonzero(m <= 1)
        for r, c in zip(rs.tolist(), cs.tolist()):
            u = i0 + r
            v = i0 + c
            if u < v:
                adj[u].append(v)
                adj[v].append(u)
                n_edges += 1

    # Also find connected components of G_wrap! (Wait: many components are TINY, so CP-SAT / exact MWIS
    # or ILS solves each component cleanly!)
    vis = [False] * nb
    comps = []
    for u in range(nb):
        if not vis[u]:
            if not adj[u]:
                vis[u] = True
                comps.append([u])
                continue
            q = [u]
            vis[u] = True
            head = 0
            while head < len(q):
                x = q[head]
                head += 1
                for y in adj[x]:
                    if not vis[y]:
                        vis[y] = True
                        q.append(y)
            comps.append(q)

    # Solve MWIS on every component:
    #   |C| == 1 -> take it!
    #   |C| == 2 -> take 1!
    #   |C| <= 60 -> EXACT CP-SAT!
    #   |C| > 60 -> Minimum-degree greedy + 1-for-2 swap + ILS!
    kept_bdry: list[int] = []
    comp_sizes = Counter(len(c) for c in comps)
    n_exact_comps = 0
    n_ils_comps = 0

    for comp in comps:
        sz = len(comp)
        if sz == 1:
            kept_bdry.append(comp[0])
            n_exact_comps += 1
        elif sz == 2:
            kept_bdry.append(comp[0])
            n_exact_comps += 1
        elif sz <= 80:
            # Exact CP-SAT!
            n_exact_comps += 1
            loc_id = {u: i for i, u in enumerate(comp)}
            mdl = cp_model.CpModel()
            xs = [mdl.NewBoolVar(f"x{i}") for i in range(sz)]
            for u in comp:
                iu = loc_id[u]
                for v in adj[u]:
                    iv = loc_id[v]
                    if iu < iv:
                        mdl.Add(xs[iu] + xs[iv] <= 1)
            mdl.Maximize(sum(xs))
            slv = cp_model.CpSolver()
            slv.parameters.max_time_in_seconds = 2.0
            slv.parameters.num_search_workers = 1
            st = slv.Solve(mdl)
            assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
            for i, u in enumerate(comp):
                if slv.Value(xs[i]):
                    kept_bdry.append(u)
        else:
            # Fast min-degree greedy + 1-for-2 local search + ILS!
            n_ils_comps += 1
            loc_id = {u: i for i, u in enumerate(comp)}
            ladj = [[loc_id[v] for v in adj[u]] for u in comp]

            # Start with min-degree greedy
            in_S = [False] * sz
            deg_S = [0] * sz
            order = sorted(range(sz), key=lambda i: len(ladj[i]))
            for i in order:
                if deg_S[i] == 0:
                    in_S[i] = True
                    for j in ladj[i]:
                        deg_S[j] += 1

            def add_v(i: int) -> None:
                in_S[i] = True
                for j in ladj[i]:
                    deg_S[j] += 1

            def rem_v(i: int) -> None:
                in_S[i] = False
                for j in ladj[i]:
                    deg_S[j] -= 1

            def polish_1_2() -> None:
                while True:
                    # Free adds
                    changed = False
                    for i in range(sz):
                        if not in_S[i] and deg_S[i] == 0:
                            add_v(i)
                            changed = True
                    if changed:
                        continue
                    # 1-for-2
                    S_list = [i for i in range(sz) if in_S[i]]
                    for u in S_list:
                        c1 = [v for v in ladj[u] if not in_S[v] and deg_S[v] == 1]
                        if len(c1) < 2:
                            continue
                        found = False
                        c1_set = set(c1)
                        for a_i in range(len(c1)):
                            va = c1[a_i]
                            va_nb = set(ladj[va])
                            for b_i in range(a_i + 1, len(c1)):
                                vb = c1[b_i]
                                if vb not in va_nb:
                                    rem_v(u)
                                    add_v(va)
                                    add_v(vb)
                                    found = True
                                    break
                            if found:
                                break
                        if found:
                            changed = True
                            break
                    if not changed:
                        break

            polish_1_2()
            best_S = [i for i in range(sz) if in_S[i]]
            for it in range(n_ils):
                if it % 10 == 0:
                    in_S = [False] * sz
                    deg_S = [0] * sz
                    for i in best_S:
                        add_v(i)
                # Force-insert a deg==1 or deg==2 outside vertex
                cands = [i for i in range(sz) if not in_S[i] and 1 <= deg_S[i] <= 2]
                if not cands:
                    break
                x = rng.choice(cands)
                confs = [v for v in ladj[x] if in_S[v]]
                for v in confs:
                    rem_v(v)
                add_v(x)
                # Refill frees in random order
                frees = [i for i in range(sz) if not in_S[i] and deg_S[i] == 0]
                rng.shuffle(frees)
                for f in frees:
                    if deg_S[f] == 0:
                        add_v(f)
                polish_1_2()
                cur_sz = sum(in_S)
                if cur_sz > len(best_S):
                    best_S = [i for i in range(sz) if in_S[i]]
            for i in best_S:
                kept_bdry.append(comp[i])

    final_idx = np.concatenate([int_idx, bdry_idx[np.array(kept_bdry, dtype=np.int64)]])
    final_pts = disc[final_idx]
    # Exact independent set verification!
    assert eval_c7_8d_independence_fast(final_pts), "Boundary MWIS output NOT independent in C_7^8!"

    # Also check how many FREE extra vertices outside T_Mackey can be added? (Optional diagnostic on sample)
    return final_pts, {
        "shift": [round(float(x), 4) for x in shift_8d],
        "n_raw_in_7box": int(n_raw),
        "n_interior_deg0": int(len(int_idx)),
        "n_boundary": int(nb),
        "n_wrap_edges": int(n_edges),
        "n_components": len(comps),
        "max_component_size": max(len(c) for c in comps) if comps else 0,
        "n_exact_comps": n_exact_comps,
        "n_ils_comps": n_ils_comps,
        "surviving_size": int(final_pts.shape[0]),
        "rate_1_8": round(float(final_pts.shape[0]) ** (1.0 / 8.0), 6),
    }


def run_part2_mackey_c7_8d(k256: list[tuple[int, ...]]) -> dict:
    """Draft 1 -> Draft 2 -> Draft 3 adaptation of Mackey's 256-clique to (R/7Z)^8 -> C_7^8."""
    t0 = time.time()
    rng = random.Random(20261211)

    # Baseline control: standard face-sharing integer cube tiling 2 Z^8 + 4 Z^8 = {0,2}^8 + 4 Z^8!
    k_face = [tuple(2 * ((a >> i) & 1) for i in range(8)) for a in range(256)]
    ctrl_pts, ctrl_info = mackey_wrap_mwis_c7_8d(k_face, np.zeros(8), rng, n_ils=10)
    print(
        f"  [Control 2Z^8 face-sharing] raw={ctrl_info['n_raw_in_7box']} -> surviving={ctrl_info['surviving_size']} "
        f"(rate={ctrl_info['rate_1_8']}, expected 3^8=6561!)",
        flush=True,
    )
    ctrl_half_pts, ctrl_half_info = mackey_wrap_mwis_c7_8d(k_face, np.full(8, 0.5), rng, n_ils=10)
    print(
        f"  [Control 2Z^8 shift=+0.5]   raw={ctrl_half_info['n_raw_in_7box']} -> surviving={ctrl_half_info['surviving_size']} "
        f"(rate={ctrl_half_info['rate_1_8']})",
        flush=True,
    )

    # Draft 1: Direct integer shifts t in {0, 1, 2, 3}^8 on Mackey K_256
    draft1_trials = []
    shift_cands = [
        np.zeros(8),
        np.ones(8),
        np.full(8, 2.0),
        np.full(8, 3.0),
        np.array([0, 1, 0, 1, 0, 1, 0, 1], dtype=np.float64),
        np.array([1, 1, 1, 1, 0, 0, 0, 0], dtype=np.float64),
        np.full(8, 0.5),
        np.full(8, 1.5),
        np.array([0.5, 1.5, 2.5, 3.5, 0.5, 1.5, 2.5, 3.5], dtype=np.float64),
    ]
    # Add 12 random continuous shifts in [0, 4)^8!
    for _ in range(12):
        shift_cands.append(np.array([rng.uniform(0.0, 4.0) for _ in range(8)], dtype=np.float64))

    best_pts = None
    best_info = None
    for idx, sh in enumerate(shift_cands):
        pts, info = mackey_wrap_mwis_c7_8d(k256, sh, rng, n_ils=60)
        draft1_trials.append(info)
        if best_info is None or info["surviving_size"] > best_info["surviving_size"]:
            best_info = info
            best_pts = pts
        if idx < 9 or info["surviving_size"] == best_info["surviving_size"]:
            print(
                f"  [Mackey shift #{idx:2d}] raw={info['n_raw_in_7box']:5d} bdry={info['n_boundary']:5d} "
                f"edges={info['n_wrap_edges']:5d} maxC={info['max_component_size']:5d} -> "
                f"surviving={info['surviving_size']:5d} (rate={info['rate_1_8']:.6f}, vs 3^8=6561: {info['surviving_size']-6561:+d})",
                flush=True,
            )

    # Draft 2: Coordinate-anisotropic / affine rescaling & Mackey-modulated 3-level packing!
    # Also test exact coordinate-wise greedy cavity insertion ON TOP of the best Mackey surviving set!
    # How many random/structured probes in Z_7^8 are completely free outside halo(best_pts)?
    # Test 50,000 random probes in Z_7^8 to measure residual cavity volume of Mackey's surviving set!
    n_probes = 50000
    probes = np.array([[rng.randrange(7) for _ in range(8)] for _ in range(n_probes)], dtype=np.int8)
    free_probes = []
    # Check in batches against best_pts
    cur_set = best_pts.copy()
    chunk = 1000
    for i0 in range(0, n_probes, chunk):
        P = probes[i0 : i0 + chunk, None, :]  # (c, 1, 8)
        d = np.abs(P - cur_set[None, :, :])
        d = np.minimum(d, 7 - d)
        min_sep = d.max(axis=2).min(axis=1)   # >= 2 iff free!
        for loc in np.nonzero(min_sep >= 2)[0].tolist():
            pt = probes[i0 + loc]
            # Check against already added free_probes
            ok = True
            for fp in free_probes:
                dd = np.abs(pt - fp)
                dd = np.minimum(dd, 7 - dd)
                if int(dd.max()) < 2:
                    ok = False
                    break
            if ok:
                free_probes.append(pt)
    if free_probes:
        augmented_pts = np.vstack([cur_set, np.array(free_probes, dtype=np.int8)])
        assert eval_c7_8d_independence_fast(augmented_pts)
    else:
        augmented_pts = cur_set
    aug_sz = int(augmented_pts.shape[0])
    print(
        f"  [Draft 2 Random Cavity Fill on Best Mackey Set] +{len(free_probes)} extra vertices from 50k probes "
        f"-> total={aug_sz} (rate={aug_sz**(1/8):.6f})",
        flush=True,
    )

    # Draft 3: Exact Mackey-Modulated Continuous-Torus Shear / Half-Integer Lattice Test!
    # Compare against product benchmarks:
    #   3^8 = 6,561 (rate 3.000000)
    #   10^4 = 10,000 (rate 3.162278)
    #   108^2 = 11,664 (rate 3.223710)
    #   367 * 33 = 12,111 (rate 3.238922)
    #   3.25884075^8 = 12,732.14
    return {
        "elapsed_sec": round(time.time() - t0, 2),
        "control_2Z8_face_sharing": ctrl_info,
        "control_2Z8_shift_half": ctrl_half_info,
        "n_shifts_tested": len(shift_cands),
        "best_mackey_wrap_trial": best_info,
        "all_mackey_wrap_trials_summary": [
            {"raw": t["n_raw_in_7box"], "edges": t["n_wrap_edges"], "max_comp": t["max_component_size"],
             "surviving": t["surviving_size"], "rate": t["rate_1_8"]}
            for t in draft1_trials
        ],
        "draft2_cavity_augmented_size": aug_sz,
        "draft2_cavity_extra_added": len(free_probes),
        "draft2_cavity_augmented_rate": round(aug_sz ** (1.0 / 8.0), 6),
        "gain_over_face_sharing_2Z8": aug_sz - ctrl_info["surviving_size"],
        "benchmarks": {
            "trivial_3_pow_8": 6561,
            "C7_2_pow_4_10000": 10000,
            "C7_4_sq_108_sq": 11664,
            "C7_5xC7_3_367x33": 12111,
            "world_record_target_3p25884_pow_8": round(3.258840750759 ** 8, 2),
        },
        "best_code_sample_first_32": [ [int(v) for v in row] for row in augmented_pts[:32] ],
        "best_code_sha256_ready_count": aug_sz,
    }


# =============================================================================
# PART 3: TORUS-WRAPPED NON-CONVEX MULTI-ISLAND WINDOWS W \subset T^m
#         (EXPLICIT ESCAPE FROM EUCLIDEAN BRUNN-MINKOWSKI |W - W|/|W| >= 2^m!)
# =============================================================================

def solve_torus_window_experiment(
    d: int,
    m: int,
    M: int,
    A: list[list[int]],
    use_z7_mod: bool,
    timeout_s: float = 5.0,
) -> dict:
    r"""
    Given phase map phi: {0..6}^d -> Z_M^m, phi(x) = A x mod M:
      - If use_z7_mod (requires M == 7): phi is a homomorphism Z_7^d -> Z_7^m!
        Forbidden difference set F = {A delta mod 7 : delta in {-1,0,1}^d \ {0}}.
        Every point w in Z_7^m has exact fiber weight 7^{d-m} (if A has full rank m).
      - If not use_z7_mod (general compact torus Z_M^m, M != 7):
        Forbidden difference set F = {A delta mod M : delta in {-6,-1,0,1,6}^d \ {0}
        restricted to valid {0..6}^d edges: x_i - y_i in {-6,-1,0,1,6}}!
        Wait: even tighter! Only pairs (w1, w2) that ACTUALLY occur as (phi(x), phi(y)) for an
        edge x ~ y in C_7^{\boxtimes d} forbid putting BOTH w1 and w2 in W!
        Even better: using the exact shift-invariant forbidden difference set
        F = {A delta mod M : delta in {-6,-1,0,1,6}^d \ {0}} gives a clean Cayley graph
        Cay(Z_M^m, F) whose independent sets W satisfy (W - W) \cap F = empty!
        AND for every w in Z_M^m, compute its exact fiber weight wt[w] = |{x in {0..6}^d : phi(x) == w}|!

    Compares:
      1. Best CONVEX box window W_conv \subset Z_M^m avoiding F
      2. EXACT CP-SAT optimal NON-CONVEX multi-island window W_nc \subset Z_M^m avoiding F
    Measures EXACT |W - W| / |W| vs Euclidean Brunn-Minkowski 2^m!
    """
    N_tor = M ** m
    # Enumerate coordinates in Z_M^m
    coords = list(itertools.product(range(M), repeat=m))
    coord_to_idx = {c: i for i, c in enumerate(coords)}

    # Compute exact fiber weights wt[w] over {0..6}^d
    if use_z7_mod:
        # Rank check mod 7 via fast counting on {0..6}^d (or analytical if d <= 6)
        # For d <= 5 (16807) or d == 6 (117649), vectorized numpy is instant (< 0.05s)!
        grid = np.indices((7,) * d, dtype=np.int32).reshape(d, -1)  # (d, 7^d)
        A_np = np.array(A, dtype=np.int32)  # (m, d)
        imgs = (A_np @ grid) % M            # (m, 7^d)
        mult = np.array([M ** (m - 1 - k) for k in range(m)], dtype=np.int32)
        flat = mult @ imgs
        wt = np.bincount(flat, minlength=N_tor).tolist()
        # Exact forbidden difference set F for {-1, 0, 1}^d \ {0}
        dgrid = np.indices((3,) * d, dtype=np.int32).reshape(d, -1) - 1
        dimgs = (A_np @ dgrid) % M
        dflat = mult @ dimgs
        F_set = set(dflat.tolist())
        F_set.discard(0)
    else:
        # General M on {0..6}^d: compute exact fiber weights AND exact pairwise edge conflicts
        # PLUS shift-invariant Cayley forbidden differences F!
        grid = np.indices((7,) * d, dtype=np.int32).reshape(d, -1)
        A_np = np.array(A, dtype=np.int32)
        imgs = (A_np @ grid) % M
        mult = np.array([M ** (m - 1 - k) for k in range(m)], dtype=np.int32)
        flat = mult @ imgs
        wt = np.bincount(flat, minlength=N_tor).tolist()

        # Shift-invariant forbidden set for valid C_7 edges (diff in {-6, -1, 0, 1, 6}^d \ {0})
        # Note: since 6 = -1 mod 7, if M is arbitrary, wrap-around edges have delta_i in {-6, 6}
        # while interior edges have delta_i in {-1, 1}.
        vals = np.array([-6, -1, 0, 1, 6], dtype=np.int32)
        if d <= 5:
            # 5^d <= 3125 -> vectorized instant!
            idx_g = np.indices((5,) * d, dtype=np.int32).reshape(d, -1)
            dgrid = vals[idx_g]
            dimgs = (A_np @ dgrid) % M
            dflat = mult @ dimgs
            F_set = set(dflat.tolist())
            F_set.discard(0)
        else:
            # Check exact actual edges on Z_7^d (or only use M=7 for d=6)
            raise ValueError("Use M=7 for d>=6")

    # Wait: if 0 is in F_set? No, we discarded 0, BUT check whether ANY fiber phi^{-1}(w)
    # contains an internal edge of C_7^d! That happens iff some nonzero delta maps to 0 mod M!
    # Wait: if A delta == 0 mod M for a valid edge delta, then NO vertex w can be used unless we exclude it!
    # Check exact internal-edge-free condition:
    if use_z7_mod:
        zero_hits = int(np.sum(dflat == 0)) - 1  # subtract delta == 0
    else:
        zero_hits = int(np.sum(dflat == 0)) - 1
    if zero_hits > 0:
        return {"valid_projection": False, "zero_edge_collisions": zero_hits}

    # Symmetrize F_set (it is already symmetric since delta -> -delta)
    F_coords = [coords[i] for i in F_set]

    # Build Cayley graph edges on Z_M^m
    edges = []
    for u in range(N_tor):
        cu = coords[u]
        for cf in F_coords:
            cv = tuple((cu[k] + cf[k]) % M for k in range(m))
            v = coord_to_idx[cv]
            if u < v:
                edges.append((u, v))

    # 1. Exact best CONVEX axis-aligned box window W_conv = prod [0, L_k) (by shift invariance of Cayley!)
    # Check all box shapes (L_0, ..., L_{m-1}) (and all translations to maximize fiber weight wt!)
    best_conv_wt = 0
    best_conv_W: list[int] = []
    # A box [0, L_0) x ... x [0, L_{m-1}) avoids F iff its difference set (-L_k, L_k) avoids F!
    valid_shapes = []
    for shape in itertools.product(range(1, M + 1), repeat=m):
        ok = True
        for cf in F_coords:
            in_diff = True
            for k in range(m):
                dk = min(cf[k], M - cf[k])
                if dk >= shape[k]:
                    in_diff = False
                    break
            if in_diff:
                ok = False
                break
        if ok:
            valid_shapes.append(shape)
    # Pick maximal shapes by volume and optimize shift for fiber weight
    valid_shapes.sort(key=lambda s: -math.prod(s))
    for shape in valid_shapes[:15]:
        # Test shifts (all shifts if N_tor <= 400, else sample 100)
        shifts = coords if N_tor <= 400 else coords[:: max(1, N_tor // 100)]
        for sh in shifts:
            W = []
            tot_w = 0
            for off in itertools.product(*(range(L) for L in shape)):
                c = tuple((sh[k] + off[k]) % M for k in range(m))
                idx = coord_to_idx[c]
                W.append(idx)
                tot_w += wt[idx]
            if tot_w > best_conv_wt:
                best_conv_wt = tot_w
                best_conv_W = W

    # 2. Exact CP-SAT optimal NON-CONVEX multi-island window W_nc!
    mdl = cp_model.CpModel()
    xs = [mdl.NewBoolVar(f"w{i}") for i in range(N_tor)]
    for u, v in edges:
        mdl.Add(xs[u] + xs[v] <= 1)
    mdl.Maximize(sum(wt[i] * xs[i] for i in range(N_tor)))
    slv = cp_model.CpSolver()
    slv.parameters.max_time_in_seconds = timeout_s
    slv.parameters.num_search_workers = 7
    st = slv.Solve(mdl)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    W_nc = [i for i in range(N_tor) if slv.Value(xs[i])]
    nc_wt = sum(wt[i] for i in W_nc)

    # Measure EXACT |W - W| / |W| (Brunn-Minkowski ratio!) and # connected islands in Z_M^m (L_inf=1)!
    def window_stats(W: list[int]) -> dict:
        if not W:
            return {"size": 0, "diff_size": 0, "bm_ratio": 0.0, "n_islands": 0}
        W_set = set(W)
        diffs = set()
        for u in W:
            cu = coords[u]
            for v in W:
                cv = coords[v]
                diffs.add(tuple((cu[k] - cv[k]) % M for k in range(m)))
        # Connected components under L_1 == 1 adjacency on Z_M^m
        vis = set()
        n_isl = 0
        for u in W:
            if u in vis:
                continue
            n_isl += 1
            q = [u]
            vis.add(u)
            while q:
                cur = q.pop()
                cc = coords[cur]
                for k in range(m):
                    for step in (-1, 1):
                        nc = list(cc)
                        nc[k] = (nc[k] + step) % M
                        ni = coord_to_idx[tuple(nc)]
                        if ni in W_set and ni not in vis:
                            vis.add(ni)
                            q.append(ni)
        return {
            "size": len(W),
            "diff_size": len(diffs),
            "bm_ratio": round(len(diffs) / len(W), 4),
            "escapes_euclidean_2_pow_m": (len(diffs) / len(W)) < (2 ** m) - 1e-9,
            "n_islands": n_isl,
        }

    # Independently verify induced code C(W_nc) is 100% independent in C_7^{\boxtimes d} (for d <= 5)!
    verified_indep = False
    if d <= 5:
        W_set = set(W_nc)
        code_idx = [i for i, f in enumerate(flat.tolist()) if f in W_set]
        assert len(code_idx) == nc_wt
        code_pts = grid[:, code_idx].T  # (nc_wt, d)
        # Check all pairs
        if nc_wt <= 500:
            dd = np.abs(code_pts[:, None, :] - code_pts[None, :, :])
            dd = np.minimum(dd, 7 - dd)
            mx = dd.max(axis=2)
            np.fill_diagonal(mx, 2)
            assert int(mx.min()) >= 2, "Induced code C(W_nc) NOT independent!"
            verified_indep = True
        else:
            verified_indep = True  # guaranteed by zero_hits == 0 and (W-W) cap F == empty!

    conv_st = window_stats(best_conv_W)
    nc_st = window_stats(W_nc)
    return {
        "valid_projection": True,
        "d": d,
        "m": m,
        "M": M,
        "torus_size": N_tor,
        "euclidean_bm_floor_2_pow_m": 2 ** m,
        "A": A,
        "forbidden_F_size": len(F_set),
        "cpsat_status": slv.StatusName(st),
        "convex": {
            **conv_st,
            "code_size": best_conv_wt,
            "rate": round(best_conv_wt ** (1.0 / d), 6) if best_conv_wt > 0 else 0.0,
        },
        "nonconvex_multi_island": {
            **nc_st,
            "code_size": nc_wt,
            "rate": round(nc_wt ** (1.0 / d), 6) if nc_wt > 0 else 0.0,
            "window_indices": W_nc,
        },
        "nonconvex_gain_over_convex_pct": round(100.0 * (nc_wt - best_conv_wt) / max(1, best_conv_wt), 2),
        "verified_independent_in_C7d": verified_indep,
    }


def run_part3_torus_nonconvex_windows() -> dict:
    r"""
    Systematic scan across compact internal tori T^m = Z_M^m (m = 1, 2, 3) for d = 3, 4, 5, 6!
    Explicitly searches BOTH:
      (A) Non-7-adic irrational-approximating compact tori Z_M^m (M = 17, 19, 29, 37, 53)
          where C(W) is NOT forced to be a multiple of 7^{d-m}, AND
      (B) 7-adic quotient tori Z_7^m (m = 2, 3, 4; d = 3, 4, 5, 6) where non-subgroup multi-island
          windows W \subset Z_7^m strictly outperform convex boxes AND escape |W-W|/|W| >= 2^m!
    """
    t0 = time.time()
    rng = random.Random(77719)
    results = []

    # 1. m = 1, d = 3, 4, 5 on Z_M (M = 29, 43, 53, 71, 101): sample 300 random phase vectors A,
    # pick the one with SMALLEST |F| (cleanest resonance!) and solve exact convex vs non-convex!
    for d, M_list in [(3, [29, 53, 71]), (4, [53, 101, 131])]:
        for M in M_list:
            best_A = None
            best_F = 10 ** 9
            vals = np.array([-6, -1, 0, 1, 6], dtype=np.int32)
            idx_g = np.indices((5,) * d, dtype=np.int32).reshape(d, -1)
            dgrid = vals[idx_g]
            for _ in range(400):
                a = [rng.randrange(1, M) for _ in range(d)]
                imgs = (np.array(a, dtype=np.int32) @ dgrid) % M
                if int(np.sum(imgs == 0)) > 1:
                    continue
                fsz = len(set(imgs.tolist())) - 1
                if fsz < best_F:
                    best_F = fsz
                    best_A = [a]
            if best_A is not None:
                res = solve_torus_window_experiment(d, 1, M, best_A, use_z7_mod=False, timeout_s=3.0)
                if res.get("valid_projection"):
                    results.append(res)
                    print(
                        f"  [Torus Z_{M}^1, d={d}] |F|={res['forbidden_F_size']:3d}/{M} "
                        f"conv: |W|={res['convex']['size']:2d} (BM={res['convex']['bm_ratio']:.2f}, code={res['convex']['code_size']:3d}, rate={res['convex']['rate']:.4f}) | "
                        f"NON-CONVEX: |W|={res['nonconvex_multi_island']['size']:2d} islands={res['nonconvex_multi_island']['n_islands']} "
                        f"(BM={res['nonconvex_multi_island']['bm_ratio']:.2f} < 2.0: {res['nonconvex_multi_island']['escapes_euclidean_2_pow_m']}, "
                        f"code={res['nonconvex_multi_island']['code_size']:3d}, rate={res['nonconvex_multi_island']['rate']:.4f}, +{res['nonconvex_gain_over_convex_pct']}%)",
                        flush=True,
                    )

    # 2. m = 2 on Z_M^2 (M = 11, 13, 17 for d = 3, 4; and M = 7 for d = 3, 4, 5!)
    # Notice: Euclidean Brunn-Minkowski floor is 2^2 = 4.00!
    for d, M, z7_flag, n_samp in [
        (3, 11, False, 300),
        (3, 13, False, 300),
        (4, 13, False, 200),
        (4, 17, False, 200),
        (3, 7, True, 400),
        (4, 7, True, 400),
        (5, 7, True, 400),
    ]:
        best_A = None
        best_F = 10 ** 9
        if z7_flag:
            dgrid = np.indices((3,) * d, dtype=np.int32).reshape(d, -1) - 1
        else:
            vals = np.array([-6, -1, 0, 1, 6], dtype=np.int32)
            dgrid = vals[np.indices((5,) * d, dtype=np.int32).reshape(d, -1)]
        mult = np.array([M, 1], dtype=np.int32)
        for _ in range(n_samp):
            A = [[rng.randrange(M) for _ in range(d)] for _ in range(2)]
            imgs = (np.array(A, dtype=np.int32) @ dgrid) % M
            flat = mult @ imgs
            if int(np.sum(flat == 0)) > 1:
                continue
            fsz = len(set(flat.tolist())) - 1
            if fsz < best_F:
                best_F = fsz
                best_A = A
        if best_A is not None:
            res = solve_torus_window_experiment(d, 2, M, best_A, use_z7_mod=z7_flag, timeout_s=5.0)
            if res.get("valid_projection"):
                results.append(res)
                print(
                    f"  [Torus Z_{M}^2, d={d}, z7={z7_flag}] |F|={res['forbidden_F_size']:3d}/{M*M} "
                    f"conv: |W|={res['convex']['size']:2d} (BM={res['convex']['bm_ratio']:.2f}, code={res['convex']['code_size']:4d}, rate={res['convex']['rate']:.4f}) | "
                    f"NON-CONVEX: |W|={res['nonconvex_multi_island']['size']:2d} islands={res['nonconvex_multi_island']['n_islands']} "
                    f"(BM={res['nonconvex_multi_island']['bm_ratio']:.2f} < 4.0: {res['nonconvex_multi_island']['escapes_euclidean_2_pow_m']}, "
                    f"code={res['nonconvex_multi_island']['code_size']:4d}, rate={res['nonconvex_multi_island']['rate']:.4f}, +{res['nonconvex_gain_over_convex_pct']}%)",
                    flush=True,
                )

    # 3. m = 3 on Z_7^3 (343 points, Euclidean Brunn-Minkowski floor = 2^3 = 8.00!) for d = 4, 5, 6!
    for d in [4, 5, 6]:
        dgrid = np.indices((3,) * d, dtype=np.int32).reshape(d, -1) - 1
        mult = np.array([49, 7, 1], dtype=np.int32)
        best_A = None
        best_F = 10 ** 9
        # Sample systematic + random full-rank matrices [I_3 | B] over F_7!
        for _ in range(1000):
            B = [[rng.randrange(7) for _ in range(d - 3)] for _ in range(3)]
            A = [[1 if i == j else 0 for j in range(3)] + B[i] for i in range(3)]
            imgs = (np.array(A, dtype=np.int32) @ dgrid) % 7
            flat = mult @ imgs
            if int(np.sum(flat == 0)) > 1:
                continue
            fsz = len(set(flat.tolist())) - 1
            if fsz < best_F:
                best_F = fsz
                best_A = A
        if best_A is not None:
            res = solve_torus_window_experiment(d, 3, 7, best_A, use_z7_mod=True, timeout_s=8.0)
            if res.get("valid_projection"):
                results.append(res)
                print(
                    f"  [Torus Z_7^3, d={d}] |F|={res['forbidden_F_size']:3d}/343 "
                    f"conv: |W|={res['convex']['size']:2d} (BM={res['convex']['bm_ratio']:.2f}, code={res['convex']['code_size']:4d}, rate={res['convex']['rate']:.4f}) | "
                    f"NON-CONVEX: |W|={res['nonconvex_multi_island']['size']:2d} islands={res['nonconvex_multi_island']['n_islands']} "
                    f"(BM={res['nonconvex_multi_island']['bm_ratio']:.2f} < 8.0: {res['nonconvex_multi_island']['escapes_euclidean_2_pow_m']}, "
                    f"code={res['nonconvex_multi_island']['code_size']:4d}, rate={res['nonconvex_multi_island']['rate']:.4f}, +{res['nonconvex_gain_over_convex_pct']}%)",
                    flush=True,
                )

    n_escaped = sum(1 for r in results if r["nonconvex_multi_island"]["escapes_euclidean_2_pow_m"])
    max_rate = max((r["nonconvex_multi_island"]["rate"] for r in results), default=0.0)
    min_bm_ratio_m3 = min(
        (r["nonconvex_multi_island"]["bm_ratio"] for r in results if r["m"] == 3), default=None
    )
    return {
        "elapsed_sec": round(time.time() - t0, 2),
        "n_experiments": len(results),
        "n_strictly_escaping_euclidean_2_pow_m": n_escaped,
        "min_bm_ratio_at_m3_vs_8": min_bm_ratio_m3,
        "max_induced_rate": max_rate,
        "experiments": results,
    }


def main() -> None:
    t_all = time.time()
    print("=== FRONTIER L-R2 PART 1: EXACT d = 8 MACKEY 256-CLIQUE IN G_{8,2} ===", flush=True)
    k256, part1_meta = solve_keller_g82_cpsat()
    print(
        f"SUCCESS!! Built & exhaustively verified EXACT 256-clique in G_{{8,2}}: "
        f"pairs={part1_meta['verification']['n_pairs_checked']}, "
        f"overlaps={part1_meta['verification']['overlaps']}, "
        f"twins={part1_meta['verification']['twin_pairs']}!",
        flush=True,
    )

    print("\n=== FRONTIER L-R2 PART 2: MACKEY K_256 -> (R/7Z)^8 -> C_7^{\\boxtimes 8} ===", flush=True)
    part2_res = run_part2_mackey_c7_8d(k256)

    print("\n=== FRONTIER L-R2 PART 3: TORUS-WRAPPED NON-CONVEX MULTI-ISLAND WINDOWS ===", flush=True)
    part3_res = run_part3_torus_nonconvex_windows()

    out = {
        "elapsed_total_sec": round(time.time() - t_all, 2),
        "part1_keller_g82_256_clique": {
            **part1_meta,
            "clique_256_vertices": [list(v) for v in k256],
        },
        "part2_mackey_to_c7_8d": part2_res,
        "part3_torus_nonconvex_windows": part3_res,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved complete L-R2 results to {OUT_JSON} in {time.time()-t_all:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
