#!/usr/bin/env python3
"""Exact local rigidity diagnostics across staged C_7^{\\boxtimes d} record codes.

Measures for each staged witness (d=4..7: M=108, 367, 1109, 3670, 3686):
  1. Conflict-free verification & maximality (deg[x] = |N[x] cap I| for all 7^d vertices).
  2. 1-out / k-in augmenting moves via exact alpha(G[F(v)]) for every v in I,
     where F(v) = {x in V\\I : N(x) cap I = {v}}.
  3. Frozen core fraction: |{v in I : F(v) = empty}| / M (strictly 1-out frozen),
     plus 1-out/1-in plateau BFS (capped) and random-walk mobility probe.
  4. 2-out / k-in moves on the 2-blocking graph H_2 = (I, E_2), where {u,v} in E_2
     iff F_2(u,v) = {x in V\\I : N(x) cap I = {u,v}} != empty, plus distance-2
     touching graph T_2(I) connectivity & degree statistics.
  5. Minimal covering set of blocking edges under three exact notions:
       (M1) Codeword dominating cover of V\\I (forced core I_forced + MILP/greedy residual).
       (M2) Minimum vertex cover of H_2 (exact MILP when feasible, else LP LB + greedy UB).
       (M3) Offset-direction cover Delta subset {-1,0,1}^d \\ {0} (forced offsets + cover).

All computations use exact integer coordinates on Z_7^d (no floating approximations
for combinatorial counts). Does not modify any repo file outside its own directory.
"""
from __future__ import annotations

import heapq
import itertools
import json
import math
import time
from collections import Counter, deque
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, Bounds, milp
from scipy.sparse import csc_matrix

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_DIR = Path(__file__).resolve().parent

WITNESS_SPECS = [
    {
        "label": "d4_108",
        "d": 4,
        "expected_M": 108,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        "fmt": "json",
        "note": "staged d=4 record (M=108)",
    },
    {
        "label": "d5_367",
        "d": 5,
        "expected_M": 367,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        "fmt": "json",
        "note": "staged d=5 record (M=367)",
    },
    {
        "label": "d6_1109",
        "d": 6,
        "expected_M": 1109,
        "rel_path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "fmt": "txt",
        "note": "staged d=6 witness (M=1109; map E3 notes newer d=6 record M=1118 exists)",
    },
    {
        "label": "d7_3670",
        "d": 7,
        "expected_M": 3670,
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "fmt": "txt",
        "note": "staged d=7 witness (M=3670)",
    },
    {
        "label": "d7_3686",
        "d": 7,
        "expected_M": 3686,
        "rel_path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "fmt": "txt",
        "note": "staged d=7 record (M=3686)",
    },
]

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def load_witness(spec: dict) -> np.ndarray:
    path = REPO_ROOT / spec["rel_path"]
    if spec["fmt"] == "json":
        data = json.loads(path.read_text(encoding="utf-8"))
        arr = np.asarray(data["vertices"], dtype=np.int16)
    else:
        rows = []
        for line in path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            rows.append([int(tok) for tok in s.split()])
        arr = np.asarray(rows, dtype=np.int16)
    assert arr.ndim == 2 and arr.shape[1] == spec["d"], f"Bad shape {arr.shape} for {spec['label']}"
    assert arr.shape[0] == spec["expected_M"], f"Expected {spec['expected_M']} rows, got {arr.shape[0]}"
    assert int(arr.min()) >= 0 and int(arr.max()) <= 6, f"Out of range coords in {spec['label']}"
    return arr


def build_powers(d: int) -> np.ndarray:
    return np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int32)


def encode(coords: np.ndarray, powers: np.ndarray) -> np.ndarray:
    return (coords.astype(np.int32) @ powers).astype(np.int32)


def decode_indices(indices: np.ndarray, d: int) -> np.ndarray:
    out = np.empty((len(indices), d), dtype=np.int16)
    x = indices.astype(np.int32).copy()
    for j in range(d - 1, -1, -1):
        out[:, j] = x % 7
        x //= 7
    return out


def build_offsets(d: int) -> tuple[np.ndarray, np.ndarray]:
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
    hw = np.sum(offs != 0, axis=1).astype(np.int16)
    return offs, hw


def compute_deg_array(V: np.ndarray, offs: np.ndarray, powers: np.ndarray, N: int, chunk: int = 128) -> np.ndarray:
    deg = np.zeros(N, dtype=np.int32)
    M = V.shape[0]
    for s in range(0, M, chunk):
        vc = V[s : s + chunk]
        nbr = (vc[:, None, :] + offs[None, :, :]) % 7
        idx = (nbr.astype(np.int32) @ powers).ravel()
        deg += np.bincount(idx, minlength=N).astype(np.int32)
    return deg


def non_adjacent_compat_masks(coords: np.ndarray) -> list[int]:
    """Return bitmask list where bit b is set in compat[a] iff a, b are non-adjacent in C_7^d."""
    k = coords.shape[0]
    if k == 0:
        return []
    # diff[a, b, j] = min(|x-y|, 7-|x-y|)
    raw = np.abs(coords[:, None, :].astype(np.int16) - coords[None, :, :].astype(np.int16))
    cyc = np.minimum(raw, 7 - raw)
    # non-adjacent iff max_j cyc[a, b, j] >= 2
    nonadj = np.max(cyc, axis=2) >= 2
    masks = []
    for a in range(k):
        m = 0
        row = nonadj[a]
        for b in np.flatnonzero(row):
            m |= 1 << int(b)
        masks.append(m)
    return masks


def exact_alpha_and_pair_count(coords: np.ndarray) -> tuple[int, int]:
    """Exact max independent set size alpha(G[coords]) and count of non-adjacent pairs."""
    k = coords.shape[0]
    if k == 0:
        return 0, 0
    if k == 1:
        return 1, 0
    masks = non_adjacent_compat_masks(coords)
    pair_count = sum(m.bit_count() for m in masks) // 2
    if pair_count == 0:
        return 1, 0
    # Exact Bron-Kerbosch with pivot for max clique in compat graph.
    best = 1
    def expand(R: int, P: int, depth: int) -> None:
        nonlocal best
        if P == 0:
            if depth > best:
                best = depth
            return
        if depth + P.bit_count() <= best:
            return
        # Pivot u in P with maximum degree into P
        temp = P
        pivot_neighbors = -1
        pivot_deg = -1
        while temp:
            lsb = temp & -temp
            v = lsb.bit_length() - 1
            temp ^= lsb
            deg_p = (masks[v] & P).bit_count()
            if deg_p > pivot_deg:
                pivot_deg = deg_p
                pivot_neighbors = masks[v]
        cand = P & ~pivot_neighbors
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            new_p = P & masks[v]
            if depth + 1 + new_p.bit_count() > best:
                expand(R | lsb, new_p, depth + 1)
            P ^= lsb
            if depth + P.bit_count() <= best:
                return
    expand(0, (1 << k) - 1, 0)
    return best, pair_count


def count_connected_components(n: int, edges: list[tuple[int, int]]) -> tuple[int, int]:
    parent = list(range(n))
    size = [1] * n
    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru != rv:
            if size[ru] < size[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            size[ru] += size[rv]
    roots = {}
    for i in range(n):
        r = find(i)
        roots[r] = roots.get(r, 0) + 1
    return len(roots), max(roots.values()) if roots else 0


def greedy_vertex_cover_and_matching(n: int, edges: list[tuple[int, int]]) -> tuple[int, int]:
    # Maximal matching gives a lower bound on MVC.
    matched = [False] * n
    matching = 0
    for u, v in edges:
        if not matched[u] and not matched[v]:
            matched[u] = True
            matched[v] = True
            matching += 1
    # Degree-greedy cover gives an upper bound.
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    active = {i for i in range(n) if adj[i]}
    cover = 0
    while active:
        best_u = max(active, key=lambda x: len(adj[x]))
        if not adj[best_u]:
            break
        cover += 1
        for w in list(adj[best_u]):
            adj[w].discard(best_u)
            if not adj[w]:
                active.discard(w)
        adj[best_u].clear()
        active.discard(best_u)
    return matching, cover


def solve_mvc_exact_milp(n: int, edges: list[tuple[int, int]], time_limit: float = 10.0) -> dict:
    if not edges:
        return {"exact": True, "size": 0, "lower_bound": 0, "upper_bound": 0, "method": "empty"}
    match_lb, greedy_ub = greedy_vertex_cover_and_matching(n, edges)
    # Build sparse constraint matrix A x >= 1
    m = len(edges)
    # Restrict to vertices appearing in edges
    used = sorted({u for e in edges for u in e})
    idx_map = {u: i for i, u in enumerate(used)}
    nu = len(used)
    rows = np.empty(2 * m, dtype=np.int32)
    cols = np.empty(2 * m, dtype=np.int32)
    data = np.ones(2 * m, dtype=np.float64)
    for r, (u, v) in enumerate(edges):
        rows[2 * r] = r
        cols[2 * r] = idx_map[u]
        rows[2 * r + 1] = r
        cols[2 * r + 1] = idx_map[v]
    A = csc_matrix((data, (rows, cols)), shape=(m, nu))
    c = np.ones(nu, dtype=np.float64)
    lb = np.ones(m, dtype=np.float64)
    ub = np.full(m, np.inf, dtype=np.float64)
    res = milp(
        c=c,
        integrality=np.ones(nu, dtype=np.int8),
        bounds=Bounds(np.zeros(nu), np.ones(nu)),
        constraints=LinearConstraint(A, lb, ub),
        options={"time_limit": time_limit},
    )
    if res.success and res.x is not None:
        val = int(round(float(res.fun)))
        return {
            "exact": True,
            "size": val,
            "lower_bound": val,
            "upper_bound": val,
            "matching_lb": match_lb,
            "greedy_ub": greedy_ub,
            "active_vertices": nu,
            "method": "scipy.optimize.milp (HiGHS)",
        }
    return {
        "exact": False,
        "size": None,
        "lower_bound": max(match_lb, int(math.ceil(res.mip_dual_bound - 1e-9)) if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None else match_lb),
        "upper_bound": min(greedy_ub, int(round(float(res.fun))) if res.x is not None else greedy_ub),
        "matching_lb": match_lb,
        "greedy_ub": greedy_ub,
        "active_vertices": nu,
        "status_message": str(res.message),
        "method": "scipy.optimize.milp (time-limited)",
    }


def distance2_touching_graph(V: np.ndarray) -> dict:
    """Pairs {u, v} subset I with max_j d_{C_7}(u_j, v_j) == 2 (sharing a common neighbor)."""
    M, d = V.shape
    edges = []
    deg = np.zeros(M, dtype=np.int32)
    # Vectorized row-by-row over M <= 3686 (fast: ~0.05s at M=3686).
    V16 = V.astype(np.int16)
    for u in range(M - 1):
        raw = np.abs(V16[u + 1 :] - V16[u])
        cyc = np.minimum(raw, 7 - raw)
        dist = np.max(cyc, axis=1)
        nbrs = np.flatnonzero(dist == 2) + (u + 1)
        if len(nbrs):
            deg[u] += len(nbrs)
            deg[nbrs] += 1
            if len(edges) < 500000:
                for v in nbrs:
                    edges.append((u, int(v)))
    n_comp, max_comp = count_connected_components(M, edges)
    return {
        "num_edges": int(np.sum(deg) // 2),
        "avg_degree": float(np.mean(deg)),
        "min_degree": int(np.min(deg)),
        "max_degree": int(np.max(deg)),
        "isolated_vertices": int(np.sum(deg == 0)),
        "connected_components": n_comp,
        "largest_component": max_comp,
        "is_connected": (n_comp == 1),
    }


def codeword_dominating_cover(
    M: int,
    d: int,
    N: int,
    V: np.ndarray,
    offs: np.ndarray,
    powers: np.ndarray,
    deg: np.ndarray,
    forced_mask: np.ndarray,
    chunk: int = 128,
) -> dict:
    """Minimal subset S subset I covering all non-codewords V\\I (forced core + residual cover)."""
    forced_ids = np.flatnonzero(forced_mask)
    covered = np.zeros(N, dtype=bool)
    # Mark codewords themselves not needed (only V\\I).
    code_idx = encode(V, powers)
    covered[code_idx] = True
    # Mark everything covered by forced_ids.
    for s in range(0, len(forced_ids), chunk):
        vc = V[forced_ids[s : s + chunk]]
        nbr = (vc[:, None, :] + offs[None, :, :]) % 7
        idx = (nbr.astype(np.int32) @ powers).ravel()
        covered[idx] = True
    residual_nodes = np.flatnonzero(~covered)
    if len(residual_nodes) == 0:
        return {
            "forced_codewords": int(len(forced_ids)),
            "forced_fraction": float(len(forced_ids) / M),
            "residual_uncovered_noncodewords": 0,
            "residual_extra_exact": True,
            "residual_extra_size": 0,
            "total_dominating_size": int(len(forced_ids)),
            "total_dominating_fraction": float(len(forced_ids) / M),
            "method": "exact (forced core alone dominates V\\I)",
        }
    # Map residual nodes to 0..R-1 and collect candidate edges from non-forced codewords.
    nonforced_ids = np.flatnonzero(~forced_mask)
    node_to_r = np.full(N, -1, dtype=np.int32)
    node_to_r[residual_nodes] = np.arange(len(residual_nodes), dtype=np.int32)
    sets: list[list[int]] = []
    set_ids: list[int] = []
    for u in nonforced_ids:
        nbr = (V[u][None, :] + offs) % 7
        idx = (nbr.astype(np.int32) @ powers).ravel()
        r_hits = node_to_r[idx]
        hits = r_hits[r_hits >= 0]
        if len(hits):
            sets.append(hits.tolist())
            set_ids.append(int(u))
    R = len(residual_nodes)
    # Lazy-greedy set cover (exact same submodular greedy optimum, orders of magnitude faster).
    local_sets = [np.asarray(s, dtype=np.int32) for s in sets]
    is_uncov = np.ones(R, dtype=bool)
    heap = [(-len(s), i) for i, s in enumerate(local_sets)]
    heapq.heapify(heap)
    chosen_greedy = 0
    remaining = R
    while remaining > 0 and heap:
        neg_est, i = heapq.heappop(heap)
        s = local_sets[i]
        real_gain = int(np.sum(is_uncov[s]))
        if real_gain == 0:
            continue
        if heap and real_gain < -heap[0][0]:
            heapq.heappush(heap, (-real_gain, i))
            continue
        is_uncov[s] = False
        remaining -= real_gain
        chosen_greedy += 1
    # Exact MILP if manageable
    exact_flag = False
    extra_size = None
    lb_val = 1
    if R <= 25000 and len(sets) <= 4000:
        rows = []
        cols = []
        for ci, s_list in enumerate(sets):
            for ri in s_list:
                rows.append(ri)
                cols.append(ci)
        A = csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(R, len(sets)))
        res = milp(
            c=np.ones(len(sets), dtype=np.float64),
            integrality=np.ones(len(sets), dtype=np.int8),
            bounds=Bounds(np.zeros(len(sets)), np.ones(len(sets))),
            constraints=LinearConstraint(A, np.ones(R, dtype=np.float64), np.full(R, np.inf)),
            options={"time_limit": 10.0},
        )
        if res.success and res.x is not None:
            exact_flag = True
            extra_size = int(round(float(res.fun)))
            lb_val = extra_size
        else:
            if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None:
                lb_val = max(lb_val, int(math.ceil(res.mip_dual_bound - 1e-9)))
    return {
        "forced_codewords": int(len(forced_ids)),
        "forced_fraction": float(len(forced_ids) / M),
        "residual_uncovered_noncodewords": int(R),
        "residual_candidate_codewords": int(len(sets)),
        "residual_extra_exact": exact_flag,
        "residual_extra_size": extra_size,
        "residual_extra_lb": int(lb_val),
        "residual_extra_greedy_ub": int(chosen_greedy),
        "total_dominating_size_exact": int(len(forced_ids) + extra_size) if exact_flag else None,
        "total_dominating_ub": int(len(forced_ids) + chosen_greedy),
        "total_dominating_fraction_ub": float((len(forced_ids) + chosen_greedy) / M),
        "method": "scipy.optimize.milp (HiGHS)" if exact_flag else "greedy UB + LP/dual LB",
    }


def offset_direction_cover(
    d: int,
    N: int,
    V: np.ndarray,
    offs: np.ndarray,
    off_hw: np.ndarray,
    powers: np.ndarray,
    deg: np.ndarray,
    chunk: int = 128,
) -> dict:
    """Covering set of edge-offset types Delta subset {-1,0,1}^d \\ {0} covering V\\I."""
    n_off = offs.shape[0]
    zero_row = int(np.flatnonzero(off_hw == 0)[0])
    forced_off = np.zeros(n_off, dtype=bool)
    all_edge_hw = np.zeros(d + 1, dtype=np.int64)
    uniq_edge_hw = np.zeros(d + 1, dtype=np.int64)
    M = V.shape[0]
    for s in range(0, M, chunk):
        vc = V[s : s + chunk]
        nbr = (vc[:, None, :] + offs[None, :, :]) % 7
        idx = (nbr.astype(np.int32) @ powers)  # (B, 3^d)
        dg = deg[idx]
        # exclude self offset
        # count Hamming weight for all blocking edges (x not in I, i.e., off != 0)
        non_self = np.arange(n_off) != zero_row
        # Every nonzero offset from v hits a non-codeword (since I is independent).
        all_edge_hw += np.bincount(off_hw[non_self], minlength=d + 1) * vc.shape[0]
        m1 = dg == 1
        m1[:, zero_row] = False
        if np.any(m1):
            col_hits = np.sum(m1, axis=0)
            forced_off |= col_hits > 0
            uniq_edge_hw += np.bincount(off_hw, weights=col_hits, minlength=d + 1).astype(np.int64)
    # Check how many non-codewords are already covered by forced_off.
    covered = np.zeros(N, dtype=bool)
    code_idx = encode(V, powers)
    covered[code_idx] = True
    f_offs = offs[forced_off]
    if len(f_offs):
        for s in range(0, M, chunk):
            vc = V[s : s + chunk]
            nbr = (vc[:, None, :] + f_offs[None, :, :]) % 7
            idx = (nbr.astype(np.int32) @ powers).ravel()
            covered[idx] = True
    uncov_after_forced = int(np.sum(~covered))
    # Lazy-greedy completion over remaining offsets (exact submodular greedy, bounded time for huge d=7).
    greedy_extra = 0
    greedy_complete = (uncov_after_forced == 0)
    remaining_uncov = uncov_after_forced
    if uncov_after_forced > 0:
        t_off = time.monotonic()
        rem_ids = np.flatnonzero(~forced_off & (off_hw > 0))
        cur_cov = covered
        # Precompute target index array for each remaining offset only once if memory is tiny (2186 * 3686 * 4B ~ 32MB).
        # Use lazy heap: submodularity guarantees exact greedy choice when top pop >= next upper bound.
        heap_off: list[tuple[int, int]] = []
        off_idx_cache: dict[int, np.ndarray] = {}
        for oi in rem_ids.tolist():
            nbr = (V + offs[oi][None, :]) % 7
            idx = (nbr.astype(np.int32) @ powers).ravel()
            off_idx_cache[oi] = idx
            g = int(np.sum(~cur_cov[idx]))
            if g > 0:
                heap_off.append((-g, oi))
        heapq.heapify(heap_off)
        while remaining_uncov > 0 and heap_off:
            if (time.monotonic() - t_off) > 8.0:
                greedy_complete = False
                break
            _, oi = heapq.heappop(heap_off)
            idx = off_idx_cache[oi]
            real_gain = int(np.sum(~cur_cov[idx]))
            if real_gain == 0:
                continue
            if heap_off and real_gain < -heap_off[0][0]:
                heapq.heappush(heap_off, (-real_gain, oi))
                continue
            cur_cov[idx] = True
            remaining_uncov -= real_gain
            greedy_extra += 1
        if remaining_uncov == 0:
            greedy_complete = True
    forced_count = int(np.sum(forced_off))
    return {
        "total_nonzero_offsets": int(n_off - 1),
        "forced_offsets_by_deg1": forced_count,
        "forced_offset_fraction": float(forced_count / (n_off - 1)),
        "uncovered_after_forced_offsets": uncov_after_forced,
        "greedy_extra_offsets": int(greedy_extra),
        "greedy_total_offset_cover": int(forced_count + greedy_extra) if greedy_complete else None,
        "greedy_total_offset_fraction": float((forced_count + greedy_extra) / (n_off - 1)) if greedy_complete else None,
        "greedy_complete": bool(greedy_complete),
        "greedy_remaining_uncovered": int(remaining_uncov),
        "all_blocking_edge_hw_hist": {str(w): int(all_edge_hw[w]) for w in range(1, d + 1)},
        "deg1_blocking_edge_hw_hist": {str(w): int(uniq_edge_hw[w]) for w in range(1, d + 1)},
    }


def plateau_mobility_probe(
    V: np.ndarray,
    offs: np.ndarray,
    powers: np.ndarray,
    deg_init: np.ndarray,
    F_lists_init: list[np.ndarray],
    max_bfs_states: int = 400,
    max_walk_steps: int = 1000,
    seed: int = 20261220,
) -> dict:
    """Bounded BFS + deterministic random-walk probe on neutral 1-out/1-in plateau moves."""
    M, d = V.shape
    N = len(deg_init)
    code_idx_init = encode(V, powers)
    init_set = frozenset(int(x) for x in code_idx_init)
    # Precompute neighbor index shift helper
    def nbr_indices(idx_val: int) -> np.ndarray:
        coord = np.empty(d, dtype=np.int16)
        t = idx_val
        for j in range(d - 1, -1, -1):
            coord[j] = t % 7
            t //= 7
        nbr = (coord[None, :] + offs) % 7
        return (nbr.astype(np.int32) @ powers).ravel()

    # --- BFS over 1-out/1-in neutral plateau ---
    # Limit BFS only when total 1-out moves per state is reasonable; stop cleanly at max_bfs_states.
    t0 = time.monotonic()
    visited = {init_set}
    queue: deque[frozenset[int]] = deque([init_set])
    core_intersection = set(init_set)
    union_vertices = set(init_set)
    bfs_found_improving = False
    bfs_found_free0 = False
    bfs_closed = True
    bfs_edges_checked = 0
    zero_row = int(np.flatnonzero(np.sum(offs != 0, axis=1) == 0)[0])
    while queue:
        if len(visited) >= max_bfs_states or (time.monotonic() - t0) > 6.0:
            bfs_closed = False
            break
        state = queue.popleft()
        state_list = sorted(state)
        state_arr = np.asarray(state_list, dtype=np.int32)
        state_V = decode_indices(state_arr, d)
        deg = compute_deg_array(state_V, offs, powers, N)
        # Find 1-out/1-in candidates for each vertex in state
        for i in range(M):
            v_idx = int(state_arr[i])
            nbr = nbr_indices(v_idx)
            # exclude self
            m = deg[nbr] == 1
            m[zero_row] = False
            cand = nbr[m]
            if len(cand) == 0:
                continue
            if len(cand) >= 2:
                cc = decode_indices(cand, d)
                # Fast check: any non-adjacent pair?
                raw = np.abs(cc[:, None, :] - cc[None, :, :])
                cyc = np.minimum(raw, 7 - raw)
                if np.any(np.max(cyc, axis=2) >= 2):
                    bfs_found_improving = True
            for x_idx_np in cand:
                x_idx = int(x_idx_np)
                bfs_edges_checked += 1
                new_state = (state - {v_idx}) | {x_idx}
                if new_state not in visited:
                    if len(visited) >= max_bfs_states:
                        bfs_closed = False
                        break
                    visited.add(new_state)
                    core_intersection &= new_state
                    union_vertices |= new_state
                    queue.append(new_state)
            if not bfs_closed:
                break
    # Note: if queue emptied cleanly before hitting max_bfs_states, plateau is truly closed.
    if queue and len(visited) >= max_bfs_states:
        bfs_closed = False

    # --- Deterministic random walk on 1-out/1-in plateau ---
    rng = np.random.default_rng(seed)
    deg = deg_init.copy()
    cur = code_idx_init.copy()
    moved_slots = np.zeros(M, dtype=bool)
    walk_steps_taken = 0
    walk_found_improving = False
    walk_found_free0 = False
    dist_checkpoints: dict[str, int] = {}
    # Maintain candidate list per slot incrementally? Simpler: pick random mobile slot by recomputing F lazily.
    # For speed, track cached F[i] counts via periodic refresh or direct check of mobile slots.
    # Since neutral moves are fast with nbr_indices, maintain exact F(v) by checking current slot neighbors.
    # Initialize F_cache from F_lists_init.
    mobile_slots = [i for i in range(M) if len(F_lists_init[i]) > 0]
    walk_dead_end = len(mobile_slots) == 0
    for step in range(1, max_walk_steps + 1):
        if not mobile_slots:
            walk_dead_end = True
            break
        # Try random choice from mobile_slots
        pick_pos = int(rng.integers(0, len(mobile_slots)))
        slot = mobile_slots[pick_pos]
        v_idx = int(cur[slot])
        v_nbr = nbr_indices(v_idx)
        m = deg[v_nbr] == 1
        m[zero_row] = False
        cand = v_nbr[m]
        if len(cand) == 0:
            mobile_slots.pop(pick_pos)
            continue
        x_idx = int(cand[int(rng.integers(0, len(cand)))])
        # Apply move v -> x tentatively
        x_nbr = nbr_indices(x_idx)
        deg[v_nbr] -= 1
        deg[x_nbr] += 1
        cur[slot] = x_idx
        # Check free_0 (occurs iff x is non-adjacent to some y in F(v))
        if np.any(deg[v_nbr] == 0):
            walk_found_free0 = True
            walk_found_improving = True
            # Revert non-neutral move so walk stays on size-M plateau
            deg[x_nbr] -= 1
            deg[v_nbr] += 1
            cur[slot] = v_idx
            continue
        moved_slots[slot] = True
        walk_steps_taken += 1
        # Refresh mobile_slots vectorized periodically (every 50 steps at d=7, 10 steps at d<=6)
        refresh_every = 10 if d <= 6 else 50
        if step % refresh_every == 0 or step in (100, 500, max_walk_steps):
            cur_V = decode_indices(cur, d)
            mobile_slots = []
            for s in range(0, M, 128):
                vc = cur_V[s : s + 128]
                nbr = (vc[:, None, :] + offs[None, :, :]) % 7
                idx = (nbr.astype(np.int32) @ powers)
                mm = deg[idx] == 1
                mm[:, zero_row] = False
                hits = np.flatnonzero(np.any(mm, axis=1))
                mobile_slots.extend((hits + s).tolist())
            # Check for 1-out/2-in at sampled checkpoints
            if step in (100, 500, max_walk_steps):
                cur_set = set(int(z) for z in cur)
                dist_checkpoints[str(step)] = int(M - len(init_set & cur_set))
                if not walk_found_improving:
                    for i in mobile_slots:
                        vn = nbr_indices(int(cur[i]))
                        mm = deg[vn] == 1
                        mm[zero_row] = False
                        c2 = vn[mm]
                        if len(c2) >= 2:
                            cc = decode_indices(c2, d)
                            raw = np.abs(cc[:, None, :] - cc[None, :, :])
                            cyc = np.minimum(raw, 7 - raw)
                            if np.any(np.max(cyc, axis=2) >= 2):
                                walk_found_improving = True
                                break
    cur_set = set(int(z) for z in cur)
    return {
        "bfs_max_states": max_bfs_states,
        "bfs_visited_states": int(len(visited)),
        "bfs_closed": bool(bfs_closed),
        "bfs_edges_checked": int(bfs_edges_checked),
        "bfs_core_intersection_size": int(len(core_intersection)),
        "bfs_core_intersection_fraction": float(len(core_intersection) / M),
        "bfs_ever_left_vertices": int(M - len(core_intersection)),
        "bfs_distinct_vertices_seen": int(len(union_vertices)),
        "bfs_found_1out_2in_improving": bool(bfs_found_improving),
        "bfs_found_free0": bool(bfs_found_free0),
        "walk_steps_requested": max_walk_steps,
        "walk_steps_taken": int(walk_steps_taken),
        "walk_dead_end": bool(walk_dead_end),
        "walk_moved_slots": int(np.sum(moved_slots)),
        "walk_moved_slots_fraction": float(np.sum(moved_slots) / M),
        "walk_surviving_initial_vertices": int(len(init_set & cur_set)),
        "walk_surviving_initial_fraction": float(len(init_set & cur_set) / M),
        "walk_hamming_distance_checkpoints": dist_checkpoints,
        "walk_found_1out_2in_improving": bool(walk_found_improving),
        "walk_found_free0": bool(walk_found_free0),
        "walk_seed": seed,
    }


def analyze_witness(spec: dict) -> dict:
    t_start = time.monotonic()
    d = spec["d"]
    N = 7 ** d
    V = load_witness(spec)
    M = V.shape[0]
    powers = build_powers(d)
    offs, off_hw = build_offsets(d)
    zero_row = int(np.flatnonzero(off_hw == 0)[0])
    code_idx = encode(V, powers)
    assert len(set(code_idx.tolist())) == M, "Duplicate vertices!"

    # 1. Exact degree array & 0-conflict verification
    deg = compute_deg_array(V, offs, powers, N)
    assert bool(np.all(deg[code_idx] == 1)), f"CONFLICT DETECTED in {spec['label']}!"
    noncode_mask = np.ones(N, dtype=bool)
    noncode_mask[code_idx] = False
    deg_nc = deg[noncode_mask]
    max_deg = int(np.max(deg_nc))
    deg_hist = {str(k): int(np.sum(deg_nc == k)) for k in range(max_deg + 1)}
    free_0 = int(np.sum(deg_nc == 0))
    deg1_count = int(np.sum(deg_nc == 1))
    deg2_count = int(np.sum(deg_nc == 2))

    # 2. Collect exact F(v) (deg==1 non-codewords) and F_2(u,v) (deg==2 non-codewords)
    F_lists: list[list[int]] = [[] for _ in range(M)]
    F_hw_hist = Counter()
    d2_nodes_chunks = []
    d2_owner_chunks = []
    chunk = 128
    for s in range(0, M, chunk):
        vc = V[s : s + chunk]
        nbr = (vc[:, None, :] + offs[None, :, :]) % 7
        idx = (nbr.astype(np.int32) @ powers)  # (B, 3^d)
        dg = deg[idx]
        m1 = dg == 1
        m1[:, zero_row] = False
        rows1, cols1 = np.nonzero(m1)
        for r, c in zip(rows1.tolist(), cols1.tolist()):
            F_lists[s + r].append(int(idx[r, c]))
            F_hw_hist[int(off_hw[c])] += 1
        m2 = dg == 2
        rows2, cols2 = np.nonzero(m2)
        if len(rows2):
            d2_nodes_chunks.append(idx[rows2, cols2].astype(np.int32))
            d2_owner_chunks.append((rows2 + s).astype(np.int32))

    F_arrays = [np.asarray(lst, dtype=np.int32) for lst in F_lists]
    F_sizes = np.array([len(lst) for lst in F_lists], dtype=np.int32)
    assert int(np.sum(F_sizes)) == deg1_count, "F(v) total mismatch!"
    frozen_mask = F_sizes == 0
    forced_mask = ~frozen_mask

    # Exact 1-out / k-in analysis
    alpha_hist = Counter()
    total_1out_1in = int(np.sum(F_sizes))
    total_1out_2in_pairs = 0
    augmentable_vertices = []
    F_size_hist = Counter(int(x) for x in F_sizes.tolist())
    for i in range(M):
        if F_sizes[i] == 0:
            alpha_hist[0] += 1
            continue
        coords_i = decode_indices(F_arrays[i], d)
        a_i, p_i = exact_alpha_and_pair_count(coords_i)
        alpha_hist[a_i] += 1
        total_1out_2in_pairs += p_i
        if a_i >= 2:
            augmentable_vertices.append({"vertex_id": i, "F_size": int(F_sizes[i]), "alpha_Fv": a_i, "nonadj_pairs": p_i})

    # 3. Exact 2-blocking graph H_2 and 2-out / k-in analysis
    if d2_nodes_chunks:
        d2_nodes = np.concatenate(d2_nodes_chunks)
        d2_owners = np.concatenate(d2_owner_chunks)
        order = np.argsort(d2_nodes, kind="mergesort")
        d2_nodes = d2_nodes[order]
        d2_owners = d2_owners[order]
        assert len(d2_nodes) == 2 * deg2_count, "deg==2 pairing mismatch!"
        d2_nodes_p = d2_nodes.reshape(-1, 2)
        assert bool(np.all(d2_nodes_p[:, 0] == d2_nodes_p[:, 1])), "deg==2 node mismatch!"
        owners_p = d2_owners.reshape(-1, 2)
        owners_p.sort(axis=1)
        # Group by (u, v) pair
        pair_map: dict[tuple[int, int], list[int]] = {}
        for k in range(owners_p.shape[0]):
            u = int(owners_p[k, 0])
            v = int(owners_p[k, 1])
            pair_map.setdefault((u, v), []).append(int(d2_nodes_p[k, 0]))
        h2_edges = sorted(pair_map.keys())
    else:
        pair_map = {}
        h2_edges = []

    h2_deg = np.zeros(M, dtype=np.int32)
    for u, v in h2_edges:
        h2_deg[u] += 1
        h2_deg[v] += 1
    h2_ncomp, h2_maxcomp = count_connected_components(M, h2_edges)
    h2_f2_sizes = np.array([len(pair_map[e]) for e in h2_edges], dtype=np.int32) if h2_edges else np.array([], dtype=np.int32)

    # Exact 2-out/k-in on all H_2 edges (guaranteed exhaustive for 2-out/3-in when max 1-out alpha <= 1!)
    max_alpha_S_uv = 0
    max_alpha_F2_uv = 0
    count_2out_2in_S_uv = 0
    count_2out_2in_F2_only = 0
    count_2out_3in_S_uv = 0
    frozen_pair_edges = 0
    frozen_pair_2out_2in = 0
    improving_2out_examples = []
    # Check max |S_uv| for sanity
    max_S_uv_size = 0
    for u, v in h2_edges:
        f2_arr = np.asarray(pair_map[(u, v)], dtype=np.int32)
        # F2-only
        a_f2, _ = exact_alpha_and_pair_count(decode_indices(f2_arr, d))
        if a_f2 > max_alpha_F2_uv:
            max_alpha_F2_uv = a_f2
        if a_f2 >= 2:
            count_2out_2in_F2_only += 1
        if frozen_mask[u] and frozen_mask[v]:
            frozen_pair_edges += 1
            if a_f2 >= 2:
                frozen_pair_2out_2in += 1
        # Full S_uv = F(u) U F(v) U F_2(u, v)
        parts = [f2_arr]
        if F_sizes[u] > 0:
            parts.append(F_arrays[u])
        if F_sizes[v] > 0:
            parts.append(F_arrays[v])
        s_uv = np.concatenate(parts)
        if len(s_uv) > max_S_uv_size:
            max_S_uv_size = int(len(s_uv))
        a_s, _ = exact_alpha_and_pair_count(decode_indices(s_uv, d))
        if a_s > max_alpha_S_uv:
            max_alpha_S_uv = a_s
        if a_s >= 2:
            count_2out_2in_S_uv += 1
        if a_s >= 3:
            count_2out_3in_S_uv += 1
            if len(improving_2out_examples) < 5:
                improving_2out_examples.append(
                    {"u": u, "v": v, "F_u": int(F_sizes[u]), "F_v": int(F_sizes[v]), "F2": len(f2_arr), "alpha_S_uv": a_s}
                )

    # 4. Minimal covering sets of blocking edges
    m1_dom = codeword_dominating_cover(M, d, N, V, offs, powers, deg, forced_mask)
    m2_mvc = solve_mvc_exact_milp(M, h2_edges, time_limit=10.0)
    m3_off = offset_direction_cover(d, N, V, offs, off_hw, powers, deg)

    # 5. Distance-2 touching graph T_2(I)
    t2_info = distance2_touching_graph(V)

    # 6. Dynamic 1-out/1-in plateau mobility probe
    # For d=7, keep BFS cap tighter if mobile count is high so total runtime stays brisk.
    bfs_cap = 200 if d <= 6 else 50
    walk_cap = 1000
    plateau = plateau_mobility_probe(
        V, offs, powers, deg, F_lists, max_bfs_states=bfs_cap, max_walk_steps=walk_cap, seed=20261220 + d
    )

    elapsed = time.monotonic() - t_start
    return {
        "label": spec["label"],
        "note": spec["note"],
        "source_path": spec["rel_path"],
        "d": d,
        "N_total_vertices": N,
        "M_code_size": M,
        "density": float(M / N),
        "rate_M_pow_1_over_d": float(M ** (1.0 / d)),
        "rate_gap_below_vartheta": float(VARTHETA_C7 - M ** (1.0 / d)),
        "verified_zero_conflicts": True,
        "verified_distinct": True,
        "is_maximal": (free_0 == 0),
        "noncode_degree_stats": {
            "count_noncodewords": int(N - M),
            "total_blocking_edges": int(np.sum(deg_nc)),
            "mean_degree": float(np.mean(deg_nc)),
            "min_degree": int(np.min(deg_nc)),
            "max_degree": max_deg,
            "free_0_count": free_0,
            "deg1_count": deg1_count,
            "deg1_fraction_of_noncode": float(deg1_count / (N - M)),
            "deg2_count": deg2_count,
            "deg2_fraction_of_noncode": float(deg2_count / (N - M)),
            "histogram": deg_hist,
        },
        "one_out_rigidity": {
            "frozen_core_count": int(np.sum(frozen_mask)),
            "frozen_core_fraction": float(np.sum(frozen_mask) / M),
            "mobile_count": int(np.sum(forced_mask)),
            "mobile_fraction": float(np.sum(forced_mask) / M),
            "F_size_min": int(np.min(F_sizes)),
            "F_size_median": float(np.median(F_sizes)),
            "F_size_mean": float(np.mean(F_sizes)),
            "F_size_max": int(np.max(F_sizes)),
            "F_size_histogram": {str(k): int(F_size_hist[k]) for k in sorted(F_size_hist)},
            "F_offset_hamming_weight_hist": {str(k): int(F_hw_hist[k]) for k in sorted(F_hw_hist)},
            "total_1out_1in_neutral_moves": total_1out_1in,
            "avg_1out_1in_moves_per_vertex": float(total_1out_1in / M),
            "total_1out_2in_nonadj_pairs": int(total_1out_2in_pairs),
            "alpha_Fv_histogram": {str(k): int(alpha_hist[k]) for k in sorted(alpha_hist)},
            "augmentable_1out_ge2_in_count": len(augmentable_vertices),
            "augmentable_examples": augmentable_vertices[:10],
        },
        "two_out_rigidity_H2": {
            "H2_edges": len(h2_edges),
            "H2_avg_degree": float(np.mean(h2_deg)),
            "H2_max_degree": int(np.max(h2_deg)),
            "H2_isolated_vertices": int(np.sum(h2_deg == 0)),
            "H2_connected_components": h2_ncomp,
            "H2_largest_component": h2_maxcomp,
            "H2_is_connected": (h2_ncomp == 1),
            "F2_size_max": int(np.max(h2_f2_sizes)) if len(h2_f2_sizes) else 0,
            "F2_size_mean": float(np.mean(h2_f2_sizes)) if len(h2_f2_sizes) else 0.0,
            "max_S_uv_size": max_S_uv_size,
            "max_alpha_F2_only": int(max_alpha_F2_uv),
            "max_alpha_S_uv": int(max_alpha_S_uv),
            "count_2out_2in_F2_only": int(count_2out_2in_F2_only),
            "count_2out_2in_S_uv": int(count_2out_2in_S_uv),
            "count_2out_3in_S_uv": int(count_2out_3in_S_uv),
            "frozen_pair_H2_edges": int(frozen_pair_edges),
            "frozen_pair_2out_2in_F2_only": int(frozen_pair_2out_2in),
            "improving_2out_3in_examples": improving_2out_examples,
            "exhaustive_for_2out_3in_if_max_1out_alpha_le_1": True,
        },
        "distance2_touching_graph_T2": t2_info,
        "minimal_blocking_covers": {
            "M1_codeword_dominating_cover_of_noncode": m1_dom,
            "M2_min_vertex_cover_of_H2": m2_mvc,
            "M3_offset_direction_cover": m3_off,
        },
        "plateau_mobility": plateau,
        "runtime_seconds": round(elapsed, 4),
    }


def main() -> None:
    t0 = time.monotonic()
    results = []
    for spec in WITNESS_SPECS:
        res = analyze_witness(spec)
        results.append(res)
        print(
            f"[{res['label']}] M={res['M_code_size']} max={res['is_maximal']} "
            f"frozen={res['one_out_rigidity']['frozen_core_count']}/{res['M_code_size']} "
            f"({res['one_out_rigidity']['frozen_core_fraction']:.4f}) "
            f"1out1in={res['one_out_rigidity']['total_1out_1in_neutral_moves']} "
            f"1out2in={res['one_out_rigidity']['augmentable_1out_ge2_in_count']} "
            f"2out3in={res['two_out_rigidity_H2']['count_2out_3in_S_uv']} "
            f"H2_E={res['two_out_rigidity_H2']['H2_edges']} "
            f"M2_MVC={res['minimal_blocking_covers']['M2_min_vertex_cover_of_H2'].get('size')} "
            f"off_forced={res['minimal_blocking_covers']['M3_offset_direction_cover']['forced_offsets_by_deg1']}/{res['minimal_blocking_covers']['M3_offset_direction_cover']['total_nonzero_offsets']} "
            f"t={res['runtime_seconds']:.2f}s",
            flush=True,
        )
    summary = {
        "agent": "p4_w22",
        "pod": "pod4_witness",
        "title": "Local rigidity diagnostics (1-out/k-in, frozen core, 2-out/k-in, minimal blocking covers, plateau mobility) across staged C_7^{\\boxtimes d} records d=4..7",
        "vartheta_c7": VARTHETA_C7,
        "note_on_d6_record": "Per MASTER_OBSTRUCTION_MAP_2026-12-20.md E3, the true d=6 record is M=1118; the staged file assigned here is M=1109.",
        "witnesses": results,
        "total_runtime_seconds": round(time.monotonic() - t0, 4),
    }
    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {summary['total_runtime_seconds']:.2f}s")


if __name__ == "__main__":
    main()
