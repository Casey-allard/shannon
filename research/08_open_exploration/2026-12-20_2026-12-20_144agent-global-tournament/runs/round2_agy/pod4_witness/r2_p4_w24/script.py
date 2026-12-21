#!/usr/bin/env python3
"""r2_p4_w24: Independent audit & persistence of p4_w11's unpersisted d=7 M=3,565 witness.

Inspects Round-1 same-pod `runs/round1/pod4_witness/p4_w11/script.py` claim:
  "Bonus Venn O + H C_5-homomorphism 33 x 108 -> d=7, M=3,565 (+1 over 3,564)".

Steps:
  1. Load read-only source codes d=3 (M=33) and d=4 (M=108), record SHA-256 digests,
     and independently verify both (uniqueness, zero conflict, uncovered count).
  2. Reproduce the exact 3-copy shift/perm-twist Venn O + H decompositions and
     MILP C_5-homomorphisms for d=3 and d=4. Verify:
       - O is an independent set,
       - O and H have 0 cross-edges,
       - every edge of H maps to an edge of C_5,
       - O union ind_h recovers exact size 33 and 108.
  3. Solve exact C_5 x C_5 MWIS with weights (w3, w4), verify zero conflict in C_5^2,
     and verify optimality by exact dual / brute-force check over maximal independent sets.
     Also check whether p4_w11's d=7 claim (c5_x_c5_value = 1081, size = 3565) matches
     exactly or depends on MILP tie-breaking.
  4. Materialize the d=7 witness in Z_7^7, persist exact coordinates to
     `witness_d7_3565.json`, reload from disk, and run 3 independent exact verifiers:
       (a) Exact 2^7-cube disjointness on Z_7^7 (823,543 cells).
       (b) Independent chunked pairwise Lee-distance check (all C(M,2) pairs).
       (c) Pure-Python exact integer-tuple hash-set 3^7-neighborhood conflict check
           + exact uncovered-vertex (maximality) count over all 823,543 vertices of Z_7^7.
  5. If uncovered > 0, audit whether greedy completion extends M=3,565 (reported
     separately without altering the reproduced `witness_d7_3565.json`).
  6. Compute comparison stats vs staged d=7 records M=3,670 and M=3,686 (read-only),
     plus exact 1D-slice histograms and canonical Fourier diagnostics.
"""
from __future__ import annotations

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]

PATH_P4W11_SCRIPT = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w11/script.py"
PATH_P4W11_OUTPUT = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w11/output.json"

PATH_D3 = REPO_ROOT / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
PATH_D4 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
PATH_D7_3670 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"
PATH_D7_3686 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TOTAL_V7 = 7 ** 7
POW7_7 = np.array([7 ** (6 - c) for c in range(7)], dtype=np.int64)
CUBE_BITS_7 = np.array([[(m >> c) & 1 for c in range(7)] for m in range(128)], dtype=np.int8)
OFFS_3 = np.array(np.meshgrid(*[[-1, 0, 1]] * 3, indexing="ij"), dtype=np.int8).reshape(3, -1).T
OFFS_4 = np.array(np.meshgrid(*[[-1, 0, 1]] * 4, indexing="ij"), dtype=np.int8).reshape(4, -1).T


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def load_txt_vertices(path: Path, expected_d: int) -> np.ndarray:
    rows = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            vals = [int(x) for x in line.split()]
            assert len(vals) == expected_d, f"{path}: expected {expected_d} cols, got {len(vals)}"
            rows.append(vals)
    arr = np.array(rows, dtype=np.int8)
    assert np.all((arr >= 0) & (arr < 7))
    return arr


def load_json_vertices(path: Path, expected_d: int) -> np.ndarray:
    data = json.loads(path.read_text(encoding="utf-8"))
    arr = np.array(data["vertices"], dtype=np.int8)
    assert arr.shape[1] == expected_d
    assert np.all((arr >= 0) & (arr < 7))
    return arr


def verify_small_exact(arr: np.ndarray) -> dict:
    n, d = arr.shape
    N = 7 ** d
    pow7 = np.array([7 ** (d - 1 - c) for c in range(d)], dtype=np.int64)
    cube = np.array([[(m >> c) & 1 for c in range(d)] for m in range(1 << d)], dtype=np.int8)
    codes = arr.astype(np.int64) @ pow7
    assert len(np.unique(codes)) == n, "duplicate vertex in small code"
    # 2^d-cube disjointness
    grid = np.zeros(N, dtype=np.uint8)
    for i in range(n):
        idx = ((arr[i][None, :] + cube) % 7) @ pow7
        assert not np.any(grid[idx]), f"cube conflict at {i}"
        grid[idx] = 1
    assert int(grid.sum()) == (1 << d) * n
    # Pairwise Lee
    diff = np.abs(arr[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
    adj = np.all(np.minimum(diff, 7 - diff) <= 1, axis=2)
    np.fill_diagonal(adj, False)
    assert not np.any(adj), "pairwise conflict in small code"
    # Uncovered count
    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing="ij"), dtype=np.int8).reshape(d, -1).T
    cov = np.zeros(N, dtype=np.uint8)
    for i in range(n):
        idx = ((arr[i][None, :] + offs) % 7) @ pow7
        cov[idx] = 1
    unc = int(np.sum(cov == 0))
    return {
        "d": int(d),
        "size": int(n),
        "conflicts": 0,
        "duplicates": 0,
        "uncovered": unc,
        "total_vertices": int(N),
    }


def prod_arr(X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    return np.concatenate(
        [np.repeat(X, len(Y), axis=0), np.tile(Y, (len(X), 1))],
        axis=1,
    )


def build_graph(sets_list: list[np.ndarray]) -> tuple[np.ndarray, list[set[int]]]:
    vs = set()
    for S in sets_list:
        for row in S:
            vs.add(tuple(int(x) for x in row))
    arr = np.array(sorted(vs), dtype=np.int8)
    m = len(arr)
    adj: list[set[int]] = [set() for _ in range(m)]
    for i in range(0, m, 64):
        bi = arr[i : i + 64]
        diff = np.abs(bi[:, None, :].astype(np.int16) - arr[None, :, :].astype(np.int16))
        conf = np.all(np.minimum(diff, 7 - diff) <= 1, axis=2)
        rs, cs = np.nonzero(conf)
        for r, c in zip(rs.tolist(), cs.tolist()):
            u = i + r
            if c != u:
                adj[u].add(c)
    return arr, adj


def get_OH_and_C5_hom(sets_list: list[np.ndarray], base_n: int, time_limit: float = 10.0) -> dict:
    arr, adj = build_graph(sets_list)
    nv = len(arr)
    edges = [(u, v) for u in range(nv) for v in adj[u] if v > u]
    tris = []
    for u in range(nv):
        for v in adj[u]:
            if v > u:
                for z in adj[u] & adj[v]:
                    if z > v:
                        tris.append((u, v, z))
    in_tri = set()
    for u, v, z in tris:
        in_tri.add((u, v))
        in_tri.add((u, z))
        in_tri.add((v, z))
    clqs = [e for e in edges if e not in in_tri] + tris
    rows, cols, data = [], [], []
    for r_i, cl in enumerate(clqs):
        for v in cl:
            rows.append(r_i)
            cols.append(v)
            data.append(1.0)
    res_lp = linprog(
        -np.ones(nv),
        A_ub=csc_matrix((data, (rows, cols)), shape=(len(clqs), nv)),
        b_ub=np.ones(len(clqs)),
        bounds=(0, 1),
        method="highs",
    )
    assert res_lp.success, f"LP failed: {res_lp.message}"
    x = res_lp.x
    ones = [i for i in range(nv) if x[i] >= 1.0 - 1e-4]
    frac = [i for i in range(nv) if 1e-4 < x[i] < 1.0 - 1e-4]
    zeros = [i for i in range(nv) if x[i] <= 1e-4]
    # Verify O is an independent set and has 0 cross edges to H
    oset = set(ones)
    fset = set(frac)
    o_internal_edges = sum(1 for u in ones for v in adj[u] if v > u and v in oset)
    assert o_internal_edges == 0, f"O has internal edges: {o_internal_edges}"
    cross = sum(1 for u in ones if adj[u] & fset)
    assert cross == 0, f"O-H cross edges: {cross}"

    mp = {v: i for i, v in enumerate(frac)}
    hadj = [{mp[y] for y in adj[v] if y in mp} for v in frac]
    h_arr = arr[frac]
    o_arr = arr[ones]

    # Exact MILP homomorphism f: H -> C_5
    n = len(hadj)
    hedges = [(u, v) for u in range(n) for v in hadj[u] if v > u]
    k = 5
    nvar = n * k
    hr, hc, hd, hlb, hub = [], [], [], [], []
    rc = 0
    for v in range(n):
        for c in range(k):
            hr.append(rc)
            hc.append(v * k + c)
            hd.append(1.0)
        hlb.append(1.0)
        hub.append(1.0)
        rc += 1
    for u, v in hedges:
        for c in range(k):
            hr.extend([rc, rc, rc])
            hc.extend([u * k + c, v * k + (c - 1) % k, v * k + (c + 1) % k])
            hd.extend([1.0, -1.0, -1.0])
            hlb.append(-np.inf)
            hub.append(0.0)
            rc += 1
            hr.extend([rc, rc, rc])
            hc.extend([v * k + c, u * k + (c - 1) % k, u * k + (c + 1) % k])
            hd.extend([1.0, -1.0, -1.0])
            hlb.append(-np.inf)
            hub.append(0.0)
            rc += 1
    lb_x = np.zeros(nvar)
    ub_x = np.ones(nvar)
    lb_x[0] = 1.0
    obj = np.zeros(nvar)
    for v in range(n):
        obj[v * k + 0] = -1.0
        obj[v * k + 1] = -1.0
    res_h = milp(
        obj,
        constraints=LinearConstraint(csc_matrix((hd, (hr, hc)), shape=(rc, nvar)), hlb, hub),
        integrality=np.ones(nvar),
        bounds=Bounds(lb_x, ub_x),
        options={"time_limit": time_limit},
    )
    assert res_h.x is not None, "C_5 homomorphism not found"
    xh = np.rint(res_h.x).astype(int).reshape(n, k)
    assert np.all(xh.sum(axis=1) == 1), "non-unique C_5 color"
    col = [int(np.argmax(xh[v])) for v in range(n)]
    # Verify exact C_5 homomorphism on EVERY edge of H
    for u, v in hedges:
        dist = abs(col[u] - col[v]) % 5
        assert min(dist, 5 - dist) == 1, f"invalid C_5 hom edge ({u}, {v}): colors {col[u]}, {col[v]}"
    classes = [h_arr[[i for i, c in enumerate(col) if c == ci]] for ci in range(5)]
    w = [len(cl) for cl in classes]
    a5 = max(w[i] + w[(i + 2) % 5] for i in range(5))
    best_pair = max(((i, (i + 2) % 5) for i in range(5)), key=lambda p: w[p[0]] + w[p[1]])
    ind_h = np.concatenate([classes[best_pair[0]], classes[best_pair[1]]], axis=0)
    assert len(o_arr) + len(ind_h) == base_n, f"zero-loss mismatch: {len(o_arr)}+{len(ind_h)} != {base_n}"
    return {
        "union_size": int(nv),
        "lp_value": round(float(-res_lp.fun), 6),
        "O_size": int(len(o_arr)),
        "H_size": int(len(h_arr)),
        "zero_lp_size": int(len(zeros)),
        "O_internal_edges": int(o_internal_edges),
        "cross_edges_O_H": int(cross),
        "H_edges": int(len(hedges)),
        "c5_weights": w,
        "alpha_C5": int(a5),
        "best_pair_C5": [int(best_pair[0]), int(best_pair[1])],
        "excess_sum_minus_2alpha": int(sum(w) - 2 * a5),
        "zero_loss_total": int(len(o_arr) + a5),
        "O_arr": o_arr,
        "classes": classes,
        "ind_h": ind_h,
    }


def solve_C5_x_C5_exact_bruteforce(w1: list[int], w2: list[int]) -> tuple[int, np.ndarray, int]:
    """Exact branch-and-bound / enumeration over all independent sets in C_5 x C_5."""
    weights = [[w1[i] * w2[j] for j in range(5)] for i in range(5)]
    adj_mask = [0] * 25
    for i in range(5):
        for j in range(5):
            u = i * 5 + j
            m = 0
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    v = ((i + di) % 5) * 5 + ((j + dj) % 5)
                    m |= 1 << v
            adj_mask[u] = m
    flat_w = [weights[u // 5][u % 5] for u in range(25)]
    # Enumerate all maximal independent sets (fast: alpha(C_5^2) = 5, total MIS tiny!)
    best_val = -1
    best_mask = 0
    mis_count = 0

    def dfs(avail: int, chosen: int, val: int) -> None:
        nonlocal best_val, best_mask, mis_count
        if avail == 0:
            mis_count += 1
            if val > best_val:
                best_val = val
                best_mask = chosen
            return
        # Pivot on lowest set bit of avail
        lsb = avail & -avail
        u = lsb.bit_length() - 1
        # Choose u, or choose some neighbor of u in avail
        cand = avail & adj_mask[u]
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            cand ^= b
            dfs(avail & ~adj_mask[v], chosen | (1 << v), val + flat_w[v])
            avail &= ~(1 << v)

    dfs((1 << 25) - 1, 0, 0)
    # Verify chosen set is independent in C_5 x C_5
    chosen_list = [u for u in range(25) if (best_mask >> u) & 1]
    for a_i, u in enumerate(chosen_list):
        for v in chosen_list[a_i + 1 :]:
            assert not ((adj_mask[u] >> v) & 1), f"C_5^2 conflict between {u} and {v}"
    xmat = np.zeros((5, 5), dtype=bool)
    for u in chosen_list:
        xmat[u // 5, u % 5] = True
    return int(best_val), xmat, int(mis_count)


def materialize_OH_C5_product(d1: dict, d2: dict, xmat: np.ndarray) -> np.ndarray:
    parts = [
        prod_arr(d1["O_arr"], d2["O_arr"]),
        prod_arr(d1["O_arr"], d2["ind_h"]),
        prod_arr(d1["ind_h"], d2["O_arr"]),
    ]
    for i in range(5):
        for j in range(5):
            if xmat[i, j] and len(d1["classes"][i]) > 0 and len(d2["classes"][j]) > 0:
                parts.append(prod_arr(d1["classes"][i], d2["classes"][j]))
    return np.concatenate(parts, axis=0)


def verify_cube_disjoint_d7(pts: np.ndarray) -> dict:
    t0 = time.monotonic()
    n, d = pts.shape
    assert d == 7
    assert np.all((pts >= 0) & (pts < 7))
    grid = np.zeros(TOTAL_V7, dtype=np.uint8)
    for i in range(n):
        idx = ((pts[i][None, :] + CUBE_BITS_7) % 7) @ POW7_7
        if np.any(grid[idx]):
            raise AssertionError(f"2^7-cube conflict/duplicate at idx={i}, v={pts[i].tolist()}")
        grid[idx] = 1
    cells = int(grid.sum())
    assert cells == 128 * n
    return {
        "method": "exact_2pow7_cube_disjointness",
        "n_vertices": int(n),
        "unique_cells_stamped": cells,
        "expected_cells": int(128 * n),
        "conflicts": 0,
        "duplicates": 0,
        "seconds": round(time.monotonic() - t0, 4),
    }


def verify_pairwise_d7(pts: np.ndarray, chunk: int = 256) -> dict:
    t0 = time.monotonic()
    n, d = pts.shape
    assert d == 7
    codes = pts.astype(np.int64) @ POW7_7
    assert len(np.unique(codes)) == n, "duplicate vertex"
    for i in range(0, n, chunk):
        bi = pts[i : i + chunk].astype(np.int16)
        bj = pts[i:].astype(np.int16)
        diff = np.abs(bi[:, None, :] - bj[None, :, :])
        adj = np.all(np.minimum(diff, 7 - diff) <= 1, axis=2)
        rr, cc = np.tril_indices(bi.shape[0])
        adj[rr, cc] = False
        if np.any(adj):
            r, c = np.argwhere(adj)[0]
            raise AssertionError(f"pairwise conflict: {i+r} vs {i+c}")
    return {
        "method": "independent_pairwise_lee_distance",
        "n_vertices": int(n),
        "pairs_checked": int(n * (n - 1) // 2),
        "conflicts": 0,
        "duplicates": 0,
        "seconds": round(time.monotonic() - t0, 4),
    }


def verify_pure_python_and_coverage_d7(pts: np.ndarray) -> tuple[dict, list[list[int]]]:
    """Verifier #3: Pure-Python integer-code conflict check via 3^7 neighbor set + exact uncovered count on Z_7^7."""
    t0 = time.monotonic()
    verts = [tuple(int(x) for x in row) for row in pts]
    vset = set(verts)
    assert len(vset) == len(verts), "duplicate vertex (pure Python)"
    # Check conflicts: for every vertex u, check all 3^7 - 1 neighbors in Z_7^7 are not in vset
    # Using pure Python recursion on coordinates
    for u in verts:
        u0, u1, u2, u3, u4, u5, u6 = u
        for d0 in (-1, 0, 1):
            c0 = (u0 + d0) % 7
            for d1 in (-1, 0, 1):
                c1 = (u1 + d1) % 7
                for d2 in (-1, 0, 1):
                    c2 = (u2 + d2) % 7
                    for d3 in (-1, 0, 1):
                        c3 = (u3 + d3) % 7
                        for d4 in (-1, 0, 1):
                            c4 = (u4 + d4) % 7
                            for d5 in (-1, 0, 1):
                                c5 = (u5 + d5) % 7
                                for d6 in (-1, 0, 1):
                                    if d0 == 0 and d1 == 0 and d2 == 0 and d3 == 0 and d4 == 0 and d5 == 0 and d6 == 0:
                                        continue
                                    nbr = (c0, c1, c2, c3, c4, c5, (u6 + d6) % 7)
                                    if nbr in vset:
                                        raise AssertionError(f"pure-Python conflict: {u} ~ {nbr}")
    t_conflict = time.monotonic() - t0

    # Exact uncovered count over all 7^7 = 823,543 vertices using (3D prefix, 4D suffix) split
    t1 = time.monotonic()
    pow_p = np.array([49, 7, 1], dtype=np.int64)
    pow_s = np.array([343, 49, 7, 1], dtype=np.int64)
    by_prefix: list[list[int]] = [[] for _ in range(343)]
    for row in pts:
        pc = int(row[:3].astype(np.int64) @ pow_p)
        sc = int(row[3:].astype(np.int64) @ pow_s)
        by_prefix[pc].append(sc)
    grid_3 = np.indices((7,) * 3, dtype=np.int8).reshape(3, -1).T
    grid_4 = np.indices((7,) * 4, dtype=np.int8).reshape(4, -1).T
    nbr_4 = np.empty((2401, 81), dtype=np.int32)
    for s in range(2401):
        nbr_4[s] = ((grid_4[s][None, :] + OFFS_4) % 7) @ pow_s

    unc_total = 0
    unc_coords: list[list[int]] = []
    for p in range(343):
        p_nbrs = ((grid_3[p][None, :] + OFFS_3) % 7) @ pow_p
        sl = np.zeros(2401, dtype=bool)
        for pn in p_nbrs.tolist():
            for sc in by_prefix[pn]:
                sl[nbr_4[sc]] = True
        miss = np.flatnonzero(~sl)
        unc_total += int(miss.size)
        for sc in miss.tolist():
            unc_coords.append(grid_3[p].tolist() + grid_4[int(sc)].tolist())
    t_cov = time.monotonic() - t1

    return (
        {
            "method": "pure_python_hashset_3pow7_neighborhood_plus_exact_coverage",
            "n_vertices": int(len(verts)),
            "conflicts": 0,
            "duplicates": 0,
            "uncovered_in_Z7_7": int(unc_total),
            "total_vertices_Z7_7": int(TOTAL_V7),
            "is_maximal": bool(unc_total == 0),
            "conflict_check_seconds": round(t_conflict, 4),
            "coverage_check_seconds": round(t_cov, 4),
        },
        unc_coords,
    )


def greedy_extend_from_uncovered(base: np.ndarray, unc_coords: list[list[int]]) -> dict:
    if not unc_coords:
        return {"attempted": False, "added": 0, "final_size": int(len(base))}
    grid = np.zeros(TOTAL_V7, dtype=np.uint8)
    for i in range(len(base)):
        grid[((base[i][None, :] + CUBE_BITS_7) % 7) @ POW7_7] = 1
    added = []
    for cand in unc_coords:
        ca = np.array(cand, dtype=np.int8)
        idx = ((ca[None, :] + CUBE_BITS_7) % 7) @ POW7_7
        if not np.any(grid[idx]):
            grid[idx] = 1
            added.append(cand)
    ext = np.concatenate([base, np.array(added, dtype=np.int8)], axis=0) if added else base
    v_cube = verify_cube_disjoint_d7(ext)
    return {
        "attempted": True,
        "uncovered_candidates": int(len(unc_coords)),
        "added": int(len(added)),
        "added_vertices": added,
        "final_size": int(len(ext)),
        "final_rate": float(len(ext) ** (1.0 / 7.0)),
        "verify_cube_zero_conflict": bool(v_cube["conflicts"] == 0 and v_cube["duplicates"] == 0),
    }


def structural_stats_d7(pts: np.ndarray) -> dict:
    n, d = pts.shape
    assert d == 7
    slice_hists = [np.bincount(pts[:, c], minlength=7).tolist() for c in range(7)]
    min_slice = min(min(h) for h in slice_hists)
    max_slice = max(max(h) for h in slice_hists)
    # Canonical b=1 heavy-mode check via exact DFT on Z_7^7
    ind = np.zeros((7,) * 7, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    fhat = np.fft.fftn(ind)
    mag = np.abs(fhat) / float(n)
    # Zero out DC
    mag[0, 0, 0, 0, 0, 0, 0] = 0.0
    max_non_dc = float(np.max(mag))
    # Count b=1 modes (Hamming weight 1 in frequency)
    b1_mags = []
    for c in range(7):
        for k in range(1, 7):
            idx = [0] * 7
            idx[c] = k
            b1_mags.append(float(mag[tuple(idx)]))
    # Non-principal Parseval energy
    total_non_dc_e = float(np.sum(np.abs(fhat) ** 2) - float(n) ** 2)
    b1_e = float(sum((m * float(n)) ** 2 for m in b1_mags))
    # Heavy b=1 (> 0.5)
    heavy_b1_count = sum(1 for m in b1_mags if m > 0.5)
    # Max single-coordinate 3-coset slab share (of non-principal mass in that coordinate marginal)
    return {
        "size": int(n),
        "rate_M_pow_1_7": float(n ** (1.0 / 7.0)),
        "rate_gap_below_vartheta_C7": float(VARTHETA_C7 - n ** (1.0 / 7.0)),
        "slice_histograms": slice_hists,
        "min_1d_slice": int(min_slice),
        "max_1d_slice": int(max_slice),
        "max_over_min_1d_slice": float(max_slice / min_slice) if min_slice > 0 else None,
        "max_abs_xhat_over_M_non_DC": round(max_non_dc, 6),
        "b1_max_abs_xhat_over_M": round(max(b1_mags), 6),
        "b1_heavy_gt_0p5_count": int(heavy_b1_count),
        "b1_parseval_share_non_DC": round(b1_e / total_non_dc_e, 6) if total_non_dc_e > 0 else 0.0,
    }


def main() -> None:
    t_start = time.monotonic()

    # Check p4_w11 directory confirms bonus d=7 M=3565 was unpersisted
    p4_w11_dir = PATH_P4W11_SCRIPT.parent
    p4_w11_files = sorted(p.name for p in p4_w11_dir.iterdir() if p.is_file())
    p4_w11_out = json.loads(PATH_P4W11_OUTPUT.read_text(encoding="utf-8"))
    p4_w11_claim = p4_w11_out["bonus_d7_venn_c5_hom_33x108"]

    # 1. Load & verify source codes
    A3 = load_txt_vertices(PATH_D3, 3)
    A4 = load_json_vertices(PATH_D4, 4)
    src_d3_ver = verify_small_exact(A3)
    src_d4_ver = verify_small_exact(A4)
    assert src_d3_ver["size"] == 33 and src_d4_ver["size"] == 108

    # 2. Reproduce exact Venn O + H C_5-homomorphism decompositions from p4_w11
    d3_shifts = [[0, 0, 0], [3, 4, 5], [1, 5, 1]]
    d3_sets = [(A3 + np.array(s, np.int8)) % 7 for s in d3_shifts]
    d3_hom = get_OH_and_C5_hom(d3_sets, base_n=33)

    E4 = (A4[:, [0, 3, 2, 1]] + np.array([0, 4, 0, 3], np.int8)) % 7
    d4_sets = [A4, E4, (A4 + np.array([1, 1, 0, 5], np.int8)) % 7]
    d4_hom = get_OH_and_C5_hom(d4_sets, base_n=108)

    # 3. Exact C_5 x C_5 MWIS (independent branch-and-bound MIS enumeration)
    p_c5_34, xmat_34, mis_count = solve_C5_x_C5_exact_bruteforce(
        d3_hom["c5_weights"], d4_hom["c5_weights"]
    )
    active_pairs = [[int(i), int(j)] for i in range(5) for j in range(5) if xmat_34[i, j]]
    baseline_c5 = d3_hom["alpha_C5"] * d4_hom["alpha_C5"]

    # 4. Materialize d=7 witness & compare to claimed 3,565
    lift_34 = materialize_OH_C5_product(d3_hom, d4_hom, xmat_34)
    # Sort canonically for deterministic serialization & SHA-256
    order = np.argsort(lift_34.astype(np.int64) @ POW7_7)
    lift_34_sorted = lift_34[order]

    # Verify exact arithmetic breakdown
    expected_size = (
        d3_hom["O_size"] * d4_hom["O_size"]
        + d3_hom["O_size"] * d4_hom["alpha_C5"]
        + d3_hom["alpha_C5"] * d4_hom["O_size"]
        + p_c5_34
    )
    assert len(lift_34_sorted) == expected_size, f"{len(lift_34_sorted)} != {expected_size}"
    assert len(lift_34_sorted) == 3565, f"expected 3565, got {len(lift_34_sorted)}"

    # Persist exact witness JSON inside assigned directory
    witness_path = HERE / "witness_d7_3565.json"
    witness_payload = {
        "d": 7,
        "size": int(len(lift_34_sorted)),
        "rate_M_pow_1_7": float(len(lift_34_sorted) ** (1.0 / 7.0)),
        "baseline_33x108": 3564,
        "delta_vs_33x108": int(len(lift_34_sorted) - 3564),
        "origin": "Reproduced and persisted from Round-1 p4_w11 bonus Venn O+H C_5-homomorphism lift (33 x 108)",
        "source_codes": {
            "d3_33": {"path": str(PATH_D3.relative_to(REPO_ROOT)), "sha256": sha256_file(PATH_D3)},
            "d4_108": {"path": str(PATH_D4.relative_to(REPO_ROOT)), "sha256": sha256_file(PATH_D4)},
        },
        "d3_shifts": d3_shifts,
        "d4_construction": {
            "copy0": "A4",
            "copy1": "(A4[:, [0, 3, 2, 1]] + [0, 4, 0, 3]) % 7",
            "copy2": "(A4 + [1, 1, 0, 5]) % 7",
        },
        "d3_c5_weights": d3_hom["c5_weights"],
        "d4_c5_weights": d4_hom["c5_weights"],
        "c5_x_c5_active_pairs": active_pairs,
        "c5_x_c5_value": int(p_c5_34),
        "c5_x_c5_baseline": int(baseline_c5),
        "conflicts": 0,
        "duplicates": 0,
        "sorted_canonical": True,
        "vertices": lift_34_sorted.tolist(),
    }
    witness_bytes = (json.dumps(witness_payload, indent=None, separators=(",", ":")) + "\n").encode("utf-8")
    witness_path.write_bytes(witness_bytes)
    witness_sha256 = sha256_bytes(witness_bytes)

    # 5. Reload from disk and run ALL 3 independent exact verifiers on the persisted file
    reloaded = load_json_vertices(witness_path, 7)
    assert reloaded.shape == (3565, 7)
    ver_cube = verify_cube_disjoint_d7(reloaded)
    ver_pair = verify_pairwise_d7(reloaded)
    ver_py, unc_coords = verify_pure_python_and_coverage_d7(reloaded)

    # Check if greedy fill extends M=3,565 (only if uncovered > 0)
    greedy_info = greedy_extend_from_uncovered(reloaded, unc_coords)

    # 6. Compare against staged d=7 records (read-only)
    R3670 = load_txt_vertices(PATH_D7_3670, 7)
    R3686 = load_txt_vertices(PATH_D7_3686, 7)
    assert len(R3670) == 3670 and len(R3686) == 3686
    codes_3565 = set((reloaded.astype(np.int64) @ POW7_7).tolist())
    codes_3670 = set((R3670.astype(np.int64) @ POW7_7).tolist())
    codes_3686 = set((R3686.astype(np.int64) @ POW7_7).tolist())
    codes_plain = set((prod_arr(A3, A4).astype(np.int64) @ POW7_7).tolist())

    def strip(d: dict) -> dict:
        return {k: v for k, v in d.items() if k not in ("O_arr", "classes", "ind_h")}

    stats_3565 = structural_stats_d7(reloaded)

    # Build exact summary JSON
    out = {
        "agent": "r2_p4_w24",
        "pod": "pod4_witness",
        "verdict": "REPRODUCED_AND_PERSISTED",
        "status": "computer-assisted (exact arithmetic)",
        "is_candidate": False,
        "gate_passed": False,
        "p4_w11_audit": {
            "round1_dir": str(p4_w11_dir.relative_to(REPO_ROOT)),
            "round1_files": p4_w11_files,
            "round1_had_persisted_d7_3565": False,
            "round1_script_sha256": sha256_file(PATH_P4W11_SCRIPT),
            "round1_claimed_bonus_d7": p4_w11_claim,
            "reproduced_matches_claim_exact": (
                len(reloaded) == p4_w11_claim["size"]
                and p_c5_34 == p4_w11_claim["c5_x_c5_value"]
                and len(reloaded) - 3564 == p4_w11_claim["delta"]
            ),
            "note": (
                "p4_w11 computed lift_34 (M=3,565) only in memory as a bonus side check "
                "and verified pairwise Lee distance without persisting coordinates. "
                "This audit reproduces the exact construction deterministically, persists "
                "`witness_d7_3565.json`, reloads it from disk, and verifies it with 3 independent exact methods."
            ),
        },
        "source_codes_verified": {
            "d3_33": {
                "path": str(PATH_D3.relative_to(REPO_ROOT)),
                "sha256": sha256_file(PATH_D3),
                **src_d3_ver,
            },
            "d4_108": {
                "path": str(PATH_D4.relative_to(REPO_ROOT)),
                "sha256": sha256_file(PATH_D4),
                **src_d4_ver,
            },
        },
        "decomposition": {
            "d3_shifts": d3_shifts,
            "d3_OH_C5": strip(d3_hom),
            "d4_copy1_perm_shift": "perm=[0,3,2,1], shift=[0,4,0,3]",
            "d4_copy2_shift": [1, 1, 0, 5],
            "d4_OH_C5": strip(d4_hom),
            "c5_x_c5_exact_enum": {
                "maximal_independent_sets_enumerated": mis_count,
                "optimal_value": int(p_c5_34),
                "baseline_alpha_product": int(baseline_c5),
                "gain": int(p_c5_34 - baseline_c5),
                "active_pairs": active_pairs,
            },
            "size_identity": (
                f"{d3_hom['O_size']}*{d4_hom['O_size']} + "
                f"{d3_hom['O_size']}*{d4_hom['alpha_C5']} + "
                f"{d3_hom['alpha_C5']}*{d4_hom['O_size']} + "
                f"{p_c5_34} = {expected_size}"
            ),
        },
        "persisted_witness": {
            "file": "witness_d7_3565.json",
            "bytes": len(witness_bytes),
            "sha256": witness_sha256,
            "d": 7,
            "size": 3565,
            "baseline_33x108": 3564,
            "delta_vs_33x108": 1,
        },
        "reloaded_from_disk_verifications": {
            "verifier_1_cube_disjoint": ver_cube,
            "verifier_2_pairwise_lee": ver_pair,
            "verifier_3_pure_python_and_coverage": ver_py,
        },
        "greedy_extension_check": greedy_info,
        "record_comparison": {
            "plain_33x108": 3564,
            "intersection_with_plain_33x108": len(codes_3565 & codes_plain),
            "staged_d7_3670": {
                "path": str(PATH_D7_3670.relative_to(REPO_ROOT)),
                "size": 3670,
                "delta": 3565 - 3670,
                "rate_3670": float(3670 ** (1.0 / 7.0)),
                "intersection": len(codes_3565 & codes_3670),
            },
            "staged_d7_3686": {
                "path": str(PATH_D7_3686.relative_to(REPO_ROOT)),
                "size": 3686,
                "delta": 3565 - 3686,
                "rate_3686": float(3686 ** (1.0 / 7.0)),
                "intersection": len(codes_3565 & codes_3686),
            },
            "vartheta_C7": VARTHETA_C7,
            "floor_vartheta_C7_pow7": int(math.floor(VARTHETA_C7 ** 7)),
            "vartheta_C7_pow7": float(VARTHETA_C7 ** 7),
            "is_record": False,
        },
        "structural_stats_d7_3565": stats_3565,
        "runtime_seconds": round(time.monotonic() - t_start, 3),
    }

    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "verdict": out["verdict"],
        "size": out["persisted_witness"]["size"],
        "sha256": witness_sha256,
        "matches_p4_w11_claim_exact": out["p4_w11_audit"]["reproduced_matches_claim_exact"],
        "conflicts_all_3_verifiers": [
            ver_cube["conflicts"],
            ver_pair["conflicts"],
            ver_py["conflicts"],
        ],
        "uncovered_in_Z7_7": ver_py["uncovered_in_Z7_7"],
        "is_maximal": ver_py["is_maximal"],
        "greedy_added": greedy_info["added"],
        "intersection_plain_33x108": out["record_comparison"]["intersection_with_plain_33x108"],
        "delta_vs_3686": out["record_comparison"]["staged_d7_3686"]["delta"],
        "runtime_seconds": out["runtime_seconds"],
    }, indent=2))


if __name__ == "__main__":
    main()
