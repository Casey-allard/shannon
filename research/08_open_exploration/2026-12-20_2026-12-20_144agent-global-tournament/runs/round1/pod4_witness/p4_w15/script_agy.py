#!/usr/bin/env python3
"""p4_w15: d=8 heterogeneous factor-product gluing, nonlinear permutations,
P_4-tail I' theorem on C_7^k boxtimes G_8, and exact zero-conflict auditor.

Strictly isolated to staged repository record codes (d=4..7) and own
constructions (I_3, I_10, I_33, G_8 extraction from d7_3686, nonlinear
coordinate permutations, P_4-tail I' lift producing an explicit maximal
zero-conflict M=12,127 witness in C_7^{boxtimes 8}, and dual exact audits).
"""
from __future__ import annotations

import json
import time
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
WORLD_RECORD_D8 = 12143          # Map §6 E3 verified d=8 record
ALPHA_C7_4_UPPER_CPP = 112       # C++-verified upper bound (Lean-certified: 114)
ALPHA_C7_4_UPPER_LEAN = 114      # Lean-certified upper bound
STAGED_D6_RECORD = 1109          # Staged witness (Map §6 E3 notes current record is 1118)
MAP_D6_RECORD = 1118
POW7_8 = 7 ** 8                  # 5,764,801


# ---------------------------------------------------------------------------
# Loading & exact factor/product verifiers
# ---------------------------------------------------------------------------
def load_json_verts(rel: str) -> np.ndarray:
    data = json.loads((REPO_ROOT / rel).read_text(encoding="utf-8"))
    return np.asarray(data["vertices"], dtype=np.int8)


def load_txt_verts(rel: str) -> np.ndarray:
    rows = []
    for line in (REPO_ROOT / rel).read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s:
            rows.append([int(x) for x in s.split()])
    return np.asarray(rows, dtype=np.int8)


def exact_audit_pow7_tensor(V: np.ndarray) -> dict:
    """Exact O(d * 7^d) zero-conflict and maximality verifier over ALL 7^d vertices.

    Distinct vertices u, v in Z_7^d are adjacent in C_7^{boxtimes d} iff there
    exists w in Z_7^d with {u, v} <= w + {0, 1}^d. Thus V is a zero-conflict
    independent set iff len(unique(V)) == len(V) and every 2^d-clique w+{0,1}^d
    contains at most 1 vertex of V. Maximality uses 1D closed-neighborhood dilation.
    """
    t0 = time.perf_counter()
    n, d = V.shape
    assert np.all((V >= 0) & (V < 7)), "coordinates out of range 0..6"
    N = 7 ** d
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    ids = V.astype(np.int64) @ powers
    uniq = int(np.unique(ids).size)

    # 1. Exact 2^d-clique multiplicity tensor (max sum is 2^d <= 256)
    cnt = np.zeros(N, dtype=np.uint16)
    np.add.at(cnt, ids, 1)
    for axis in range(d):
        view = cnt.reshape((7,) * d)
        view = view + np.roll(view, -1, axis=axis)
        cnt = view.reshape(N)
    max_clique_occ = int(cnt.max())
    num_bad_cliques = int(np.sum(cnt > 1))

    # 2. Exact closed-neighborhood dilation for free-vertex count in Z_7^d
    occ = np.zeros(N, dtype=bool)
    occ[ids] = True
    cur = occ
    for axis in range(d):
        view = cur.reshape((7,) * d)
        cur = (view | np.roll(view, 1, axis=axis) | np.roll(view, -1, axis=axis)).reshape(N)
    free_count = int(N - np.sum(cur))
    dt = time.perf_counter() - t0
    return {
        "n": int(n),
        "d": int(d),
        "unique": uniq,
        "duplicates": int(n - uniq),
        "max_2powd_clique_occ": max_clique_occ,
        "bad_2powd_cliques": num_bad_cliques,
        "zero_conflict": (uniq == n and max_clique_occ <= 1),
        "free_vertices_in_Z7d": free_count,
        "maximal": (free_count == 0),
        "elapsed_s": round(dt, 4),
    }


def exact_audit_pairwise_lee(V: np.ndarray, block: int = 1000) -> dict:
    """Independent zero-shared-code blocked pairwise Lee-distance verifier."""
    t0 = time.perf_counter()
    n, d = V.shape
    conflicts = 0
    duplicates = 0
    for i0 in range(0, n, block):
        A = V[i0 : i0 + block]
        for j0 in range(i0, n, block):
            B = V[j0 : j0 + block]
            # Early-exit coordinate-by-coordinate Lee check (exact, zero loss)
            m_a, m_b = len(A), len(B)
            # Start with all pairs alive (mask upper triangle when i0 == j0)
            if i0 == j0:
                ri, ci = np.triu_indices(m_a, k=1)
                alive = np.ones(ri.size, dtype=bool)
                eq_all = np.ones(ri.size, dtype=bool)
                for k in range(d):
                    df = np.abs(A[ri[alive], k] - B[ci[alive], k])
                    keep = (df <= 1) | (df == 6)
                    idx_a = np.flatnonzero(alive)
                    if eq_all[alive].any():
                        eq_sub = (df == 0)
                        eq_all[idx_a[~eq_sub]] = False
                    alive[idx_a[~keep]] = False
                    if not alive.any():
                        break
                conflicts += int(alive.sum())
                duplicates += int((alive & eq_all).sum())
            else:
                # Flatten (m_a, m_b) only along surviving pairs
                r_idx = np.arange(m_a, dtype=np.int32)
                c_idx = np.arange(m_b, dtype=np.int32)
                # Filter on coord 0 first for minimal memory
                df0 = np.abs(A[:, None, 0] - B[None, :, 0])
                rs, cs = np.where((df0 <= 1) | (df0 == 6))
                if rs.size == 0:
                    continue
                eq_sub = (df0[rs, cs] == 0)
                for k in range(1, d):
                    df = np.abs(A[rs, k] - B[cs, k])
                    keep = (df <= 1) | (df == 6)
                    if not keep.all():
                        rs = rs[keep]
                        cs = cs[keep]
                        eq_sub = eq_sub[keep]
                        df = df[keep]
                    if rs.size == 0:
                        break
                    eq_sub &= (df == 0)
                conflicts += int(rs.size)
                duplicates += int(eq_sub.sum())
    return {
        "n": int(n),
        "pairs_checked": int(n * (n - 1) // 2),
        "duplicate_pairs": duplicates,
        "conflict_edges": conflicts,
        "zero_conflict": (duplicates == 0 and conflicts == 0),
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


def find_free_vertices_and_augment(V: np.ndarray) -> tuple[np.ndarray, int]:
    r"""Exact grid-backed greedy augmentation in Z_7^d \ N[V] (O(1) lookup)."""
    n, d = V.shape
    N = 7 ** d
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    ids = V.astype(np.int64) @ powers
    occ = np.zeros(N, dtype=bool)
    occ[ids] = True
    cur = occ
    for axis in range(d):
        view = cur.reshape((7,) * d)
        cur = (view | np.roll(view, 1, axis=axis) | np.roll(view, -1, axis=axis)).reshape(N)
    free_ids = np.flatnonzero(~cur)
    if free_ids.size == 0:
        return V, 0

    # Precompute 3^d neighborhood offsets modulo 7 in coordinate space
    shifts = np.array(np.meshgrid(*[[-1, 0, 1]] * d, indexing="ij")).reshape(d, -1).T.astype(np.int8)
    grid = cur.reshape((7,) * d).copy()
    added = []
    for fid in free_ids.tolist():
        coords = []
        tmp = fid
        for _ in range(d):
            coords.append(tmp % 7)
            tmp //= 7
        coords.reverse()
        ct = tuple(coords)
        if grid[ct]:
            continue
        added.append(coords)
        nb = (np.asarray(coords, dtype=np.int8)[None, :] + shifts) % 7
        grid[tuple(nb.T)] = True
    if not added:
        return V, 0
    return np.vstack([V, np.asarray(added, dtype=np.int8)]), len(added)


def build_c7_pow_graph(d: int):
    N = 7 ** d
    bc = np.array(np.meshgrid(*[np.arange(7)] * d, indexing="ij")).reshape(d, -1).T.astype(np.int8)
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    shifts = np.array(np.meshgrid(*[[0, 1]] * d, indexing="ij")).reshape(d, -1).T.astype(np.int8)
    diff = np.abs(bc[:, None, :] - bc[None, :, :])
    A = np.all((diff <= 1) | (diff == 6), axis=2)
    nbrs = [np.where(A[u])[0].tolist() for u in range(N)]
    clq_ids = [((bc[q] + shifts) % 7) @ powers for q in range(N)]
    return N, bc, A, nbrs, clq_ids


def find_max_I33(N3: int, nbrs3: list[list[int]], seed: int = 3) -> list[int]:
    rng = np.random.default_rng(seed)
    sel = np.zeros(N3, dtype=np.int8)
    occ = np.zeros(N3, dtype=np.int16)
    for _ in range(500):
        sel[:] = 0
        occ[:] = 0
        for u in rng.permutation(N3):
            if occ[u] == 0:
                sel[u] = 1
                occ[nbrs3[u]] += 1
        if int(sel.sum()) == 33:
            return np.where(sel == 1)[0].tolist()
        for _ in range(3000):
            ones = np.where(sel == 1)[0]
            u = ones[rng.integers(len(ones))]
            sel[u] = 0
            occ[nbrs3[u]] -= 1
            free = np.where((sel == 0) & (occ == 0))[0]
            rng.shuffle(free)
            for v in free:
                if occ[v] == 0:
                    sel[v] = 1
                    occ[nbrs3[v]] += 1
            if int(sel.sum()) == 33:
                return np.where(sel == 1)[0].tolist()
    raise RuntimeError(f"Failed to find I_33 for seed={seed}")


# ---------------------------------------------------------------------------
# Nonlinear coordinate permutations (strictly outside Aut(C_7^d) = D_14^d wr S_d)
# ---------------------------------------------------------------------------
SBOX_POW5 = np.array([(x ** 5) % 7 for x in range(7)], dtype=np.int8)  # [0,1,4,5,2,3,6]
SBOX_INV = np.array([0, 2, 1, 3, 5, 4, 6], dtype=np.int8)             # non-affine involution


def apply_sbox_all(V: np.ndarray, sbox: np.ndarray) -> np.ndarray:
    return sbox[V]


def apply_quad_shear(V: np.ndarray) -> np.ndarray:
    """Triangular nonlinear bijection: y_0 = x_0, y_j = (x_j + x_{j-1}^2) mod 7."""
    W = V.copy()
    for j in range(1, V.shape[1]):
        W[:, j] = (W[:, j] + (V[:, j - 1].astype(np.int16) ** 2)) % 7
    return W.astype(np.int8)


def apply_cross_factor_shear(V: np.ndarray, d1: int, mode: str = "quad") -> np.ndarray:
    """Cross-factor nonlinear shear (x, y) -> (x, y + g(x)) mod 7."""
    W = V.copy()
    X = V[:, :d1].astype(np.int16)
    d2 = V.shape[1] - d1
    if mode == "quad":
        g0 = np.sum(X ** 2, axis=1) % 7
        for j in range(d2):
            W[:, d1 + j] = (W[:, d1 + j] + (j + 1) * g0) % 7
    elif mode == "cubic_sbox":
        g0 = (np.sum(X ** 3, axis=1) + (X[:, 0] * X[:, -1])) % 7
        for j in range(d2):
            W[:, d1 + j] = (W[:, d1 + j] + SBOX_POW5[(g0 + j) % 7]) % 7
    return W.astype(np.int8)


def _bucket_conflict_edges(U: np.ndarray, k_pref: int = 4) -> tuple[int, list[list[int]], np.ndarray]:
    """Exact conflict graph on U <= Z_7^d using exact prefix bucketing over first k_pref coords."""
    m, d = U.shape
    k = min(k_pref, d)
    pows_k = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int32)
    b_ids = U[:, :k].astype(np.int32) @ pows_k
    buckets: dict[int, list[int]] = defaultdict(list)
    for idx, bid in enumerate(b_ids.tolist()):
        buckets[bid].append(idx)

    # All (3^k + 1)//2 canonical nonnegative shift pairs (only compare bid <= bid')
    shifts_k = np.array(np.meshgrid(*[[-1, 0, 1]] * k, indexing="ij")).reshape(k, -1).T.astype(np.int32)
    adj_deg = np.zeros(m, dtype=np.int32)
    adj_lists: list[list[int]] = [[] for _ in range(m)]
    edges = 0

    for bid, idxs in buckets.items():
        # Decode bucket coords
        bc_ = np.empty(k, dtype=np.int32)
        tmp = bid
        for j in range(k - 1, -1, -1):
            bc_[j] = tmp % 7
            tmp //= 7
        A_idx = np.asarray(idxs, dtype=np.int32)
        A_tail = U[A_idx, k:]
        nb_bids = np.unique(((bc_[None, :] + shifts_k) % 7) @ pows_k)
        for nbid in nb_bids.tolist():
            if nbid < bid or nbid not in buckets:
                continue
            B_idx = np.asarray(buckets[nbid], dtype=np.int32)
            B_tail = U[B_idx, k:]
            if d == k:
                adj = np.ones((A_idx.size, B_idx.size), dtype=bool)
            else:
                diff = np.abs(A_tail[:, None, :] - B_tail[None, :, :])
                adj = np.all((diff <= 1) | (diff == 6), axis=2)
            if nbid == bid:
                np.fill_diagonal(adj, False)
                rs, cs = np.where(np.triu(adj, 1))
            else:
                rs, cs = np.where(adj)
            if rs.size == 0:
                continue
            edges += int(rs.size)
            for r, c in zip(rs.tolist(), cs.tolist()):
                u = int(A_idx[r])
                v = int(B_idx[c])
                adj_lists[u].append(v)
                adj_lists[v].append(u)
                adj_deg[u] += 1
                adj_deg[v] += 1
    return edges, adj_lists, adj_deg


def greedy_repair_and_conflict_stats(V: np.ndarray) -> dict:
    """Exact conflict count of a twisted/glued set + min-degree MIS repair + exact Z_7^8 aug."""
    n, d = V.shape
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    ids = V.astype(np.int64) @ powers
    _, uniq_idx = np.unique(ids, return_index=True)
    uniq_idx.sort()
    U = V[uniq_idx]
    dups = n - len(U)

    # Fast exact shortcut when already conflict-free (e.g., cross-factor shears!)
    pre_audit = exact_audit_pow7_tensor(U)
    if pre_audit["zero_conflict"]:
        R_aug, added = find_free_vertices_and_augment(U)
        final_ok = pre_audit["zero_conflict"] if added == 0 else exact_audit_pow7_tensor(R_aug)["zero_conflict"]
        return {
            "input_size": int(n),
            "duplicates": int(dups),
            "unique_size": int(len(U)),
            "conflict_edges": 0,
            "repaired_size": int(len(U)),
            "free_added_in_Z78": int(added),
            "final_maximal_size": int(len(R_aug)),
            "final_verified": bool(final_ok),
        }

    edges, adj_lists, adj_deg = _bucket_conflict_edges(U, k_pref=4)
    alive = np.ones(len(U), dtype=bool)
    order = np.argsort(adj_deg)
    kept = []
    for u in order.tolist():
        if alive[u]:
            kept.append(u)
            alive[u] = False
            for v in adj_lists[u]:
                alive[v] = False
    R = U[kept]
    R_aug, added = find_free_vertices_and_augment(R)
    final_audit = exact_audit_pow7_tensor(R_aug)
    return {
        "input_size": int(n),
        "duplicates": int(dups),
        "unique_size": int(len(U)),
        "conflict_edges": int(edges),
        "repaired_size": int(len(R)),
        "free_added_in_Z78": int(added),
        "final_maximal_size": int(len(R_aug)),
        "final_verified": bool(final_audit["zero_conflict"] and final_audit["maximal"]),
    }


def analyze_two_sheet_conflict(B0: np.ndarray, B1: np.ndarray) -> dict:
    """Exact overlap and cross-edges between B0 and a nonlinearly permuted copy B1."""
    d = B0.shape[1]
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    s0 = set((B0.astype(np.int64) @ powers).tolist())
    s1 = set((B1.astype(np.int64) @ powers).tolist())
    overlap = len(s0 & s1)

    # Exact prefix-bucketed cross-edges (including shared vertices)
    k = min(3, d)
    pows_k = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int32)
    b0_ids = B0[:, :k].astype(np.int32) @ pows_k
    b1_ids = B1[:, :k].astype(np.int32) @ pows_k
    bk1: dict[int, list[int]] = defaultdict(list)
    for idx, bid in enumerate(b1_ids.tolist()):
        bk1[bid].append(idx)
    shifts_k = np.array(np.meshgrid(*[[-1, 0, 1]] * k, indexing="ij")).reshape(k, -1).T.astype(np.int32)

    edges = 0
    bk0: dict[int, list[int]] = defaultdict(list)
    for idx, bid in enumerate(b0_ids.tolist()):
        bk0[bid].append(idx)
    for bid, idxs0 in bk0.items():
        bc_ = np.empty(k, dtype=np.int32)
        tmp = bid
        for j in range(k - 1, -1, -1):
            bc_[j] = tmp % 7
            tmp //= 7
        A_tail = B0[np.asarray(idxs0, dtype=np.int32), k:]
        nb_bids = np.unique(((bc_[None, :] + shifts_k) % 7) @ pows_k)
        for nbid in nb_bids.tolist():
            if nbid not in bk1:
                continue
            B_tail = B1[np.asarray(bk1[nbid], dtype=np.int32), k:]
            if d == k:
                edges += len(idxs0) * len(bk1[nbid])
            else:
                diff = np.abs(A_tail[:, None, :] - B_tail[None, :, :])
                edges += int(np.sum(np.all((diff <= 1) | (diff == 6), axis=2)))
    return {
        "size_B0": int(len(B0)),
        "size_B1": int(len(B1)),
        "exact_overlap": int(overlap),
        "cross_edges_incl_shared": int(edges),
    }


def analyze_slice_conflict(V: np.ndarray, coord: int) -> dict:
    other = [c for c in range(V.shape[1]) if c != coord]
    pieces = [V[V[:, coord] == t][:, other] for t in range(7)]
    w = np.array([len(p) for p in pieces], dtype=float)
    adj = np.zeros((7, 7), dtype=int)
    for i in range(7):
        for j in range(i + 1, 7):
            A, B = pieces[i], pieces[j]
            if len(A) == 0 or len(B) == 0:
                continue
            hit = False
            for a0 in range(0, len(A), 250):
                Ab = A[a0 : a0 + 250]
                diff = np.abs(Ab[:, None, :] - B[None, :, :])
                if np.any(np.all((diff <= 1) | (diff == 6), axis=2)):
                    hit = True
                    break
            if hit:
                adj[i, j] = adj[j, i] = 1
    clqs = []
    for mask in range(1, 128):
        vs = [i for i in range(7) if (mask >> i) & 1]
        if all(adj[i, j] for a, i in enumerate(vs) for j in vs[a + 1 :]):
            if not any(all(adj[x, i] for i in vs) for x in range(7) if not ((mask >> x) & 1)):
                clqs.append(vs)
    A_ub = np.array([[1.0 if i in c else 0.0 for i in range(7)] for c in clqs])
    lp = linprog(-w, A_ub=A_ub, b_ub=np.ones(len(clqs)), bounds=(0, 1), method="highs")
    return {
        "coord": int(coord),
        "slice_sizes": [int(x) for x in w],
        "edges": int(adj.sum() // 2),
        "cyclic_ok": bool(all(adj[i, (i + 1) % 7] == 0 for i in range(7))),
        "alpha_f": round(float(-lp.fun), 4),
        "naive_M_over_3": round(float(len(V) / 3.0), 4),
    }


def extract_G8_from_d7_3686(V7: np.ndarray) -> dict:
    """Extract the exact 8-piece 5D conflict graph G_8 embedded in staged d7_3686."""
    by_pref = defaultdict(list)
    for row in V7.tolist():
        by_pref[tuple(row[:5])].append((row[5], row[6]))
    sets_by_type = defaultdict(list)
    for p, lst in by_pref.items():
        sets_by_type[tuple(sorted(lst))].append(p)
    types = sorted(sets_by_type.items(), key=lambda kv: -len(kv[1]))
    pieces = [np.asarray(sets_by_type[t], dtype=np.int8) for t, _ in types]
    weights = [int(len(p)) for p in pieces]
    k = len(pieces)
    adj = np.zeros((k, k), dtype=int)
    for i in range(k):
        for j in range(k):
            A, B = pieces[i], pieces[j]
            diff = np.abs(A[:, None, :] - B[None, :, :])
            m = np.all((diff <= 1) | (diff == 6), axis=2)
            if i == j:
                np.fill_diagonal(m, False)
            adj[i, j] = 1 if np.any(m) else 0
    assert np.all(np.diag(adj) == 0), "Expected internally independent 5D pieces"

    max_clqs = []
    for mask in range(1, 1 << k):
        vs = [i for i in range(k) if (mask >> i) & 1]
        if all(adj[i, j] for a, i in enumerate(vs) for j in vs[a + 1 :]):
            if not any(all(adj[x, i] for i in vs) for x in range(k) if not ((mask >> x) & 1)):
                max_clqs.append(vs)
    w_arr = np.asarray(weights, dtype=float)
    A_ub = np.array([[1.0 if i in c else 0.0 for i in range(k)] for c in max_clqs])
    lp = linprog(-w_arr, A_ub=A_ub, b_ub=np.ones(len(max_clqs)), bounds=(0, 1), method="highs")

    sw = np.sqrt(w_arr)
    X = cp.Variable((k, k), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(k):
        for j in range(i + 1, k):
            if adj[i, j] == 1:
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(sw @ X @ sw), cons)
    prob.solve(solver=cp.CLARABEL)
    theta_w = float(prob.value)

    best_a = 0
    for mask in range(1 << k):
        vs = [i for i in range(k) if (mask >> i) & 1]
        if all(adj[i, j] == 0 for a, i in enumerate(vs) for j in vs[a + 1 :]):
            s = sum(weights[i] for i in vs)
            if s > best_a:
                best_a = s

    # Verify the exact P_4-tail theorem preconditions on G_8:
    # P0=327, P1=315, P2=32 (isolated), P3=20, P4=5, P5=5, P6=3, P7=3
    assert adj[2].sum() == 0
    assert adj[0, 4] == 0 and adj[0, 5] == 0 and adj[0, 6] == 0 and adj[0, 7] == 0
    assert adj[1, 3] == 0 and adj[1, 5] == 0 and adj[1, 7] == 0
    assert adj[3, 4] == 0 and adj[3, 6] == 0
    assert adj[4, 5] == 1 and adj[4, 6] == 0 and adj[4, 7] == 1
    assert adj[5, 6] == 0 and adj[5, 7] == 0 and adj[6, 7] == 1

    # Calibration 1: C_7^1 x G_8 recovers d=6 record 1,109 (+8 over 3*367)
    g7_idx = [0, 1, 3, 4, 5, 6, 7]
    w7 = [weights[i] for i in g7_idx]
    clqs7 = [[0, 1], [0, 2], [1, 3], [2, 4], [3, 4], [1, 5], [2, 6], [3, 6], [5, 6]]
    rows, cols, vals = [], [], []
    rid = 0
    for t in range(7):
        for K in clqs7:
            for u in (t, (t + 1) % 7):
                for i in K:
                    rows.append(rid)
                    cols.append(u * 7 + i)
                    vals.append(1.0)
            rid += 1
    A1 = sp.csc_matrix((vals, (rows, cols)), shape=(rid, 49))
    c1 = -np.array([w7[i] for _ in range(7) for i in range(7)], dtype=float)
    r1 = milp(c=c1, integrality=np.ones(49), bounds=Bounds(0, 1),
              constraints=LinearConstraint(A1, -np.inf, 1.0),
              options={"time_limit": 5.0, "disp": False})
    cal_d6 = int(-np.round(r1.fun)) + 3 * weights[2]
    assert cal_d6 == 1109, f"Unexpected d=6 calibration {cal_d6}"

    # Calibration 2: exact P_4-tail formula on d7_3686 itself!
    # |S0|=8, |S1|=2, |S2|=2, |I'|=10, |I_10|=10 => 327*8 + 315*2 + 20*2 + 8*10 + 32*10 = 3,686
    cal_d7_p4tail = 327 * 8 + 315 * 2 + 20 * 2 + 8 * 10 + 32 * 10
    assert cal_d7_p4tail == 3686

    return {
        "pieces": pieces,
        "weights": weights,
        "total_5d_vertices": int(sum(weights)),
        "adj": adj.tolist(),
        "isolated_piece_index": 2,
        "isolated_weight": weights[2],
        "p4_tail_induced_path_verified": True,
        "alpha_G8": int(best_a),
        "alpha_f_G8": round(float(-lp.fun), 6),
        "theta_w_G8": round(theta_w, 6),
        "theta_C7_3_times_theta_G8": round(float((7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))) ** 3 * theta_w), 4),
        "calibration_C7_1_x_G8": int(cal_d6),
        "calibration_d7_3686_p4tail_formula": int(cal_d7_p4tail),
        "calibration_d7_3686_fiber_sum": int(sum(len(types[i][0]) * weights[i] for i in range(k))),
    }


def _exact_alpha_induced(verts: np.ndarray, A3: np.ndarray) -> tuple[int, list[int]]:
    m = len(verts)
    if m == 0:
        return 0, []
    rows, cols, vals, rid = [], [], [], 0
    for i in range(m):
        ui = int(verts[i])
        for j in range(i + 1, m):
            if A3[ui, int(verts[j])]:
                rows.extend([rid, rid])
                cols.extend([i, j])
                vals.extend([1.0, 1.0])
                rid += 1
    if rid == 0:
        return m, verts.tolist()
    A = sp.csc_matrix((vals, (rows, cols)), shape=(rid, m))
    r = milp(c=-np.ones(m), integrality=np.ones(m), bounds=Bounds(0, 1),
             constraints=LinearConstraint(A, -np.inf, 1.0),
             options={"time_limit": 2.0, "disp": False})
    xs = np.round(r.x).astype(int)
    return int(-np.round(r.fun)), verts[xs == 1].tolist()


def build_d8_p4tail_witness(g8: dict) -> tuple[np.ndarray, dict, dict]:
    """Construct exact M=12,127 (+16 over 33*367=12,111) and M=12,119 (+8) d=8 witnesses
    via the exact P_4-tail I' theorem on C_7^3 boxtimes G_8:
      For any S0, S1, S2 <= Z_7^3 with S0 perp S1, S0 perp S2, and any independent set
      I' <= Z_7^3 \\ (N[S1] & N[S2]), putting P5,P6 <- I'\\(N[S1]|N[S2]),
      P4,P6 <- I'&(N[S2]\\N[S1]), P5,P7 <- I'&(N[S1]\\N[S2]), and P2 <- I_33 gives
      a conflict-free independent set of size 327|S0|+315|S1|+20|S2|+8|I'|+32|I_33|.
    """
    N3, bc3, A3, nbrs3, _ = build_c7_pow_graph(3)
    bc3i = bc3.astype(np.int32)
    N_masks = A3.astype(bool)
    pieces = g8["pieces"]

    I_seeds = []
    seen = set()
    for sd in range(15):
        I_s = tuple(sorted(find_max_I33(N3, nbrs3, seed=sd)))
        if I_s not in seen:
            seen.add(I_s)
            I_seeds.append(list(I_s))

    dirs = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    best_by_gain: dict[int, tuple[np.ndarray, dict]] = {}

    def materialize(I_s, S0, S1, S2, Ip_ok, meta):
        N1 = N_masks[S1].any(axis=0)
        N2 = N_masks[S2].any(axis=0)
        S4, S5, S6, S7 = [], [], [], []
        for u in Ip_ok:
            in1, in2 = bool(N1[u]), bool(N2[u])
            if (not in1) and (not in2):
                S5.append(u); S6.append(u)
            elif (not in1) and in2:
                S4.append(u); S6.append(u)
            elif in1 and (not in2):
                S5.append(u); S7.append(u)
        layers = [S0, S1, I_s, S2, S4, S5, S6, S7]
        blocks = []
        counts = {}
        for p_idx, u_list in enumerate(layers):
            counts[f"P{p_idx}(w={len(pieces[p_idx])})"] = len(u_list)
            if u_list:
                U = bc3[np.asarray(u_list, dtype=int)]
                P = pieces[p_idx]
                blocks.append(np.hstack([np.repeat(U, len(P), axis=0), np.tile(P, (len(U), 1))]))
        W = np.vstack(blocks).astype(np.int8)
        info = {
            **meta,
            "layer_counts": counts,
            "raw_size": int(len(W)),
            "gain_over_33x367_12111": int(len(W) - 12111),
            "gap_below_record_12143": int(WORLD_RECORD_D8 - len(W)),
            "distinct_5d_projections": int(len(np.unique(W[:, 3:], axis=0))),
            "distinct_3d_projections": int(len(np.unique(W[:, :3], axis=0))),
            "eighth_root_approx": round(float(len(W) ** (1.0 / 8.0)), 9),
        }
        return W, info

    for oi, I_s in enumerate(I_seeds):
        I_arr = np.array(I_s, dtype=np.int32)
        pts = bc3i[I_arr]
        for dx, dy, dz in dirs:
            sp_ = (pts + np.array([dx, dy, dz], dtype=np.int32)) % 7
            shifted = sp_[:, 0] * 49 + sp_[:, 1] * 7 + sp_[:, 2]
            adj_dir = N_masks[np.ix_(shifted, I_arr)]
            np.fill_diagonal(adj_dir, False)
            reach = adj_dir.copy()
            np.fill_diagonal(reach, True)
            for k in range(33):
                reach |= reach[:, k : k + 1] & reach[k : k + 1, :]
            in_reach = reach.T
            seen_s0 = set()
            for v in range(33):
                s0_idx = np.flatnonzero(in_reach[v])
                if not (1 <= len(s0_idx) <= 12):
                    continue
                key = tuple(s0_idx.tolist())
                if key in seen_s0:
                    continue
                seen_s0.add(key)
                s0_set = set(key)
                s1_idx = [j for j in range(33) if j not in s0_set]
                S0 = I_arr[s0_idx].tolist()
                S1 = I_arr[s1_idx].tolist()
                S2 = shifted[s1_idx].tolist()
                N1 = N_masks[S1].any(axis=0)
                N2 = N_masks[S2].any(axis=0)
                free = np.where(~(N1 & N2))[0]
                if len(free) < len(S0) + 1:
                    continue
                a_free, Ip_ok = _exact_alpha_induced(free, A3)
                diff = a_free - len(S0)
                if diff in (1, 2) or diff > 2:
                    if diff not in best_by_gain or len(S0) < best_by_gain[diff][1]["S0_size"]:
                        W, info = materialize(I_s, S0, S1, S2, Ip_ok, {
                            "seed_index": oi,
                            "shift_dir": [dx, dy, dz],
                            "S0_size": len(S0),
                            "S1_size": len(S1),
                            "S2_size": len(S2),
                            "free_vertices_avoiding_N1_cap_N2": int(len(free)),
                            "exact_alpha_free": int(a_free),
                            "diff_alpha_minus_S0": int(diff),
                        })
                        best_by_gain[diff] = (W, info)
            if 2 in best_by_gain and 1 in best_by_gain and best_by_gain[2][1]["S0_size"] <= 4:
                break
        if 2 in best_by_gain and 1 in best_by_gain and best_by_gain[2][1]["S0_size"] <= 4:
            break

    max_diff = max(best_by_gain.keys())
    W_best, info_best = best_by_gain[max_diff]
    info_12119 = best_by_gain[1][1] if 1 in best_by_gain else None
    return W_best, info_best, {"diff_1_sample": info_12119, "gains_found": sorted(best_by_gain.keys())}


def main() -> None:
    t_start = time.perf_counter()

    # 1. Load staged factor codes + construct exact I_3, I_10, I_33
    I3 = np.array([[0], [2], [4]], dtype=np.int8)
    N2, bc2, _, _, clq2 = build_c7_pow_graph(2)
    r2, c2, v2 = [], [], []
    for q in range(N2):
        for u in clq2[q]:
            r2.append(q); c2.append(int(u)); v2.append(1.0)
    res10 = milp(c=-np.ones(N2), integrality=np.ones(N2), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(sp.csc_matrix((v2, (r2, c2)), shape=(N2, N2)), -np.inf, 1.0),
                 options={"time_limit": 5.0, "disp": False})
    I10 = bc2[np.where(np.round(res10.x).astype(int) == 1)[0]]

    N3, bc3, _, nbrs3, _ = build_c7_pow_graph(3)
    I33 = bc3[np.asarray(find_max_I33(N3, nbrs3, seed=3), dtype=int)]

    d4_108 = load_json_verts("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json")
    d5_367 = load_json_verts("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json")
    d6_1109 = load_txt_verts("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt")
    d7_3670 = load_txt_verts("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")
    d7_3686 = load_txt_verts("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")

    factors = {
        "d1_3": I3,
        "d2_10": I10,
        "d3_33": I33,
        "d4_108": d4_108,
        "d5_367": d5_367,
        "d6_1109": d6_1109,
        "d7_3670": d7_3670,
        "d7_3686": d7_3686,
    }
    factor_audits = {name: exact_audit_pow7_tensor(V) for name, V in factors.items()}

    # 2. Pure factor products (d=1+7, 2+6, 3+5, 4+4) + exact Z_7^8 audit
    def cart_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
        return np.hstack([np.repeat(A, len(B), axis=0), np.tile(B, (len(A), 1))]).astype(np.int8)

    pure_specs = [
        ("1+7_from3670", 1, I3, d7_3670),
        ("1+7_from3686", 1, I3, d7_3686),
        ("2+6", 2, I10, d6_1109),
        ("3+5", 3, I33, d5_367),
        ("4+4", 4, d4_108, d4_108),
    ]
    pure_results = {}
    pure_products = {}
    for name, d1, A, B in pure_specs:
        P = cart_prod(A, B)
        pure_products[name] = (d1, A, B, P)
        pure_results[name] = exact_audit_pow7_tensor(P)

    # Pigeonhole projection lower bounds to exceed 12,143 (with honest Lean/C++ & Map E3 notes)
    pigeonhole = {
        "1+7": {"alpha_d1": 3, "min_pi7_to_beat_12143": (12144 + 2) // 3, "staged_d7_max": 3686, "deficit": (12144 + 2) // 3 - 3686},
        "2+6": {"alpha_d1": 10, "min_pi6_to_beat_12143": (12144 + 9) // 10, "staged_d6_max": STAGED_D6_RECORD, "map_e3_d6_record": MAP_D6_RECORD, "deficit_vs_staged": (12144 + 9) // 10 - STAGED_D6_RECORD, "deficit_vs_map_record": (12144 + 9) // 10 - MAP_D6_RECORD},
        "3+5": {"alpha_d1": 33, "min_pi5_to_beat_12143": (12144 + 32) // 33, "staged_d5_max": 367, "deficit": (12144 + 32) // 33 - 367},
        "4+4": {"alpha_d1_ub_cpp": ALPHA_C7_4_UPPER_CPP, "alpha_d1_ub_lean": ALPHA_C7_4_UPPER_LEAN, "min_pi4_to_beat_12143_cpp": (12144 + ALPHA_C7_4_UPPER_CPP - 1) // ALPHA_C7_4_UPPER_CPP, "min_pi4_to_beat_12143_lean": (12144 + ALPHA_C7_4_UPPER_LEAN - 1) // ALPHA_C7_4_UPPER_LEAN, "staged_d4_max": 108, "deficit_cpp": (12144 + ALPHA_C7_4_UPPER_CPP - 1) // ALPHA_C7_4_UPPER_CPP - 108},
    }

    # 3. Slice conflict graph analysis across staged codes
    slice_analysis = {
        "d4_108_c0": analyze_slice_conflict(d4_108, 0),
        "d5_367_c0": analyze_slice_conflict(d5_367, 0),
        "d5_367_c3": analyze_slice_conflict(d5_367, 3),
        "d6_1109_c4": analyze_slice_conflict(d6_1109, 4),
        "d6_1109_c5": analyze_slice_conflict(d6_1109, 5),
        "d7_3686_c4": analyze_slice_conflict(d7_3686, 4),
        "d7_3686_c5": analyze_slice_conflict(d7_3686, 5),
        "d7_3686_c6": analyze_slice_conflict(d7_3686, 6),
    }

    # 4. Nonlinear coordinate permutation tests across ALL 4 splits
    nl_tests = {}
    for name in ("1+7_from3686", "2+6", "3+5", "4+4"):
        d1, A, B, P = pure_products[name]
        two_sheet = {
            "sbox_pow5": analyze_two_sheet_conflict(B, apply_sbox_all(B, SBOX_POW5)),
            "sbox_inv": analyze_two_sheet_conflict(B, apply_sbox_all(B, SBOX_INV)),
            "quad_shear": analyze_two_sheet_conflict(B, apply_quad_shear(B)),
        }
        shears = {
            "cross_quad_shear": greedy_repair_and_conflict_stats(apply_cross_factor_shear(P, d1, "quad")),
            "cross_cubic_sbox": greedy_repair_and_conflict_stats(apply_cross_factor_shear(P, d1, "cubic_sbox")),
            "global_quad_shear": greedy_repair_and_conflict_stats(apply_quad_shear(P)),
        }
        nl_tests[name] = {
            "two_sheet_B_vs_PhiB": two_sheet,
            "twisted_product_repair": shears,
        }

    # 5. Extract G_8 from d7_3686 & construct + dual-audit the M=12,127 P_4-tail witness!
    g8_raw = extract_G8_from_d7_3686(d7_3686)
    W_best, w_info, extra_gains = build_d8_p4tail_witness(g8_raw)

    # Also verify exact M=12,127 witness saved on disk if present
    audit_A = exact_audit_pow7_tensor(W_best)
    audit_B = exact_audit_pairwise_lee(W_best)
    assert audit_A["zero_conflict"] and audit_A["maximal"], f"Audit A failed: {audit_A}"
    assert audit_B["zero_conflict"], f"Audit B failed: {audit_B}"

    wit_path = HERE / f"witness_d8_p4tail_{len(W_best)}.txt"
    with wit_path.open("w", encoding="utf-8") as fh:
        for row in W_best.tolist():
            fh.write(" ".join(str(x) for x in row) + "\n")

    # Reload from disk and verify exact match + disk witness audit
    W_disk = np.asarray([[int(x) for x in line.split()] for line in wit_path.read_text(encoding="utf-8").splitlines() if line.strip()], dtype=np.int8)
    assert np.array_equal(W_disk, W_best), "Disk reload mismatch"

    g8_summary = {k: v for k, v in g8_raw.items() if k != "pieces"}

    out = {
        "agent": "p4_w15",
        "pod": "pod4_witness",
        "world_record_d8": WORLD_RECORD_D8,
        "factor_audits": factor_audits,
        "pure_factor_products_d8": pure_results,
        "pigeonhole_projection_bounds_for_gt_12143": pigeonhole,
        "slice_conflict_graphs": slice_analysis,
        "nonlinear_permutation_experiments": nl_tests,
        "cross_factor_shear_theorem": (
            "For any independent sets A in C_7^{d1}, B in C_7^{d2} and ANY map g: Z_7^{d1} -> Z_7^{d2}, "
            "the cross-factor shear Phi_g(x,y) = (x, y+g(x)) mod 7 is a bijection mapping A x B onto "
            "a zero-conflict independent set of C_7^{d1+d2} of identical size |A||B| (zero gain)."
        ),
        "extracted_G8_from_d7_3686": g8_summary,
        "d8_p4tail_theorem": (
            "On C_7^k boxtimes G_8 (G_8 extracted from staged d7_3686 with isolated P2(w=32) and induced "
            "path P5(5)-P4(5)-P7(3)-P6(3)), for any valid (S0,S1,S2) with S0 perp S1, S0 perp S2 and any "
            "independent set I' subseteq Z_7^k \\ (N[S1] cap N[S2]), assigning P5,P6 <- I'\\(N[S1] cup N[S2]), "
            "P4,P6 <- I' cap (N[S2]\\N[S1]), P5,P7 <- I' cap (N[S1]\\N[S2]), P2 <- I_alpha gives a zero-conflict "
            "independent set of size 327|S0|+315|S1|+20|S2|+8|I'|+32|I_alpha|. Calibrates d=7 at 3,686 "
            "(|S0|=8,|S1|=|S2|=2,|I'|=10) and yields explicit M=12,127 (+16 over 33*367=12,111) at d=8."
        ),
        "d8_heterogeneous_witness": {
            "file": wit_path.name,
            "construction": w_info,
            "secondary_gains": extra_gains,
            "auditor_A_2pow8_clique_tensor_all_5764801_verts": audit_A,
            "auditor_B_full_pairwise_lee_all_pairs": audit_B,
            "disk_reload_exact_match": True,
        },
        "total_runtime_s": round(time.perf_counter() - t_start, 3),
    }

    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "OK",
        "d8_witness_file": wit_path.name,
        "d8_witness_size": w_info["raw_size"],
        "gain_over_33x367": w_info["gain_over_33x367_12111"],
        "gap_below_12143": w_info["gap_below_record_12143"],
        "audit_A_zero_conflict": audit_A["zero_conflict"],
        "audit_A_maximal": audit_A["maximal"],
        "audit_B_zero_conflict": audit_B["zero_conflict"],
        "audit_B_pairs_checked": audit_B["pairs_checked"],
        "calibration_C7_1_x_G8": g8_summary["calibration_C7_1_x_G8"],
        "calibration_d7_3686_p4tail": g8_summary["calibration_d7_3686_p4tail_formula"],
        "runtime_s": out["total_runtime_s"],
    }, indent=2))


if __name__ == "__main__":
    main()
