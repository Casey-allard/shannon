#!/usr/bin/env python3
"""p4_w15: d=8 heterogeneous factor-product gluing, nonlinear permutations,
and exact zero-conflict + maximality auditor on C_7^{boxtimes 8}.

Strictly isolated to staged repository record codes (d=4..7) and own
constructions (I_3, I_10, I_33, G_8 extraction from d7_3686, nonlinear
coordinate permutations, and exact C_7^8 verification).
"""
from __future__ import annotations

import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
WORLD_RECORD_D8 = 12143
ALPHA_C7_4_UPPER = 112  # certified upper bound alpha(C_7^4) <= 112 (audit_c1/c2)
POW7_8 = 7 ** 8  # 5,764,801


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

    Theorem: Distinct vertices u, v in Z_7^d are adjacent in C_7^{boxtimes d} iff
    there exists w in Z_7^d such that {u, v} <= w + {0, 1}^d. Thus V is a
    zero-conflict independent set iff len(unique(V)) == len(V) and every
    2^d-clique w + {0, 1}^d contains at most 1 vertex of V.
    Exact maximality is computed by 1D closed-neighborhood dilation along each axis.
    """
    t0 = time.perf_counter()
    n, d = V.shape
    assert np.all((V >= 0) & (V < 7)), "coordinates out of range 0..6"
    N = 7 ** d
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    ids = V.astype(np.int64) @ powers
    uniq = int(np.unique(ids).size)

    # 1. Exact 2^d-clique multiplicity tensor (max possible sum is 2^d <= 256)
    dtype = np.uint16
    cnt = np.zeros(N, dtype=dtype)
    np.add.at(cnt, ids, 1)
    for axis in range(d):
        view = cnt.reshape((7,) * d)
        # sum of (0, +1) along axis counts points inside w + {0,1}^d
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


def exact_audit_pairwise_lee(V: np.ndarray, block: int = 800) -> dict:
    """Independent blocked pairwise Lee-distance conflict verifier (zero shared code)."""
    t0 = time.perf_counter()
    n, d = V.shape
    conflicts = 0
    duplicates = 0
    for i0 in range(0, n, block):
        A = V[i0 : i0 + block]
        for j0 in range(i0, n, block):
            B = V[j0 : j0 + block]
            diff = np.abs(A[:, None, :] - B[None, :, :])
            eq = np.all(diff == 0, axis=2)
            adj = np.all((diff <= 1) | (diff == 6), axis=2)
            if i0 == j0:
                np.fill_diagonal(eq, False)
                np.fill_diagonal(adj, False)
                duplicates += int(np.sum(eq)) // 2
                conflicts += int(np.sum(adj)) // 2
            else:
                duplicates += int(np.sum(eq))
                conflicts += int(np.sum(adj))
    return {
        "n": int(n),
        "pairs_checked": int(n * (n - 1) // 2),
        "duplicate_pairs": duplicates,
        "conflict_edges": conflicts,
        "zero_conflict": (duplicates == 0 and conflicts == 0),
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


def find_free_vertices_and_augment(V: np.ndarray) -> tuple[np.ndarray, int]:
    r"""Find all free vertices in Z_7^d \ N[V] and greedily augment while conflict-free."""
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
    added = []
    for fid in free_ids:
        # Decode base-7
        coords = np.empty(d, dtype=np.int8)
        tmp = int(fid)
        for k in range(d - 1, -1, -1):
            coords[k] = tmp % 7
            tmp //= 7
        # Check against already added free vertices
        ok = True
        for prev in added:
            df = np.abs(coords - prev)
            if np.all((df <= 1) | (df == 6)):
                ok = False
                break
        if ok:
            added.append(coords)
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
SBOX_POW5 = np.array([(x ** 5) % 7 for x in range(7)], dtype=np.int8)       # [0,1,4,5,2,3,6]
SBOX_INV = np.array([0, 2, 1, 3, 5, 4, 6], dtype=np.int8)                  # non-affine involution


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


def greedy_repair_and_conflict_stats(V: np.ndarray) -> dict:
    """Exact conflict count of a twisted/glued set via blocked hash/Lee + greedy MIS repair."""
    n, d = V.shape
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    # Remove exact duplicates first
    ids = V.astype(np.int64) @ powers
    _, uniq_idx = np.unique(ids, return_index=True)
    uniq_idx.sort()
    U = V[uniq_idx]
    dups = n - len(U)
    # Compute conflict degrees and greedy independent subset via 1D-neighborhood hashing
    # For large M (~11k-12k), blocked pairwise check takes ~0.5s
    m = len(U)
    adj_deg = np.zeros(m, dtype=np.int32)
    edges = 0
    adj_lists: list[list[int]] = [[] for _ in range(m)]
    bs = 1000
    for i0 in range(0, m, bs):
        A = U[i0 : i0 + bs]
        for j0 in range(i0, m, bs):
            B = U[j0 : j0 + bs]
            diff = np.abs(A[:, None, :] - B[None, :, :])
            adj = np.all((diff <= 1) | (diff == 6), axis=2)
            if i0 == j0:
                np.fill_diagonal(adj, False)
                rs, cs = np.where(np.triu(adj, 1))
            else:
                rs, cs = np.where(adj)
            edges += int(rs.size)
            for r, c in zip(rs.tolist(), cs.tolist()):
                u = i0 + r
                v = j0 + c
                adj_lists[u].append(v)
                adj_lists[v].append(u)
                adj_deg[u] += 1
                adj_deg[v] += 1
    # Min-degree greedy independent set repair
    alive = np.ones(m, dtype=bool)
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
    return {
        "input_size": int(n),
        "duplicates": int(dups),
        "unique_size": int(m),
        "conflict_edges": int(edges),
        "repaired_size": int(len(R)),
        "free_added_in_Z78": int(added),
        "final_maximal_size": int(len(R_aug)),
        "final_verified": exact_audit_pow7_tensor(R_aug)["zero_conflict"],
    }


def analyze_two_sheet_conflict(B0: np.ndarray, B1: np.ndarray) -> dict:
    """Measure overlap and cross-edges between B0 and a nonlinearly permuted copy B1."""
    d = B0.shape[1]
    powers = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    s0 = set((B0.astype(np.int64) @ powers).tolist())
    s1 = set((B1.astype(np.int64) @ powers).tolist())
    overlap = len(s0 & s1)
    # Cross-edges (including shared vertices)
    edges = 0
    bs = 500
    for i0 in range(0, len(B0), bs):
        A = B0[i0 : i0 + bs]
        for j0 in range(0, len(B1), bs):
            B = B1[j0 : j0 + bs]
            diff = np.abs(A[:, None, :] - B[None, :, :])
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
    # Verify exact maximal cliques, alpha, alpha_f, and weighted Lovasz theta_w of G_8
    max_clqs = []
    for mask in range(1, 1 << k):
        vs = [i for i in range(k) if (mask >> i) & 1]
        if all(adj[i, j] for a, i in enumerate(vs) for j in vs[a + 1 :]):
            if not any(all(adj[x, i] for i in vs) for x in range(k) if not ((mask >> x) & 1)):
                max_clqs.append(vs)
    w_arr = np.asarray(weights, dtype=float)
    A_ub = np.array([[1.0 if i in c else 0.0 for i in range(k)] for c in max_clqs])
    lp = linprog(-w_arr, A_ub=A_ub, b_ub=np.ones(len(max_clqs)), bounds=(0, 1), method="highs")

    # Exact weighted Lovasz theta_w(G_8) via CLARABEL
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

    # Exact alpha(G_8)
    best_a = 0
    for mask in range(1 << k):
        vs = [i for i in range(k) if (mask >> i) & 1]
        if all(adj[i, j] == 0 for a, i in enumerate(vs) for j in vs[a + 1 :]):
            s = sum(weights[i] for i in vs)
            if s > best_a:
                best_a = s

    # Exact calibration: C_7^1 x G_7 (+3*32 = 96) must recover d=6 record 1,109!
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
    assert cal_d6 == 1109, f"Unexpected calibration {cal_d6}"

    return {
        "pieces": pieces,
        "weights": weights,
        "total_5d_vertices": int(sum(weights)),
        "adj": adj.tolist(),
        "isolated_piece_index": 2,
        "isolated_weight": weights[2],
        "p4_p5_non_edge_verified": bool(adj[4, 5] == 0),
        "alpha_G8": int(best_a),
        "alpha_f_G8": round(float(-lp.fun), 6),
        "theta_w_G8": round(theta_w, 6),
        "theta_C7_3_times_theta_G8": round(float((7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))) ** 3 * theta_w), 4),
        "calibration_C7_1_x_G8": int(cal_d6),
        "calibration_d7_3686_check": int(sum(len(types[i][0]) * weights[i] for i in range(k))),
    }


def mis_on_induced(verts: np.ndarray, A3: np.ndarray) -> list[int]:
    m = len(verts)
    if m == 0:
        return []
    rows, cols, vals = [], [], []
    rid = 0
    for i in range(m):
        ui = int(verts[i])
        for j in range(i + 1, m):
            if A3[ui, int(verts[j])]:
                rows.extend([rid, rid])
                cols.extend([i, j])
                vals.extend([1.0, 1.0])
                rid += 1
    if rid == 0:
        return verts.tolist()
    A = sp.csc_matrix((vals, (rows, cols)), shape=(rid, m))
    res = milp(c=-np.ones(m), integrality=np.ones(m), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": 10.0, "disp": False})
    x = np.round(res.x).astype(int)
    return verts[x == 1].tolist()


def build_d8_from_G8_s3_c0_d2_3(g8: dict) -> tuple[np.ndarray, dict]:
    """Construct the explicit 12,114-vertex C_7^3 x G_8 witness in Z_7^8
    (beating pure 33 * 367 = 12,111 by +3 via the P4-P5 non-edge of G_8)
    and check whether ANY additional S3/S4/S5/S6 or Z_7^8 free vertices exist.
    """
    N3, bc3, A3, nbrs3, _ = build_c7_pow_graph(3)
    I33 = find_max_I33(N3, nbrs3, seed=3)
    S1 = [u for u in I33 if bc3[u, 0] in (3, 4)]
    S1_set = set(S1)
    S0 = [u for u in I33 if u not in S1_set]

    N_S0 = np.zeros(N3, dtype=bool)
    for u in S0:
        N_S0[nbrs3[u]] = True
    N_S1 = np.zeros(N3, dtype=bool)
    for u in S1:
        N_S1[nbrs3[u]] = True

    S2 = mis_on_induced(np.where(~N_S0)[0], A3)
    N_S2 = np.zeros(N3, dtype=bool)
    for u in S2:
        N_S2[nbrs3[u]] = True

    # Mode B exploits the P4-P5 non-edge in G_7 (pieces 4 and 5 of G_7 = indices 5 and 6 of G_8!)
    S4 = mis_on_induced(np.where(~N_S2)[0], A3)  # G_7 idx 4 = G_8 idx 5 (w=5)
    S5 = mis_on_induced(np.where(~N_S1)[0], A3)  # G_7 idx 5 = G_8 idx 6 (w=3)
    N_S5 = np.zeros(N3, dtype=bool)
    for u in S5:
        N_S5[nbrs3[u]] = True
    S6 = mis_on_induced(np.where((~N_S2) & (~N_S5))[0], A3)  # G_7 idx 6 = G_8 idx 7 (w=3)

    # Check if ANY S3 (G_7 idx 3 = G_8 idx 4, w=5) can be added without conflicting with S1, S4, S6!
    N_S4 = np.zeros(N3, dtype=bool)
    for u in S4:
        N_S4[nbrs3[u]] = True
    N_S6 = np.zeros(N3, dtype=bool)
    for u in S6:
        N_S6[nbrs3[u]] = True
    S3 = mis_on_induced(np.where((~N_S1) & (~N_S4) & (~N_S6))[0], A3)

    # Map G_7 indices [0,1,2,3,4,5,6] -> G_8 piece indices [0,1,3,4,5,6,7], plus isolated P2 = I33
    pieces = g8["pieces"]
    assignments = [
        (0, S0),    # 327
        (1, S1),    # 315
        (2, I33),   # 32 (isolated in G_8)
        (3, S2),    # 20
        (4, S3),    # 5
        (5, S4),    # 5
        (6, S5),    # 3
        (7, S6),    # 3
    ]
    blocks = []
    counts = {}
    for p_idx, u_list in assignments:
        counts[f"P{p_idx}(w={len(pieces[p_idx])})"] = len(u_list)
        if not u_list:
            continue
        U = bc3[np.asarray(u_list, dtype=int)]  # (|U|, 3)
        P = pieces[p_idx]                        # (|P|, 5)
        u_rep = np.repeat(U, len(P), axis=0)
        p_rep = np.tile(P, (len(U), 1))
        blocks.append(np.hstack([u_rep, p_rep]))
    W = np.vstack(blocks).astype(np.int8)

    # Verify exact free augmentation in ALL of Z_7^8!
    W_aug, added_z78 = find_free_vertices_and_augment(W)
    info = {
        "seed_I33": 3,
        "S1_rule": "u_0 in {3, 4} (mod 7)",
        "layer_counts": counts,
        "raw_size": int(len(W)),
        "free_vertices_added_in_Z78": int(added_z78),
        "final_size": int(len(W_aug)),
        "gain_over_33x367_12111": int(len(W_aug) - 12111),
        "gap_below_record_12143": int(WORLD_RECORD_D8 - len(W_aug)),
        "distinct_5d_projections": int(len(np.unique(W_aug[:, 3:], axis=0))),
        "distinct_3d_projections": int(len(np.unique(W_aug[:, :3], axis=0))),
        "eighth_root_approx": round(float(len(W_aug) ** (1.0 / 8.0)), 9),
    }
    return W_aug, info


def main() -> None:
    t_start = time.perf_counter()

    # 1. Load staged factor codes + construct exact I_3, I_10, I_33
    I3 = np.array([[0], [2], [4]], dtype=np.int8)
    # Robustly compute a verified I_10 via exact HiGHS MILP
    N2, bc2, A2, nbrs2, clq2 = build_c7_pow_graph(2)
    r2, c2, v2 = [], [], []
    for q in range(N2):
        for u in clq2[q]:
            r2.append(q); c2.append(int(u)); v2.append(1.0)
    res10 = milp(c=-np.ones(N2), integrality=np.ones(N2), bounds=Bounds(0, 1),
                 constraints=LinearConstraint(sp.csc_matrix((v2, (r2, c2)), shape=(N2, N2)), -np.inf, 1.0),
                 options={"time_limit": 5.0, "disp": False})
    I10 = bc2[np.where(np.round(res10.x).astype(int) == 1)[0]]

    N3, bc3, A3, nbrs3, _ = build_c7_pow_graph(3)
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
        audit = exact_audit_pow7_tensor(P)
        pure_results[name] = audit

    # Pigeonhole projection lower bounds to exceed 12,143
    pigeonhole = {
        "1+7": {"alpha_d1": 3, "min_pi7_to_beat_12143": (12144 + 2) // 3, "staged_d7_max": 3686, "deficit": (12144 + 2) // 3 - 3686},
        "2+6": {"alpha_d1": 10, "min_pi6_to_beat_12143": (12144 + 9) // 10, "staged_d6_max": 1109, "deficit": (12144 + 9) // 10 - 1109},
        "3+5": {"alpha_d1": 33, "min_pi5_to_beat_12143": (12144 + 32) // 33, "staged_d5_max": 367, "deficit": (12144 + 32) // 33 - 367},
        "4+4": {"alpha_d1_ub": ALPHA_C7_4_UPPER, "min_pi4_to_beat_12143": (12144 + ALPHA_C7_4_UPPER - 1) // ALPHA_C7_4_UPPER, "staged_d4_max": 108, "deficit": (12144 + ALPHA_C7_4_UPPER - 1) // ALPHA_C7_4_UPPER - 108},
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
        # Two-sheet conflict between B and nonlinearly permuted B'
        two_sheet = {
            "sbox_pow5": analyze_two_sheet_conflict(B, apply_sbox_all(B, SBOX_POW5)),
            "sbox_inv": analyze_two_sheet_conflict(B, apply_sbox_all(B, SBOX_INV)),
            "quad_shear": analyze_two_sheet_conflict(B, apply_quad_shear(B)),
        }
        # Direct cross-factor nonlinear shear on the product P = A x B + exact repair & augmentation
        shears = {
            "cross_quad_shear": greedy_repair_and_conflict_stats(apply_cross_factor_shear(P, d1, "quad")),
            "cross_cubic_sbox": greedy_repair_and_conflict_stats(apply_cross_factor_shear(P, d1, "cubic_sbox")),
            "global_quad_shear": greedy_repair_and_conflict_stats(apply_quad_shear(P)),
        }
        nl_tests[name] = {
            "two_sheet_B_vs_PhiB": two_sheet,
            "twisted_product_repair": shears,
        }

    # 5. Extract G_8 from d7_3686 & build + dual-audit the 12,114-vertex d=8 witness!
    g8_raw = extract_G8_from_d7_3686(d7_3686)
    W_12114, w_info = build_d8_from_G8_s3_c0_d2_3(g8_raw)

    # Independent dual zero-conflict verification on the final d=8 witness!
    audit_A = exact_audit_pow7_tensor(W_12114)
    audit_B = exact_audit_pairwise_lee(W_12114)
    assert audit_A["zero_conflict"] and audit_A["maximal"], f"Audit A failed: {audit_A}"
    assert audit_B["zero_conflict"], f"Audit B failed: {audit_B}"

    # Write explicit witness file inside assigned directory
    wit_path = HERE / "witness_d8_g8_12114.txt"
    with wit_path.open("w", encoding="utf-8") as fh:
        for row in W_12114.tolist():
            fh.write(" ".join(str(x) for x in row) + "\n")

    # Save JSON summary (exclude numpy arrays in g8_raw)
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
        "extracted_G8_from_d7_3686": g8_summary,
        "d8_heterogeneous_witness": {
            "file": wit_path.name,
            "construction": w_info,
            "auditor_A_2pow8_clique_tensor_all_5764801_verts": audit_A,
            "auditor_B_full_pairwise_lee_all_pairs": audit_B,
        },
        "total_runtime_s": round(time.perf_counter() - t_start, 3),
    }

    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "OK",
        "d8_witness_size": w_info["final_size"],
        "gain_over_33x367": w_info["gain_over_33x367_12111"],
        "gap_below_12143": w_info["gap_below_record_12143"],
        "audit_A_zero_conflict": audit_A["zero_conflict"],
        "audit_A_maximal": audit_A["maximal"],
        "audit_B_zero_conflict": audit_B["zero_conflict"],
        "audit_B_pairs_checked": audit_B["pairs_checked"],
        "calibration_C7_1_x_G8": g8_summary["calibration_C7_1_x_G8"],
        "runtime_s": out["total_runtime_s"],
    }, indent=2))


if __name__ == "__main__":
    main()
