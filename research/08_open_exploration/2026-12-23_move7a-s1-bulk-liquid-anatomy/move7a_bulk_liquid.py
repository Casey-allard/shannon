#!/usr/bin/env python3
"""Move 7a (S1): Bulk-liquid & extensive defect-gas anatomy on C_7^{2,3}
vs. deg1=0 jammed orbits (orb 467, 928) and exact matched C_5^{2,4}.

Strictly single-threaded, sequential, zero multiprocessing,
ZERO dense matrices > 343 x 343 (pure Kronecker matvec on C_5^4, N=625), < 40 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import deque
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
ORBITS_PATH = REPO_ROOT / "search/upper/c7_cube_33_orbits.txt"
OUT_PATH = HERE / "move7a_results.json"

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)

R_060 = 0.60 / U1_C7
RATIOS = [1.00, 1.04, R_060, 1.12, 1.17]
TARGET_ORBS = (467, 928, 0, 503)


def build_W1(q: int, s: float) -> np.ndarray:
    W = np.eye(q, dtype=np.float64)
    for i in range(q):
        W[i, (i + 1) % q] = s
        W[i, (i - 1) % q] = s
    return W


def build_Ws_dense(W1: np.ndarray, n: int) -> np.ndarray:
    W = W1.copy()
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def matvec_Ws(p: np.ndarray, W1: np.ndarray, q: int, n: int) -> np.ndarray:
    arr = p.reshape((q,) * n)
    for ax in range(n):
        arr = np.tensordot(W1, arr, axes=([1], [ax]))
        arr = np.moveaxis(arr, 0, ax)
    return arr.reshape(-1)


def build_coords(q: int, n: int) -> np.ndarray:
    return np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int64)


def build_cycle_power_adj(q: int, n: int) -> np.ndarray:
    coords = build_coords(q, n)
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cdist = np.minimum(diff, q - diff)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    return adj


def verify_is_adj(adj: np.ndarray, vs: list[int]) -> bool:
    if len(set(vs)) != len(vs):
        return False
    return int(adj[np.ix_(vs, vs)].sum()) == 0


def verify_is_coords(coords: np.ndarray, q: int, vs: list[int]) -> tuple[bool, int]:
    if len(set(vs)) != len(vs):
        return False, -1
    sub = coords[vs]
    diff = np.abs(sub[:, None, :] - sub[None, :, :])
    cdist = np.minimum(diff, q - diff)
    adj = np.all(cdist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    conflicts = int(np.triu(adj, k=1).sum())
    return conflicts == 0, conflicts


def build_cube_clique_matrix(q: int, n: int, subset: list[int] | None = None) -> tuple[csc_matrix, list[int]]:
    """Exact maximal 2^n-cube clique matrix for C_q^{boxtimes n}.

    Every edge lies in at least one cube prod_j {a_j, a_j+1 mod q}, and every cube
    is a clique, so sum_{v in K(a)} x_v <= 1 is exact for independent sets.
    """
    if subset is None:
        idx_map = None
        ncols = q ** n
    else:
        idx_map = {v: i for i, v in enumerate(subset)}
        ncols = len(subset)
    rows, cols = [], []
    n_cliques = 0
    for a in itertools.product(range(q), repeat=n):
        c_verts = []
        for off in itertools.product((0, 1), repeat=n):
            v = 0
            for j in range(n):
                v = v * q + ((a[j] + off[j]) % q)
            if idx_map is None:
                c_verts.append(v)
            elif v in idx_map:
                c_verts.append(idx_map[v])
        if len(c_verts) >= 2:
            for c in c_verts:
                rows.append(n_cliques)
                cols.append(c)
            n_cliques += 1
    A = csc_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(n_cliques, ncols))
    return A, list(range(ncols))


def load_target_orbits(adj3: np.ndarray, targets: tuple[int, ...]) -> dict[int, list[int]]:
    found: dict[int, list[int]] = {}
    with ORBITS_PATH.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            if oid not in targets:
                continue
            slices = [int(parts[3 + z], 16) for z in range(7)]
            vs = []
            for x in range(7):
                m = slices[x]
                for i in range(49):
                    if (m >> i) & 1:
                        vs.append(x * 49 + i)
            assert len(vs) == 33 and verify_is_adj(adj3, vs), f"bad orbit {oid}"
            found[oid] = vs
    assert set(found.keys()) == set(targets), f"missing orbits: {set(targets) - set(found.keys())}"
    return found


def active_set_kkt_polish(W: np.ndarray, p0: np.ndarray, tol: float = 1e-12) -> tuple[np.ndarray, float]:
    n = W.shape[0]
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    for _ in range(60):
        S = np.flatnonzero(p > 1e-11)
        if len(S) == 0:
            break
        Wss = W[np.ix_(S, S)]
        try:
            rhs = np.ones(len(S), dtype=np.float64)
            x = np.linalg.solve(Wss, rhs)
            if not np.all(np.isfinite(x)) or abs(x.sum()) < 1e-15:
                break
            x = x / x.sum()
        except np.linalg.LinAlgError:
            break
        if np.min(x) < -1e-12:
            pS = p[S]
            neg = x < -1e-12
            t_max = float(np.min(pS[neg] / (pS[neg] - x[neg])))
            t_max = max(0.0, min(1.0, t_max))
            p_new = np.zeros(n, dtype=np.float64)
            p_new[S] = np.maximum(0.0, pS + t_max * (x - pS))
            if p_new.sum() <= 0:
                break
            p_new /= p_new.sum()
            if float(p_new @ (W @ p_new)) <= float(p @ (W @ p)) + 1e-14:
                p = p_new
                continue
            break
        x = np.maximum(0.0, x)
        x /= x.sum()
        p_cand = np.zeros(n, dtype=np.float64)
        p_cand[S] = x
        val_old = float(p @ (W @ p))
        val_new = float(p_cand @ (W @ p_cand))
        if val_new > val_old + 1e-13:
            break
        p = p_cand
        Wp = W @ p
        j_min = int(np.argmin(Wp))
        act = p > 1e-11
        gap = float(np.max(Wp[act]) - Wp[j_min])
        if gap < tol:
            return p, gap
        act_idx = np.flatnonzero(act)
        i_max = int(act_idx[np.argmax(Wp[act_idx])])
        d = np.zeros(n, dtype=np.float64)
        d[j_min] = 1.0
        d[i_max] = -1.0
        Wd = W @ d
        denom = float(d @ Wd)
        numer = float(Wp @ d)
        if numer >= 0:
            return p, gap
        pmax = float(p[i_max])
        t = pmax if denom <= 1e-16 else min(pmax, max(0.0, -numer / denom))
        if t <= 1e-14:
            return p, gap
        p = np.maximum(0.0, p + t * d)
        p /= p.sum()
    Wp = W @ p
    act = p > 1e-10
    gap = float(np.max(Wp[act]) - np.min(Wp)) if np.any(act) else 1.0
    return p, gap


def pairwise_fw_polish(W: np.ndarray, p0: np.ndarray, max_iter: int = 4000, tol: float = 1e-11) -> tuple[np.ndarray, float]:
    p = np.maximum(0.0, p0.copy())
    p /= p.sum()
    Wp = W @ p
    for _ in range(max_iter):
        act = p > 1e-12
        if not np.any(act):
            break
        i_min = int(np.argmin(Wp))
        Wp_act = np.where(act, Wp, -np.inf)
        i_max = int(np.argmax(Wp_act))
        gap = float(Wp[i_max] - Wp[i_min])
        if gap < tol:
            return p, gap
        denom = float(W[i_min, i_min] + W[i_max, i_max] - 2.0 * W[i_min, i_max])
        pmax = float(p[i_max])
        t = min(pmax, gap / denom) if denom > 1e-16 else pmax
        if t <= 1e-15:
            return p, gap
        p[i_min] += t
        p[i_max] -= t
        if p[i_max] < 1e-14:
            p[i_max] = 0.0
        Wp = Wp + t * (W[:, i_min] - W[:, i_max])
    Wp = W @ p
    act = p > 1e-10
    gap = float(np.max(Wp[act]) - np.min(Wp)) if np.any(act) else 1.0
    return p, gap


def check_second_order_face(W: np.ndarray, p: np.ndarray) -> tuple[bool, float]:
    S = np.flatnonzero(p > 1e-8)
    if len(S) <= 1:
        return True, 0.0
    Wss = W[np.ix_(S, S)]
    u = np.ones((len(S), 1), dtype=np.float64) / math.sqrt(len(S))
    P_orth = np.eye(len(S)) - u @ u.T
    _, _, Vt = np.linalg.svd(P_orth)
    B = Vt[:-1].T
    red = B.T @ Wss @ B
    red = 0.5 * (red + red.T)
    min_eig = float(np.linalg.eigvalsh(red).min())
    return (min_eig >= -1e-8), min_eig


def polish_from_seed(W: np.ndarray, s0: np.ndarray) -> dict:
    p1, _ = pairwise_fw_polish(W, s0, max_iter=4000, tol=1e-11)
    p2, g2 = active_set_kkt_polish(W, p1, tol=1e-13)
    for max_it in (8000, 20000):
        if g2 <= 1e-11:
            break
        p3, g3 = pairwise_fw_polish(W, p2, max_iter=max_it, tol=1e-12)
        p4, g4 = active_set_kkt_polish(W, p3, tol=1e-13)
        cand_p, cand_g = (p4, g4) if float(p4 @ (W @ p4)) <= float(p3 @ (W @ p3)) + 1e-14 else (p3, g3)
        if float(cand_p @ (W @ cand_p)) <= float(p2 @ (W @ p2)) + 1e-13:
            p2, g2 = cand_p, cand_g
    Wp = W @ p2
    act = p2 > 1e-8
    kkt_res = float(np.max(Wp[act]) - np.min(Wp))
    kkt_on_spread = float(np.max(Wp[act]) - np.min(Wp[act]))
    so_ok, so_eig = check_second_order_face(W, p2)
    return {
        "p": p2,
        "m": float(p2 @ Wp),
        "supp_size": int(np.sum(act)),
        "kkt_residual": kkt_res,
        "kkt_on_spread": kkt_on_spread,
        "so_ok": so_ok,
        "so_min_eig": so_eig,
    }


def minimize_stqp(
    W: np.ndarray,
    seeds: list[np.ndarray],
    rng: np.random.Generator,
    n_rand: int = 16,
    n_neg_eigs: int = 5,
) -> dict:
    n = W.shape[0]
    all_seeds = [s.copy() for s in seeds]
    all_seeds.append(np.full(n, 1.0 / n))
    evals, evecs = np.linalg.eigh(W)
    for k in range(min(n_neg_eigs, n)):
        if evals[k] < -1e-10:
            v = evecs[:, k]
            for sgn in (1.0, -1.0):
                cand = np.maximum(0.0, np.full(n, 1.0 / n) + sgn * 0.5 * v)
                if cand.sum() > 0:
                    all_seeds.append(cand / cand.sum())
    for k in range(n_rand):
        conc = 0.4 if (k % 2 == 0) else 1.0
        all_seeds.append(rng.dirichlet(np.full(n, conc)))

    best: dict | None = None
    for s0 in all_seeds:
        cand = polish_from_seed(W, s0)
        if best is None or cand["m"] < best["m"] - 1e-14 or (
            abs(cand["m"] - best["m"]) <= 1e-14 and cand["kkt_residual"] < best["kkt_residual"]
        ):
            best = cand
    assert best is not None
    return best


def make_is_seeds(adj: np.ndarray, W: np.ndarray, vs_list: list[list[int]]) -> list[np.ndarray]:
    n = adj.shape[0]
    seeds = []
    for vs in vs_list:
        p = np.zeros(n, dtype=np.float64)
        p[vs] = 1.0 / len(vs)
        seeds.append(p)
        mask = np.ones(n, dtype=bool)
        mask[vs] = False
        out_idx = np.flatnonzero(mask)
        dw = W[np.ix_(out_idx, vs)].sum(axis=1)
        sh = out_idx[dw < 1.0 - 1e-12]
        if len(sh) > 0:
            for t in (0.05, 0.15, 0.30):
                ps = p * (1.0 - t)
                ps[sh] += t / len(sh)
                seeds.append(ps)
    return seeds


def compute_lambda_n(p: np.ndarray, q: int, n: int, s: float, m: float) -> float:
    coords = build_coords(q, n)
    act = np.flatnonzero(p > 1e-13)
    m_act = len(act)
    total_ea = 0.0
    total_w = 0.0
    for d in itertools.product((-1, 0, 1), repeat=n):
        dv = np.array(d, dtype=np.int64)
        hd = int(np.count_nonzero(dv))
        uw = s ** hd
        yc = (coords[act] + dv) % q
        yi = np.zeros(m_act, dtype=np.int64)
        for j in range(n):
            yi = yi * q + yc[:, j]
        w_sum = float(np.dot(p[act], p[yi]) * uw)
        total_w += w_sum
        total_ea += w_sum * hd
    assert abs(total_w - m) < 1e-9, f"m mismatch: {total_w} vs {m}"
    return (total_ea / total_w) / n


def compute_connected_components(adj_sub: np.ndarray) -> list[list[int]]:
    k = adj_sub.shape[0]
    seen = [False] * k
    comps = []
    for i in range(k):
        if seen[i]:
            continue
        q = deque([i])
        seen[i] = True
        comp = []
        while q:
            u = q.popleft()
            comp.append(u)
            for v in np.flatnonzero(adj_sub[u]):
                vi = int(v)
                if not seen[vi]:
                    seen[vi] = True
                    q.append(vi)
        comps.append(comp)
    comps.sort(key=len, reverse=True)
    return comps


def compute_clique_number_cube(supp: list[int], q: int, n: int) -> int:
    supp_set = set(supp)
    best = 1 if supp else 0
    for a in itertools.product(range(q), repeat=n):
        # All vertices of supp inside this 2^n cube form a clique!
        cnt = 0
        for off in itertools.product((0, 1), repeat=n):
            v = 0
            for j in range(n):
                v = v * q + ((a[j] + off[j]) % q)
            if v in supp_set:
                cnt += 1
        if cnt > best:
            best = cnt
    return best


def compute_alpha_sub(supp: list[int], q: int, n: int, adj: np.ndarray) -> dict:
    if not supp:
        return {"alpha": 0, "opt": True, "status": 0}
    A, _ = build_cube_clique_matrix(q, n, subset=supp)
    k = len(supp)
    res = milp(
        c=-np.ones(k, dtype=np.float64),
        integrality=np.ones(k, dtype=int),
        bounds=Bounds(np.zeros(k), np.ones(k)),
        constraints=LinearConstraint(A, -np.inf, np.ones(A.shape[0])),
        options={"presolve": True, "time_limit": 3.0},
    )
    sol_local = np.flatnonzero(res.x > 0.5).tolist() if res.x is not None else []
    sol_global = [supp[i] for i in sol_local]
    assert verify_is_adj(adj, sol_global)
    return {"alpha": len(sol_global), "opt": bool(res.status == 0), "status": int(res.status)}


def solve_best_alpha_alignment(
    p: np.ndarray,
    supp_idx: list[int],
    alpha_n: int,
    q: int,
    n: int,
    A_clique: csc_matrix,
    adj: np.ndarray,
    mode: str,
) -> dict:
    """Solve max_{I in I_{alpha_n}} c_obj^T 1_I using exact 2^n-cube clique constraints."""
    N = q ** n
    if mode == "support":
        obj = np.zeros(N, dtype=np.float64)
        obj[supp_idx] = -1.0
    elif mode == "mass":
        obj = -p.copy()
    else:
        raise ValueError(mode)
    # Include equality sum x_v == alpha_n
    ones_row = csc_matrix(np.ones((1, N), dtype=np.float64))
    A_all = csc_matrix(np.vstack([A_clique.toarray(), ones_row.toarray()])) if N <= 49 else None
    if A_all is None:
        from scipy.sparse import vstack as sp_vstack
        A_all = sp_vstack([A_clique, ones_row], format="csc")
    ub = np.ones(A_clique.shape[0] + 1, dtype=np.float64)
    lb = np.full(A_clique.shape[0] + 1, -np.inf, dtype=np.float64)
    ub[-1] = float(alpha_n)
    lb[-1] = float(alpha_n)
    res = milp(
        c=obj,
        integrality=np.ones(N, dtype=int),
        bounds=Bounds(np.zeros(N), np.ones(N)),
        constraints=LinearConstraint(A_all, lb, ub),
        options={"presolve": True, "time_limit": 15.0},
    )
    if res.x is None:
        return {
            "vertices": None,
            "opt": False,
            "status": int(res.status),
            "mip_gap": None,
            "supp_overlap": None,
            "mass_on_I": None,
        }
    vs = np.flatnonzero(res.x > 0.5).tolist()
    assert len(vs) == alpha_n and verify_is_adj(adj, vs), f"invalid alignment IS ({mode})"
    return {
        "vertices": vs,
        "opt": bool(res.status == 0),
        "status": int(res.status),
        "mip_gap": float(res.mip_gap) if hasattr(res, "mip_gap") and res.mip_gap is not None else 0.0,
        "supp_overlap": int(len(set(supp_idx) & set(vs))),
        "mass_on_I": float(p[vs].sum()),
    }


def hist_dict(vals: np.ndarray | list[int]) -> dict[str, int]:
    if len(vals) == 0:
        return {}
    u, c = np.unique(vals, return_counts=True)
    return {str(int(k)): int(v) for k, v in zip(u, c)}


def fourier_max_mode(supp_idx: list[int], coords: np.ndarray, q: int, n: int) -> dict:
    if not supp_idx:
        return {"max_norm": 0.0, "top_modes": []}
    pts = coords[supp_idx]
    m = len(supp_idx)
    omega = np.exp(2j * math.pi / q)
    modes = []
    for xi in itertools.product(range(q), repeat=n):
        if all(x == 0 for x in xi):
            continue
        dots = (pts @ np.array(xi, dtype=np.int64)) % q
        val = abs(np.sum(omega ** dots)) / m
        modes.append((float(val), list(xi)))
    modes.sort(key=lambda x: x[0], reverse=True)
    return {
        "max_norm": modes[0][0],
        "top_3_modes": [{"xi": x[1], "norm": x[0]} for x in modes[:3]],
    }


def translation_invariance_max(supp_idx: list[int], coords: np.ndarray, q: int, n: int) -> dict:
    supp_set = set(supp_idx)
    m = len(supp_idx)
    best = (0, None)
    for t in itertools.product(range(q), repeat=n):
        if all(x == 0 for x in t):
            continue
        tv = np.array(t, dtype=np.int64)
        hits = 0
        for v in supp_idx:
            nc = (coords[v] + tv) % q
            idx = 0
            for j in range(n):
                idx = idx * q + int(nc[j])
            if idx in supp_set:
                hits += 1
        if hits > best[0]:
            best = (hits, list(t))
    return {"max_shift_overlap": best[0], "max_shift_frac": best[0] / m if m else 0.0, "best_shift": best[1]}


def analyze_support_anatomy(
    p: np.ndarray,
    W: np.ndarray,
    adj: np.ndarray,
    coords: np.ndarray,
    q: int,
    n: int,
    s: float,
    alpha_n: int,
    A_clique: csc_matrix,
) -> dict:
    supp = np.flatnonzero(p > 1e-8).tolist()
    pw = p[supp]
    adj_sub = adj[np.ix_(supp, supp)]
    comps = compute_connected_components(adj_sub)
    comp_summaries = []
    for c in comps:
        cs = adj_sub[np.ix_(c, c)]
        edges_c = int(np.triu(cs, k=1).sum())
        degs_c = np.sort(cs.sum(axis=1)).astype(int).tolist()
        is_clique = edges_c == len(c) * (len(c) - 1) // 2
        comp_summaries.append({
            "size": len(c),
            "edges": edges_c,
            "is_clique": bool(is_clique),
            "deg_seq": degs_c if len(c) <= 12 else None,
        })

    # Weight quantiles & effective support
    nz = p[p > 1e-18]
    H_p = -float(np.sum(nz * np.log(nz)))
    inv_coll = 1.0 / float(np.sum(p * p))
    quants = {
        "min": float(np.min(pw)),
        "p25": float(np.percentile(pw, 25)),
        "median": float(np.median(pw)),
        "p75": float(np.percentile(pw, 75)),
        "max": float(np.max(pw)),
    }

    # Alignments
    al_supp = solve_best_alpha_alignment(p, supp, alpha_n, q, n, A_clique, adj, "support")
    al_mass = solve_best_alpha_alignment(p, supp, alpha_n, q, n, A_clique, adj, "mass")

    # Defect decomposition around best mass-aligned I*
    def defect_profile(vs: list[int]) -> dict:
        vs_set = set(vs)
        supp_set = set(supp)
        out_mask = np.ones(q ** n, dtype=bool)
        out_mask[vs] = False
        out_idx = np.flatnonzero(out_mask)
        out_degs = adj[np.ix_(out_idx, vs)].sum(axis=1)
        deg1_idx = out_idx[out_degs == 1]
        deg2_idx = out_idx[out_degs == 2]
        deg3p_idx = out_idx[out_degs >= 3]

        h_out = W[np.ix_(out_idx, vs)].sum(axis=1)
        s_lt1_set = set(out_idx[h_out < 1.0 - 1e-12].tolist())

        defects = sorted(supp_set - vs_set)
        vacancies = sorted(vs_set - supp_set)
        if defects:
            def_degs_to_I = adj[np.ix_(defects, vs)].sum(axis=1)
            # Distances from each defect to nearest vertex in I*
            dc = coords[defects]
            ic = coords[vs]
            diff = np.abs(dc[:, None, :] - ic[None, :, :])
            cdist = np.minimum(diff, q - diff)
            ham_min = np.min(np.sum(cdist > 0, axis=2), axis=1)
            lee_min = np.min(np.sum(cdist, axis=2), axis=1)
            def_in_lt1 = sum(1 for v in defects if v in s_lt1_set)
            mass_def_in_lt1 = float(sum(p[v] for v in defects if v in s_lt1_set))
        else:
            def_degs_to_I = np.array([], dtype=int)
            ham_min = np.array([], dtype=int)
            lee_min = np.array([], dtype=int)
            def_in_lt1 = 0
            mass_def_in_lt1 = 0.0

        # Connected components of symmetric difference (defects U vacancies) in C_q^n
        sym_diff = sorted(defects + vacancies)
        sd_comps = []
        if sym_diff:
            sd_adj = adj[np.ix_(sym_diff, sym_diff)]
            for c in compute_connected_components(sd_adj):
                verts_c = [sym_diff[i] for i in c]
                n_def = sum(1 for v in verts_c if v not in vs_set)
                n_vac = sum(1 for v in verts_c if v in vs_set)
                sd_comps.append({"size": len(c), "n_defects": n_def, "n_vacancies": n_vac})

        return {
            "I_deg1": int(len(deg1_idx)),
            "I_deg2": int(len(deg2_idx)),
            "I_deg_hist": hist_dict(out_degs),
            "I_n_lt1": int(len(s_lt1_set)),
            "I_min_h": float(np.min(h_out)),
            "supp_cap_I": int(len(supp_set & vs_set)),
            "n_vacancies": int(len(vacancies)),
            "n_defects": int(len(defects)),
            "mass_on_I": float(p[vs].sum()),
            "mass_on_deg1": float(p[deg1_idx].sum()),
            "mass_on_deg2": float(p[deg2_idx].sum()),
            "mass_on_deg3p": float(p[deg3p_idx].sum()),
            "defects_deg_to_I_hist": hist_dict(def_degs_to_I),
            "defects_ham_dist_hist": hist_dict(ham_min),
            "defects_lee_dist_hist": hist_dict(lee_min),
            "defects_in_S_lt1": int(def_in_lt1),
            "mass_defects_in_S_lt1": mass_def_in_lt1,
            "mass_defects_total": float(sum(p[v] for v in defects)),
            "sym_diff_comp_sizes": [c["size"] for c in sd_comps],
            "sym_diff_comps": sd_comps[:15],
        }

    # Note: save the I* vertices for mass alignment so verifier can check directly
    return {
        "supp_size": len(supp),
        "edges_in_supp": int(np.triu(adj_sub, k=1).sum()),
        "supp_deg_hist": hist_dict(adj_sub.sum(axis=1)),
        "omega": compute_clique_number_cube(supp, q, n),
        "alpha_sub": compute_alpha_sub(supp, q, n, adj),
        "n_components": len(comps),
        "comp_sizes": [c["size"] for c in comp_summaries],
        "non_singleton_comps": [c for c in comp_summaries if c["size"] > 1],
        "weight_quantiles": quants,
        "eff_supp_entropy": float(math.exp(H_p)),
        "inv_collision": inv_coll,
        "fourier": fourier_max_mode(supp, coords, q, n),
        "translation": translation_invariance_max(supp, coords, q, n),
        "best_supp_alignment": {
            "supp_overlap": al_supp["supp_overlap"],
            "mass_on_I": al_supp["mass_on_I"],
            "opt": al_supp["opt"],
            "status": al_supp["status"],
            "mip_gap": al_supp["mip_gap"],
            "vertices": al_supp["vertices"],
        },
        "best_mass_alignment": {
            "supp_overlap": al_mass["supp_overlap"],
            "mass_on_I": al_mass["mass_on_I"],
            "opt": al_mass["opt"],
            "status": al_mass["status"],
            "mip_gap": al_mass["mip_gap"],
            "vertices": al_mass["vertices"],
        },
        "defect_profile_mass_I": defect_profile(al_mass["vertices"]) if al_mass["vertices"] is not None else None,
        "defect_profile_supp_I": defect_profile(al_supp["vertices"]) if al_supp["vertices"] is not None else None,
    }


def run_orbit_defect_gas_tests(
    orbits: dict[int, list[int]],
    adj3: np.ndarray,
    c3_results: dict[str, dict],
    rng: np.random.Generator,
) -> dict:
    # Run at r = 1.04, r = R_060 (s=0.60), r = 1.12
    test_ratios = [1.04, R_060, 1.12]
    out: dict[str, dict] = {}
    for oid in TARGET_ORBS:
        vs = orbits[oid]
        mask = np.ones(343, dtype=bool)
        mask[vs] = False
        out_idx = np.flatnonzero(mask)
        out_degs = adj3[np.ix_(out_idx, vs)].sum(axis=1)
        deg1_cnt = int(np.sum(out_degs == 1))
        deg2_cnt = int(np.sum(out_degs == 2))
        per_r = {}
        for r in test_ratios:
            s = r * U1_C7
            sk = f"{r:.6f}"
            W = build_Ws_dense(build_W1(7, s), 3)
            h_out = W[np.ix_(out_idx, vs)].sum(axis=1)
            lt1_local = h_out < 1.0 - 1e-12
            s_lt1 = out_idx[lt1_local].tolist()
            min_h = float(np.min(h_out))
            s_lt1_degs = out_degs[lt1_local]

            # Restricted KKT min on Delta(I U S_lt1)
            dom = vs + s_lt1
            W_dom = W[np.ix_(dom, dom)]
            p0_unif_I = np.zeros(len(dom), dtype=np.float64)
            p0_unif_I[:33] = 1.0 / 33.0
            seeds_dom = [p0_unif_I]
            if s_lt1:
                for t in (0.05, 0.15, 0.30, 0.50):
                    ps = p0_unif_I * (1.0 - t)
                    ps[33:] = t / len(s_lt1)
                    seeds_dom.append(ps)
            sol_gas = minimize_stqp(W_dom, seeds_dom, rng, n_rand=8, n_neg_eigs=3)
            p_gas_full = np.zeros(343, dtype=np.float64)
            p_gas_full[dom] = sol_gas["p"]
            gas_supp_idx = np.flatnonzero(p_gas_full > 1e-8).tolist()
            vs_set = set(vs)

            # Pure Unif(I) KKT residual on full 343
            p_unif = np.zeros(343, dtype=np.float64)
            p_unif[vs] = 1.0 / 33.0
            Wp_unif = W @ p_unif
            unif_kkt_res = float(np.max(Wp_unif[vs]) - np.min(Wp_unif))

            # Unconstrained full-343 local basin flow seeded purely from Unif(I)
            basin = polish_from_seed(W, p_unif)
            basin_supp = np.flatnonzero(basin["p"] > 1e-8).tolist()
            lam_basin = compute_lambda_n(basin["p"], 7, 3, s, basin["m"])
            m_glob = c3_results[sk]["m_n"]

            per_r[sk] = {
                "r": r,
                "s": s,
                "n_S_lt1": len(s_lt1),
                "S_lt1_deg_hist": hist_dict(s_lt1_degs),
                "min_h": min_h,
                "unif_kkt_res": unif_kkt_res,
                "m_gas_1layer": sol_gas["m"],
                "g_gas_1layer": math.log(1.0 / (33.0 * sol_gas["m"])) / 3.0,
                "gain_over_1_33": (1.0 / 33.0 - sol_gas["m"]) / (1.0 / 33.0),
                "supp_gas_1layer": sol_gas["supp_size"],
                "kkt_res_1layer": sol_gas["kkt_residual"],
                "so_ok_1layer": sol_gas["so_ok"],
                "mass_on_I_1layer": float(p_gas_full[vs].sum()),
                "vacancies_1layer": int(len(vs_set - set(gas_supp_idx))),
                "defects_1layer": int(len(set(gas_supp_idx) - vs_set)),
                "p_gas_1layer_on_dom": [float(x) for x in sol_gas["p"]],
                "dom_indices": dom,
                "m_basin": basin["m"],
                "g_basin": math.log(1.0 / (33.0 * basin["m"])) / 3.0,
                "Lam_basin": lam_basin,
                "supp_basin": basin["supp_size"],
                "kkt_res_basin": basin["kkt_residual"],
                "so_ok_basin": basin["so_ok"],
                "supp_basin_cap_I": int(len(set(basin_supp) & vs_set)),
                "mass_basin_on_I": float(basin["p"][vs].sum()),
                "basin_minus_global_m": basin["m"] - m_glob,
                "basin_matches_global": bool(abs(basin["m"] - m_glob) < 1e-8),
                "p_basin": [float(x) for x in basin["p"]],
            }
            print(
                f"  [orb {oid:3d} r={r:.4f} s={s:.4f}] |S<1|={len(s_lt1):3d} min_h={min_h:.5f} "
                f"| 1L: m={sol_gas['m']:.6f} g={per_r[sk]['g_gas_1layer']:.6f} supp={sol_gas['supp_size']:2d} "
                f"| basin: m={basin['m']:.6f} supp={basin['supp_size']:2d} capI={per_r[sk]['supp_basin_cap_I']:2d} "
                f"glob={per_r[sk]['basin_matches_global']}",
                flush=True,
            )
        out[str(oid)] = {
            "orbit_id": oid,
            "deg1": deg1_cnt,
            "deg2": deg2_cnt,
            "deg_hist": hist_dict(out_degs),
            "vertices": vs,
            "by_ratio": per_r,
        }
    return out


def run_c5_controls(rng: np.random.Generator) -> dict:
    print("\n=== Exact Matched C_5^2 (N=25) & C_5^4 keyed-flat I_25 (N=625, pure Kronecker) ===", flush=True)
    adj_c5_2 = build_cycle_power_adj(5, 2)
    coords_c5_2 = build_coords(5, 2)
    # Standard optimal C_5^2 code {(t, 2t mod 5)}
    i5 = [t * 5 + ((2 * t) % 5) for t in range(5)]
    assert verify_is_adj(adj_c5_2, i5)
    mask5 = np.ones(25, dtype=bool)
    mask5[i5] = False
    out5 = np.flatnonzero(mask5)
    out5_degs = adj_c5_2[np.ix_(out5, i5)].sum(axis=1)

    c5_2_rows = {}
    for r in RATIOS:
        s5 = r * U1_C5
        W2 = build_Ws_dense(build_W1(5, s5), 2)
        h_out = W2[np.ix_(out5, i5)].sum(axis=1)
        sol = minimize_stqp(W2, make_is_seeds(adj_c5_2, W2, [i5]), rng, n_rand=14, n_neg_eigs=4)
        lam = compute_lambda_n(sol["p"], 5, 2, s5, sol["m"])
        g2 = math.log(1.0 / (5.0 * sol["m"])) / 2.0
        sk = f"{r:.6f}"
        c5_2_rows[sk] = {
            "r": r,
            "s5": s5,
            "m_2": sol["m"],
            "g_2": g2,
            "Lam_2": lam,
            "supp_2": sol["supp_size"],
            "kkt_res": sol["kkt_residual"],
            "so_ok": sol["so_ok"],
            "I5_min_h": float(np.min(h_out)),
            "I5_n_lt1": int(np.sum(h_out < 1.0 - 1e-12)),
            "I5_deg_hist": hist_dict(out5_degs),
        }
        print(
            f"  [C_5^2 r={r:.4f} s5={s5:.6f}] m={sol['m']:.7f} g2={g2:.2e} Lam2={lam:.2e} "
            f"supp={sol['supp_size']:2d} I5_min_h={c5_2_rows[sk]['I5_min_h']:.5f} kkt={sol['kkt_residual']:.2e}",
            flush=True,
        )

    # C_5^4 keyed-flat I_25: {(t, 2t, u + t^2, 2u + t^2) mod 5}
    coords_c5_4 = build_coords(5, 4)
    i25_tuples = [
        (t, (2 * t) % 5, (u + t * t) % 5, (2 * u + t * t) % 5)
        for t in range(5)
        for u in range(5)
    ]
    i25 = [a * 125 + b * 25 + c * 5 + d for (a, b, c, d) in i25_tuples]
    ok25, conf25 = verify_is_coords(coords_c5_4, 5, i25)
    assert ok25 and len(i25) == 25, f"I_25 invalid: ok={ok25}, conf={conf25}"
    one_I25 = np.zeros(625, dtype=np.float64)
    one_I25[i25] = 1.0
    unif_I25 = one_I25 / 25.0
    mask25 = np.ones(625, dtype=bool)
    mask25[i25] = False
    out25 = np.flatnonzero(mask25)

    # Degree of every exterior vertex into I_25 using Kronecker matvec with W1(s=1) - I_5 = A_{C_5}
    W1_adj_full = build_W1(5, 1.0)
    deg_plus_self = matvec_Ws(one_I25, W1_adj_full, 5, 4)
    deg_out_25 = np.rint(deg_plus_self[out25]).astype(int)
    assert np.allclose(deg_plus_self[i25], 1.0, atol=1e-12)

    c5_4_rows = {}
    for r in RATIOS:
        s5 = r * U1_C5
        W1_5 = build_W1(5, s5)
        h_all = matvec_Ws(one_I25, W1_5, 5, 4)
        h_out = h_all[out25]
        quad_unif = float(unif_I25 @ (h_all / 25.0))
        min_h = float(np.min(h_out))
        n_lt1 = int(np.sum(h_out < 1.0 - 1e-12))
        sk = f"{r:.6f}"
        c5_4_rows[sk] = {
            "r": r,
            "s5": s5,
            "quad_unif_I25": quad_unif,
            "abs_err_from_1_25": abs(quad_unif - 1.0 / 25.0),
            "min_h": min_h,
            "n_lt1": n_lt1,
            "unif_kkt_res_full625": float(np.max(h_all[i25] / 25.0) - np.min(h_all / 25.0)),
            "I25_deg_hist": hist_dict(deg_out_25),
            "I25_deg1": int(np.sum(deg_out_25 == 1)),
            "I25_deg2": int(np.sum(deg_out_25 == 2)),
        }
        print(
            f"  [C_5^4 I_25 r={r:.4f} s5={s5:.6f}] quad={quad_unif:.10f} min_h={min_h:.5f} "
            f"|S<1|={n_lt1} deg1={c5_4_rows[sk]['I25_deg1']} deg2={c5_4_rows[sk]['I25_deg2']}",
            flush=True,
        )

    return {
        "I_5_vertices": i5,
        "C_5_2": c5_2_rows,
        "I_25_vertices": i25,
        "I_25_conflicts": conf25,
        "I_25_deg_hist": hist_dict(deg_out_25),
        "C_5_4_I25": c5_4_rows,
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(202612237)

    adj2 = build_cycle_power_adj(7, 2)
    adj3 = build_cycle_power_adj(7, 3)
    coords2 = build_coords(7, 2)
    coords3 = build_coords(7, 3)
    Acl2, _ = build_cube_clique_matrix(7, 2)
    Acl3, _ = build_cube_clique_matrix(7, 3)
    assert Acl2.shape == (49, 49) and Acl3.shape == (343, 343)

    # Optimal I_10 on C_7^2
    i10_res = solve_best_alpha_alignment(
        np.zeros(49, dtype=np.float64), [], 10, 7, 2, Acl2, adj2, "support"
    )
    i10 = i10_res["vertices"]
    assert len(i10) == 10 and verify_is_adj(adj2, i10)

    # Load target I_33 orbits
    orbits = load_target_orbits(adj3, TARGET_ORBS)
    print(f"[OK] Loaded target I_33 orbits: {sorted(orbits.keys())}")
    for oid in TARGET_ORBS:
        vs = orbits[oid]
        mask = np.ones(343, dtype=bool)
        mask[vs] = False
        degs = adj3[np.ix_(np.flatnonzero(mask), vs)].sum(axis=1)
        print(f"  orb {oid:3d}: deg1={int(np.sum(degs==1))}, deg2={int(np.sum(degs==2))}, deg_hist={hist_dict(degs)}")

    # n3_base hyperplane
    n3_base = np.zeros(343, dtype=np.float64)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                if (x + 2 * y + 3 * z) % 7 == 0:
                    n3_base[x * 49 + y * 7 + z] = 1.0 / 49.0

    # 1. C_7^2 matched sweep (up + down continuation)
    print("\n=== C_7^2 (N=49, alpha=10) ===", flush=True)
    W2_map = {f"{r:.6f}": build_Ws_dense(build_W1(7, r * U1_C7), 2) for r in RATIOS}
    sol2_map: dict[str, dict] = {}
    prev = None
    for r in RATIOS:
        sk = f"{r:.6f}"
        W = W2_map[sk]
        seeds = make_is_seeds(adj2, W, [i10])
        if prev is not None:
            seeds.append(prev)
        sol = minimize_stqp(W, seeds, rng, n_rand=20, n_neg_eigs=5)
        sol2_map[sk] = sol
        prev = sol["p"]
    prev = sol2_map[f"{RATIOS[-1]:.6f}"]["p"]
    for r in reversed(RATIOS):
        sk = f"{r:.6f}"
        W = W2_map[sk]
        sol = minimize_stqp(W, [prev, sol2_map[sk]["p"]] + make_is_seeds(adj2, W, [i10]), rng, n_rand=10, n_neg_eigs=5)
        if sol["m"] < sol2_map[sk]["m"] - 1e-13:
            sol2_map[sk] = sol
        prev = sol2_map[sk]["p"]

    c2_results = {}
    for r in RATIOS:
        sk = f"{r:.6f}"
        s = r * U1_C7
        W = W2_map[sk]
        sol = sol2_map[sk]
        assert sol["kkt_residual"] <= 1e-9, f"C7^2 KKT fail at r={r}: {sol['kkt_residual']}"
        lam = compute_lambda_n(sol["p"], 7, 2, s, sol["m"])
        g2 = math.log(1.0 / (10.0 * sol["m"])) / 2.0
        H_p = -float(np.sum(sol["p"][sol["p"] > 1e-18] * np.log(sol["p"][sol["p"] > 1e-18])))
        delta2 = (H_p + math.log(sol["m"])) / 2.0
        anat = analyze_support_anatomy(sol["p"], W, adj2, coords2, 7, 2, s, 10, Acl2)
        c2_results[sk] = {
            "r": r,
            "s": s,
            "m_n": sol["m"],
            "g_n": g2,
            "Lambda_n": lam,
            "Delta_n": delta2,
            "supp_size": sol["supp_size"],
            "kkt_residual": sol["kkt_residual"],
            "kkt_on_spread": sol["kkt_on_spread"],
            "so_ok": sol["so_ok"],
            "so_min_eig": sol["so_min_eig"],
            "p": [float(x) for x in sol["p"]],
            "anatomy": anat,
        }
        dp = anat["defect_profile_mass_I"]
        print(
            f"  r={r:.4f} s={s:.5f} | m={sol['m']:.7f} g2={g2:.6f} Lam2={lam:.5f} supp={sol['supp_size']:2d} "
            f"| capI={dp['supp_cap_I']:2d} p(I)={dp['mass_on_I']:.4f} def={dp['n_defects']:2d} vac={dp['n_vacancies']:2d} "
            f"Fmax={anat['fourier']['max_norm']:.3f} | kkt={sol['kkt_residual']:.2e} so={sol['so_ok']}",
            flush=True,
        )

    # 2. C_7^3 matched sweep (up + down continuation)
    print("\n=== C_7^3 (N=343, alpha=33) ===", flush=True)
    W3_map = {f"{r:.6f}": build_Ws_dense(build_W1(7, r * U1_C7), 3) for r in RATIOS}
    orbit_list = [orbits[oid] for oid in TARGET_ORBS]
    sol3_map: dict[str, dict] = {}
    prev = None
    for r in RATIOS:
        sk = f"{r:.6f}"
        W = W3_map[sk]
        seeds = [n3_base] + make_is_seeds(adj3, W, orbit_list)
        if prev is not None:
            seeds.append(prev)
        sol = minimize_stqp(W, seeds, rng, n_rand=18, n_neg_eigs=5)
        sol3_map[sk] = sol
        prev = sol["p"]
    prev = sol3_map[f"{RATIOS[-1]:.6f}"]["p"]
    for r in reversed(RATIOS):
        sk = f"{r:.6f}"
        W = W3_map[sk]
        sol = minimize_stqp(
            W, [prev, sol3_map[sk]["p"], n3_base] + make_is_seeds(adj3, W, orbit_list), rng, n_rand=10, n_neg_eigs=5
        )
        if sol["m"] < sol3_map[sk]["m"] - 1e-13:
            sol3_map[sk] = sol
        prev = sol3_map[sk]["p"]

    c3_results = {}
    for r in RATIOS:
        sk = f"{r:.6f}"
        s = r * U1_C7
        W = W3_map[sk]
        sol = sol3_map[sk]
        assert sol["kkt_residual"] <= 1e-9, f"C7^3 KKT fail at r={r}: {sol['kkt_residual']}"
        lam = compute_lambda_n(sol["p"], 7, 3, s, sol["m"])
        g3 = math.log(1.0 / (33.0 * sol["m"])) / 3.0
        H_p = -float(np.sum(sol["p"][sol["p"] > 1e-18] * np.log(sol["p"][sol["p"] > 1e-18])))
        delta3 = (H_p + math.log(sol["m"])) / 3.0
        print(
            f"  r={r:.4f} s={s:.5f} | m={sol['m']:.7f} g3={g3:.6f} Lam3={lam:.5f} supp={sol['supp_size']:2d} "
            f"| kkt={sol['kkt_residual']:.2e} so={sol['so_ok']}",
            flush=True,
        )
        anat = analyze_support_anatomy(sol["p"], W, adj3, coords3, 7, 3, s, 33, Acl3)
        c3_results[sk] = {
            "r": r,
            "s": s,
            "m_n": sol["m"],
            "g_n": g3,
            "Lambda_n": lam,
            "Delta_n": delta3,
            "supp_size": sol["supp_size"],
            "kkt_residual": sol["kkt_residual"],
            "kkt_on_spread": sol["kkt_on_spread"],
            "so_ok": sol["so_ok"],
            "so_min_eig": sol["so_min_eig"],
            "p": [float(x) for x in sol["p"]],
            "anatomy": anat,
        }
        dp = anat["defect_profile_mass_I"]
        if dp is not None:
            print(
                f"    -> capI={dp['supp_cap_I']:2d} p(I)={dp['mass_on_I']:.4f} def={dp['n_defects']:2d} "
                f"vac={dp['n_vacancies']:2d} I_d1={dp['I_deg1']} Fmax={anat['fourier']['max_norm']:.3f} "
                f"opt={anat['best_mass_alignment']['opt']}",
                flush=True,
            )
        else:
            print(
                f"    -> alignment MILP timeout (status={anat['best_mass_alignment']['status']}) "
                f"alpha_sub={anat['alpha_sub']['alpha']} Fmax={anat['fourier']['max_norm']:.3f}",
                flush=True,
            )

    # Scaling ratios
    scaling = []
    for r in RATIOS:
        sk = f"{r:.6f}"
        r2, r3 = c2_results[sk], c3_results[sk]
        scaling.append({
            "r": r,
            "s7": r * U1_C7,
            "s5": r * U1_C5,
            "g2": r2["g_n"],
            "g3": r3["g_n"],
            "g3_over_g2": r3["g_n"] / r2["g_n"] if r2["g_n"] > 1e-10 else None,
            "Lam2": r2["Lambda_n"],
            "Lam3": r3["Lambda_n"],
            "Lam3_over_Lam2": r3["Lambda_n"] / r2["Lambda_n"] if r2["Lambda_n"] > 1e-10 else None,
        })

    # 3. Constrained defect-gas & unconstrained local basin tests on orb 467, 928, 0, 503
    print("\n=== Constrained Defect-Gas & Local Basin Tests on orb 467, 928, 0, 503 ===", flush=True)
    orbit_tests = run_orbit_defect_gas_tests(orbits, adj3, c3_results, rng)

    # 4. Exact matched C_5^2 & C_5^4 controls
    c5_controls = run_c5_controls(rng)

    elapsed = time.perf_counter() - t0
    payload = {
        "meta": {
            "move": "move7a",
            "elapsed_sec": elapsed,
            "ratios": RATIOS,
            "U1_C7": U1_C7,
            "VT_C7": VT_C7,
            "U1_C5": U1_C5,
            "VT_C5": VT_C5,
            "R_060": R_060,
            "target_orbits": list(TARGET_ORBS),
        },
        "C_7_2": c2_results,
        "C_7_3": c3_results,
        "scaling": scaling,
        "orbit_defect_gas": orbit_tests,
        "C_5_controls": c5_controls,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
    print(f"\n[DONE] Saved {OUT_PATH} in {elapsed:.2f} s", flush=True)


if __name__ == "__main__":
    main()
