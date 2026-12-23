#!/usr/bin/env python3
"""Move 6b (S4 repaired T1-C2-L): Valid-matrix twisted-transpose switching JSR.

Parts:
  A. Calibration control: B = C_5  (C_5 ⊠ C_5bar ⊠ C_5, N = 125)
  B. Enriched G_{C5}:     B = C_7  (C_5 ⊠ C_5bar ⊠ C_7, N = 175)
  C. Quotient lift:       B = Q_H  (C_5 ⊠ C_5bar ⊠ Q_H, N = 1,225, pure int bitmasks)

NO local-clique / sum(M) polytope LP is used (double-refuted on C_5 in Convocation 2).
All upper bounds are cutting-plane common quadratic Lyapunov SDPs on 0-conflict matrices.
Strictly single-threaded, sequential, dense matrices <= 175x175, < 40 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "move6b_results.json"

THETA_C5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_QH = (THETA_C7 ** 3) / 7.0
C24A_RECORD = 3.258840754748926697751510405924
C24A_QH_EQUIV = (C24A_RECORD ** 3) / 7.0

# C_5 and C_5bar adjacencies
C5_ADJ = np.zeros((5, 5), dtype=bool)
C5BAR_ADJ = np.zeros((5, 5), dtype=bool)
for _u in range(5):
    for _d in (1, 4):
        C5_ADJ[_u, (_u + _d) % 5] = True
    for _d in (2, 3):
        C5BAR_ADJ[_u, (_u + _d) % 5] = True

# D_5 automorphisms of C_5 (10 elements)
D5_AUTS = [tuple((s * i + sh) % 5 for i in range(5)) for s in (1, -1) for sh in range(5)]

# Permutation matrix P_3: (P_3)_{a, b} = 1 iff a == 3*b mod 5
P3 = np.zeros((5, 5), dtype=np.int64)
for _b in range(5):
    P3[(3 * _b) % 5, _b] = 1
P3_INV = P3.T


def spec_rad(M: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(M.astype(np.float64)))))


def maximal_cliques_bk(adj: np.ndarray) -> list[tuple[int, ...]]:
    n = adj.shape[0]
    nbrs = [set(np.flatnonzero(adj[i]).tolist()) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R | {v}, P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return out


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=bool)
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = True
    return A


def build_QH() -> np.ndarray:
    """Q_H = C_7^3 / <(1,2,3)> on Z_7^2 (49 verts).

    Quotient map: (x0, x1, x2) -> (x1 - 2*x0, x2 - 3*x0) mod 7.
    """
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        g = ((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7)
        assert g != (0, 0), "coset generator is not independent in C_7^3!"
        gens.add(g)
    A = np.zeros((49, 49), dtype=bool)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = True
    assert np.array_equal(A, A.T)
    degs = A.sum(axis=1)
    assert np.all(degs == degs[0]), "Q_H not regular!"
    return A


def solve_lovasz_theta(adj: np.ndarray) -> float:
    n = adj.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j]]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0] + [X[i, j] == 0.0 for i, j in edges]
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(pr.value)


def exact_alpha_milp(adj: np.ndarray) -> int:
    n = adj.shape[0]
    cliques = maximal_cliques_bk(adj)
    rr, cc = [], []
    for k, cl in enumerate(cliques):
        for v in cl:
            rr.append(k)
            cc.append(v)
    A = csc_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(cliques), n))
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A, -np.inf, np.ones(len(cliques))),
        options={"presolve": True},
    )
    assert res.status == 0
    return int(round(-res.fun))


def build_c5_c5bar_B_bitmasks(B_adj: np.ndarray) -> list[int]:
    """Return adjacency bitmasks for G = C_5 ⊠ C_5bar ⊠ B (size 25 * |B|)."""
    nb = B_adj.shape[0]
    # Precompute closed-neighbor bitmasks for B
    b_closed = [0] * nb
    for x in range(nb):
        m = 1 << x
        for y in np.flatnonzero(B_adj[x]).tolist():
            m |= (1 << y)
        b_closed[x] = m

    c5_closed = [0] * 5
    c5b_closed = [0] * 5
    for u in range(5):
        c5_closed[u] = [u] + [v for v in range(5) if C5_ADJ[u, v]]
        c5b_closed[u] = [u] + [v for v in range(5) if C5BAR_ADJ[u, v]]

    n_tot = 25 * nb
    nbr_mask = [0] * n_tot
    for u in range(5):
        for v in range(5):
            base = (u * 5 + v) * nb
            # Build closed-neighbor mask of (u, v, x) by shifting b_closed[x]
            pair_offsets = [(up * 5 + vp) * nb for up in c5_closed[u] for vp in c5b_closed[v]]
            for x in range(nb):
                idx = base + x
                cm = b_closed[x]
                tot = 0
                for off in pair_offsets:
                    tot |= (cm << off)
                nbr_mask[idx] = tot & ~(1 << idx)
    return nbr_mask


def verify_is_bitmask(nbr_mask: list[int], idxs: list[int]) -> bool:
    used = 0
    for i in idxs:
        if (used >> i) & 1:
            return False
        if used & nbr_mask[i]:
            return False
        used |= (1 << i)
    return True


def triples_to_matrix(triples: list[tuple[int, int, int]]) -> np.ndarray:
    M = np.zeros((5, 5), dtype=np.int64)
    for u, v, _ in triples:
        M[v, u] += 1
    return M


def sym_close_d5_twisted(
    base_witnesses: list[tuple[str, list[tuple[int, int, int]], np.ndarray]],
    nbr_mask: list[int],
    nb: int,
) -> list[tuple[str, np.ndarray, list[tuple[int, int, int]]]]:
    """Close witness pool under all 20 symmetries: D_5 and twisted transpose (u,v,x)->(3v,3u,x)."""
    pool: dict[tuple[int, ...], tuple[str, np.ndarray, list[tuple[int, int, int]]]] = {}
    for lbl, trips, M in base_witnesses:
        for use_tw in (False, True):
            if use_tw:
                tr_t = [((3 * v) % 5, (3 * u) % 5, x) for u, v, x in trips]
                Mt = P3 @ M.T @ P3_INV
                assert np.array_equal(Mt, triples_to_matrix(tr_t)), "twisted transpose mismatch!"
                tag = f"{lbl}_tw"
            else:
                tr_t = trips
                Mt = M
                tag = lbl
            for pi_i, pi in enumerate(D5_AUTS):
                Mp = np.zeros((5, 5), dtype=np.int64)
                for v in range(5):
                    for u in range(5):
                        Mp[pi[v], pi[u]] = Mt[v, u]
                key = tuple(Mp.ravel().tolist())
                if key not in pool:
                    tp = [(pi[u], pi[v], x) for u, v, x in tr_t]
                    # Verify 0 conflicts on first 200 entries or always (fast!)
                    idxs = [(u * 5 + v) * nb + x for u, v, x in tp]
                    assert verify_is_bitmask(nbr_mask, idxs), f"Symmetry conflict in {tag}_d{pi_i}!"
                    pool[key] = (f"{tag}_d{pi_i}", Mp, tp)
    return list(pool.values())


def cutting_plane_lyapunov_ub(mats_int: list[np.ndarray], lo_init: float, tol: float = 1e-7) -> dict:
    """Exact cutting-plane common quadratic Lyapunov SDP over ALL mats_int."""
    mats = [M.astype(np.float64) for M in mats_int]
    n_tot = len(mats)
    # Seed active set with top-16 by row norm / spectral radius
    scores = [max(spec_rad(M), 0.1 * float(np.max(M.sum(axis=1)))) for M in mats]
    order = sorted(range(n_tot), key=lambda i: scores[i], reverse=True)
    active = list(order[:min(16, n_tot)])
    active_set = set(active)

    def solve_active(gamma: float) -> tuple[bool, np.ndarray | None, float]:
        g2 = gamma * gamma
        P = cp.Variable((5, 5), symmetric=True)
        cons = [P >> np.eye(5)]
        for idx in active:
            M = mats[idx]
            cons.append(g2 * P - M.T @ P @ M >> 0)
        prob = cp.Problem(cp.Minimize(cp.trace(P)), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            try:
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
            except Exception:
                return False, None, -1.0
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or P.value is None:
            return False, None, -1.0
        Pv = 0.5 * (P.value + P.value.T)
        pm = float(np.linalg.eigvalsh(Pv).min())
        if pm < 1.0 - 1e-6:
            return False, None, pm
        lm = min(float(np.linalg.eigvalsh(g2 * Pv - mats[i].T @ Pv @ mats[i]).min()) for i in active)
        return (lm >= -1e-6), Pv, pm

    lo = lo_init
    hi = max(float(np.max(M.sum(axis=1))) for M in mats)
    # Outer cutting-plane loop
    P_final = None
    gamma_final = hi
    pm_final = 1.0
    pool_lmi_min = -1.0
    for cp_round in range(25):
        # First ensure hi is feasible on active
        ok_hi, P_hi, pm_hi = solve_active(hi)
        tries = 0
        while not ok_hi and tries < 8:
            hi *= 1.25
            ok_hi, P_hi, pm_hi = solve_active(hi)
            tries += 1
        assert ok_hi and P_hi is not None
        l_cur, h_cur = lo, hi
        best_P, best_pm = P_hi, pm_hi
        for _ in range(32):
            if h_cur - l_cur <= tol * max(1.0, h_cur):
                break
            mid = 0.5 * (l_cur + h_cur)
            ok, Pv, pm = solve_active(mid)
            if ok and Pv is not None:
                h_cur, best_P, best_pm = mid, Pv, pm
            else:
                l_cur = mid
        # Add small safety margin and check ALL matrices in pool!
        gc = h_cur * (1.0 + 1e-6)
        ok_c, P_c, pm_c = solve_active(gc)
        if not ok_c or P_c is None:
            gc, P_c, pm_c = h_cur, best_P, best_pm
        g2 = gc * gc
        viols = []
        min_lm = math.inf
        for i, M in enumerate(mats):
            lm = float(np.linalg.eigvalsh(g2 * P_c - M.T @ P_c @ M).min())
            if lm < min_lm:
                min_lm = lm
            if lm < -1e-6 and i not in active_set:
                viols.append((lm, i))
        P_final, gamma_final, pm_final, pool_lmi_min = P_c, gc, pm_c, min_lm
        if not viols:
            return {
                "feasible": True,
                "gamma_ub": float(gamma_final),
                "P": P_final.tolist(),
                "P_min_eig": float(pm_final),
                "pool_lmi_min_eig": float(pool_lmi_min),
                "n_active_cuts": len(active),
                "cp_rounds": cp_round + 1,
                "pool_size": n_tot,
            }
        # Add up to 12 worst violators and continue; lower bound lo = l_cur still valid!
        viols.sort(key=lambda x: x[0])
        for _, idx in viols[:12]:
            active.append(idx)
            active_set.add(idx)
        lo = max(lo, l_cur)
        hi = max(hi, gc * 1.05)

    # Fallback: certify upper bound using the final P_final directly via Rayleigh/max eig!
    max_ratio = 0.0
    for M in mats:
        # Generalized eigval max of M^T P M v = lam P v
        eig_sq = float(np.max(np.real(np.linalg.eigvals(np.linalg.solve(P_final, M.T @ P_final @ M)))))
        max_ratio = max(max_ratio, math.sqrt(max(0.0, eig_sq)))
    g_cert = max_ratio * (1.0 + 1e-6)
    pool_lm = min(float(np.linalg.eigvalsh((g_cert * g_cert) * P_final - M.T @ P_final @ M).min()) for M in mats)
    return {
        "feasible": True,
        "gamma_ub": float(g_cert),
        "P": P_final.tolist(),
        "P_min_eig": float(pm_final),
        "pool_lmi_min_eig": float(pool_lm),
        "n_active_cuts": len(active),
        "cp_rounds": 25,
        "pool_size": n_tot,
    }


def search_switching_words(
    mats_int: list[np.ndarray],
    max_exact_L3: int = 24,
    max_exact_L4: int = 10,
    beam_width: int = 80,
) -> dict:
    mats = [M.astype(np.float64) for M in mats_int]
    k = len(mats)
    rhos = [spec_rad(M) for M in mats]
    best1_idx = int(np.argmax(rhos))
    res = {
        "L1": {"rho": rhos[best1_idx], "word": [best1_idx]},
    }

    # Exact L=2 over ALL pairs in pool
    best2 = (0.0, [0, 0])
    partner_score = [0.0] * k
    for i in range(k):
        Mi = mats[i]
        for j in range(i, k):
            r = spec_rad(Mi @ mats[j]) ** 0.5
            if r > partner_score[i]:
                partner_score[i] = r
            if r > partner_score[j]:
                partner_score[j] = r
            if r > best2[0]:
                best2 = (r, [i, j])
    res["L2"] = {"rho": best2[0], "word": best2[1]}

    # Rank matrices by partner_score then rho, taking diverse top subsets for exact L=3,4
    order = sorted(range(k), key=lambda i: (partner_score[i], rhos[i], float(mats[i].sum())), reverse=True)
    # Deduplicate matrices with identical (rho, row_sums, col_sums) only up to preserving top L2 winners
    top_L3 = list(dict.fromkeys(best2[1] + order))[:min(max_exact_L3, k)]
    best3 = (0.0, [best1_idx] * 3)
    for a in range(len(top_L3)):
        ia = top_L3[a]
        Ma = mats[ia]
        for b in range(len(top_L3)):
            ib = top_L3[b]
            Mab = Ma @ mats[ib]
            for c in range(len(top_L3)):
                ic = top_L3[c]
                if ic < ia or (ib < ia):
                    continue
                r = spec_rad(Mab @ mats[ic]) ** (1.0 / 3.0)
                if r > best3[0]:
                    best3 = (r, [ia, ib, ic])
    res["L3_exact"] = {"rho": best3[0], "word": best3[1]}

    top_L4 = list(dict.fromkeys(best3[1] + best2[1] + order))[:min(max_exact_L4, k)]
    best4 = (0.0, [best1_idx] * 4)
    for a in range(len(top_L4)):
        ia = top_L4[a]
        Ma = mats[ia]
        for b in range(len(top_L4)):
            ib = top_L4[b]
            if ib < ia:
                continue
            Mab = Ma @ mats[ib]
            for c in range(len(top_L4)):
                ic = top_L4[c]
                if ic < ia:
                    continue
                Mabc = Mab @ mats[ic]
                for d in range(len(top_L4)):
                    id_ = top_L4[d]
                    if id_ < ia:
                        continue
                    r = spec_rad(Mabc @ mats[id_]) ** 0.25
                    if r > best4[0]:
                        best4 = (r, [ia, ib, ic, id_])
    res["L4_exact"] = {"rho": best4[0], "word": best4[1]}

    # Beam search across FULL pool up to L=6 (using Frobenius norm as fast prefix heuristic + exact rho!)
    beam_src = list(dict.fromkeys(best2[1] + best3[1] + order[:min(60, k)]))
    beam = [(float(np.linalg.norm(mats[i], "fro")), [i], mats[i]) for i in beam_src[:min(beam_width, len(beam_src))]]
    for L in (2, 3, 4, 5, 6):
        cands = []
        best_L = (0.0, [])
        for _, wd, P in beam:
            for j in beam_src:
                Pj = P @ mats[j]
                tr = float(np.trace(Pj))
                fn = float(np.linalg.norm(Pj, "fro"))
                # Prioritize high Frobenius + trace
                cands.append((fn + 0.5 * tr, wd + [j], Pj))
        cands.sort(key=lambda x: x[0], reverse=True)
        beam = cands[:beam_width]
        for _, wd, P in beam:
            r = spec_rad(P) ** (1.0 / L)
            if r > best_L[0]:
                best_L = (r, wd)
        # Also test exact spectral radius of repeating best shorter words
        res[f"L{L}_beam"] = {"rho": best_L[0], "word": best_L[1]}

    # Pick overall best per L
    res["best_L3"] = res["L3_exact"] if res["L3_exact"]["rho"] >= res["L3_beam"]["rho"] else res["L3_beam"]
    res["best_L4"] = res["L4_exact"] if res["L4_exact"]["rho"] >= res["L4_beam"]["rho"] else res["L4_beam"]
    return res


def check_composed_diagonal_0conflict(
    B_adj: np.ndarray,
    witness_triples: list[list[tuple[int, int, int]]],
    word: list[int],
) -> dict:
    """Expand closed walks u_0 -> u_1 -> ... -> u_{L-1} -> u_0 into explicit tuples in B^{boxtimes L}."""
    L = len(word)
    # Build lookup u -> list[(v, x)] for each matrix in word
    adj_maps = []
    for wi in word:
        mp: dict[int, list[tuple[int, int]]] = {}
        for u, v, x in witness_triples[wi]:
            mp.setdefault(u, []).append((v, x))
        adj_maps.append(mp)

    # Note: matrix product order is M_{w[0]} @ M_{w[1]} @ ... @ M_{w[L-1]},
    # so M_{w[L-1]} acts FIRST (u_0 -> u_1), ..., M_{w[0]} acts LAST (u_{L-1} -> u_0)!
    seq = list(reversed(adj_maps))
    max_fib = 0
    best_u0 = -1
    tot_diag = 0
    for u0 in range(5):
        paths: list[tuple[int, tuple[int, ...]]] = [(u0, ())]
        for mp in seq:
            nxt = []
            for cur_u, xs in paths:
                for nv, nx in mp.get(cur_u, ()):
                    nxt.append((nv, xs + (nx,)))
            paths = nxt
        fib = [xs for end_u, xs in paths if end_u == u0]
        tot_diag += len(fib)
        # Check exact 0 conflicts in B^{boxtimes L}
        assert len(fib) == len(set(fib)), "duplicate tuple in closed-walk fiber!"
        for i in range(len(fib)):
            a = fib[i]
            for j in range(i + 1, len(fib)):
                b = fib[j]
                all_cn = True
                for k in range(L):
                    if a[k] != b[k] and not B_adj[a[k], b[k]]:
                        all_cn = False
                        break
                assert not all_cn, f"conflict in B^{L} closed-walk fiber u0={u0}: {a} vs {b}"
        if len(fib) > max_fib:
            max_fib = len(fib)
            best_u0 = u0
    return {"L": L, "trace_diag_total": tot_diag, "max_fiber_IS_size": max_fib, "best_u0": best_u0, "conflicts": 0}


def build_milp_constraints_c5_c5bar_B(B_adj: np.ndarray) -> tuple[csc_matrix, np.ndarray]:
    nb = B_adj.shape[0]
    ch = maximal_cliques_bk(C5_ADJ)
    chb = maximal_cliques_bk(C5BAR_ADJ)
    cb = maximal_cliques_bk(B_adj)
    n_verts = 25 * nb
    rr, cc = [], []
    k = 0
    for K in ch:
        for Kp in chb:
            for Kb in cb:
                for u in K:
                    for v in Kp:
                        base = (u * 5 + v) * nb
                        for x in Kb:
                            rr.append(k)
                            cc.append(base + x)
                k += 1
    return csc_matrix((np.ones(len(rr)), (rr, cc)), shape=(k, n_verts)), np.ones(k)


def solve_milp_harvest(
    A_sp: csc_matrix,
    ub: np.ndarray,
    W: np.ndarray,
    nb: int,
    nbr_mask: list[int],
    time_limit: float = 5.0,
) -> tuple[list[tuple[int, int, int]], np.ndarray, bool]:
    n_verts = 25 * nb
    obj = np.zeros(n_verts, dtype=np.float64)
    for u in range(5):
        for v in range(5):
            obj[(u * 5 + v) * nb : (u * 5 + v + 1) * nb] = W[v, u]
    res = milp(
        c=-obj,
        integrality=np.ones(n_verts, dtype=int),
        bounds=Bounds(np.zeros(n_verts), np.ones(n_verts)),
        constraints=LinearConstraint(A_sp, -np.inf, ub),
        options={"presolve": True, "time_limit": time_limit},
    )
    if res.x is None:
        return [], np.zeros((5, 5), dtype=np.int64), False
    sol = np.flatnonzero(res.x > 0.5).tolist()
    assert verify_is_bitmask(nbr_mask, sol), "MILP returned conflicting IS!"
    trips = []
    M = np.zeros((5, 5), dtype=np.int64)
    for idx in sol:
        x = idx % nb
        uv = idx // nb
        v = uv % 5
        u = uv // 5
        trips.append((u, v, x))
        M[v, u] += 1
    return trips, M, (res.status == 0)


def bitmask_greedy_and_local_search(
    nbr_mask: list[int],
    W: np.ndarray,
    nb: int,
    rng: np.random.Generator,
    restarts: int = 3,
) -> tuple[list[tuple[int, int, int]], np.ndarray]:
    """Fast randomized greedy + 1-to-2 swap local search using pure Python int bitmasks."""
    n_verts = 25 * nb
    weights = [float(W[(i // nb) % 5, (i // nb) // 5]) for i in range(n_verts)]
    best_score = -1.0
    best_set: list[int] = []

    for _ in range(restarts):
        # Jitter weights for diversity
        jitter = rng.uniform(0.85, 1.15, size=n_verts)
        order = sorted(range(n_verts), key=lambda i: weights[i] * jitter[i], reverse=True)
        forb = 0
        chosen: list[int] = []
        chosen_mask = 0
        for i in order:
            if not ((forb >> i) & 1) and weights[i] > 0.0:
                chosen.append(i)
                chosen_mask |= (1 << i)
                forb |= nbr_mask[i] | (1 << i)

        # Fill any leftover maximal vertices (even weight 0 doesn't hurt? Only positive!)
        # 1-swap improvement: try dropping one chosen vertex u and greedily adding compatible free verts
        improved = True
        rounds = 0
        while improved and rounds < 30:
            improved = False
            rounds += 1
            for ci in list(chosen):
                rem_mask = chosen_mask & ~(1 << ci)
                rem_forb = 0
                tmp = rem_mask
                while tmp:
                    lsb = tmp & -tmp
                    vi = lsb.bit_length() - 1
                    rem_forb |= nbr_mask[vi] | lsb
                    tmp ^= lsb
                # Free candidates that were blocked ONLY by ci
                cand_mask = (nbr_mask[ci]) & ~rem_forb
                if not cand_mask:
                    continue
                cands = []
                while cand_mask:
                    lsb = cand_mask & -cand_mask
                    vi = lsb.bit_length() - 1
                    if weights[vi] > 0.0:
                        cands.append(vi)
                    cand_mask ^= lsb
                if not cands:
                    continue
                cands.sort(key=lambda idx: weights[idx], reverse=True)
                added: list[int] = []
                add_forb = 0
                gain = -weights[ci]
                for vi in cands:
                    if not ((add_forb >> vi) & 1):
                        added.append(vi)
                        add_forb |= nbr_mask[vi] | (1 << vi)
                        gain += weights[vi]
                if gain > 1e-9:
                    chosen.remove(ci)
                    chosen_mask = rem_mask
                    for vi in added:
                        chosen.append(vi)
                        chosen_mask |= (1 << vi)
                    improved = True
                    break

        sc = sum(weights[i] for i in chosen)
        if sc > best_score:
            best_score = sc
            best_set = chosen

    assert verify_is_bitmask(nbr_mask, best_set), "bitmask LS returned conflicting IS!"
    trips = []
    M = np.zeros((5, 5), dtype=np.int64)
    for idx in best_set:
        x = idx % nb
        uv = idx // nb
        v = uv % 5
        u = uv // 5
        trips.append((u, v, x))
        M[v, u] += 1
    return trips, M


def run_small_milp_family(
    name: str,
    B_adj: np.ndarray,
    extra_queries: int,
    rng: np.random.Generator,
) -> dict:
    t0 = time.perf_counter()
    nb = B_adj.shape[0]
    nbr_mask = build_c5_c5bar_B_bitmasks(B_adj)
    A_sp, ub = build_milp_constraints_c5_c5bar_B(B_adj)

    queries: list[tuple[str, np.ndarray]] = [
        ("uniform", np.ones((5, 5))),
        ("diag_I", np.eye(5) * 3.0 + 0.1),
        ("shift_1", np.roll(np.eye(5), 1, axis=0) * 3.0 + 0.1),
        ("shift_2", np.roll(np.eye(5), 2, axis=0) * 3.0 + 0.1),
        ("antidiag", np.fliplr(np.eye(5)) * 3.0 + 0.1),
    ]
    for i in range(extra_queries // 2):
        a = np.exp(rng.uniform(-2.0, 2.0, size=5))
        b = np.exp(rng.uniform(-2.0, 2.0, size=5))
        queries.append((f"r1_{i}", np.outer(a, b)))
    for i in range(extra_queries - extra_queries // 2):
        W = rng.uniform(0.0, 1.0, size=(5, 5)) ** 2
        queries.append((f"rand_{i}", W))

    base_map: dict[tuple[int, ...], tuple[str, list[tuple[int, int, int]], np.ndarray]] = {}
    n_opt = 0
    for qname, W in queries:
        trips, M, ok = solve_milp_harvest(A_sp, ub, W, nb, nbr_mask, time_limit=5.0)
        if ok:
            n_opt += 1
        key = tuple(M.ravel().tolist())
        if key not in base_map and len(trips) > 0:
            base_map[key] = (qname, trips, M)

    # Iterative twisted-Gram / product-gradient queries to specifically hunt non-Perron cycles!
    for it in range(15 if nb == 7 else 6):
        pool_now = sym_close_d5_twisted(list(base_map.values()), nbr_mask, nb)
        mats_now = [t[1] for t in pool_now]
        # Find current best L=2 pair and target its transpose + twisted transpose + random blends!
        best_r = 0.0
        best_pair = (0, 0)
        for i in range(len(mats_now)):
            for j in range(i, len(mats_now)):
                r = spec_rad(mats_now[i].astype(float) @ mats_now[j].astype(float)) ** 0.5
                if r > best_r:
                    best_r, best_pair = r, (i, j)
        Ma, Mb = mats_now[best_pair[0]].astype(float), mats_now[best_pair[1]].astype(float)
        if it % 3 == 0:
            W = (Ma @ Mb).T + 0.05 * rng.uniform(0.0, 1.0, size=(5, 5))
        elif it % 3 == 1:
            W = P3 @ Ma @ P3_INV + 0.1 * rng.uniform(0.0, 1.0, size=(5, 5))
        else:
            # Target entries orthogonal to Perron vector
            u_r = np.exp(rng.uniform(-1.5, 1.5, size=5))
            v_r = np.exp(rng.uniform(-1.5, 1.5, size=5))
            W = np.outer(u_r, v_r) + 0.3 * (Mb.T)
        trips, M, ok = solve_milp_harvest(A_sp, ub, W, nb, nbr_mask, time_limit=5.0)
        if ok:
            n_opt += 1
        key = tuple(M.ravel().tolist())
        if key not in base_map and len(trips) > 0:
            base_map[key] = (f"iter_{it}", trips, M)

    pool = sym_close_d5_twisted(list(base_map.values()), nbr_mask, nb)
    labels = [t[0] for t in pool]
    mats = [t[1] for t in pool]
    trips_all = [t[2] for t in pool]

    sw = search_switching_words(mats, max_exact_L3=24, max_exact_L4=10, beam_width=80)
    # Check 0-conflict closed-walk expansion for L2, best_L3, best_L4
    exp_checks = {}
    for key in ("L2", "best_L3", "best_L4"):
        exp_checks[key] = check_composed_diagonal_0conflict(B_adj, trips_all, sw[key]["word"])

    lo_lyap = max(sw["L1"]["rho"], sw["L2"]["rho"], sw["best_L3"]["rho"], sw["best_L4"]["rho"])
    lyap = cutting_plane_lyapunov_ub(mats, lo_init=lo_lyap)

    # Save ALL matrices in pool (compact 5x5 ints!) for full verifier Lyapunov replay,
    # plus full witness triples for all matrices appearing in winning words (+ top 6).
    win_idxs = sorted(set(sw["L1"]["word"] + sw["L2"]["word"] + sw["best_L3"]["word"] + sw["best_L4"]["word"] + list(range(min(6, len(pool))))))
    saved_wits = [
        {"pool_idx": i, "label": labels[i], "rho": spec_rad(mats[i]), "M": mats[i].tolist(), "triples": [list(t) for t in trips_all[i]]}
        for i in win_idxs
    ]
    elapsed = time.perf_counter() - t0
    print(
        f"[{name}] base={len(base_map)} (opt={n_opt}) | pool(D5+tw)={len(pool)} | "
        f"L1={sw['L1']['rho']:.6f} | L2={sw['L2']['rho']:.6f} | L3={sw['best_L3']['rho']:.6f} | "
        f"L4={sw['best_L4']['rho']:.6f} | L5b={sw['L5_beam']['rho']:.6f} | L6b={sw['L6_beam']['rho']:.6f} | "
        f"lyap_ub={lyap['gamma_ub']:.6f} (cuts={lyap['n_active_cuts']}, rounds={lyap['cp_rounds']}) | {elapsed:.2f}s",
        flush=True,
    )
    return {
        "name": name,
        "nb": nb,
        "n_base_distinct": len(base_map),
        "n_milp_optimal": n_opt,
        "n_pool_d5_tw": len(pool),
        "switching": sw,
        "closed_walk_checks": exp_checks,
        "lyapunov_ub": lyap,
        "pool_labels": labels,
        "pool_matrices": [M.tolist() for M in mats],
        "saved_witnesses": saved_wits,
        "elapsed_sec": round(elapsed, 3),
    }


def run_qh_family(qh_adj: np.ndarray, rng: np.random.Generator) -> dict:
    t0 = time.perf_counter()
    nb = 49
    nbr_mask = build_c5_c5bar_B_bitmasks(qh_adj)
    cliques_qh = maximal_cliques_bk(qh_adj)
    print(f"[Q_H] |V|=49, deg={int(qh_adj[0].sum())}, max_cliques={len(cliques_qh)}", flush=True)

    base_map: dict[tuple[int, ...], tuple[str, list[tuple[int, int, int]], np.ndarray]] = {}
    n_milp_opt = 0
    n_milp_sub = 0

    # 1. Exact MILP with tight time limit if clique cover is compact
    use_milp = (len(cliques_qh) <= 200)
    if use_milp:
        A_sp, ub = build_milp_constraints_c5_c5bar_B(qh_adj)
        milp_qs = [
            ("milp_unif", np.ones((5, 5))),
            ("milp_diag", np.eye(5) * 4.0 + 0.1),
            ("milp_s1", np.roll(np.eye(5), 1, axis=0) * 4.0 + 0.1),
            ("milp_s2", np.roll(np.eye(5), 2, axis=0) * 4.0 + 0.1),
        ]
        for i in range(4):
            a = np.exp(rng.uniform(-1.5, 1.5, size=5))
            b = np.exp(rng.uniform(-1.5, 1.5, size=5))
            milp_qs.append((f"milp_r1_{i}", np.outer(a, b)))
        for qname, W in milp_qs:
            trips, M, ok = solve_milp_harvest(A_sp, ub, W, nb, nbr_mask, time_limit=1.5)
            if ok:
                n_milp_opt += 1
            else:
                n_milp_sub += 1
            key = tuple(M.ravel().tolist())
            if key not in base_map and len(trips) > 0:
                base_map[key] = (qname, trips, M)

    # 2. Fast pure-bitmask greedy + 1-swap local search (45 diverse objectives incl. twisted-Gram!)
    ls_qs: list[tuple[str, np.ndarray]] = [
        ("ls_unif", np.ones((5, 5))),
        ("ls_diag", np.eye(5) * 4.0 + 0.2),
        ("ls_s1", np.roll(np.eye(5), 1, axis=0) * 4.0 + 0.2),
        ("ls_s2", np.roll(np.eye(5), 2, axis=0) * 4.0 + 0.2),
        ("ls_anti", np.fliplr(np.eye(5)) * 4.0 + 0.2),
    ]
    for i in range(15):
        a = np.exp(rng.uniform(-2.0, 2.0, size=5))
        b = np.exp(rng.uniform(-2.0, 2.0, size=5))
        ls_qs.append((f"ls_r1_{i}", np.outer(a, b)))
    for i in range(15):
        W = rng.uniform(0.0, 1.0, size=(5, 5)) ** 2
        ls_qs.append((f"ls_rand_{i}", W))
    for qname, W in ls_qs:
        trips, M = bitmask_greedy_and_local_search(nbr_mask, W, nb, rng, restarts=3)
        key = tuple(M.ravel().tolist())
        if key not in base_map and len(trips) > 0:
            base_map[key] = (qname, trips, M)

    # 10 twisted-Gram adaptive rounds targeting best L=2 jump!
    for it in range(10):
        pool_now = sym_close_d5_twisted(list(base_map.values()), nbr_mask, nb)
        mats_now = [t[1] for t in pool_now]
        best_r = 0.0
        best_pair = (0, 0)
        for i in range(len(mats_now)):
            for j in range(i, len(mats_now)):
                r = spec_rad(mats_now[i].astype(float) @ mats_now[j].astype(float)) ** 0.5
                if r > best_r:
                    best_r, best_pair = r, (i, j)
        Ma, Mb = mats_now[best_pair[0]].astype(float), mats_now[best_pair[1]].astype(float)
        if it % 2 == 0:
            W = P3 @ Ma @ P3_INV + 0.2 * rng.uniform(0.0, 1.0, size=(5, 5))
        else:
            W = (Ma @ Mb).T + 0.2 * rng.uniform(0.0, 1.0, size=(5, 5))
        trips, M = bitmask_greedy_and_local_search(nbr_mask, W, nb, rng, restarts=4)
        key = tuple(M.ravel().tolist())
        if key not in base_map and len(trips) > 0:
            base_map[key] = (f"ls_tw_{it}", trips, M)

    pool = sym_close_d5_twisted(list(base_map.values()), nbr_mask, nb)
    labels = [t[0] for t in pool]
    mats = [t[1] for t in pool]
    trips_all = [t[2] for t in pool]

    sw = search_switching_words(mats, max_exact_L3=16, max_exact_L4=6, beam_width=60)
    exp_checks = {
        "L2": check_composed_diagonal_0conflict(qh_adj, trips_all, sw["L2"]["word"]),
        "best_L3": check_composed_diagonal_0conflict(qh_adj, trips_all, sw["best_L3"]["word"]),
    }
    lo_lyap = max(sw["L1"]["rho"], sw["L2"]["rho"], sw["best_L3"]["rho"])
    lyap = cutting_plane_lyapunov_ub(mats, lo_init=lo_lyap)

    win_idxs = sorted(set(sw["L1"]["word"] + sw["L2"]["word"] + sw["best_L3"]["word"] + list(range(min(6, len(pool))))))
    saved_wits = [
        {"pool_idx": i, "label": labels[i], "rho": spec_rad(mats[i]), "M": mats[i].tolist(), "triples": [list(t) for t in trips_all[i]]}
        for i in win_idxs
    ]
    elapsed = time.perf_counter() - t0
    best_qh = max(sw["L1"]["rho"], sw["L2"]["rho"], sw["best_L3"]["rho"])
    c7_eq = (7.0 * best_qh) ** (1.0 / 3.0)
    print(
        f"[C5_C5bar_QH] use_milp={use_milp} (opt={n_milp_opt}, sub={n_milp_sub}) | "
        f"base={len(base_map)} | pool(D5+tw)={len(pool)} | L1={sw['L1']['rho']:.6f} | "
        f"L2={sw['L2']['rho']:.6f} | L3={sw['best_L3']['rho']:.6f} | lyap_ub={lyap['gamma_ub']:.6f} | "
        f"implied_C7={c7_eq:.6f} | {elapsed:.2f}s",
        flush=True,
    )
    return {
        "name": "C5_C5bar_QH",
        "nb": nb,
        "n_cliques_QH": len(cliques_qh),
        "use_milp": use_milp,
        "n_milp_optimal": n_milp_opt,
        "n_milp_suboptimal": n_milp_sub,
        "n_base_distinct": len(base_map),
        "n_pool_d5_tw": len(pool),
        "switching": sw,
        "closed_walk_checks": exp_checks,
        "implied_C7_rate": c7_eq,
        "lyapunov_ub": lyap,
        "pool_labels": labels,
        "pool_matrices": [M.tolist() for M in mats],
        "saved_witnesses": saved_wits,
        "elapsed_sec": round(elapsed, 3),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261223)

    c5_adj = build_cycle(5)
    c7_adj = build_cycle(7)
    qh_adj = build_QH()
    alpha_qh = exact_alpha_milp(qh_adj)
    th_qh = solve_lovasz_theta(qh_adj)
    assert alpha_qh == 4, f"expected alpha(Q_H)=4, got {alpha_qh}"
    assert abs(th_qh - THETA_QH) < 1e-7, f"theta(Q_H) mismatch: {th_qh} vs {THETA_QH}"
    print(f"[OK] Q_H verified: deg={int(qh_adj[0].sum())}, alpha={alpha_qh}, vartheta={th_qh:.8f}")

    # Part A: Calibration control B = C_5
    res_c5 = run_small_milp_family("C5_C5bar_C5", c5_adj, extra_queries=20, rng=rng)
    assert res_c5["switching"]["L2"]["rho"] <= THETA_C5 + 1e-9
    assert res_c5["switching"]["best_L3"]["rho"] <= THETA_C5 + 1e-9
    assert res_c5["switching"]["best_L4"]["rho"] <= THETA_C5 + 1e-9
    assert res_c5["lyapunov_ub"]["gamma_ub"] >= THETA_C5 - 1e-6

    # Part B: Enriched G_{C5} = C_5 ⊠ C_5bar ⊠ C_7
    res_gc5 = run_small_milp_family("G_C5", c7_adj, extra_queries=30, rng=rng)

    # Part C: Quotient lift C_5 ⊠ C_5bar ⊠ Q_H
    res_qh = run_qh_family(qh_adj, rng=rng)

    # Check if anything beat C24A_RECORD
    best_gc5 = max(res_gc5["switching"][k]["rho"] for k in ("L1", "L2", "best_L3", "best_L4", "L5_beam", "L6_beam"))
    any_beat = (best_gc5 > C24A_RECORD) or (res_qh["implied_C7_rate"] > C24A_RECORD)

    elapsed = time.perf_counter() - t0
    payload = {
        "elapsed_sec": round(elapsed, 3),
        "theta_C5": THETA_C5,
        "theta_C7": THETA_C7,
        "theta_QH": THETA_QH,
        "c24a_record": C24A_RECORD,
        "c24a_QH_equiv": C24A_QH_EQUIV,
        "any_beat_c24a": bool(any_beat),
        "QH_meta": {"deg": int(qh_adj[0].sum()), "alpha": alpha_qh, "vartheta": th_qh},
        "C5_control": res_c5,
        "G_C5": res_gc5,
        "C5_C5bar_QH": res_qh,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(f"[DONE] Wrote {OUT_PATH} in {elapsed:.2f}s | any_beat_c24a={any_beat}")


if __name__ == "__main__":
    main()
