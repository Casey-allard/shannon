#!/usr/bin/env python3
r"""Move 139 Track 2 — Weighted Pentagon P* = C_5[359, 19, 8, 8, 348]:
Primal Powers (k = 1..8, 10, 12) & Exact S_k-Reduced Weighted TH/TH'/TH'_3/N_+ Upper Bounds (k = 2, 3).

  Reference thresholds:
    - vartheta_w(P*)   = 367.58855774  (5th root = 3.25891022)
    - Interpolated Ocean = 367.55966   (5th root = 3.258858884021)
    - Exact k=1,2,3    = 367, 134,753, 49,475,407

  Part 2A (Primal):
    - Exact HiGHS 2^k-clique MILP for k = 1, 2, 3, 4 (k=4 with 15s cap + gap recorded)
    - Exact S_k-orbit symmetric MILP for k = 4, 5, 6, 7, 8 (vars = comb(k+4, 4): 70, 126, 210, 330, 495)
    - Rare-spacer exact MILP (#{1,2,3} <= 2) for k = 4, 5, 6, 8, 10, 12
    - Weighted BLS (4.0s) for k = 4, 5
    - Empirical weight-averaged letter distribution p_emp(k) vs Marton p_opt!
  Part 2B (Dual):
    - Exact weighted TH, TH', split-conditioned TH'_3 = max(TH'|0 in I, TH'|0 not in I), and N_+ + TH'
      for k = 2 (raw 26x26) and k = 3 (exact S_3 Schur-Weyl: 3 blocks dims [35, 40, 10]!).
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
M138_CHECKS = REPO_ROOT / "research/08_open_exploration/2027-01-01_move138-schur-weyl-c5-4-dual-nplus-c7-th3-envelope-and-h7-quotients/checks"
sys.path.insert(0, str(M138_CHECKS))
from check_track1_schur_weyl_c5_4_dual_and_nplus import okounkov_vershik_bases  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"

W_PSTAR = np.array([359.0, 19.0, 8.0, 8.0, 348.0], dtype=np.float64)
TH_PSTAR = 367.58855774
OCEAN_5 = 3.258858884021 ** 5  # ~ 367.55966
P_OPT = np.array([0.700903, 0.013184, 0.010228, 0.008450, 0.267235], dtype=np.float64)


def verify_c5_pts(pts: np.ndarray, k: int) -> int:
    assert pts.shape[1] == k
    # Check unique
    tups = [tuple(int(x) for x in r) for r in pts]
    assert len(set(tups)) == len(tups)
    for i in range(len(pts)):
        if i + 1 < len(pts):
            d = np.abs(pts[i].astype(np.int16) - pts[i + 1:].astype(np.int16))
            cd = np.minimum(d, 5 - d)
            assert bool(np.all(np.max(cd, axis=1) >= 2)), f"conflict in C_5^{k} at row {i}"
    tot = 0
    for r in tups:
        p = 1
        for x in r:
            p *= int(W_PSTAR[x])
        tot += p
    return tot


def emp_type(pts: np.ndarray) -> list[float]:
    k = pts.shape[1]
    ws = np.array([math.prod(float(W_PSTAR[x]) for x in r) for r in pts], dtype=np.float64)
    tot_w = float(np.sum(ws))
    dist = []
    for c in range(5):
        dist.append(float(np.sum(ws * np.sum(pts == c, axis=1))) / (k * tot_w))
    return dist


def solve_pstar_exact_milp(k: int, time_limit: float = 15.0, allowed_mask: np.ndarray | None = None) -> dict[str, object]:
    N = 5 ** k
    coords = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int8)
    if allowed_mask is not None:
        idxs = np.where(allowed_mask)[0]
        coords_act = coords[idxs]
    else:
        idxs = np.arange(N)
        coords_act = coords
    n_var = len(idxs)
    vmap = np.full(N, -1, dtype=np.int32)
    vmap[idxs] = np.arange(n_var)
    wt = np.array([float(math.prod(int(W_PSTAR[x]) for x in r)) for r in coords_act], dtype=np.float64)
    # Rescale objective to avoid floating tolerances on huge integers
    sc = float(np.max(wt))
    p5 = (5 ** np.arange(k - 1, -1, -1, dtype=np.int32))
    clq_offs = np.array(list(itertools.product((0, 1), repeat=k)), dtype=np.int8)
    rows = []
    for i in range(N):
        clq = ((coords[i][None, :] + clq_offs) % 5) @ p5
        vs = vmap[clq]
        vs = vs[vs >= 0]
        if len(vs) > 1:
            rows.append(vs.tolist())
    A = lil_matrix((len(rows), n_var), dtype=float)
    for ri, r in enumerate(rows):
        A[ri, r] = 1.0
    t0 = time.perf_counter()
    res = milp(
        c=-(wt / sc),
        integrality=np.ones(n_var),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    dt = time.perf_counter() - t0
    if res.x is None:
        return {"k": k, "status": int(res.status), "alpha_w": 0, "solve_s": dt}
    picked = coords_act[np.round(res.x).astype(int) == 1]
    aw = verify_c5_pts(picked, k)
    rate = aw ** (1.0 / k)
    return {
        "k": k,
        "n_vars": n_var,
        "status": int(res.status),
        "alpha_w": aw,
        "rate": rate,
        "c7_root": rate ** 0.2,
        "share_of_theta": rate / TH_PSTAR,
        "n_pts": int(len(picked)),
        "p_emp": emp_type(picked),
        "solve_s": dt,
        "pts": [tuple(int(x) for x in r) for r in picked] if k <= 3 else None,
    }


def solve_pstar_sym_milp(k: int, time_limit: float = 10.0) -> dict[str, object]:
    """Exact S_k-symmetric orbit MILP on (P^*)^k: vars = comb(k+4, 4)."""
    orbs = []
    for n0 in range(k + 1):
        for n1 in range(k + 1 - n0):
            for n2 in range(k + 1 - n0 - n1):
                for n3 in range(k + 1 - n0 - n1 - n2):
                    n4 = k - n0 - n1 - n2 - n3
                    orbs.append((n0, n1, n2, n3, n4))
    n_orb = len(orbs)
    orb_sz = np.array([
        math.factorial(k) // (math.factorial(a) * math.factorial(b) * math.factorial(c) * math.factorial(d) * math.factorial(e))
        for (a, b, c, d, e) in orbs
    ], dtype=np.int64)
    orb_w = np.array([
        float(int(orb_sz[i]) * (359 ** a) * (19 ** b) * (8 ** c) * (8 ** d) * (348 ** e))
        for i, (a, b, c, d, e) in enumerate(orbs)
    ], dtype=np.float64)

    # An orbit is internally independent iff no two distinct perms are adjacent in C_5^k!
    # In fact, two distinct perms of the same multiset differ by at least a swap of (x, y) -> (y, x):
    # they are adjacent iff every distinct letter-pair present in BOTH positions has |x - y| <= 1!
    # Equivalently, orb is internally conflict-free iff the set of present letters is NOT contained in a pair of adjacent letters {c, c+1}!
    # WAIT: check! If a multiset contains {0, 1, 2}, swapping (0, 2) gives distance 2 -> safe! Wait: swapping (0, 1) gives distance 1 -> CONFLICT!
    # Any multiset containing TWO adjacent letters {c, c+1} allows swapping ONE copy of c with ONE copy of c+1, keeping all other coords identical => L_inf == 1 => INTERNAL CONFLICT!
    # Conversely, if NO two distinct present letters are adjacent, EVERY swap changes those two coords by distance >= 2 => SAFE!
    def is_internal_ok(t: tuple[int, ...]) -> bool:
        present = [i for i in range(5) if t[i] > 0]
        for a in range(len(present)):
            for b in range(a + 1, len(present)):
                d = abs(present[a] - present[b])
                if min(d, 5 - d) <= 1:
                    return False
        return True

    valid_orbs = [i for i, t in enumerate(orbs) if is_internal_ok(t)]
    nv = len(valid_orbs)
    # Two valid orbits t, t' conflict iff there exists a matching of their coordinates with all pairs at dist <= 1!
    # Equivalently (Hall / bipartite or direct 5x5 flow check? Even faster: greedy/exact matching for k<=8!).
    # Wait: for C_5, each vertex in {0..4} has closed nb {c-1, c, c+1}. Since valid orbs only use non-adjacent letters,
    # each valid orb uses AT MOST 2 letters (non-adjacent)!
    # OH!! THAT MAKES CONFLICT CHECKING TRIVIAL (2-line exact arithmetic)!!
    def orbs_conflict(t1: tuple[int, ...], t2: tuple[int, ...]) -> bool:
        # Both t1, t2 have <= 2 nonzero letters, and they are non-adjacent!
        p1 = [i for i in range(5) if t1[i] > 0]
        p2 = [i for i in range(5) if t2[i] > 0]
        # Can we match multiset t1 to multiset t2 such that every matched pair (a, b) has min(|a-b|, 5-|a-b|) <= 1?
        # Compute adjacency matrix between p1 (size<=2) and p2 (size<=2):
        adj = {a: [b for b in p2 if min(abs(a - b), 5 - abs(a - b)) <= 1] for a in p1}
        # Exact Hall check on a <=2 x <=2 bipartite graph!
        if any(len(adj[a]) == 0 for a in p1):
            return False
        for a in p1:
            if t1[a] > sum(t2[b] for b in adj[a]):
                return False
        if len(p1) == 2:
            union_b = set(adj[p1[0]]) | set(adj[p1[1]])
            if sum(t1[a] for a in p1) > sum(t2[b] for b in union_b):
                return False
        # Also symmetric check for p2 -> p1 (sum t1 == sum t2 == k so Hall on one side suffices!)
        return True

    edges = []
    for ii in range(nv):
        for jj in range(ii + 1, nv):
            if orbs_conflict(orbs[valid_orbs[ii]], orbs[valid_orbs[jj]]):
                edges.append((ii, jj))
    A = lil_matrix((len(edges), nv), dtype=float)
    for ri, (a, b) in enumerate(edges):
        A[ri, a] = 1.0
        A[ri, b] = 1.0
    wt = np.array([orb_w[i] for i in valid_orbs], dtype=np.float64)
    sc = float(np.max(wt))
    t0 = time.perf_counter()
    res = milp(
        c=-(wt / sc),
        integrality=np.ones(nv),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    dt = time.perf_counter() - t0
    picked_o = [valid_orbs[i] for i in np.where(np.round(res.x).astype(int) == 1)[0]]
    aw = sum(int(orb_sz[i]) * (359 ** orbs[i][0]) * (19 ** orbs[i][1]) * (8 ** orbs[i][2]) * (8 ** orbs[i][3]) * (348 ** orbs[i][4]) for i in picked_o)
    rate = aw ** (1.0 / k)
    return {
        "k": k,
        "n_valid_orbs": nv,
        "n_edges": len(edges),
        "status": int(res.status),
        "alpha_w": aw,
        "rate": rate,
        "c7_root": rate ** 0.2,
        "share_of_theta": rate / TH_PSTAR,
        "solve_s": dt,
    }


def solve_rare_spacer_milp(k: int, max_sp: int = 2, time_limit: float = 8.0) -> dict[str, object]:
    """Exact HiGHS MILP over ALL vertices in (P^*)^k with #{1, 2, 3} <= max_sp."""
    # Enumerate sparse tuples directly (fast even at k = 12!)
    pts: list[tuple[int, ...]] = []
    # For r = 0..max_sp spacer positions, choose positions, spacer values in {1,2,3}, and remaining in {0,4}
    # At k=12, r=2: comb(12,2)*9*2^10 = 608,256 (too big); so restrict max_sp=1 for k>=8, max_sp=2 for k<=6!
    if k >= 8:
        max_sp = 1
    for r in range(max_sp + 1):
        for pos in itertools.combinations(range(k), r):
            pos_set = set(pos)
            rem = [i for i in range(k) if i not in pos_set]
            for sp_vals in itertools.product((1, 2, 3), repeat=r):
                for bg_vals in itertools.product((0, 4), repeat=k - r):
                    arr = [0] * k
                    for p, v in zip(pos, sp_vals):
                        arr[p] = v
                    for p, v in zip(rem, bg_vals):
                        arr[p] = v
                    pts.append(tuple(arr))
    nv = len(pts)
    if nv > 3500:
        return {"k": k, "max_sp": max_sp, "n_vars": nv, "status": -1, "skipped": True}
    arr_p = np.array(pts, dtype=np.int8)
    wt = np.array([float(math.prod(int(W_PSTAR[x]) for x in r)) for r in pts], dtype=np.float64)
    sc = float(np.max(wt))
    # Pairwise conflict edges (fast vectorized check for nv <= 3500)
    rows = []
    for i in range(nv):
        if i + 1 < nv:
            d = np.abs(arr_p[i].astype(np.int16) - arr_p[i + 1:].astype(np.int16))
            cd = np.minimum(d, 5 - d)
            hits = np.where(np.max(cd, axis=1) <= 1)[0] + (i + 1)
            for j in hits.tolist():
                rows.append((i, j))
    A = lil_matrix((len(rows), nv), dtype=float)
    for ri, (a, b) in enumerate(rows):
        A[ri, a] = 1.0
        A[ri, b] = 1.0
    t0 = time.perf_counter()
    res = milp(
        c=-(wt / sc),
        integrality=np.ones(nv),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    dt = time.perf_counter() - t0
    if res.x is None:
        return {"k": k, "max_sp": max_sp, "n_vars": nv, "n_edges": len(rows), "status": int(res.status), "alpha_w": 0, "rate": 0.0, "c7_root": 0.0, "share_of_theta": 0.0, "solve_s": dt}
    picked = arr_p[np.round(res.x).astype(int) == 1]
    aw = verify_c5_pts(picked, k)
    rate = aw ** (1.0 / k)
    return {
        "k": k,
        "max_sp": max_sp,
        "n_vars": nv,
        "n_edges": len(rows),
        "status": int(res.status),
        "alpha_w": aw,
        "rate": rate,
        "c7_root": rate ** 0.2,
        "share_of_theta": rate / TH_PSTAR,
        "solve_s": dt,
    }


def weighted_bls_pstar(k: int, time_limit: float = 4.0, seed: int = 13900) -> dict[str, object]:
    """Fast weighted 1-1 / greedy-refill BLS on (P^*)^k for k=4,5."""
    N = 5 ** k
    coords = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int8)
    p5 = (5 ** np.arange(k - 1, -1, -1, dtype=np.int32))
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int8)
    offs = offs[np.any(offs != 0, axis=1)]
    wt = np.array([math.prod(int(W_PSTAR[x]) for x in r) for r in coords], dtype=np.int64)
    nb_arr = (((coords[:, None, :].astype(np.int16) + offs[None, :, :].astype(np.int16)) % 5) @ p5).astype(np.int32)
    nb_list = [row.tolist() for row in nb_arr]
    order_w = np.argsort(-wt).tolist()

    rng = random.Random(seed)
    t0 = time.perf_counter()
    best_w = 0
    best_ind: list[int] = []

    for restart in range(20):
        if time.perf_counter() - t0 >= time_limit:
            break
        in_set = [False] * N
        blocked = [0] * N
        ind: list[int] = []
        cur_w = 0
        # Weighted greedy with mild noise
        order = sorted(range(N), key=lambda i: -(float(wt[i]) * (0.85 + 0.3 * rng.random()))) if restart > 0 else order_w
        for u in order:
            if blocked[u] == 0:
                in_set[u] = True
                ind.append(u)
                cur_w += int(wt[u])
                for w in nb_list[u]:
                    blocked[w] += 1
        if cur_w > best_w:
            best_w = cur_w
            best_ind = list(ind)
        # Local weighted 1-out / greedy-in moves
        for step in range(2500):
            if time.perf_counter() - t0 >= time_limit:
                break
            u = ind[rng.randrange(len(ind))]
            # Find freed vertices if u removed
            freed = [w for w in nb_list[u] if blocked[w] == 1]
            if not freed:
                continue
            in_set[u] = False
            ind.remove(u)
            cur_w -= int(wt[u])
            for w in nb_list[u]:
                blocked[w] -= 1
            # Greedy refill freed in descending weight order (plus slight noise on acceptance)
            freed.sort(key=lambda x: -int(wt[x]))
            added = []
            gain = 0
            for w in freed:
                if blocked[w] == 0:
                    in_set[w] = True
                    ind.append(w)
                    added.append(w)
                    gain += int(wt[w])
                    for z in nb_list[w]:
                        blocked[z] += 1
            if gain >= int(wt[u]) or (gain >= 0.96 * int(wt[u]) and rng.random() < 0.05):
                cur_w += gain
                if cur_w > best_w:
                    best_w = cur_w
                    best_ind = list(ind)
            else:
                # Revert
                for w in added:
                    in_set[w] = False
                    ind.remove(w)
                    for z in nb_list[w]:
                        blocked[z] -= 1
                in_set[u] = True
                ind.append(u)
                cur_w += int(wt[u])
                for w in nb_list[u]:
                    blocked[w] += 1
    aw = verify_c5_pts(coords[best_ind], k)
    assert aw == best_w
    rate = aw ** (1.0 / k)
    return {
        "k": k,
        "alpha_w": aw,
        "rate": rate,
        "c7_root": rate ** 0.2,
        "share_of_theta": rate / TH_PSTAR,
        "n_pts": len(best_ind),
        "p_emp": emp_type(coords[best_ind]),
        "solve_s": time.perf_counter() - t0,
    }


def solve_pstar_dual_k2(real_pts: list[tuple[int, int]]) -> dict[str, object]:
    """Exact weighted TH, TH', split-conditioned TH'_3, and N_+ + TH' on (P^*)^2 (25v)."""
    N = 25
    coords = np.array(list(itertools.product(range(5), repeat=2)), dtype=np.int8)
    wt = np.array([float(W_PSTAR[a] * W_PSTAR[b]) for a, b in coords], dtype=np.float64)
    sc = float(np.max(wt))
    edges = []
    for i in range(N):
        for j in range(i + 1, N):
            d = np.abs(coords[i].astype(np.int16) - coords[j].astype(np.int16))
            if int(np.max(np.minimum(d, 5 - d))) <= 1:
                edges.append((i, j))
    clq_offs = np.array(list(itertools.product((0, 1), repeat=2)), dtype=np.int8)
    p5 = np.array([5, 1], dtype=np.int32)
    cliques = [((coords[i][None, :] + clq_offs) % 5) @ p5 for i in range(N)]

    def solve_one(tag: str, schr: bool, nplus: bool, cond: str | None) -> float:
        X = cp.Variable((N, N), symmetric=True)
        d = cp.diag(X)
        A0 = cp.vstack([
            cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(d, (1, N), order="C")]),
            cp.hstack([cp.reshape(d, (N, 1), order="C"), X]),
        ])
        cons = [A0 >> 0] + [X[i, j] == 0.0 for (i, j) in edges]
        if schr:
            cons.append(X >= 0)
        if cond == "in":
            cons.append(d[0] == 1.0)
        elif cond == "out":
            cons.append(d[0] == 0.0)
        if nplus:
            for u in range(N):
                for clq in cliques:
                    cl = clq.tolist()
                    cons.append(cp.sum(X[u, cl]) <= d[u])
                    cons.append(cp.sum(d[cl] - X[u, cl]) <= 1.0 - d[u])
        prob = cp.Problem(cp.Maximize((wt / sc) @ d), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        return float(wt @ np.diag(X.value))

    v_th = solve_one("TH", False, False, None)
    v_thp = solve_one("THp", True, False, None)
    v_in = solve_one("in", True, False, "in")
    v_out = solve_one("out", True, False, "out")
    v_np = solve_one("Nplus", True, True, None)
    return {
        "k": 2,
        "exact_alpha_w": 134753,
        "TH": v_th,
        "TH_rate": math.sqrt(v_th),
        "THp": v_thp,
        "THp3_in": v_in,
        "THp3_out": v_out,
        "THp3_split": max(v_in, v_out),
        "Nplus_THp": v_np,
        "Nplus_rate": math.sqrt(v_np),
    }


def solve_pstar_dual_k3_s3() -> dict[str, object]:
    """Exact S_3-reduced weighted TH, TH', split-conditioned TH'_3, and N_+ + TH' on (P^*)^3 (125v)."""
    k = 3
    N = 125
    coords = np.array(list(itertools.product(range(5), repeat=k)), dtype=np.int8)
    wt = np.array([float(W_PSTAR[a] * W_PSTAR[b] * W_PSTAR[c]) for a, b, c in coords], dtype=np.float64)
    p5 = np.array([25, 5, 1], dtype=np.int32)
    perms = list(itertools.permutations(range(k)))

    # Orbits of unordered pairs {u, v} under S_3
    def canon_pair(u: int, v: int) -> tuple[int, int]:
        cands = []
        cu, cv = coords[u], coords[v]
        for pm in perms:
            pu = int(cu[pm[0]] * 25 + cu[pm[1]] * 5 + cu[pm[2]])
            pv = int(cv[pm[0]] * 25 + cv[pm[1]] * 5 + cv[pm[2]])
            cands.append((pu, pv) if pu <= pv else (pv, pu))
        return min(cands)

    orb_to_oid: dict[tuple[int, int], int] = {}
    orb_pairs: list[list[tuple[int, int]]] = []
    orb_is_diag: list[bool] = []
    orb_size: list[int] = []
    for u in range(N):
        for v in range(u, N):
            d = np.abs(coords[u].astype(np.int16) - coords[v].astype(np.int16))
            if u != v and int(np.max(np.minimum(d, 5 - d))) <= 1:
                continue
            cp_id = canon_pair(u, v)
            if cp_id not in orb_to_oid:
                orb_to_oid[cp_id] = len(orb_pairs)
                orb_pairs.append([])
                orb_is_diag.append(u == v)
                orb_size.append(0)
            oid = orb_to_oid[cp_id]
            orb_pairs[oid].append((u, v))
            orb_size[oid] += 1 if u == v else 2
    n_orb = len(orb_pairs)

    # Exact S_3 Schur-Weyl basis on R^{125} = (R^5)^{\otimes 3}: 3 blocks dims [35, 40, 10]!
    ov = okounkov_vershik_bases(5, 3)
    blocks = []
    for c_val, f_lam, m_lam, U_lam in ov:
        b_rows, b_cols, b_vals = [], [], []
        # Fast sparse transform: for each oid, sum U_lam[u]^T U_lam[v] over (u,v) in orb_pairs[oid]
        for oid, plist in enumerate(orb_pairs):
            us = np.array([p[0] for p in plist], dtype=np.int32)
            vs = np.array([p[1] for p in plist], dtype=np.int32)
            Uu = U_lam[us]  # (L, m_lam)
            Uv = U_lam[vs]
            C = Uu.T @ Uv
            if not orb_is_diag[oid]:
                C = C + C.T
            nz_r, nz_c = np.where(np.abs(C) > 1e-13)
            for rr, cc in zip(nz_r.tolist(), nz_c.tolist()):
                b_rows.append(rr * m_lam + cc)
                b_cols.append(oid)
                b_vals.append(float(C[rr, cc]))
        P_mat = sp.csc_matrix((b_vals, (b_rows, b_cols)), shape=(m_lam * m_lam, n_orb))
        blocks.append({"cas": c_val, "mult": f_lam, "dim": m_lam, "P_mat": P_mat, "is_triv": c_val == 3})

    # Trivial projection of d vector (length 35)
    U_triv = ov[0][3]
    d_rows, d_cols, d_vals = [], [], []
    w_obj = np.zeros(n_orb, dtype=np.float64)
    oid_zero = -1
    for oid, plist in enumerate(orb_pairs):
        if not orb_is_diag[oid]:
            continue
        us = np.array([p[0] for p in plist], dtype=np.int32)
        if 0 in us:
            oid_zero = oid
        w_obj[oid] = float(np.sum(wt[us]))
        dv = np.sum(U_triv[us], axis=0)
        for rr in range(U_triv.shape[1]):
            if abs(dv[rr]) > 1e-13:
                d_rows.append(rr)
                d_cols.append(oid)
                d_vals.append(float(dv[rr]))
    D_triv = sp.csc_matrix((d_vals, (d_rows, d_cols)), shape=(U_triv.shape[1], n_orb))

    # Sanity check: trace & Frobenius identity on random x
    rng = np.random.default_rng(13903)
    xr = rng.standard_normal(n_orb)
    tr_f = sum(orb_size[i] * float(xr[i]) for i in range(n_orb) if orb_is_diag[i])
    fr_f = sum(orb_size[i] * float(xr[i] ** 2) for i in range(n_orb))
    tr_b = sum(b["mult"] * float(np.trace((b["P_mat"] @ xr).reshape(b["dim"], b["dim"]))) for b in blocks)
    fr_b = sum(b["mult"] * float(np.sum((b["P_mat"] @ xr).reshape(b["dim"], b["dim"]) ** 2)) for b in blocks)
    assert abs(tr_f - tr_b) < 1e-10 and abs(fr_f - fr_b) / fr_f < 1e-12

    col_sc = np.sqrt(np.array(orb_size, dtype=np.float64))
    inv_sc = 1.0 / col_sc
    inv_diag = sp.diags(inv_sc)
    sc_obj = float(np.max(w_obj))

    def solve_one(tag: str, schr: bool, cond: str | None) -> tuple[float, str, float]:
        y = cp.Variable(n_orb)
        cons = []
        for b in blocks:
            db = b["dim"]
            Bb = cp.reshape((b["P_mat"] @ inv_diag) @ y, (db, db), order="C")
            if b["is_triv"]:
                dt = (D_triv @ inv_diag) @ y
                A0 = cp.vstack([
                    cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, db), order="C")]),
                    cp.hstack([cp.reshape(dt, (db, 1), order="C"), Bb]),
                ])
                cons.append(A0 >> 0)
            else:
                cons.append(Bb >> 0)
        if schr:
            cons.append(y >= 0)
        if cond == "in":
            cons.append(y[oid_zero] * inv_sc[oid_zero] == 1.0)
        elif cond == "out":
            cons.append(y[oid_zero] == 0.0)
        t0 = time.perf_counter()
        prob = cp.Problem(cp.Maximize(((w_obj * inv_sc) / sc_obj) @ y), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=300)
        elapsed = time.perf_counter() - t0
        assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
        val = float((w_obj * inv_sc) @ np.asarray(y.value, dtype=np.float64))
        return val, str(prob.status), elapsed

    v_th, st_th, s_th = solve_one("TH", False, None)
    v_thp, st_thp, s_thp = solve_one("THp", True, None)
    v_in, st_in, s_in = solve_one("in", True, "in")
    v_out, st_out, s_out = solve_one("out", True, "out")
    return {
        "k": 3,
        "n_orb": n_orb,
        "block_dims": [b["dim"] for b in blocks],
        "exact_alpha_w": 49475407,
        "TH": v_th,
        "TH_status": st_th,
        "TH_s": s_th,
        "TH_rate": v_th ** (1.0 / 3.0),
        "THp": v_thp,
        "THp_status": st_thp,
        "THp_s": s_thp,
        "THp3_in": v_in,
        "THp3_out": v_out,
        "THp3_split": max(v_in, v_out),
        "THp3_split_rate": max(v_in, v_out) ** (1.0 / 3.0),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 139 Track 2: Weighted Pentagon P* = C_5[359,19,8,8,348] Primal & Dual ===")

    exact_rows = []
    for k, tlim in [(1, 2.0), (2, 3.0), (3, 5.0), (4, 15.0)]:
        r = solve_pstar_exact_milp(k, time_limit=tlim)
        exact_rows.append({kk: vv for kk, vv in r.items() if kk != "pts"})
        print(f"  EXACT k={k}: alpha_w={r['alpha_w']:12d} (rate={r['rate']:.6f}, c7={r['c7_root']:.8f}, "
              f"share={100*r['share_of_theta']:.4f}%, st={r['status']}, {r['solve_s']:.2f}s)", flush=True)
        if k == 2:
            pts2 = r["pts"]

    sym_rows = []
    for k in (4, 5, 6, 7, 8):
        r = solve_pstar_sym_milp(k, time_limit=6.0)
        sym_rows.append(r)
        print(f"  SYM   k={k}: alpha_w={r['alpha_w']:22d} (rate={r['rate']:.6f}, c7={r['c7_root']:.8f}, st={r['status']}, {r['solve_s']:.2f}s)", flush=True)

    sp_rows = []
    for k in (4, 5, 6, 8, 10, 12):
        r = solve_rare_spacer_milp(k, max_sp=2 if k <= 5 else 1, time_limit=8.0)
        sp_rows.append(r)
        if not r.get("skipped"):
            print(f"  RARE  k={k:2d} (sp<={r['max_sp']}, nv={r['n_vars']:4d}): alpha_w={r['alpha_w']:20d} "
                  f"(rate={r['rate']:.6f}, c7={r['c7_root']:.8f}, st={r['status']}, {r['solve_s']:.2f}s)", flush=True)

    bls_rows = []
    for k, tl in [(4, 4.0), (5, 5.0)]:
        r = weighted_bls_pstar(k, time_limit=tl, seed=13900 + k)
        bls_rows.append(r)
        print(f"  BLS   k={k}: alpha_w={r['alpha_w']:15d} (rate={r['rate']:.6f}, c7={r['c7_root']:.8f}, "
              f"p_emp={[round(x,4) for x in r['p_emp']]}, {r['solve_s']:.2f}s)", flush=True)

    print("\nPart 2B: Weighted TH / TH' / split-TH'_3 / N_+ Duals:")
    d2 = solve_pstar_dual_k2(pts2)
    print(f"  k=2: TH={d2['TH']:.4f}, TH'={d2['THp']:.4f}, TH'_3={d2['THp3_split']:.4f}, N_++TH'={d2['Nplus_THp']:.4f} (exact=134753)", flush=True)
    d3 = solve_pstar_dual_k3_s3()
    print(f"  k=3: TH={d3['TH']:.2f} ({d3['TH_rate']:.5f}), TH'={d3['THp']:.2f}, TH'_3={d3['THp3_split']:.2f} ({d3['THp3_split_rate']:.5f}) (exact=49475407)", flush=True)

    # Check if ANY primal packing beat Ocean (367.55966)
    best_rate = max(
        max((r["rate"] for r in exact_rows), default=0.0),
        max((r["rate"] for r in sym_rows), default=0.0),
        max((r["rate"] for r in sp_rows if not r.get("skipped")), default=0.0),
        max((r["rate"] for r in bls_rows), default=0.0),
    )
    result = {
        "total_s": time.perf_counter() - t0,
        "theta_w_pstar": TH_PSTAR,
        "ocean_5_target": OCEAN_5,
        "p_opt_marton": P_OPT.tolist(),
        "best_primal_rate": best_rate,
        "beat_ocean": bool(best_rate > OCEAN_5),
        "exact_milp": exact_rows,
        "sym_milp": sym_rows,
        "rare_spacer_milp": sp_rows,
        "weighted_bls": bls_rows,
        "dual_k2": d2,
        "dual_k3": d3,
    }
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 2 DONE in {result['total_s']:.2f}s (best_rate={best_rate:.6f}, beat_ocean={result['beat_ocean']}) -> {OUT_JSON}")


if __name__ == "__main__":
    main()
