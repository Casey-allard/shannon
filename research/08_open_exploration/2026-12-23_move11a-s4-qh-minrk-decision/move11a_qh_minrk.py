#!/usr/bin/env python3
"""Move 11a (T1-C4-2 surviving sliver, Seam S4): Exact GL(5,F)-pinned
minrk(Q_H) <= 5 decision over F_2/F_3/F_5/F_7 and nonlinear rank search over
F_2/F_3/F_5/F_7/R, calibrated on C_5, C_7, and Haemers G_27.

Strictly single-threaded, sequential, zero multiprocessing,
max dense matrix 98x98, < 40 MB RAM.
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

OUT_PATH = HERE / "move11a_results.json"


# ---------------------------------------------------------------------------
# Graph builders & modular linear algebra
# ---------------------------------------------------------------------------
def build_QH() -> np.ndarray:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    A = np.zeros((49, 49), dtype=np.int8)
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            for da, db in gens:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                if u != v:
                    A[u, v] = 1
    assert np.all(A == A.T) and np.all(np.diag(A) == 0) and np.all(A.sum(axis=1) == 26)
    return A


def rank_mod(M: np.ndarray, p: int) -> int:
    A = (M.astype(np.int64) % p).copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def verify_fitting_mod(A: np.ndarray, M: np.ndarray, p: int) -> tuple[bool, int]:
    n = A.shape[0]
    Mm = np.asarray(M, dtype=np.int64) % p
    for i in range(n):
        if Mm[i, i] == 0:
            return False, -1
        for j in range(n):
            if i != j and A[i, j] == 0 and Mm[i, j] != 0:
                return False, -2
    return True, rank_mod(Mm, p)


def find_qh_i4_max_na3(A: np.ndarray) -> tuple[list[int], list[int], list[int], list[int], list[int]]:
    """Find a 4-IS of Q_H with non-adj histogram (4, 15, 17, 9, 0) (max na=3 count)."""
    non0 = [v for v in range(1, 49) if A[0, v] == 0]
    for a, b, c in itertools.combinations(non0, 3):
        if A[a, b] == 0 and A[a, c] == 0 and A[b, c] == 0:
            I4 = [0, a, b, c]
            buckets: list[list[int]] = [[], [], [], [], []]
            for v in range(49):
                if v in I4:
                    continue
                na = sum(1 for u in I4 if A[v, u] == 0)
                buckets[na].append(v)
            hist = tuple(len(x) for x in buckets)
            if hist == (4, 15, 17, 9, 0):
                return I4, buckets[3], buckets[2], buckets[1], buckets[0]
    raise RuntimeError("No (4,15,17,9,0) 4-IS found")


def find_alpha_is_small(A: np.ndarray, target: int) -> list[int]:
    n = A.shape[0]
    for comb in itertools.combinations(range(n), target):
        ok = True
        for i in range(target):
            for j in range(i + 1, target):
                if A[comb[i], comb[j]] != 0:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return list(comb)
    raise RuntimeError(f"No IS of size {target}")


# ---------------------------------------------------------------------------
# Engine 1 — Exact GL(r, F_p)-pinned AC-3 + MRV bitmask backtracking solver
# ---------------------------------------------------------------------------
def enumerate_pinned_pairs(p: int, r: int, zero_coords: list[int]) -> tuple[np.ndarray, np.ndarray]:
    """Enumerate all WLOG-normalized pairs (u, w) in F_p^r x F_p^r with:
      - u[i] = w[i] = 0 for i in zero_coords
      - first nonzero entry of u is 1
      - (u . w) % p == 1
    """
    free = [i for i in range(r) if i not in zero_coords]
    k = len(free)
    u_list: list[list[int]] = []
    w_list: list[list[int]] = []
    for u_free in itertools.product(range(p), repeat=k):
        # Find first nonzero entry
        piv = -1
        for idx, val in enumerate(u_free):
            if val != 0:
                piv = idx
                break
        if piv == -1 or u_free[piv] != 1:
            continue
        other_idx = [idx for idx in range(k) if idx != piv]
        for w_other in itertools.product(range(p), repeat=k - 1):
            s = 0
            w_free = [0] * k
            for pos, val in zip(other_idx, w_other):
                w_free[pos] = val
                s += u_free[pos] * val
            w_free[piv] = (1 - s) % p
            u_full = [0] * r
            w_full = [0] * r
            for f_i, uv, wv in zip(free, u_free, w_free):
                u_full[f_i] = uv
                w_full[f_i] = wv
            u_list.append(u_full)
            w_list.append(w_full)
    return np.array(u_list, dtype=np.int64), np.array(w_list, dtype=np.int64)


def solve_minrk_exact_fp(
    A: np.ndarray,
    p: int,
    r: int,
    pinned_is: list[int],
    node_limit: int = 200_000,
    time_limit: float = 15.0,
) -> dict:
    """Exact GL(r, F_p)-pinned AC-3 + MRV bitmask solver for minrk_{F_p}(A) <= r."""
    t0 = time.perf_counter()
    n = A.shape[0]
    m_pin = len(pinned_is)
    assert m_pin <= r
    pin_set = set(pinned_is)
    vars_v = [v for v in range(n) if v not in pin_set]
    nv = len(vars_v)
    v_to_idx = {v: i for i, v in enumerate(vars_v)}

    # Build domain per variable grouped by zero-coordinate mask
    dom_cache: dict[tuple[int, ...], tuple[np.ndarray, np.ndarray]] = {}
    U_list: list[np.ndarray] = []
    W_list: list[np.ndarray] = []
    dom_sizes: list[int] = []
    zero_masks: list[tuple[int, ...]] = []

    for v in vars_v:
        zc = tuple(i for i in range(m_pin) if A[v, pinned_is[i]] == 0)
        zero_masks.append(zc)
        if zc not in dom_cache:
            dom_cache[zc] = enumerate_pinned_pairs(p, r, list(zc))
        U_v, W_v = dom_cache[zc]
        U_list.append(U_v)
        W_list.append(W_v)
        dom_sizes.append(len(U_v))

    # Build non-edge adjacency and compatibility bitmasks (cached by zero-mask pair!)
    adj_non: list[list[int]] = [[] for _ in range(nv)]
    compat_cache: dict[tuple[tuple[int, ...], tuple[int, ...]], tuple[list[int], list[int]]] = {}
    compat: dict[tuple[int, int], list[int]] = {}

    for i in range(nv):
        vi = vars_v[i]
        for j in range(i + 1, nv):
            vj = vars_v[j]
            if A[vi, vj] == 0:
                adj_non[i].append(j)
                adj_non[j].append(i)
                key = (zero_masks[i], zero_masks[j])
                rkey = (zero_masks[j], zero_masks[i])
                if key not in compat_cache:
                    # Pair (a, b) compatible iff U_i[a] . W_j[b] == 0 and U_j[b] . W_i[a] == 0 (mod p)
                    Ui, Wi = U_list[i], W_list[i]
                    Uj, Wj = U_list[j], W_list[j]
                    M1 = (Ui @ Wj.T) % p == 0
                    M2 = (Wi @ Uj.T) % p == 0
                    ok = M1 & M2
                    fwd = []
                    for a in range(len(Ui)):
                        mask = 0
                        for b in np.flatnonzero(ok[a]):
                            mask |= 1 << int(b)
                        fwd.append(mask)
                    bwd = []
                    for b in range(len(Uj)):
                        mask = 0
                        for a in np.flatnonzero(ok[:, b]):
                            mask |= 1 << int(a)
                        bwd.append(mask)
                    compat_cache[key] = (fwd, bwd)
                    compat_cache[rkey] = (bwd, fwd)
                fwd, bwd = compat_cache[key]
                compat[(i, j)] = fwd
                compat[(j, i)] = bwd

    # Initial domains as bitmasks
    doms = [(1 << sz) - 1 for sz in dom_sizes]
    for i in range(nv):
        if doms[i] == 0:
            return {
                "sat": False,
                "exact_complete": True,
                "nodes": 0,
                "elapsed_s": round(time.perf_counter() - t0, 5),
                "n": n,
                "p": p,
                "r": r,
                "dom_sizes_min_max": [min(dom_sizes, default=0), max(dom_sizes, default=0)],
            }

    # AC-3 propagator
    def ac3(cur_doms: list[int], queue_vars: list[int] | None = None) -> bool:
        if queue_vars is None:
            q = [(i, j) for i in range(nv) for j in adj_non[i]]
        else:
            q = []
            for v in queue_vars:
                for u in adj_non[v]:
                    q.append((u, v))
        in_q = set(q)
        head = 0
        while head < len(q):
            u, v = q[head]
            head += 1
            in_q.discard((u, v))
            du = cur_doms[u]
            dv = cur_doms[v]
            cm = compat[(u, v)]
            new_du = 0
            tmp = du
            while tmp:
                lsb = tmp & -tmp
                a = lsb.bit_length() - 1
                if cm[a] & dv:
                    new_du |= lsb
                tmp ^= lsb
            if new_du == 0:
                return False
            if new_du != du:
                cur_doms[u] = new_du
                for w in adj_non[u]:
                    if w != v and (w, u) not in in_q:
                        q.append((w, u))
                        in_q.add((w, u))
        return True

    nodes = 0
    aborted = False
    sol_assign: list[int] | None = None

    if not ac3(doms):
        return {
            "sat": False,
            "exact_complete": True,
            "nodes": 0,
            "pruned_at_root_ac3": True,
            "elapsed_s": round(time.perf_counter() - t0, 5),
            "n": n,
            "p": p,
            "r": r,
            "dom_sizes_min_max": [min(dom_sizes, default=0), max(dom_sizes, default=0)],
        }

    root_dom_sizes = [d.bit_count() for d in doms]

    def dfs(cur_doms: list[int]) -> bool:
        nonlocal nodes, aborted, sol_assign
        nodes += 1
        if nodes >= node_limit or (nodes % 256 == 0 and (time.perf_counter() - t0) >= time_limit):
            aborted = True
            return False

        # Choose unassigned variable with smallest domain > 1 (tie-break highest non-edge degree)
        pick = -1
        best_sz = 1 << 30
        best_deg = -1
        for i in range(nv):
            sz = cur_doms[i].bit_count()
            if sz > 1:
                deg = len(adj_non[i])
                if sz < best_sz or (sz == best_sz and deg > best_deg):
                    best_sz = sz
                    best_deg = deg
                    pick = i
        if pick == -1:
            sol_assign = [d.bit_length() - 1 for d in cur_doms]
            return True

        vals = cur_doms[pick]
        while vals:
            lsb = vals & -vals
            a = lsb.bit_length() - 1
            vals ^= lsb
            nxt = cur_doms.copy()
            nxt[pick] = lsb
            # Forward check immediately
            ok = True
            cm = compat[(pick, -1)] if False else None  # noqa: F841
            for j in adj_non[pick]:
                nd = nxt[j] & compat[(pick, j)][a]
                if nd == 0:
                    ok = False
                    break
                nxt[j] = nd
            if ok and ac3(nxt, [pick] + adj_non[pick]):
                if dfs(nxt):
                    return True
            if aborted:
                return False
        return False

    sat = dfs(doms)
    dt = time.perf_counter() - t0
    out: dict = {
        "sat": True if sat else (False if not aborted else None),
        "exact_complete": (not aborted),
        "nodes": nodes,
        "pruned_at_root_ac3": False,
        "elapsed_s": round(dt, 5),
        "n": n,
        "p": p,
        "r": r,
        "pinned_is": pinned_is,
        "dom_sizes_initial_min_max": [min(dom_sizes, default=0), max(dom_sizes, default=0)],
        "dom_sizes_after_root_ac3_min_max": [min(root_dom_sizes, default=0), max(root_dom_sizes, default=0)],
    }
    if sat and sol_assign is not None:
        U_full = np.zeros((n, r), dtype=np.int64)
        W_full = np.zeros((n, r), dtype=np.int64)
        for idx, v in enumerate(pinned_is):
            U_full[v, idx] = 1
            W_full[v, idx] = 1
        for i, v in enumerate(vars_v):
            a = sol_assign[i]
            U_full[v] = U_list[i][a]
            W_full[v] = W_list[i][a]
        M = (U_full @ W_full.T) % p
        ok_fit, rk = verify_fitting_mod(A, M, p)
        assert ok_fit and rk <= r, f"Invalid SAT witness! ok={ok_fit}, rk={rk}"
        out["witness_rank"] = rk
        out["witness_M"] = M.tolist()
    return out


# ---------------------------------------------------------------------------
# Engine 2 — Non-linear coordinate / SA rank search over F_p
# ---------------------------------------------------------------------------
def search_minrk_fp(A: np.ndarray, p: int, seed: int = 0, n_restarts: int = 6, steps: int = 300) -> dict:
    """Simulated annealing / greedy coordinate descent over edge+diag entries in F_p."""
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(n) if i != j and A[i, j] != 0]

    # Always test standard linear starts I + c*A first
    best_rk = n + 1
    best_M: np.ndarray | None = None
    best_src = ""
    for c in range(1, p):
        for d_val in range(1, p):
            M = (d_val * np.eye(n, dtype=np.int64) + c * A.astype(np.int64)) % p
            ok, rk = verify_fitting_mod(A, M, p)
            if ok and rk < best_rk:
                best_rk, best_M, best_src = rk, M.copy(), f"{d_val}I+{c}A"

    # Also test A - I (standard Haemers matrix for SRGs like G_27!)
    if p > 1:
        M_ai = (A.astype(np.int64) - np.eye(n, dtype=np.int64)) % p
        ok, rk = verify_fitting_mod(A, M_ai, p)
        if ok and rk < best_rk:
            best_rk, best_M, best_src = rk, M_ai.copy(), "A-I"

    # Randomized non-linear SA restarts (symmetric + asymmetric)
    for ri in range(n_restarts):
        if ri == 0 and best_M is not None:
            M = best_M.copy()
        else:
            M = np.zeros((n, n), dtype=np.int64)
            diag_vals = rng.integers(1, p, size=n)
            for i in range(n):
                M[i, i] = diag_vals[i]
            for i, j in edges:
                M[i, j] = int(rng.integers(0, p))
        cur_rk = rank_mod(M, p)
        if cur_rk < best_rk:
            best_rk, best_M, best_src = cur_rk, M.copy(), f"rand_init_{ri}"
        for st in range(steps):
            # Flip 1..3 random edge entries or 1 diag entry
            k_flips = 1 if rng.random() < 0.7 else 2
            saved = []
            for _ in range(k_flips):
                if rng.random() < 0.1:
                    i = int(rng.integers(0, n))
                    old = int(M[i, i])
                    nv = int(rng.integers(1, p))
                    if nv == old and p > 2:
                        nv = (nv % (p - 1)) + 1
                    saved.append((i, i, old))
                    M[i, i] = nv
                else:
                    i, j = edges[int(rng.integers(0, len(edges)))]
                    old = int(M[i, j])
                    nv = int(rng.integers(0, p))
                    saved.append((i, j, old))
                    M[i, j] = nv
            nrk = rank_mod(M, p)
            temp = max(0.05, 0.8 * (1.0 - st / max(1, steps)))
            if nrk <= cur_rk or rng.random() < math.exp(-(nrk - cur_rk) / temp):
                cur_rk = nrk
                if cur_rk < best_rk:
                    best_rk, best_M, best_src = cur_rk, M.copy(), f"sa_r{ri}_s{st}"
            else:
                for i, j, old in reversed(saved):
                    M[i, j] = old

    assert best_M is not None
    ok, rk_chk = verify_fitting_mod(A, best_M, p)
    assert ok and rk_chk == best_rk
    return {
        "p": p,
        "best_rank": int(best_rk),
        "best_source": best_src,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "best_M": best_M.tolist() if best_rk <= 7 else None,
    }


# ---------------------------------------------------------------------------
# Engine 3 — Continuous non-linear rank search over R
# ---------------------------------------------------------------------------
def reweighted_nuclear_sdp(A: np.ndarray, n_iters: int = 6, eps: float = 0.05) -> dict:
    """Asymmetric Fazel reweighted nuclear-norm SDP (max block 2n x 2n = 98x98)."""
    t0 = time.perf_counter()
    n = A.shape[0]
    non_edges = [(i, j) for i in range(n) for j in range(n) if i != j and A[i, j] == 0]
    Wt = np.eye(2 * n, dtype=np.float64)
    hist = []
    last_M = None

    for it in range(n_iters):
        M = cp.Variable((n, n))
        W1 = cp.Variable((n, n), symmetric=True)
        W2 = cp.Variable((n, n), symmetric=True)
        Z = cp.bmat([[W1, M], [M.T, W2]])
        cons = [Z >> 0, cp.diag(M) == 1.0]
        if non_edges:
            rr = [x[0] for x in non_edges]
            cc = [x[1] for x in non_edges]
            cons.append(M[rr, cc] == 0.0)
        obj = cp.Minimize(0.5 * cp.trace(Wt @ Z))
        pr = cp.Problem(obj, cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP fail: {pr.status}"
        Mv = np.asarray(M.value, dtype=np.float64)
        Zv = np.asarray(Z.value, dtype=np.float64)
        Zv = 0.5 * (Zv + Zv.T)
        svals = np.linalg.svd(Mv, compute_uv=False)
        eff_rk_6 = int(np.sum(svals > 1e-6))
        eff_rk_4 = int(np.sum(svals > 1e-4))
        nuc = float(svals.sum())
        opn = float(svals[0])
        hist.append({
            "iter": it,
            "nuclear_norm": nuc,
            "op_norm": opn,
            "nuc_over_op": nuc / opn,
            "eff_rank_1e-4": eff_rk_4,
            "eff_rank_1e-6": eff_rk_6,
            "top_10_svals": [round(float(x), 6) for x in svals[:10]],
        })
        last_M = Mv
        # Reweight by (Z + eps*I)^{-1}
        evals, evecs = np.linalg.eigh(Zv)
        evals = np.maximum(evals, 0.0)
        inv_e = 1.0 / (evals + eps)
        Wt = (evecs * inv_e) @ evecs.T
        Wt = 0.5 * (Wt + Wt.T)
        Wt *= (2.0 * n) / np.trace(Wt)

    assert last_M is not None
    max_nonedge_err = max(abs(float(last_M[i, j])) for i, j in non_edges)
    max_diag_err = float(np.max(np.abs(np.diag(last_M) - 1.0)))
    return {
        "n": n,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "history": hist,
        "final_nuc_norm": hist[-1]["nuclear_norm"],
        "final_eff_rank_1e-4": hist[-1]["eff_rank_1e-4"],
        "final_eff_rank_1e-6": hist[-1]["eff_rank_1e-6"],
        "final_max_nonedge_err": max_nonedge_err,
        "final_max_diag_err": max_diag_err,
        "final_top_12_svals": [round(float(x), 6) for x in np.linalg.svd(last_M, compute_uv=False)[:12]],
    }


def alt_proj_rank(A: np.ndarray, r: int, n_restarts: int = 12, n_steps: int = 600, seed: int = 0, symmetric: bool = False) -> dict:
    """Alternating rank-r SVD (or symmetric eig-truncation) projection onto {diag=1, non-edge=0}."""
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    n = A.shape[0]
    fit_zero = (A == 0)
    np.fill_diagonal(fit_zero, False)
    eye = np.eye(n, dtype=bool)
    edge = (A != 0)
    best_err = float("inf")
    best_M: np.ndarray | None = None
    best_info = (-1, -1)
    errs = []

    for ri in range(n_restarts):
        M = np.zeros((n, n), dtype=np.float64)
        M[eye] = 1.0
        X = rng.normal(0.0, 1.0, size=(n, n))
        if symmetric:
            X = 0.5 * (X + X.T)
        M[edge] = X[edge]
        r_best = float("inf")
        for st in range(n_steps):
            if symmetric:
                evals, evecs = np.linalg.eigh(M)
                idx = np.argsort(np.abs(evals))[::-1][:r]
                Mr = (evecs[:, idx] * evals[idx]) @ evecs[:, idx].T
            else:
                U, s, Vt = np.linalg.svd(M, full_matrices=False)
                Mr = (U[:, :r] * s[:r]) @ Vt[:r, :]
            err = max(float(np.max(np.abs(Mr[fit_zero]))), float(np.max(np.abs(np.diag(Mr) - 1.0))))
            if err < r_best:
                r_best = err
            if err < best_err:
                best_err = err
                best_M = Mr.copy()
                best_info = (ri, st)
            if err < 1e-12:
                break
            M = Mr
            M[fit_zero] = 0.0
            M[eye] = 1.0
        errs.append(r_best)
        if best_err < 1e-12:
            break

    assert best_M is not None
    svals = np.linalg.svd(best_M, compute_uv=False)
    return {
        "n": n,
        "r": r,
        "symmetric": symmetric,
        "n_restarts_run": len(errs),
        "best_max_err": best_err,
        "median_max_err": float(np.median(errs)),
        "best_restart_step": list(best_info),
        "top_10_svals": [round(float(x), 6) for x in svals[:10]],
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "witness_M": best_M.tolist() if best_err < 1e-8 else None,
    }


def main() -> None:
    t0 = time.perf_counter()
    A_C5 = cs.build_cycle(5)
    A_C7 = cs.build_cycle(7)
    _, A_G27 = cs.build_g27()
    A_QH = build_QH()

    I4, na3, na2, na1, na0 = find_qh_i4_max_na3(A_QH)
    sub13 = I4 + na3
    sub30 = I4 + na3 + na2
    assert len(sub13) == 13 and len(sub30) == 30
    print(f"Q_H I_4={I4} | |na3|={len(na3)} | |na2|={len(na2)} | |na1|={len(na1)} | |na0|={len(na0)}", flush=True)

    # 1. Engine 1 mandatory controls
    print("\n=== ENGINE 1: MANDATORY EXACT CONTROLS ===", flush=True)
    ctrl_specs = [
        ("C5_F2_r2", A_C5, 2, 2, [0, 2], False),
        ("C5_F2_r3", A_C5, 2, 3, [0, 2], True),
        ("C7_F2_r3", A_C7, 2, 3, [0, 2, 4], False),
        ("C7_F2_r4", A_C7, 2, 4, [0, 2, 4], True),
        ("C5_F3_r2", A_C5, 3, 2, [0, 2], False),
        ("C5_F3_r3", A_C5, 3, 3, [0, 2], True),
    ]
    e1_controls = {}
    for nm, A, p, r, pis, exp_sat in ctrl_specs:
        res = solve_minrk_exact_fp(A, p, r, pis)
        print(f"  {nm}: sat={res['sat']} exact={res['exact_complete']} nodes={res['nodes']} t={res['elapsed_s']}s", flush=True)
        assert res["exact_complete"] and res["sat"] is exp_sat, f"Control failed: {nm}"
        e1_controls[nm] = res

    I6_g27 = [5, 11, 15, 19, 22, 24]
    perm27 = I6_g27 + [v for v in range(27) if v not in I6_g27]
    A_G27_p = A_G27[np.ix_(perm27, perm27)]
    r_g27_f2 = solve_minrk_exact_fp(A_G27_p, 2, 7, [0, 1, 2, 3, 4, 5], node_limit=10_000, time_limit=10.0)
    print(f"  G27_F2_r7 (I6-pinned): sat={r_g27_f2['sat']} exact={r_g27_f2['exact_complete']} nodes={r_g27_f2['nodes']} rk={r_g27_f2.get('witness_rank')} t={r_g27_f2['elapsed_s']}s", flush=True)
    assert r_g27_f2["exact_complete"] and r_g27_f2["sat"] is True and r_g27_f2["witness_rank"] == 7
    r_g27_f2["subgraph_verts"] = perm27
    e1_controls["G27_F2_r7"] = r_g27_f2

    # 2. Engine 1 Q_H exact GL(5, F_p)-pinned tests (r = 5)
    print("\n=== ENGINE 1: Q_H EXACT GL(5, F_p)-PINNED (r = 5) ===", flush=True)
    e1_qh = {}
    sub45 = I4 + na3 + na2 + na1
    A_13 = A_QH[np.ix_(sub13, sub13)]
    A_30 = A_QH[np.ix_(sub30, sub30)]
    A_45 = A_QH[np.ix_(sub45, sub45)]

    for p, run_30, run_45 in [(2, True, True), (3, True, True), (5, True, False), (7, False, False)]:
        r13 = solve_minrk_exact_fp(A_13, p, 5, [0, 1, 2, 3], node_limit=300_000, time_limit=10.0)
        r13["subgraph_verts"] = sub13
        e1_qh[f"QH_13v_F{p}_r5"] = r13
        print(
            f"  Q_H 13v F_{p} r=5: sat={r13['sat']} exact={r13['exact_complete']} nodes={r13['nodes']} "
            f"root_dom={r13.get('dom_sizes_after_root_ac3_min_max')} t={r13['elapsed_s']}s",
            flush=True,
        )
        if r13["sat"] is False and r13["exact_complete"]:
            continue
        if run_30:
            r30 = solve_minrk_exact_fp(A_30, p, 5, [0, 1, 2, 3], node_limit=500_000, time_limit=15.0)
            r30["subgraph_verts"] = sub30
            e1_qh[f"QH_30v_F{p}_r5"] = r30
            print(
                f"  Q_H 30v F_{p} r=5: sat={r30['sat']} exact={r30['exact_complete']} nodes={r30['nodes']} "
                f"root_dom={r30.get('dom_sizes_after_root_ac3_min_max')} t={r30['elapsed_s']}s",
                flush=True,
            )
            if r30["sat"] is False and r30["exact_complete"]:
                continue
            if run_45 and r30["sat"] is True:
                r45 = solve_minrk_exact_fp(A_45, p, 5, [0, 1, 2, 3], node_limit=300_000, time_limit=15.0)
                r45["subgraph_verts"] = sub45
                e1_qh[f"QH_45v_F{p}_r5"] = r45
                print(
                    f"  Q_H 45v F_{p} r=5: sat={r45['sat']} exact={r45['exact_complete']} nodes={r45['nodes']} "
                    f"t={r45['elapsed_s']}s",
                    flush=True,
                )

    # Also verify full 49v F_2 r=5 explicitly
    perm49 = I4 + [v for v in range(49) if v not in I4]
    r49_f2 = solve_minrk_exact_fp(A_QH[np.ix_(perm49, perm49)], 2, 5, [0, 1, 2, 3], node_limit=300_000, time_limit=10.0)
    r49_f2["subgraph_verts"] = perm49
    e1_qh["QH_49v_F2_r5"] = r49_f2
    print(f"  Q_H 49v F_2 r=5: sat={r49_f2['sat']} exact={r49_f2['exact_complete']} nodes={r49_f2['nodes']} t={r49_f2['elapsed_s']}s", flush=True)

    # 3. Engine 2: Non-linear SA rank search over F_2, F_3, F_5, F_7
    print("\n=== ENGINE 2: NON-LINEAR SA RANK SEARCH (G_27 CONTROL + Q_H) ===", flush=True)
    e2_g27 = {}
    for p in (2, 3, 7):
        res = search_minrk_fp(A_G27, p, seed=100 + p, n_restarts=4, steps=150)
        print(f"  G_27 F_{p}: best_rank={res['best_rank']} src={res['best_source']} t={res['elapsed_s']}s", flush=True)
        assert res["best_rank"] == 7, f"G_27 control failed over F_{p}"
        e2_g27[f"F{p}"] = res

    e2_qh = {}
    for p in (2, 3, 5, 7):
        res = search_minrk_fp(A_QH, p, seed=200 + p, n_restarts=6, steps=350)
        print(f"  Q_H  F_{p}: best_rank={res['best_rank']} src={res['best_source']} t={res['elapsed_s']}s", flush=True)
        e2_qh[f"F{p}"] = res

    # 4. Engine 3: Continuous non-linear rank search over R
    print("\n=== ENGINE 3: CONTINUOUS NON-LINEAR RANK SEARCH OVER R ===", flush=True)
    sdp_g27 = reweighted_nuclear_sdp(A_G27, n_iters=4, eps=0.05)
    print(f"  SDP G_27: nuc={sdp_g27['final_nuc_norm']:.4f} eff_rk(1e-4)={sdp_g27['final_eff_rank_1e-4']} svals[:8]={sdp_g27['final_top_12_svals'][:8]} t={sdp_g27['elapsed_s']}s", flush=True)
    sdp_qh = reweighted_nuclear_sdp(A_QH, n_iters=4, eps=0.05)
    print(f"  SDP Q_H : nuc={sdp_qh['final_nuc_norm']:.4f} eff_rk(1e-4)={sdp_qh['final_eff_rank_1e-4']} svals[:8]={sdp_qh['final_top_12_svals'][:8]} t={sdp_qh['elapsed_s']}s", flush=True)

    ap_g27_r7 = alt_proj_rank(A_G27, 7, n_restarts=25, n_steps=1000, seed=7, symmetric=False)
    ap_g27_r7_sym = alt_proj_rank(A_G27, 7, n_restarts=10, n_steps=600, seed=3, symmetric=True)
    ap_g27_r6 = alt_proj_rank(A_G27, 6, n_restarts=6, n_steps=400, seed=2, symmetric=False)
    print(f"  AltProj    G_27 r=7 (asym): best_max_err={ap_g27_r7['best_max_err']:.3e} (ri,st={ap_g27_r7['best_restart_step']}) t={ap_g27_r7['elapsed_s']}s", flush=True)
    print(f"  AltProjSym G_27 r=7 (sym) : best_max_err={ap_g27_r7_sym['best_max_err']:.3e} (ri,st={ap_g27_r7_sym['best_restart_step']}) t={ap_g27_r7_sym['elapsed_s']}s", flush=True)
    print(f"  AltProj    G_27 r=6 (asym): best_max_err={ap_g27_r6['best_max_err']:.3e} t={ap_g27_r6['elapsed_s']}s", flush=True)
    assert ap_g27_r7_sym["best_max_err"] < 1e-10

    ap_qh_r5_asym = alt_proj_rank(A_QH, 5, n_restarts=20, n_steps=600, seed=11, symmetric=False)
    ap_qh_r5_sym = alt_proj_rank(A_QH, 5, n_restarts=20, n_steps=600, seed=12, symmetric=True)
    ap_qh_r6_asym = alt_proj_rank(A_QH, 6, n_restarts=12, n_steps=600, seed=13, symmetric=False)
    ap_qh_r6_sym = alt_proj_rank(A_QH, 6, n_restarts=12, n_steps=600, seed=14, symmetric=True)
    ap_qh_r7_asym = alt_proj_rank(A_QH, 7, n_restarts=8, n_steps=600, seed=15, symmetric=False)
    for tag, res in [("r=5 asym", ap_qh_r5_asym), ("r=5 sym ", ap_qh_r5_sym), ("r=6 asym", ap_qh_r6_asym), ("r=6 sym ", ap_qh_r6_sym), ("r=7 asym", ap_qh_r7_asym)]:
        print(f"  AltProj Q_H {tag}: best_max_err={res['best_max_err']:.3e} med={res['median_max_err']:.3e} t={res['elapsed_s']}s", flush=True)

    elapsed = time.perf_counter() - t0
    payload = {
        "meta": {
            "move": "Move 11a (T1-C4-2 surviving sliver)",
            "seam": "S4",
            "elapsed_s": round(elapsed, 3),
            "qh_I4": I4,
            "qh_na3": na3,
            "qh_na2": na2,
            "qh_na1": na1,
            "qh_na0": na0,
            "g27_I6": I6_g27,
        },
        "engine1_controls": e1_controls,
        "engine1_qh_exact": e1_qh,
        "engine2_g27_sa": e2_g27,
        "engine2_qh_sa": e2_qh,
        "engine3_real": {
            "sdp_g27": sdp_g27,
            "sdp_qh": sdp_qh,
            "altproj_g27_r7_asym": ap_g27_r7,
            "altproj_g27_r7_sym": ap_g27_r7_sym,
            "altproj_g27_r6_asym": ap_g27_r6,
            "altproj_qh_r5_asym": ap_qh_r5_asym,
            "altproj_qh_r5_sym": ap_qh_r5_sym,
            "altproj_qh_r6_asym": ap_qh_r6_asym,
            "altproj_qh_r6_sym": ap_qh_r6_sym,
            "altproj_qh_r7_asym": ap_qh_r7_asym,
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nDONE in {elapsed:.2f}s | saved {OUT_PATH.name} ({OUT_PATH.stat().st_size / 1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
