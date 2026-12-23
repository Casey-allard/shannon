#!/usr/bin/env python3
"""Shared exact utilities for Chunk 16 (Team Alpha-Omega-D-Averaged-Schrijver-C7).

Provides:
  - Exact constants (vartheta(C_7), vartheta(C_5))
  - Strict RFC 8259 JSON I/O + SHA-256 hashing
  - Induced subgraph H_S = C_n^d \\ N[S] builder
  - Exact closed-form Schur-complement Lovasz warm-start:
      B = (vartheta_n * I + w_1 * A_n)^{otimes d},  w_1 = (n - vartheta_n)/2
      w_e^0 = ((vartheta_n^d - k) / vartheta_n^d) * B_{edges(H_S)}
    giving lambda_max(J - W_e^0) = vartheta_n^d - k to machine precision on eval 0!
  - Fast exact float64 LSE L-BFGS-B + active-set theta' solver (full-graph &
    exact involution/Klein-4 symmetry-reduced when H_S has a nontrivial Z_2/V_4 stabilizer!)
  - Native CLARABEL exact SDP solver for small/medium H_S (m <= 350)
  - Independent zero-trust dual & primal witness verifiers
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import os
import time
from collections import defaultdict

import numpy as np
from scipy.optimize import minimize

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C5 = math.sqrt(5.0)


def vartheta_cn(n: int) -> float:
    """Exact Lovasz vartheta(C_n) for odd n."""
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json_strict(path: str):
    def bad_const(s: str):
        raise ValueError(f"Non-RFC-8259 constant {s!r} in {path}")
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f, parse_constant=bad_const)


def save_json_strict(path: str, obj, indent: int | None = None) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=indent, allow_nan=False)
    os.replace(tmp, path)


def dist_cn(a: int, b: int, n: int) -> int:
    x = abs(a - b)
    return x if x <= n - x else n - x


def is_independent_set(S: list[tuple[int, ...]] | tuple[tuple[int, ...], ...], n: int) -> bool:
    k = len(S)
    if k == 0:
        return True
    d = len(S[0])
    for i in range(k):
        for j in range(i + 1, k):
            if max(dist_cn(S[i][c], S[j][c], n) for c in range(d)) <= 1:
                return False
    return True


def canon_u(u: tuple[int, ...], n: int) -> tuple[int, ...]:
    return tuple(sorted(min(x % n, n - (x % n)) for x in u))


def build_induced_hs(n: int, d: int, anchors: list[tuple[int, ...]] | tuple[tuple[int, ...], ...]) -> dict:
    """Build exact induced subgraph H_S = C_n^d \\ N[S] and closed-form Lovasz warm start."""
    S = [tuple(int(x) % n for x in a) for a in anchors]
    assert is_independent_set(S, n), f"Anchor set S is NOT an independent set of C_{n}^{d}: {S}"
    k = len(S)

    pts = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int8)
    S_arr = np.array(S, dtype=np.int8)
    diff_s = np.abs(pts[:, None, :] - S_arr[None, :, :])
    diff_s = np.minimum(diff_s, n - diff_s)
    keep = ~np.any(np.max(diff_s, axis=2) <= 1, axis=1)
    V = pts[keep]
    m = int(V.shape[0])

    diff = np.abs(V[:, None, :] - V[None, :, :])
    diff = np.minimum(diff, n - diff)
    A = (np.max(diff, axis=2) <= 1) & (~np.eye(m, dtype=bool))
    ei, ej = np.nonzero(np.triu(A, k=1))
    ni, nj = np.nonzero(np.triu((~A) & (~np.eye(m, dtype=bool)), k=1))

    # Closed-form Schur-complement Lovasz warm start:
    # B = (v_n * I + w_1 * A_n)^{otimes d}, w_1 = (n - v_n) / 2
    vn = vartheta_cn(n)
    w1 = (float(n) - vn) / 2.0
    vd = vn ** d
    if k < vd and len(ei) > 0:
        d_edge = diff[ei, ej, :]  # shape (n_e, d)
        fac = np.where(d_edge == 0, vn, np.where(d_edge == 1, w1, 0.0))
        b_edge = np.prod(fac, axis=1)
        w0 = ((vd - float(k)) / vd) * b_edge
    else:
        w0 = np.zeros(len(ei), dtype=np.float64)

    return {
        "n": n,
        "d": d,
        "k": k,
        "anchors": S,
        "V": V,
        "m": m,
        "A": A,
        "ei": ei.astype(np.int32),
        "ej": ej.astype(np.int32),
        "ni": ni.astype(np.int32),
        "nj": nj.astype(np.int32),
        "n_e": int(len(ei)),
        "n_ne": int(len(ni)),
        "w0": w0,
        "ref_vn_d_minus_k": float(vd - k),
    }


def find_aut_stabilizer_elements(n: int, d: int, anchors: list[tuple[int, ...]]) -> list[tuple[tuple[int, ...], tuple[int, ...], tuple[int, ...]]]:
    """Find ALL elements g = (t, perm, signs) in Aut(C_n^d) = Z_n^d rtimes B_d stabilizing S.

    Action: g(x)_c = (t_c + signs[c] * x[perm[c]]) mod n.
    Returns list of (t, perm, signs) for all g fixing S setwise.
    """
    S = [tuple(int(x) % n for x in a) for a in anchors]
    S_set = set(S)
    out = []
    # For any g fixing S setwise, g(S[0]) must be some s0 in S, which determines t uniquely!
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    a0 = S[0]
    for p in perms:
        for sg in signs:
            la0 = tuple((sg[c] * a0[p[c]]) % n for c in range(d))
            for s0 in S:
                t = tuple((s0[c] - la0[c]) % n for c in range(d))
                ok = True
                for a in S:
                    ga = tuple((t[c] + sg[c] * a[p[c]]) % n for c in range(d))
                    if ga not in S_set:
                        ok = False
                        break
                if ok:
                    out.append((t, p, sg))
    return out


def build_exact_group_orbits(hs: dict, max_group_size: int | None = None) -> dict:
    """Build exact edge, non-edge, and diagonal orbits under Aut(C_n^d)_S!

    Also builds exact orthogonal block-diagonalization ONLY for commuting Z_2^r
    subgroup (if any) to accelerate eigh by up to 4^r x while keeping 100% exact
    full-group-invariant dual witnesses!
    """
    n, d, m = hs["n"], hs["d"], hs["m"]
    V = hs["V"]
    ei, ej = hs["ei"], hs["ej"]
    ni, nj = hs["ni"], hs["nj"]
    S = hs["anchors"]

    G = find_aut_stabilizer_elements(n, d, S)
    if max_group_size is not None and len(G) > max_group_size:
        G = G[:max_group_size]
    g_ord = len(G)

    # Map vertex tuple -> index in V
    v2i = {tuple(int(x) for x in V[i]): i for i in range(m)}
    # Vertex permutation table: perms_v[gi, i] = index of g(V[i])
    perms_v = np.zeros((g_ord, m), dtype=np.int32)
    for gi, (t, p, sg) in enumerate(G):
        t_arr = np.array(t, dtype=np.int16)
        sg_arr = np.array(sg, dtype=np.int16)
        Vp = V[:, list(p)].astype(np.int16)
        W = (t_arr[None, :] + sg_arr[None, :] * Vp) % n
        for i in range(m):
            perms_v[gi, i] = v2i[(int(W[i, 0]), int(W[i, 1])) if d == 2 else tuple(int(x) for x in W[i])]

    # Identify involutions for fast exact Z_2^r eigenspace splitting (each halves block size!)
    ident = np.arange(m, dtype=np.int32)
    invols = []
    for gi in range(g_ord):
        pv = perms_v[gi]
        if np.array_equal(pv, ident):
            continue
        if np.array_equal(pv[pv], ident):
            invols.append(pv)

    # Greedily pick a maximal commuting set of independent involutions (up to 3 -> 8x split!)
    chosen: list[np.ndarray] = []
    span: list[np.ndarray] = [ident]
    for pv in invols:
        if any(np.array_equal(pv, s) for s in span):
            continue
        if all(np.array_equal(pv[c], c[pv]) for c in chosen):
            chosen.append(pv)
            span = span + [pv[s] for s in span]
            if len(chosen) >= 4:
                break

    # Build orthonormal basis U_blk for each joint character chi in {+1, -1}^r of chosen Z_2^r
    r = len(chosen)
    blocks = []  # list of (indices_or_matrix U of shape (m, b_s))
    if r == 0:
        blocks = [np.eye(m, dtype=np.float64)]
    else:
        # Orbit partition under span (size 2^r)
        visited = np.zeros(m, dtype=bool)
        orbits = []
        for i in range(m):
            if visited[i]:
                continue
            orb = sorted(set(int(s[i]) for s in span))
            for x in orb:
                visited[x] = True
            orbits.append(orb)
        # For each chi in {+1, -1}^r, construct orthonormal basis vectors from orbits
        chars = list(itertools.product((1, -1), repeat=r))
        span_chars = []
        for idx_s in range(len(span)):
            # reconstruct binary vector of idx_s
            bits = [(idx_s >> b) & 1 for b in range(r)]
            span_chars.append(bits)
        for chi in chars:
            cols = []
            for orb in orbits:
                rep = orb[0]
                vec = np.zeros(m, dtype=np.float64)
                for s_idx, s_perm in enumerate(span):
                    sign = 1.0
                    for b in range(r):
                        if span_chars[s_idx][b]:
                            sign *= chi[b]
                    vec[s_perm[rep]] += sign
                nrm = float(np.linalg.norm(vec))
                if nrm > 1e-12:
                    cols.append(vec / nrm)
            if cols:
                blocks.append(np.column_stack(cols))
        # Verify exact sum of block sizes == m
        assert sum(U.shape[1] for U in blocks) == m

    return {
        "g_ord": g_ord,
        "G": G,
        "perms_v": perms_v,
        "z2_rank": r,
        "blocks": blocks,
        "block_sizes": [int(U.shape[1]) for U in blocks],
    }


def _eigh_blocked(D: np.ndarray, blocks: list[np.ndarray] | None, tau: float) -> tuple[float, np.ndarray, np.ndarray]:
    """Compute (lambda_max, logsumexp, Qp @ Qp^T) using exact Z_2^r block-diagonalization if available."""
    if blocks is None or len(blocks) == 1:
        ev, Q = np.linalg.eigh(D)
        lm = float(ev[-1])
        ew = np.exp((ev - lm) / tau)
        den = float(np.sum(ew))
        Qp = Q * np.sqrt(ew / den)
        X = Qp @ Qp.T
        return lm, lm + tau * math.log(den), X

    ev_list = []
    q_list = []
    lm = -float("inf")
    for U in blocks:
        Db = U.T @ (D @ U)
        ev, Q = np.linalg.eigh(Db)
        mxb = float(ev[-1])
        if mxb > lm:
            lm = mxb
        ev_list.append(ev)
        q_list.append((U, Q))

    ew_list = [np.exp((ev - lm) / tau) for ev in ev_list]
    den = float(sum(np.sum(ew) for ew in ew_list))
    X = np.zeros_like(D)
    for (U, Q), ew in zip(q_list, ew_list):
        UQ = U @ (Q * np.sqrt(ew / den))
        X += UQ @ UQ.T
    return lm, lm + tau * math.log(den), X


def _lam_max_blocked(D: np.ndarray, blocks: list[np.ndarray] | None) -> float:
    if blocks is None or len(blocks) == 1:
        return float(np.linalg.eigvalsh(D)[-1])
    lm = -float("inf")
    for U in blocks:
        Db = U.T @ (D @ U)
        mxb = float(np.linalg.eigvalsh(Db)[-1])
        if mxb > lm:
            lm = mxb
    return lm


def solve_hs_lse(
    hs: dict,
    enforce_ne: bool,
    init_w_e: np.ndarray | None = None,
    init_y_ne: np.ndarray | None = None,
    tau_schedule: list[tuple[float, int]] | None = None,
    activeset_cfg: list[tuple[float, int, int]] | None = None,
    maxcor: int = 20,
    use_z2_blocks: bool = True,
    blocks: list[np.ndarray] | None = None,
    certify_primal: bool = True,
    tol_drop_ne: float = 1e-6,
    verbose: bool = False,
) -> dict:
    """Solve theta(H_S) or theta'(H_S) via exact LSE L-BFGS-B (+ active-set for theta').

    Warm-starts from the exact closed-form Schur-complement Lovasz dual w0 (unless
    init_w_e is given), guaranteeing eval-0 UB == vartheta_n^d - k for any IS S!
    Returns rigorous float64 dual UB (recomputed by exact eigh of full D), sparse
    nonzero y_ne entries, full w_e, and optional certified primal X_tilde LB!
    """
    t0 = time.time()
    m = hs["m"]
    ei, ej = hs["ei"], hs["ej"]
    ni, nj = hs["ni"], hs["nj"]
    n_e, n_ne = hs["n_e"], hs["n_ne"]

    if blocks is None and use_z2_blocks and m >= 200:
        sym = build_exact_group_orbits(hs)
        blocks = sym["blocks"]
        z2_rank = sym["z2_rank"]
        block_sizes = sym["block_sizes"]
        g_ord = sym["g_ord"]
    elif blocks is not None:
        z2_rank = -1
        block_sizes = [int(U.shape[1]) for U in blocks]
        g_ord = -1
    else:
        blocks = None
        z2_rank = 0
        block_sizes = [m]
        g_ord = 1

    # Symmetrize D-update helper
    D = np.ones((m, m), dtype=np.float64)
    w = hs["w0"].copy() if init_w_e is None else np.asarray(init_w_e, dtype=np.float64).copy()
    assert w.shape == (n_e,)
    y = np.zeros(n_ne, dtype=np.float64) if init_y_ne is None else np.asarray(init_y_ne, dtype=np.float64).copy()

    # Eval 0 check
    D.fill(1.0)
    if n_e:
        D[ei, ej] = 1.0 - w
        D[ej, ei] = 1.0 - w
    if enforce_ne and n_ne:
        D[ni, nj] = 1.0 + y
        D[nj, ni] = 1.0 + y
    init_ub = _lam_max_blocked(D, blocks)
    best_ub = init_ub
    best_w = w.copy()
    best_y = y.copy()
    best_X = None
    tot_fev = 0

    if not enforce_ne:
        if tau_schedule is None:
            tau_schedule = [(0.3, 40), (0.08, 60), (0.02, 70), (0.005, 70), (0.0015, 60)]
        for tau, mit in tau_schedule:
            def obj_t(z):
                nonlocal best_ub, best_w, best_X, tot_fev
                tot_fev += 1
                D.fill(1.0)
                if n_e:
                    D[ei, ej] = 1.0 - z
                    D[ej, ei] = 1.0 - z
                lm, lse, X = _eigh_blocked(D, blocks, tau)
                if lm < best_ub:
                    best_ub = lm
                    best_w = z.copy()
                    best_X = X
                g = -2.0 * X[ei, ej] if n_e else np.zeros(0, dtype=np.float64)
                return lse, g

            if n_e > 0:
                res = minimize(obj_t, w, method="L-BFGS-B", jac=True, options={"maxiter": mit, "maxcor": maxcor, "ftol": 1e-13, "gtol": 1e-9})
                w = res.x
            if verbose:
                print(f"    [theta] tau={tau:.4g} best_ub={best_ub:.8f} fev={tot_fev}", flush=True)
    else:
        if activeset_cfg is None:
            activeset_cfg = [(0.1, 45, 2500), (0.025, 60, 4000), (0.007, 65, 5500), (0.002, 60, 7000)]
        act = y > 0.0
        for tau, mit, madd in activeset_cfg:
            # Compute current subgradient on non-edges to add most violated constraints
            D.fill(1.0)
            if n_e:
                D[ei, ej] = 1.0 - w
                D[ej, ei] = 1.0 - w
            if n_ne:
                D[ni, nj] = 1.0 + y
                D[nj, ni] = 1.0 + y
            lm, lse, X = _eigh_blocked(D, blocks, tau)
            if lm < best_ub:
                best_ub = lm
                best_w = w.copy()
                best_y = y.copy()
                best_X = X
            if n_ne:
                x_ne = X[ni, nj]
                cand = np.nonzero((~act) & (x_ne < -tol_drop_ne))[0]
                if len(cand) > madd:
                    top = np.argpartition(x_ne[cand], madd)[:madd]
                    act[cand[top]] = True
                else:
                    act[cand] = True
            A_idx = np.nonzero(act)[0]
            ai_r = ni[A_idx]
            aj_r = nj[A_idx]
            x0 = np.concatenate([w, y[A_idx]])
            bnds = [(None, None)] * n_e + [(0.0, None)] * len(A_idx)
            yw = y.copy()

            def obj_p(z):
                nonlocal best_ub, best_w, best_y, best_X, tot_fev
                tot_fev += 1
                wc = z[:n_e]
                yc = np.maximum(0.0, z[n_e:])
                if len(A_idx):
                    yw[A_idx] = yc
                D.fill(1.0)
                if n_e:
                    D[ei, ej] = 1.0 - wc
                    D[ej, ei] = 1.0 - wc
                if n_ne:
                    D[ni, nj] = 1.0 + yw
                    D[nj, ni] = 1.0 + yw
                lm_c, lse_c, X_c = _eigh_blocked(D, blocks, tau)
                if lm_c < best_ub:
                    best_ub = lm_c
                    best_w = wc.copy()
                    best_y = yw.copy()
                    best_X = X_c
                g_e = -2.0 * X_c[ei, ej] if n_e else np.zeros(0, dtype=np.float64)
                g_n = 2.0 * X_c[ai_r, aj_r] if len(A_idx) else np.zeros(0, dtype=np.float64)
                return lse_c, np.concatenate([g_e, g_n])

            res = minimize(obj_p, x0, method="L-BFGS-B", jac=True, bounds=bnds, options={"maxiter": mit, "maxcor": maxcor, "ftol": 1e-13, "gtol": 1e-9})
            w = res.x[:n_e]
            if len(A_idx):
                y[A_idx] = np.maximum(0.0, res.x[n_e:])
            # Prune strictly inactive zero multipliers only if desired? Keep act for monotonic progress
            if verbose:
                print(f"    [thetap] tau={tau:.4g} act={len(A_idx)} best_ub={best_ub:.8f} fev={tot_fev}", flush=True)

    # Zero-trust FULL-MATRIX recomputation of dual UB (never trust blocked cache alone!)
    best_y = np.maximum(0.0, best_y)
    D.fill(1.0)
    if n_e:
        D[ei, ej] = 1.0 - best_w
        D[ej, ei] = 1.0 - best_w
    if enforce_ne and n_ne:
        D[ni, nj] = 1.0 + best_y
        D[nj, ni] = 1.0 + best_y
    full_ub = float(np.linalg.eigvalsh(D)[-1])
    y_nz = [[int(k), float(best_y[k])] for k in np.nonzero(best_y > 0.0)[0]] if enforce_ne else []

    # Optional exact certified primal shift from best_X
    primal_info = None
    if certify_primal and best_X is not None:
        X_raw = 0.5 * (best_X + best_X.T)
        if n_e:
            X_raw[ei, ej] = 0.0
            X_raw[ej, ei] = 0.0
        if enforce_ne and n_ne:
            neg = X_raw[ni, nj] < 0.0
            if np.any(neg):
                X_raw[ni[neg], nj[neg]] = 0.0
                X_raw[nj[neg], ni[neg]] = 0.0
        tr = float(np.trace(X_raw))
        if tr > 0.0:
            X_raw /= tr
        else:
            X_raw = np.eye(m, dtype=np.float64) / float(m)
        min_ev = float(np.linalg.eigvalsh(X_raw)[0])
        target_ev = 1e-13
        alpha = 0.0
        if min_ev < target_ev:
            denom = (1.0 / float(m)) - min_ev
            alpha = min(1.0, (target_ev - min_ev) / denom * 1.0001)
            X_raw = (1.0 - alpha) * X_raw + alpha * (np.eye(m, dtype=np.float64) / float(m))
            min_ev = float(np.linalg.eigvalsh(X_raw)[0])
        tr2 = float(np.trace(X_raw))
        lb = float(np.sum(X_raw)) / tr2
        e_max = float(np.max(np.abs(X_raw[ei, ej]))) if n_e else 0.0
        ne_min = float(np.min(X_raw[ni, nj])) if n_ne else 0.0
        primal_info = {
            "LB": lb,
            "shift_alpha": float(alpha),
            "trace": tr2,
            "e_max_abs": e_max,
            "ne_min": ne_min,
            "min_eig": min_ev,
            "strict_ok": bool(abs(tr2 - 1.0) < 1e-12 and e_max == 0.0 and (not enforce_ne or ne_min >= 0.0) and min_ev >= 0.0),
        }

    return {
        "m": m,
        "n_e": n_e,
        "n_ne": n_ne,
        "g_ord": int(g_ord),
        "z2_rank": int(z2_rank),
        "block_sizes": block_sizes,
        "init_UB": float(init_ub),
        "UB": float(full_ub),
        "LB": primal_info["LB"] if primal_info is not None else None,
        "gap": (float(full_ub) - primal_info["LB"]) if primal_info is not None else None,
        "tot_fev": int(tot_fev),
        "elapsed_s": round(time.time() - t0, 3),
        "witness_w_e": [float(x) for x in best_w],
        "witness_y_ne_nonzero": y_nz,
        "n_y_pos": len(y_nz),
        "primal_info": primal_info,
    }


def solve_hs_clarabel(hs: dict, enforce_ne: bool) -> dict:
    """Exact native CLARABEL SDP solver for H_S (primal + dual witnesses)."""
    import cvxpy as cp

    t0 = time.time()
    m = hs["m"]
    ei, ej = hs["ei"], hs["ej"]
    ni, nj = hs["ni"], hs["nj"]
    n_e, n_ne = hs["n_e"], hs["n_ne"]

    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    c_e = None
    c_ne = None
    if n_e > 0:
        c_e = (X[ei, ej] == 0)
        cons.append(c_e)
    if enforce_ne and n_ne > 0:
        c_ne = (X[ni, nj] >= 0)
        cons.append(c_ne)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)

    X_val = 0.5 * (X.value + X.value.T)
    # Extract dual edge weights w_e (remember: cvxpy equality dual matches D = J - W_e/2 -> check sign!)
    w_e = np.zeros(n_e, dtype=np.float64)
    if c_e is not None and c_e.dual_value is not None:
        w_e = -0.5 * np.asarray(c_e.dual_value, dtype=np.float64)
    y_ne = np.zeros(n_ne, dtype=np.float64)
    if c_ne is not None and c_ne.dual_value is not None:
        y_ne = np.maximum(0.0, 0.5 * np.asarray(c_ne.dual_value, dtype=np.float64))

    # Auto-check sign of dual multiplier against J - W_e + Y_ne vs J + W_e - Y_ne
    D1 = np.ones((m, m), dtype=np.float64)
    D2 = np.ones((m, m), dtype=np.float64)
    if n_e:
        D1[ei, ej] = 1.0 - w_e; D1[ej, ei] = 1.0 - w_e
        D2[ei, ej] = 1.0 + w_e; D2[ej, ei] = 1.0 + w_e
    if enforce_ne and n_ne:
        D1[ni, nj] = 1.0 + y_ne; D1[nj, ni] = 1.0 + y_ne
        D2[ni, nj] = 1.0 + y_ne; D2[nj, ni] = 1.0 + y_ne
    lm1 = float(np.linalg.eigvalsh(D1)[-1])
    lm2 = float(np.linalg.eigvalsh(D2)[-1])
    if lm2 < lm1:
        w_e = -w_e
        full_ub = lm2
    else:
        full_ub = lm1

    # Zero-trust primal shift
    Xp = X_val.copy()
    if n_e:
        Xp[ei, ej] = 0.0; Xp[ej, ei] = 0.0
    if enforce_ne and n_ne:
        neg = Xp[ni, nj] < 0.0
        Xp[ni[neg], nj[neg]] = 0.0
        Xp[nj[neg], ni[neg]] = 0.0
    Xp /= float(np.trace(Xp))
    min_ev = float(np.linalg.eigvalsh(Xp)[0])
    alpha = 0.0
    if min_ev < 1e-13:
        alpha = min(1.0, (1e-13 - min_ev) / ((1.0 / m) - min_ev) * 1.0001)
        Xp = (1.0 - alpha) * Xp + alpha * (np.eye(m, dtype=np.float64) / m)
        min_ev = float(np.linalg.eigvalsh(Xp)[0])
    tr2 = float(np.trace(Xp))
    lb = float(np.sum(Xp)) / tr2
    y_nz = [[int(k), float(y_ne[k])] for k in np.nonzero(y_ne > 1e-12)[0]] if enforce_ne else []

    return {
        "status": str(prob.status),
        "m": m,
        "n_e": n_e,
        "n_ne": n_ne,
        "val_raw": float(prob.value),
        "UB": float(full_ub),
        "LB": float(lb),
        "gap": float(full_ub - lb),
        "elapsed_s": round(time.time() - t0, 3),
        "witness_w_e": [float(x) for x in w_e],
        "witness_y_ne_nonzero": y_nz,
        "n_y_pos": len(y_nz),
        "primal_info": {
            "LB": float(lb),
            "shift_alpha": float(alpha),
            "trace": tr2,
            "e_max_abs": float(np.max(np.abs(Xp[ei, ej]))) if n_e else 0.0,
            "ne_min": float(np.min(Xp[ni, nj])) if n_ne else 0.0,
            "min_eig": min_ev,
            "strict_ok": bool(abs(tr2 - 1.0) < 1e-12 and (n_e == 0 or np.max(np.abs(Xp[ei, ej])) == 0.0) and (not enforce_ne or n_ne == 0 or np.min(Xp[ni, nj]) >= 0.0) and min_ev >= 0.0),
        },
        "X_primal": Xp,
    }


def verify_hs_dual(hs: dict, w_e: list[float] | np.ndarray, y_ne_nz: list[list]) -> dict:
    """Independent zero-trust float64 verification of dual UB = lambda_max(J - W_e + Y_ne)."""
    m = hs["m"]
    ei, ej = hs["ei"], hs["ej"]
    ni, nj = hs["ni"], hs["nj"]
    w_arr = np.asarray(w_e, dtype=np.float64)
    assert w_arr.shape == (hs["n_e"],)
    assert np.all(np.isfinite(w_arr))
    D = np.ones((m, m), dtype=np.float64)
    if hs["n_e"]:
        D[ei, ej] = 1.0 - w_arr
        D[ej, ei] = 1.0 - w_arr
    min_y = 0.0
    n_pos = 0
    for k, val in y_ne_nz:
        fv = float(val)
        assert math.isfinite(fv)
        if fv < min_y:
            min_y = fv
        if fv > 0.0:
            idx = int(k)
            D[ni[idx], nj[idx]] = 1.0 + fv
            D[nj[idx], ni[idx]] = 1.0 + fv
            n_pos += 1
    lm = float(np.linalg.eigvalsh(D)[-1])
    return {
        "recomputed_UB": lm,
        "min_y_input": float(min_y),
        "n_y_pos": n_pos,
        "w_norm": float(np.linalg.norm(w_arr)),
    }


def verify_hs_primal(hs: dict, Z: np.ndarray, enforce_ne: bool) -> dict:
    """Independent zero-trust float64 verification of primal Z_tilde."""
    m = hs["m"]
    ei, ej = hs["ei"], hs["ej"]
    ni, nj = hs["ni"], hs["nj"]
    Z = np.asarray(Z, dtype=np.float64)
    assert Z.shape == (m, m)
    sym_err = float(np.max(np.abs(Z - Z.T)))
    Z = 0.5 * (Z + Z.T)
    tr = float(np.trace(Z))
    e_max = float(np.max(np.abs(Z[ei, ej]))) if hs["n_e"] else 0.0
    ne_min = float(np.min(Z[ni, nj])) if hs["n_ne"] else 0.0
    min_ev = float(np.linalg.eigvalsh(Z)[0])
    lb = float(np.sum(Z)) / tr
    return {
        "recomputed_LB": lb,
        "sym_err": sym_err,
        "trace": tr,
        "e_max_abs": e_max,
        "ne_min": ne_min,
        "min_eig": min_ev,
        "strict_ok": bool(sym_err < 1e-12 and abs(tr - 1.0) < 1e-12 and e_max == 0.0 and (not enforce_ne or ne_min >= 0.0) and min_ev >= 0.0),
    }
