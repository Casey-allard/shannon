#!/usr/bin/env python3
r"""Move 38B Orbital SDP Replacement (STRICTLY ZERO-MATMUL, symmetric C5_7_22111):
  Replaces the slow non-symmetric `C5_7_22111` (n_p=355) SCS solve with the exact
  reflection symmetry c -> (1 - c) % 5 (preserves C_5 adjacency and type (2,2,1,1,1)),
  cutting n_p from 355 to 182. Uses SCS (8-threaded via env) and computes:
    - C5_5_11111 (N=120): orbital vt, vtp (SCS eps=1e-7) + NPA-2 audit k=26,28,29,30
    - C5_7_31111 (N=840, n_p=102): orbital vt, vtp (SCS eps=1e-6, max_iters=15000)
    - C5_7_22111 (N=1260, n_p=182): orbital vt, vtp (SCS eps=1e-5, max_iters=8000, verbose=True)
  ZERO matmul in Python (AST self-checked).
"""
from __future__ import annotations

import ast
import itertools
import json
import os
import time
import warnings
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import cvxpy as cp
import numpy as np

HERE = Path(__file__).resolve().parent


def ast_zero_matmul_check(path: Path) -> None:
    tree = ast.parse(path.read_text(), filename=str(path))
    forbid = {"matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron", "svd", "eig", "eigh", "eigvals", "eigvalsh"}
    bad = []
    for node in ast.walk(tree):
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.MatMult):
            bad.append(f"MatMult@{getattr(node, 'lineno', 0)}")
        elif isinstance(node, ast.Attribute) and node.attr in forbid:
            bad.append(f".{node.attr}@{getattr(node, 'lineno', 0)}")
    assert not bad, f"ZERO-MATMUL GATE FAILED: {bad}"


def make_type_graph_packed(counts: tuple[int, ...]) -> tuple[list[tuple[int, ...]], np.ndarray, int, int]:
    let = [c for c, cnt in enumerate(counts) for _ in range(cnt)]
    T = sorted(set(itertools.permutations(let)))
    N = len(T)
    nw = (N + 63) // 64
    adj = np.zeros((N, nw), dtype=np.uint64)
    CLOSE5 = [(1 << x) | (1 << ((x + 1) % 5)) | (1 << ((x + 4) % 5)) for x in range(5)]
    for i in range(N):
        ti = T[i]
        for j in range(i + 1, N):
            tj = T[j]
            ok = True
            for p in range(len(ti)):
                if not ((CLOSE5[ti[p]] >> tj[p]) & 1):
                    ok = False
                    break
            if ok:
                adj[i, j >> 6] |= np.uint64(1) << np.uint64(j & 63)
                adj[j, i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return T, adj, N, nw


def get_aut_maps(counts: tuple[int, ...]) -> list:
    if len(set(counts)) == 1:
        return [(lambda c, s=s: (c + s) % 5) for s in range(5)] + [(lambda c, s=s: (s - c) % 5) for s in range(5)]
    aut_maps = [lambda c: c]
    if counts[1] == counts[4] and counts[2] == counts[3]:
        aut_maps.append(lambda c: (-c) % 5)
    # Exact C_5 reflection fixing edge (0,1): c -> (1 - c) % 5 preserves counts when c0==c1 and c2==c4
    if counts[0] == counts[1] and counts[2] == counts[4]:
        aut_maps.append(lambda c: (1 - c) % 5)
    return aut_maps


def solve_vt_orbital_scs(
    name: str,
    T: list[tuple[int, ...]],
    counts: tuple[int, ...],
    adj: np.ndarray,
    eps: float,
    max_iters: int,
    verbose: bool = False,
    do_npa2: bool = False,
) -> dict:
    ts = time.perf_counter()
    N = len(T)
    aut_maps = get_aut_maps(counts)

    def p_key(u, v):
        best = None
        for f in aut_maps:
            k = tuple(sorted((f(a), f(b)) for a, b in zip(u, v)))
            if best is None or k < best:
                best = k
        return best

    u0 = T[0]
    W = [i for i in range(1, N) if not ((int(adj[0, i >> 6]) >> (i & 63)) & 1)]
    m = len(W)
    p_map = {}
    p_orbits = []
    p_orb_of_w = [-1] * m
    for li, vi in enumerate(W):
        k = p_key(u0, T[vi])
        if k not in p_map:
            p_map[k] = len(p_orbits)
            p_orbits.append([])
        oid = p_map[k]
        p_orbits[oid].append(li)
        p_orb_of_w[li] = oid
    n_p = len(p_orbits)
    p_sz = np.array([len(o) for o in p_orbits], dtype=np.float64)
    print(f"[{name}] N={N} m={m} n_p={n_p} n_aut={len(aut_maps)} eps={eps} max_iters={max_iters}", flush=True)

    orb_grid = np.zeros((N, N), dtype=np.int32)
    pw_grid = np.zeros((m, m), dtype=np.int32) if do_npa2 else None
    w_pos = {v: i for i, v in enumerate(W)}
    for u in range(N):
        Tu = T[u]
        in_w_u = do_npa2 and (u in w_pos)
        wu = w_pos[u] if in_w_u else -1
        for v in range(N):
            if u != v and not ((int(adj[u, v >> 6]) >> (v & 63)) & 1):
                oid = p_map[p_key(Tu, T[v])]
                orb_grid[u, v] = oid + 1
                if in_w_u and v in w_pos:
                    pw_grid[wu, w_pos[v]] = oid + 1

    p_v = cp.Variable(n_p)
    p_ext = cp.hstack([0.0, p_v])
    X_expr = (1.0 / N) * np.eye(N) + p_ext[orb_grid]
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("ignore", UserWarning)
        pr_vt = cp.Problem(cp.Maximize(1.0 + N * cp.sum(cp.multiply(p_sz, p_v))), [X_expr >> 0])
        pr_vt.solve(solver=cp.SCS, eps=eps, max_iters=max_iters, verbose=verbose)
        vt = float(pr_vt.value) if pr_vt.value is not None else None
        vt_status = str(pr_vt.status)
        print(f"  [{name} vt] status={vt_status} vt={vt}", flush=True)

        pr_vtp = cp.Problem(cp.Maximize(1.0 + N * cp.sum(cp.multiply(p_sz, p_v))), [X_expr >> 0, p_v >= 0])
        pr_vtp.solve(solver=cp.SCS, eps=eps, max_iters=max_iters, verbose=verbose)
        vtp = float(pr_vtp.value) if pr_vtp.value is not None else None
        vtp_status = str(pr_vtp.status)
        print(f"  [{name} vtp] status={vtp_status} vtp={vtp}", flush=True)

    out = {
        "N": N, "counts": list(counts), "n_aut": len(aut_maps), "n_p": n_p, "m": m,
        "eps": eps, "max_iters": max_iters,
        "vt": vt, "vt_status": vt_status,
        "vtp": vtp, "vtp_status": vtp_status,
    }

    if do_npa2:
        def t_key(u, v):
            best = None
            for f in aut_maps:
                a = [f(x) for x in u0]
                b = [f(x) for x in u]
                c = [f(x) for x in v]
                for perm in ((a, b, c), (a, c, b), (b, a, c), (b, c, a), (c, a, b), (c, b, a)):
                    k = tuple(sorted(zip(perm[0], perm[1], perm[2])))
                    if best is None or k < best:
                        best = k
            return best

        t_map = {}
        t_orbits = []
        t_orb_of_pair = {}
        for lu in range(m):
            Tu = T[W[lu]]
            for lv in range(lu + 1, m):
                if (int(adj[W[lu], W[lv] >> 6]) >> (W[lv] & 63)) & 1:
                    continue
                k = t_key(Tu, T[W[lv]])
                if k not in t_map:
                    t_map[k] = len(t_orbits)
                    t_orbits.append([])
                oid = t_map[k]
                t_orbits[oid].append((lu, lv))
                t_orbits[oid].append((lv, lu))
                t_orb_of_pair[(lu, lv)] = t_orb_of_pair[(lv, lu)] = oid
        n_t = len(t_orbits)
        R_row = np.zeros((n_p, n_t), dtype=np.float64)
        for po, orb in enumerate(p_orbits):
            rep = orb[0]
            for lv in range(m):
                if lv != rep and not ((int(adj[W[rep], W[lv] >> 6]) >> (W[lv] & 63)) & 1):
                    R_row[po, t_orb_of_pair[(rep, lv)]] += 1.0
        d_grid = np.zeros((m, m), dtype=np.int32)
        for i in range(m):
            d_grid[i, i] = p_orb_of_w[i] + 1
        t_grid = np.zeros((m, m), dtype=np.int32)
        for to, pairs in enumerate(t_orbits):
            for (lu, lv) in pairs:
                t_grid[lu, lv] = to + 1
        I_N = np.eye(N)
        I_m = np.eye(m)
        audit = {}
        for kv in [26.0, 28.0, 29.0, 30.0]:
            p = cp.Variable(n_p, nonneg=True)
            t = cp.Variable(n_t)
            margin = cp.Variable()
            pe = cp.hstack([0.0, p])
            te = cp.hstack([0.0, t])
            Pm = pe[orb_grid]
            PWm = pe[pw_grid]
            Dm = pe[d_grid]
            Tm = te[t_grid]
            r_cons = [sum(float(R_row[po, j]) * t[j] for j in range(n_t) if R_row[po, j] != 0.0) == p[po] for po in range(n_p)]
            cons = [
                cp.sum(cp.multiply(p_sz, p)) == 1.0 / N,
                *r_cons,
                (1.0 / N) * I_N + (kv - 1.0) * Pm - margin * I_N >> 0,
                (1.0 / N) * I_N - Pm - margin * I_N >> 0,
                Dm + (kv - 2.0) * Tm - margin * I_m >> 0,
                Dm - Tm - margin * I_m >> 0,
                (1.0 / N) * I_m - Dm + (kv - 2.0) * (PWm - Tm) - margin * I_m >> 0,
                (1.0 / N) * I_m - Dm - (PWm - Tm) - margin * I_m >> 0,
                margin <= 1.0,
            ]
            pr = cp.Problem(cp.Maximize(margin), cons)
            with warnings.catch_warnings(record=True):
                warnings.simplefilter("ignore", UserWarning)
                pr.solve(solver=cp.SCS, eps=1e-7, max_iters=30000)
            audit[f"k_{int(kv)}"] = {
                "solver": "SCS_1e-7",
                "status": str(pr.status),
                "margin": float(pr.value) if pr.value is not None else None,
            }
            print(f"  [C5^5 audit k={int(kv)}] SCS_1e-7 status={pr.status} margin={audit[f'k_{int(kv)}']['margin']}", flush=True)
        out["n_t"] = n_t
        out["npa2_audit"] = audit

    out["elapsed_s"] = round(time.perf_counter() - ts, 2)
    return out


def main() -> None:
    t0 = time.perf_counter()
    ast_zero_matmul_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)

    graphs = {}
    for nm, counts, eps, max_it, verb, do_npa2 in [
        ("C5_5_11111", (1, 1, 1, 1, 1), 1e-7, 20000, False, True),
        ("C5_7_31111", (3, 1, 1, 1, 1), 1e-6, 15000, False, False),
        ("C5_7_22111", (2, 2, 1, 1, 1), 1e-5, 8000, True, False),
    ]:
        T, adj, N, nw = make_type_graph_packed(counts)
        graphs[nm] = solve_vt_orbital_scs(nm, T, counts, adj, eps=eps, max_iters=max_it, verbose=verb, do_npa2=do_npa2)

    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "graphs": graphs}
    (HERE / "move38b_orbital_sdp_wick_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 38B orbital SDP complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
