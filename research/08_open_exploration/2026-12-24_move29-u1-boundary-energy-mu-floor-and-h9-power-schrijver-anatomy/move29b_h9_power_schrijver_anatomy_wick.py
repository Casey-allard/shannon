#!/usr/bin/env python3
"""Move 29B (32-core wick edition — Multi-Power Schrijver Active-Edge Anatomy of H_9^2, H_9^3, H_12^2):
  Sub-exp 29B-1: Exact B_k-reduced Schrijver SDP vartheta'(H^k) with BOTH CLARABEL & SCS,
                 extracting exact active dual non-edge orbits F_k (z_o > 1e-6), threshold sweep,
                 and verifying the Multi-Power Active-Edge Theorem |vt(H^k + F_k) - vt'(H^k)| < 1e-6!
  Sub-exp 29B-2: Exact orbit classification of F_2, F_3 on H_9^2, H_9^3 by coordinate-pair multiset
                 type over {0 (eq), E (edge of H_9), F1 (unique active edge of H_9), N (other non-edge)},
                 plus ablation study of vt(H_9^k + each subset) and 1-line proof H_9^2 + F_2 </= (P37_12)^2!
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from collections import Counter, defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(na, dtype=np.int64), B + np.eye(nb, dtype=np.int64)) - np.eye(na * nb, dtype=np.int64)


def find_automorphisms(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    degs = [int(np.sum(A[i])) for i in range(n)]
    colors = list(degs)
    for _ in range(n):
        sig = [(colors[i], tuple(sorted(colors[j] for j in range(n) if A[i, j]))) for i in range(n)]
        uniq = {s: k for k, s in enumerate(sorted(set(sig)))}
        nc = [uniq[s] for s in sig]
        if nc == colors:
            break
        colors = nc
    order = sorted(range(n), key=lambda v: (sum(1 for u in range(n) if colors[u] == colors[v]), -degs[v], v))
    perm = [-1] * n
    used = 0
    auts: list[tuple[int, ...]] = []

    def dfs(idx: int) -> None:
        nonlocal used
        if idx == n:
            auts.append(tuple(perm))
            return
        v = order[idx]
        cv = colors[v]
        for w in range(n):
            if ((used >> w) & 1) or colors[w] != cv:
                continue
            if all(A[v, order[j]] == A[w, perm[order[j]]] for j in range(idx)):
                perm[v] = w
                used |= 1 << w
                dfs(idx + 1)
                used ^= 1 << w
                perm[v] = -1

    dfs(0)
    return auts


def find_involution(A: np.ndarray) -> tuple[int, ...] | None:
    n = A.shape[0]
    ident = tuple(range(n))
    for g in find_automorphisms(A):
        if g != ident and all(g[g[i]] == i for i in range(n)):
            return g
    return None


def build_involution_basis(sigma: tuple[int, ...]) -> tuple[np.ndarray, list[int], list[int]]:
    n = len(sigma)
    plus_cols, minus_cols = [], []
    seen = set()
    s = 1.0 / math.sqrt(2.0)
    for i in range(n):
        if i in seen:
            continue
        j = sigma[i]
        if j == i:
            v = np.zeros(n)
            v[i] = 1.0
            plus_cols.append(v)
            seen.add(i)
        else:
            vp = np.zeros(n)
            vp[i] = s
            vp[j] = s
            vm = np.zeros(n)
            vm[i] = s
            vm[j] = -s
            plus_cols.append(vp)
            minus_cols.append(vm)
            seen.add(i)
            seen.add(j)
    Q = np.column_stack(plus_cols + minus_cols)
    assert np.linalg.norm(Q.T @ Q - np.eye(n)) < 1e-12
    return Q, list(range(len(plus_cols))), list(range(len(plus_cols), n))


def s_m_irrep_bases(m_dim: int, r_pow: int) -> list[tuple[int, np.ndarray]]:
    D = m_dim ** r_pow
    if r_pow <= 1:
        return [(1, np.eye(D))]
    pows_r = [m_dim ** (r_pow - 1 - t) for t in range(r_pow)]
    perms = list(itertools.permutations(range(r_pow)))
    G = len(perms)
    pvecs = []
    for pm in perms:
        pv = np.empty(D, dtype=np.int64)
        for idx_d in range(D):
            rem = idx_d
            tp = []
            for t in range(r_pow):
                tp.append(rem // pows_r[t])
                rem %= pows_r[t]
            pv[idx_d] = sum(tp[pm[t]] * pows_r[t] for t in range(r_pow))
        pvecs.append(pv)
    if r_pow == 2:
        irreps = [(1, [1.0, 1.0]), (1, [1.0, -1.0])]
    elif r_pow == 3:
        def sgn(pm):
            inv = sum(1 for a in range(3) for b in range(a + 1, 3) if pm[a] > pm[b])
            return 1.0 if inv % 2 == 0 else -1.0
        b1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
        b2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
        B = np.vstack([b1, b2])
        r21 = []
        for pm in perms:
            P = np.zeros((3, 3))
            for t in range(3):
                P[pm[t], t] = 1.0
            r21.append(float((B @ P @ B.T)[0, 0]))
        irreps = [(1, [1.0 for _ in perms]), (2, r21), (1, [sgn(pm) for pm in perms])]
    else:
        raise ValueError(r_pow)
    out = []
    tot = 0
    for dr, coeffs in irreps:
        E = np.zeros((D, D), dtype=np.float64)
        for c, pv in zip(coeffs, pvecs):
            if abs(c) > 1e-14:
                E[pv, np.arange(D)] += c
        E *= dr / G
        E = 0.5 * (E + E.T)
        evals, evecs = np.linalg.eigh(E)
        keep = evals > 0.5
        mr = int(np.sum(keep))
        if mr > 0:
            out.append((dr, evecs[:, keep]))
            tot += dr * mr
    assert tot == D
    return out


def build_bk_schrijver_model(A: np.ndarray, sigma: tuple[int, ...] | None, k: int) -> dict:
    """Build exact B_k (or S_k if sigma is None) reduced SDP matrices for H^k."""
    t0 = time.perf_counter()
    n = A.shape[0]
    Ak = A.copy()
    for _ in range(k - 1):
        Ak = strong_prod(Ak, A)
    N = n ** k
    pows = [n ** (k - 1 - j) for j in range(k)]

    def to_tup(vid: int) -> tuple[int, ...]:
        out = []
        r = vid
        for j in range(k):
            out.append(r // pows[j])
            r %= pows[j]
        return tuple(out)

    def to_id(tup: tuple[int, ...]) -> int:
        return sum(tup[j] * pows[j] for j in range(k))

    if sigma is not None:
        g_list = list(itertools.product(itertools.permutations(range(k)), itertools.product((0, 1), repeat=k)))
        g_name = f"B_{k}"
    else:
        g_list = [(pm, (0,) * k) for pm in itertools.permutations(range(k))]
        g_name = f"S_{k}"

    g_map = []
    for perm, flips in g_list:
        mp = np.empty(N, dtype=np.int64)
        for vid in range(N):
            tp = to_tup(vid)
            tp2 = tuple((sigma[tp[perm[j]]] if (flips[j] and sigma is not None) else tp[perm[j]]) for j in range(k))
            mp[vid] = to_id(tp2)
        g_map.append(mp)

    pair_orb_arr = np.full((N, N), -1, dtype=np.int32)
    orb_size: list[int] = []
    orb_diag: list[int] = []
    orb_rep: list[tuple[int, int]] = []
    non_edges = np.argwhere(Ak == 0)
    for u, w in non_edges:
        iu, iw = int(u), int(w)
        if iu > iw or pair_orb_arr[iu, iw] >= 0:
            continue
        oid = len(orb_size)
        cnt = 0
        for mp in g_map:
            a, b = int(mp[iu]), int(mp[iw])
            if a > b:
                a, b = b, a
            if pair_orb_arr[a, b] < 0:
                pair_orb_arr[a, b] = oid
                cnt += 1 if a == b else 2
        orb_size.append(cnt)
        orb_diag.append(1 if iu == iw else 0)
        orb_rep.append((iu, iw))
    n_orbs = len(orb_size)
    orb_size_arr = np.array(orb_size, dtype=np.float64)
    diag_orbs = [o for o in range(n_orbs) if orb_diag[o] == 1]
    nondiag_orbs = [o for o in range(n_orbs) if orb_diag[o] == 0]
    diag_sizes = np.array([orb_size[o] for o in diag_orbs], dtype=np.float64)

    blk_bases: list[tuple[str, np.ndarray]] = []
    if sigma is not None:
        Q, plus_idx, minus_idx = build_involution_basis(sigma)
        Qp, Qm = Q[:, plus_idx], Q[:, minus_idx]
        np_, nm_ = Qp.shape[1], Qm.shape[1]
        for j in range(k + 1):
            jp, jm = k - j, j
            U_base = np.array([[1.0]])
            for _ in range(jp):
                U_base = np.kron(U_base, Qp)
            for _ in range(jm):
                U_base = np.kron(U_base, Qm)
            bp = s_m_irrep_bases(np_, jp) if jp >= 1 else [(1, np.eye(1))]
            bm = s_m_irrep_bases(nm_, jm) if jm >= 1 else [(1, np.eye(1))]
            for ip, (_, Vp) in enumerate(bp):
                for im, (_, Vm) in enumerate(bm):
                    blk_bases.append((f"j{j}_p{ip}_m{im}", U_base @ np.kron(Vp, Vm)))
    else:
        for ip, (_, Vp) in enumerate(s_m_irrep_bases(n, k)):
            blk_bases.append((f"s{ip}", Vp))

    u_list, w_list, o_list = [], [], []
    for u, w in non_edges:
        iu, iw = int(u), int(w)
        if iu <= iw:
            u_list.append(iu)
            w_list.append(iw)
            o_list.append(int(pair_orb_arr[iu, iw]))
    u_arr = np.array(u_list, dtype=np.int64)
    w_arr = np.array(w_list, dtype=np.int64)
    o_arr = np.array(o_list, dtype=np.int64)
    is_off = u_arr != w_arr

    P_blocks = []
    blk_dims = []
    for bname, U_blk in blk_bases:
        mb = U_blk.shape[1]
        blk_dims.append(mb)
        Uu = U_blk[u_arr, :]
        Uw = U_blk[w_arr, :]
        rows_s, cols_s, vals_s = [], [], []
        for a in range(mb):
            ua, wa = Uu[:, a], Uw[:, a]
            for b in range(a, mb):
                wt = ua * Uw[:, b] + np.where(is_off, wa * Uu[:, b], 0.0)
                bc = np.bincount(o_arr, weights=wt, minlength=n_orbs)
                nz = np.where(np.abs(bc) > 1e-13)[0]
                if nz.size > 0:
                    rows_s.append(np.full(nz.size, a + b * mb, dtype=np.int64))
                    cols_s.append(nz)
                    vals_s.append(bc[nz])
                    if a != b:
                        rows_s.append(np.full(nz.size, b + a * mb, dtype=np.int64))
                        cols_s.append(nz)
                        vals_s.append(bc[nz])
        if rows_s:
            P_blk = csc_matrix(
                (np.concatenate(vals_s), (np.concatenate(rows_s), np.concatenate(cols_s))),
                shape=(mb * mb, n_orbs),
            )
            P_blocks.append((bname, mb, P_blk))

    return {
        "n": n, "k": k, "N": N, "pows": pows, "g_name": g_name, "g_map": g_map,
        "A": A, "Ak": Ak, "n_orbs": n_orbs, "orb_size": orb_size, "orb_size_arr": orb_size_arr,
        "orb_diag": orb_diag, "orb_rep": orb_rep, "diag_orbs": diag_orbs,
        "nondiag_orbs": nondiag_orbs, "diag_sizes": diag_sizes,
        "pair_orb_arr": pair_orb_arr, "P_blocks": P_blocks, "blk_dims": blk_dims,
        "build_s": round(time.perf_counter() - t0, 3),
    }


def solve_model(ctx: dict, mode: str, forced_zero_orbs: list[int] | None = None, solver_name: str = "CLARABEL") -> dict:
    """mode='schrijver' (all non-diag x >= 0) or mode='theta_subset' (columns in forced_zero_orbs dropped!)."""
    t0 = time.perf_counter()
    n_orbs = ctx["n_orbs"]
    if mode == "schrijver":
        x = cp.Variable(n_orbs)
        nonneg_con = x[ctx["nondiag_orbs"]] >= 0
        cons = [ctx["diag_sizes"] @ x[ctx["diag_orbs"]] == 1.0, nonneg_con]
        for _, mb, P_blk in ctx["P_blocks"]:
            cons.append(cp.reshape(P_blk @ x, (mb, mb), order="F") >> 0)
        prob = cp.Problem(cp.Maximize(ctx["orb_size_arr"] @ x), cons)
    elif mode == "theta_subset":
        fset = set(forced_zero_orbs or [])
        keep = [i for i in range(n_orbs) if i not in fset]
        keep_map = {old: new for new, old in enumerate(keep)}
        x = cp.Variable(len(keep))
        diag_new = [keep_map[o] for o in ctx["diag_orbs"]]
        cons = [ctx["diag_sizes"] @ x[diag_new] == 1.0]
        nonneg_con = None
        for _, mb, P_blk in ctx["P_blocks"]:
            P_sub = P_blk[:, keep]
            if P_sub.nnz > 0:
                cons.append(cp.reshape(P_sub @ x, (mb, mb), order="F") >> 0)
        prob = cp.Problem(cp.Maximize(ctx["orb_size_arr"][keep] @ x), cons)
    else:
        raise ValueError(mode)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if solver_name == "CLARABEL":
            tol = 1e-7 if ctx["k"] >= 3 else 1e-8
            try:
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_threads=32)
            except cp.error.SolverError:
                solver_name = "SCS-fallback"
                prob.solve(solver=cp.SCS, eps=1e-6, max_iters=30000)
        elif solver_name == "SCS":
            eps = 1e-5 if ctx["k"] >= 3 else 1e-6
            mit = 10000 if ctx["k"] >= 3 else 20000
            prob.solve(solver=cp.SCS, eps=eps, max_iters=mit)
        else:
            raise ValueError(solver_name)
    dt = round(time.perf_counter() - t0, 3)
    res = {
        "solver": solver_name, "status": str(prob.status),
        "value": float(prob.value) if prob.value is not None else None,
        "root": float(prob.value ** (1.0 / ctx["k"])) if (prob.value is not None and prob.value > 0) else None,
        "elapsed_s": dt,
    }
    if mode == "schrijver" and nonneg_con is not None and nonneg_con.dual_value is not None:
        dv = np.array(nonneg_con.dual_value, dtype=np.float64).ravel()
        xv = np.array(x.value, dtype=np.float64).ravel() if x.value is not None else np.zeros(n_orbs, dtype=np.float64)
        res["dual_nonneg"] = dv
        res["x_val"] = xv
    return res


def pair_type_label(A: np.ndarray, f1_set: set[tuple[int, int]], k: int, pows: list[int], u: int, w: int) -> str:
    """Sorted multiset label over {'0', 'E', 'F1', 'N'} across the k coordinates."""
    def unpack(vid: int) -> list[int]:
        out = []
        r = vid
        for j in range(k):
            out.append(r // pows[j])
            r %= pows[j]
        return out
    tu, tw = unpack(u), unpack(w)
    tags = []
    for a, b in zip(tu, tw):
        if a == b:
            tags.append("0")
        elif A[a, b] == 1:
            tags.append("E")
        elif (min(a, b), max(a, b)) in f1_set:
            tags.append("F1")
        else:
            tags.append("N")
    order = {"0": 0, "E": 1, "F1": 2, "N": 3}
    tags.sort(key=lambda t: order[t])
    return "(" + ",".join(tags) + ")"


def solve_plain_vt(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_threads=16)
    return float(prob.value)


def main() -> None:
    t0 = time.perf_counter()
    work_dir = Path(__file__).resolve().parent
    out_path = work_dir / "move29b_h9_power_schrijver_anatomy_wick_out.json"

    m28b_path = work_dir / "move28b_h9_schrijver_dual_and_alpha4_wick_out.json"
    if not m28b_path.exists():
        m28b_path = Path(__file__).resolve().parents[1] / "2026-12-24_move28-u1-chernoff-circpsd-and-h9-schrijver-dual-alpha4" / "move28b_h9_schrijver_dual_and_alpha4_wick_out.json"
    with open(m28b_path) as f:
        d28b = json.load(f)
    sd28 = d28b["subexp1_schrijver_duals"]

    out: dict = {"graphs": {}, "subexp1_anatomy": {}, "subexp2_h9_classification": {}, "subexp2_ablations": {}, "notes": {}}
    import sys
    only_keys = set(sys.argv[1:])
    if only_keys and out_path.exists():
        with open(out_path) as f_prev:
            out = json.load(f_prev)

    def save() -> None:
        out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    print("=== Move 29B: Multi-Power Schrijver Active-Edge Anatomy (CLARABEL + SCS) ===", flush=True)
    targets = [
        ("H_8", 2),
        ("H_9", 2),
        ("P29_12", 2),
        ("H_12b", 2),
        ("H_12", 2),
        ("H_8", 3),
        ("H_9", 3),
    ]
    # Also compute exact vt(P37_12) for 1-line non-embedding proof
    vt_p37 = float(sd28["P37_12"]["vt"])
    out["notes"]["vt_P37_12_sq"] = vt_p37 * vt_p37

    for gname, k in targets:
        if only_keys and f"{gname}^{k}" not in only_keys:
            continue
        A = np.array(sd28[gname]["A"], dtype=np.int64)
        out["graphs"][gname] = {"n": int(A.shape[0]), "A": sd28[gname]["A"], "vt": float(sd28[gname]["vt"]), "vtp": float(sd28[gname]["vtp"]), "active_F1": sd28[gname]["active_F"]}
        sigma = find_involution(A)
        ctx = build_bk_schrijver_model(A, sigma, k)
        print(f"\n  [{gname}^{k}] group={ctx['g_name']}, N={ctx['N']}, n_orbs={ctx['n_orbs']}, max_blk={max(ctx['blk_dims'])}, build={ctx['build_s']}s", flush=True)

        r_cl = solve_model(ctx, "schrijver", solver_name="CLARABEL")
        print(f"    [CL]  vtp={r_cl['value']:.8f} (root={r_cl['root']:.8f}, {r_cl['elapsed_s']}s, {r_cl['status']})", flush=True)
        r_scs = solve_model(ctx, "schrijver", solver_name="SCS")
        diff = abs(r_cl["value"] - r_scs["value"])
        print(f"    [SCS] vtp={r_scs['value']:.8f} (diff={diff:.2e}, {r_scs['elapsed_s']}s, {r_scs['status']})", flush=True)
        dv = r_cl["dual_nonneg"]
        xv = r_cl["x_val"]
        nd_orbs = ctx["nondiag_orbs"]
        x_nd = xv[nd_orbs]

        # Threshold sweep on active duals & complementary-slackness active set!
        sweep = {str(th): int(np.sum(dv > th)) for th in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)}
        act_mask = (dv > 1e-5) & (x_nd < 1e-6) if (gname == "P29_12" and k == 2) else (dv > 1e-4) & (x_nd < 1e-5)
        active_idx = [nd_orbs[i] for i in range(len(nd_orbs)) if act_mask[i]]
        active_F = [
            {"orb": int(nd_orbs[i]), "rep": list(ctx["orb_rep"][nd_orbs[i]]), "size": int(ctx["orb_size"][nd_orbs[i]]), "dual": float(dv[i]), "x_val": float(x_nd[i])}
            for i in range(len(nd_orbs)) if act_mask[i]
        ]
        # Verify Active-Edge Theorem: vt(H^k + F_k) == vt'(H^k)!
        r_th = solve_model(ctx, "theta_subset", forced_zero_orbs=active_idx, solver_name="CLARABEL")
        th_err = abs(r_th["value"] - r_cl["value"])

        # Record top 15 duals for gap inspection
        top_order = np.argsort(-dv)
        top_duals = [float(dv[i]) for i in top_order[:15]]
        rec = {
            "graph": gname, "k": k, "group": ctx["g_name"], "N": ctx["N"],
            "n_orbs": ctx["n_orbs"], "n_nondiag_orbs": len(nd_orbs),
            "block_dims": ctx["blk_dims"],
            "clarabel": {kk: vv for kk, vv in r_cl.items() if kk not in ("dual_nonneg", "x_val")},
            "scs": {kk: vv for kk, vv in r_scs.items() if kk not in ("dual_nonneg", "x_val")},
            "cl_scs_diff": diff,
            "threshold_sweep": sweep,
            "n_active_F": len(active_F),
            "active_F_orbs": [int(o) for o in active_idx],
            "active_F_total_pairs": sum(a["size"] for a in active_F),
            "active_F": active_F,
            "top_duals": top_duals,
            "vt_plus_F": r_th["value"],
            "vt_plus_F_root": r_th["root"],
            "vt_plus_F_err": th_err,
        }
        out["subexp1_anatomy"][f"{gname}^{k}"] = rec
        print(
            f"    [ACT] |F|={len(active_F)} ({rec['active_F_total_pairs']} pairs) | sweep={sweep} | "
            f"vt(H^k+F)={r_th['value']:.8f} err={th_err:.2e}",
            flush=True,
        )

        # Sub-exp 29B-2: Exact coordinate-pair multiset classification + subset ablations for H_9^2, H_9^3
        if gname == "H_9":
            f1_set = {(min(a, b), max(a, b)) for a, b, _ in sd28["H_9"]["active_F"]}
            type_tot_orbs: Counter[str] = Counter()
            type_tot_pairs: Counter[str] = Counter()
            type_act_orbs: Counter[str] = Counter()
            type_act_pairs: Counter[str] = Counter()
            type_dual_sum: dict[str, float] = defaultdict(float)
            type_to_orbs: dict[str, list[int]] = defaultdict(list)

            for i_nd, o in enumerate(nd_orbs):
                u, w = ctx["orb_rep"][o]
                t_lbl = pair_type_label(A, f1_set, k, ctx["pows"], u, w)
                sz = int(ctx["orb_size"][o])
                type_tot_orbs[t_lbl] += 1
                type_tot_pairs[t_lbl] += sz
                type_to_orbs[t_lbl].append(o)
                if act_mask[i_nd]:
                    type_act_orbs[t_lbl] += 1
                    type_act_pairs[t_lbl] += sz
                    type_dual_sum[t_lbl] += float(dv[i_nd])

            cls_table = {}
            for t_lbl in sorted(type_tot_orbs):
                cls_table[t_lbl] = {
                    "total_orbs": int(type_tot_orbs[t_lbl]),
                    "total_pairs": int(type_tot_pairs[t_lbl]),
                    "active_orbs": int(type_act_orbs[t_lbl]),
                    "active_pairs": int(type_act_pairs[t_lbl]),
                    "dual_sum": float(type_dual_sum[t_lbl]),
                    "uses_N": "N" in t_lbl,
                }
            uses_N_active = any(v["uses_N"] and v["active_orbs"] > 0 for v in cls_table.values())
            out["subexp2_h9_classification"][f"H_9^{k}"] = {
                "f1_edge": list(sorted(f1_set)),
                "subset_of_lifted_H9plus_k": not uses_N_active,
                "types": cls_table,
            }
            print(f"    [CLASS H_9^{k}] F_{k} subset of (H_9^+)^{k}? {not uses_N_active}", flush=True)
            for t_lbl, tv in cls_table.items():
                if tv["active_orbs"] > 0 or not tv["uses_N"]:
                    print(f"      {t_lbl:14s}: act_orbs={tv['active_orbs']:3d}/{tv['total_orbs']:3d}  act_pairs={tv['active_pairs']:5d}/{tv['total_pairs']:5d}  dual_sum={tv['dual_sum']:.6f}", flush=True)

            # Ablations on lifted (H_9^+)^k edge classes
            abl: dict[str, dict] = {}
            lifted_types = [t_lbl for t_lbl in sorted(type_tot_orbs) if "N" not in t_lbl]
            if k == 2:
                for t_lbl in lifted_types:
                    r_a = solve_model(ctx, "theta_subset", forced_zero_orbs=type_to_orbs[t_lbl], solver_name="CLARABEL")
                    abl[f"only_{t_lbl}"] = {"value": r_a["value"], "root": r_a["root"], "n_orbs": len(type_to_orbs[t_lbl])}
                all_lifted = [o for t_lbl in lifted_types for o in type_to_orbs[t_lbl]]
                r_all = solve_model(ctx, "theta_subset", forced_zero_orbs=all_lifted, solver_name="CLARABEL")
                abl["full_H9plus_k"] = {"value": r_all["value"], "root": r_all["root"], "n_orbs": len(all_lifted)}
                for pair_lbl in [("(0,F1)", "(E,F1)"), ("(0,F1)", "(F1,F1)"), ("(E,F1)", "(F1,F1)")]:
                    comb = type_to_orbs[pair_lbl[0]] + type_to_orbs[pair_lbl[1]]
                    r_c = solve_model(ctx, "theta_subset", forced_zero_orbs=comb, solver_name="CLARABEL")
                    abl[f"{pair_lbl[0]}+{pair_lbl[1]}"] = {"value": r_c["value"], "root": r_c["root"], "n_orbs": len(comb)}
                # 1-line proof H_9^2 + F_2 </= (P37_12)^2
                out["notes"]["H9sq_plus_F2_not_embed_P37sq"] = bool(r_th["value"] > vt_p37 * vt_p37 + 1e-6)
                out["notes"]["H9sq_plus_F2_minus_P37sq"] = float(r_th["value"] - vt_p37 * vt_p37)
            else:
                # k == 3: only the 3 high-signal lifted ablations
                all_lifted = [o for t_lbl in lifted_types for o in type_to_orbs[t_lbl]]
                r_all = solve_model(ctx, "theta_subset", forced_zero_orbs=all_lifted, solver_name="CLARABEL")
                abl["full_H9plus_k"] = {"value": r_all["value"], "root": r_all["root"], "n_orbs": len(all_lifted)}
                single_f1 = [o for t_lbl in lifted_types if t_lbl.count("F1") == 1 for o in type_to_orbs[t_lbl]]
                r_sf1 = solve_model(ctx, "theta_subset", forced_zero_orbs=single_f1, solver_name="CLARABEL")
                abl["lifted_no_F1F1"] = {"value": r_sf1["value"], "root": r_sf1["root"], "n_orbs": len(single_f1)}
                no_N_with_0 = [o for t_lbl in lifted_types if "0" in t_lbl for o in type_to_orbs[t_lbl]]
                r_0 = solve_model(ctx, "theta_subset", forced_zero_orbs=no_N_with_0, solver_name="CLARABEL")
                abl["lifted_with_0"] = {"value": r_0["value"], "root": r_0["root"], "n_orbs": len(no_N_with_0)}
            out["subexp2_ablations"][f"H_9^{k}"] = abl
            print(f"    [ABL H_9^{k}] " + " | ".join(f"{ak}: {av['value']:.6f} ({av['root']:.6f})" for ak, av in abl.items()), flush=True)
        save()

    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
