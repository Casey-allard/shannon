#!/usr/bin/env python3
"""Move 30B (32-core wick edition — Theorem 30B-1: Nonnegative Sandwich Lower Bound on lim vartheta'(H^k)^{1/k}):
  Theorem 30B-1:
    For any graph H, define the Real Sandwich SDP:
      vt'_sand(H) := max <J, X>  s.t.  X >=_PSD 0, Z >=_PSD 0, tr(Z) = 1,
                                       supp(X), supp(Z) <= Ebar(H) + diag, -Z <= X <= Z.
    Then for EVERY k >= 1, W_k = (Z^{otimes k} + X^{otimes k}) / (1 + tr(X)^k) is PSD,
    entrywise >= 0, zero on E(H^k), and tr(W_k) = 1. Hence:
      vt'(H) <= vt'_sand(H) <= vt'_hsand(H) <= lim_{k->inf} vt'(H^k)^{1/k} <= vt(H).
    (Hermitian version: X = X_re + i X_im >=_PSD 0, |X_{ij}| <= Z_{ij}, W_k = (Z^{otimes k} + Re(X^{otimes k})) / (1 + tr(X)^k).)

  Sub-exp 30B-1: Evaluate vt'(H), vt'_sand(H), vt'_hsand(H), vt(H), and fixed-X_0 trace ratio
                 with BOTH CLARABEL & SCS on all 10 Move 28B graphs + Haemers G_27 (SRG(27,10,1,5)).
  Sub-exp 30B-2: Explicitly verify W_1, W_2, W_3 (9, 81, 729) on H_9 (PSD, entrywise >= 0, edges = 0, tr = 1)
                 and compute exact B_2-reduced vt'_sand(H_9^2)^{1/2} (CLARABEL + SCS).
  Sub-exp 30B-3: Dual anatomy of vt'_sand(H_9) (which non-edges bind in -Z <= X <= Z!).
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
from scipy.sparse import csc_matrix


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    return A


def _solve(prob: cp.Problem, solver_name: str, tol: float = 1e-9) -> dict:
    t0 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if solver_name == "CLARABEL":
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol, max_threads=32)
        elif solver_name == "SCS":
            prob.solve(solver=cp.SCS, eps=1e-7, max_iters=50000)
        else:
            raise ValueError(solver_name)
    return {"solver": solver_name, "status": str(prob.status), "value": float(prob.value), "elapsed_s": round(time.perf_counter() - t0, 3)}


def solve_vt(A: np.ndarray) -> tuple[float, np.ndarray]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    _solve(prob, "CLARABEL")
    return float(prob.value), np.array(X.value, dtype=np.float64)


def solve_vtp(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, X >= 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    _solve(prob, "CLARABEL")
    return float(prob.value)


def solve_sand_real(A: np.ndarray, solver_name: str = "CLARABEL") -> dict:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    Z = cp.Variable((n, n), symmetric=True)
    c_pos = (Z - X >= 0)
    c_neg = (Z + X >= 0)
    cons = [X >> 0, Z >> 0, cp.trace(Z) == 1.0, c_pos, c_neg]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
                cons.append(Z[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    r = _solve(prob, solver_name)
    r["X"] = np.array(X.value, dtype=np.float64)
    r["Z"] = np.array(Z.value, dtype=np.float64)
    r["dual_pos"] = np.array(c_pos.dual_value, dtype=np.float64) if c_pos.dual_value is not None else np.zeros((n, n))
    r["dual_neg"] = np.array(c_neg.dual_value, dtype=np.float64) if c_neg.dual_value is not None else np.zeros((n, n))
    return r


def solve_sand_herm(A: np.ndarray, solver_name: str = "CLARABEL") -> dict:
    n = A.shape[0]
    Xr = cp.Variable((n, n), symmetric=True)
    Xi = cp.Variable((n, n))
    Z = cp.Variable((n, n), symmetric=True)
    H = cp.bmat([[Xr, -Xi], [Xi, Xr]])
    cons = [H >> 0, Z >> 0, cp.trace(Z) == 1.0, Xi + Xi.T == 0]
    for i in range(n):
        cons.append(Xr[i, i] <= Z[i, i])
        cons.append(Xr[i, i] >= 0)
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(Xr[i, j] == 0.0)
                cons.append(Xi[i, j] == 0.0)
                cons.append(Z[i, j] == 0.0)
            else:
                cons.append(cp.norm(cp.hstack([Xr[i, j], Xi[i, j]])) <= Z[i, j])
    prob = cp.Problem(cp.Maximize(cp.sum(Xr)), cons)
    return _solve(prob, solver_name)


def fixed_x0_trace_ratio(A: np.ndarray, X0: np.ndarray, vt_val: float) -> dict:
    n = A.shape[0]
    absX = np.abs(X0)
    Z = cp.Variable((n, n), symmetric=True)
    cons = [Z >> 0, Z >= absX]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(Z[i, j] == 0.0)
    prob = cp.Problem(cp.Minimize(cp.trace(Z)), cons)
    _solve(prob, "CLARABEL")
    t_min = float(prob.value)
    return {"t_min": t_min, "vt_over_t_min": vt_val / t_min}


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(na, dtype=np.int64), B + np.eye(nb, dtype=np.int64)) - np.eye(na * nb, dtype=np.int64)


def find_involution(A: np.ndarray) -> tuple[int, ...]:
    n = A.shape[0]
    ident = tuple(range(n))
    degs = [int(np.sum(A[i])) for i in range(n)]
    order = sorted(range(n), key=lambda v: (-degs[v], v))
    perm = [-1] * n
    used = 0
    found = []

    def dfs(idx: int) -> None:
        nonlocal used
        if idx == n:
            t = tuple(perm)
            if t != ident and all(t[t[i]] == i for i in range(n)):
                found.append(t)
            return
        v = order[idx]
        for w in range(n):
            if ((used >> w) & 1) or degs[w] != degs[v]:
                continue
            if all(A[v, order[j]] == A[w, perm[order[j]]] for j in range(idx)):
                perm[v] = w
                used |= 1 << w
                dfs(idx + 1)
                used ^= 1 << w
                perm[v] = -1

    dfs(0)
    return found[0]


def solve_sand_b2_h9sq(A: np.ndarray, sigma: tuple[int, ...]) -> dict:
    """Exact B_2-reduced Real Sandwich SDP vartheta'_sand(H_9^2)."""
    n = A.shape[0]
    # Build involution eigenbasis
    plus_cols, minus_cols, seen = [], [], set()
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
            vp = np.zeros(n); vp[i] = s; vp[j] = s
            vm = np.zeros(n); vm[i] = s; vm[j] = -s
            plus_cols.append(vp); minus_cols.append(vm)
            seen.add(i); seen.add(j)
    Qp = np.column_stack(plus_cols)
    Qm = np.column_stack(minus_cols)
    np_, nm_ = Qp.shape[1], Qm.shape[1]

    A2 = strong_prod(A, A)
    N = n * n
    g_list = list(itertools.product([(0, 1), (1, 0)], itertools.product((0, 1), repeat=2)))
    g_map = []
    for pm, fl in g_list:
        mp = np.empty(N, dtype=np.int64)
        for u in range(n):
            for v in range(n):
                tp = (u, v)
                a = sigma[tp[pm[0]]] if fl[0] else tp[pm[0]]
                b = sigma[tp[pm[1]]] if fl[1] else tp[pm[1]]
                mp[u * n + v] = a * n + b
        g_map.append(mp)

    pair_orb_arr = np.full((N, N), -1, dtype=np.int32)
    orb_size, orb_diag = [], []
    non_edges = np.argwhere(A2 == 0)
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
    n_orbs = len(orb_size)
    orb_size_arr = np.array(orb_size, dtype=np.float64)
    diag_orbs = [o for o in range(n_orbs) if orb_diag[o] == 1]
    diag_sizes = np.array([orb_size[o] for o in diag_orbs], dtype=np.float64)

    def s2_irreps(d: int) -> list[np.ndarray]:
        D = d * d
        P = np.zeros((D, D))
        for a in range(d):
            for b in range(d):
                P[b * d + a, a * d + b] = 1.0
        out = []
        for sgn in (1.0, -1.0):
            E = 0.5 * (np.eye(D) + sgn * P)
            ev, vc = np.linalg.eigh(E)
            keep = ev > 0.5
            if np.any(keep):
                out.append(vc[:, keep])
        return out

    blk_bases = []
    for jp, jm in [(2, 0), (1, 1), (0, 2)]:
        U_base = np.array([[1.0]])
        for _ in range(jp):
            U_base = np.kron(U_base, Qp)
        for _ in range(jm):
            U_base = np.kron(U_base, Qm)
        bp = s2_irreps(np_) if jp == 2 else [np.eye(np_ if jp == 1 else 1)]
        bm = s2_irreps(nm_) if jm == 2 else [np.eye(nm_ if jm == 1 else 1)]
        for Vp in bp:
            for Vm in bm:
                blk_bases.append(U_base @ np.kron(Vp, Vm))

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
    for U_blk in blk_bases:
        mb = U_blk.shape[1]
        Uu, Uw = U_blk[u_arr, :], U_blk[w_arr, :]
        rs, cs, vs = [], [], []
        for a in range(mb):
            ua, wa = Uu[:, a], Uw[:, a]
            for b in range(a, mb):
                wt = ua * Uw[:, b] + np.where(is_off, wa * Uu[:, b], 0.0)
                bc = np.bincount(o_arr, weights=wt, minlength=n_orbs)
                nz = np.where(np.abs(bc) > 1e-13)[0]
                if nz.size > 0:
                    rs.append(np.full(nz.size, a + b * mb, dtype=np.int64))
                    cs.append(nz)
                    vs.append(bc[nz])
                    if a != b:
                        rs.append(np.full(nz.size, b + a * mb, dtype=np.int64))
                        cs.append(nz)
                        vs.append(bc[nz])
        if rs:
            P_blocks.append((mb, csc_matrix((np.concatenate(vs), (np.concatenate(rs), np.concatenate(cs))), shape=(mb * mb, n_orbs))))

    x = cp.Variable(n_orbs)
    z = cp.Variable(n_orbs)
    cons = [diag_sizes @ z[diag_orbs] == 1.0, z - x >= 0, z + x >= 0]
    for mb, P_blk in P_blocks:
        cons.append(cp.reshape(P_blk @ x, (mb, mb), order="F") >> 0)
        cons.append(cp.reshape(P_blk @ z, (mb, mb), order="F") >> 0)
    prob = cp.Problem(cp.Maximize(orb_size_arr @ x), cons)
    r_cl = _solve(prob, "CLARABEL", tol=1e-8)
    r_scs = _solve(prob, "SCS")
    return {
        "n_orbs": n_orbs,
        "clarabel": r_cl["value"], "clarabel_root": math.sqrt(r_cl["value"]), "clarabel_s": r_cl["elapsed_s"],
        "scs": r_scs["value"], "scs_root": math.sqrt(r_scs["value"]), "cl_scs_diff": abs(r_cl["value"] - r_scs["value"]),
    }


def main() -> None:
    t0 = time.perf_counter()
    work_dir = Path(__file__).resolve().parent
    out_path = work_dir / "move30b_schrijver_sandwich_limit_thm_wick_out.json"

    m28b_path = work_dir / "move28b_h9_schrijver_dual_and_alpha4_wick_out.json"
    if not m28b_path.exists():
        m28b_path = Path(__file__).resolve().parents[1] / "2026-12-24_move28-u1-chernoff-circpsd-and-h9-schrijver-dual-alpha4" / "move28b_h9_schrijver_dual_and_alpha4_wick_out.json"
    with open(m28b_path) as f:
        d28b = json.load(f)
    sd28 = d28b["subexp1_schrijver_duals"]

    graphs = [(k, np.array(sd28[k]["A"], dtype=np.int64)) for k in ("C_5", "C_7", "H_8", "P29_12", "P37_12", "H_9", "SA_v9_7", "SA_v10_3", "H_12b", "H_12")]
    graphs.append(("G_27", build_g27()))

    out: dict = {"subexp1_sandwich": {}, "subexp2_h9_Wk": {}, "subexp2_h9_sq_sand": {}, "subexp3_h9_dual": {}, "h9_XZ": {}}

    print("=== Sub-exp 30B-1: Theorem 30B-1 Real & Hermitian Sandwich Lower Bounds ===", flush=True)
    print(f"  {'Graph':9s} | {'vt\'(H)':10s} | {'vt\'_sand':10s} | {'vt\'_hsand':10s} | {'vt(H)':10s} | {'gap_closed':10s} | {'cl-scs':8s} | {'X0/t_min':9s}", flush=True)
    h9_sand = None
    for name, A in graphs:
        vt, X0 = solve_vt(A)
        vtp = solve_vtp(A)
        sr_cl = solve_sand_real(A, "CLARABEL")
        sr_scs = solve_sand_real(A, "SCS")
        sh_cl = solve_sand_herm(A, "CLARABEL")
        fx0 = fixed_x0_trace_ratio(A, X0, vt)
        gap = vt - vtp
        closed = (sr_cl["value"] - vtp) / gap * 100.0 if gap > 1e-6 else 100.0
        cl_scs_d = abs(sr_cl["value"] - sr_scs["value"])
        print(f"  {name:9s} | {vtp:10.7f} | {sr_cl['value']:10.7f} | {sh_cl['value']:10.7f} | {vt:10.7f} | {closed:9.3f}% | {cl_scs_d:8.1e} | {fx0['vt_over_t_min']:9.6f}", flush=True)
        out["subexp1_sandwich"][name] = {
            "n": int(A.shape[0]),
            "vt": vt, "vtp": vtp, "gap": gap,
            "vt_sand": sr_cl["value"], "vt_sand_scs": sr_scs["value"], "cl_scs_diff": cl_scs_d,
            "vt_hsand": sh_cl["value"], "gap_closed_pct": closed,
            "X0_min_entry": float(np.min(X0)),
            "X0_n_neg": int(np.sum(X0 < -1e-7)),
            "fixed_X0_ratio": fx0,
        }
        if name == "H_9":
            h9_sand = (A, sr_cl)
            out["h9_XZ"] = {
                "A": A.tolist(),
                "X": sr_cl["X"].tolist(),
                "Z": sr_cl["Z"].tolist(),
                "tr_X": float(np.trace(sr_cl["X"])),
                "tr_Z": float(np.trace(sr_cl["Z"])),
                "sum_X": float(np.sum(sr_cl["X"])),
                "sum_Z": float(np.sum(sr_cl["Z"])),
            }

    # Sub-exp 30B-2: Explicit W_1, W_2, W_3 verification & B_2-reduced vt'_sand(H_9^2)
    print("\n=== Sub-exp 30B-2: Explicit W_k Verification & vt'_sand(H_9^2) ===", flush=True)
    assert h9_sand is not None
    A9, sr9 = h9_sand
    X9, Z9 = sr9["X"], sr9["Z"]
    trX = float(np.trace(X9))
    Xk, Zk, Ak = X9.copy(), Z9.copy(), A9.copy()
    for k in (1, 2, 3):
        if k > 1:
            Xk = np.kron(Xk, X9)
            Zk = np.kron(Zk, Z9)
            Ak = strong_prod(Ak, A9)
        Wk = (Zk + Xk) / (1.0 + trX ** k)
        min_ev = float(np.min(np.linalg.eigvalsh(0.5 * (Wk + Wk.T))))
        min_en = float(np.min(Wk))
        max_ed = float(np.max(np.abs(Wk[Ak == 1])))
        tr_w = float(np.trace(Wk))
        sum_w = float(np.sum(Wk))
        root_w = sum_w ** (1.0 / k)
        out["subexp2_h9_Wk"][f"k={k}"] = {
            "dim": int(Wk.shape[0]), "min_eig": min_ev, "min_entry": min_en,
            "max_edge_entry": max_ed, "trace": tr_w, "sum_W": sum_w, "root": root_w,
        }
        print(f"  [W_{k}] dim={Wk.shape[0]:3d}: min_eig={min_ev:.2e}, min_entry={min_en:.2e}, max_edge={max_ed:.2e}, tr={tr_w:.12f}, <J,W_{k}>={sum_w:.7f} (rt={root_w:.7f})", flush=True)

    sig9 = find_involution(A9)
    out["subexp2_h9_sq_sand"] = solve_sand_b2_h9sq(A9, sig9)
    sq = out["subexp2_h9_sq_sand"]
    print(f"  [H_9^2 SAND] vt'_sand(H_9^2)={sq['clarabel']:.7f} (rt={sq['clarabel_root']:.7f}, diff={sq['cl_scs_diff']:.1e}, {sq['clarabel_s']}s)", flush=True)

    # Sub-exp 30B-3: Dual anatomy of vt'_sand(H_9)
    print("\n=== Sub-exp 30B-3: Dual Anatomy of vt'_sand(H_9) ===", flush=True)
    dp = 0.5 * (sr9["dual_pos"] + sr9["dual_pos"].T)
    dn = 0.5 * (sr9["dual_neg"] + sr9["dual_neg"].T)
    act_pos, act_neg = [], []
    for i in range(9):
        for j in range(i, 9):
            if A9[i, j] == 0:
                if dp[i, j] > 1e-5:
                    act_pos.append([i, j, float(dp[i, j])])
                if dn[i, j] > 1e-5:
                    act_neg.append([i, j, float(dn[i, j])])
    out["subexp3_h9_dual"] = {"active_Z_minus_X": act_pos, "active_Z_plus_X": act_neg, "n_pos": len(act_pos), "n_neg": len(act_neg)}
    print(f"  active (Z-X>=0): {len(act_pos)} pairs | active (Z+X>=0): {len(act_neg)} pairs: {act_neg[:10]}", flush=True)

    out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
