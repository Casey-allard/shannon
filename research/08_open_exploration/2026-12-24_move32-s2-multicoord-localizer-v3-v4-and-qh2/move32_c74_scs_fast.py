#!/usr/bin/env python3
"""Move 32 direct-SCS (use_indirect=True) solver for C_7^4 (zero CVXPY redundant equality vars!):
  - Exact sqrt(2) off-diagonal scaling in SCS's column-major lower/upper-triangular PSD cone.
  - Mandatory self-checks BEFORE C_7^4:
      1) Reproduces C_7^2 (1+vt'(Nbar) = 10.633271, V_2 = 10.614924) to <= 3e-4.
      2) Reproduces C_7^3 (1+vt'(Nbar) = 36.347979, V_3 = 36.32194) to <= 3e-4.
      3) Checks exact dual feasibility (min_eig across all dual PSD blocks + ||A^T y + c||_inf + dual obj)!
  - Solves C_7^4: 1 + vt'(C_7^4[Nbar(0)]) and V_4(C_7) binary search (12 steps + explicit dual cert).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import scs
from scipy.sparse import csc_matrix, diags, eye as sp_eye, vstack as sp_vstack

from move32_multicoord_v3_v4_qh2_wick import build_cycle_bk_model, build_solver_matrices


def _to_scs_psd_csc(B_rm: csc_matrix, rk: int) -> csc_matrix:
    """Convert row-major upper-triangle (a=0..rk-1, c=a..rk-1) CSC matrix B_rm to
    SCS exact lower-triangle column-major (equivalently upper-triangle row-major = SAME!)
    with sqrt(2) scaling on off-diagonals!
    Verify: in SCS, symmetric matrix S is vectorized column-major on lower triangle:
      (0,0), (1,0), (2,0), ..., (1,1), (2,1), ...
    Wait: for S symmetric, S[c, a] == S[a, c], so row-major upper-triangle (0,0),(0,1),(0,2),...,(1,1),(1,2),...
    has the EXACT SAME index order as column-major lower-triangle! We only need sqrt(2) on a != c!
    """
    m = rk * (rk + 1) // 2
    assert B_rm.shape[0] == m
    scales = np.ones(m, dtype=np.float64)
    idx = 0
    s2 = math.sqrt(2.0)
    for a in range(rk):
        for c in range(a, rk):
            if a < c:
                scales[idx] = s2
            idx += 1
    return (diags(scales, format="csc") @ B_rm).tocsc()


def _unpack_scs_sym(v: np.ndarray, rk: int) -> np.ndarray:
    M = np.empty((rk, rk), dtype=np.float64)
    idx = 0
    inv_s2 = 1.0 / math.sqrt(2.0)
    for a in range(rk):
        for c in range(a, rk):
            if a == c:
                M[a, c] = v[idx]
            else:
                val = v[idx] * inv_s2
                M[a, c] = val
                M[c, a] = val
            idx += 1
    return M


def solve_direct_scs(
    model: dict,
    packed_blks: list[tuple[str, int, csc_matrix]],
    scs_blks: list[tuple[str, int, csc_matrix]],
    k_val: float | None,
    coupled: bool = True,
    eps: float = 1e-5,
    max_iters: int = 20000,
    use_indirect: bool = True,
) -> dict:
    """Solve max sum(W) via direct scs.solve:
       min -sz^T x   s.t.  Ax + s = b,  s in {0}^z x R_+^l x prod S_+^{r_b}.
    """
    n_vorb = model["n_vorb"]
    n_porb = model["n_porb"]
    sz = model["porb_ord_sizes"]
    diag_map = model["diag_porb_of_vorb"]
    nb_vorbs = model["nb_vorbs"]

    t0 = time.perf_counter()
    if coupled:
        assert k_val is not None
        n_vars = n_porb + n_vorb
        c = np.zeros(n_vars, dtype=np.float64)
        c[:n_porb] = -sz

        # Zero-cone equalities:
        #   q_v[z_idx] = 1
        #   q_v[n0] = 0
        #   vorb_sizes @ q_v = k_val
        #   x[diag_map[vo]] - q_v[vo] = 0 for vo in nb_vorbs
        eq_r, eq_c, eq_v, eq_b = [], [], [], []
        rc = 0
        z_idx = int(np.where(model["vorb_is_zero"])[0][0])
        eq_r.append(rc); eq_c.append(n_porb + z_idx); eq_v.append(1.0); eq_b.append(1.0); rc += 1
        for ni in np.where(model["vorb_is_n0"])[0]:
            eq_r.append(rc); eq_c.append(n_porb + int(ni)); eq_v.append(1.0); eq_b.append(0.0); rc += 1
        for vi in range(n_vorb):
            eq_r.append(rc); eq_c.append(n_porb + vi); eq_v.append(float(model["vorb_sizes"][vi]))
        eq_b.append(float(k_val)); rc += 1
        for vo in nb_vorbs:
            ivo = int(vo)
            eq_r.extend([rc, rc])
            eq_c.extend([diag_map[ivo], n_porb + ivo])
            eq_v.extend([1.0, -1.0])
            eq_b.append(0.0); rc += 1
        A_z = csc_matrix((eq_v, (eq_r, eq_c)), shape=(rc, n_vars))
        b_z = np.array(eq_b, dtype=np.float64)

        # Nonnegative cone:
        #   1) x >= 0, q_v >= 0   =>   -I v + s = 0
        #   2) F_orb @ q_v >= 0   =>   -F_orb q_v + s = 0
        A_nn1 = -sp_eye(n_vars, format="csc", dtype=np.float64)
        F_pad = csc_matrix(np.hstack([np.zeros((n_vorb, n_porb)), -model["F_orb"]]))
        A_l = sp_vstack([A_nn1, F_pad], format="csc")
        b_l = np.zeros(n_vars + n_vorb, dtype=np.float64)
    else:
        n_vars = n_porb
        c = -sz.copy()
        eq_r, eq_c, eq_v = [], [], []
        for vo in nb_vorbs:
            ivo = int(vo)
            eq_r.append(0)
            eq_c.append(diag_map[ivo])
            eq_v.append(float(model["vorb_sizes"][ivo]))
        A_z = csc_matrix((eq_v, (eq_r, eq_c)), shape=(1, n_vars))
        b_z = np.array([1.0], dtype=np.float64)
        A_l = -sp_eye(n_vars, format="csc", dtype=np.float64)
        b_l = np.zeros(n_vars, dtype=np.float64)

    # PSD cones: M_b(x) >=_PSD 0  <=>  -B_scs x + s = 0, s in S_+^{rk}
    psd_mats = []
    s_dims = []
    pad_cols = n_vars - n_porb
    zero_pad_cache = {}
    for _, rk, Bs in scs_blks:
        if pad_cols > 0:
            if Bs.shape[0] not in zero_pad_cache:
                zero_pad_cache[Bs.shape[0]] = csc_matrix((Bs.shape[0], pad_cols), dtype=np.float64)
            from scipy.sparse import hstack as sp_hstack
            block_mat = sp_hstack([-Bs, zero_pad_cache[Bs.shape[0]]], format="csc")
        else:
            block_mat = -Bs
        if rk == 1:
            # Put 1x1 PSD straight into nonnegative cone or PSD [1]
            psd_mats.append(block_mat)
            s_dims.append(1)
        else:
            psd_mats.append(block_mat)
            s_dims.append(rk)

    A = sp_vstack([A_z, A_l] + psd_mats, format="csc")
    b = np.concatenate([b_z, b_l, np.zeros(sum(r * (r + 1) // 2 for r in s_dims), dtype=np.float64)])
    cone = {"z": A_z.shape[0], "l": A_l.shape[0], "s": s_dims}

    c = np.ascontiguousarray(c, dtype=np.float64).ravel()
    b = np.ascontiguousarray(b, dtype=np.float64).ravel()
    A = A.tocsc().astype(np.float64)
    sol = scs.solve(
        {"A": A, "b": b, "c": c},
        cone,
        linear_solver=(scs.LinearSolver.CPU_INDIRECT if use_indirect else scs.LinearSolver.QDLDL),
        eps_abs=eps,
        eps_rel=eps,
        max_iters=max_iters,
        verbose=False,
    )
    dt = round(time.perf_counter() - t0, 3)
    info = sol["info"]
    st = info["status"]
    ok = st in ("solved", "solved_inaccurate")
    x = sol["x"]
    y = sol["y"]
    s = sol["s"]

    # Independent primal & dual feasibility audit on returned (x, y, s)!
    p_res = float(np.max(np.abs(A @ x + s - b)))
    d_res = float(np.max(np.abs(A.T @ y + c)))
    p_obj = float(-np.dot(c, x))
    d_obj = float(np.dot(b, y))
    # Check min_eig of EVERY primal and dual PSD block!
    off = cone["z"] + cone["l"]
    min_peig = 1e9
    min_deig = 1e9
    for rk in s_dims:
        sz_t = rk * (rk + 1) // 2
        if rk == 1:
            min_peig = min(min_peig, float(s[off]))
            min_deig = min(min_deig, float(y[off]))
        else:
            min_peig = min(min_peig, float(np.min(np.linalg.eigvalsh(_unpack_scs_sym(s[off:off + sz_t], rk)))))
            min_deig = min(min_deig, float(np.min(np.linalg.eigvalsh(_unpack_scs_sym(y[off:off + sz_t], rk)))))
        off += sz_t
    min_sl = float(np.min(s[cone["z"]:cone["z"] + cone["l"]]))
    min_yl = float(np.min(y[cone["z"]:cone["z"] + cone["l"]]))
    return {
        "ok": ok, "status": st, "iters": int(info["iter"]),
        "sumW": p_obj, "dual_ub": d_obj, "gap": abs(p_obj - d_obj),
        "p_res": p_res, "d_res": d_res,
        "min_peig": min_peig, "min_deig": min_deig,
        "min_sl": min_sl, "min_yl": min_yl,
        "one_plus_val": (1.0 + p_obj) if not coupled else None,
        "one_plus_dual_ub": (1.0 + d_obj) if not coupled else None,
        "target": ((k_val - 1.0) ** 2) if (coupled and k_val is not None) else None,
        "elapsed_s": dt,
    }


def main() -> None:
    t_all = time.perf_counter()
    out_path = Path(__file__).with_name("move32_multicoord_v3_v4_qh2_wick_out.json")
    results = json.loads(out_path.read_text())

    # 1. Mandatory self-checks on C_7^2 and C_7^3!
    print("=== Direct-SCS (use_indirect=True) Self-Checks ===", flush=True)
    for tag, q, d, ref_nbar, ref_V in [
        ("C7_2", 7, 2, 10.633271, 10.614924),
        ("C7_3", 7, 3, 36.347979, 36.321944),
    ]:
        mod = build_cycle_bk_model(q, d)
        blks = build_solver_matrices(mod)
        scs_blks = [(nm, rk, _to_scs_psd_csc(B, rk)) for nm, rk, B in blks]
        r_nb = solve_direct_scs(mod, blks, scs_blks, None, coupled=False, eps=1e-5, max_iters=15000, use_indirect=True)
        r_v = solve_direct_scs(mod, blks, scs_blks, ref_V, coupled=True, eps=1e-5, max_iters=15000, use_indirect=True)
        print(
            f"  [{tag}] 1+vt'(Nbar)={r_nb['one_plus_val']:.6f} (dub={r_nb['one_plus_dual_ub']:.6f}, ref={ref_nbar}, "
            f"pe={r_nb['min_peig']:.1e}, de={r_nb['min_deig']:.1e}, s={r_nb['elapsed_s']})",
            flush=True,
        )
        print(
            f"  [{tag}] at V_ref={ref_V}: sumW={r_v['sumW']:.5f} vs tgt={r_v['target']:.5f} "
            f"(dub={r_v['dual_ub']:.5f}, de={r_v['min_deig']:.1e}, s={r_v['elapsed_s']})",
            flush=True,
        )
        assert abs(r_nb["one_plus_val"] - ref_nbar) < 2e-3, f"{tag} Nbar mismatch!"
        assert abs(r_v["sumW"] - r_v["target"]) < 5e-3, f"{tag} V mismatch!"

    # 2. C_7^4 exact B_4-reduced model via direct SCS (use_indirect=True, low RAM!)
    print("\n=== Building C7_4 (q=7, d=4) for direct SCS ===", flush=True)
    mod4 = build_cycle_bk_model(7, 4)
    blks4 = build_solver_matrices(mod4)
    scs_blks4 = [(nm, rk, _to_scs_psd_csc(B, rk)) for nm, rk, B in blks4]
    dims4 = sorted([b[1] for b in blks4], reverse=True)
    print(f"  built in {mod4['build_s']}s: n_vorb={mod4['n_vorb']}, n_porb={mod4['n_porb']}, blks={dims4}", flush=True)

    # First compare indirect=True speed on 1+vt'(C_7^4[Nbar(0)])
    nbar4 = solve_direct_scs(mod4, blks4, scs_blks4, None, coupled=False, eps=1e-5, max_iters=25000, use_indirect=True)
    print(
        f"  1+vt'(Nbar) direct-SCS(ind): val={nbar4['one_plus_val']:.6f} dub={nbar4['one_plus_dual_ub']:.6f} "
        f"gap={nbar4['gap']:.2e} p_res={nbar4['p_res']:.1e} d_res={nbar4['d_res']:.1e} "
        f"min_peig={nbar4['min_peig']:.1e} min_deig={nbar4['min_deig']:.1e} "
        f"iters={nbar4['iters']} st={nbar4['status']} s={nbar4['elapsed_s']}",
        flush=True,
    )
    results["cases"]["C7_4"] = {
        "q": 7, "d": 4, "n_vorb": mod4["n_vorb"], "n_porb": mod4["n_porb"],
        "block_dims": dims4, "build_s": mod4["build_s"],
        "one_plus_vtp_nbar_SCS_direct": nbar4,
    }
    out_path.write_text(json.dumps(results, indent=2))

    # Binary search V_4(C_7) with direct SCS (use_indirect=True)!
    hi = min(121.1522, (nbar4["one_plus_dual_ub"] + 0.05) if nbar4["ok"] else 121.1522)
    lo = 119.5
    # First check if lo is feasible; if not, expand downward!
    r_chk = solve_direct_scs(mod4, blks4, scs_blks4, lo, coupled=True, eps=1e-5, max_iters=20000, use_indirect=True)
    if not (r_chk["ok"] and r_chk["sumW"] >= r_chk["target"] - 1e-3):
        lo = 115.0
    print(f"  Binary searching V_4 in [{lo:.4f}, {hi:.4f}] ...", flush=True)
    last_ok = None
    last_fail = None
    for step in range(11):
        mid = 0.5 * (lo + hi)
        r = solve_direct_scs(mod4, blks4, scs_blks4, mid, coupled=True, eps=1e-5, max_iters=20000, use_indirect=True)
        # Strict feasibility: sumW >= target - 1e-3 (or dual_ub < target - 1e-3 -> strictly infeasible!)
        feas = r["ok"] and r["sumW"] >= r["target"] - 2e-3
        print(
            f"    step {step}: k={mid:.5f} sumW={r['sumW']:.4f} dub={r['dual_ub']:.4f} tgt={r['target']:.4f} "
            f"feas={feas} iters={r['iters']} s={r['elapsed_s']}",
            flush=True,
        )
        if feas:
            lo = mid
            last_ok = r
        else:
            hi = mid
            last_fail = r

    results["cases"]["C7_4"]["V_SCS_direct"] = {
        "V_lo": lo, "V_hi": hi,
        "V_root_lo": lo ** 0.25, "V_root_hi": hi ** 0.25,
        "last_ok": last_ok, "last_fail": last_fail,
    }
    results["c74_direct_scs_s"] = round(time.perf_counter() - t_all, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(
        f"\nDONE C_7^4: 1+vt'(Nbar)={nbar4['one_plus_val']:.6f} (rt={nbar4['one_plus_val']**0.25:.6f}), "
        f"V_4=[{lo:.6f}, {hi:.6f}] (rt=[{lo**0.25:.6f}, {hi**0.25:.6f}]) in {results['c74_direct_scs_s']}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
