#!/usr/bin/env python3
"""
Exact all-19-block d=4 3-point Terwilliger SDP via SCS 3.4.0 (direct column-major svec),
calibrated first against Clarabel on d=3!

Computes:
  (1) Calibration: d=3 P_3(theta) Phi_3, P_3(3.30) Phi_3, Boolean theta_3(C_7^3)
  (2) d=4 P_4(theta): exact all-19-block 3-point Terwilliger Phi_4, Psi_4, minE_4
  (3) d=4 P_4(3.30): exact all-19-block 3-point Terwilliger Phi_4, Psi_4, minE_4
  (4) d=4 Boolean theta_3(C_7^4)
Every solution records primal/dual objectives, duality gap, primal/dual residuals,
min primal eig, min dual eig, and max equality residual.
"""
from __future__ import annotations

import gc
import json
import math
import time
from itertools import combinations_with_replacement, permutations, product
from typing import Any

import numpy as np
import scipy.sparse as sp
import scs

import terwilliger_core as tc

THETA7 = tc.THETA7
SQRT2 = tc.SQRT2


def check_scs_receipt(sol: dict[str, Any], cones: dict[str, Any], A: sp.csc_matrix, b: np.ndarray, c: np.ndarray) -> dict[str, Any]:
    x = np.asarray(sol["x"], dtype=float)
    s = np.asarray(sol["s"], dtype=float)
    y = np.asarray(sol["y"], dtype=float)
    info = sol["info"]
    n_eq = int(cones.get("z", 0))
    n_nn = int(cones.get("l", 0))
    prim_res = float(np.max(np.abs(A @ x + s - b)))
    dual_res = float(np.max(np.abs(A.T @ y + c)))
    eq_res = float(np.max(np.abs(s[:n_eq]))) if n_eq > 0 else 0.0
    min_nn_s = float(np.min(s[n_eq:n_eq + n_nn])) if n_nn > 0 else 0.0
    min_nn_y = float(np.min(y[n_eq:n_eq + n_nn])) if n_nn > 0 else 0.0
    off = n_eq + n_nn
    min_peig = float("inf")
    min_deig = float("inf")
    for dim in cones.get("s", []):
        sz = dim * (dim + 1) // 2
        sv = s[off:off + sz]
        yv = y[off:off + sz]
        if not (np.all(np.isfinite(sv)) and np.all(np.isfinite(yv))):
            min_peig = float("nan")
            min_deig = float("nan")
            break
        Mp = tc.smat_cm(sv, dim)
        Md = tc.smat_cm(yv, dim)
        ep = float(np.linalg.eigvalsh(Mp)[0])
        ed = float(np.linalg.eigvalsh(Md)[0])
        if ep < min_peig:
            min_peig = ep
        if ed < min_deig:
            min_deig = ed
        off += sz
    assert off == len(s)
    return {
        "solver": "SCS",
        "status": str(info["status"]),
        "iterations": int(info["iter"]),
        "solve_time_s": round(float(info["solve_time"]) / 1000.0, 3),
        "obj_primal": float(info["pobj"]),
        "obj_dual": float(info["dobj"]),
        "duality_gap": float(abs(info["pobj"] - info["dobj"])),
        "scs_res_pri": float(info["res_pri"]),
        "scs_res_dual": float(info["res_dual"]),
        "max_eq_residual": max(eq_res, prim_res),
        "max_dual_stationarity_residual": dual_res,
        "min_nonneg_s": min_nn_s,
        "min_nonneg_y": min_nn_y,
        "min_primal_eig": min_peig,
        "min_dual_eig": min_deig,
    }


def build_Pd_system(alg: tc.TerwilligerBd, rho: float, restrict_A0: bool = True) -> dict[str, Any]:
    """Build reusable SCS/Clarabel system (A, b, cones, meta) for P_d(rho) all blocks."""
    t0 = time.perf_counter()
    m, N, d = alg.m, alg.N, alg.d
    c = (rho / m) ** d
    is_theta = abs(rho - THETA7) < 1e-12
    assert (not restrict_A0) or is_theta

    coords = np.array(list(product(range(m), repeat=d)), dtype=int)
    pows = m ** np.arange(d - 1, -1, -1, dtype=int)
    circ = np.minimum(coords, m - coords)
    v_oid_arr = np.array([alg.v_oid[tuple(sorted(r))] for r in circ], dtype=int)
    v_reps = [coords[np.where(v_oid_arr == i)[0][0]] for i in range(alg.n2)]
    F_orb = np.zeros((alg.n2, alg.n2))
    for ci in range(alg.n2):
        chi = v_reps[ci]
        vals = np.cos(2.0 * math.pi * (coords @ chi) / m)
        F_orb[ci] = np.bincount(v_oid_arr, weights=vals, minlength=alg.n2)
    clq_coords = coords[np.all((coords == 0) | (coords == 1), axis=1)]
    C_orb = np.zeros((alg.n2, alg.n2))
    for wi in range(alg.n2):
        u_idx = ((v_reps[wi][None, :] + clq_coords) % m) @ pows
        C_orb[wi] = np.bincount(v_oid_arr[u_idx], minlength=alg.n2)
    diffs_clq = ((clq_coords[None, :, :] - clq_coords[:, None, :]) % m).reshape(-1, d)
    CC_orb = np.zeros((alg.n2, alg.n2))
    for wi in range(alg.n2):
        u_idx = ((v_reps[wi][None, :] + diffs_clq) % m) @ pows
        CC_orb[wi] = np.bincount(v_oid_arr[u_idx], minlength=alg.n2)

    c_pi = math.cos(math.pi / m)
    lam1 = np.array([1.0 + math.cos(2.0 * math.pi * k / m) / c_pi for k in range(m)])
    lam1[3] = 0.0; lam1[4] = 0.0
    lam_orb = np.array([float(np.prod(lam1[list(vo)])) for vo in alg.v_orbs])
    R_rho = ((m / THETA7) ** d) * (rho ** d) * (THETA7 ** d - rho ** d)

    n2, n3 = alg.n2, alg.n3
    nz = n2 + n3
    eq_rows, eq_rhs = [], []
    ineq_rows, ineq_rhs = [], []

    r = np.zeros(nz); r[:n2] = alg.v_sizes; eq_rows.append(r); eq_rhs.append(N * c * c)
    for i in range(n2):
        r = np.zeros(nz); r[i] = 1.0; ineq_rows.append(r); ineq_rhs.append(c)
    for wi in range(n2):
        r = np.zeros(nz); r[:n2] = C_orb[wi]; ineq_rows.append(r); ineq_rhs.append(c)
        r = np.zeros(nz); r[:n2] = -CC_orb[wi]; ineq_rows.append(r); ineq_rhs.append(1.0 - 2.0 * (2 ** d) * c)
    for ci in range(n2):
        r = np.zeros(nz); r[:n2] = -F_orb[ci]; ineq_rows.append(r); ineq_rhs.append(0.0)
    if is_theta:
        for ci in np.where(alg.v_is_b0_non0)[0]:
            r = np.zeros(nz); r[:n2] = F_orb[ci]; eq_rows.append(r); eq_rhs.append(0.0)
    else:
        w_lov = np.where(alg.v_is_b0_non0, alg.v_sizes * lam_orb, 0.0)
        r = np.zeros(nz); r[:n2] = w_lov @ F_orb; ineq_rows.append(r); ineq_rhs.append(R_rho / N)
    for vi in range(n2):
        r = np.zeros(nz); r[n2 + alg.v_to_m3_0v[vi]] = 1.0; r[vi] = -1.0
        ineq_rows.append(r); ineq_rhs.append(0.0)

    # Precompute _ms_proj_mats cache by (k, lam, par)
    proj_cache: dict[tuple[int, tuple[int, ...], str], np.ndarray] = {}
    for blk in alg.blocks:
        ke, ko = blk["ke"], blk["ko"]
        k1 = (ke, blk["lam"], "e")
        if k1 not in proj_cache:
            proj_cache[k1] = alg._ms_proj_mats(ke, blk["lam"], "e", "fourier")
        k2 = (ko, blk["mu"], "o")
        if k2 not in proj_cache:
            proj_cache[k2] = alg._ms_proj_mats(ko, blk["mu"], "o", "fourier")
    print(f"  d={d} rho={rho:.5f}: cached {len(proj_cache)} ms_proj tensors in {time.perf_counter()-t0:.2f}s", flush=True)

    # Precompute ms_pair -> m3 oid map for each (ke, ko) split!
    oid_table_cache: dict[tuple[int, int], tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for w in range(d + 1):
        ke, ko = d - w, w
        ms_e = alg._ms_lists[ke]
        ms_o = alg._ms_lists[ko]
        ne_ms, no_ms = len(ms_e), len(ms_o)
        # Flatten all pairs (ie, io) -> oid
        oids = np.empty((ne_ms, no_ms), dtype=np.int32)
        for ie, te in enumerate(ms_e):
            for io, to in enumerate(ms_o):
                oids[ie, io] = alg.m3_map[tuple(sorted(te + to))]
        oid_table_cache[(ke, ko)] = oids
    print(f"  d={d} rho={rho:.5f}: built oid split tables in {time.perf_counter()-t0:.2f}s", flush=True)

    psd_A, psd_b, psd_dims = [], [], []
    lov_row = np.zeros(nz)
    # Build each block cleanly and compactly using grouped svec triplets!
    for bi, blk in enumerate(alg.blocks):
        tb = time.perf_counter()
        ke, ko, kb = blk["ke"], blk["ko"], blk["k"]
        se, so = blk["se"], blk["so"]
        Me_all = proj_cache[(ke, blk["lam"], "e")]
        Mo_all = proj_cache[(ko, blk["mu"], "o")]
        oids = oid_table_cache[(ke, ko)]
        V_A0, V_B0 = blk["V_A0"], blk["V_B0"]
        P = V_A0 if is_theta else np.eye(kb)
        kp = P.shape[0]
        if kp == 0:
            continue
        # Accumulate X0 projected into P (or full for eq/lov)
        # Notice: for B0 equality, we only need V_B0 @ X0 @ P^T == 0 AND V_B0 @ X0 @ V_B0^T == 0
        # Accumulate X0 in full block ONLY where needed, vectorized by nonzero masks!
        # Wait: even faster! Compute X0 directly as sparse dictionary of (oid -> K_full)
        # by iterating over ie (nonzero Me) and io (nonzero Mo)!
        # For d=4, w=0 (ke=4, ko=0), ne_ms=20475, no_ms=1 -> 20475 ops!
        # For d=4, w=1 (ke=3, ko=1), ne_ms=2925, no_ms=25 -> 73125 ops!
        # Vectorize by looping over io (<=325) and accumulating Me_all -> still fast if we pre-project!
        x0_dict: dict[int, np.ndarray] = {}
        # Fast inner loop: for each unique (ie, io)
        if ko <= ke:
            for io in range(len(alg._ms_lists[ko])):
                Mo = Mo_all[io]
                if not np.any(Mo):
                    continue
                oid_col = oids[:, io]
                for ie in range(len(alg._ms_lists[ke])):
                    Me = Me_all[ie]
                    if not np.any(Me):
                        continue
                    oid = int(oid_col[ie])
                    K = (Me[:, None, :, None] * Mo[None, :, None, :]).reshape(kb, kb)
                    if oid in x0_dict:
                        x0_dict[oid] += K
                    else:
                        x0_dict[oid] = K
        else:
            for ie in range(len(alg._ms_lists[ke])):
                Me = Me_all[ie]
                if not np.any(Me):
                    continue
                oid_row = oids[ie, :]
                for io in range(len(alg._ms_lists[ko])):
                    Mo = Mo_all[io]
                    if not np.any(Mo):
                        continue
                    oid = int(oid_row[io])
                    K = (Me[:, None, :, None] * Mo[None, :, None, :]).reshape(kb, kb)
                    if oid in x0_dict:
                        x0_dict[oid] += K
                    else:
                        x0_dict[oid] = K

        for o in list(x0_dict.keys()):
            K = x0_dict[o]
            x0_dict[o] = 0.5 * (K + K.T)

        if is_theta and V_B0.shape[0] > 0:
            # Exact B0\{0} zero rows: K @ V_B0^T == 0 (for all columns in V_B0!)
            # Only push into sparse eq list? Even faster: accumulate compact list of nonzero rows per block!
            me = np.zeros((kb * V_B0.shape[0], nz), dtype=float)
            for o, K in x0_dict.items():
                KV = K @ V_B0.T
                if np.max(np.abs(KV)) > 1e-13:
                    me[:, n2 + o] = KV.ravel()
            keep = np.linalg.norm(me, axis=1) > 1e-12
            if np.any(keep):
                eq_rows.append(me[keep])
                eq_rhs.append(np.zeros(int(np.sum(keep))))
            del me

        if (not is_theta) and V_B0.shape[0] > 0:
            lam_e = np.array([lam1[k] if k < 3 else 0.0 for k in range(alg.ne)])
            lam_o = np.array([lam1[k + 1] if (k + 1) < 3 else 0.0 for k in range(alg.no)])
            ve = np.array([1.0])
            for _ in range(ke):
                ve = np.kron(ve, lam_e)
            vo = np.array([1.0])
            for _ in range(ko):
                vo = np.kron(vo, lam_o)
            diag_lov = np.kron(ve, vo)
            if blk["is_triv"]:
                diag_lov[0] = 0.0
            K_lov_blk = (blk["B"].T * diag_lov[None, :]) @ blk["B"]
            deg = blk["deg"]
            for o, K in x0_dict.items():
                lov_row[n2 + o] += deg * float(np.sum(K_lov_blk * K))

        # Build PSD svec blocks (upper-triangle col-major)
        x_mats = alg._x_mats(blk, "fourier")
        dim = (1 + kp) if blk["is_triv"] else kp
        off = 1 if blk["is_triv"] else 0
        rr, cc, sc = tc.triu_cm_idx(dim)
        lut = np.full((dim, dim), -1, dtype=np.int32)
        lut[rr, cc] = np.arange(len(rr), dtype=np.int32)
        rl_p, cl_p, vl_p = [], [], []
        rl_m, cl_m, vl_m = [], [], []

        def push(rl, cl, vl, col: int, M: np.ndarray) -> None:
            nr, nc = np.nonzero(np.abs(M) > 1e-13)
            keep_u = nr <= nc
            nr, nc = nr[keep_u] + off, nc[keep_u] + off
            if len(nr) == 0:
                return
            idx = lut[nr, nc]
            rl.append(idx)
            cl.append(np.full(len(idx), col, dtype=np.int32))
            vl.append(-M[nr - off, nc - off] * sc[idx])

        for vi in range(n2):
            Xp = P @ x_mats[vi] @ P.T
            push(rl_m, cl_m, vl_m, vi, 0.5 * (Xp + Xp.T))
        for o, K in x0_dict.items():
            Kp = P @ K @ P.T
            Kp = 0.5 * (Kp + Kp.T)
            push(rl_p, cl_p, vl_p, n2 + o, Kp)
            push(rl_m, cl_m, vl_m, n2 + o, -Kp)

        bp_vec = np.zeros(len(rr))
        bm_vec = np.zeros(len(rr))
        if blk["is_triv"]:
            Be = blk["Be"]
            v1 = np.zeros((alg.h + 1, alg.ne))
            for a in range(alg.h + 1):
                v1[a] = alg.Ue[a] if a == 0 else (alg.Ue[a] + alg.Ue[m - a])
            ones_proj = math.sqrt(N) * (Be[0, :] @ P.T)
            eq_triv = np.zeros((kp, nz))
            for vi in range(n2):
                acc = np.zeros(alg.ne ** d)
                for perm in set(permutations(alg.v_orbs[vi])):
                    vec = v1[perm[0]]
                    for j in range(1, d):
                        vec = np.kron(vec, v1[perm[j]])
                    acc += vec
                pp = (acc @ Be) @ P.T
                eq_triv[:, vi] = -(rho ** d) * pp
                jj = np.where(np.abs(pp) > 1e-13)[0]
                if len(jj):
                    idx = lut[0, jj + 1]
                    rl_p.append(idx); cl_p.append(np.full(len(idx), vi, dtype=np.int32)); vl_p.append(-pp[jj] * SQRT2)
                    rl_m.append(idx); cl_m.append(np.full(len(idx), vi, dtype=np.int32)); vl_m.append(pp[jj] * SQRT2)
            for o, K in x0_dict.items():
                Kp = P @ K @ P.T
                eq_triv[:, n2 + o] += Kp @ ones_proj
            eq_rows.append(eq_triv)
            eq_rhs.append(np.zeros(kp))
            bp_vec[0] = c
            bm_vec[0] = 1.0 - c
            for j in range(kp):
                bm_vec[lut[0, j + 1]] = c * ones_proj[j] * SQRT2

        psd_A.append(sp.csc_matrix((np.concatenate(vl_p), (np.concatenate(rl_p), np.concatenate(cl_p))), shape=(len(rr), nz)))
        psd_b.append(bp_vec); psd_dims.append(dim)
        psd_A.append(sp.csc_matrix((np.concatenate(vl_m), (np.concatenate(rl_m), np.concatenate(cl_m))), shape=(len(rr), nz)))
        psd_b.append(bm_vec); psd_dims.append(dim)
        del x0_dict, rl_p, cl_p, vl_p, rl_m, cl_m, vl_m
        print(f"    blk {bi+1:2d}/{len(alg.blocks)} w={blk['w']} lam={blk['lam']} mu={blk['mu']} dim={dim} t={time.perf_counter()-tb:.2f}s", flush=True)

    if not is_theta:
        ineq_rows.append(lov_row); ineq_rhs.append(c * R_rho / float(N))

    # Stack eq_rows (some 1D, some 2D)
    eq_2d = [r[None, :] if r.ndim == 1 else r for r in eq_rows]
    b_eq_list = [np.array([v]) if np.ndim(v) == 0 else v for v in eq_rhs]
    A_eq_raw = np.vstack(eq_2d)
    b_eq_raw = np.concatenate(b_eq_list)
    print(f"  d={d} rho={rho:.5f}: raw eq_rows={A_eq_raw.shape}, running QR dedup...", flush=True)
    # Note: for d=4, QR on (3000+, 3704) takes ~1-3s!
    if d <= 3:
        A_eq, b_eq = tc.indep_rows(A_eq_raw, b_eq_raw, tol=1e-9)
    else:
        # Remove exact zero rows first, then SVD/QR
        rn = np.linalg.norm(A_eq_raw, axis=1)
        A_eq_raw = A_eq_raw[rn > 1e-10]
        b_eq_raw = b_eq_raw[rn > 1e-10]
        A_eq, b_eq = tc.indep_rows(A_eq_raw, b_eq_raw, tol=1e-8)
    del eq_rows, eq_2d, A_eq_raw
    gc.collect()
    print(f"  d={d} rho={rho:.5f}: indep eq={A_eq.shape[0]}/{nz}", flush=True)

    A_in = np.array(ineq_rows, dtype=float)
    b_in = np.array(ineq_rhs, dtype=float)
    A_sdp = sp.vstack([sp.csc_matrix(A_eq), -sp.eye(nz, format="csc"), sp.csc_matrix(A_in)] + psd_A, format="csc")
    b_sdp = np.concatenate([b_eq, np.zeros(nz), b_in] + psd_b)
    cones = {"z": int(len(b_eq)), "l": int(nz + len(b_in)), "s": psd_dims}
    print(f"  SYSTEM READY: A={A_sdp.shape}, nnz={A_sdp.nnz}, z={cones['z']}, l={cones['l']}, s_cnt={len(psd_dims)}, max_s={max(psd_dims)}, build={time.perf_counter()-t0:.2f}s", flush=True)
    return {"A": A_sdp, "b": b_sdp, "cones": cones, "n2": n2, "nz": nz, "c": c, "wt_edge": alg.wt_edge, "wt_psi": alg.wt_psi}


def solve_obj(sys_d: dict[str, Any], obj: str, eps: float = 1e-6, max_iters: int = 10000) -> dict[str, Any]:
    nz, n2, c = sys_d["nz"], sys_d["n2"], sys_d["c"]
    q = np.zeros(nz)
    if obj == "Phi":
        q[0] = -1.0 / c; sign = -1.0
    elif obj == "Psi":
        q[:n2] = -sys_d["wt_psi"] / c; sign = -1.0
    elif obj == "minE":
        q[:n2] = sys_d["wt_edge"] / c; sign = 1.0
    else:
        raise ValueError(obj)
    t0 = time.perf_counter()
    sol = scs.solve(
        {"A": sys_d["A"], "b": sys_d["b"], "c": q},
        sys_d["cones"],
        verbose=False,
        eps_abs=eps,
        eps_rel=eps,
        max_iters=max_iters,
        normalize=True,
    )
    dt = time.perf_counter() - t0
    rc = check_scs_receipt(sol, sys_d["cones"], sys_d["A"], sys_d["b"], q)
    val = sign * float(sol["info"]["pobj"])
    val_dual = sign * float(sol["info"]["dobj"])
    return {
        "obj": obj,
        "val_primal": val,
        "val_dual": val_dual,
        "elapsed_s": round(dt, 3),
        "receipt": rc,
    }


def main() -> None:
    out: dict[str, Any] = {}
    print("=== (1) SCS Calibration on d=3 (theta) ===")
    alg3 = tc.TerwilligerBd(7, 3, build_pair_tables=True)
    sys3_t = build_Pd_system(alg3, THETA7, restrict_A0=True)
    r3_phi = solve_obj(sys3_t, "Phi", eps=1e-7, max_iters=10000)
    print(f"  d=3 theta Phi: {r3_phi['val_primal']:.8f} (dual {r3_phi['val_dual']:.8f}, expected 0.87817631) {r3_phi['receipt']['status']} iters={r3_phi['receipt']['iterations']} t={r3_phi['elapsed_s']}s", flush=True)
    out["calib_d3_theta_Phi"] = r3_phi
    del sys3_t, alg3; gc.collect()

    print("\n=== (2) d=4 ALL-19-BLOCK 3-point Terwilliger on P_4(theta) ===")
    alg4 = tc.TerwilligerBd(7, 4, build_pair_tables=True)
    sys4_t = build_Pd_system(alg4, THETA7, restrict_A0=True)
    out["d4_theta"] = {}
    for obj in ("Phi", "Psi", "minE"):
        res = solve_obj(sys4_t, obj, eps=1e-6, max_iters=15000)
        rc = res["receipt"]
        print(
            f"  d=4 theta {obj:4s}: primal={res['val_primal']:.8f} dual={res['val_dual']:.8f} "
            f"status={rc['status']} iters={rc['iterations']} gap={rc['duality_gap']:.2e} "
            f"minPeig={rc['min_primal_eig']:.2e} minDeig={rc['min_dual_eig']:.2e} eq={rc['max_eq_residual']:.2e} t={res['elapsed_s']}s",
            flush=True,
        )
        out["d4_theta"][obj] = res
    del sys4_t; gc.collect()

    print("\n=== (3) d=4 ALL-19-BLOCK 3-point Terwilliger on P_4(3.30) ===")
    sys4_33 = build_Pd_system(alg4, 3.30, restrict_A0=False)
    out["d4_330"] = {}
    for obj in ("Phi", "Psi", "minE"):
        res = solve_obj(sys4_33, obj, eps=1e-6, max_iters=15000)
        rc = res["receipt"]
        print(
            f"  d=4 3.30  {obj:4s}: primal={res['val_primal']:.8f} dual={res['val_dual']:.8f} "
            f"status={rc['status']} iters={rc['iterations']} gap={rc['duality_gap']:.2e} "
            f"minPeig={rc['min_primal_eig']:.2e} minDeig={rc['min_dual_eig']:.2e} eq={rc['max_eq_residual']:.2e} t={res['elapsed_s']}s",
            flush=True,
        )
        out["d4_330"][obj] = res

    with open(
        "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
        "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
        "runs/round2_agy/pod3_globald/r2_p3_w13/d4_3pt_scs.json",
        "w",
    ) as f:
        json.dump(out, f, indent=2)
    print("\nSAVED d4_3pt_scs.json")


if __name__ == "__main__":
    main()
