#!/usr/bin/env python3
"""check_theta3.py -- independent reduced 3-point Terwilliger SDP on C7^{boxtimes 3}.

Reproduces the Bucket-27 / exp130 3-point Terwilliger SDP benchmark
    theta_3(C7^{boxtimes 3}) = 35.127881 (exp130), 35.1273078 (tighter r2_p3_w05)
from the orbit tables and B3 Wedderburn blocks built in orbit_blocks.py.

Model (fix vertex 0; symmetry H0 = B3 = C2^3 rtimes S3 of order 48):
  variables: z_0 = E[x_0]; z[orb2(v)] = E[x_0 x_v] for v in S0 = V\\N[0] (16 orbits);
             t[orb3(u,v)] = E[x_0 x_u x_v] for independent distinct triples (406 orbits).
  M^(+) on W+ = {0} u S0 (317):  M+[0,0]=z0; M+[0,v]=M+[v,v]=z_orb2(v);
             M+[u,v]=t_orb3(u,v) for non-adjacent u,v in S0, 0 for adjacent.
  M^(-) on V (343):  M-[0,0]=1-z0; M-[0,v]=M-[v,0]=M-[v,v]=z0 - z_orb2(v) (v in S0) or z0 (v adj 0);
             for u,v>0, u!=v, non-adjacent: M-[u,v]=z_orb2(v-u) - t_orb3(u,v) (terms omitted when the
             corresponding moment vanishes); adjacent entries 0.
  PSD: M^(+) >= 0 and M^(-) >= 0; maximize 343 z0.  z >= 0 imposed.
Float solve (cvxpy + CLARABEL); no scalar cuts (matches r2_p3_w05 no-scalar variant).
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import cvxpy as cp

import orbit_blocks as ob

N = ob.N


def build_coefficient_matrices():
    A = ob.adjacency_matrix()
    S0 = ob.S0_vertices()
    Wp = np.concatenate(([0], S0))
    H = ob.h_vertex_perms("B3")
    nH = H.shape[0]
    COORDS, POWS = ob.COORDS, ob.POWS
    # ---- 2-point orbits on W+ ----
    canon = H.min(axis=0).astype(np.int64)
    repsW = np.unique(canon[Wp])
    n2 = len(repsW)
    assert n2 == 17, n2
    orb2_id = np.full(N, -1, dtype=np.int64)
    for i, r in enumerate(repsW):
        orb2_id[canon == int(r)] = i
    # ---- 3-point independent triple orbits ----
    us, vs = np.triu_indices(N, 1)
    keep = (~A[0, us]) & (~A[0, vs]) & (~A[us, vs]) & (us > 0) & (vs > 0)
    us, vs = us[keep].astype(np.int64), vs[keep].astype(np.int64)
    a0, b0 = np.minimum(us, vs), np.maximum(us, vs)
    neg = lambda x: ((-COORDS[x]) % ob.M) @ POWS
    sub = lambda x, y: ((COORDS[x] - COORDS[y]) % ob.M) @ POWS
    r2a, r2b = neg(us), sub(vs, us)
    r3a, r3b = neg(vs), sub(us, vs)
    roots = [(a0, b0),
             (np.minimum(r2a, r2b), np.maximum(r2a, r2b)),
             (np.minimum(r3a, r3b), np.maximum(r3a, r3b))]
    best = np.full(len(us), np.iinfo(np.int64).max, dtype=np.int64)
    for ga, gb in roots:
        for gi in range(nH):
            xa = H[gi, ga].astype(np.int64)
            xb = H[gi, gb].astype(np.int64)
            lo = np.minimum(xa, xb)
            hi = np.maximum(xa, xb)
            np.minimum(best, lo * N + hi, out=best)
    uniq, counts = np.unique(best, return_counts=True)
    n3 = len(uniq)
    assert n3 == 406, n3
    code_to_id = {int(c): i for i, c in enumerate(uniq)}
    orb3 = np.full((N, N), -1, dtype=np.int64)
    # map every independent ordered pair (u,v) to orbit id of min(us,vs)-style code
    # (u,v) with u<v encoded as u*N+v after canonicalisation: apply same canonicalisation
    # to all independent ordered pairs (u,v), u!=v.
    pair_u = np.repeat(np.arange(N), N)
    pair_v = np.tile(np.arange(N), N)
    indep = (~A[0, pair_u]) & (~A[0, pair_v]) & (~A[pair_u, pair_v]) & (pair_u > 0) & (pair_v > 0) & (pair_u != pair_v)
    pu, pv = pair_u[indep].astype(np.int64), pair_v[indep].astype(np.int64)
    pa, pb = np.minimum(pu, pv), np.maximum(pu, pv)
    q2a, q2b = neg(pu), sub(pv, pu)
    q3a, q3b = neg(pv), sub(pu, pv)
    proots = [(pa, pb),
              (np.minimum(q2a, q2b), np.maximum(q2a, q2b)),
              (np.minimum(q3a, q3b), np.maximum(q3a, q3b))]
    pbest = np.full(len(pu), np.iinfo(np.int64).max, dtype=np.int64)
    for ga, gb in proots:
        for gi in range(nH):
            xa = H[gi, ga].astype(np.int64)
            xb = H[gi, gb].astype(np.int64)
            lo = np.minimum(xa, xb)
            hi = np.maximum(xa, xb)
            np.minimum(pbest, lo * N + hi, out=pbest)
    for (u, v), c in zip(zip(pu.tolist(), pv.tolist()), pbest.tolist()):
        orb3[u, v] = code_to_id[int(c)]
    assert np.all(orb3[us, vs] >= 0)
    n2b = n2
    nZ = n2 + n3
    # ---- M^(+) coefficient matrices on W+ (317) ----
    loc = {int(g): i for i, g in enumerate(Wp.tolist())}
    nW = len(Wp)
    Wp_orb = np.full((nW, nW), -1, dtype=np.int64)
    Wp_orb[0, 0] = 0
    s_orbs = orb2_id[S0]
    Wp_orb[0, 1:] = s_orbs
    Wp_orb[1:, 0] = s_orbs
    np.fill_diagonal(Wp_orb[1:, 1:], s_orbs)
    sub_S0 = orb3[np.ix_(S0, S0)]
    Wp_orb[1:, 1:] = np.where(sub_S0 >= 0, n2 + sub_S0, Wp_orb[1:, 1:])
    rr, cc = np.nonzero(Wp_orb >= 0)
    kk = Wp_orb[rr, cc]
    order = np.argsort(kk, kind="stable")
    rr, cc, kk = rr[order], cc[order], kk[order]
    bounds = np.searchsorted(kk, np.arange(nZ + 1))
    Cplus = []
    for k in range(nZ):
        lo, hi = int(bounds[k]), int(bounds[k + 1])
        Cplus.append(sp.csc_matrix((np.ones(hi - lo), (rr[lo:hi], cc[lo:hi])), shape=(nW, nW)))
    # ---- M^(-) coefficient matrices on V (343) ----
    rows, cols, vidx, coef = [], [], [], []
    const_r, const_c, const_v = [], [], []

    def add(r, c, k, w):
        rows.append(r); cols.append(c); vidx.append(k); coef.append(w)

    # (0,0): 1 - z0
    const_r.append(0); const_c.append(0); const_v.append(1.0)
    add(0, 0, 0, -1.0)
    # v in 1..N-1: (0,v),(v,0),(v,v)
    for v in range(1, N):
        for (r_, c_) in ((0, v), (v, 0), (v, v)):
            add(r_, c_, 0, 1.0)
            if not A[0, v]:  # v in S0
                add(r_, c_, int(orb2_id[v]), -1.0)
    # off-diagonal non-adjacent pairs u<v both >0
    uu, vv = np.triu_indices(N, 1)
    msk = (uu > 0) & (~A[uu, vv])
    uu, vv = uu[msk], vv[msk]
    for u, v in zip(uu.tolist(), vv.tolist()):
        d = ((COORDS[v] - COORDS[u]) % ob.M) @ POWS
        k2 = int(orb2_id[int(d)])
        k3 = int(orb3[u, v])
        for (r_, c_) in ((u, v), (v, u)):
            if k2 >= 0:
                add(r_, c_, k2, 1.0)
            if k3 >= 0:
                add(r_, c_, n2 + k3, -1.0)
    rows = np.array(rows, dtype=np.int64)
    cols = np.array(cols, dtype=np.int64)
    vidx = np.array(vidx, dtype=np.int64)
    coef = np.array(coef, dtype=float)
    Cminus = []
    order = np.argsort(vidx, kind="stable")
    r2, c2, k2_, w2 = rows[order], cols[order], vidx[order], coef[order]
    b2 = np.searchsorted(k2_, np.arange(nZ + 1))
    for k in range(nZ):
        lo, hi = int(b2[k]), int(b2[k + 1])
        Cminus.append(sp.csc_matrix((w2[lo:hi], (r2[lo:hi], c2[lo:hi])), shape=(N, N)))
    Cconst = sp.csc_matrix((np.array(const_v, dtype=float), (np.array(const_r), np.array(const_c))), shape=(N, N))
    # save orb2/orb3 tables for the report
    tables = {
        "n2_ind": int(n2), "n3_ind": int(n3), "n_vars": int(nZ),
        "orb2_id_representatives": [ob.index_to_coords(int(r)) for r in repsW],
        "orb2_id_values": orb2_id.tolist(),
    }
    return dict(A=A, S0=S0, Wp=Wp, H=H, n2=n2, n3=n3, nZ=nZ, orb2_id=orb2_id, orb3=orb3,
                Cplus=Cplus, Cminus=Cminus, Cconst=Cconst, tables=tables)


def block_basis(geom, module: str):
    """Orthonormal multiplicity-space bases U_rho for the B3 action on V / W+."""
    G, irreps, w_labels = ob.b3_irreps()
    nG = len(G)
    H = geom["H"]
    if module == "V":
        idxs = np.arange(N, dtype=np.int64)
        expected = [20, 4, 10, 1, 20, 8, 30, 18, 24, 12]
    else:
        idxs = geom["Wp"]
        expected = [17, 4, 9, 1, 18, 8, 27, 17, 22, 12]
    nmod = len(idxs)
    inv_map = -np.ones(N, dtype=np.int64)
    inv_map[idxs] = np.arange(nmod)
    Pmod = inv_map[H[:, idxs].astype(np.int64)]
    assert np.all(Pmod >= 0)
    out = []
    for i, (name, dim, Ds, chi) in enumerate(irreps):
        E = np.zeros((nmod, nmod), dtype=float)
        rows = np.arange(nmod)
        for gidx in range(nG):
            c = float(Ds[gidx][0, 0])
            if abs(c) > 1e-15:
                E[Pmod[gidx], rows] += c
        E *= dim / float(nG)
        E = 0.5 * (E + E.T)
        ev, evec = np.linalg.eigh(E)
        U = evec[:, ev > 0.5]
        m = U.shape[1]
        assert m == expected[i], (module, name, m, expected[i])
        assert np.max(np.abs(U.T @ U - np.eye(m))) < 1e-11
        err = float(np.max(np.abs(ev - np.round(ev))))
        assert err < 1e-10
        out.append({"name": name, "index": i, "dim": dim, "m": m, "U": U})
    return out


def solve_theta3():
    t0 = time.perf_counter()
    geom = build_coefficient_matrices()
    nZ, n2, n3 = geom["nZ"], geom["n2"], geom["n3"]
    print(f"[theta3] geometry built in {time.perf_counter()-t0:.1f}s: n2={n2}, n3={n3}, nZ={nZ}", flush=True)
    blocks_p = block_basis(geom, "W+")
    blocks_m = block_basis(geom, "V")
    print("[theta3] W+ block sizes:", [b["m"] for b in blocks_p], flush=True)
    print("[theta3] V  block sizes:", [b["m"] for b in blocks_m])

    # project coefficient matrices into blocks
    def project(blocks, C_list, C_const=None):
        out = []
        for blk in blocks:
            U, m = blk["U"], blk["m"]
            Bmat = np.zeros((m * m, nZ))
            for k, C in enumerate(C_list):
                P = U.T @ (C @ U)
                Bmat[:, k] = np.asarray(P).reshape(-1)
            D = None
            if C_const is not None:
                D = np.asarray(U.T @ (C_const @ U))
            out.append({"name": blk["name"], "m": m, "Bmat": sp.csc_matrix(Bmat), "D": D})
        return out

    t1 = time.perf_counter()
    proj_p = project(blocks_p, geom["Cplus"])
    proj_m = project(blocks_m, geom["Cminus"], geom["Cconst"])
    print(f"[theta3] block projections built in {time.perf_counter()-t1:.1f}s")

    z = cp.Variable(nZ, nonneg=True)
    cons = []
    expr_p = []
    expr_m = []
    for b in proj_p:
        m = b["m"]
        mat = cp.reshape(b["Bmat"] @ z, (m, m), order="C")
        expr_p.append(mat)
        cons.append(mat >> 0)
    for b in proj_m:
        m = b["m"]
        mat = b["D"] + cp.reshape(b["Bmat"] @ z, (m, m), order="C")
        expr_m.append(mat)
        cons.append(mat >> 0)
    prob = cp.Problem(cp.Maximize(N * z[0]), cons)
    t2 = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver=cp.CLARABEL, verbose=False, max_iter=300,
                   tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8,
                   tol_infeas_abs=1e-8, tol_infeas_rel=1e-8)
    solve_s = time.perf_counter() - t2
    print(f"[theta3] status={prob.status} value={prob.value!r} solve={solve_s:.1f}s", flush=True)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"unexpected status {prob.status}")
    zv = np.asarray(z.value, dtype=float).ravel()

    # receipts (dual values live on the PSD constraint objects)
    psd_cons = cons
    min_primal_eig = min(
        float(np.min(np.linalg.eigvalsh(0.5 * (np.asarray(e.value) + np.asarray(e.value).T))))
        for e in expr_p + expr_m
    )
    dual_mats = [np.asarray(c.dual_value, dtype=float) for c in psd_cons]
    dual_p = dual_mats[:len(proj_p)]
    dual_m = dual_mats[len(proj_p):]
    dual_obj = 0.0
    for b, Zm in zip(proj_m, dual_m):
        dual_obj += float(np.sum(Zm * b["D"]))
    stat = np.zeros(nZ)
    stat[0] -= float(N)
    for b, Zp in zip(proj_p, dual_p):
        stat -= np.tensordot(b["Bmat"].toarray().reshape(b["m"], b["m"], nZ), Zp, axes=([0, 1], [0, 1]))
    for b, Zm in zip(proj_m, dual_m):
        stat -= np.tensordot(b["Bmat"].toarray().reshape(b["m"], b["m"], nZ), Zm, axes=([0, 1], [0, 1]))
    max_stat_viol = max(0.0, float(-np.min(stat)))
    min_dual_eig = min(
        float(np.min(np.linalg.eigvalsh(0.5 * (Z + Z.T)))) for Z in dual_mats
    )
    primal_obj = float(prob.value)
    theta7 = ob.THETA7
    ref_exp130 = 35.127881
    ref_w05 = 35.127307801
    res = {
        "model": "exact H0=B3-reduced 3-point Terwilliger SDP on C7^{boxtimes 3}",
        "solver": "CLARABEL via cvxpy",
        "status": str(prob.status),
        "n_vars": int(nZ),
        "n2_ind": int(n2),
        "n3_ind": int(n3),
        "n_psd_blocks": int(len(proj_p) + len(proj_m)),
        "block_sizes_M_plus": [b["m"] for b in proj_p],
        "block_sizes_M_minus": [b["m"] for b in proj_m],
        "theta3": primal_obj,
        "theta3_per_dim": primal_obj ** (1.0 / 3.0),
        "theta7_cubed": theta7 ** 3,
        "ratio_to_theta7_cubed": primal_obj / (theta7 ** 3),
        "p_opt": float(zv[0]),
        "dual_obj": dual_obj,
        "duality_gap": abs(primal_obj - dual_obj),
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_dual_stationarity_viol": max_stat_viol,
        "rel_dual_stationarity_viol": max_stat_viol / float(N),
        "abs_diff_vs_exp130_35.127881": abs(primal_obj - ref_exp130),
        "abs_diff_vs_r2_p3_w05_35.127307801": abs(primal_obj - ref_w05),
        "solve_time_s": solve_s,
        "total_time_s": time.perf_counter() - t0,
        "scalar_cuts": False,
        "note": "Float64 SDP value only (not an exact rational certificate); "
                "reproduces the Bucket-27 / exp130 finite-d benchmark theta_3(C7^3)~35.127.",
    }
    return res, geom["tables"]


def main():
    outdir = Path(__file__).resolve().parent / "outputs"
    outdir.mkdir(exist_ok=True)
    res, tables = solve_theta3()
    with open(outdir / "theta3_sdp_check.json", "w") as fh:
        json.dump(res, fh, indent=1)
    with open(outdir / "theta3_orbits_used.json", "w") as fh:
        json.dump(tables, fh, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
