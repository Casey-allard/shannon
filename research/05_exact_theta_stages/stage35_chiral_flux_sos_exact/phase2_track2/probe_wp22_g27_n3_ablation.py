"""Stage 35 Phase 2 (Track 35-T2, WP2.2): G_27^3 Irrep-Subspace Dual Ablations ({1,20}^3 and
{1,6,20}^3) + Exact Scaling Trajectory n=1,2,3 Toward 9.

Tests whether the dominant {1,20}^n (4 blocks at n=3) or {1,6,20}^n (10 blocks at n=3)
sub-hierarchy stays strictly below 9^n or saturates marginal growth -> 9 already at n=3,
and extracts the exact rank/sector anatomy of Z_{(20,20,20)}!
"""
import json
import sys
import time
import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1")
from solve_g27_sq_full_las2_k2 import (
    build_g27,
    build_wedderburn_v2,
    sig_to_indep_set_n,
)


def valid_3(s1, s2, s3):
    neg = (1 if s1.endswith("-") else 0) + (1 if s2.endswith("-") else 0) + (1 if s3.endswith("-") else 0)
    if neg not in (0, 2):
        return False
    if s1 == "D" and s2 == "D" and s3 == "D":
        return True
    return (s1 in ("I+", "I-")) or (s2 in ("I+", "I-")) or (s3 in ("I+", "I-"))


def scs_tril(d):
    rows, cols = [], []
    for j in range(d):
        for i in range(j, d):
            rows.append(i)
            cols.append(j)
    r = np.array(rows, dtype=np.int32)
    c = np.array(cols, dtype=np.int32)
    sc = np.where(r == c, 1.0, np.sqrt(2.0))
    return r, c, sc


def build_g27_n3_orbits(sigs):
    n_orb = len(sigs)
    las3_map = {}
    las3_list = []
    e1_l, e2_l, e3_l, v_l = [], [], [], []
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(e1, n_orb):
            s2 = sigs[e2]
            for e3 in range(e2, n_orb):
                s3 = sigs[e3]
                edge = False
                for pi in range(6):
                    a, b, c = s1[pi], s2[pi], s3[pi]
                    if a != 2 and b != 2 and c != 2 and (a != 0 or b != 0 or c != 0):
                        edge = True
                        break
                if edge:
                    continue
                co = sig_to_indep_set_n((s1, s2, s3))
                v = las3_map.get(co)
                if v is None:
                    v = len(las3_list)
                    las3_map[co] = v
                    las3_list.append(co)
                perms = {(e1, e2, e3), (e1, e3, e2), (e2, e1, e3), (e2, e3, e1), (e3, e1, e2), (e3, e2, e1)}
                for a, b, c in perms:
                    e1_l.append(a)
                    e2_l.append(b)
                    e3_l.append(c)
                    v_l.append(v)
    return (
        las3_map,
        las3_list,
        np.array(e1_l, dtype=np.int32),
        np.array(e2_l, dtype=np.int32),
        np.array(e3_l, dtype=np.int32),
        np.array(v_l, dtype=np.int32),
    )


def solve_n3_subset(allowed_cls_names, label, classes, cls_names, B1_nz, nz_mask, las3_map, n_las, E1, E2, E3, V_arr, max_iters=15000):
    t0 = time.time()
    n_cls = len(classes)
    allowed_ci = {ci for ci, nm in enumerate(cls_names) if nm in allowed_cls_names}
    blk_specs = []
    for c1 in range(n_cls):
        if c1 not in allowed_ci:
            continue
        m1 = classes[c1][1]
        for c2 in range(c1, n_cls):
            if c2 not in allowed_ci:
                continue
            m2 = classes[c2][1]
            for c3 in range(c2, n_cls):
                if c3 not in allowed_ci:
                    continue
                m3 = classes[c3][1]
                act = [
                    (i1, i2, i3, m1[i1][0], m2[i2][0], m3[i3][0])
                    for i1 in range(len(m1))
                    for i2 in range(len(m2))
                    for i3 in range(len(m3))
                    if valid_3(m1[i1][0], m2[i2][0], m3[i3][0])
                ]
                if act:
                    blk_specs.append((c1, c2, c3, act))

    # Build sparse SCS A matrix: s = b - A y in PSD cones (so b - A y >= 0, i.e., M(y) = sum y_v B_v + C_0 >= 0 => A = -B, b = C_0)
    i1_v = las3_map[(1,)]
    sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    # I_2 orbits for apex on (0,0,0)
    def apex_var_for(s1, s2, s3):
        if s1 == "D" and s2 == "D" and s3 == "D":
            return i1_v
        # Map sector triple -> pair type (0=D, 1=E+, 2=I+) sorted tuple
        m = {"D": 0, "E+": 1, "I+": 2}
        t = tuple(sorted((m[s1], m[s2], m[s3])))
        return las3_map[(2, tuple((x,) for x in t))]

    A_rows, A_cols, A_vals = [], [], []
    b_list = []
    psd_dims = []
    row_off = 0

    for bi, (c1, c2, c3, act) in enumerate(blk_specs):
        dm = len(act)
        is_apex = (c1 == 0 and c2 == 0 and c3 == 0)
        tot_d = dm + 1 if is_apex else dm
        psd_dims.append(tot_d)
        r_tril, c_tril, sc_tril = scs_tril(tot_d)
        n_svec = len(r_tril)
        b_blk = np.zeros(n_svec)
        if is_apex:
            b_blk[0] = 1.0  # apex (0,0) = 1
        b_list.append(b_blk)

        # Map (row, col) in lower triangle -> svec idx
        pos_map = np.full((tot_d, tot_d), -1, dtype=np.int32)
        for k, (rr, cc) in enumerate(zip(r_tril, c_tril)):
            pos_map[rr, cc] = k

        # Add apex row/col entries into A
        if is_apex:
            for p, (_, _, _, s1, s2, s3) in enumerate(act):
                wt = np.sqrt(sz_sub[s1] * sz_sub[s2] * sz_sub[s3])
                v = apex_var_for(s1, s2, s3)
                k = pos_map[p + 1, 0]
                A_rows.append(row_off + k)
                A_cols.append(v)
                A_vals.append(-wt * np.sqrt(2.0))

        # Assemble Kronecker block via valid triples filtered by nz_mask
        mask = nz_mask[c1, E1] & nz_mask[c2, E2] & nz_mask[c3, E3]
        fE1, fE2, fE3, fV = E1[mask], E2[mask], E3[mask], V_arr[mask]

        # Map (i1, i2, i3) -> local index p in 0..dm-1
        m1_d, m2_d, m3_d = len(classes[c1][1]), len(classes[c2][1]), len(classes[c3][1])
        act_lut = np.full((m1_d, m2_d, m3_d), -1, dtype=np.int32)
        for p, (i1, i2, i3, _, _, _) in enumerate(act):
            act_lut[i1, i2, i3] = p

        # Group by unique triples? Better: loop over unique (e1, e2, e3) in filtered arrays!
        # Even faster: accumulate per v into sparse COO using dict (svec_idx, v) -> val
        # Actually use numpy arrays per triple? For 10 blocks, there are ~100k triples total -> super fast in vectorized chunks!
        # Let's index B1_nz[c][e] -> dense small matrices restricted to needed indices!
        shift = 1 if is_apex else 0
        # Build dense B1 arrays for c1, c2, c3: shape (116, m, m)
        n_orb = len(B1_nz[0])
        B_c1 = np.zeros((n_orb, m1_d, m1_d))
        B_c2 = np.zeros((n_orb, m2_d, m2_d))
        B_c3 = np.zeros((n_orb, m3_d, m3_d))
        for e in range(n_orb):
            for rr, cc, vv in [B1_nz[c1][e]]:
                if len(rr): B_c1[e, rr, cc] = vv
            for rr, cc, vv in [B1_nz[c2][e]]:
                if len(rr): B_c2[e, rr, cc] = vv
            for rr, cc, vv in [B1_nz[c3][e]]:
                if len(rr): B_c3[e, rr, cc] = vv

        idx1 = np.array([x[0] for x in act], dtype=np.int32)
        idx2 = np.array([x[1] for x in act], dtype=np.int32)
        idx3 = np.array([x[2] for x in act], dtype=np.int32)

        # Evaluate only on lower triangle (r_loc >= c_loc) in batches of triples grouped by v!
        r_loc, c_loc = np.tril_indices(dm)
        sc_loc = np.where(r_loc == c_loc, 1.0, np.sqrt(2.0))
        svec_loc = pos_map[r_loc + shift, c_loc + shift]
        i1_r, i1_c = idx1[r_loc], idx1[c_loc]
        i2_r, i2_c = idx2[r_loc], idx2[c_loc]
        i3_r, i3_c = idx3[r_loc], idx3[c_loc]

        # Sort filtered triples by fV so we aggregate per variable v in fast numpy!
        order = np.argsort(fV)
        fE1, fE2, fE3, fV = fE1[order], fE2[order], fE3[order], fV[order]
        uniq_v, starts = np.unique(fV, return_index=True)
        ends = np.append(starts[1:], len(fV))
        for v, st, en in zip(uniq_v, starts, ends):
            e1s, e2s, e3s = fE1[st:en], fE2[st:en], fE3[st:en]
            # Batch multiply (K, n_tril) -> sum over K!
            # Do in chunks of 256 to keep RAM tiny
            acc = np.zeros(len(r_loc), dtype=np.float64)
            for k0 in range(0, len(e1s), 256):
                k1 = min(len(e1s), k0 + 256)
                prod_v = (
                    B_c1[e1s[k0:k1]][:, i1_r, i1_c]
                    * B_c2[e2s[k0:k1]][:, i2_r, i2_c]
                    * B_c3[e3s[k0:k1]][:, i3_r, i3_c]
                )
                acc += prod_v.sum(axis=0)
            nz = np.abs(acc) > 1e-13
            if np.any(nz):
                A_rows.extend((row_off + svec_loc[nz]).tolist())
                A_cols.extend([int(v)] * int(np.sum(nz)))
                A_vals.extend((-acc[nz] * sc_loc[nz]).tolist())

        row_off += n_svec

    # Add mild box bound ONLY to prevent unboundedness if dual is infeasible: -1 <= y_v <= 1?
    # Better: solve PURE primal first (box only if needed), wait: add 0 <= y[i1_v] <= 1 (1 linear constraint, NEVER active for valid Las_2 <= 729!)
    # Actually SCS supports l: linear cone FIRST (before s: PSD cones!). Keep pure PSD cones only — check status!
    b_psd = np.concatenate(b_list)
    A_psd = sp.csc_matrix((A_vals, (A_rows, A_cols)), shape=(row_off, n_las))
    # Column-normalize A_psd for pristine SCS conditioning (matching Stage 34 solve_g27_cube_full_las2.py!)
    col_sq = np.asarray(A_psd.power(2).sum(axis=0)).ravel()
    col_scale = np.sqrt(np.maximum(col_sq, 1e-30))
    A_psd_sc = A_psd @ sp.diags(1.0 / col_scale, format="csc")
    # Include y >= 0 (Las_2^+, identical to Stage 34's G_27^3 benchmark!)
    A_tot = sp.vstack([sp.csc_matrix(-sp.eye(n_las, format="csc")), A_psd_sc], format="csc")
    b_tot = np.concatenate([np.zeros(n_las), b_psd])
    c_obj = np.zeros(n_las)
    c_obj[i1_v] = -19683.0 / col_scale[i1_v]
    t_asm = time.time() - t0
    print(f"[{label}] Assembled {len(blk_specs)} blocks (max dim {max(psd_dims)}, svec={row_off}, nnz={A_tot.nnz:,}) in {t_asm:.2f}s. Solving SCS...", flush=True)

    sol = scs.solve(
        {"A": A_tot, "b": b_tot, "c": c_obj},
        {"l": n_las, "s": psd_dims},
        linear_solver=scs.LinearSolver.CPU_DENSE,
        eps_abs=1e-6, eps_rel=1e-6, max_iters=2500, acceleration_lookback=10, scale=1.0, verbose=True,
    )
    y_opt = sol["x"] / col_scale
    val = 19683.0 * float(y_opt[i1_v])
    dual_val = float(b_tot @ sol["y"])
    # Exact zero-tolerance dual UB certification (projecting every dual block strictly PSD!)
    off = n_las
    blk_traces = []
    z202020_info = None
    z_psd_list = []
    Z0_00 = 0.0
    for bi, ((c1, c2, c3, act), d) in enumerate(zip(blk_specs, psd_dims)):
        n_sv = d * (d + 1) // 2
        yv = sol["y"][off:off + n_sv]
        off += n_sv
        r_t, c_t, sc_t = scs_tril(d)
        Z = np.zeros((d, d))
        Z[r_t, c_t] = yv / sc_t
        Z[c_t, r_t] = Z[r_t, c_t]
        ev, V = np.linalg.eigh(Z)
        Z_psd = (V * np.maximum(ev, 0.0)) @ V.T
        if bi == 0:
            Z0_00 = float(Z_psd[0, 0])
        z_psd_list.append(Z_psd[r_t, c_t] * sc_t)
        tr = float(np.trace(Z_psd))
        blk_traces.append((tr, (cls_names[c1], cls_names[c2], cls_names[c3]), d, int(np.sum(ev > 1e-3)), np.round(ev[::-1][:5], 2).tolist()))
        if cls_names[c1] == "20" and cls_names[c2] == "20" and cls_names[c3] == "20":
            sec_tr = {}
            for p, (_, _, _, s1, s2, s3) in enumerate(act):
                k = f"({s1},{s2},{s3})"
                sec_tr[k] = sec_tr.get(k, 0.0) + float(Z_psd[p, p])
            anti_tr = sum(v for k, v in sec_tr.items() if "-" in k)
            z202020_info = {
                "dim": d, "trace": round(tr, 2), "rank": int(np.sum(ev > 1e-2)),
                "top8_eigs": [round(float(x), 2) for x in ev[::-1][:8]],
                "antisym_pct": round(100.0 * anti_tr / tr, 2) if tr > 0 else 0.0,
                "top_sectors": sorted([(k, round(v, 2), round(100.0 * v / tr, 2)) for k, v in sec_tr.items()], key=lambda x: -x[1])[:8],
            }
    z_psd_all = np.concatenate(z_psd_list)
    g_vec = -(A_psd.T @ z_psd_all)
    # Valid for all y in [0, y_1]: Z0_00 + g_vec^T y >= 0 => y_1 * (-g_vec[i1_v] - sum_{v!=i1_v} max(g_vec[v], 0)) <= Z0_00
    slack_pos = float(np.sum(np.maximum(g_vec, 0.0)) - max(float(g_vec[i1_v]), 0.0))
    denom = -float(g_vec[i1_v]) - slack_pos
    exact_ub = (19683.0 * Z0_00 / denom) if denom > 0 else float("inf")
    blk_traces.sort(key=lambda x: -x[0])
    tot_tr = sum(x[0] for x in blk_traces)
    print(f"  => [{label}] status={sol['info']['status']} | primal={val:.4f} | dual={dual_val:.4f} | ZERO-TOL UB={exact_ub:.4f} | val/9^3={val/729:.4f} | total_s={time.time()-t0:.1f}s", flush=True)
    for tr, nm, d, rk, tev in blk_traces:
        print(f"     {str(nm):20s} sz={d:3d} tr={tr:10.2f} ({100*tr/tot_tr:5.1f}%) rk={rk:3d} top_eigs={tev}", flush=True)
    if z202020_info:
        print(f"  => Z_(20,20,20) anatomy: {z202020_info}", flush=True)
    return {
        "label": label, "status": sol["info"]["status"],
        "primal": round(val, 4), "dual": round(dual_val, 4), "zero_tol_ub": round(exact_ub, 4) if np.isfinite(exact_ub) else None,
        "ratio_9n": round(val / 729.0, 6),
        "blocks": [{"irrep": list(nm), "dim": d, "trace": round(tr, 2), "share_pct": round(100*tr/tot_tr, 2), "rank": rk, "top5_eigs": tev} for tr, nm, d, rk, tev in blk_traces],
        "z202020": z202020_info,
    }


def main():
    N, A, R = build_g27()
    sigs, orb_sizes, orb_mat, classes, B1 = build_wedderburn_v2(N, A, R)
    n_orb = len(sigs)
    n_cls = len(classes)
    cls_names = ["15a" if (d == 15 and "E-" in [m[0] for m in mem]) else ("15b" if d == 15 else str(d)) for d, mem in classes]
    B1_nz = []
    for c in range(n_cls):
        per_e = []
        for e in range(n_orb):
            M = B1[e][c]
            rr, cc = np.nonzero(np.abs(M) > 1e-13)
            per_e.append((rr.astype(np.int32), cc.astype(np.int32), M[rr, cc].astype(np.float64)))
        B1_nz.append(per_e)
    nz_mask = np.array([[len(B1_nz[c][e][0]) > 0 for e in range(n_orb)] for c in range(n_cls)], dtype=bool)
    las3_map, las3_list, E1, E2, E3, V_arr = build_g27_n3_orbits(sigs)
    n_las = len(las3_list)
    print(f"Built G_27^3 orbits: {n_las} vars, {len(E1):,} triples", flush=True)

    res1 = solve_n3_subset({"1", "20"}, "n=3 ONLY {1, 20}^3 (4 blocks)", classes, cls_names, B1_nz, nz_mask, las3_map, n_las, E1, E2, E3, V_arr, max_iters=15000)
    res2 = solve_n3_subset({"1", "6", "20"}, "n=3 ONLY {1, 6, 20}^3 (10 blocks)", classes, cls_names, B1_nz, nz_mask, las3_map, n_las, E1, E2, E3, V_arr, max_iters=15000)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/wp22_g27_n3_ablation_out.json"
    with open(out_path, "w") as f:
        json.dump({"only_1_20_n3": res1, "only_1_6_20_n3": res2}, f, indent=2)
    print(f"Saved n=3 ablations to {out_path}", flush=True)


if __name__ == "__main__":
    main()
