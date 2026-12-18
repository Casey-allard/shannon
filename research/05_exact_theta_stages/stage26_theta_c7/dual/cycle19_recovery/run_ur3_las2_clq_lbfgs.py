r"""Cycle 19 Track U-R3: Ultra-Fast Compact-Box Softmin L-BFGS-B for
Untruncated Las_2(C_7^3) + Maximal-Clique Sherali-Adams (CLQ3 & CLQ4)!

Asymptotic Litmus Test:
  Tests whether adding maximal-clique Sherali-Adams inequalities (sum_{u in K} y(S u {u}) <= y(S)
  for 8-cliques K = x + {0,1}^3, which crushed C_7^2 from 10.0086 -> 10.000001) to full 20-orbit
  Stab_pm(k)-trivial Las_2(C_7^3) restores strong-product submultiplicativity (< 10*theta(C_7) = 33.1767)
  and/or proves alpha(C_7^3) = 33 via pure polynomial-time SDP+LP, isolating the exact local
  product-clique constraint missing from fixed-degree Lasserre hierarchies.
"""

import itertools
import json
import math
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)


def build_las2_c73():
    t0 = time.time()
    N = 343
    verts = list(itertools.product(range(7), repeat=3))
    v_to_idx = {v: i for i, v in enumerate(verts)}
    e1d = [[1 if ((a - b) % 7) in (0, 1, 6) else 0 for b in range(7)] for a in range(7)]

    def is_adj(u, v):
        return (u != v) and e1d[u[0]][v[0]] and e1d[u[1]][v[1]] and e1d[u[2]][v[2]]

    def canon_ordered(vecs):
        k = len(vecs)
        cols = []
        for j in range(3):
            c1 = tuple(vecs[r][j] for r in range(k))
            c2 = tuple((-vecs[r][j]) % 7 for r in range(k))
            cols.append(c1 if c1 <= c2 else c2)
        cols.sort()
        return tuple(cols)

    def canon_iset(U):
        sz = len(U)
        if sz == 1:
            return (1,)
        if sz == 2:
            u0, u1 = U
            diff = tuple(sorted(min((u1[j] - u0[j]) % 7, (u0[j] - u1[j]) % 7) for j in range(3)))
            return (2, diff)
        best = None
        for idx0 in range(sz):
            u0 = U[idx0]
            sh = [tuple((U[i][j] - u0[j]) % 7 for j in range(3)) for i in range(sz) if i != idx0]
            for perm in itertools.permutations(sh):
                cand = canon_ordered(perm)
                if best is None or cand < best:
                    best = cand
        return (sz, best)

    h_list, seen_h = [], set()
    for h in verts:
        if h == (0, 0, 0) or h in seen_h:
            continue
        two_h = ((2 * h[0]) % 7, (2 * h[1]) % 7, (2 * h[2]) % 7)
        if not is_adj((0, 0, 0), two_h):
            seen_h.add(h)
            seen_h.add(((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7))
            h_list.append(h)
    n_st = 1 + len(h_list)
    assert n_st == 159

    neg_c_idx = [v_to_idx[((-c[0]) % 7, (-c[1]) % 7, (-c[2]) % 7)] for c in verts]
    canon_c = [ci for ci in range(N) if ci <= neg_c_idx[ci]]

    orb_to_id = {(1,): 0}
    rep_of_id = {0: ((0, 0, 0),)}

    def get_id(pts):
        uniq = list(dict.fromkeys(pts))
        m = len(uniq)
        for i in range(m):
            for j in range(i + 1, m):
                if is_adj(uniq[i], uniq[j]):
                    return -1
        key = canon_iset(uniq)
        vid = orb_to_id.get(key)
        if vid is None:
            vid = len(orb_to_id)
            orb_to_id[key] = vid
            rep_of_id[vid] = tuple(uniq)
        return vid

    h_vid2 = np.array([get_id([(0, 0, 0), ((2 * h[0]) % 7, (2 * h[1]) % 7, (2 * h[2]) % 7)]) for h in h_list], dtype=np.int32)
    VID = np.full((n_st, n_st, N), -1, dtype=np.int32)
    st_plus = [(0, 0, 0)] + list(h_list)
    st_minus = [(0, 0, 0)] + [((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7) for h in h_list]

    for a in range(n_st):
        ha_p, ha_m = st_plus[a], st_minus[a]
        for b in range(a, n_st):
            hb_p, hb_m = st_plus[b], st_minus[b]
            for ci in canon_c:
                c = verts[ci]
                p1 = ((c[0] + ha_p[0]) % 7, (c[1] + ha_p[1]) % 7, (c[2] + ha_p[2]) % 7)
                p2 = ((c[0] + ha_m[0]) % 7, (c[1] + ha_m[1]) % 7, (c[2] + ha_m[2]) % 7)
                vid = get_id([p1, p2, hb_p, hb_m])
                nci = neg_c_idx[ci]
                VID[a, b, ci] = vid
                VID[a, b, nci] = vid
                VID[b, a, ci] = vid
                VID[b, a, nci] = vid

    n_vars = len(orb_to_id)
    print(f"[BUILD] Las_2(C_7^3): n_st={n_st}, n_vars={n_vars} in {time.time()-t0:.2f}s", flush=True)
    return {
        "verts": verts, "h_list": h_list, "n_st": n_st, "n_vars": n_vars,
        "VID": VID, "h_vid2": h_vid2, "canon_c": canon_c, "neg_c_idx": neg_c_idx,
        "orb_to_id": orb_to_id, "rep_of_id": rep_of_id, "is_adj": is_adj, "get_id": get_id,
    }


def build_stab_blocks(data):
    t0 = time.time()
    N = 343
    sqN = math.sqrt(float(N))
    s2 = math.sqrt(2.0)
    verts = data["verts"]
    h_list = data["h_list"]
    n_st = data["n_st"]
    n_vars = data["n_vars"]
    VID = data["VID"]
    h_vid2 = data["h_vid2"]
    canon_c = data["canon_c"]
    neg_c = data["neg_c_idx"]

    h_to_st = {(0, 0, 0): 0}
    for hi, h in enumerate(h_list):
        h_to_st[h] = 1 + hi
        h_to_st[((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7)] = 1 + hi

    B3 = [(pr, sg) for pr in itertools.permutations(range(3)) for sg in itertools.product([1, -1], repeat=3)]
    k_orbs, seen_k = [], set()
    for k in verts:
        if k in seen_k:
            continue
        orb = {tuple((sg[j] * k[pr[j]]) % 7 for j in range(3)) for pr, sg in B3}
        seen_k |= orb
        k_orbs.append(min(orb))
    k_orbs.sort()

    VID_pad = np.where(VID[:, :, canon_c] >= 0, VID[:, :, canon_c], n_vars).astype(np.int32)
    VID_00 = np.where(VID[0, 0, canon_c] >= 0, VID[0, 0, canon_c], n_vars).astype(np.int32)

    A_blocks = []
    A_1pt = np.zeros((n_vars, len(k_orbs)), dtype=np.float64)
    blk_info = []
    cur_off = 0
    triv_z00_idx = None

    for ki, k in enumerate(k_orbs):
        neg_k = tuple((-x) % 7 for x in k)
        stab = [(pr, sg) for pr, sg in B3
                if tuple((sg[j] * k[pr[j]]) % 7 for j in range(3)) in (k, neg_k)]
        st_orbs, seen_s = [], set()
        for a in range(n_st):
            if a in seen_s:
                continue
            h0 = (0, 0, 0) if a == 0 else h_list[a - 1]
            orb = sorted({h_to_st[tuple((sg[j] * h0[pr[j]]) % 7 for j in range(3))] for pr, sg in stab})
            seen_s.update(orb)
            st_orbs.append(orb)
        r_k = len(st_orbs)
        is0 = (k == (0, 0, 0))
        dm = r_k + 1 if is0 else r_k
        if is0:
            triv_z00_idx = cur_off

        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((k[0]*verts[ci][0] + k[1]*verts[ci][1] + k[2]*verts[ci][2]) % 7) / 7.0)
            for ci in canon_c
        ], dtype=np.float64)
        A_1pt[:, ki] = np.bincount(VID_00, weights=cos_c, minlength=n_vars + 1)[:n_vars]

        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)

        rows_b, cols_b, vals_b = [], [], []
        shift = 1 if is0 else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if is0 and cl == 0 and rw == 0:
                continue
            if is0 and cl == 0 and rw >= 1:
                orb = st_orbs[rw - 1]
                coeff = scale[pos] * sqN / math.sqrt(float(len(orb)))
                acc = {}
                for a in orb:
                    vid = 0 if a == 0 else int(h_vid2[a - 1])
                    acc[vid] = acc.get(vid, 0.0) + coeff
                for vid, v in acc.items():
                    rows_b.append(vid); cols_b.append(pos); vals_b.append(v)
            else:
                orb1 = st_orbs[rw - shift]
                orb2 = st_orbs[cl - shift]
                vids_sub = VID_pad[np.ix_(orb1, orb2)]
                wts_sub = np.broadcast_to(cos_c[None, None, :], vids_sub.shape)
                col_v = np.bincount(vids_sub.ravel(), weights=wts_sub.ravel(), minlength=n_vars + 1)[:n_vars]
                fac = scale[pos] / math.sqrt(float(len(orb1) * len(orb2)))
                nz = np.nonzero(np.abs(col_v) > 1e-13)[0]
                for vid in nz:
                    rows_b.append(int(vid)); cols_b.append(pos); vals_b.append(float(col_v[vid] * fac))

        A_blocks.append(sp.csr_matrix((vals_b, (rows_b, cols_b)), shape=(n_vars, m_blk)))
        blk_info.append((cur_off, cur_off + m_blk, dm, tril_r, tril_c, scale, is0, k))
        cur_off += m_blk

    A_sdp_csr = sp.hstack(A_blocks, format="csr")
    A_1pt_csr = sp.csr_matrix(A_1pt)
    print(f"[STAB] Built 20 Stab_pm(k) blocks: nx_z={cur_off}, nnz={A_sdp_csr.nnz:,} in {time.time()-t0:.2f}s", flush=True)
    return {
        "A_sdp_csr": A_sdp_csr, "A_1pt_csr": A_1pt_csr, "nx_z": cur_off,
        "n_1pt": len(k_orbs), "triv_z00_idx": triv_z00_idx, "blk_info": blk_info,
    }


def build_clq_matrix(data, include_clq4=False, include_sa3=True, scale_clq=10.0):
    """Build sparse A_clq (n_vars, n_clq) where each column a_j satisfies a_j^T y >= 0 for ALL ISs!
    Note: multiplying by positive constant scale_clq > 0 preserves exact soundness while matching
    the O(10..50) cosine scale of M_b(y) so softmin weights CLQ constraints strongly!"""
    t0 = time.time()
    verts = data["verts"]
    orb_to_id = data["orb_to_id"]
    rep_of_id = data["rep_of_id"]
    is_adj = data["is_adj"]
    get_id = data["get_id"]
    n_vars = data["n_vars"]

    cliques = [
        [((x[0] + dx) % 7, (x[1] + dy) % 7, (x[2] + dz) % 7)
         for dx in (0, 1) for dy in (0, 1) for dz in (0, 1)]
        for x in verts
    ]
    ids_by_sz = {1: [], 2: [], 3: [], 4: []}
    for k, vid in orb_to_id.items():
        ids_by_sz[k[0]].append(vid)

    forms = set()
    # CLQ2 (|S|=1) & CLQ3 (|S|=2)
    for sz in (1, 2):
        for vS in ids_by_sz[sz]:
            S = rep_of_id[vS]
            S_set = set(S)
            for K in cliques:
                if any(u in S_set for u in K):
                    continue
                d = {vS: 1}
                has_t = False
                for u in K:
                    if any(is_adj(u, s) for s in S):
                        continue
                    v = get_id(list(S) + [u])
                    if v >= 0:
                        d[v] = d.get(v, 0) - 1
                        has_t = True
                if has_t:
                    forms.add(tuple(sorted((k, val) for k, val in d.items() if val != 0)))
    n_clq3 = len(forms)

    # SA3 monotonicity (|S|=3): y(sub2) - y(S3) >= 0 (small: <= 1,218 forms)
    if include_sa3:
        for vS in ids_by_sz[3]:
            S = rep_of_id[vS]
            for i in range(3):
                vSub = get_id([S[j] for j in range(3) if j != i])
                if vSub >= 0 and vSub != vS:
                    forms.add(tuple(sorted([(vSub, 1), (vS, -1)])))
    n_after_sa3 = len(forms)

    # CLQ4 (|S|=3): sum_{u in K} y(S u {u}) <= y(S) (keep cliques hitting >= 2 valid vertices in K)
    if include_clq4:
        for vS in ids_by_sz[3]:
            S = rep_of_id[vS]
            S_set = set(S)
            for K in cliques:
                if any(u in S_set for u in K):
                    continue
                vs = []
                for u in K:
                    if any(is_adj(u, s) for s in S):
                        continue
                    v = get_id(list(S) + [u])
                    if v >= 0:
                        vs.append(v)
                if len(vs) >= 2:
                    d = {vS: 1}
                    for v in vs:
                        d[v] = d.get(v, 0) - 1
                    forms.add(tuple(sorted((k, val) for k, val in d.items() if val != 0)))

    forms_list = sorted(forms)
    rows, cols, vals = [], [], []
    for ci, form in enumerate(forms_list):
        for vid, coef in form:
            rows.append(vid); cols.append(ci); vals.append(float(coef) * scale_clq)
    A_clq = sp.csr_matrix((vals, (rows, cols)), shape=(n_vars, len(forms_list)))
    print(f"[CLQ] CLQ3={n_clq3}, +SA3={n_after_sa3-n_clq3}, +CLQ4={len(forms_list)-n_after_sa3} -> total={len(forms_list)} (nnz={A_clq.nnz:,}) in {time.time()-t0:.2f}s", flush=True)
    return A_clq


def run_lbfgs_cert(blk, A_clq, M_target, beta_sched, tag, y_init=None):
    N = 343
    n_vars = blk["A_sdp_csr"].shape[0]
    nx_z = blk["nx_z"]
    n_1pt = blk["n_1pt"]
    n_clq = A_clq.shape[1]
    n_lin = n_1pt + n_clq
    blk_info = blk["blk_info"]
    triv_z00_idx = blk["triv_z00_idx"]
    y0_val = float(M_target) / float(N)

    A_all = sp.hstack([blk["A_sdp_csr"], blk["A_1pt_csr"], A_clq], format="csr")
    A_all_T = A_all.T.tocsr()

    if y_init is None:
        u = np.zeros(n_vars - 1, dtype=np.float64)
        u[:16] = 0.15 * y0_val
    else:
        u = np.clip(y_init[1:], 0.0, y0_val)
    bounds = [(0.0, y0_val)] * (n_vars - 1)

    # Prior weight 1/n_clq eliminates the log(n_clq)/beta entropy floor on 105k CLQ4 inequalities!
    log_p_clq = -math.log(float(n_clq)) if n_clq > 0 else 0.0

    def eval_fn(y_vec, beta):
        sv_all = A_all_T @ y_vec
        sv_z = sv_all[:nx_z]
        h_1pt = sv_all[nx_z : nx_z + n_1pt]
        h_clq = sv_all[nx_z + n_1pt :]
        w_max = float(np.max(-h_1pt)) if n_1pt > 0 else -1e30
        if n_clq > 0:
            w_clq_max = float(np.max(-h_clq)) + log_p_clq / beta
            if w_clq_max > w_max:
                w_max = w_clq_max
        eig_data = []
        for s0, s1, dm, tr, tc, sc, is0, k in blk_info:
            sv = sv_z[s0:s1]
            M = np.zeros((dm, dm), dtype=np.float64)
            vals = sv / sc
            if is0:
                vals = vals.copy()
                vals[0] += 1.0
            M[tr, tc] = vals
            M[tc, tr] = vals
            ev, V = np.linalg.eigh(M)
            neg_ev = -ev
            if neg_ev[0] > w_max:
                w_max = float(neg_ev[0])
            eig_data.append((s0, s1, tr, tc, sc, neg_ev, V))

        exp_1pt = np.exp(beta * (-h_1pt - w_max)) if n_1pt > 0 else np.empty(0)
        exp_clq = np.exp(beta * (-h_clq - w_max) + log_p_clq) if n_clq > 0 else np.empty(0)
        S = float(np.sum(exp_1pt)) + float(np.sum(exp_clq))
        exp_blks = []
        for item in eig_data:
            ex = np.exp(beta * (item[5] - w_max))
            S += float(np.sum(ex))
            exp_blks.append(ex)

        fval = w_max + math.log(S) / beta
        inv_S = 1.0 / S
        x_psd = np.empty(nx_z + n_lin, dtype=np.float64)
        for (s0, s1, tr, tc, sc, neg_ev, V), ex in zip(eig_data, exp_blks):
            p = ex * inv_S
            Zb = (V * p) @ V.T
            x_psd[s0:s1] = Zb[tr, tc] * sc
        if n_1pt > 0:
            x_psd[nx_z : nx_z + n_1pt] = exp_1pt * inv_S
        if n_clq > 0:
            x_psd[nx_z + n_1pt :] = exp_clq * inv_S
        g_all = A_all @ x_psd
        return fval, -g_all[1:], x_psd, g_all, w_max

    best = {"tag": tag, "M_target": M_target, "beta": 0.0, "w_max": 0.0, "Lam": 0.0, "FW": 0.0,
            "raw_ub": float("inf"), "cert_ub": float("inf"), "w_clq_tot": 0.0, "z00": 0.0, "g0": 0.0, "sum_gp": 0.0}
    best_x_cert = None
    y_cur = None
    for beta, maxit in beta_sched:
        tb = time.time()
        def fg(u_vec):
            yv = np.empty(n_vars, dtype=np.float64)
            yv[0] = y0_val
            yv[1:] = u_vec
            fv, gu, _, _, _ = eval_fn(yv, beta)
            return fv, gu
        res = minimize(fg, u, jac=True, method="L-BFGS-B", bounds=bounds,
                       options={"maxiter": maxit, "ftol": 1e-13, "gtol": 1e-9, "maxcor": 25})
        u = res.x
        y_cur = np.empty(n_vars, dtype=np.float64)
        y_cur[0] = y0_val
        y_cur[1:] = u
        fv, _, x_psd, g_all, w_max = eval_fn(y_cur, beta)

        # Zero-tolerance PSD re-projection certification
        x_cert = np.empty_like(x_psd)
        for s0, s1, dm, tr, tc, sc, is0, k in blk_info:
            Zb = np.zeros((dm, dm), dtype=np.float64)
            vals = x_psd[s0:s1] / sc
            Zb[tr, tc] = vals; Zb[tc, tr] = vals
            ev, V = np.linalg.eigh(Zb)
            Zp = (V * np.maximum(ev, 0.0)) @ V.T
            x_cert[s0:s1] = Zp[tr, tc] * sc
        x_cert[nx_z:] = np.maximum(x_psd[nx_z:], 0.0)

        g_cert = A_all @ x_cert
        z00 = float(x_cert[triv_z00_idx])
        g0 = float(g_cert[0])
        sum_gp = float(np.sum(np.maximum(g_cert[1:], 0.0)))
        fw = float(np.sum(y0_val * np.maximum(g_cert[1:], 0.0) - u * g_cert[1:]))
        lam_val = -z00 - float(np.dot(y_cur, g_cert))
        denom = -(g0 + sum_gp)
        cert_ub = (float(N) * z00 / denom) if denom > 1e-12 else float("inf")
        raw_ub = (float(N) * z00 / (-g0)) if -g0 > 1e-12 else float("inf")
        w_clq_tot = float(np.sum(x_cert[nx_z + n_1pt:])) if n_clq > 0 else 0.0
        print(f"  [{tag} M={M_target:.2f} b={beta:6.0f}] nit={res.nit:3d} ({time.time()-tb:4.1f}s) | "
              f"w_max={w_max:+.3e} Lam={lam_val:+.3e} FW={fw:.2e} | raw={raw_ub:8.5f} | CERT={cert_ub:8.5f} | w_clq={w_clq_tot:.4f}",
              flush=True)
        last_rec = {
            "tag": tag, "M_target": M_target, "beta": beta, "w_max": w_max,
            "Lam": lam_val, "FW": fw, "raw_ub": raw_ub, "cert_ub": cert_ub,
            "w_clq_tot": w_clq_tot, "z00": z00, "g0": g0, "sum_gp": sum_gp,
        }
        if cert_ub < best["cert_ub"] or (best["cert_ub"] == float("inf") and beta >= best["beta"]):
            best = last_rec
            best_x_cert = x_cert.copy()
    return best, y_cur, best_x_cert


def main():
    data = build_las2_c73()
    blk = build_stab_blocks(data)

    # 0. Sanity: Pure Las_2 at M=34.8 (reproduce Stage 23's ~34.39 CERT_UB in <15s!)
    A_empty = sp.csr_matrix((data["n_vars"], 0))
    b0, y0, _ = run_lbfgs_cert(blk, A_empty, 34.8, [(50.0, 150), (300.0, 250), (1200.0, 400), (3500.0, 400)], "Pure_Las2")

    # 1. Las_2 + CLQ3 + SA3 (prior-weighted, scale_clq=50.0!) at M = 34.5, 34.0, 33.5!
    A_clq3 = build_clq_matrix(data, include_clq4=False, include_sa3=True, scale_clq=50.0)
    b1, y1, x1 = run_lbfgs_cert(blk, A_clq3, 34.5, [(100.0, 150), (500.0, 300), (2000.0, 500), (6000.0, 600)], "CLQ3+SA3", y_init=y0)
    b1b, y1b, x1b = run_lbfgs_cert(blk, A_clq3, 34.0, [(300.0, 200), (1500.0, 450), (5000.0, 700), (12000.0, 700)], "CLQ3+SA3", y_init=y1)
    b1c, y1c, x1c = run_lbfgs_cert(blk, A_clq3, 33.5, [(500.0, 250), (2500.0, 500), (8000.0, 700)], "CLQ3+SA3", y_init=y1b)

    # 2. Las_2 + CLQ3 + CLQ4 + SA3 (prior-weighted, scale_clq=50.0!) at M = 34.2, 33.9, 33.4, 33.15!
    A_clq4 = build_clq_matrix(data, include_clq4=True, include_sa3=True, scale_clq=50.0)
    b2, y2, x2 = run_lbfgs_cert(blk, A_clq4, 34.2, [(150.0, 200), (800.0, 400), (3000.0, 600), (8000.0, 700)], "CLQ3+CLQ4+SA3", y_init=y1b)
    b2b, y2b, x2b = run_lbfgs_cert(blk, A_clq4, 33.9, [(500.0, 250), (2500.0, 500), (8000.0, 800), (16000.0, 800)], "CLQ3+CLQ4+SA3", y_init=y2)
    b2c, y2c, x2c = run_lbfgs_cert(blk, A_clq4, 33.3, [(800.0, 250), (3500.0, 500), (12000.0, 800)], "CLQ3+CLQ4+SA3", y_init=y2b)

    # Save best certificate if it beats Stage 23 (34.375333)!
    cands = [("clq3_M345", b1, x1, False), ("clq3_M340", b1b, x1b, False), ("clq3_M335", b1c, x1c, False),
             ("clq4_M342", b2, x2, True), ("clq4_M339", b2b, x2b, True), ("clq4_M333", b2c, x2c, True)]
    best_c = min(cands, key=lambda t: t[1]["cert_ub"])
    saved_cert = None
    if best_c[2] is not None and best_c[1]["cert_ub"] < 34.375333:
        np.savez_compressed("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle19_recovery/ur3_c73_las2_clq_cert.npz",
                            x_cert=best_c[2], include_clq4=np.array([int(best_c[3])]),
                            cert_ub=np.array([best_c[1]["cert_ub"]]), scale_clq=np.array([50.0]))
        saved_cert = best_c[0]

    out = {
        "submult_threshold_10_theta": 10.0 * THETA_C7,
        "theta_c7_3": THETA_C7 ** 3,
        "stage23_best_pure_las2": 34.375333,
        "saved_best_cert_key": saved_cert,
        "pure_M348": b0,
        "clq3_M345": b1, "clq3_M340": b1b, "clq3_M335": b1c,
        "clq4_M342": b2, "clq4_M339": b2b, "clq4_M333": b2c,
    }
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle19_recovery/ur3_c73_las2_clq_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\n=== DONE U-R3 Las_2(C_7^3) + CLQ3/CLQ4 ===", flush=True)
    for k in ("pure_M348", "clq3_M345", "clq3_M340", "clq3_M335", "clq4_M342", "clq4_M339", "clq4_M333"):
        r = out[k]
        print(f"  {k:10s}: raw={r['raw_ub']:.6f}, CERT={r['cert_ub']:.6f}, Lam={r['Lam']:+.3e}, FW={r['FW']:.2e}, w_clq={r['w_clq_tot']:.4f}", flush=True)


if __name__ == "__main__":
    main()
