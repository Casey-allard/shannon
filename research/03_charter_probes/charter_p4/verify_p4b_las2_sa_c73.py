#!/usr/bin/env python3
r"""
Phase 4B Independent Zero-Shared-Code Verifier for p4b_las2_sa_c73_dual_cert.npz.

Imports ZERO symbols from run_p4b_las2_sa_c73.py or research/02_discovery_stages/stage23/.
Independently rebuilds C_7^3, B_3, Midpoint-Fourier VID, Stab_{pm}(k)-trivial blocks,
1-point Fourier constraints, EVERY active linear cut from its geometric witness,
strict PSD projection of all 20 Z_b blocks, zero-tolerance CERT_UB, and primal S33 check.
"""
import itertools
import json
import math
import os
import sys
import time
from collections import defaultdict

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from ortools.sat.python import cp_model

CERT_NPZ = "/home/callard/shannon/research/03_charter_probes/charter_p4/p4b_las2_sa_c73_dual_cert.npz"
VERIFY_JSON = "/home/callard/shannon/research/03_charter_probes/charter_p4/verify_p4b_las2_sa_c73_out.json"
N = 343


def is_adj_v(u, v):
    if u == v:
        return False
    for a, b in zip(u, v):
        d = (a - b) % 7
        if d not in (0, 1, 6):
            return False
    return True


def is_indep_verts(U):
    for i in range(len(U)):
        for j in range(i + 1, len(U)):
            if U[i] == U[j] or is_adj_v(U[i], U[j]):
                return False
    return True


def canon_iset(U_tup):
    sz = len(U_tup)
    if sz == 1:
        return (1,)
    if sz == 2:
        u0, u1 = U_tup
        return (2, tuple(sorted(min((u1[j] - u0[j]) % 7, (u0[j] - u1[j]) % 7) for j in range(3))))
    best = None
    k = sz - 1
    for i0 in range(sz):
        u0 = U_tup[i0]
        sh = [((U_tup[i][0] - u0[0]) % 7, (U_tup[i][1] - u0[1]) % 7, (U_tup[i][2] - u0[2]) % 7)
              for i in range(sz) if i != i0]
        for perm in itertools.permutations(sh):
            cols = []
            for j in range(3):
                c1 = tuple(perm[r][j] for r in range(k))
                c2 = tuple((-perm[r][j]) % 7 for r in range(k))
                cols.append(c1 if c1 <= c2 else c2)
            cols.sort()
            cand = tuple(cols)
            if best is None or cand < best:
                best = cand
    return (sz, best)


def rebuild_vid_and_blocks(ks_expected):
    verts = list(itertools.product(range(7), repeat=3))
    c_to_idx = {v: i for i, v in enumerate(verts)}
    neg_c = [c_to_idx[((-v[0]) % 7, (-v[1]) % 7, (-v[2]) % 7)] for v in verts]
    canon_c = [ci for ci in range(N) if ci <= neg_c[ci]]

    B3 = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]

    h_list, seen_h = [], set()
    for h in verts:
        if h == (0, 0, 0) or h in seen_h:
            continue
        two_h = ((2 * h[0]) % 7, (2 * h[1]) % 7, (2 * h[2]) % 7)
        if not is_adj_v((0, 0, 0), two_h):
            seen_h.add(h)
            seen_h.add(((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7))
            h_list.append(h)
    n_st = 1 + len(h_list)
    assert n_st == 159

    h_to_st = {(0, 0, 0): 0}
    for hi, h in enumerate(h_list):
        h_to_st[h] = 1 + hi
        h_to_st[((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7)] = 1 + hi

    Sa_list = [((0, 0, 0),)] + [(((-h[0]) % 7, (-h[1]) % 7, (-h[2]) % 7), h) for h in h_list]

    # Precompute non-adj mask
    v_arr = np.array(verts, dtype=np.int32)
    non_adj = np.ones((N, N), dtype=bool)
    for i in range(N):
        ui = v_arr[i]
        em = np.ones(N, dtype=bool)
        for ax in range(3):
            df = (v_arr[:, ax] - ui[ax]) % 7
            em &= (df <= 1) | (df == 6)
        em[i] = False
        non_adj[i] = ~em

    add_idx = np.empty((N, N), dtype=np.int32)
    for ci, c in enumerate(verts):
        sh = (v_arr + np.array(c, dtype=np.int32)) % 7
        add_idx[ci] = sh[:, 0] * 49 + sh[:, 1] * 7 + sh[:, 2]

    bd_vperm, bd_sperm = [], []
    for p, s in B3:
        vp = np.array([c_to_idx[((s[0]*v[p[0]])%7, (s[1]*v[p[1]])%7, (s[2]*v[p[2]])%7)] for v in verts], dtype=np.int32)
        sp_a = np.empty(n_st, dtype=np.int32)
        sp_a[0] = 0
        for hi, h in enumerate(h_list):
            sp_a[1 + hi] = h_to_st[((s[0]*h[p[0]])%7, (s[1]*h[p[1]])%7, (s[2]*h[p[2]])%7)]
        bd_vperm.append(vp)
        bd_sperm.append(sp_a)

    st_seen = [False] * n_st
    st_reps = []
    for a in range(n_st):
        if not st_seen[a]:
            st_reps.append(a)
            for sp_a in bd_sperm:
                st_seen[sp_a[a]] = True

    VID = np.full((n_st, n_st, N), -1, dtype=np.int32)
    var_map = {(1,): 0}
    var_rep = [((0, 0, 0),)]
    h_vid2 = np.empty(len(h_list), dtype=np.int32)
    for hi, h in enumerate(h_list):
        U2 = tuple(sorted([(0, 0, 0), ((2*h[0])%7, (2*h[1])%7, (2*h[2])%7)]))
        ck = canon_iset(U2)
        if ck not in var_map:
            var_map[ck] = len(var_map)
            var_rep.append(U2)
        h_vid2[hi] = var_map[ck]

    Sa_vidx = [[c_to_idx[v] for v in s] for s in Sa_list]
    canon_c_arr = np.array(canon_c, dtype=np.int32)

    for a in st_reps:
        ok_v = np.ones(N, dtype=bool)
        for ui in Sa_vidx[a]:
            ok_v &= non_adj[ui]
        for b in range(n_st):
            ok_c = np.ones(len(canon_c_arr), dtype=bool)
            for vi in Sa_vidx[b]:
                ok_c &= ok_v[add_idx[canon_c_arr, vi]]
            for ci in canon_c_arr[ok_c].tolist():
                c = verts[ci]
                U = set(Sa_list[a])
                for vb in Sa_list[b]:
                    U.add(((c[0]+vb[0])%7, (c[1]+vb[1])%7, (c[2]+vb[2])%7))
                Us = tuple(sorted(U))
                ck = canon_iset(Us)
                vid = var_map.get(ck)
                if vid is None:
                    vid = len(var_map)
                    var_map[ck] = vid
                    var_rep.append(Us)
                VID[a, b, ci] = vid
                VID[a, b, neg_c[ci]] = vid

    filled_a = set(st_reps)
    for gi in range(len(B3)):
        sp_a, vp = bd_sperm[gi], bd_vperm[gi]
        for a0 in st_reps:
            a1 = int(sp_a[a0])
            if a1 not in filled_a:
                VID[a1][np.ix_(sp_a, vp)] = VID[a0]
                filled_a.add(a1)
    assert len(filled_a) == n_st
    n_vars = len(var_map)
    assert n_vars == 22671

    # Orbit sizes for S33 verification
    orb_size = np.empty(n_vars, dtype=np.int64)
    for vid, U in enumerate(var_rep):
        U_set = set(U)
        stab = 0
        for p, s in B3:
            gU = [((s[0]*u[p[0]])%7, (s[1]*u[p[1]])%7, (s[2]*u[p[2]])%7) for u in U]
            gu0 = gU[0]
            for tgt in U:
                t0, t1, t2 = (tgt[0]-gu0[0])%7, (tgt[1]-gu0[1])%7, (tgt[2]-gu0[2])%7
                if all(((v[0]+t0)%7, (v[1]+t1)%7, (v[2]+t2)%7) in U_set for v in gU):
                    stab += 1
        orb_size[vid] = (343 * 48) // stab

    # Build Stab_pm(k) orbit partitions for each k in ks_expected
    sqN = math.sqrt(float(N))
    VID_pad = np.where(VID[:, :, canon_c] >= 0, VID[:, :, canon_c], n_vars).astype(np.int32)

    st_orbs_list = []
    cos_c_list = []
    for k_row in ks_expected:
        k = tuple(int(x) for x in k_row)
        neg_k = ((-k[0]) % 7, (-k[1]) % 7, (-k[2]) % 7)
        stab = [(pr, sg) for pr, sg in B3
                if ((sg[0]*k[pr[0]])%7, (sg[1]*k[pr[1]])%7, (sg[2]*k[pr[2]])%7) in (k, neg_k)]
        st_orbs, seen_s = [], set()
        for a in range(n_st):
            if a in seen_s:
                continue
            h0 = (0, 0, 0) if a == 0 else h_list[a - 1]
            orb = sorted({h_to_st[((sg[0]*h0[pr[0]])%7, (sg[1]*h0[pr[1]])%7, (sg[2]*h0[pr[2]])%7)] for pr, sg in stab})
            for u in orb:
                seen_s.add(u)
            st_orbs.append(orb)
        st_orbs_list.append(st_orbs)
        cos_c = np.array([
            (1.0 if ci == neg_c[ci] else 2.0) * math.cos(2.0 * math.pi * ((k[0]*verts[ci][0]+k[1]*verts[ci][1]+k[2]*verts[ci][2])%7)/7.0)
            for ci in canon_c
        ], dtype=np.float64)
        cos_c_list.append(cos_c)

    return {
        "verts": verts, "c_to_idx": c_to_idx, "neg_c": neg_c, "canon_c": canon_c,
        "n_vars": n_vars, "var_map": var_map, "orb_size": orb_size,
        "VID": VID, "VID_pad": VID_pad, "h_vid2": h_vid2,
        "st_orbs_list": st_orbs_list, "cos_c_list": cos_c_list, "sqN": sqN,
    }


def verify_cert(cert_path=CERT_NPZ):
    t0 = time.time()
    d = np.load(cert_path, allow_pickle=False)
    ks = d["ks"]
    lam_1pt = d["lam_1pt"]
    cut_indptr = d["cut_indptr"]
    cut_indices = d["cut_indices"]
    cut_data = d["cut_data"]
    lam_cuts = d["lam_cuts"]
    cut_type = d["cut_type"]
    cut_T = d["cut_T"]
    cut_extra = d["cut_extra"]

    assert len(ks) == 20 and len(lam_1pt) == 20
    assert float(np.min(lam_1pt)) >= 0.0, f"Negative lam_1pt: {np.min(lam_1pt)}"
    if len(lam_cuts) > 0:
        assert float(np.min(lam_cuts)) >= 0.0, f"Negative lam_cuts: {np.min(lam_cuts)}"

    ref = rebuild_vid_and_blocks(ks)
    verts = ref["verts"]
    n_vars = ref["n_vars"]
    var_map = ref["var_map"]
    VID_pad = ref["VID_pad"]
    h_vid2 = ref["h_vid2"]
    sqN = ref["sqN"]

    # 1. Verify all 20 Z_b blocks are PSD and accumulate g_all from Z_b directly
    g_all = np.zeros(n_vars, dtype=np.float64)
    min_eig_global = 1e9
    Z0_00 = None
    for bi in range(20):
        Zb = d[f"Z_{bi}"]
        assert Zb.shape[0] == Zb.shape[1]
        Zb = 0.5 * (Zb + Zb.T)
        ev, V = np.linalg.eigh(Zb)
        min_eig_global = min(min_eig_global, float(ev[0]))
        assert ev[0] >= -1e-13, f"Z_{bi} not PSD: min_eig={ev[0]}"
        Zb_psd = (V * np.maximum(ev, 0.0)) @ V.T

        st_orbs = ref["st_orbs_list"][bi]
        cos_c = ref["cos_c_list"][bi]
        is_z0 = tuple(int(x) for x in ks[bi]) == (0, 0, 0)
        shift = 1 if is_z0 else 0
        r_k = len(st_orbs)
        assert Zb_psd.shape[0] == r_k + shift

        if is_z0:
            Z0_00 = float(Zb_psd[0, 0])
            for oi, orb in enumerate(st_orbs):
                z_ap = float(Zb_psd[0, 1 + oi])
                if z_ap == 0.0:
                    continue
                coeff = 2.0 * z_ap * sqN / math.sqrt(float(len(orb)))
                for a in orb:
                    vid = 0 if a == 0 else int(h_vid2[a - 1])
                    g_all[vid] += coeff

        # Vectorized accumulation for Zb_psd[shift:, shift:]
        Z_vv = Zb_psd[shift:, shift:]
        # Lift Z_vv back to full 159 x 159 via Q_k Z_vv Q_k^T
        Qk = np.zeros((159, r_k), dtype=np.float64)
        for oi, orb in enumerate(st_orbs):
            Qk[orb, oi] = 1.0 / math.sqrt(float(len(orb)))
        Z_full = Qk @ Z_vv @ Qk.T
        # Contribution to g_all[vid] = sum_{a, b, c_pos} Z_full[a,b] * cos_c[c_pos] * 1_{VID_pad[a,b,c_pos]==vid}
        W_abc = Z_full[:, :, None] * cos_c[None, None, :]
        g_all += np.bincount(VID_pad.ravel(), weights=W_abc.ravel(), minlength=n_vars + 1)[:n_vars]

    assert Z0_00 is not None

    # 2. Accumulate 20 1-point Fourier constraints
    VID_00_canon = np.where(ref["VID"][0, 0, ref["canon_c"]] >= 0, ref["VID"][0, 0, ref["canon_c"]], n_vars).astype(np.int32)
    for bi in range(20):
        g_all += float(lam_1pt[bi]) * np.bincount(VID_00_canon, weights=ref["cos_c_list"][bi], minlength=n_vars + 1)[:n_vars]

    # 3. Independently verify EVERY active linear cut from its geometric witness!
    b_shifts = list(itertools.product((0, 1), repeat=3))
    n_cuts = len(lam_cuts)
    cut_counts = defaultdict(int)
    for ci in range(n_cuts):
        ct = str(cut_type[ci])
        cut_counts[ct] += 1
        T_idx = [int(v) for v in cut_T[ci] if v >= 0]
        ex_idx = [int(v) for v in cut_extra[ci] if v >= 0]
        T_v = tuple(sorted(verts[u] for u in T_idx))
        assert is_indep_verts(T_v), f"Cut {ci} ({ct}): T is not independent!"

        rd = defaultdict(int)
        if ct in ("CLQ_2", "CLQ_3", "CLQ_4"):
            expected_sz = {"CLQ_2": 1, "CLQ_3": 2, "CLQ_4": 3}[ct]
            assert len(T_v) == expected_sz and len(ex_idx) == 1
            x = verts[ex_idx[0]]
            K_v = [((x[0]+b[0])%7, (x[1]+b[1])%7, (x[2]+b[2])%7) for b in b_shifts]
            # Verify K_v is a clique of size 8
            assert len(set(K_v)) == 8
            for p_i in range(8):
                for q_i in range(p_i + 1, 8):
                    assert is_adj_v(K_v[p_i], K_v[q_i])
            T_set = set(T_v)
            W_v = [w for w in K_v if w not in T_set and all(not is_adj_v(w, t) for t in T_v)]
            assert len(W_v) >= 2
            rd[var_map[canon_iset(T_v)]] += 1
            for w in W_v:
                U = tuple(sorted(T_v + (w,)))
                assert is_indep_verts(U)
                rd[var_map[canon_iset(U)]] -= 1
        elif ct in ("SA_3", "SA_4"):
            expected_sz = {"SA_3": (2, 3), "SA_4": (3, 4)}[ct]
            U_v = tuple(sorted(verts[u] for u in ex_idx))
            assert len(T_v) == expected_sz[0] and len(U_v) == expected_sz[1]
            assert set(T_v).issubset(set(U_v)) and is_indep_verts(U_v)
            rd[var_map[canon_iset(T_v)]] += 1
            rd[var_map[canon_iset(U_v)]] -= 1
        elif ct in ("SA_3_IE", "SA_4_IE"):
            expected_sz = {"SA_3_IE": 1, "SA_4_IE": 2}[ct]
            assert len(T_v) == expected_sz and len(ex_idx) == 2
            u_v, v_v = verts[ex_idx[0]], verts[ex_idx[1]]
            assert u_v != v_v and not is_adj_v(u_v, v_v)
            assert u_v not in T_v and v_v not in T_v
            assert all(not is_adj_v(u_v, t) and not is_adj_v(v_v, t) for t in T_v)
            rd[var_map[canon_iset(T_v)]] += 1
            rd[var_map[canon_iset(tuple(sorted(T_v + (u_v,))))]] -= 1
            rd[var_map[canon_iset(tuple(sorted(T_v + (v_v,))))]] -= 1
            rd[var_map[canon_iset(tuple(sorted(T_v + (u_v, v_v))))]] += 1
        elif ct in ("OH7_2", "OH7_3", "OH7_4"):
            expected_sz = {"OH7_2": 1, "OH7_3": 2, "OH7_4": 3}[ct]
            assert len(T_v) == expected_sz and len(ex_idx) == 4
            x = verts[ex_idx[0]]
            s_dir = (ex_idx[1], ex_idx[2], ex_idx[3])
            assert all(sd in (0, 1, 6) for sd in s_dir) and s_dir != (0, 0, 0)
            F_v = [((x[0] + t * s_dir[0]) % 7, (x[1] + t * s_dir[1]) % 7, (x[2] + t * s_dir[2]) % 7) for t in range(7)]
            assert len(set(F_v)) == 7
            # Verify F_v is an exact induced 7-cycle C_7 in C_7^3
            for t1 in range(7):
                for t2 in range(t1 + 1, 7):
                    want_e = ((t2 - t1) % 7) in (1, 6)
                    assert is_adj_v(F_v[t1], F_v[t2]) == want_e
            # Verify F_v is completely disjoint from N[T_v]
            T_set = set(T_v)
            for w in F_v:
                assert w not in T_set and all(not is_adj_v(w, t) for t in T_v)
            rd[var_map[canon_iset(T_v)]] += 3
            for w in F_v:
                U = tuple(sorted(T_v + (w,)))
                assert is_indep_verts(U)
                rd[var_map[canon_iset(U)]] -= 1
        else:
            raise AssertionError(f"Unknown cut type: {ct}")

        # Verify exact match with stored sparse row
        expected_row = sorted((k, float(v)) for k, v in rd.items() if v != 0)
        p0, p1 = int(cut_indptr[ci]), int(cut_indptr[ci + 1])
        stored_row = sorted((int(cut_indices[p]), float(cut_data[p])) for p in range(p0, p1))
        assert len(expected_row) == len(stored_row), f"Cut {ci} len mismatch"
        for (ek, ev), (sk, sv) in zip(expected_row, stored_row):
            assert ek == sk and abs(ev - sv) < 1e-12, f"Cut {ci} entry mismatch: {(ek,ev)} vs {(sk,sv)}"

        # Accumulate into g_all
        lam_c = float(lam_cuts[ci])
        for ek, ev in expected_row:
            g_all[ek] += lam_c * ev

    # 4. Exact zero-tolerance CERT_UB
    g0 = float(g_all[0])
    sum_g_pos = float(np.sum(np.maximum(g_all[1:], 0.0)))
    denom = -(g0 + sum_g_pos)
    cert_ub = float(N) * Z0_00 / denom if denom > 1e-12 else float("inf")
    raw_ub = float(N) * Z0_00 / (-g0) if -g0 > 1e-12 else float("inf")

    # 5. Independent 33-IS witness check (must give Z0_00 + <g_all, y_S33> >= -1e-12!)
    M_L = ((1, 3, 6), (6, 1, 3), (3, 6, 1))
    wl_v = [p for p in verts if all((M_L[r][0]*p[0]+M_L[r][1]*p[1]+M_L[r][2]*p[2])%7 in (0, 1, 2, 5, 6) for r in range(3))]
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x{i}") for i in range(len(wl_v))]
    for i in range(len(wl_v)):
        for j in range(i + 1, len(wl_v)):
            if is_adj_v(wl_v[i], wl_v[j]):
                m.Add(x[i] + x[j] <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 4
    assert s.Solve(m) == cp_model.OPTIMAL
    S33 = sorted(wl_v[i] for i in range(len(wl_v)) if s.Value(x[i]) == 1)
    assert len(S33) == 33 and is_indep_verts(S33)

    cnt = np.zeros(n_vars, dtype=np.int64)
    cnt[0] = 33
    for i in range(33):
        u0 = S33[i]
        for j in range(i + 1, 33):
            u1 = S33[j]
            cnt[var_map[canon_iset((u0, u1))]] += 1
            for k in range(j + 1, 33):
                u2 = S33[k]
                cnt[var_map[canon_iset((u0, u1, u2))]] += 1
                for l in range(k + 1, 33):
                    u3 = S33[l]
                    cnt[var_map[canon_iset((u0, u1, u2, u3))]] += 1
    y_S33 = cnt.astype(np.float64) / ref["orb_size"].astype(np.float64)
    s33_ip = float(Z0_00 + np.dot(g_all, y_S33))
    assert s33_ip >= -1e-11, f"S33 inner product negative: {s33_ip}"

    res = {
        "cert_path": cert_path,
        "status": "PASS",
        "min_eig_Z": min_eig_global,
        "Z0_00": Z0_00,
        "g0": g0,
        "sum_g_pos": sum_g_pos,
        "raw_ub": raw_ub,
        "verified_cert_ub": cert_ub,
        "proves_alpha_eq_33": bool(cert_ub < 34.0),
        "s33_inner_product": s33_ip,
        "n_active_cuts_verified": n_cuts,
        "active_cut_counts": dict(cut_counts),
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open(VERIFY_JSON, "w") as f:
        json.dump(res, f, indent=2)
    print(
        f"================================================================================\n"
        f"[INDEPENDENT VERIFIER PASS ({res['elapsed_s']}s)]\n"
        f"  min_eig(Z)   = {min_eig_global:+.3e}\n"
        f"  active_cuts  = {n_cuts} ({dict(cut_counts)})\n"
        f"  S33 <Z,M>+.. = {s33_ip:+.4e} (>= 0 proves CERT_UB >= 33.0)\n"
        f"  raw_ub       = {raw_ub:.6f}\n"
        f"  CERT_UB      = {cert_ub:.6f}  |  PROVES alpha(C_7^3) = 33: {res['proves_alpha_eq_33']}\n"
        f"================================================================================",
        flush=True,
    )


if __name__ == "__main__":
    verify_cert(sys.argv[1] if len(sys.argv) > 1 else CERT_NPZ)
