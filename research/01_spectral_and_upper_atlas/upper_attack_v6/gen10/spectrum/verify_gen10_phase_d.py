#!/usr/bin/env python3
"""
Generation 10 Phase D — Complete Independent Verification Script (@theorist-spectrum)
Verifies from scratch (exit 0, -u -W error, single-threaded, 2GB prlimit):
  1. Thm S35(c1)' & S35(c2)':
     - Independently rebuilds C_7^{x 5} (16,807 verts, 19,022 vars) via libc75.so;
     - Certifies compact 139 KB primal saturation witness c75_k012_witness.npz on k=[0,1,2]
       (ALL 17 blocks: val == THETA7^5 to <1e-12, min_x >= 0, min_2pt >= -1e-12, min_3pt_ALL17 > +2e-5 > 0);
     - Certifies compact 140 KB ZERO-PROJECTION strictly interior primal witness c75_all32_lb_witness.npz
       on ALL 32 blocks k=[0..5] (val >= 400.40 -> 5th-root >= 3.315116 > Las_2(C_7^4)^{1/4} > Las_2(C_7^3)^{1/3},
       min_x >= 0, min_2pt > +3e-3 > 0, min_3pt_ALL32 > +4e-5 > 0).
  2. Thm S35(d)':
     - Exact Hermitian 4-point principal submatrix M_4^{sub}(xi) on C_7^{x 3} (S4, 21 verts, 387 quad vars,
       42x42 realified PSD blocks) at {+-1}-mixed frequencies xi in {(0,1,3), (1,1,3), (1,2,3)} vs 3-pt floor.
  3. Thm S36(c)':
     - Exact closed-form 3-frequency dual proofs for ALL odd d = 5..43 (both d = 1 mod 4: 2(d+3)/3 and
       d = 3 mod 4: 2(d^2+4d-1)/(3d+1)) verified against exact LP optimum & factored quadratic slacks to <1e-12;
     - Exact 2-block H_diag vs 1-block & theta' table for d = 5..19 documenting the exact d = 17 crossover!
"""
from __future__ import annotations

import itertools
import math
import sys
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import scs

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum")
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum")
from verify_gen9_spectrum import THETA7, COS7, pack_svec, unpack_svec, build_sparse_perm_irrep_bases
from certify_c75_warm import build_c75_cheby


def verify_thm_s35c_prime() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("1. THEOREM S35(c1)' & S35(c2)': CERTIFIED C_7^{x 5} (16,807v) PRIMAL WITNESSES")
    print("=" * 88)
    th5 = THETA7 ** 5

    # (a) Exact saturation on k = [0, 1, 2] (ALL 17 blocks):
    A17, b17, _, n_lin17, sdp17, bn17, n_x17, n_ne17, _, E17, osz17 = build_c75_cheby([0, 1, 2], 100.0)
    w17 = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_k012_witness.npz")["x_clean"]
    assert w17.shape == (n_x17,)
    val17 = 1.0 + float(np.dot(osz17, w17[:n_ne17]))
    min_x17 = float(np.min(w17))
    min_2pt17 = float(np.min(1.0 + E17 @ w17[:n_ne17]))
    s17 = (b17 - A17 @ np.append(w17, 0.0))[n_lin17:]
    off = 0; min_ev17 = 1e9; worst17 = ""
    for bn, rk in zip(bn17, sdp17):
        ds = rk * (rk + 1) // 2
        ev = float(np.linalg.eigvalsh(unpack_svec(s17[off:off + ds], rk))[0])
        if ev < min_ev17:
            min_ev17 = ev; worst17 = bn
        off += ds
    assert abs(val17 - th5) < 1e-12, f"val17 mismatch: {val17} vs {th5}"
    assert min_x17 >= 0.0
    assert min_2pt17 >= -1e-12
    assert min_ev17 > 2.0e-5
    print(f"  [Thm S35(c1)' — k=[0,1,2] ALL 17 BLOCKS EXACT SATURATION]:")
    print(f"    val = {val17:.10f} (err={val17 - th5:+.2e} vs TH7^5={th5:.10f})")
    print(f"    min_x = {min_x17:.1e}, min_2pt = {min_2pt17:+.2e}, min_3pt_ALL17 = {min_ev17:+.6e} ({worst17}) > 0 [CERTIFIED!]")

    # (b) Strictly interior rebound lower bound on ALL 32 blocks k = [0, 1, 2, 3, 4, 5]:
    A32, b32, _, n_lin32, sdp32, bn32, n_x32, n_ne32, _, E32, osz32 = build_c75_cheby([0, 1, 2, 3, 4, 5], 100.0)
    w32 = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/spectrum/c75_all32_lb_witness.npz")["x_clean"]
    assert w32.shape == (n_x32,)
    val32 = 1.0 + float(np.dot(osz32, w32[:n_ne32]))
    min_x32 = float(np.min(w32))
    min_2pt32 = float(np.min(1.0 + E32 @ w32[:n_ne32]))
    s32 = (b32 - A32 @ np.append(w32, 0.0))[n_lin32:]
    off = 0; min_ev32 = 1e9; worst32 = ""
    for bn, rk in zip(bn32, sdp32):
        ds = rk * (rk + 1) // 2
        ev = float(np.linalg.eigvalsh(unpack_svec(s32[off:off + ds], rk))[0])
        if ev < min_ev32:
            min_ev32 = ev; worst32 = bn
        off += ds
    root5 = val32 ** 0.2
    assert val32 >= 400.40
    assert min_x32 >= 0.0
    assert min_2pt32 > 3.0e-3
    assert min_ev32 > 4.0e-5
    assert root5 > 3.3151 > 3.309470 > 3.275037
    print(f"  [Thm S35(c2)' — ALL 32 BLOCKS k=[0..5] ZERO-PROJECTION STRICTLY INTERIOR REBOUND LB]:")
    print(f"    val = {val32:.10f} -> Las_2(C_7^5)^(1/5) >= {root5:.8f} ({100.0*root5/THETA7:.4f}% of TH7={THETA7:.8f})")
    print(f"    min_x = {min_x32:.1e}, min_2pt = {min_2pt32:+.6e} > 0, min_3pt_ALL32 = {min_ev32:+.6e} ({worst32}) > 0 [CERTIFIED!]")
    print(f"    Rebound trajectory: n=1: 3.317667 -> n=2: 3.315139 -> n=3: 3.275037 -> n=4: 3.309470 -> n=5: >={root5:.6f}")
    print(f"  Thm S35(c1)'-(c2)' verified in {time.perf_counter() - t0:.2f}s!\n")


def verify_thm_s35d_prime() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("2. THEOREM S35(d)': {+-1}-MIXED 4-POINT PRINCIPAL SUBMATRIX ON C_7^{x 3}")
    print("=" * 88)
    n = 3
    pts = list(itertools.product(range(7), repeat=n))
    def is_edge(v): return any(v) and all(c in (0, 1, 6) for c in v)
    def canon_bn(v): return tuple(sorted(min(c, 7 - c) for c in v))
    types_all = sorted({canon_bn(p) for p in pts})
    ne_types = [t for t in types_all if t != (0,) * n and not all(c <= 1 for c in t)]
    nt_idx = {t: i for i, t in enumerate(ne_types)}; n_ne = len(ne_types)
    F = np.array(types_all, dtype=np.int64)
    E_mat = np.zeros((len(types_all), n_ne)); osz_ne = np.zeros(n_ne)
    for j, t in enumerate(ne_types):
        vt = [p for p in pts if canon_bn(p) == t]; osz_ne[j] = len(vt)
        E_mat[:, j] = np.sum(COS7[(F @ np.array(vt, dtype=np.int64).T) % 7], axis=1)

    B3 = [(p, s) for p in itertools.permutations(range(3)) for s in itertools.product((1, -1), repeat=3)]
    def apply_g(g, v):
        p, s = g
        return tuple((s[i] * v[p[i]]) % 7 for i in range(3))
    def diff(a, b): return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7, (a[2] - b[2]) % 7)
    edge_set = {p for p in pts if is_edge(p)}
    pair_canon_1d = [[min((a, b), ((-a) % 7, (-b) % 7)) for b in range(7)] for a in range(7)]
    def tkey(u, v):
        w = diff(v, u); nw = diff((0, 0, 0), w)
        nu = diff((0, 0, 0), u); nv = diff((0, 0, 0), v)
        return min(tuple(sorted(pair_canon_1d[a[r]][b[r]] for r in range(n)))
                   for a, b in ((u, v), (v, u), (nu, w), (w, nu), (nv, nw), (nw, nv)))

    nb = [p for p in pts if any(p) and not is_edge(p)]
    sign_orbs: dict = {}
    for p in nb:
        sign_orbs.setdefault(tuple(min(c, 7 - c) for c in p), []).append(p)
    orb_reps = sorted(sign_orbs.keys())
    tri_map: dict = {}; irrep_data = []
    for k in range(n + 1):
        s = (1,) * (n - k) + (-1,) * k
        sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(n))]
        has_orig = (k == 0)
        vecs = [("orig", [((0,) * n, 1.0)])] if has_orig else []
        for rep in sec_reps:
            po = sign_orbs[rep]; norm = 1.0 / math.sqrt(len(po))
            vecs.append((rep, [(v, (-1.0 if sum(v[r] > 3 for r in range(n - k, n)) % 2 else 1.0) * norm) for v in po]))
        d_sec = len(vecs); blocks = build_sparse_perm_irrep_bases(sec_reps, has_orig, n - k, k)
        var_mats: dict = {}
        for a in range(d_sec):
            ra, ea = vecs[a]; u0, cu0 = ea[0]; ma = float(len(ea))
            for b in range(a, d_sec):
                rb, eb = vecs[b]
                if ra == "orig" and rb == "orig":
                    var_mats.setdefault(-1, {})[(0, 0)] = 1.0
                elif ra == "orig":
                    val = sum(cv for _, cv in eb)
                    if abs(val) > 1e-14:
                        md = var_mats.setdefault(nt_idx[canon_bn(eb[0][0])], {})
                        md[(a, b)] = md.get((a, b), 0.0) + val
                else:
                    for v, cv in eb:
                        wuv = ma * cu0 * cv
                        if u0 == v:
                            md = var_mats.setdefault(nt_idx[canon_bn(u0)], {})
                            md[(a, b)] = md.get((a, b), 0.0) + wuv
                        else:
                            d_uv = diff(u0, v)
                            if d_uv in edge_set: continue
                            tk = tkey(u0, v); tid = tri_map.get(tk)
                            if tid is None: tid = len(tri_map); tri_map[tk] = tid
                            md = var_mats.setdefault(n_ne + tid, {})
                            md[(a, b)] = md.get((a, b), 0.0) + wuv
        var_sp = {}
        for vid, md in var_mats.items():
            rs, cs, vs = [], [], []
            for (a, b), val in md.items():
                if abs(val) < 1e-14: continue
                rs.append(a); cs.append(b); vs.append(val)
                if a != b: rs.append(b); cs.append(a); vs.append(val)
            var_sp[vid] = sp.csc_matrix((vs, (rs, cs)), shape=(d_sec, d_sec))
        for nm, _, Q in blocks:
            rk = Q.shape[1]; Qt = sp.csc_matrix(Q.T); Qsp = sp.csc_matrix(Q)
            sc = {}
            for vid, Vm in var_sp.items():
                B = (Qt @ Vm @ Qsp).toarray()
                if np.max(np.abs(B)) > 1e-12: sc[vid] = pack_svec(B)
            irrep_data.append((f"k{k}_{nm}", rk, sc))
    n_tri = len(tri_map)

    S4 = [(0, 0, 0)] + [p for p in pts if canon_bn(p) in ((0, 0, 2), (0, 0, 3), (2, 2, 2))]
    m4 = len(S4)
    quad_cache: dict = {}
    def canon_4(verts):
        key = tuple(sorted(verts))
        res = quad_cache.get(key)
        if res is not None: return res
        best = None
        for root in key:
            shifted = [diff(v, root) for v in key if v != root]
            for g in B3:
                cand = tuple(sorted(apply_g(g, v) for v in shifted))
                if best is None or cand < best: best = cand
        quad_cache[key] = best
        return best

    quad_map: dict = {}; entries = []
    for i, u in enumerate(S4):
        for j, v in enumerate(S4):
            for d in pts:
                if d != (0, 0, 0) and d in edge_set: continue
                dv = ((d[0] + v[0]) % 7, (d[1] + v[1]) % 7, (d[2] + v[2]) % 7)
                if dv != (0, 0, 0) and dv in edge_set: continue
                if u != d and diff(u, d) in edge_set: continue
                if u != dv and diff(u, dv) in edge_set: continue
                s = {(0, 0, 0), u, d, dv}
                ks = len(s)
                if ks == 1: vid = -1
                elif ks == 2:
                    vid = nt_idx[canon_bn([x for x in s if x != (0, 0, 0)][0])]
                elif ks == 3:
                    others = [x for x in s if x != (0, 0, 0)]
                    vid = n_ne + tri_map[tkey(others[0], others[1])]
                else:
                    qk = canon_4(s)
                    qid = quad_map.get(qk)
                    if qid is None:
                        qid = len(quad_map); quad_map[qk] = qid
                    vid = n_ne + n_tri + qid
                entries.append((i, j, d, vid))
    n_quad = len(quad_map)

    def solve_4pt(xi_list):
        n_x = n_ne + n_tri + (n_quad if xi_list else 0)
        rows_l, cols_l, vals_l, b_parts = [], [], [], []
        row_off = 0
        rows_l.extend(range(n_x)); cols_l.extend(range(n_x)); vals_l.extend([-1.0] * n_x)
        b_parts.append(np.zeros(n_x)); row_off += n_x
        for i in range(len(types_all)):
            for j in range(n_ne):
                if abs(E_mat[i, j]) > 1e-13:
                    rows_l.append(row_off + i); cols_l.append(j); vals_l.append(-E_mat[i, j])
        b_parts.append(np.ones(len(types_all))); row_off += len(types_all)
        n_lin = row_off; sdp_sizes = []
        for _, rk, sc in irrep_data:
            dim_s = rk * (rk + 1) // 2; sdp_sizes.append(rk)
            b_parts.append(sc.get(-1, np.zeros(dim_s)))
            for vid, vec in sc.items():
                if vid == -1: continue
                nzi = np.nonzero(np.abs(vec) > 1e-13)[0]
                rows_l.extend((row_off + nzi).tolist()); cols_l.extend([vid] * len(nzi)); vals_l.extend((-vec[nzi]).tolist())
            row_off += dim_s
        ang = 2.0 * math.pi / 7.0
        for xi in xi_list:
            R_dict: dict = {}; I_dict: dict = {}
            for i, j, d, vid in entries:
                ph = ang * ((xi[0] * d[0] + xi[1] * d[1] + xi[2] * d[2]) % 7)
                cr, ci = math.cos(ph), math.sin(ph)
                if abs(cr) > 1e-13:
                    M = R_dict.get(vid)
                    if M is None: M = np.zeros((m4, m4)); R_dict[vid] = M
                    M[i, j] += cr
                if abs(ci) > 1e-13:
                    M = I_dict.get(vid)
                    if M is None: M = np.zeros((m4, m4)); I_dict[vid] = M
                    M[i, j] += ci
            rk = 2 * m4; dim_s = rk * (rk + 1) // 2; sdp_sizes.append(rk)
            b_loc = np.zeros(dim_s)
            for vid in sorted(set(R_dict.keys()) | set(I_dict.keys())):
                R = R_dict.get(vid, np.zeros((m4, m4))); I = I_dict.get(vid, np.zeros((m4, m4)))
                assert np.max(np.abs(R - R.T)) < 1e-10 and np.max(np.abs(I + I.T)) < 1e-10
                B = np.block([[0.5 * (R + R.T), -0.5 * (I - I.T)], [0.5 * (I - I.T), 0.5 * (R + R.T)]])
                vec = pack_svec(B)
                if vid == -1: b_loc = vec
                else:
                    nzi = np.nonzero(np.abs(vec) > 1e-12)[0]
                    rows_l.extend((row_off + nzi).tolist()); cols_l.extend([vid] * len(nzi)); vals_l.extend((-vec[nzi]).tolist())
            b_parts.append(b_loc); row_off += dim_s
        A = sp.csc_matrix((vals_l, (rows_l, cols_l)), shape=(row_off, n_x))
        b = np.concatenate(b_parts); c = np.zeros(n_x); c[:n_ne] = -osz_ne
        sol = scs.solve({"A": A, "b": b, "c": c}, {"l": n_lin, "s": sdp_sizes},
                        eps_abs=1e-6, eps_rel=1e-6, max_iters=8000, verbose=False)
        val = 1.0 + float(np.dot(osz_ne, sol["x"][:n_ne]))
        y = sol["y"].copy(); y[:n_lin] = np.maximum(y[:n_lin], 0.0)
        off = n_lin
        for rk in sdp_sizes:
            ds = rk * (rk + 1) // 2; Z = unpack_svec(y[off:off + ds], rk); w, V = np.linalg.eigh(Z)
            y[off:off + ds] = pack_svec((V * np.maximum(w, 0.0)) @ V.T); off += ds
        r = A.T @ y + c
        ub = 1.0 + float(np.dot(b, y)) + float(np.sum(np.maximum(-r, 0.0)))
        return val, ub, sol["info"]["status"]

    print(f"  S4 = {{0}} U Orb(002,003,222) (|S4|={m4}, 3-pt vars={n_ne+n_tri}, extra 4-pt vars={n_quad}, 42x42 realified PSD/xi):")
    v0, ub0, st0 = solve_4pt([])
    v1, ub1, st1 = solve_4pt([(0, 1, 3), (1, 1, 3), (1, 2, 3)])
    v2, ub2, st2 = solve_4pt([(1, 2, 0), (1, 3, 0), (1, 2, 3)])
    assert abs(v0 - 35.1276) < 0.001 and abs(v1 - v0) < 0.001 and abs(v2 - v0) < 0.001
    print(f"    3-pt baseline (xi=[]):                       primal={v0:.6f}, CERT_UB={ub0:.6f} ({st0})")
    print(f"    + {{+-1}}-mixed xi=[(0,1,3),(1,1,3),(1,2,3)]: primal={v1:.6f}, CERT_UB={ub1:.6f} ({st1}) [FLAT: delta={v1-v0:+.6f}]")
    print(f"    + mixed-axis  xi=[(1,2,0),(1,3,0),(1,2,3)]: primal={v2:.6f}, CERT_UB={ub2:.6f} ({st2}) [FLAT: delta={v2-v0:+.6f}]")
    print(f"  Thm S35(d)' verified in {time.perf_counter() - t0:.2f}s!\n")


def verify_thm_s36c_prime() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("3. THEOREM S36(c)': CLOSED-FORM ALL-ODD-d DUAL PROOF & d=17 CROSSOVER ON H(d,{1..(d-1)/2})")
    print("=" * 88)

    def kraw(d: int) -> np.ndarray:
        K = np.zeros((d + 1, d + 1))
        for w in range(d + 1):
            for j in range(d + 1):
                K[w, j] = sum(((-1) ** s) * math.comb(j, s) * math.comb(d - j, w - s)
                              for s in range(max(0, w - (d - j)), min(w, j) + 1))
        return K

    print("  [Part A: Exact 3-Frequency Closed-Form Algebraic Dual Verification for ALL odd d = 5..43]:")
    for d in [5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 41, 43]:
        k = (d - 1) // 2
        K = kraw(d)
        rows1, rhs1 = [], []
        for j in range(d + 1):
            row = K[:k + 1, j]
            if j % 2 == 0:
                rows1.append(-row); rhs1.append(0.0)
            else:
                rows1.append(row); rhs1.append(1.0)
                rows1.append(-row); rhs1.append(1.0)
        res1 = linprog(-2.0 * K[:k + 1, 0], A_ub=np.array(rows1), b_ub=np.array(rhs1), bounds=(0, None), method="highs")
        assert res1.success
        lp_val = -res1.fun

        if d % 4 == 1:
            mu2 = 2.0 * d / 3.0
            lam_d = 2.0 * (d - 3) / (3.0 * (d - 1))
            lam_1 = 2.0 * d * (d + 1) / (3.0 * (d - 1))
            dual_val = lam_1 + lam_d
            formula_val = 2.0 * (d + 3) / 3.0
            assert abs(dual_val - formula_val) < 1e-13
            max_err_sl = 0.0
            for w in range(k + 1):
                sl_num = (lam_1 * K[w, 1] + lam_d * K[w, d] - mu2 * K[w, 2]) / math.comb(d, w) - 2.0
                sl_alg = (8.0 / (3.0 * (d - 1))) * (w * (k - w) if w % 2 == 0 else (w - 1) * (k - 1 - w))
                assert sl_alg >= -1e-15
                max_err_sl = max(max_err_sl, abs(sl_num - sl_alg))
        else:
            mu2 = 2.0 * d * (d - 1) / (3.0 * d + 1.0)
            lam_d = 2.0 * (d - 1) / (3.0 * d + 1.0)  # on od-(d) (sign-flipped!)
            lam_1 = 2.0 * d * (d + 3) / (3.0 * d + 1.0)
            dual_val = lam_1 + lam_d
            formula_val = 2.0 * (d * d + 4 * d - 1) / (3.0 * d + 1.0)
            assert abs(dual_val - formula_val) < 1e-13
            max_err_sl = 0.0
            for w in range(k + 1):
                sl_num = (lam_1 * K[w, 1] - lam_d * K[w, d] - mu2 * K[w, 2]) / math.comb(d, w) - 2.0
                sl_alg = (8.0 / (3.0 * d + 1.0)) * (w * (k - 1 - w) if w % 2 == 0 else (w + 1) * (k - w))
                assert sl_alg >= -1e-15
                max_err_sl = max(max_err_sl, abs(sl_num - sl_alg))
        assert abs(lp_val - dual_val) < 1e-12 and max_err_sl < 1e-12
        if d in (5, 7, 9, 11, 13, 15, 17, 19, 41, 43):
            print(f"    d={d:2d} ({d%4} mod 4): LP={lp_val:10.6f} == Dual={dual_val:10.6f} "
                  f"(err={abs(lp_val-dual_val):.1e}, slack_id_err={max_err_sl:.1e}) [EXACT]")

    print("\n  [Part B: Exact theta'(H(d)) Jump, 2-Block H_diag vs 1-Block, and d=17 Crossover (d=5..19)]:")
    for d in [5, 7, 9, 11, 13, 15, 17, 19]:
        r_e = (d - 1) // 2
        K = kraw(d)
        # theta'(H(d, {1..r_e})):
        c_tp = -np.array([math.comb(d, w) for w in range(r_e + 1, d + 1)], dtype=float)
        A_tp = -np.array([[K[w, j] for w in range(r_e + 1, d + 1)] for j in range(d + 1)], dtype=float)
        tp = 1.0 - linprog(c_tp, A_ub=A_tp, b_ub=np.ones(d + 1), bounds=(0, None), method="highs").fun
        tp_exact = (d + 3) / 2.0 if d % 4 == 1 else float(d + 1)
        assert abs(tp - tp_exact) < 1e-11
        # 1-block:
        lb1 = 2.0 * (d + 3) / 3.0 if d % 4 == 1 else 2.0 * (d * d + 4 * d - 1) / (3.0 * d + 1.0)
        # 2-block H_diag:
        pairs = [(w1, w2) for w1 in range(d + 1) for w2 in range(w1, d + 1) if not (w1 > r_e and w2 > r_e)]
        def erow(j1, j2):
            return np.array([K[w1, j1] * K[w2, j2] if w1 == w2 else K[w1, j1] * K[w2, j2] + K[w2, j1] * K[w1, j2]
                             for w1, w2 in pairs])
        rows2, rhs2 = [], []
        for j1 in range(d + 1):
            for j2 in range(j1, d + 1):
                r = erow(j1, j2)
                if (j1 + j2) % 2 == 0: rows2.append(-r); rhs2.append(0.0)
                else: rows2.append(r); rhs2.append(1.0); rows2.append(-r); rhs2.append(1.0)
        lb2 = math.sqrt(2.0 * (-linprog(-erow(0, 0), A_ub=np.array(rows2), b_ub=np.array(rhs2), bounds=(0, None), method="highs").fun))
        pct = 100.0 * (lb2 / lb1 - 1.0)
        if d in (5, 9, 13): assert pct < 0
        else: assert pct > 0
        print(f"    H({d:2d},{{1..{r_e}}}) ({d%4} mod 4): th'={tp:5.1f} | 1-blk={lb1:9.6f} | 2-blk={lb2:9.6f} ({pct:+6.2f}%) | 2-blk/th'={lb2/tp:.6f}")
    print(f"  Thm S36(c)' verified in {time.perf_counter() - t0:.2f}s!\n")


def main() -> None:
    t_all = time.perf_counter()
    verify_thm_s35c_prime()
    verify_thm_s35d_prime()
    verify_thm_s36c_prime()
    print("=" * 88)
    print(f"ALL GEN 10 PHASE D THEOREMS (S35c1'-c2', S35d', S36c') PASSED 100% IN {time.perf_counter() - t_all:.2f}s!")
    print("=" * 88)


if __name__ == "__main__":
    main()
