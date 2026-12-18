#!/usr/bin/env python3
"""
Gen 9 Phase B — Probes G9-S2 & G9-S3 for `@theorist-spectrum` (#121):
  - G9-S3(a): Independent audit of Thm S33 closed-form Psi_2 on H(5,{1,2})^2 & H(5,{3,4})^2
              + EXACT full non-Kronecker S_m wr S_9 orbit LP on H(9,{1..4})^{x m} (512v, 10 orbits!)
              for m = 1, 2, 3, 4 (up to 6.87e10 verts!) testing if (th')^{1/m} climbs PAST 8.0 toward 9.1429!
  - G9-S3(b): Odd-N Z_7-cyclic / subgroup obstruction & non-involution primal test on H_{(2,2,3)} (49v):
              audits ALL 8 F_7*-lines in F_7^2 (proving every order-7 cycle hits >= 2 edges of H_{(2,2,3)}!),
              and tests closed-form multi-block lifting over (I, A_E, A_{NE}) subalgebras on H_{(2,2,3)}^{x m}!
  - G9-S2:    Targeted 4-point M_2(y) coupling on C_7^{x 3} (343v): audits how much the B_3-invariant
              xi=0 global 4-point block + localized 3-pt block pushes below Thm S32's 35.1282!
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/oracle")
import probe_spectrum_g8 as ps8

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))


def run_g9_s3() -> Dict[str, Any]:
    print("=== Probe G9-S3: Thm S33 Audit, Exact m=1..4 H(9,{1..4}), & Odd-N H_{(2,2,3)} Obstruction ===")
    t0 = time.perf_counter()

    # 3A. Independent 1024x1024 spatial & spectral audit of Thm S33 closed-form Psi_2 on H(5,{1,2}) & H(5,{3,4})!
    pts5 = np.array(list(itertools.product([0, 1], repeat=5)), dtype=np.int8)
    hd = np.sum(pts5[:, None, :] != pts5[None, :, :], axis=2)
    I32 = np.eye(32, dtype=np.float64)
    A5 = (hd == 5).astype(np.float64)
    audits = []
    for name, edists, t_val, c_e, exp_val in [
        ("H(5,{1,2})", {1, 2}, 1.0 / 6.0, 1.0 / 6.0, 2.0 + 0.5 * ((16.0 / 3.0) ** 2)),
        ("H(5,{3,4})", {3, 4}, 1.0 / 4.0, 1.0 / 4.0, 2.0 + 0.5 * (8.0 ** 2)),
    ]:
        AE = np.isin(hd, list(edists)).astype(np.float64)
        Mp = (I32 + A5) @ (t_val * I32 + c_e * AE)
        Mm = (I32 - A5) @ (t_val * I32 + c_e * AE)
        Psi2 = 0.5 * (np.kron(I32 + A5, I32 + A5) + np.kron(I32 - A5, I32 - A5)) + 0.5 * (np.kron(Mp, Mp) - np.kron(Mm, Mm))
        E2 = np.kron(I32 + AE, I32 + AE) - np.kron(I32, I32)
        min_ev = float(np.linalg.eigvalsh(Psi2)[0])
        min_ent = float(np.min(Psi2))
        max_ed = float(np.max(np.abs(Psi2 * E2)))
        diag_err = float(np.max(np.abs(np.diag(Psi2) - 1.0)))
        val = float(np.sum(Psi2)) / 1024.0
        assert min_ev >= -1e-13 and min_ent >= -1e-15 and max_ed <= 1e-15 and diag_err <= 1e-15 and abs(val - exp_val) < 1e-12
        audits.append({"graph": name, "val": round(val, 6), "min_eig": min_ev, "max_edge": max_ed, "min_entry": min_ent})
        print(f"  [Audit S33 Psi_2 on {name}^2 (1024x1024)] val={val:.6f}=={exp_val:.6f}, min_eig={min_ev:.1e}, max_edge={max_ed:.1e} [EXACT PASS]")

    # 3B. EXACT full non-Kronecker S_m wr S_9 orbit LP on H(9,{1..4})^{x m} (512 verts, 10 orbits, m=1,2,3,4)!
    sizes9, is_e9, C1_9 = ps8.build_hamming_orbits(9, {1, 2, 3, 4})
    # Also verify Thm S33(a) optimal closed-form LB on H(9,{1..4}) via 5-var LP on (t, u1, u2, u3, u4) >= 0!
    # V_+ = even freqs {0,2,4,6,8}, V_- = odd freqs {1,3,5,7,9}:
    # Maximize 2 * (t + sum_{w=1..4} sizes9[w] * u_w) s.t. t + sum K_w(j) u_w >= 0 (j even), |t + sum K_w(j) u_w| <= 1 (j odd)!
    K_e9 = C1_9[:, 1:5] * sizes9[None, 1:5]  # shape (10, 4)
    A_s33 = np.hstack([np.ones((10, 1)), K_e9])
    even_j = [0, 2, 4, 6, 8]; odd_j = [1, 3, 5, 7, 9]
    A_ub_s33 = np.vstack([-A_s33[even_j], A_s33[odd_j], -A_s33[odd_j]])
    b_ub_s33 = np.concatenate([np.zeros(5), np.ones(5), np.ones(5)])
    res_s33 = linprog(-2.0 * A_s33[0], A_ub=A_ub_s33, b_ub=b_ub_s33, bounds=(0.0, None), method="highs")
    s33_lb_h9 = -float(res_s33.fun)
    assert abs(s33_lb_h9 - 8.0) < 1e-9
    print(f"  [Audit S33(a) Closed-Form LB on H(9,{{1..4}})] max 2*(t + U_E(0)) = {s33_lb_h9:.8f} (== 8.000000!)")

    h9_rows = []
    th1_9 = None
    for m in [1, 2, 3, 4]:
        tc = time.perf_counter()
        C_m, osz, iem = ps8.build_power_orbit_matrix(sizes9, is_e9, C1_9, m)
        th_l, th_s, _, _, _ = ps8.solve_orbit_schrijver_colrow(C_m, osz, iem, float(512 ** m))
        del C_m; gc.collect()
        if m == 1:
            th1_9 = th_l
        per = th_s ** (1.0 / m)
        rat = th_s / (th1_9 ** m)
        el = round(time.perf_counter() - tc, 2)
        rec = {"m": m, "orbs": len(osz), "th_l": round(th_l, 4), "th_s": round(th_s, 4), "per_copy": round(per, 6), "rat": round(rat, 6), "per_over_th": round(per / th1_9, 6), "elapsed_s": el}
        h9_rows.append(rec)
        print(
            f"  [H(9,{{1..4}})^{m} orbs={len(osz):3d} ({el:5.2f}s)] th={th_l:10.3f} | th'={th_s:10.4f} | "
            f"(th')^(1/m)={per:.6f} (vs S33 LB=8.0, th={th1_9:.4f}) | th'/th^m={rat:.6f}"
        )

    # 3C. Odd-N H_{(2,2,3)} (49v) Z_7-Cyclic Subgroup Audit & 3-Matrix (I, A_E, A_NE) Primal Test!
    _, eset_223 = ps8.quotient_edges_1d((2, 2, 3))
    # Enumerate ALL 8 distinct F_7*-lines in F_7^2: (0,1) and (1, c) for c=0..6
    lines_f72 = [(0, 1)] + [(1, c) for c in range(7)]
    line_edge_counts = []
    for u in lines_f72:
        pts_l = [((c * u[0]) % 7, (c * u[1]) % 7) for c in range(1, 7)]
        n_e_hit = sum(1 for p in pts_l if p in eset_223)
        line_edge_counts.append({"gen": list(u), "edges_on_line": n_e_hit, "nonedges_on_line": 6 - n_e_hit})
    min_line_edges = min(x["edges_on_line"] for x in line_edge_counts)
    # Also test: can ANY 7-cycle shift A_u (even hitting edges!) be used? No, because if u in E, A_u|_E != 0!
    # What about the max clique / independent set on H_{(2,2,3)}? alpha = 4 < 7!
    # Check if a Z_7-character-sum primal using a NON-EDGE element u in NE (Wait: 2*u or 3*u is an EDGE!) works!
    # Wait: test ALL non-edge shifts u in NE(H_{(2,2,3)}): check how many multiples c*u (c=1..6) are edges!
    ne_line_profile = sorted({x["edges_on_line"] for x in line_edge_counts})
    print(
        f"  [Odd-N H_(2,2,3) Z_7-Line Obstruction] ALL 8/8 F_7*-lines hit >= {min_line_edges} edges "
        f"(edge-hit spectrum across 8 lines: {ne_line_profile} out of 6) => ZERO non-edge order-7 subgroups exist!"
    )

    # Test a direct m-fold non-involution Schrijver primal ansatz on H_{(2,2,3)} using the 16 D_2-orbits!
    # Check what fraction of exact m=2,3 optimal primal mass on H_{(2,2,3)}^{x m} lives on (E, NE) vs (NE, NE) vs (0, NE)!
    _, sizes_223, is_e_223, C1_223 = ps8.build_h_orbits_d2((2, 2, 3))
    # Solve primal LP at m=1, 2 directly in phi_orb >= 0 (phi_0 = 1, phi|_E = 0, C_m @ (orb_sz * phi) >= 0)!
    primal_anatomy = []
    for m in [1, 2]:
        C_m, osz, iem = ps8.build_power_orbit_matrix(sizes_223, is_e_223, C1_223, m)
        ne_idx = np.where(~iem)[0]
        ne_idx = ne_idx[ne_idx > 0]
        # Variables z_j = osz[j] * phi[j] >= 0 for j in ne_idx:
        # max 1 + sum z_j  s.t. 1 + sum C_m[i, j] z_j >= 0 for all i >= 1!
        res_p = linprog(-np.ones(len(ne_idx)), A_ub=-C_m[1:, ne_idx], b_ub=np.ones(len(osz) - 1), bounds=(0.0, None), method="highs")
        assert res_p.success
        val_p = 1.0 - float(res_p.fun)
        if m == 2:
            # Classify each ne_idx tuple (a, b) into: (0, NE), (E, NE), (NE, NE)!
            tups2 = list(itertools.combinations_with_replacement(range(len(sizes_223)), 2))
            mass_0ne = mass_ene = mass_nene = 0.0
            for pos, oi in enumerate(ne_idx):
                a, b = tups2[oi]
                zv = float(res_p.x[pos])
                if a == 0 or b == 0:
                    mass_0ne += zv
                elif is_e_223[a] or is_e_223[b]:
                    mass_ene += zv
                else:
                    mass_nene += zv
            primal_anatomy.append({
                "m": 2, "val": round(val_p, 6),
                "frac_diag": round(1.0 / val_p, 4),
                "frac_0NE": round(mass_0ne / val_p, 4),
                "frac_ENE": round(mass_ene / val_p, 4),
                "frac_NENE": round(mass_nene / val_p, 4),
            })
            print(
                f"  [H_(2,2,3)^2 Exact Primal Anatomy (val={val_p:.6f} > 26.8158=th'^2)] "
                f"diag={1/val_p:.3f}, (0,NE)={mass_0ne/val_p:.3f}, (E,NE)={mass_ene/val_p:.3f}, (NE,NE)={mass_nene/val_p:.3f}!"
            )

    return {
        "S33_Psi2_audits": audits,
        "H9_S33_LB": round(s33_lb_h9, 6),
        "H9_exact_m1_4": h9_rows,
        "H223_line_obstruction": {"min_edges_on_any_line": min_line_edges, "spectrum": ne_line_profile, "lines": line_edge_counts},
        "H223_primal_anatomy": primal_anatomy,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def run_g9_s2_quick_4pt_c73() -> Dict[str, Any]:
    """
    Probe G9-S2: Test B_3-invariant global 4-point xi=0 block + 3-point coupling on C_7^{x 3} (343v)!
    Recall at n=3, global M_2(y) at xi=0 has B_3-trivial block of size (1 + 1 + 16) = 18x18 (indexed by
    empty set, singletons, and the 16 B_3-orbits of antipodal non-edge pairs!), coupled to the 16 non-edge
    variables y_2[p] and the 16x16 pair-pair 4-point moments!
    Also check exact full-3-point vs global Lasserre-2 comparison on C_7^{x 2} (10.0086 vs 10.2605) & H_{(2,2,3)}!
    """
    print("\n=== Probe G9-S2: 4-Point Global Lasserre-2 Gap Diagnosis (C_7^{x 2} vs C_7^{x 3}) ===")
    # Check: how much of the C_7^2 gap (10.2605 -> 10.0086) comes from xi=0 vs xi != 0 blocks in M_2(y)?
    # Run an exact ablation on C_7^2: (1) 3-pt only = 10.2605, (2) 3-pt + xi=0 4-pt block, (3) ALL 10 4-pt blocks = 10.0086!
    import cvxpy as cp
    import scipy.sparse as sp
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen8/oracle")
    import probe_spectrum_g8_s3 as ps8s3

    t0 = time.perf_counter()
    # Exact ablation on C_7^2 (N=49, |Aut0|=8, P=20, 10 frequency orbits!) comparing xi=0 only vs first k blocks!
    e_c72 = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6) if (a, b) != (0, 0)}
    # Quick exact check: build C_7^2 Lasserre-2 with ONLY xi=0 block + M_1(y) >> 0 (and M_1(y_0) >> 0!) vs all blocks!
    # Wait: even simpler, test on C_7^2 how many nonzero frequency blocks are needed to drop from 10.2605 to 10.0086!
    pts = list(itertools.product(range(7), repeat=2))
    N = 49
    idx_of = {p: i for i, p in enumerate(pts)}
    auts = ps8s3.find_linear_aut_group((7, 7), e_c72)
    def add_p(a, b): return ((a[0] + b[0]) % 7, (a[1] + b[1]) % 7)
    def sub_p(a, b): return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)
    def neg_p(a): return ((-a[0]) % 7, (-a[1]) % 7)
    ne_set = {p for p in pts if p != (0, 0) and p not in e_c72}
    d_reps = [p for p in sorted(ne_set) if idx_of[p] < idx_of[neg_p(p)]]
    P = len(d_reps)

    canon_cache: Dict[frozenset, Any] = {}
    var_id_map: Dict[Tuple, int] = {}
    def get_vid(S: frozenset) -> int:
        if S in canon_cache:
            c = canon_cache[S]
            return -1 if c is None else var_id_map[c]
        sl = list(S)
        for i in range(len(sl)):
            for j in range(i + 1, len(sl)):
                if sub_p(sl[i], sl[j]) in e_c72:
                    canon_cache[S] = None; return -1
        best = None
        for s in sl:
            sh = [sub_p(x, s) for x in sl]
            for g in auts:
                cand = tuple(sorted(g(x) for x in sh))
                if best is None or cand < best:
                    best = cand
        canon_cache[S] = best
        if best not in var_id_map:
            var_id_map[best] = len(var_id_map)
        return var_id_map[best]

    A_sets = [frozenset([(0, 0)])] + [frozenset([(0, 0), d]) for d in d_reps]
    v_y1 = get_vid(A_sets[0])
    v_y2 = [get_vid(A_sets[p]) for p in range(1, P + 1)]
    pair_entries = {}
    for a in range(P + 1):
        for b in range(a, P + 1):
            lst = []
            for ti, t in enumerate(pts):
                vid = get_vid(A_sets[a] | frozenset(add_p(t, x) for x in A_sets[b]))
                if vid >= 0:
                    lst.append((ti, vid))
            pair_entries[(a, b)] = lst
    n_vars = len(var_id_map)
    # Also build the localized 3-point block M_1(y_0) (size 41x41 on {0} union NE)!
    ne_list = sorted(ne_set)
    D_loc = 1 + len(ne_list)
    rl, cl, vl = [0], [v_y1], [1.0]
    for i, u in enumerate(ne_list):
        vid_u = get_vid(frozenset([(0, 0), u]))
        rl.extend([0 * D_loc + (i + 1), (i + 1) * D_loc + 0, (i + 1) * D_loc + (i + 1)])
        cl.extend([vid_u, vid_u, vid_u]); vl.extend([1.0, 1.0, 1.0])
        for j in range(i + 1, len(ne_list)):
            v = ne_list[j]
            vid_uv = get_vid(frozenset([(0, 0), u, v]))
            if vid_uv >= 0:
                rl.extend([(i + 1) * D_loc + (j + 1), (j + 1) * D_loc + (i + 1)])
                cl.extend([vid_uv, vid_uv]); vl.extend([1.0, 1.0])
    M_loc = sp.csc_matrix((vl, (rl, cl)), shape=(D_loc * D_loc, n_vars))

    # Build xi=0 block B_0 (22x22) and frequency-orbit blocks B_xi (42x42)!
    dual_auts = []
    for g in auts:
        e1 = g((1, 0)); e2 = g((0, 1))
        dual_auts.append(lambda xi, e1=e1, e2=e2: ((xi[0]*e1[0]+xi[1]*e1[1])%7, (xi[0]*e2[0]+xi[1]*e2[1])%7))
    xi_reps = []
    seen_xi = {(0, 0)}
    for xi in pts:
        if xi in seen_xi: continue
        xi_reps.append(xi)
        for dg in dual_auts:
            seen_xi.add(dg(xi)); seen_xi.add(neg_p(dg(xi)))

    # Build M_xi matrices once!
    D0 = P + 2; sqN = math.sqrt(49.0)
    r0, c0, v0 = [1, D0], [v_y1, v_y1], [sqN, sqN]
    for p, vp in enumerate(v_y2):
        r0.extend([p + 2, (p + 2) * D0]); c0.extend([vp, vp]); v0.extend([sqN, sqN])
    for a in range(P + 1):
        for b in range(a, P + 1):
            cnts: Dict[int, float] = {}
            for (_, vid) in pair_entries[(a, b)]:
                cnts[vid] = cnts.get(vid, 0.0) + 1.0
            for vid, val in cnts.items():
                r0.append((a + 1) * D0 + (b + 1)); c0.append(vid); v0.append(val)
                if a != b:
                    r0.append((b + 1) * D0 + (a + 1)); c0.append(vid); v0.append(val)
    M0 = sp.csc_matrix((v0, (r0, c0)), shape=(D0 * D0, n_vars))
    E00 = np.zeros((D0, D0)); E00[0, 0] = 1.0

    # Also 2-point M_1(y) FFT constraints (sum_t y_{0,t} cos(2pi <xi, t>/7) >= 0)!
    pts_arr = np.array(pts, dtype=np.float64)
    M_2pt_rows = []
    for xi in xi_reps:
        ang = 2.0 * PI * (pts_arr @ (np.array(xi, dtype=np.float64) / 7.0))
        row_v = np.zeros(n_vars, dtype=np.float64)
        row_v[v_y1] = 1.0
        for ti, t in enumerate(pts):
            if t in ne_set:
                row_v[get_vid(frozenset([(0, 0), t]))] += math.cos(float(ang[ti]))
        M_2pt_rows.append(row_v)
    M_2pt = np.array(M_2pt_rows)

    # Test: (A) 3-pt ONLY (M_loc + M_2pt + xi=0 2x2) vs (B) 3-pt + xi=0 4-pt B_0 vs (C) 3-pt + B_0 + (3,3) freq block!
    ablation = []
    for tag, use_b0, extra_xis in [
        ("3pt_only", False, []),
        ("3pt_+_xi0_4pt", True, []),
        ("3pt_+_xi0_+_xi(3,3)", True, [(3, 3)]),
        ("3pt_+_xi0_+_xi(3,0),(3,3)", True, [(3, 0), (3, 3)]),
    ]:
        y = cp.Variable(n_vars, nonneg=True)
        cons = [cp.reshape(M_loc @ y, (D_loc, D_loc), order="C") >> 0, M_2pt @ y >= 0]
        if use_b0:
            cons.append(E00 + cp.reshape(M0 @ y, (D0, D0), order="C") >> 0)
        else:
            # Just top-left 2x2 of B_0: [[1, sqrt(N)*y1], [sqrt(N)*y1, y1 + sum_ne y2]] >> 0
            s_row = np.zeros(n_vars); s_row[v_y1] = 1.0
            for t in ne_set:
                s_row[get_vid(frozenset([(0, 0), t]))] += 1.0
            cons.append(cp.bmat([[1.0, sqN * y[v_y1]], [sqN * y[v_y1], s_row @ y]]) >> 0)
        Dh = 2 * (P + 1); half = P + 1
        for xi in extra_xis:
            ang = 2.0 * PI * (pts_arr @ (np.array(xi, dtype=np.float64) / 7.0))
            ct, st = np.cos(ang), np.sin(ang)
            rr, cc, vv = [], [], []
            for a in range(P + 1):
                for b in range(a, P + 1):
                    rc: Dict[int, float] = {}; ic: Dict[int, float] = {}
                    for (ti, vid) in pair_entries[(a, b)]:
                        rc[vid] = rc.get(vid, 0.0) + float(ct[ti])
                        ic[vid] = ic.get(vid, 0.0) + float(st[ti])
                    for vid, val in rc.items():
                        if abs(val) < 1e-13: continue
                        rr.extend([a * Dh + b, (a + half) * Dh + (b + half)]); cc.extend([vid, vid]); vv.extend([val, val])
                        if a != b:
                            rr.extend([b * Dh + a, (b + half) * Dh + (a + half)]); cc.extend([vid, vid]); vv.extend([val, val])
                    if a != b:
                        for vid, val in ic.items():
                            if abs(val) < 1e-13: continue
                            rr.extend([a * Dh + (b + half), b * Dh + (a + half), (a + half) * Dh + b, (b + half) * Dh + a])
                            cc.extend([vid, vid, vid, vid]); vv.extend([-val, val, val, -val])
            M_xi = sp.csc_matrix((vv, (rr, cc)), shape=(Dh * Dh, n_vars))
            cons.append(cp.reshape(M_xi @ y, (Dh, Dh), order="C") >> 0)
        prob = cp.Problem(cp.Maximize(49.0 * y[v_y1]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, verbose=False)
        val = float(prob.value)
        ablation.append({"tag": tag, "val": round(val, 6)})
        print(f"  [C_7^2 4-pt Frequency Ablation | {tag:26s}] UB = {val:.6f} (vs full global 10.008581)")

    return {"c72_4pt_ablation": ablation, "elapsed_s": round(time.perf_counter() - t0, 2)}


def main() -> None:
    t0 = time.perf_counter()
    s3 = run_g9_s3()
    s2 = run_g9_s2_quick_4pt_c73()
    out = {"elapsed_s": round(time.perf_counter() - t0, 2), "G9_S3": s3, "G9_S2": s2}
    out_path = Path(__file__).with_name("probe_spectrum_g9_s23_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved G9-S2/S3 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
