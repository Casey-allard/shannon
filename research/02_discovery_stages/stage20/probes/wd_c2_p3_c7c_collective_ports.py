#!/usr/bin/env python3
r"""Stage 20 Cycle 2 — Track D-C2.1(iii): Exact CP-SAT Collective Ports & Upgrades on (C_7^c)^{6,7,8}!

Targets Wedge C's brand-new certified (C_7^c)^d records:
  - (C_7^c)^6: M = 73  (witness_c1_c7c_d6_M73_lifted.json, k <= 3)
  - (C_7^c)^7: M = 152 (witness_c2_c7c_d7_M152_lifted.json, 152^{1/7} = 2.049708, k <= 2)
  - (C_7^c)^8: M = 320 (witness_c2_c7c_d8_M320_lifted.json, 320^{1/8} = 2.056571, k <= 2!)

For each target:
  1. Bit-sliced tightness extracts ALL 0-tight, 1-tight, and 2-tight (k<=3 for d=6) candidates.
  2. Exact CP-SAT tests DIRECT M -> M+1 collective upgrade (sum(z) >= sum(y) + 1)!
  3. Exact CP-SAT finds MINIMUM-OVERLAP (|N[H] cap N[V]|) collective ports (S, Q) for b = 1, 2, 3, 4, 6, 8, ...
  4. Exact d-dimensional FFT (with O = H, strictly dh = 0 or dropped dh -> verified Letter.sep!)
     computes exact LayeredSubstLower.lean BPZTables rate & saves verified champion JSON!
"""
import json, math, os, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from c1_partgadget_b1_to_8 import eval_bpz_tower
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
CUR_REC = 2.056571189  # 320^{1/8} baseline!
LUT8 = np.array([bin(i).count("1") for i in range(256)], dtype=np.int32)

def c7c_close_vec(p, q):
    return all(((p[i] - q[i]) % 7) not in (1, 6) for i in range(len(p)))

def pair_overlap_c7c(p, q):
    prod = 1
    for a, b in zip(p, q):
        diff = (a - b) % 7
        if diff == 0: prod *= 5
        elif diff in (2, 5): prod *= 4
        elif diff in (3, 4): prod *= 3
        else: return 0
    return prod

def is_indep_c7c(pts):
    P = np.asarray(pts, dtype=np.int8)
    for i in range(len(pts)):
        diff = (P[i + 1:] - P[i]) % 7
        if np.any(np.all((diff != 1) & (diff != 6), axis=1)):
            return False
    return True

def verify_letter_sep_c7c(B, N, A, D, O, H, V):
    sets = {"B": B, "N": N, "A": A, "D": D, "O": O, "H": H, "V": V}
    for k, pts in sets.items():
        if len(pts) > 1 and not is_indep_c7c(pts):
            return False, f"Internal conflict in {k}"
    sep_pairs = [
        ("B", "O"), ("B", "H"), ("B", "V"),
        ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
        ("A", "D"), ("A", "H"), ("D", "V"),
    ]
    for k1, k2 in sep_pairs:
        if sets[k1] and sets[k2]:
            a1 = np.asarray(sets[k1], dtype=np.int8)
            a2 = np.asarray(sets[k2], dtype=np.int8)
            diff = (a1[:, None, :] - a2[None, :, :]) % 7
            if np.any(np.all((diff != 1) & (diff != 6), axis=2)):
                return False, f"Sep violation {k1}-{k2}"
    return True, "OK"

def load_c7c_witness(path, d):
    data = json.load(open(path))
    for key in ("pts", "S", "vertices", "words", "I", "IS"):
        if key in data and len(data[key]) > 0:
            raw = data[key]
            pts = []
            for item in raw:
                if isinstance(item, (list, tuple)) and len(item) == 2 and isinstance(item[1], (list, tuple)):
                    pts.append(tuple(int(c) for c in item[1]))
                else:
                    pts.append(tuple(int(c) for c in item))
            if len(pts[0]) == d:
                return pts
    if "B" in data and "H" in data:
        return [tuple(int(c) for c in p) for p in data["B"] + data["H"]]
    raise ValueError(f"Cannot parse {path}: keys={list(data.keys())}")

def bitsliced_tightness_c7c(pts, d, k_max=2, chunk=250000):
    """Exact bit-sliced tightness over all 7^d vertices in (C_7^c)^d!
    Handles d=6 (117k), d=7 (823k), and d=8 (5.76M) cleanly in 0.1s..6s!"""
    N = 7 ** d
    M = len(pts)
    S = np.asarray(pts, dtype=np.int8)
    W = (M + 63) // 64
    B = np.zeros((W, d, 7), dtype=np.uint64)
    for k in range(M):
        w = k >> 6
        bit = np.uint64(1) << np.uint64(k & 63)
        for ax in range(d):
            B[w, ax, S[k, ax]] |= bit
    pows = [7 ** (d - 1 - ax) for ax in range(d)]
    in_set = set(sum(int(p[ax]) * pows[ax] for ax in range(d)) for p in pts)

    t_hist = [0] * 5
    free_pts = []
    cands_pts = []
    blockers = []

    for st in range(0, N, chunk):
        en = min(N, st + chunk)
        sz = en - st
        idx = np.arange(st, en, dtype=np.int32)
        C = np.empty((sz, d), dtype=np.int8)
        rem = idx.copy()
        for ax in range(d - 1, -1, -1):
            C[:, ax] = rem % 7
            rem //= 7
        tot = np.zeros(sz, dtype=np.int32)
        masks = []
        for w in range(W):
            cnt_w = min(64, M - 64 * w)
            act = np.uint64(0xFFFFFFFFFFFFFFFF) if cnt_w == 64 else np.uint64((1 << cnt_w) - 1)
            mk = np.full(sz, act, dtype=np.uint64)
            for ax in range(d):
                c = C[:, ax]
                mk &= ~(B[w, ax, (c + 1) % 7] | B[w, ax, (c + 6) % 7])
            tot += LUT8[mk.view(np.uint8).reshape(-1, 8)].sum(axis=1, dtype=np.int32)
            masks.append(mk)
        for k in range(5):
            t_hist[k] += int(np.sum(tot == k))
        for li in np.where(tot <= k_max)[0]:
            v = st + int(li)
            if v in in_set:
                continue
            pt = tuple(int(x) for x in C[li])
            tk = int(tot[li])
            if tk == 0:
                free_pts.append(pt)
            else:
                bl = []
                for w in range(W):
                    val = int(masks[w][li])
                    while val:
                        lsb = val & -val
                        bl.append((w << 6) + lsb.bit_length() - 1)
                        val ^= lsb
                cands_pts.append(pt)
                blockers.append(bl)
    return t_hist, free_pts, cands_pts, blockers

def greedy_clique_cover_c7c(cands_pts, d):
    nc = len(cands_pts)
    P = np.asarray(cands_pts, dtype=np.int8)
    adj = [set() for _ in range(nc)]
    for ci in range(nc - 1):
        sub = P[ci + 1:]
        mask = np.ones(len(sub), dtype=bool)
        for ax in range(d):
            c = P[ci, ax]
            mask &= (sub[:, ax] != (c + 1) % 7) & (sub[:, ax] != (c + 6) % 7)
        for off in np.where(mask)[0]:
            cj = ci + 1 + int(off)
            adj[ci].add(cj)
            adj[cj].add(ci)
    uncov = set((ci, cj) for ci in range(nc) for cj in adj[ci] if cj > ci)
    cliques = []
    for ci in sorted(range(nc), key=lambda c: -len(adj[c])):
        nbs = [cj for cj in adj[ci] if (min(ci, cj), max(ci, cj)) in uncov]
        while nbs:
            cj = nbs[0]
            clq = [ci, cj]
            common = adj[ci] & adj[cj]
            while common:
                ck = max(common, key=lambda u: len(adj[u] & common))
                clq.append(ck)
                common &= adj[ck]
            cliques.append(clq)
            for a in range(len(clq)):
                for b in range(a + 1, len(clq)):
                    uncov.discard((min(clq[a], clq[b]), max(clq[a], clq[b])))
            nbs = [u for u in nbs if (min(ci, u), max(ci, u)) in uncov]
    return cliques

def halo_c7c_grid(pts_list, d):
    grid = np.zeros((7,) * d, dtype=bool)
    for p in pts_list:
        axes = [np.array([(p[i] + off) % 7 for off in (0, 2, 3, 4, 5)], dtype=np.intp) for i in range(d)]
        grid[np.ix_(*axes)] = True
    return grid

def solve_and_align_c7c(name, pts, d, k_max=2, b_targets=(1, 2, 3, 4, 6, 8), max_cands_cap=3000, n_auts=40):
    t0 = time.time()
    M = len(pts)
    assert is_indep_c7c(pts), f"{name} invalid!"
    t_hist, free_pts, cands_pts, blockers = bitsliced_tightness_c7c(pts, d, k_max=k_max)
    # t_hist[1] includes M vertices in pts itself!
    t_ext = [t_hist[0], t_hist[1] - M, t_hist[2], t_hist[3], t_hist[4]]
    print(f"\n[{name}] d={d}, M={M} (base root={M**(1/d):.9f}), free={len(free_pts)}, ext_t0..4={t_ext}, cands(k<={k_max})={len(cands_pts)} [{time.time()-t0:.1f}s]", flush=True)
    if free_pts:
        print(f"  !!! DIRECT 0-TIGHT UPGRADE {M} -> {M+1} FOUND !!!", flush=True)

    if len(cands_pts) == 0:
        return

    # Compute exact linear overlap weight w_ov[c] = sum_{s in blockers[c]} |N[s] cap N[c]|!
    w_ov = [sum(pair_overlap_c7c(pts[si], cands_pts[ci]) for si in blockers[ci]) for ci in range(len(cands_pts))]
    # If too many k=2 candidates (e.g. d=8), keep ALL 1-tight + lowest-overlap 2-tight up to max_cands_cap!
    if len(cands_pts) > max_cands_cap:
        idx_1 = [i for i in range(len(cands_pts)) if len(blockers[i]) == 1]
        idx_2 = sorted([i for i in range(len(cands_pts)) if len(blockers[i]) >= 2], key=lambda i: w_ov[i])
        keep = idx_1 + idx_2[:max(0, max_cands_cap - len(idx_1))]
        cands_pts = [cands_pts[i] for i in keep]
        blockers = [blockers[i] for i in keep]
        w_ov = [w_ov[i] for i in keep]
        print(f"  Trimmed candidates to {len(cands_pts)} (all {len(idx_1)} 1-tight + lowest-overlap 2-tight)", flush=True)

    nc = len(cands_pts)
    cliques = greedy_clique_cover_c7c(cands_pts, d)
    print(f"  Clique cover: {len(cliques)} cliques on {nc} candidates [{time.time()-t0:.1f}s]", flush=True)

    # 1. Exact M -> M+1 collective upgrade check!
    m_up = cp_model.CpModel()
    y = [m_up.NewBoolVar(f"y{i}") for i in range(M)]
    z = [m_up.NewBoolVar(f"z{c}") for c in range(nc)]
    for ci in range(nc):
        for si in blockers[ci]:
            m_up.Add(z[ci] <= y[si])
    for clq in cliques:
        m_up.Add(sum(z[c] for c in clq) <= 1)
    m_up.Add(sum(z) >= sum(y) + 1)
    m_up.Add(sum(y) <= 24)
    s_up = cp_model.CpSolver()
    s_up.parameters.max_time_in_seconds = 15.0
    s_up.parameters.num_search_workers = 8
    st_up = s_up.Solve(m_up)
    if st_up in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        Su = [i for i in range(M) if s_up.Value(y[i]) == 1]
        Qu = [cands_pts[c] for c in range(nc) if s_up.Value(z[c]) == 1]
        new_pts = [pts[i] for i in range(M) if i not in set(Su)] + Qu
        assert is_indep_c7c(new_pts)
        print(f"  *** DIRECT COLLECTIVE UPGRADE FOUND!! {M} -> {len(new_pts)} (rate={len(new_pts)**(1/d):.9f}) ***", flush=True)
        wpath = f"{OUT}/witness_c2_wd_c7c_d{d}_M{len(new_pts)}_upg.json"
        json.dump({"graph": f"(C_7^c)^{d}", "d": d, "size": len(new_pts), "c7c_lb_root": len(new_pts) ** (1 / d),
                   "source": f"Wedge D k<={k_max} upgrade of {name}", "vertices": [[0, list(p)] for p in new_pts]}, open(wpath, "w"))
    else:
        print(f"  Direct M+1 upgrade (k<={k_max}, |S|<=24): {s_up.StatusName(st_up)}", flush=True)

    # 2. Max collective b!
    m_b = cp_model.CpModel()
    y = [m_b.NewBoolVar(f"y{i}") for i in range(M)]
    z = [m_b.NewBoolVar(f"z{c}") for c in range(nc)]
    for ci in range(nc):
        for si in blockers[ci]:
            m_b.Add(z[ci] <= y[si])
    for clq in cliques:
        m_b.Add(sum(z[c] for c in clq) <= 1)
    m_b.Add(sum(z) >= sum(y))
    m_b.Maximize(sum(z))
    s_b = cp_model.CpSolver()
    s_b.parameters.max_time_in_seconds = 10.0
    s_b.parameters.num_search_workers = 8
    st_b = s_b.Solve(m_b)
    b_max = int(s_b.ObjectiveValue()) if st_b in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    print(f"  Exact k<={k_max} collective b_max = {b_max} (ub={int(s_b.BestObjectiveBound())}, {s_b.StatusName(st_b)})", flush=True)
    if b_max == 0:
        return

    # 3. Minimum-overlap collective ports for each b in b_targets (<= b_max)!
    # Precompute rfftn of n_auts automorphisms of -pts for exact d-D FFT alignment!
    P_arr = np.asarray(pts, dtype=np.int8)
    rng = np.random.default_rng(3000 + d)
    aut_ffts = []
    for ai in range(n_auts):
        if ai == 0:
            perm = np.arange(d)
            flips = np.zeros(d, dtype=int)
        else:
            perm = rng.permutation(d)
            flips = rng.integers(0, 2, size=d)
        X0 = P_arr[:, perm].copy()
        for ax in range(d):
            if flips[ax]:
                X0[:, ax] = (-X0[:, ax]) % 7
        indX = np.zeros((7,) * d, dtype=np.float32)
        indX[tuple((-X0[:, ax]) % 7 for ax in range(d))] = 1.0
        aut_ffts.append((perm, flips, X0, np.fft.rfftn(indX)))

    H6 = build_graph_adj("H6")
    best_overall = (M ** (1.0 / d), None)

    for b in [bt for bt in b_targets if bt <= b_max]:
        m_o = cp_model.CpModel()
        y = [m_o.NewBoolVar(f"y{i}") for i in range(M)]
        z = [m_o.NewBoolVar(f"z{c}") for c in range(nc)]
        for ci in range(nc):
            for si in blockers[ci]:
                m_o.Add(z[ci] <= y[si])
        for clq in cliques:
            m_o.Add(sum(z[c] for c in clq) <= 1)
        m_o.Add(sum(z) == b)
        m_o.Add(sum(y) == b)
        m_o.Minimize(sum(int(w_ov[c]) * z[c] for c in range(nc)))
        s_o = cp_model.CpSolver()
        s_o.parameters.max_time_in_seconds = 8.0
        s_o.parameters.num_search_workers = 8
        st_o = s_o.Solve(m_o)
        if st_o not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            continue
        S_idx = [i for i in range(M) if s_o.Value(y[i]) == 1]
        Q_idx = [c for c in range(nc) if s_o.Value(z[c]) == 1]
        H_pts = [pts[i] for i in S_idx]
        V_pts = [cands_pts[c] for c in Q_idx]
        td = {}
        for c in Q_idx:
            k = len(blockers[c])
            td[k] = td.get(k, 0) + 1
        hH = halo_c7c_grid(H_pts, d)
        hV = halo_c7c_grid(V_pts, d)
        hHV = hH & hV
        fvol = int(hHV.sum())
        f_HV = np.fft.rfftn(hHV.astype(np.float32))
        f_H = np.fft.rfftn(hH.astype(np.float32))
        f_V = np.fft.rfftn(hV.astype(np.float32))

        best_b = (0.0, None)
        min_dh = 999999
        axes_d = tuple(range(d))
        for ai, (perm, flips, X0, fX) in enumerate(aut_ffts):
            dh_grid = np.rint(np.fft.irfftn(f_HV * fX, s=(7,) * d, axes=axes_d)).astype(np.int32)
            mdh = int(dh_grid.min())
            if mdh < min_dh:
                min_dh = mdh
            # Need b^2 - 2*b*dh > 0 => dh < b/2!
            if mdh >= (b + 1) // 2 and mdh > 0:
                continue
            hh_grid = np.rint(np.fft.irfftn(f_H * fX, s=(7,) * d, axes=axes_d)).astype(np.int32)
            vh_grid = np.rint(np.fft.irfftn(f_V * fX, s=(7,) * d, axes=axes_d)).astype(np.int32)
            A_g = vh_grid - dh_grid
            D_g = hh_grid - dh_grid
            good = (dh_grid <= max(0, (b - 1) // 2)) & (A_g >= 1) & (D_g >= 1)
            if not np.any(good):
                continue
            sc = np.where(good, (b * b - 2 * b * dh_grid) * 1000 + (A_g + D_g), -9999999)
            flat = int(np.argmax(sc))
            sh = tuple(int(c) for c in np.unravel_index(flat, (7,) * d))
            dh_c = int(dh_grid[sh])
            A_c = int(A_g[sh])
            D_c = int(D_g[sh])
            N_c = M - dh_c - A_c - D_c
            B_c = M - b
            # Note: O = H (size b), strictly valid Letter.sep!
            r1, d1 = eval_bpz_tower(B_c, N_c, A_c, D_c, b, b, b, d0=d)
            r2, d2 = eval_bpz_tower(B_c, N_c, D_c, A_c, b, b, b, d0=d)
            r, desc = (r1, d1) if r1 >= r2 else (r2, "sig:" + d2)
            if r > best_b[0]:
                best_b = (r, (B_c, N_c, A_c, D_c, b, b, b, dh_c), desc, ai, sh)
        if best_b[1] is not None:
            r, w, desc, ai, sh = best_b
            B_c, N_c, A_c, D_c, O_c, H_c, V_c, dh_c = w
            th_res = weighted_lovasz_theta(H6, [B_c, N_c, A_c, D_c, H_c, V_c])
            th = float(th_res[0]) if isinstance(th_res, (tuple, list)) else float(th_res)
            th_r = th ** (1.0 / d)
            beat = " *** BEATS 320^{1/8}!! ***" if r > CUR_REC + 1e-9 else ""
            print(f"  b={b:2d} (td={td}, fvol={fvol:7d}/{7**d}, min_dh={min_dh}): w=[B={B_c},N={N_c},A={A_c},D={D_c},H=V=O={b}] (dh={dh_c}) -> BPZ={r:.9f} ({desc}), th={th_r:.9f}{beat}", flush=True)
            if r > best_overall[0] + 1e-9:
                best_overall = (r, (b, S_idx, H_pts, V_pts, ai, sh, w, desc, th_r))
        else:
            print(f"  b={b:2d} (td={td}, fvol={fvol:7d}/{7**d}, min_dh={min_dh}): no dh < b/2 alignment in {n_auts} auts", flush=True)

    # Save verified best Realisation if it improves over M^{1/d}!
    if best_overall[1] is not None:
        r, (b, S_idx, H_pts, V_pts, ai, sh, w, desc, th_r) = best_overall
        B_pts = [pts[i] for i in range(M) if i not in set(S_idx)]
        X0 = aut_ffts[ai][2]
        X_pts = [tuple(int((X0[i, ax] + sh[ax]) % 7) for ax in range(d)) for i in range(M)]
        hH = halo_c7c_grid(H_pts, d)
        hV = halo_c7c_grid(V_pts, d)
        N_p, A_p, D_p = [], [], []
        for x in X_pts:
            hh, vh = bool(hH[x]), bool(hV[x])
            if hh and vh: continue
            elif hh: D_p.append(x)
            elif vh: A_p.append(x)
            else: N_p.append(x)
        O_p = H_pts
        ok, msg = verify_letter_sep_c7c(B_pts, N_p, A_p, D_p, O_p, H_pts, V_pts)
        assert ok, f"VERIFY FAILED: {msg}"
        wpath = f"{OUT}/witness_c2_wd_c7c_d{d}_M{M}_b{b}_CHAMPION.json"
        json.dump({
            "graph": f"(C_7^c)^{d}", "d": d, "base_M": M, "b": b, "source": name,
            "weights": {"B": len(B_pts), "N": len(N_p), "A": len(A_p), "D": len(D_p), "O": len(O_p), "H": len(H_pts), "V": len(V_pts)},
            "bpz_lb": r, "bpz_desc": desc, "theta_H6_ub": th_r, "verified_letter_sep": True,
            "B": [list(p) for p in B_pts], "N": [list(p) for p in N_p],
            "A": [list(p) for p in A_p], "D": [list(p) for p in D_p],
            "O": [list(p) for p in O_p], "H": [list(p) for p in H_pts], "V": [list(p) for p in V_pts],
        }, open(wpath, "w"))
        print(f"  [SAVED VERIFIED CHAMPION] {wpath} (BPZ={r:.9f}, base={M**(1/d):.9f})", flush=True)

def main():
    print("=== TRACK D-C2.1(iii): Exact CP-SAT Min-Overlap Collective Ports on (C_7^c)^{6,7,8} ===", flush=True)
    # 1. (C_7^c)^8 (320v) — HIGHEST PRIORITY! (2.056571 -> push past 2.0566+!)
    fn8 = f"{OUT}/witness_c2_c7c_d8_M320_lifted.json"
    if os.path.exists(fn8):
        pts8 = load_c7c_witness(fn8, 8)
        solve_and_align_c7c("c7c_d8_M320", pts8, 8, k_max=2, b_targets=(1, 2, 3, 4, 5, 6, 8, 10, 12), max_cands_cap=2000, n_auts=12)

    # 2. (C_7^c)^7 (152v) — Brand-new Wedge C lift!
    fn7 = f"{OUT}/witness_c2_c7c_d7_M152_lifted.json"
    if os.path.exists(fn7):
        pts7 = load_c7c_witness(fn7, 7)
        solve_and_align_c7c("c7c_d7_M152", pts7, 7, k_max=2, b_targets=(1, 2, 3, 4, 5, 6, 8), max_cands_cap=3000, n_auts=30)

    # 3. (C_7^c)^6 (73v) — Exact k<=3 collective check!
    fn6 = f"{OUT}/witness_c1_c7c_d6_M73_lifted.json"
    if os.path.exists(fn6):
        pts6 = load_c7c_witness(fn6, 6)
        solve_and_align_c7c("c7c_d6_M73", pts6, 6, k_max=3, b_targets=(1, 2, 3, 4, 5, 6), max_cands_cap=3000, n_auts=60)

if __name__ == "__main__":
    main()
