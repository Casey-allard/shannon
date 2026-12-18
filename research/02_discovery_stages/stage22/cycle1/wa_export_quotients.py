#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge A Graph Builder, Exact 4D Slice-Chain Probe & Fourier Character Exporter.
Exports compact binary/text graph bundles (adjacency + weights + exact B_5-invariant Delta_1/Delta_2
Fourier orbit characters) into research/02_discovery_stages/stage22/.tmp_work_wa/graphs/ for orbit_pt_lns_forge.cu.

Strict hygiene: zero /tmp writes, PYTHONDONTWRITEBYTECODE=1, read-only paths untouched.
"""
import itertools
import json
import math
import os
import struct
import sys
import time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage21/scripts")
from wb_c1_s2a_b5_subgroup_census import (
    B5_ELEMS, PERMS, MUL_TAB, INV_TAB, B5_IDX, gen_closure, build_orbit_graph,
    load_baseR5, enc5, dec5, b5_apply_pt,
)

TMP_DIR = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wa"
GRAPH_DIR = os.path.join(TMP_DIR, "graphs")
os.makedirs(GRAPH_DIR, exist_ok=True)

C7_COS = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
C7_SIN = np.sin(2.0 * np.pi * np.arange(7) / 7.0)
GAMMA1 = 2.0 * math.cos(math.pi / 7.0) - 1.0
GAMMA2 = 1.0 / (2.0 * math.cos(math.pi / 7.0) + 1.0)


def compute_d5_fourier_orbits_for_K(K_elems_ps, orbs):
    """
    Compute exact B_5-invariant Delta_1 + Delta_2 Fourier mode orbits under K <= B_5.
    Every mode k in Delta_1 u Delta_2 has weight w(k) = (2 / |S|) * prod gamma_{k_j}.
    We group conjugate-pair modes {k, -k} into K-orbits so there are <= 50 (usually <= 24)
    distinct mode orbits! Wait: each mode k in an orbit O_m has identical |F(k)|^2 for any
    K-invariant set S! Thus we only need ONE representative mode k_rep per K-orbit of modes,
    weighted by |O_m| * gamma_prod(k_rep)!
    Returns: (M_modes, mode_weights[M_modes], chi_re[n_orbs, M_modes], chi_im[n_orbs, M_modes])
    so that for any orbit subset S (total vertex size W_S = sum_{i in S} w_i):
      Delta_1(S) + Delta_2(S) = (1 / W_S) * sum_{m=0}^{M_modes-1} mode_weights[m] * |sum_{i in S} chi[i, m]|^2.
    """
    # Enumerate ALL nonzero modes k in Delta_1 u Delta_2 (as full modes, not just pairs, to avoid any factor-of-2 bug!)
    all_modes = []
    mode_g = {}
    # Delta_1: weight-1 modes (+-1, +-2)
    for i in range(5):
        for val, g in [(1, GAMMA1), (6, GAMMA1), (2, GAMMA2), (5, GAMMA2)]:
            k = [0] * 5
            k[i] = val
            kt = tuple(k)
            all_modes.append(kt)
            mode_g[kt] = g
    # Delta_2: weight-2 modes
    for i in range(5):
        for j in range(i + 1, 5):
            for vi, gi in [(1, GAMMA1), (6, GAMMA1), (2, GAMMA2), (5, GAMMA2)]:
                for vj, gj in [(1, GAMMA1), (6, GAMMA1), (2, GAMMA2), (5, GAMMA2)]:
                    k = [0] * 5
                    k[i] = vi
                    k[j] = vj
                    kt = tuple(k)
                    all_modes.append(kt)
                    mode_g[kt] = gi * gj

    # Group modes under K U {-K} (since |F(-k)|^2 == |F(k)|^2 for real indicator 1_S!)
    seen = set()
    rep_modes = []
    rep_weights = []
    for k in all_modes:
        if k in seen:
            continue
        orb_k = set()
        for perm, signs in K_elems_ps:
            # Dual action: <k, g(x)> = <g^{-1}(k), x>; since K is a group, orbits of dual = orbits of K
            # Using forward action on k gives same orbit partition of modes since |F(g(k))| = |F(k)|
            # Let's check exact adjoint: (g(x))_i = signs[i] * x_{perm[i]}
            # sum_i k_i * signs[i] * x_{perm[i]} = sum_j (sum_{i: perm[i]=j} k_i * signs[i]) x_j
            # So (g^*(k))_{perm[i]} = signs[i] * k_i !
            k_adj = [0] * 5
            for idx_i in range(5):
                k_adj[perm[idx_i]] = (signs[idx_i] * k[idx_i]) % 7
            kt1 = tuple(k_adj)
            kt2 = tuple((-x) % 7 for x in kt1)
            orb_k.add(kt1)
            orb_k.add(kt2)
        seen |= orb_k
        rep_modes.append(k)
        # Note: sum_{k in orb_k} mode_g[k] * |F(k)|^2 = (len(orb_k) * mode_g[k]) * |F(k_rep)|^2
        # Check all modes in orb_k have identical mode_g
        g0 = mode_g[k]
        for km in orb_k:
            assert abs(mode_g[km] - g0) < 1e-12
        rep_weights.append(len(orb_k) * g0)

    M_modes = len(rep_modes)
    n_orbs = len(orbs)
    chi_re = np.zeros((n_orbs, M_modes), dtype=np.float32)
    chi_im = np.zeros((n_orbs, M_modes), dtype=np.float32)
    for oi, orb in enumerate(orbs):
        pts = [dec5(v) for v in orb]
        for mi, k in enumerate(rep_modes):
            sr = 0.0
            si = 0.0
            for p in pts:
                dot = (p[0]*k[0] + p[1]*k[1] + p[2]*k[2] + p[3]*k[3] + p[4]*k[4]) % 7
                sr += C7_COS[dot]
                si += C7_SIN[dot]
            chi_re[oi, mi] = sr
            chi_im[oi, mi] = si
    return M_modes, np.array(rep_weights, dtype=np.float32), chi_re, chi_im


def compute_generic_fourier_pts(pts_list, d):
    """Compute Delta_1 + Delta_2 conjugate-pair Fourier table for an induced subgraph of C_7^d."""
    rep_modes = []
    rep_weights = []
    # Delta_1 conjugate pairs: {+1,-1} -> rep 1, {+2,-2} -> rep 2
    for i in range(d):
        for val, g in [(1, GAMMA1), (2, GAMMA2)]:
            k = [0] * d
            k[i] = val
            rep_modes.append(tuple(k))
            rep_weights.append(2.0 * g)
    # Delta_2 conjugate pairs: first nonzero in {1, 2}, second in {1, 2, 5, 6}
    for i in range(d):
        for j in range(i + 1, d):
            for vi, gi in [(1, GAMMA1), (2, GAMMA2)]:
                for vj, gj in [(1, GAMMA1), (6, GAMMA1), (2, GAMMA2), (5, GAMMA2)]:
                    k = [0] * d
                    k[i] = vi
                    k[j] = vj
                    rep_modes.append(tuple(k))
                    rep_weights.append(2.0 * gi * gj)
    M_modes = len(rep_modes)
    n = len(pts_list)
    chi_re = np.zeros((n, M_modes), dtype=np.float32)
    chi_im = np.zeros((n, M_modes), dtype=np.float32)
    pts_arr = np.array(pts_list, dtype=np.int32)
    modes_arr = np.array(rep_modes, dtype=np.int32)  # (M, d)
    dots = (pts_arr @ modes_arr.T) % 7
    chi_re = C7_COS[dots].astype(np.float32)
    chi_im = C7_SIN[dots].astype(np.float32)
    return M_modes, np.array(rep_weights, dtype=np.float32), chi_re, chi_im


def save_gpu_graph(path, name, weights, adj_list, M_modes, mode_weights, chi_re, chi_im):
    """
    Compact binary format for orbit_pt_lns_forge.cu:
      int32 n, int32 W_words, int32 M_modes
      int32 weights[n]
      uint64 adj_bits[n * W_words]
      float32 mode_weights[M_modes]
      float32 chi_re[n * M_modes]
      float32 chi_im[n * M_modes]
    """
    n = len(weights)
    W = (n + 63) // 64
    adj_bits = np.zeros((n, W), dtype=np.uint64)
    for u in range(n):
        for v in adj_list[u]:
            if u != v:
                adj_bits[u, v >> 6] |= (np.uint64(1) << np.uint64(v & 63))
    with open(path, "wb") as f:
        f.write(struct.pack("<iii", n, W, M_modes))
        np.array(weights, dtype=np.int32).tofile(f)
        adj_bits.tofile(f)
        if M_modes > 0:
            np.array(mode_weights, dtype=np.float32).tofile(f)
            np.ascontiguousarray(chi_re, dtype=np.float32).tofile(f)
            np.ascontiguousarray(chi_im, dtype=np.float32).tofile(f)
    m_edges = sum(len(a) for a in adj_list) // 2
    print(f"  [SAVED] {name}: n={n}, W={W}, edges={m_edges}, avg_deg={2*m_edges/max(1,n):.1f}, "
          f"M_modes={M_modes}, w_hist={dict(sorted((int(w), int(weights.count(w))) for w in set(weights)))}", flush=True)


def check_4d_slice_reduction():
    """
    EXACT 4D Slice-Chain Reduction check for Theorem B2-1M classes 147, 150, 151, 152!
    Builds Q_{147,4}^{(8)} (274v), Q_{151,4}^{(8)} (272v), and Q_{H,4}^{(4)} (~550v)
    and solves exact CP-SAT on C_7^4 with 2^4-box maximal clique cuts!
    """
    print("\n=== EXACT 4D SLICE-CHAIN REDUCTION CHECK (147, 151, 150/152) ===", flush=True)
    pts4 = list(itertools.product(range(7), repeat=4))
    idx4 = {p: i for i, p in enumerate(pts4)}
    N4 = 7**4
    deltas4 = [d for d in itertools.product((-1, 0, 1), repeat=4) if d != (0, 0, 0, 0)]
    box4_offs = list(itertools.product((0, 1), repeat=4))

    def apply4(perm, signs, p):
        return tuple((signs[i] * p[perm[i]]) % 7 for i in range(4))

    def closure4(gens):
        cur = {((0, 1, 2, 3), (1, 1, 1, 1))}
        q = list(cur)
        while q:
            p1, s1 = q.pop()
            for p2, s2 in gens:
                # compose g2 o g1
                p = tuple(p1[p2[i]] for i in range(4))
                s = tuple(s2[i] * s1[p2[i]] for i in range(4))
                el = (p, s)
                if el not in cur:
                    cur.add(el)
                    q.append(el)
        return sorted(cur)

    # Generators on coords 0..3 from wb_c2_b21_exact_audit.json:
    G_147 = closure4([((1, 0, 3, 2), (-1, 1, -1, 1)), ((2, 3, 0, 1), (1, -1, -1, 1))])
    G_151 = closure4([((2, 3, 1, 0), (1, 1, -1, 1))])
    G_H4 = closure4([((1, 0, 3, 2), (-1, 1, -1, 1))])
    assert len(G_147) == 8 and len(G_151) == 8 and len(G_H4) == 4
    # Verify H4 is index-2 subgroup of BOTH 150 (same 4D action as 147) and 152 (same 4D action as 151)
    assert set(G_H4).issubset(set(G_147)) and set(G_H4).issubset(set(G_151))

    results = {}
    for label, G, target_k in [("Q8_147_4D", G_147, 8), ("Z8_151_4D", G_151, 8), ("Z4_H150_152_4D", G_H4, 4)]:
        seen = set()
        orbs = []
        v_to_o = [-1] * N4
        for v in range(1, N4):  # exclude origin (0,0,0,0)
            if v in seen:
                continue
            p0 = pts4[v]
            orb = sorted({idx4[apply4(pe, sg, p0)] for pe, sg in G})
            seen.update(orb)
            # check internally independent
            ok = True
            for i in range(len(orb)):
                pi = pts4[orb[i]]
                for j in range(i + 1, len(orb)):
                    pj = pts4[orb[j]]
                    if all((pi[k] - pj[k]) % 7 in (0, 1, 6) for k in range(4)):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                assert len(orb) == target_k
                oid = len(orbs)
                orbs.append(orb)
                for u in orb:
                    v_to_o[u] = oid

        n_o = len(orbs)
        # Build maximal 2^4-box cliques + edges
        cliques_set = set()
        for p in pts4:
            cl = set()
            for off in box4_offs:
                q = tuple((p[k] + off[k]) % 7 for k in range(4))
                oid = v_to_o[idx4[q]]
                if oid >= 0:
                    cl.add(oid)
            if len(cl) >= 2:
                cliques_set.add(tuple(sorted(cl)))
        # Deduplicate maximal cliques (remove subsets)
        cliques = sorted(cliques_set, key=lambda c: -len(c))
        # Also verify every edge is covered by at least one 2^4 box clique!
        adj = [set() for _ in range(n_o)]
        for oi, orb in enumerate(orbs):
            for u in orb:
                pu = pts4[u]
                for dt in deltas4:
                    q = tuple((pu[k] + dt[k]) % 7 for k in range(4))
                    oj = v_to_o[idx4[q]]
                    if oj >= 0 and oj != oi:
                        adj[oi].add(oj)
        covered = set()
        for cl in cliques:
            for i in range(len(cl)):
                for j in range(i + 1, len(cl)):
                    covered.add((cl[i], cl[j]))
        missing_edges = []
        for u in range(n_o):
            for v in adj[u]:
                if u < v and (u, v) not in covered:
                    missing_edges.append((u, v))
        assert len(missing_edges) == 0, f"Uncovered edges: {len(missing_edges)}"

        # Solve exact CP-SAT!
        t0 = time.time()
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{i}") for i in range(n_o)]
        for cl in cliques:
            m.Add(sum(x[i] for i in cl) <= 1)
        m.Maximize(sum(x))
        s = cp_model.CpSolver()
        s.parameters.num_search_workers = 16
        s.parameters.max_time_in_seconds = 60.0
        st = s.Solve(m)
        dt = time.time() - t0
        val = int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
        ub = int(math.floor(s.BestObjectiveBound() + 1e-6))
        status_str = s.StatusName(st)
        print(f"  [{label}] n_orbs={n_o} (w={target_k}), cliques={len(cliques)}, status={status_str}, "
              f"alpha={val} (size={val*target_k}), ub={ub} (size={ub*target_k}) in {dt:.2f}s", flush=True)
        sol_orbs = [i for i in range(n_o) if s.Value(x[i]) == 1] if val >= 0 else []
        results[label] = {
            "n_orbs": n_o, "w": target_k, "status": status_str,
            "alpha_orbs": val, "alpha_verts": val * target_k,
            "ub_orbs": ub, "ub_verts": ub * target_k,
            "elapsed": round(dt, 3), "sol_orbs": sol_orbs,
        }
        # Verify solution independence in C_7^4!
        if sol_orbs:
            verts = [u for oi in sol_orbs for u in orbs[oi]]
            assert len(verts) == len(set(verts)) == val * target_k
            for i in range(len(verts)):
                pi = pts4[verts[i]]
                for j in range(i + 1, len(verts)):
                    pj = pts4[verts[j]]
                    assert not all((pi[k] - pj[k]) % 7 in (0, 1, 6) for k in range(4)), "4D CONFLICT!"
        # Also check with origin included (if alpha_verts == 104, +1 = 105; does not affect weight-8 m)
    return results


def build_waveguide_graph(d, a, R, name):
    """Build exact induced subgraph W_a(R) of C_7^d and export for GPU."""
    a = tuple(x % 7 for x in a)
    R_set = set(r % 7 for r in R)
    pts = [p for p in itertools.product(range(7), repeat=d) if sum(a[j] * p[j] for j in range(d)) % 7 in R_set]
    p_idx = {p: i for i, p in enumerate(pts)}
    n = len(pts)
    deltas = [dt for dt in itertools.product((-1, 0, 1), repeat=d) if dt != (0,) * d]
    adj = [[] for _ in range(n)]
    for i, p in enumerate(pts):
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(d))
            j = p_idx.get(q)
            if j is not None:
                adj[i].append(j)
    M_modes, mw, cre, cim = compute_generic_fourier_pts(pts, d)
    path = os.path.join(GRAPH_DIR, f"{name}.gbin")
    save_gpu_graph(path, name, [1] * n, adj, M_modes, mw, cre, cim)
    meta_path = os.path.join(GRAPH_DIR, f"{name}.meta.json")
    with open(meta_path, "w") as f:
        json.dump({"name": name, "d": d, "a": list(a), "R": sorted(R_set), "n": n, "pts": pts}, f)
    return path


def main():
    t0 = time.time()
    # 1. Exact 4D slice-chain reduction check FIRST!
    res_4d = check_4d_slice_reduction()
    with open(os.path.join(TMP_DIR, "4d_slice_reduction.json"), "w") as f:
        json.dump(res_4d, f, indent=2)

    # 2. Export Z_5 positive control (canonical cyclic shift (1,2,3,4,0), signs (+1)^5)
    print("\n=== EXPORTING Z_5 POSITIVE CONTROL & VERIFYING ref367 EMBEDDING ===", flush=True)
    z5_gen = B5_IDX[((1, 2, 3, 4, 0), 0)]
    K_z5 = gen_closure([z5_gen])
    assert len(K_z5) == 5
    orbs_z5, w_z5, adj_z5 = build_orbit_graph(K_z5)
    K_z5_ps = [(B5_ELEMS[gi][0], tuple(-1 if ((B5_ELEMS[gi][1] >> k) & 1) else 1 for k in range(5))) for gi in K_z5]
    M_z5, mw_z5, cre_z5, cim_z5 = compute_d5_fourier_orbits_for_K(K_z5_ps, orbs_z5)
    adj_z5_list = [sorted(s) for s in adj_z5]
    save_gpu_graph(os.path.join(GRAPH_DIR, "z5_ctrl.gbin"), "z5_ctrl", w_z5, adj_z5_list, M_z5, mw_z5, cre_z5, cim_z5)
    with open(os.path.join(GRAPH_DIR, "z5_ctrl.meta.json"), "w") as f:
        json.dump({"name": "z5_ctrl", "order": 5, "n_orbs": len(orbs_z5), "weights": w_z5, "orbs": orbs_z5}, f)

    # Verify ref367 (after sign flip (-1,1,-1,1,-1) and centroid shift) embeds with exact weight 367 & exact Delta_1+Delta_2!
    B5, PH5, PV5, X05, XH5, XV5 = load_baseR5()
    X = X05 + XH5 + XV5
    assert len(X) == 367
    inv367 = pow(367 % 7, -1, 7)
    cent = tuple((sum(p[k] for p in X) * inv367) % 7 for k in range(5))
    tau = (-1, 1, -1, 1, -1)
    Xc = sorted({enc5(tuple((tau[k] * (p[k] - cent[k])) % 7 for k in range(5))) for p in X})
    v_to_o = {}
    for oi, orb in enumerate(orbs_z5):
        for v in orb:
            v_to_o[v] = oi
    ref_orbs = sorted({v_to_o[v] for v in Xc})
    assert sum(w_z5[oi] for oi in ref_orbs) == 367, f"Expected 367, got {sum(w_z5[oi] for oi in ref_orbs)}"
    # Verify exact Delta_1 + Delta_2 via orbit characters matches Audit C2 (0.4537 + 1.3464 = 1.8001)!
    sr = cre_z5[ref_orbs].sum(axis=0)
    si = cim_z5[ref_orbs].sum(axis=0)
    d12 = float(np.sum(mw_z5 * (sr * sr + si * si))) / 367.0
    print(f"  [SANITY] ref367 embeds in z5_ctrl as {len(ref_orbs)} orbits (weight 367), exact Delta_1+Delta_2 = {d12:.6f} (expected ~1.8001)", flush=True)

    # 3. Export Theorem B2-1M classes 147, 150, 151, 152 (both full & unweighted w=8 subgraphs)
    print("\n=== EXPORTING THEOREM B2-1M CLASSES (147, 150, 151, 152) ===", flush=True)
    aud = json.load(open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wb_c2_b21_exact_audit.json"))
    for rec in aud["mod8_exact_audit"]:
        cid = rec["cls_id"]
        iso = rec["iso_type"]
        K_idx = []
        K_ps = []
        for el in rec["elements"]:
            p = tuple(el["perm"])
            s = tuple(el["signs"])
            fm = sum((1 << k) for k in range(5) if s[k] == -1)
            K_idx.append(B5_IDX[(p, fm)])
            K_ps.append((p, s))
        K_tuple = tuple(sorted(K_idx))
        orbs, w, adj = build_orbit_graph(K_tuple)
        # Export unweighted weight-8 subgraph Q_K^{(8)} (since alpha_K >= 364 <=> alpha(Q_K^{(8)}) >= 46!)
        w8_ids = [i for i, wi in enumerate(w) if wi == 8]
        old_to_new = {old: new for new, old in enumerate(w8_ids)}
        orbs8 = [orbs[i] for i in w8_ids]
        adj8 = [[old_to_new[v] for v in sorted(adj[old]) if v in old_to_new] for old in w8_ids]
        M8, mw8, cre8, cim8 = compute_d5_fourier_orbits_for_K(K_ps, orbs8)
        name = f"ord8_cls{cid}_{iso}_w8"
        save_gpu_graph(os.path.join(GRAPH_DIR, f"{name}.gbin"), name, [1] * len(orbs8), adj8, M8, mw8, cre8, cim8)
        with open(os.path.join(GRAPH_DIR, f"{name}.meta.json"), "w") as f:
            json.dump({"name": name, "cls_id": cid, "iso": iso, "order": 8, "n_orbs": len(orbs8), "orbs": orbs8}, f)

    # 4. Export A3 Exact-Theta Waveguide Twins (686v x 3, 2401v x 1)
    print("\n=== EXPORTING A3 EXACT-THETA WAVEGUIDE TWINS ===", flush=True)
    build_waveguide_graph(4, (1, 2, 3, -1), (0, 3), "wg_d4_123m1_03_686v")
    build_waveguide_graph(4, (1, 2, 3, -1), (0, 2), "wg_d4_123m1_02_686v")
    build_waveguide_graph(4, (1, 1, 2, 2), (0, 4), "wg_d4_1122_04_686v")
    build_waveguide_graph(5, (1, 1, 2, 2, 3), (0,), "wg_d5_H11223_2401v")

    print(f"\nDone in {time.time() - t0:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
