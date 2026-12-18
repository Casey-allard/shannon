#!/usr/bin/env python3
"""
Stage 23 Cycle 2 — Wedge B (Wave 1B: Exact C_7^7 / Z_7 Audit + Coherent (1,3,6)-Aligned 5^7 & 6^7 Circulant Feeds!):
Directly exploits Cycle 1's Coherent (1,3,6) Fourier Alignment Law (where circ(1,3,6,6,0,0,0) surged +846 -> 3,320!):
  1. Full-torus C_7^7 / Z_7 (117,649 total orbits, NO -I, NO D_7 reversal!) and C_7^7 / (Z_7 x Z_2) exact
     independent-orbit count, weight histogram, survival ratio, and exact embedding check of Cycle 1's 3,320 crystal!
  2. Exhaustive screen of coherent (1,3,6)-aligned invertible Z_7-circulants (sum a_i != 0 mod 7 over F_7):
     - Weight-3: ALL placements of {1,3,6} on 7 positions (including contiguous (1,3,6,0,0,0,0))
     - Weight-4: ALL (1,3,6,a) contiguous & 1/2/3-gap placements (a in {1..6}, sum != 0 mod 7)
     - Weight-5: ALL contiguous (1,3,6,a,b,0,0) with a,b in {1,2,3,5,6} (sum != 0 mod 7)
     Evaluates exact 5^7 & 6^7 avg_deg AND exact Z_7xZ_2 2^7-box LP on the top sparse coherent candidates!
  3. Exports Wave 1B d = 7 feeds directly to research/02_discovery_stages/stage23/cycle2/feeds/ for @wave27-gpu-forge:
     - W_{6^7}(1,3,6,6,0,0,0) / (Z_7 x Z_2) (.qgraph + .meta.json, ~19.5k orbs, K_6={1..6})
     - W_{6^7}(1,3,6,6,0,0,0) / Z_7         (.meta.json compact orbit list + exact shifted 3,320 seed IDs!, ~39.5k orbs)
     - Pure weight-3 W_{5^7}(1,3,6,0,0,0,0) / (Z_7 x Z_2) & / Z_7 (.qgraph + .meta.json)
     - Pure weight-3 W_{6^7}(1,3,6,0,0,0,0) / (Z_7 x Z_2) (.qgraph) & / Z_7 (.meta.json)
     - Top NEW coherent weight-4/5 (1,3,6,...) 5^7 champion (LP > 3,965, box_deg <= 190) in Z7Z2 & Z7 (.qgraph)!
"""
import json
import os
import time
from collections import Counter
from itertools import combinations, permutations, product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


F5 = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
F6 = np.array([6, 5, 5, 5, 5, 5, 5], dtype=np.int64)
DELTAS7 = np.array([dt for dt in product((-1, 0, 1), repeat=7) if any(dt)], dtype=np.int64)
IDX_CIRC7 = np.array([[(j - i) % 7 for j in range(7)] for i in range(7)], dtype=np.int64)
BOX7 = np.array(list(product((0, 1), repeat=7)), dtype=np.int32)
P7_7 = np.array([7 ** (6 - k) for k in range(7)], dtype=np.int32)

K5 = np.array([0, 1, 2, 5, 6], dtype=np.int64)
V2K5 = np.full(7, -1, dtype=np.int32)
for _i, _v in enumerate(K5): V2K5[_v] = _i
NEG_K5 = np.array([V2K5[(-v) % 7] for v in K5], dtype=np.int32)
P5_7 = np.array([5 ** (6 - k) for k in range(7)], dtype=np.int32)

K6 = np.array([1, 2, 3, 4, 5, 6], dtype=np.int64)  # -K6 == K6 (100% Z_2-invariant!)
V2K6 = np.full(7, -1, dtype=np.int32)
for _i, _v in enumerate(K6): V2K6[_v] = _i
NEG_K6 = np.array([V2K6[(-v) % 7] for v in K6], dtype=np.int32)
P6_7 = np.array([6 ** (6 - k) for k in range(7)], dtype=np.int32)


def invert_mod7(A):
    d = A.shape[0]
    aug = np.hstack([A.copy().astype(np.int64) % 7, np.eye(d, dtype=np.int64)]) % 7
    for c in range(d):
        piv = next(r for r in range(c, d) if aug[r, c] != 0)
        aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), -1, 7)
        aug[c] = (aug[c] * inv) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    return aug[:, d:] % 7


def audit_full_c7_7_quotients(all7):
    print("=== 1. EXACT FULL-TORUS C_7^7 / Z_7 AND C_7^7 / (Z_7 x Z_2) ORBIT AUDIT ===", flush=True)
    t0 = time.time()
    res = {}
    for mode in ("Z7", "Z7Z2"):
        min_c = all7 @ P7_7
        for s in range(7):
            sh = np.roll(all7, -s, axis=1)
            min_c = np.minimum(min_c, sh @ P7_7)
            if mode == "Z7Z2":
                min_c = np.minimum(min_c, ((-sh) % 7) @ P7_7)
        ureps, inv_o, osz = np.unique(min_c, return_inverse=True, return_counts=True)
        rep_pts = all7[ureps]
        indep = np.ones(len(ureps), dtype=np.bool_)
        for s in range(7):
            for sgn in ((1,) if mode == "Z7" else (1, -1)):
                if s == 0 and sgn == 1: continue
                img = np.roll(rep_pts, -s, axis=1)
                if sgn == -1: img = (-img) % 7
                linf = np.minimum((img - rep_pts) % 7, (rep_pts - img) % 7).max(axis=1)
                indep &= (linf != 1)
        valid = np.nonzero(indep)[0]
        w_v = osz[valid]
        wh = {int(k): int(v) for k, v in sorted(Counter(w_v.tolist()).items())}
        tot_v_kept = int(w_v.sum())
        pct_orbs = 100.0 * len(valid) / len(ureps)
        pct_verts = 100.0 * tot_v_kept / 823543.0
        print(f"  Full C_7^7 / {mode:4s}: tot_orbs={len(ureps):7,}, indep_orbs={len(valid):7,} ({pct_orbs:.2f}%), verts_kept={tot_v_kept:7,}/823,543 ({pct_verts:.2f}%), w_hist={wh}", flush=True)
        res[mode] = {
            "n_tot_orbs": int(len(ureps)), "n_indep_orbs": int(len(valid)),
            "pct_orbs_kept": round(pct_orbs, 3), "verts_kept": tot_v_kept,
            "pct_verts_kept": round(pct_verts, 3), "w_hist": wh,
        }
        if mode == "Z7":
            # Verify Cycle 1's 3,320 witness inside C_7^7 / Z_7!
            w_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/witness_wa_s23_w4_d7_W57_1366000_full78125v.txt"
            with open(w_path) as f:
                pts3320 = np.array([list(map(int, l.split())) for l in f if l.strip()], dtype=np.int32)
            assert len(pts3320) == 3320
            oids_3320 = np.unique(inv_o[pts3320 @ P7_7])
            assert np.all(indep[oids_3320]), "3320 hit dependent C_7^7/Z_7 orbit!"
            assert int(osz[oids_3320].sum()) == 3320, f"3320 weight mismatch {osz[oids_3320].sum()}!"
            res["Z7"]["seed_3320_orbs"] = int(len(oids_3320))
            res["Z7"]["seed_3320_w_hist"] = {int(k): int(v) for k, v in sorted(Counter(osz[oids_3320].tolist()).items())}
            print(f"    Verified Cycle 1's 3,320 witness in C_7^7/Z_7: {len(oids_3320)} independent orbits, w_hist={res['Z7']['seed_3320_w_hist']}", flush=True)
    print(f"  Full-torus audit done in {time.time()-t0:.2f}s", flush=True)
    return res


def export_circ7_box(row, width, sym_mode, lp_ub, feed_dir, tag, write_qgraph=True, seed_pts_x=None):
    """Build & export W_{width^7}(row, K_width) / sym_mode (width in {5, 6}, sym_mode in {'Z7', 'Z7Z2'})."""
    t0 = time.time()
    A = np.array([[row[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=np.int64)
    Ainv = invert_mod7(A)
    K = K5 if width == 5 else K6
    V2K = V2K5 if width == 5 else V2K6
    NEG_K = NEG_K5 if width == 5 else NEG_K6
    PW = P5_7 if width == 5 else P6_7
    Y_all = np.array(list(product(range(width), repeat=7)), dtype=np.int32)
    n_box = len(Y_all)

    imgs = []
    for s in range(7):
        sh = np.roll(Y_all, -s, axis=1)
        imgs.append(sh @ PW)
        if sym_mode == "Z7Z2":
            imgs.append(NEG_K[sh] @ PW)
    g_mat = np.stack(imgs, axis=1)
    ureps, inv_o, osz = np.unique(g_mat.min(axis=1), return_inverse=True, return_counts=True)
    n_tot = len(ureps)

    Adt = (DELTAS7 @ A.T) % 7
    Adt_codes = set((Adt @ P7_7).tolist())
    rep_y_vals = K[Y_all[ureps]]

    indep = np.ones(n_tot, dtype=np.bool_)
    for gi in range(g_mat.shape[1]):
        img_ids = g_mat[ureps, gi]
        idxs = np.nonzero((img_ids != ureps) & indep)[0]
        if len(idxs) == 0: continue
        dy = (K[Y_all[img_ids[idxs]]] - rep_y_vals[idxs]) % 7
        for loc_i, c in enumerate((dy @ P7_7).tolist()):
            if c in Adt_codes: indep[idxs[loc_i]] = False
    valid_oids = np.nonzero(indep)[0]
    q_n = len(valid_oids)
    q_w = osz[valid_oids].astype(np.int32)
    oid_to_q = np.full(n_tot, -1, dtype=np.int32)
    oid_to_q[valid_oids] = np.arange(q_n, dtype=np.int32)
    v_to_q = oid_to_q[inv_o]
    rep_y = rep_y_vals[valid_oids]
    rep_x = (rep_y @ Ainv.T) % 7
    wh = {int(k): int(v) for k, v in sorted(Counter(q_w.tolist()).items())}
    order_g = int(max(q_w))

    # Optional seed embedding (for width=6 K_6={1..6}, shift x -> x + c*(1,...,1) so y -> y + 4 mod 7 maps K_5 -> {2..6} subset K_6!)
    seed_ids = None
    seed_w = 0
    if seed_pts_x is not None:
        P_s = np.array(seed_pts_x, dtype=np.int64)
        if width == 6:
            s_row = int(sum(row)) % 7
            c_shift = (4 * pow(s_row, -1, 7)) % 7
            P_s = (P_s + c_shift) % 7
        Ys = (P_s @ A.T) % 7
        ks = V2K[Ys]
        assert np.all(ks >= 0), f"{tag}: seed outside K_{width}^7!"
        qids = v_to_q[ks @ PW]
        if np.all(qids >= 0):
            uniq_q = np.unique(qids)
            if int(q_w[uniq_q].sum()) == len(P_s):
                seed_ids = uniq_q.tolist()
                seed_w = int(q_w[uniq_q].sum())

    ne = 0
    avg_d = 0.0
    if write_qgraph:
        adj = [set() for _ in range(q_n)]
        # Vectorized chunked neighbor lookup
        for s in range(0, q_n, 64):
            e = min(s + 64, q_n)
            Z = (rep_y[s:e, None, :] + Adt[None, :, :]) % 7
            Zk = V2K[Z]
            ok = np.all(Zk >= 0, axis=2)
            for bi in range(e - s):
                qi = s + bi
                sub = Zk[bi, ok[bi]]
                if len(sub) == 0: continue
                qjs = v_to_q[sub @ PW]
                for qj in qjs[qjs >= 0].tolist():
                    if qj != qi: adj[qi].add(qj); adj[qj].add(qi)
        # Verify seed conflict-free if embedded!
        if seed_ids is not None:
            sset = set(seed_ids)
            for qi in seed_ids:
                assert not (adj[qi] & sset), f"{tag}: seed conflict at {qi}!"
        ne = sum(len(a) for a in adj) // 2
        avg_d = 2.0 * ne / q_n
        qp = os.path.join(feed_dir, f"{tag}.qgraph")
        with open(qp, "w", buffering=1 << 20) as f:
            f.write(f"{q_n} {ne} 0 {order_g}\n")
            f.write(" ".join(map(str, q_w.tolist())) + "\n")
            for u in range(q_n):
                lines = [f"{u} {v}\n" for v in sorted(adj[u]) if v > u]
                if lines: f.writelines(lines)

    mp = os.path.join(feed_dir, f"{tag}.meta.json")
    with open(mp, "w") as f:
        json.dump({
            "name": tag, "d": 7, "width": width, "circ_row": list(row), "sym_mode": sym_mode,
            "order": order_g, "keep_K": K.tolist(), "A": A.tolist(), "Ainv": Ainv.tolist(),
            "full_box_lp_ub": round(lp_ub, 4) if lp_ub is not None else None,
            "n_tot_orbs": n_tot, "n_orbs": q_n, "n_edges": ne if write_qgraph else None,
            "avg_deg": round(avg_d, 3) if write_qgraph else None,
            "w_hist": wh, "weights": q_w.tolist(), "rep_x": rep_x.tolist(),
            "seed_ids": seed_ids, "seed_weight": seed_w,
        }, f)
    print(f"  EXPORTED {tag}: w={width}, q_n={q_n:,}/{n_tot:,}, |E|={ne:,} (qgraph={write_qgraph}), avg_deg={avg_d:.2f}, LP={lp_ub}, seed_w={seed_w} ({time.time()-t0:.1f}s)", flush=True)
    return {"tag": tag, "width": width, "row": list(row), "sym_mode": sym_mode, "q_n": q_n, "n_tot_orbs": n_tot,
            "edges": ne if write_qgraph else None, "avg_deg": round(avg_d, 3) if write_qgraph else None,
            "full_box_lp_ub": round(lp_ub, 4) if lp_ub is not None else None,
            "w_hist": wh, "seed_weight": seed_w, "qgraph_written": write_qgraph}


def main():
    t0 = time.time()
    out_dir = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2"
    feed_dir = os.path.join(out_dir, "feeds")
    os.makedirs(feed_dir, exist_ok=True)
    out = {}

    all7 = np.array(list(product(range(7), repeat=7)), dtype=np.int32)
    out["full_c7_7_quotients"] = audit_full_c7_7_quotients(all7)

    # 2. Screen ALL coherent (1,3,6)-aligned weight-3, weight-4, and weight-5 invertible Z_7-circulants!
    print("\n=== 2. COHERENT (1,3,6)-ALIGNED d=7 5^7 & 6^7 CIRCULANT SCREEN ===", flush=True)
    seen = set()
    coh_rows = []
    def add_row(r_tup, fam):
        if sum(r_tup) % 7 == 0: return
        cands = []
        for s in range(7):
            sh = r_tup[s:] + r_tup[:s]
            cands.append(sh); cands.append(tuple((-x) % 7 for x in sh))
            rv = sh[::-1]
            cands.append(rv); cands.append(tuple((-x) % 7 for x in rv))
        can = min(cands)
        if can not in seen:
            seen.add(can); coh_rows.append((fam, r_tup))

    # Weight-3: ALL placements of {1, 3, 6} on 3 positions!
    for pos in combinations(range(7), 3):
        if 0 not in pos: continue
        for perm in permutations((1, 3, 6)):
            r = [0]*7
            for p, v in zip(pos, perm): r[p] = v
            add_row(tuple(r), "wt3_136")
    # Weight-4: contiguous (1,3,6) + 1 extra nonzero entry anywhere!
    for pos4 in (3, 4, 5, 6):
        for a in range(1, 7):
            r = [1, 3, 6, 0, 0, 0, 0]; r[pos4] = a
            add_row(tuple(r), "wt4_136a")
    # Weight-5: contiguous (1,3,6,a,b,0,0) with a,b in {1,3,6,2,5}!
    for a in (1, 2, 3, 5, 6):
        for b in (1, 2, 3, 5, 6):
            add_row((1, 3, 6, a, b, 0, 0), "wt5_136ab")
    print(f"  Generated {len(coh_rows)} canonical invertible coherent (1,3,6)-family rows", flush=True)

    # Batch exact 5^7 & 6^7 box_deg!
    r_arr = np.array([r for _, r in coh_rows], dtype=np.int64)
    As = r_arr[:, IDX_CIRC7]
    Adt = np.einsum("bij,dj->bid", As, DELTAS7) % 7
    d5_arr = np.prod(F5[Adt], axis=1).sum(axis=1) / 78125.0
    d6_arr = np.prod(F6[Adt], axis=1).sum(axis=1) / 279936.0
    scored = sorted([(float(d5_arr[i]), float(d6_arr[i]), coh_rows[i][0], coh_rows[i][1]) for i in range(len(coh_rows))])
    for rk, (d5, d6, fam, r) in enumerate(scored[:15]):
        print(f"    [coh #{rk:2d} {fam:9s} {r}] deg5={d5:6.2f}, deg6={d6:6.2f}", flush=True)

    # Precompute Z_7xZ_2 anchors & Y5 orbits for exact 2^7-box LP!
    min_z = all7 @ P7_7
    for s in range(7):
        sh = np.roll(all7, -s, axis=1)
        min_z = np.minimum(min_z, sh @ P7_7)
        min_z = np.minimum(min_z, ((-sh - 1) % 7) @ P7_7)
    z7z2_anchors = all7[(all7 @ P7_7) == min_z]
    Y5 = np.array(list(product(range(5), repeat=7)), dtype=np.int32)
    imgs5 = []
    for s in range(7):
        sh = np.roll(Y5, -s, axis=1)
        imgs5.append(sh @ P5_7); imgs5.append(NEG_K5[sh] @ P5_7)
    ureps5, inv_o5, osz5 = np.unique(np.stack(imgs5, axis=1).min(axis=1), return_inverse=True, return_counts=True)

    def eval_5_lp(row):
        A = np.array([[row[(j-i)%7] for j in range(7)] for i in range(7)], dtype=np.int64)
        Ab = (BOX7 @ A.T) % 7
        seen_r = set(); ri, ci_, va = [], [], []; n_c = 0
        for s in range(0, len(z7z2_anchors), 4096):
            e = min(s + 4096, len(z7z2_anchors))
            y0 = (z7z2_anchors[s:e] @ A.T) % 7
            kp = V2K5[(y0[:, None, :] + Ab[None, :, :]) % 7]
            ok = np.all(kp >= 0, axis=2)
            for ai in np.nonzero(ok.sum(axis=1) >= 2)[0].tolist():
                u, c = np.unique(inv_o5[kp[ai, ok[ai]] @ P5_7], return_counts=True)
                if len(u) == 1 and c[0] == 1: continue
                key = tuple(zip(u.tolist(), c.tolist()))
                if key not in seen_r:
                    seen_r.add(key)
                    for uu, cc in key: ri.append(n_c); ci_.append(uu); va.append(float(cc))
                    n_c += 1
        A_ub = coo_matrix((va, (ri, ci_)), shape=(n_c, len(ureps5))).tocsc()
        lp = linprog(-osz5.astype(np.float64), A_ub=A_ub, b_ub=np.ones(n_c), bounds=(0.0, 1.0), method="highs-ipm")
        return -float(lp.fun) if lp.success else -1.0

    # Evaluate exact 5^7 LP on:
    # - top 4 wt3_136 (including (1,3,6,0,0,0,0)),
    # - top 6 wt4_136a (including (1,3,6,6,0,0,0) and its sparsest cousins),
    # - top 4 wt5_136ab (sparsest weight-5 extensions of (1,3,6,6,...)!)
    picks = []
    for fam_t, lim in [("wt3_136", 4), ("wt4_136a", 6), ("wt5_136ab", 4)]:
        sub = [x for x in scored if x[2] == fam_t]
        picks.extend(sub[:lim])
    # Ensure (1,3,6,0,0,0,0) and (1,3,6,6,0,0,0) are included
    seen_p = {x[3] for x in picks}
    for must_r in [(1, 3, 6, 0, 0, 0, 0), (1, 3, 6, 6, 0, 0, 0)]:
        if must_r not in seen_p:
            m = [x for x in scored if x[3] == must_r]
            if m: picks.append(m[0]); seen_p.add(must_r)

    lp_results = []
    print("\n  Evaluating EXACT Z_7xZ_2 5^7 LP on 14 top coherent (1,3,6)-aligned candidates:", flush=True)
    for d5, d6, fam, r in picks:
        tl = time.time()
        lpu = eval_5_lp(r)
        print(f"    [{fam:9s} {r}] deg5={d5:6.2f}, deg6={d6:6.2f} -> EXACT LP5={lpu:7.2f} (root7={lpu**(1/7):.5f}) [{time.time()-tl:.1f}s]", flush=True)
        lp_results.append({"family": fam, "row": list(r), "deg5": round(d5, 3), "deg6": round(d6, 3),
                           "lp5_ub": round(lpu, 4), "root7": round(lpu**(1/7), 5)})
    out["coherent_136_screen"] = lp_results

    # 3. Export Wave 1B d = 7 feeds!
    print("\n=== 3. EXPORTING WAVE 1B COHERENT d = 7 5^7 & 6^7 FEEDS ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/witness_wa_s23_w4_d7_W57_1366000_full78125v.txt") as f:
        pts_3320 = [list(map(int, l.split())) for l in f if l.strip()]
    exported = []
    # (A) Relaxed coherent W_{6^7}(1,3,6,6,0,0,0) in Z7Z2 (.qgraph + .meta) & Z7 (.meta with exact shifted 3,320 seed IDs!)
    exported.append(export_circ7_box((1, 3, 6, 6, 0, 0, 0), 6, "Z7Z2", None, feed_dir, "c7_7_W67_coh_Z7Z2_1366000", write_qgraph=True, seed_pts_x=None))
    exported.append(export_circ7_box((1, 3, 6, 6, 0, 0, 0), 6, "Z7", None, feed_dir, "c7_7_W67_coh_Z7_1366000", write_qgraph=False, seed_pts_x=pts_3320))
    # (B) Pure weight-3 coherent (1,3,6,0,0,0,0): 5^7 (Z7Z2 & Z7 .qgraph) + 6^7 (Z7Z2 .qgraph & Z7 .meta)
    exported.append(export_circ7_box((1, 3, 6, 0, 0, 0, 0), 5, "Z7Z2", 3808.00, feed_dir, "c7_7_W57_coh_Z7Z2_1360000", write_qgraph=True))
    exported.append(export_circ7_box((1, 3, 6, 0, 0, 0, 0), 5, "Z7", 3808.00, feed_dir, "c7_7_W57_coh_Z7_1360000", write_qgraph=True))
    exported.append(export_circ7_box((1, 3, 6, 0, 0, 0, 0), 6, "Z7Z2", None, feed_dir, "c7_7_W67_coh_Z7Z2_1360000", write_qgraph=True))
    exported.append(export_circ7_box((1, 3, 6, 0, 0, 0, 0), 6, "Z7", None, feed_dir, "c7_7_W67_coh_Z7_1360000", write_qgraph=False))
    # (C) Best NEW coherent wt4/wt5 (1,3,6,...) 5^7 champion (excluding (1,3,6,6,0,0,0) & (1,3,6,0,0,0,0)) with LP >= 4,000!
    new_cands = [x for x in lp_results if tuple(x["row"]) not in ((1,3,6,6,0,0,0), (1,3,6,0,0,0,0)) and x["lp5_ub"] >= 3904.0]
    if new_cands:
        new_cands.sort(key=lambda x: (x["deg5"], -x["lp5_ub"]))
        best_new = new_cands[0]
        r_new = tuple(best_new["row"])
        tag_n = "".join(map(str, r_new))
        exported.append(export_circ7_box(r_new, 5, "Z7Z2", best_new["lp5_ub"], feed_dir, f"c7_7_W57_coh_Z7Z2_{tag_n}", write_qgraph=True))
        exported.append(export_circ7_box(r_new, 5, "Z7", best_new["lp5_ub"], feed_dir, f"c7_7_W57_coh_Z7_{tag_n}", write_qgraph=True))
    out["exported_d7_wave1b"] = exported

    out_p = os.path.join(out_dir, "wb_s23c2_wave1b_d7_coherent_136_and_Z7.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 1B (d=7) in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
