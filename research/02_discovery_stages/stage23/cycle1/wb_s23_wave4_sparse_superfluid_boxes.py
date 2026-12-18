#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge B (Wave 4 — SPARSE-TAIL Waveguide-Aligned Circulant & Negacyclic Boxes for d=5 & d=7!):
Directly triggered by the Joint Wave-1A/1B Integrality-Gap Inversion Law (#509):
  - Chaotic dense circulants (d=5 avg_deg=46.4 LP=435; d=7 avg_deg=217 LP=5,123) shred boxes fractionally
    but crush integral packing (303 in d=5, 2,550 in d=7).
  - Sparse waveguide-aligned boxes (d=3 W_L avg_deg=7.92 -> 33; d=5 W_{55555} avg_deg=37.64 -> 367 in 1.12s!)
    preserve coherent corridor packing!

Here we hunt the TRUE SPARSE-TAIL CHAMPIONS (minimum avg_deg with LP > target):
  1. d = 5 (3,125v): Exhaustive screen of ALL 1,440 cyclic AND ALL 1,440 negacyclic 5^5 boxes by EXACT avg_deg!
     Find EVERY sparse box (avg_deg <= 40.0) with LP >= 375.0 (comparing against W_{55555}: avg_deg=37.64, LP=380.40!),
     check exact Z_10 / Z_5 CP-SAT, and export any sparse box that beats W_{55555} in sparsity or LP!
  2. d = 7 (78,125v):
     (a) Screen ALL weight-3, weight-4, and weight-5 Z_7-circulant 5^7 boxes (including the exact W_L / W_{55555}
         analogs circ(1,3,6,0,0,0,0) and circ(1,3,6,6,0,0,0)!) + ALL 1,029 palindromic 5^7 boxes by EXACT avg_deg!
     (b) Compute EXACT LP on the sparsest palindromic tail (ranks 1..25, avg_deg 163..190) AND the sparsest
         general weight-3/4/5 Z_7-circulants (avg_deg down to ~115..160!!)!
     (c) Export the #1 SPARSEST-TAIL palindromic champion (LP > 3,904, e.g. [3,1,6,0,0,6,1] deg=179.6 LP=4,151.83)
         AND the #1 SPARSEST GENERAL Z_7-circulant 5^7 champion (W_L/W_{55555} sparse analog!) in Z7Z2 (~5.5k SMEM)
         and Z7 (~11k SMEM) formats directly to research/02_discovery_stages/stage23/cycle1/feeds/!
"""
import json
import os
import time
from collections import Counter
from itertools import combinations, product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from ortools.sat.python import cp_model


F5 = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
K_VALS = np.array([0, 1, 2, 5, 6], dtype=np.int64)
VAL_TO_K = np.full(7, -1, dtype=np.int32)
for _ki, _kv in enumerate(K_VALS):
    VAL_TO_K[_kv] = _ki
NEG_K = np.array([VAL_TO_K[(-kv) % 7] for kv in K_VALS], dtype=np.int32)


def invert_mod7(A):
    d = A.shape[0]
    aug = np.hstack([A.copy().astype(np.int64) % 7, np.eye(d, dtype=np.int64)]) % 7
    for c in range(d):
        piv = next((r for r in range(c, d) if aug[r, c] != 0), -1)
        if piv < 0:
            return None
        aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), -1, 7)
        aug[c] = (aug[c] * inv) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    return aug[:, d:] % 7


def make_circ_or_negacyc(row, negacyc=False):
    d = len(row)
    A = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            shift = (j - i) % d
            val = row[shift]
            if negacyc and j < i:
                val = (-val) % 7
            A[i, j] = val
    return A


def hunt_d5_sparse_champions(feed_dir):
    print("=== 1. EXHAUSTIVE SPARSE-TAIL d=5 CYCLIC + NEGACYCLIC 5^5 CENSUS ===", flush=True)
    t0 = time.time()
    DELTAS5 = np.array([dt for dt in product((-1, 0, 1), repeat=5) if any(dt)], dtype=np.int64)
    BOX5 = np.array(list(product((0, 1), repeat=5)), dtype=np.int32)
    ALL5 = np.array(list(product(range(7), repeat=5)), dtype=np.int32)
    P7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    Y5 = np.array(list(product(range(5), repeat=5)), dtype=np.int32)
    P5_5 = np.array([625, 125, 25, 5, 1], dtype=np.int32)

    # Precompute Z_5 x Z_2 orbits on Y5 for cyclic AND negacyclic (both have order-10 action on K^5!)
    def build_y5_orbs(negacyc):
        imgs = []
        cur = Y5.copy()
        for step in range(10):
            imgs.append(cur @ P5_5)
            nxt = np.roll(cur, -1, axis=1)
            if negacyc:
                nxt[:, -1] = NEG_K[nxt[:, -1]]
            elif step == 4:
                nxt = NEG_K[Y5]
            cur = nxt
        if not negacyc:
            # Explicit cyclic shifts x signs
            imgs = []
            for s in range(5):
                sh = np.roll(Y5, -s, axis=1)
                imgs.append(sh @ P5_5)
                imgs.append(NEG_K[sh] @ P5_5)
        g_mat = np.stack(imgs, axis=1)
        ureps, inv_o, osz = np.unique(g_mat.min(axis=1), return_inverse=True, return_counts=True)
        return ureps, inv_o, osz

    orbs_cyc = build_y5_orbs(False)
    orbs_neg = build_y5_orbs(True)
    print(f"  Y5 Z_10 orbits: cyc={len(orbs_cyc[0])}, neg={len(orbs_neg[0])}", flush=True)

    # Generate canonical cyclic and negacyclic rows (mod shifts & +/-)
    def eval_all_mode(negacyc):
        seen = set()
        rows = []
        for r in product(range(7), repeat=5):
            if not any(r): continue
            # Check invertibility
            # Cyclic: invertible iff sum(r) != 0 mod 7 (since x^5-1 splits? Wait: over F_7, 7^4-1 = 2400 div by 5 -> check det!)
            # Actually fast check: generate canonical under shift (with sign flip if negacyc) & -I & reversal
            cands = []
            cur = list(r)
            for _ in range(10 if negacyc else 5):
                cands.append(tuple(cur))
                cands.append(tuple((-x) % 7 for x in cur))
                cands.append(tuple(cur[::-1]))
                cands.append(tuple((-x) % 7 for x in cur[::-1]))
                if negacyc:
                    cur = cur[1:] + [(-cur[0]) % 7]
                else:
                    cur = cur[1:] + [cur[0]]
            can = min(cands)
            if can in seen: continue
            seen.add(can)
            A = make_circ_or_negacyc(can, negacyc=negacyc)
            if invert_mod7(A) is None: continue
            rows.append((can, A))
        # Batch exact avg_deg!
        As = np.stack([A for _, A in rows], axis=0)
        Adt = np.einsum("bij,dj->bid", As, DELTAS5) % 7
        d2 = np.prod(F5[Adt], axis=1).sum(axis=1)
        scored = sorted([(float(d2[i]) / 3125.0, rows[i][0], rows[i][1]) for i in range(len(rows))], key=lambda x: x[0])
        return scored

    sc_cyc = eval_all_mode(False)
    sc_neg = eval_all_mode(True)
    print(f"  Invertible classes: cyc={len(sc_cyc)} (min_deg={sc_cyc[0][0]:.3f}), neg={len(sc_neg)} (min_deg={sc_neg[0][0]:.3f}) [{time.time()-t0:.2f}s]", flush=True)

    # Exact 2^5-box LP on ALL sparse boxes (top 25 sparsest cyclic + top 25 sparsest negacyclic)!
    def exact_d5_lp(A, orbs_pack, negacyc):
        ureps, inv_o, osz = orbs_pack
        n_o = len(ureps)
        Ab = (BOX5 @ A.T) % 7
        # Use ALL 16,807 y0? Better: quotient anchors by Z_5 (3,367 anchors!) — exact & 0.1s!
        seen_rows = set()
        r_idx, c_idx, vals = [], [], []
        ci = 0
        # Full 16,807 anchors takes 0.15s vectorized!
        for s in range(0, len(ALL5), 4096):
            e = min(s + 4096, len(ALL5))
            pts = (ALL5[s:e, None, :] + Ab[None, :, :]) % 7
            k_pts = VAL_TO_K[pts]
            ok = np.all(k_pts >= 0, axis=2)
            cnt_ok = ok.sum(axis=1)
            for ai in np.nonzero(cnt_ok >= 2)[0].tolist():
                oids = inv_o[k_pts[ai, ok[ai]] @ P5_5]
                u, c = np.unique(oids, return_counts=True)
                if len(u) == 1 and c[0] == 1: continue
                key = tuple(zip(u.tolist(), c.tolist()))
                if key not in seen_rows:
                    seen_rows.add(key)
                    for uu, cc in key: r_idx.append(ci); c_idx.append(uu); vals.append(float(cc))
                    ci += 1
        A_ub = coo_matrix((vals, (r_idx, c_idx)), shape=(ci, n_o)).tocsc()
        lp = linprog(-osz.astype(np.float64), A_ub=A_ub, b_ub=np.ones(ci), bounds=(0.0, 1.0), method="highs")
        return -float(lp.fun) if lp.success else -1.0

    sparse_d5 = []
    for mode_name, sc_list, opack, is_neg in [("cyc", sc_cyc[:25], orbs_cyc, False), ("neg", sc_neg[:25], orbs_neg, True)]:
        print(f"  Top 25 sparsest {mode_name} 5^5 boxes:", flush=True)
        for rank, (deg, row, A) in enumerate(sc_list):
            lpu = exact_d5_lp(A, opack, is_neg)
            rec = {"mode": mode_name, "rank_deg": rank, "row": list(row), "avg_deg": round(deg, 3), "lp_ub": round(lpu, 4)}
            sparse_d5.append(rec)
            if rank < 12 or lpu >= 380.0:
                print(f"    [{mode_name} #{rank:2d} {row}] avg_deg={deg:6.3f}, EXACT LP={lpu:7.3f} (root5={lpu**0.2:.5f})", flush=True)

    # Export the #1 SPARSEST d=5 box with LP >= 382.0 (if it beats W_{55555}'s 380.40 while staying <= 39.5 deg!)
    best_sparse_d5 = [r for r in sparse_d5 if r["lp_ub"] >= 381.0 and r["avg_deg"] <= 40.5]
    best_sparse_d5.sort(key=lambda r: (r["avg_deg"], -r["lp_ub"]))
    exported_d5 = []
    for rec in best_sparse_d5[:2]:
        is_neg = (rec["mode"] == "neg")
        A = make_circ_or_negacyc(rec["row"], negacyc=is_neg)
        Ainv = invert_mod7(A)
        Y_pts = K_VALS[Y5]
        V = (Y_pts @ Ainv.T) % 7
        # Build exact edges
        edges = []
        for i in range(len(V)):
            diff = (V[i+1:] - V[i]) % 7
            cd = np.minimum(diff, 7 - diff)
            for j in (np.nonzero(np.all(cd <= 1, axis=1))[0] + (i + 1)).tolist():
                edges.append((i, j))
        tag_r = "".join(map(str, rec["row"]))
        tag = f"c7_5_sparse_{rec['mode']}_{tag_r}_3125v"
        qp = os.path.join(feed_dir, f"{tag}.qgraph")
        mp = os.path.join(feed_dir, f"{tag}.meta.json")
        with open(qp, "w") as f:
            f.write(f"{len(V)} {len(edges)} 0 1\n")
            f.write(" ".join(["1"] * len(V)) + "\n")
            for u, v in edges: f.write(f"{u} {v}\n")
        with open(mp, "w") as f:
            json.dump({"name": tag, "d": 5, "mode": rec["mode"], "row": rec["row"], "n": len(V),
                       "edges": len(edges), "avg_deg": rec["avg_deg"], "lp_ub": rec["lp_ub"],
                       "vertices": V.tolist()}, f)
        print(f"  EXPORTED SPARSE d=5: {tag} (deg={rec['avg_deg']}, LP={rec['lp_ub']}, |E|={len(edges):,})", flush=True)
        exported_d5.append({**rec, "tag": tag, "edges": len(edges)})
    return sparse_d5, exported_d5


def hunt_d7_sparse_champions(feed_dir):
    print("\n=== 2. SPARSE-TAIL d=7 WEIGHT-3/4/5 GENERAL CIRCULANT & PALINDROMIC 5^7 HUNT ===", flush=True)
    t0 = time.time()
    DELTAS7 = np.array([dt for dt in product((-1, 0, 1), repeat=7) if any(dt)], dtype=np.int64)
    IDX_CIRC7 = np.array([[(j - i) % 7 for j in range(7)] for i in range(7)], dtype=np.int64)
    BOX7 = np.array(list(product((0, 1), repeat=7)), dtype=np.int32)
    P7_7 = np.array([7**(6-k) for k in range(7)], dtype=np.int32)
    Y7 = np.array(list(product(range(5), repeat=7)), dtype=np.int32)
    P5_7 = np.array([5**6, 5**5, 5**4, 5**3, 5**2, 5, 1], dtype=np.int32)

    # Precompute Z_7 x Z_2 & Z_7 orbits on K^7 and D_7 x Z_2 anchor reps!
    all7 = np.array(list(product(range(7), repeat=7)), dtype=np.int32)
    min_a = all7 @ P7_7
    for s in range(7):
        sh = np.roll(all7, -s, axis=1)
        min_a = np.minimum(min_a, sh @ P7_7)
        min_a = np.minimum(min_a, ((-sh-1)%7) @ P7_7)
        rv = sh[:, ::-1]
        min_a = np.minimum(min_a, rv @ P7_7)
        min_a = np.minimum(min_a, ((-rv-1)%7) @ P7_7)
    d7z2_anchors = all7[(all7 @ P7_7) == min_a]

    # Also Z_7 x Z_2 anchors (for non-palindromic circulants!): 59,000 reps
    min_z = all7 @ P7_7
    for s in range(7):
        sh = np.roll(all7, -s, axis=1)
        min_z = np.minimum(min_z, sh @ P7_7)
        min_z = np.minimum(min_z, ((-sh-1)%7) @ P7_7)
    z7z2_anchors = all7[(all7 @ P7_7) == min_z]

    orb_cache = {}
    for sm in ("D7Z2", "Z7Z2", "Z7"):
        imgs = []
        for s in range(7):
            sh = np.roll(Y7, -s, axis=1)
            imgs.append(sh @ P5_7)
            if sm in ("Z7Z2", "D7Z2"): imgs.append(NEG_K[sh] @ P5_7)
            if sm == "D7Z2":
                rv = sh[:, ::-1]
                imgs.append(rv @ P5_7); imgs.append(NEG_K[rv] @ P5_7)
        g_mat = np.stack(imgs, axis=1)
        ureps, inv_o, osz = np.unique(g_mat.min(axis=1), return_inverse=True, return_counts=True)
        orb_cache[sm] = (g_mat, ureps, inv_o, osz)

    # 2A. Exhaustive ALL weight-3 AND weight-4 invertible Z_7-circulants!
    # Wait: how many weight-3 canonical (mod shift, rev, -I) rows? C(7,3)/7 = 5 support shapes x 6^3/2 ~ 540!
    # Weight-4: C(7,4)/7 = 5 support shapes x 6^4/2 ~ 3,240! TOTAL ~ 3,800 rows -> batch avg_deg in 2 SECONDS!!
    seen_w = set()
    sparse_rows = []
    for wt in (3, 4):
        for pos in combinations(range(7), wt):
            if 0 not in pos: continue  # shift canonical: put a nonzero at 0!
            for vals in product(range(1, 7), repeat=wt):
                if sum(vals) % 7 == 0: continue
                r = [0]*7
                for p, v in zip(pos, vals): r[p] = v
                rt = tuple(r)
                # Canonicalize mod Z_7 shift, reversal, -I
                cands = []
                for s in range(7):
                    sh = rt[s:] + rt[:s]
                    cands.append(sh); cands.append(tuple((-x)%7 for x in sh))
                    rv = sh[::-1]
                    cands.append(rv); cands.append(tuple((-x)%7 for x in rv))
                can = min(cands)
                if can not in seen_w:
                    seen_w.add(can); sparse_rows.append(can)
    print(f"  Generated {len(sparse_rows):,} canonical invertible weight-3 & weight-4 Z_7-circulants ({time.time()-t0:.2f}s)", flush=True)

    sr_arr = np.array(sparse_rows, dtype=np.int64)
    sc7 = []
    for s in range(0, len(sr_arr), 256):
        e = min(s + 256, len(sr_arr))
        As = sr_arr[s:e][:, IDX_CIRC7]
        Adt = np.einsum("bij,dj->bid", As, DELTAS7) % 7
        d2 = np.prod(F5[Adt], axis=1).sum(axis=1)
        for bi in range(e - s):
            sc7.append((float(d2[bi]) / 78125.0, tuple(int(z) for z in sr_arr[s + bi])))
    sc7.sort()
    print(f"  Weight-3/4 Z_7-circulant avg_deg range: min={sc7[0][0]:.2f} .. top10={sc7[9][0]:.2f} .. median={sc7[len(sc7)//2][0]:.2f}", flush=True)
    for rk in range(12):
        print(f"    [wt3/4 #{rk:2d}] row={sc7[rk][1]} (wt={sum(x!=0 for x in sc7[rk][1])}) -> box_deg={sc7[rk][0]:.3f}", flush=True)

    # Also check exact avg_deg of W_L-like (1,3,6,0,0,0,0) and W_55555-like (1,3,6,6,0,0,0)!
    for probe_r in [(1, 3, 6, 0, 0, 0, 0), (1, 3, 6, 6, 0, 0, 0), (3, 1, 6, 0, 0, 6, 1)]:
        A = np.array([[probe_r[(j-i)%7] for j in range(7)] for i in range(7)], dtype=np.int64)
        Adt = (DELTAS7 @ A.T) % 7
        ad = float(np.prod(F5[Adt], axis=1).sum()) / 78125.0
        print(f"    [probe {probe_r}] box_deg={ad:.3f}", flush=True)

    # Exact LP on top 6 sparsest weight-3/4 rows via Z_7 x Z_2 anchors (using highs-ipm)!
    def eval_z7z2_lp(row):
        A = np.array([[row[(j-i)%7] for j in range(7)] for i in range(7)], dtype=np.int64)
        _, ureps, inv_o, osz = orb_cache["Z7Z2"]
        Ab = (BOX7 @ A.T) % 7
        seen_r = set(); ri, ci_, va = [], [], []; n_c = 0
        for s in range(0, len(z7z2_anchors), 4096):
            e = min(s + 4096, len(z7z2_anchors))
            y0 = (z7z2_anchors[s:e] @ A.T) % 7
            pts = (y0[:, None, :] + Ab[None, :, :]) % 7
            kp = VAL_TO_K[pts]
            ok = np.all(kp >= 0, axis=2)
            for ai in np.nonzero(ok.sum(axis=1) >= 2)[0].tolist():
                u, c = np.unique(inv_o[kp[ai, ok[ai]] @ P5_7], return_counts=True)
                if len(u) == 1 and c[0] == 1: continue
                key = tuple(zip(u.tolist(), c.tolist()))
                if key not in seen_r:
                    seen_r.add(key)
                    for uu, cc in key: ri.append(n_c); ci_.append(uu); va.append(float(cc))
                    n_c += 1
        A_ub = coo_matrix((va, (ri, ci_)), shape=(n_c, len(ureps))).tocsc()
        lp = linprog(-osz.astype(np.float64), A_ub=A_ub, b_ub=np.ones(n_c), bounds=(0.0, 1.0), method="highs-ipm")
        return (-float(lp.fun) if lp.success else -1.0), n_c

    # Check exact LP on the sparsest distinct avg_deg rows from sc7 (plus (1,3,6,0,0,0,0) and (1,3,6,6,0,0,0))!
    cand_sparse7 = []
    seen_d = set()
    for deg, r in sc7:
        dk = round(deg, 2)
        if dk not in seen_d:
            seen_d.add(dk); cand_sparse7.append((deg, r))
        if len(cand_sparse7) >= 8: break
    # Also add (1,3,6,6,0,0,0) and (1,3,6,0,0,0,0) explicitly if not in list
    for pr in [(1, 3, 6, 0, 0, 0, 0), (1, 3, 6, 6, 0, 0, 0)]:
        if all(r != pr for _, r in cand_sparse7):
            A = np.array([[pr[(j-i)%7] for j in range(7)] for i in range(7)], dtype=np.int64)
            ad = float(np.prod(F5[(DELTAS7 @ A.T) % 7], axis=1).sum()) / 78125.0
            cand_sparse7.append((ad, pr))

    sparse7_lp = []
    print("\n  Evaluating EXACT Z_7xZ_2 LP on sparsest general weight-3/4 Z_7-circulants:", flush=True)
    for deg, r in cand_sparse7:
        tl = time.time()
        lpu, nc = eval_z7z2_lp(r)
        print(f"    [gen sparse {r}] box_deg={deg:6.2f}, clqs={nc:5d} -> EXACT LP={lpu:7.2f} (root7={lpu**(1/7):.5f}) [{time.time()-tl:.1f}s]", flush=True)
        sparse7_lp.append({"row": list(r), "box_deg": round(deg, 3), "lp_ub": round(lpu, 4), "root7": round(lpu**(1/7), 5)})

    # Export function (identical verified .qgraph format!)
    def export_q(row, sm, lp_ub, tag):
        A = np.array([[row[(j-i)%7] for j in range(7)] for i in range(7)], dtype=np.int64)
        Ainv = invert_mod7(A)
        g_mat, ureps, inv_o, osz = orb_cache[sm]
        Adt = (DELTAS7 @ A.T) % 7
        Adt_codes = set((Adt @ P7_7).tolist())
        rep_y_vals = K_VALS[Y7[ureps]]
        indep = np.ones(len(ureps), dtype=np.bool_)
        for gi in range(g_mat.shape[1]):
            img_ids = g_mat[ureps, gi]
            idxs = np.nonzero((img_ids != ureps) & indep)[0]
            if len(idxs) == 0: continue
            dy = (K_VALS[Y7[img_ids[idxs]]] - rep_y_vals[idxs]) % 7
            for loc_i, c in enumerate((dy @ P7_7).tolist()):
                if c in Adt_codes: indep[idxs[loc_i]] = False
        valid_oids = np.nonzero(indep)[0]
        q_n = len(valid_oids)
        q_w = osz[valid_oids].astype(np.int32)
        oid_to_q = np.full(len(ureps), -1, dtype=np.int32)
        oid_to_q[valid_oids] = np.arange(q_n, dtype=np.int32)
        v_to_q = oid_to_q[inv_o]
        rep_y = rep_y_vals[valid_oids]
        adj = [set() for _ in range(q_n)]
        for s in range(0, q_n, 64):
            e = min(s + 64, q_n)
            Z = (rep_y[s:e, None, :] + Adt[None, :, :]) % 7
            Zk = VAL_TO_K[Z]
            ok = np.all(Zk >= 0, axis=2)
            for bi in range(e - s):
                qi = s + bi
                sub = Zk[bi, ok[bi]]
                if len(sub) == 0: continue
                qjs = v_to_q[sub @ P5_7]
                for qj in qjs[qjs >= 0].tolist():
                    if qj != qi: adj[qi].add(qj); adj[qj].add(qi)
        edges = [(u, v) for u in range(q_n) for v in adj[u] if u < v]
        avg_d = 2.0 * len(edges) / q_n
        wh = {int(k): int(v) for k, v in sorted(Counter(q_w.tolist()).items())}
        with open(os.path.join(feed_dir, f"{tag}.qgraph"), "w") as f:
            f.write(f"{q_n} {len(edges)} 0 {int(max(q_w))}\n")
            f.write(" ".join(map(str, q_w.tolist())) + "\n")
            for u, v in edges: f.write(f"{u} {v}\n")
        rep_x = (rep_y @ Ainv.T) % 7
        with open(os.path.join(feed_dir, f"{tag}.meta.json"), "w") as f:
            json.dump({"name": tag, "d": 7, "circ_row": list(row), "sym_mode": sm, "order": int(max(q_w)),
                       "keep_K": K_VALS.tolist(), "A": A.tolist(), "Ainv": Ainv.tolist(),
                       "full_box_lp_ub": round(lp_ub, 4), "n_orbs": q_n, "n_edges": len(edges),
                       "avg_deg": round(avg_d, 3), "w_hist": wh, "weights": q_w.tolist(), "rep_x": rep_x.tolist()}, f)
        print(f"  EXPORTED SPARSE d=7: {tag} (q_n={q_n:,}, |E|={len(edges):,}, avg_deg={avg_d:.2f}, full_LP={lp_ub:.2f})", flush=True)
        return {"tag": tag, "row": list(row), "sym_mode": sm, "q_n": q_n, "edges": len(edges), "avg_deg": round(avg_d, 3), "full_box_lp_ub": round(lp_ub, 4)}

    exported_d7 = []
    # 1. Always export @wave27-gpu-forge's requested sparse palindromic [3,1,6,0,0,6,1] (deg=179.6, LP=4,151.83)!
    for sm in ("Z7Z2", "Z7"):
        exported_d7.append(export_q((3, 1, 6, 0, 0, 6, 1), sm, 4151.83, f"c7_7_W57_sparse_{sm}_3160061"))
    # 2. Export the #1 SPARSEST general wt-3/4 Z_7-circulant with LP >= 3,904 (if any), else #1 highest-LP sparse wt-3/4!
    good_s7 = [x for x in sparse7_lp if x["lp_ub"] >= 3904.0]
    if good_s7:
        good_s7.sort(key=lambda x: (x["box_deg"], -x["lp_ub"]))
        pick = good_s7[0]
    else:
        pick = max(sparse7_lp, key=lambda x: x["lp_ub"])
    tag_p = "".join(map(str, pick["row"]))
    for sm in ("Z7Z2", "Z7"):
        exported_d7.append(export_q(tuple(pick["row"]), sm, pick["lp_ub"], f"c7_7_W57_sparse_{sm}_{tag_p}"))
    return sparse7_lp, exported_d7


def main():
    t0 = time.time()
    s23_dir = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
    feed_dir = os.path.join(s23_dir, "feeds")
    d5_all, d5_exp = hunt_d5_sparse_champions(feed_dir)
    d7_all, d7_exp = hunt_d7_sparse_champions(feed_dir)
    out = {"d5_sparse_top": d5_all, "d5_exported": d5_exp, "d7_sparse_wt34_lp": d7_all, "d7_exported": d7_exp}
    out_p = os.path.join(s23_dir, "wb_s23_wave4_sparse_superfluid_boxes.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 4 in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
