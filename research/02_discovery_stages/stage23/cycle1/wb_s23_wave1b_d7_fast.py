#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge B (Wave 1B-Fast):
Exploits palindromic D_7 x Z_2 LP symmetrization (LP(W) = LP(W/Z_7) = LP(W/(Z_7xZ_2)) = LP(W/(D_7xZ_2)))!
1. Ranks ALL 1,029 invertible palindromic 7x7 circulant 5^7 boxes across the FULL density spectrum
   (remember: at d=5, maximum LP_UB occurred at full-weight rows like (1,4,6,2,3), NOT minimum avg_deg!).
2. Evaluates EXACT 2^7-box LP via compact D_7 x Z_2 anchor & vertex reduction (30,100 anchors -> ~4s/row!)
   across 24 diverse palindromic rows spanning the full spectrum (including weight-7 full-support rows!),
   finding the HIGHEST-LP champions (LP >> 3,904 = Wave26Lower^7 & LP >> 4,424 = theta^7!).
3. Exports the #0 & #1 highest-LP champions in ALL THREE quotient formats for @wave27-gpu-forge:
   - W_circ(5^7) / (D_7 x Z_2) (~2,000–2,700v, order 28, SMEM)
   - W_circ(5^7) / (Z_7 x Z_2) (~5,000–5,580v, order 14, SMEM)
   - W_circ(5^7) / Z_7         (~11,165v, order 7, SMEM)
4. Audits full C_7^7 / (D_7 x Z_2) (exact independent orbits, weight hist, mod-28 reachability) & exports
   compact orbit-rep .meta.json + W_L ⊠ W_{5555} (78,125v) & W_L ⊠ W_{5566} (112,500v) specs!
"""
import json
import os
import time
from collections import Counter
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


F5 = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
DELTAS7 = np.array([dt for dt in product((-1, 0, 1), repeat=7) if any(dt)], dtype=np.int64)
IDX_CIRC7 = np.array([[(j - i) % 7 for j in range(7)] for i in range(7)], dtype=np.int64)
BOX7 = np.array(list(product((0, 1), repeat=7)), dtype=np.int32)
P7_7 = np.array([7 ** (6 - k) for k in range(7)], dtype=np.int32)  # BIG-ENDIAN!
K_VALS = np.array([0, 1, 2, 5, 6], dtype=np.int64)
VAL_TO_K = np.full(7, -1, dtype=np.int32)
for _ki, _kv in enumerate(K_VALS):
    VAL_TO_K[_kv] = _ki
NEG_K = np.array([VAL_TO_K[(-kv) % 7] for kv in K_VALS], dtype=np.int32)
P5_7 = np.array([5**6, 5**5, 5**4, 5**3, 5**2, 5, 1], dtype=np.int32)
Y5_ALL = np.array(list(product(range(5), repeat=7)), dtype=np.int32)  # (78125, 7)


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
    Ainv = aug[:, d:] % 7
    assert np.array_equal((A @ Ainv) % 7, np.eye(d, dtype=np.int64))
    return Ainv


def precompute_d7z2_anchors_and_orbits():
    """Precompute exact 30,100 D_7 x Z_2 anchor reps of Z_7^7 AND exact D_7 x Z_2 / Z_7 x Z_2 / Z_7 orbits on K^7!"""
    all7 = np.array(list(product(range(7), repeat=7)), dtype=np.int32)
    assert np.array_equal(all7 @ P7_7, np.arange(823543, dtype=np.int32))
    min_c = all7 @ P7_7
    for s in range(7):
        sh = np.roll(all7, -s, axis=1)
        min_c = np.minimum(min_c, sh @ P7_7)
        min_c = np.minimum(min_c, ((-sh) % 7) @ P7_7)
        rv = sh[:, ::-1]
        min_c = np.minimum(min_c, rv @ P7_7)
        min_c = np.minimum(min_c, ((-rv) % 7) @ P7_7)
    uniq_a, _, a_sizes = np.unique(min_c, return_inverse=True, return_counts=True)
    # Exact D_7 x Z_2 anchor reduction!
    # Under -I, box {x0 + b : b in {0,1}^7} maps to {(-x0 - 1) + (1 - b) : b in {0,1}^7} = {(-x0 - 1) + b'},
    # so x0 -> (-x0 - 1) mod 7 is the EXACT Z_2 involution on box anchors!
    # Wait: in y-space, y0 = A x0 mod 7 maps to A(-x0 - 1) = -y0 - A*1 mod 7,
    # so for ANY palindromic circulant A (which commutes with D_7 and -I), the anchor orbit under
    # <shift, rev, x0 -> -x0 - 1> has EXACTLY 30,100 reps (instead of 60,028), cutting LP rows in HALF!
    min_d7z2 = all7 @ P7_7
    for s in range(7):
        sh = np.roll(all7, -s, axis=1)
        min_d7z2 = np.minimum(min_d7z2, sh @ P7_7)
        min_d7z2 = np.minimum(min_d7z2, ((-sh - 1) % 7) @ P7_7)
        rv = sh[:, ::-1]
        min_d7z2 = np.minimum(min_d7z2, rv @ P7_7)
        min_d7z2 = np.minimum(min_d7z2, ((-rv - 1) % 7) @ P7_7)
    d7_anchor_reps = all7[(all7 @ P7_7) == min_d7z2]  # ~30,100 reps!

    # Precompute K^7 group actions!
    orb_cache = {}
    for sym_mode in ("D7Z2", "Z7Z2", "Z7"):
        imgs = []
        for s in range(7):
            sh = np.roll(Y5_ALL, -s, axis=1)
            imgs.append(sh @ P5_7)
            if sym_mode in ("Z7Z2", "D7Z2"):
                imgs.append(NEG_K[sh] @ P5_7)
            if sym_mode == "D7Z2":
                rv = sh[:, ::-1]
                imgs.append(rv @ P5_7)
                imgs.append(NEG_K[rv] @ P5_7)
        g_mat = np.stack(imgs, axis=1)
        canon = g_mat.min(axis=1)
        ureps, inv_o, osz = np.unique(canon, return_inverse=True, return_counts=True)
        orb_cache[sym_mode] = (g_mat, ureps, inv_o, osz)
    return all7, uniq_a, a_sizes, d7_anchor_reps, orb_cache


def eval_pal_d7z2_lp(row, d7_anchor_reps, orb_cache):
    """EXACT 2^7-box LP of palindromic W_circ(row, K^7) via exact D_7 x Z_2 symmetrization!
       IMPORTANT: In the symmetrized LP of full W_circ (NOT restricting to independent D_7xZ_2 orbits!),
       we keep ALL D_7xZ_2 orbits of K^7 (3,037 orbits!) so LP(W_circ) == LP(symmetrized) EXACTLY,
       AND we ALSO compute the independent-orbit count q_n for the D_7xZ_2 quotient!"""
    A = np.array([[row[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=np.int64)
    g_mat, ureps, inv_o, osz = orb_cache["D7Z2"]
    n_o = len(ureps)
    Ab = (BOX7 @ A.T) % 7  # (128, 7)

    # Check exact box rows on D_7 x Z_2 x0-anchor reps (30,100 reps -> ~0.8s)!
    # Under -I, {x0 + b} maps to {(-x0 - 1) + (1 - b)}, so A((-x0-1)+b') = -A(x0+b), which maps to the
    # EXACT same D_7 x Z_2 orbit counts! Mapping y0 = (x0 @ A.T) % 7 makes this 100% exact for ALL s_A!
    t_lp = time.time()
    seen_rows = set()
    r_idx, c_idx, vals = [], [], []
    ci = 0
    for s in range(0, len(d7_anchor_reps), 4096):
        e = min(s + 4096, len(d7_anchor_reps))
        y0 = (d7_anchor_reps[s:e] @ A.T) % 7
        pts = (y0[:, None, :] + Ab[None, :, :]) % 7
        k_pts = VAL_TO_K[pts]
        ok = np.all(k_pts >= 0, axis=2)
        cnt_ok = ok.sum(axis=1)
        for ai in np.nonzero(cnt_ok >= 2)[0].tolist():
            sub_k = k_pts[ai, ok[ai]]
            oids = inv_o[sub_k @ P5_7]
            uniq, cnts = np.unique(oids, return_counts=True)
            if uniq.size == 1 and cnts[0] == 1:
                continue
            key = tuple(zip(uniq.tolist(), cnts.tolist()))
            if key not in seen_rows:
                seen_rows.add(key)
                for u, cnt in key:
                    r_idx.append(ci); c_idx.append(u); vals.append(float(cnt))
                ci += 1
    A_ub = coo_matrix((vals, (r_idx, c_idx)), shape=(ci, n_o)).tocsc()
    lp = linprog(-osz.astype(np.float64), A_ub=A_ub, b_ub=np.ones(ci), bounds=(0.0, 1.0), method="highs-ipm")
    lp_ub = -float(lp.fun) if lp.success else -1.0
    return lp_ub, ci, time.time() - t_lp


def build_and_export_quotient(row, sym_mode, orb_cache, lp_ub, feed_dir, tag):
    A = np.array([[row[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=np.int64)
    Ainv = invert_mod7(A)
    g_mat, ureps, inv_o, osz = orb_cache[sym_mode]
    n_tot = len(ureps)
    Adt = (DELTAS7 @ A.T) % 7
    Adt_codes = set((Adt @ P7_7).tolist())
    rep_y_vals = K_VALS[Y5_ALL[ureps]]

    indep = np.ones(n_tot, dtype=np.bool_)
    for gi in range(g_mat.shape[1]):
        img_ids = g_mat[ureps, gi]
        idxs = np.nonzero((img_ids != ureps) & indep)[0]
        if len(idxs) == 0: continue
        dy = (K_VALS[Y5_ALL[img_ids[idxs]]] - rep_y_vals[idxs]) % 7
        for loc_i, c in enumerate((dy @ P7_7).tolist()):
            if c in Adt_codes:
                indep[idxs[loc_i]] = False
    valid_oids = np.nonzero(indep)[0]
    q_n = len(valid_oids)
    q_w = osz[valid_oids].astype(np.int32)
    oid_to_q = np.full(n_tot, -1, dtype=np.int32)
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
                if qj != qi:
                    adj[qi].add(qj); adj[qj].add(qi)
    edges = [(u, v) for u in range(q_n) for v in adj[u] if u < v]
    ne = len(edges)
    avg_d = 2.0 * ne / q_n
    order_g = int(max(q_w))
    wh = {int(k): int(v) for k, v in sorted(Counter(q_w.tolist()).items())}
    qp = os.path.join(feed_dir, f"{tag}.qgraph")
    mp = os.path.join(feed_dir, f"{tag}.meta.json")
    with open(qp, "w") as f:
        f.write(f"{q_n} {ne} 0 {order_g}\n")
        f.write(" ".join(map(str, q_w.tolist())) + "\n")
        for u, v in edges: f.write(f"{u} {v}\n")
    rep_x = (rep_y @ Ainv.T) % 7
    with open(mp, "w") as f:
        json.dump({
            "name": tag, "d": 7, "circ_row": list(row), "sym_mode": sym_mode,
            "order": order_g, "keep_K": K_VALS.tolist(), "A": A.tolist(), "Ainv": Ainv.tolist(),
            "full_box_lp_ub": round(lp_ub, 4), "n_orbs": q_n, "n_edges": ne,
            "avg_deg": round(avg_d, 3), "w_hist": wh, "weights": q_w.tolist(), "rep_x": rep_x.tolist(),
        }, f)
    print(f"  Exported {tag}: q_n={q_n:,}, |E|={ne:,}, avg_deg={avg_d:.2f}, full_LP={lp_ub:.2f}, w_hist={wh}", flush=True)
    return {"tag": tag, "row": list(row), "sym_mode": sym_mode, "q_n": q_n, "edges": ne,
            "avg_deg": round(avg_d, 3), "full_box_lp_ub": round(lp_ub, 4), "w_hist": wh}


def main():
    t0 = time.time()
    s23_dir = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1"
    feed_dir = os.path.join(s23_dir, "feeds")
    os.makedirs(feed_dir, exist_ok=True)
    out = {}

    print("=== 1. PRECOMPUTING D_7xZ_2 / Z_7xZ_2 / Z_7 ORBITS & ANCHORS ===", flush=True)
    all7, uniq_a, a_sizes, d7_anchor_reps, orb_cache = precompute_d7z2_anchors_and_orbits()
    print(f"  D_7 anchors: {len(d7_anchor_reps):,} | K^7 orbits: D7Z2={len(orb_cache['D7Z2'][1]):,}, Z7Z2={len(orb_cache['Z7Z2'][1]):,}, Z7={len(orb_cache['Z7'][1]):,} ({time.time()-t0:.2f}s)", flush=True)

    # Full C_7^7 / (D_7 x Z_2) audit right here using all7, uniq_a, a_sizes!
    print("\n=== 2. FULL C_7^7 / (D_7 x Z_2) EXACT ORBIT AUDIT ===", flush=True)
    rep_pts = all7[uniq_a]
    indep_full = np.ones(len(uniq_a), dtype=np.bool_)
    for s in range(7):
        for rev in (False, True):
            for sgn in (1, -1):
                if s == 0 and (not rev) and sgn == 1: continue
                img = np.roll(rep_pts, -s, axis=1)
                if rev: img = img[:, ::-1]
                if sgn == -1: img = (-img) % 7
                linf = np.minimum((img - rep_pts) % 7, (rep_pts - img) % 7).max(axis=1)
                indep_full &= (linf != 1)
    v_full = np.nonzero(indep_full)[0]
    w_full = a_sizes[v_full]
    wh_full = {int(k): int(v) for k, v in sorted(Counter(w_full.tolist()).items())}
    print(f"  Full C_7^7 / (D_7 x Z_2): total_orbs={len(uniq_a):,}, indep_orbs={len(v_full):,}, w_hist={wh_full}", flush=True)
    with open(os.path.join(feed_dir, "c7_7_D7xZ2_full_orbits.meta.json"), "w") as f:
        json.dump({"name": "c7_7_D7xZ2_full", "d": 7, "order": 28, "n_tot_orbs": int(len(uniq_a)),
                   "n_indep_orbs": int(len(v_full)), "w_hist": wh_full,
                   "weights": w_full.tolist(), "rep_x": rep_pts[v_full].tolist()}, f)
    out["full_c7_7_D7xZ2"] = {"n_tot_orbs": int(len(uniq_a)), "n_indep_orbs": int(len(v_full)), "w_hist": wh_full}

    # Screen ALL 1,029 invertible palindromic 7x7 circulants by exact avg_deg, then sample across FULL spectrum!
    print("\n=== 3. FULL-SPECTRUM PALINDROMIC 5^7 CIRCULANT LP CHAMPION HUNT ===", flush=True)
    pal_rows, seen_p = [], set()
    for a0, a1, a2, a3 in product(range(7), repeat=4):
        if (a0 + 2 * (a1 + a2 + a3)) % 7 == 0: continue
        r = (a0, a1, a2, a3, a3, a2, a1)
        can = min(r, tuple((-x) % 7 for x in r))
        if can not in seen_p: seen_p.add(can); pal_rows.append(can)
    pal_arr = np.array(pal_rows, dtype=np.int64)
    pal_scores = []
    for s in range(0, len(pal_arr), 128):
        e = min(s + 128, len(pal_arr))
        As = pal_arr[s:e][:, IDX_CIRC7]
        Adt = np.einsum('bij,dj->bid', As, DELTAS7) % 7
        d2 = np.prod(F5[Adt], axis=1).sum(axis=1)
        for bi in range(e - s):
            pal_scores.append((int(d2[bi]), tuple(int(z) for z in pal_arr[s + bi])))
    pal_scores.sort()
    print(f"  Palindromic 5^7 avg_deg range: min={pal_scores[0][0]/78125:.2f} .. median={pal_scores[len(pal_scores)//2][0]/78125:.2f} .. max={pal_scores[-1][0]/78125:.2f}", flush=True)

    # Sample 18 diverse rows across quantiles + full-weight (no zeros) palindromic rows!
    fw_idxs = [i for i, (_, r) in enumerate(pal_scores) if 0 not in r]
    fw_picks = [fw_idxs[0], fw_idxs[len(fw_idxs)//4], fw_idxs[len(fw_idxs)//2], fw_idxs[3*len(fw_idxs)//4], fw_idxs[-1]]
    picks_idx = sorted(set(
        [0, 10, 50, 150, 300, 500, 700, 850, 950, 1000, 1020, 1028] + fw_picks
    ))
    pal_lp = []
    for pi in picks_idx:
        d2, row = pal_scores[pi]
        lpu, n_clq, dt = eval_pal_d7z2_lp(row, d7_anchor_reps, orb_cache)
        ad = d2 / 78125.0
        print(f"    [rank {pi:4d}/1029 {row}] box_deg={ad:6.2f}, clqs={n_clq:5d} -> EXACT LP_UB = {lpu:7.2f} (LP^(1/7) = {lpu**(1/7):.5f}) [{dt:.1f}s]", flush=True)
        pal_lp.append({"rank_deg": pi, "row": list(row), "box_deg": round(ad, 2), "lp_ub": round(lpu, 4), "root7": round(lpu**(1/7), 5)})
    pal_lp.sort(key=lambda d: d["lp_ub"], reverse=True)
    out["pal_spectrum_lp"] = pal_lp

    # Export #0 & #1 highest-LP palindromic champions as D7Z2 (~2.5k), Z7Z2 (~5.5k), and Z7 (~11.1k)!
    print("\n=== 4. EXPORTING HIGHEST-LP d=7 CIRCULANT 5^7 QUOTIENT FEEDS ===", flush=True)
    exp7 = []
    # Pick #0 overall highest LP AND highest LP with box_deg <= 250 (sweet spot of sparsity + LP >> 4,400!)
    best_hi = pal_lp[0]
    sweet_cands = [x for x in pal_lp if x["box_deg"] <= 260.0 and x["lp_ub"] >= 4200.0]
    best_sweet = sweet_cands[0] if sweet_cands else pal_lp[1]
    to_export = [best_hi] if best_sweet["row"] == best_hi["row"] else [best_hi, best_sweet]
    for rec in to_export:
        row = tuple(rec["row"])
        tag_r = "".join(map(str, row))
        for sm in ("D7Z2", "Z7Z2", "Z7"):
            exp7.append(build_and_export_quotient(row, sm, orb_cache, rec["lp_ub"], feed_dir, f"c7_7_W57_{sm}_{tag_r}"))
    out["exported_d7_circ"] = exp7

    # Export W_L ⊠ W_{5555} & W_L ⊠ W_{5566} compact specs!
    print("\n=== 5. EXPORTING W_L ⊠ W_{5555} (78,125v) & W_L ⊠ W_{5566} (112,500v) SPECS ===", flush=True)
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    W_L = [list(p) for p in product(range(7), repeat=3) if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 < 5 for r in range(3))]
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json") as f:
        p108 = [tuple(p) for p in json.load(f)["vertices"]]
    n4 = [(0, 3, 1, 1), (1, 0, 1, 4), (1, 6, 3, 0), (3, 6, 6, 1)]
    k5, k6 = [], []
    for nv in n4:
        h = Counter(sum(nv[k]*p[k] for k in range(4)) % 7 for p in p108)
        b2 = min(range(7), key=lambda r: h[r] + h[(r+1)%7])
        k5.append({r for r in range(7) if r not in (b2, (b2+1)%7)})
        b1 = min(range(7), key=lambda r: h[r])
        k6.append({r for r in range(7) if r != b1})
    W_5555 = [list(p) for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in k5[i] for i in range(4))]
    W_5566 = [list(p) for p in product(range(7), repeat=4) if all(sum(n4[i][k]*p[k] for k in range(4)) % 7 in (k5[i] if i < 2 else k6[i]) for i in range(4))]
    for tag, VB, lpB in [
        ("c7_7_WL_x_W5555_78125v", W_5555, 108.9600),
        ("c7_7_WL_x_W5566_112500v", W_5566, 116.0379),
    ]:
        with open(os.path.join(feed_dir, f"{tag}.meta.json"), "w") as f:
            json.dump({"name": tag, "d": 7, "nA": len(W_L), "nB": len(VB), "n_vertices": len(W_L)*len(VB),
                       "lp_ub_product": round(34.50 * lpB, 2), "V_A": W_L, "V_B": VB}, f)
        print(f"  Exported {tag}.meta.json: N={len(W_L)*len(VB):,}, product LP_UB={34.50*lpB:.2f}", flush=True)

    out_p = os.path.join(s23_dir, "wb_s23_wave1b_d7_fast.json")
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 1B-FAST in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
