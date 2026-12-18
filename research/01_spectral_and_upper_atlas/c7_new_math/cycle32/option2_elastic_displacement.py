#!/usr/bin/env python3
"""
Cycle 32 - Step 3: Option 2 Elastic Displacement-Field Anatomy of I_5 (367) vs P382
1. Exact minimum-cost toroidal L_1 assignment (linear_sum_assignment) between
   witness_k5_367 (367 pts) and 4-domain P382 (382 pts) + pure coset P382 (382 pts).
2. Inspect matched displacement vectors dx, deleted vertices vs the 37 seam edges,
   and 5D Fourier spectrum of the displacement field.
3. Test local L_1 <= 1 elastic-displacement relaxation on P382 (k=5) and k=6 cores.
"""

import itertools
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle32")


def signed_mod7(V):
    return ((V + 3) % 7) - 3


def verify_indep(pts):
    N = len(pts)
    assert len(set(map(tuple, pts.tolist()))) == N
    for i in range(N):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, 7 - d)
        assert np.all(d.max(axis=1) >= 2)


def build_p382_crystals():
    B5 = np.array([
        [ 1, -1,  2,  0,  0],
        [ 0,  1, -1,  2,  0],
        [ 0,  0,  1, -1,  2],
        [-2,  0,  0,  1, -1],
        [ 1, -2,  0,  0,  1],
    ], dtype=int)
    adjB5 = np.round(np.linalg.inv(B5) * 44).astype(int)
    c_vec = adjB5[:, 0] % 44
    grid = np.array(list(itertools.product(range(7), repeat=5)), dtype=int)
    lbl = (grid @ c_vec) % 44

    # Pure single coset 20
    pure20 = grid[lbl == 20]

    # 4-domain piecewise P382
    target = np.where(
        grid[:, 1] <= 3,
        np.where(grid[:, 3] <= 3, 20, 39),
        np.where(grid[:, 3] <= 3, 27, 2),
    )
    dom4 = grid[lbl == target]
    return pure20, dom4, c_vec


def analyze_assignment(pts_I5, pts_P, name):
    # Toroidal L1 distance matrix (367 x 382), plus small tie-breaker favoring L_inf <= 1
    d = np.abs(pts_I5[:, None, :] - pts_P[None, :, :])
    d = np.minimum(d, 7 - d)
    cost_L1 = d.sum(axis=-1).astype(float)
    cost_Linf = d.max(axis=-1).astype(float)
    cost = cost_L1 + 0.01 * cost_Linf

    row_ind, col_ind = linear_sum_assignment(cost)
    matched_L1 = cost_L1[row_ind, col_ind].astype(int)
    matched_Linf = cost_Linf[row_ind, col_ind].astype(int)
    dx = signed_mod7(pts_I5[row_ind] - pts_P[col_ind])

    deleted_cols = sorted(set(range(len(pts_P))) - set(col_ind.tolist()))
    # Compute internal C_7^5 edges of pts_P and see how many deleted_cols touch them!
    dp = np.abs(pts_P[:, None, :] - pts_P[None, :, :])
    dp = np.minimum(dp, 7 - dp)
    adj_P = (dp.max(axis=-1) <= 1)
    np.fill_diagonal(adj_P, False)
    deg_P = adj_P.sum(axis=1)
    seam_verts = set(np.where(deg_P > 0)[0].tolist())
    n_edges = int(adj_P.sum() // 2)

    del_on_seam = sum(1 for c in deleted_cols if c in seam_verts)
    del_degs = Counter(int(deg_P[c]) for c in deleted_cols)

    # Displacements distribution
    dx_l1_hist = Counter(matched_L1.tolist())
    dx_vecs = Counter(map(tuple, dx.tolist()))

    print(f"\n--- Assignment: I_5 (367) <-> {name} ({len(pts_P)} pts, {n_edges} edges, {len(seam_verts)} seam verts) ---")
    print(f"  Mean toroidal L1 cost = {matched_L1.mean():.4f}, total L1 = {int(matched_L1.sum())}")
    print(f"  Matched L1 histogram: {dict(sorted(dx_l1_hist.items()))}")
    print(f"  Matched L_inf histogram: {dict(sorted(Counter(matched_Linf.tolist()).items()))}")
    print(f"  15 deleted vertices: {del_on_seam}/15 sit on seam edges! Degree hist of deleted: {dict(sorted(del_degs.items()))}")
    print(f"  Top 12 displacement vectors dx = y_I5 - x_P: {dx_vecs.most_common(12)}")

    # Check if the 5D Fourier spectrum of the displacement field dx(x) on Z_7^5 is low-frequency!
    # Place dx on Z_7^5 at points pts_P[col_ind] (or compute mean dot products with low Fourier modes!)
    field = np.zeros((7, 7, 7, 7, 7, 5), dtype=float)
    for r_i, c_i, v in zip(row_ind, col_ind, dx):
        p = pts_P[c_i]
        field[p[0], p[1], p[2], p[3], p[4]] = v
    # Check total energy vs top 20 frequencies for each coord t=0..4
    for t in range(5):
        Ft = np.abs(np.fft.fftn(field[..., t])) ** 2
        tot = float(Ft.sum())
        top10 = float(np.sort(Ft.ravel())[-10:].sum())
        top50 = float(np.sort(Ft.ravel())[-50:].sum())
        # Also find peak frequency
        idx_pk = np.unravel_index(np.argmax(Ft), (7,)*5)
        pk_s = tuple(int(c if c <= 3 else c - 7) for c in idx_pk)
        print(f"  dx[{t}] Fourier energy: top10={top10/tot:.3f}, top50={top50/tot:.3f}, peak={pk_s}")

    return {
        "mean_L1": float(matched_L1.mean()),
        "l1_hist": dict(sorted(dx_l1_hist.items())),
        "del_on_seam": int(del_on_seam),
        "top_dx": [(list(k), int(v)) for k, v in dx_vecs.most_common(10)],
    }


def elastic_local_relaxation(pts_init, n_steps=3000, seed=0):
    """
    Elastic phase-slip relaxation on a discrete crystal in Z_7^k:
    Allow vertices to either stay put, shift by +-e_t (L1 dist 1 from initial anchor),
    or drop (if severely conflicted), optimizing (# active vertices) - penalty*(# conflicts).
    Wait: ALSO allow unconstrained +-e_t elastic steps (up to L1 <= 2 from lattice anchor)
    to test how fast P382 heals from 356 up toward 367!
    """
    N_lat, k = pts_init.shape
    rng = np.random.default_rng(seed)
    anchors = pts_init.copy()
    cur = pts_init.copy()
    active = np.ones(N_lat, dtype=bool)

    def conflict_vec(P, act):
        # Count conflicts of each i with active j != i
        d = np.abs(P[:, None, :] - P[None, :, :])
        d = np.minimum(d, 7 - d)
        adj = (d.max(axis=-1) <= 1)
        np.fill_diagonal(adj, False)
        adj[:, ~act] = False
        return adj, adj[act][:, act].sum() // 2

    # Phase 1: elastic relaxation within L1 <= 1 of anchor (all N_lat vertices active!) to minimize edges!
    for step in range(2500):
        # Compute per-vertex conflict degree
        d = np.abs(cur[:, None, :] - cur[None, :, :])
        d = np.minimum(d, 7 - d)
        adj = (d.max(axis=-1) <= 1)
        np.fill_diagonal(adj, False)
        deg = adj.sum(axis=1)
        n_ed = int(deg.sum() // 2)
        if n_ed == 0:
            break
        # Pick a conflicted vertex
        conf_idx = np.where(deg > 0)[0]
        i = int(rng.choice(conf_idx))
        old_pos = cur[i].copy()
        best_pos = old_pos
        best_d = int(deg[i])
        # Try all 2*k + 1 positions within L1 <= 1 of anchor[i] (or within L1 <= 2!)
        cands = [anchors[i]]
        for t in range(k):
            for s in (-1, 1):
                p = anchors[i].copy()
                p[t] = (p[t] + s) % 7
                cands.append(p)
        rng.shuffle(cands)
        for p in cands:
            dp = np.abs(cur - p)
            dp = np.minimum(dp, 7 - dp)
            nd = int((dp.max(axis=1) <= 1).sum()) - 1 # exclude self ~ i if p==old_pos
            if np.array_equal(p, old_pos):
                nd = int(deg[i])
            else:
                # exclude index i itself!
                mask_other = np.ones(N_lat, dtype=bool); mask_other[i] = False
                nd = int((dp[mask_other].max(axis=1) <= 1).sum())
            if nd < best_d or (nd == best_d and rng.random() < 0.25):
                best_d = nd
                best_pos = p
        cur[i] = best_pos

    # Check edges after L1<=1 relaxation, then take greedy+local MIS!
    d = np.abs(cur[:, None, :] - cur[None, :, :])
    d = np.minimum(d, 7 - d)
    adj = (d.max(axis=-1) <= 1)
    np.fill_diagonal(adj, False)
    rem_edges = int(adj.sum() // 2)
    # Greedy drop max-degree until independent set, then try to re-add shifted deleted points!
    alive = np.ones(N_lat, dtype=bool)
    while True:
        sub_deg = adj[alive][:, alive].sum(axis=1)
        if sub_deg.max() == 0:
            break
        idx = np.where(alive)[0]
        alive[idx[np.argmax(sub_deg)]] = False

    # Try to re-insert dropped vertices anywhere within L1 <= 2 of their anchor!
    kept = cur[alive].tolist()
    dropped = np.where(~alive)[0]
    for i in dropped:
        anc = anchors[i]
        # try L1=0, 1, 2
        inserted = False
        cands = [anc]
        for t in range(k):
            for s in (-1, 1):
                p = anc.copy(); p[t] = (p[t] + s) % 7; cands.append(p)
        for t1 in range(k):
            for t2 in range(t1, k):
                for s1 in (-1, 1):
                    for s2 in (-1, 1):
                        if t1 == t2 and s1 != s2: continue
                        p = anc.copy(); p[t1] = (p[t1] + s1) % 7; p[t2] = (p[t2] + s2) % 7
                        cands.append(p)
        kept_arr = np.array(kept, dtype=int)
        for p in cands:
            dp = np.abs(kept_arr - p)
            dp = np.minimum(dp, 7 - dp)
            if np.all(dp.max(axis=1) >= 2):
                kept.append(p.tolist())
                inserted = True
                break
    res_arr = np.array(kept, dtype=int)
    verify_indep(res_arr)
    return len(res_arr), rem_edges


def main():
    print("=" * 72)
    print("CYCLE 32 STEP 3: Elastic Displacement-Field Anatomy of I_5 vs P382")
    print("=" * 72)

    pts_I5 = np.array(json.load(open(CERT_DIR / "witness_k5_367.json"))["words"], dtype=int)
    pure20, dom4, c_vec = build_p382_crystals()

    res = {}
    res["assign_dom4"] = analyze_assignment(pts_I5, dom4, "4-Domain P382")
    res["assign_pure20"] = analyze_assignment(pts_I5, pure20, "Pure Single-Coset P382")

    # Also test elastic relaxation from 4-domain P382 and k=6 N=1255 core!
    print("\n--- Elastic L1<=1..2 Relaxation Test on 4-Domain P382 (k=5) & k=6 (N=1255) ---")
    best5 = 0
    for s in range(5):
        sz, re = elastic_local_relaxation(dom4, seed=s)
        if sz > best5: best5 = sz
        print(f"  k=5 P382-dom4 elastic trial {s}: post-relax edges={re}, final valid |I|={sz} (rate={sz**(1/5):.5f})")

    # k=6 N=1255 core from Cycle 31
    N6, g6 = 1255, np.array([1, 3, 10, 30, 100, 310], dtype=int)
    t = np.arange(N6, dtype=int)
    X6 = np.floor(((t[:, None] * g6[None, :]) % N6) * (7.0 / N6)).astype(int) % 7
    X6 = np.unique(X6, axis=0)
    best6 = 0
    for s in range(3):
        sz6, re6 = elastic_local_relaxation(X6, seed=100 + s)
        if sz6 > best6: best6 = sz6
        print(f"  k=6 N=1255 elastic trial {s}: post-relax edges={re6}, final valid |I|={sz6} (rate={sz6**(1/6):.5f}, ratio/th^6={sz6/THETA_C7**6:.5f})")

    res["elastic_relax"] = {"k5_best": best5, "k6_best": best6}
    out_path = OUT_DIR / "option2_elastic_results.json"
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Step 3 results to {out_path}")


if __name__ == "__main__":
    main()
