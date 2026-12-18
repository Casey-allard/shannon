#!/usr/bin/env python3
"""
Stage 22 Cycle 1 — Wedge B:
d = 6 Full-Rank Sheared 5^6 (15,625v) & Circulant Z_6-Quotient (2,605-orbit) Waveguide Box Forge!
Targets:
  1. Scan ALL {-3,-2,-1,0,1,2,3}^6 hyperplane normals (up to scaling) on:
     - decoded_coset_d6_k1_M1092.txt (genuine non-product 1,092-IS!)
     - seed_d6_1109.txt (record 1,109-IS!)
     Find lowest-leak rank-6 mod-7 matrices A_6 compressing C_7^6 (117,649v, deg 728) -> W_555555 (15,625v = 13.3%, deg ~70)!
  2. Exhaustively scan ALL Z_6-invariant circulant 6x6 invertible mod-7 matrices A_6 via exact mod-7 overlap formula:
       2|E(W_A(5^6))| = sum_{dt in {-1,0,1}^6 \ {0}} prod_{k=0}^5 f_5((A dt)_k mod 7)
     Find the GLOBALLY SPARSEST Z_6-invariant 5^6 = 15,625v sheared waveguide boxes & build their exact ~2,605-orbit
     Z_6-quotients (which fit inside MAX_N=8192 GPU forge AND allow 1,110 = 185*6 == 0 mod 6!)
  3. Launch multi-threaded C++ Superfluid Tabu directly on:
     - W_d6_1092_555555 (15,625v, seeded from 1,092) climbing 1,092 -> 1,110!
     - W_d6_1109_555555 (15,625v, seeded from 1,109) attacking 1,110!
     - Top sparsest Z_6-invariant circulant 5^6 quotients (~2,605 orbs, attacking >= 185*6 = 1,110!)
  4. Export best <= 8,192v d=6 sheared-box quotients (.qgraph + .meta.json) for @wave27-gpu-forge!
"""
import json
import os
import subprocess
import time
from collections import Counter
from itertools import product
import numpy as np


def rank_mod7(rows):
    A = np.array(rows, dtype=int) % 7
    r, c = A.shape
    rk = 0
    for col in range(c):
        piv = None
        for i in range(rk, r):
            if A[i, col] != 0:
                piv = i; break
        if piv is None:
            continue
        A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, col]), -1, 7)
        A[rk] = (A[rk] * inv) % 7
        for i in range(r):
            if i != rk and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[rk]) % 7
        rk += 1
    return rk


def scan_normals_d6(pts, label):
    """Vectorized scan of all canonical normals in Z_7^6 (first nonzero = 1): 19,608 normals!"""
    P = np.array(pts, dtype=np.int32)  # (M, 6)
    # Generate all 19,608 projective points in PG(5, 7)
    normals = []
    for k in range(6):
        prefix = (0,) * k + (1,)
        for tail in product(range(7), repeat=5 - k):
            normals.append(prefix + tail)
    Nmat = np.array(normals, dtype=np.int32)  # (19608, 6)
    # Process in chunks of 2048 normals!
    best_leaks = np.full(len(normals), 999999, dtype=np.int32)
    best_b2 = np.zeros(len(normals), dtype=np.int32)
    for s in range(0, len(normals), 2048):
        e = min(s + 2048, len(normals))
        sub = Nmat[s:e]  # (B, 6)
        proj = (sub @ P.T) % 7  # (B, M)
        # Count residues 0..6 per row
        cnts = np.zeros((e - s, 7), dtype=np.int32)
        for r in range(7):
            cnts[:, r] = (proj == r).sum(axis=1)
        pair_sums = cnts + np.roll(cnts, -1, axis=1)  # pair (r, r+1 mod 7)
        b2 = np.argmin(pair_sums, axis=1)
        lk = pair_sums[np.arange(e - s), b2]
        best_leaks[s:e] = lk
        best_b2[s:e] = b2
    order = np.argsort(best_leaks)
    print(f"  [{label}] Scanned {len(normals)} projective normals in PG(5,7): "
          f"top-10 leaks = {best_leaks[order[:10]].tolist()}", flush=True)
    # Greedily select rank-6 linearly independent normals!
    chosen = []
    for idx in order:
        nvec = normals[idx]
        cand = [x[1] for x in chosen] + [nvec]
        if rank_mod7(cand) == len(cand):
            b2 = int(best_b2[idx])
            keep = tuple(sorted(r for r in range(7) if r not in (b2, (b2 + 1) % 7)))
            chosen.append((int(best_leaks[idx]), nvec, keep))
            if len(chosen) == 6:
                break
    for i, (lk, nv, kp) in enumerate(chosen):
        print(f"    n_{i}={nv} leak={lk} keep={kp}", flush=True)
    return chosen


def build_box_d6_graph(chosen, pts_seed, tmp_dir, tag):
    """Build exact 5^6 = 15,625v sheared waveguide box W_A(5^6) directly in y = A x coords!"""
    A = np.array([x[1] for x in chosen], dtype=np.int64) % 7
    keeps = [x[2] for x in chosen]
    # Compute A^{-1} mod 7 via Gaussian elimination!
    aug = np.hstack([A.copy(), np.eye(6, dtype=np.int64)]) % 7
    for c in range(6):
        piv = next(r for r in range(c, 6) if aug[r, c] != 0)
        aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), -1, 7)
        aug[c] = (aug[c] * inv) % 7
        for r in range(6):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    Ainv = aug[:, 6:] % 7
    assert np.array_equal((A @ Ainv) % 7, np.eye(6, dtype=np.int64))

    # Map each keep tuple to shift s_k so keep_k = {s_k + 0..4 mod 7}
    # Since keep_k omits (b2, b2+1), s_k = (b2 + 2) mod 7!
    shifts = []
    for kp in keeps:
        kset = set(kp)
        s_k = next(s for s in range(7) if all((s + t) % 7 in kset for t in range(5)))
        shifts.append(s_k)
    shifts = np.array(shifts, dtype=np.int64)

    # Difference vectors in y-space: dy = A * dt mod 7 for dt in {-1,0,1}^6 \ {0} (728 deltas)
    deltas6 = np.array([dt for dt in product((-1, 0, 1), repeat=6) if any(dt)], dtype=np.int64)
    Adt = (deltas6 @ A.T) % 7  # (728, 6)

    # Build vertices y in {0..4}^6 (15,625 vertices) where actual y_orig = (y + shifts) mod 7, x = Ainv @ y_orig mod 7!
    Y6 = np.array(list(product(range(5), repeat=6)), dtype=np.int64)  # (15625, 6)
    p5 = np.array([3125, 625, 125, 25, 5, 1], dtype=np.int64)

    # Fast vectorized edge generation!
    # Wait: dy has entries in 0..6. For y in {0..4}, (y + dy) % 7 in {0..4}!
    edges_u = []
    edges_v = []
    for r in range(len(Adt)):
        dy = Adt[r]
        Z = (Y6 + dy[None, :]) % 7
        ok = np.all(Z < 5, axis=1)
        u_ids = np.nonzero(ok)[0]
        v_ids = (Z[ok] @ p5)
        mask = v_ids > u_ids
        edges_u.append(u_ids[mask])
        edges_v.append(v_ids[mask])
    eu = np.concatenate(edges_u)
    ev = np.concatenate(edges_v)
    n_v = 15625
    n_e = len(eu)
    avg_d = 2.0 * n_e / n_v

    # Map pts_seed into Y6 indices!
    seed_ids = []
    for p in pts_seed:
        y_orig = (A @ np.array(p, dtype=np.int64)) % 7
        y_sh = (y_orig - shifts) % 7
        if np.all(y_sh < 5):
            seed_ids.append(int(y_sh @ p5))

    print(f"  [{tag}] Built W_5^6: N={n_v}, |E|={n_e}, avg_deg={avg_d:.3f} (vs 728 in C_7^6 = {728/avg_d:.1f}x sparser!), "
          f"captures {len(seed_ids)}/{len(pts_seed)} of seed!", flush=True)

    gp = os.path.join(tmp_dir, f"{tag}.g")
    with open(gp, "w") as f:
        f.write(f"{n_v} {n_e}\n")
        for u, v in zip(eu.tolist(), ev.tolist()):
            f.write(f"{u} {v}\n")
    sp = os.path.join(tmp_dir, f"{tag}_seed.txt")
    with open(sp, "w") as f:
        for u in seed_ids:
            f.write(f"{u}\n")
    return gp, sp, A, Ainv, shifts, len(seed_ids), avg_d


def y_to_x(y_id, Ainv, shifts):
    y = []
    tmp = y_id
    for _ in range(6):
        y.append(tmp % 5)
        tmp //= 5
    y = np.array(y[::-1], dtype=np.int64)
    y_orig = (y + shifts) % 7
    x = (Ainv @ y_orig) % 7
    return tuple(int(v) for v in x)


def verify_c7_6(pts):
    pset = set(pts)
    assert len(pset) == len(pts)
    deltas = [dt for dt in product((-1, 0, 1), repeat=6) if any(dt)]
    for p in pts:
        for dt in deltas:
            q = tuple((p[k] + dt[k]) % 7 for k in range(6))
            if q in pset:
                return False
    return True


def main():
    t0 = time.time()
    tmp_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/.tmp_work_wb"
    os.makedirs(tmp_dir, exist_ok=True)
    feed_dir = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds"
    os.makedirs(feed_dir, exist_ok=True)
    sf_bin = os.path.join(tmp_dir, "sf_graph")

    # =========================================================================
    # PART 1: Scan PG(5,7) Normals on 1,092 (non-product) & 1,109 (record)!
    # =========================================================================
    print("=== PART 1: Exhaustive PG(5,7) 5/7-Waveguide Normal Scan on d=6 Crystals ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k1_M1092.txt") as f:
        pts1092 = [tuple(map(int, line.split())) for line in f if line.strip()]
    with open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt") as f:
        pts1109 = [tuple(map(int, line.split())) for line in f if line.strip()]

    ch1092 = scan_normals_d6(pts1092, "nonprod_1092")
    ch1109 = scan_normals_d6(pts1109, "record_1109")

    # =========================================================================
    # PART 2: Exhaustive Scan of ALL Z_6-Invariant Circulant 5^6=15,625v Boxes!
    # =========================================================================
    print("\n=== PART 2: Exhaustive Scan of ALL Z_6-Invariant Circulant 5^6=15,625v Sheared Boxes ===", flush=True)
    f5 = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
    deltas6 = np.array([dt for dt in product((-1, 0, 1), repeat=6) if any(dt)], dtype=np.int64)  # (728, 6)

    # Canonicalize rows in Z_7^6 under cyclic shifts (6) & negation (2) -> ~9,800 rows!
    seen = set()
    crows = []
    for a in product(range(7), repeat=6):
        if not any(a):
            continue
        cands = []
        for s in range(6):
            sh = tuple(a[(k + s) % 6] for k in range(6))
            cands.append(sh)
            cands.append(tuple((-x) % 7 for x in sh))
        can = min(cands)
        if can not in seen:
            seen.add(can)
            crows.append(can)
    print(f"  Canonical circulant rows mod 7: {len(crows)} (filtering invertible mod 7 via eigenvalues x^6-1 = prod(x-r)...)", flush=True)
    # ULTRA-FAST EXACT INVERTIBILITY MOD 7!
    # A 6x6 circulant matrix with row (a_0..a_5) is invertible over F_7 IFF
    #   P(r) = sum_{k=0}^5 a_k r^k != 0 (mod 7) for ALL r in {1, 2, 3, 4, 5, 6}!!
    # Because x^6 - 1 splits COMPLETELY into linear factors over F_7!!
    R_mat = np.array([[pow(r, k, 7) for k in range(6)] for r in range(1, 7)], dtype=np.int64)  # (6, 6)
    C_arr = np.array(crows, dtype=np.int64)  # (N, 6)
    evals = (C_arr @ R_mat.T) % 7  # (N, 6)
    inv_mask = np.all(evals != 0, axis=1)
    inv_rows = C_arr[inv_mask]
    print(f"  Exact invertible circulant 6x6 classes over F_7: {len(inv_rows)} (computed in {time.time()-t0:.2f}s!)", flush=True)

    # Compute exact edge count 2|E| for ALL invertible circulant 5^6 boxes!
    # Wait: for a circulant row a, (A dt)_i = sum_j a_{(j-i)%6} dt_j.
    # For speed, compute batch of 256 circulant matrices at once? Wait: 728 * 6 is tiny!
    # Even faster: loop over inv_rows (only ~4000 rows * 728 -> ~0.5s in NumPy!)
    # Actually we can vectorize chunks of 128 rows: (128, 6, 6) @ (6, 728)!
    circ6_scores = []
    # Precompute permutation indices for circulant matrix from row
    idx_circ = np.array([[(j - i) % 6 for j in range(6)] for i in range(6)], dtype=np.int64)  # (6, 6)
    for s in range(0, len(inv_rows), 256):
        e = min(s + 256, len(inv_rows))
        batch = inv_rows[s:e]  # (B, 6)
        As = batch[:, idx_circ]  # (B, 6, 6)
        # Adt: (B, 6, 728) = einsum('bij,dj->bid', As, deltas6) % 7
        Adt = np.einsum('bij,dj->bid', As, deltas6) % 7
        prods = np.prod(f5[Adt], axis=1)  # (B, 728)
        deg2s = prods.sum(axis=1)  # (B,)
        for bi in range(e - s):
            circ6_scores.append((int(deg2s[bi]), tuple(int(v) for v in batch[bi])))
    circ6_scores.sort()
    print(f"  GLOBAL SPARSEST Z_6-invariant circulant 5^6=15,625v boxes (vs 728 deg in C_7^6):", flush=True)
    for idx_r, (d2, row) in enumerate(circ6_scores[:10]):
        print(f"    #{idx_r}: circ{row} -> |E|={d2//2:,}, avg_deg={d2/15625.0:.4f} ({728/(d2/15625.0):.2f}x sparser!)", flush=True)

    # Build the EXACT Z_6-quotient (~2,605 orbits!) of the TOP 2 distinct sparsest circulant 5^6 boxes
    # AND export them to waveguide_box_feeds/ for @wave27-gpu-forge!
    # Wait: in y-space, cyclic shift sigma(x)_k = x_{(k+1)%6} corresponds to cyclic shift of y = A x (since A is circulant!)!
    # And {0..4}^6 is STRICTLY invariant under cyclic shift of y!
    # Orbit count = (5^6 + 5^3 + 2*5^2 + 2*5) / 6 = (15625 + 125 + 50 + 10) / 6 = 2,635 orbits!
    # Wait: orbits of size 6 (weight 6), 3 (weight 3), 2 (weight 2), 1 (weight 1)!
    # A vertex orbit O is independent iff NO internal edge; two orbits O_1, O_2 adjacent iff ANY edge between them!
    print("\n=== PART 3: Export Top Sparsest Z_6-Quotients of Circulant 5^6 Boxes (2,635 orbs -> GPU!) ===", flush=True)
    Y6_tuples = list(product(range(5), repeat=6))
    y_to_oid = {}
    orbs = []
    for y in Y6_tuples:
        if y in y_to_oid:
            continue
        oid = len(orbs)
        orb = []
        cur = y
        for _ in range(6):
            if cur not in y_to_oid:
                y_to_oid[cur] = oid
                orb.append(cur)
            cur = cur[1:] + cur[:1]
        orbs.append(orb)
    print(f"  Z_6 orbits on {{0..4}}^6: {len(orbs)} (weight hist={dict(sorted(Counter(len(o) for o in orbs).items()))})", flush=True)

    exported_circ6 = []
    seen_d2 = set()
    for d2, row in circ6_scores:
        if d2 in seen_d2:
            continue
        seen_d2.add(d2)
        A = np.array([[row[(j - i) % 6] for j in range(6)] for i in range(6)], dtype=np.int64)
        # Invert A mod 7
        aug = np.hstack([A.copy(), np.eye(6, dtype=np.int64)]) % 7
        for c in range(6):
            piv = next(r for r in range(c, 6) if aug[r, c] != 0)
            aug[[c, piv]] = aug[[piv, c]]
            inv = pow(int(aug[c, c]), -1, 7)
            aug[c] = (aug[c] * inv) % 7
            for r in range(6):
                if r != c and aug[r, c] != 0:
                    aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
        Ainv = aug[:, 6:] % 7

        Adt_set = {tuple(int(v) for v in r) for r in (deltas6 @ A.T) % 7}
        # Find independent orbits & quotient edges!
        valid_oids = []
        oid_map = {}
        for oid, orb in enumerate(orbs):
            # Independent iff for y0 = orb[0], no other y in orb has y - y0 in Adt_set
            y0 = orb[0]
            ok = True
            for y1 in orb[1:]:
                diff = tuple((y1[k] - y0[k]) % 7 for k in range(6))
                if diff in Adt_set:
                    ok = False; break
            if ok:
                oid_map[oid] = len(valid_oids)
                valid_oids.append(oid)
        q_n = len(valid_oids)
        q_w = [len(orbs[oid]) for oid in valid_oids]
        q_adj = [set() for _ in range(q_n)]
        for qi, oid in enumerate(valid_oids):
            y0 = orbs[oid][0]
            for dy in Adt_set:
                z = tuple((y0[k] + dy[k]) % 7 for k in range(6))
                if all(c < 5 for c in z):
                    qj = oid_map.get(y_to_oid[z])
                    if qj is not None and qj != qi:
                        q_adj[qi].add(qj)
                        q_adj[qj].add(qi)
        q_edges = [(u, v) for u in range(q_n) for v in q_adj[u] if u < v]
        q_avg_d = 2.0 * len(q_edges) / q_n
        tag = f"c7_6_Z6_circ_{''.join(map(str, row))}_{q_n}v"
        qp = os.path.join(feed_dir, f"{tag}.qgraph")
        mp = os.path.join(feed_dir, f"{tag}.meta.json")
        with open(qp, "w") as f:
            f.write(f"{q_n} {len(q_edges)}\n")
            f.write(" ".join(map(str, q_w)) + "\n")
            for u, v in q_edges:
                f.write(f"{u} {v}\n")
        # Save orbit x-coords in meta!
        orb_x = []
        for oid in valid_oids:
            xs = [tuple(int(v) for v in (Ainv @ np.array(y, dtype=np.int64)) % 7) for y in orbs[oid]]
            orb_x.append([list(x) for x in xs])
        with open(mp, "w") as f:
            json.dump({"name": tag, "d": 6, "circ_row": list(row), "A": A.tolist(), "Ainv": Ainv.tolist(),
                       "box_avg_deg": round(d2 / 15625.0, 4), "n_orbs": q_n, "n_edges": len(q_edges),
                       "q_avg_deg": round(q_avg_d, 3), "weights": q_w, "orbits_x": orb_x}, f)
        print(f"  Exported {tag}: q_n={q_n} (w_hist={dict(sorted(Counter(q_w).items()))}), "
              f"|E|={len(q_edges):,}, q_avg_deg={q_avg_d:.2f}", flush=True)
        # Quick 8s cold CPU Superfluid Tabu test on unweighted weight-6 subgraph (target >= 185 => 1,110 > 1,109!)
        w6_ids = [qi for qi in range(q_n) if q_w[qi] == 6]
        w6_map = {qi: i for i, qi in enumerate(w6_ids)}
        w6_e = [(w6_map[u], w6_map[v]) for u, v in q_edges if u in w6_map and v in w6_map]
        gp6 = os.path.join(tmp_dir, f"{tag}_w6.g")
        with open(gp6, "w") as f:
            f.write(f"{len(w6_ids)} {len(w6_e)}\n")
            for u, v in w6_e:
                f.write(f"{u} {v}\n")
        for M6 in [180, 185]:
            op6 = os.path.join(tmp_dir, f"{tag}_M{M6}.out")
            r6 = subprocess.run([sf_bin, gp6, "NONE", op6, str(M6), "8", "8000"],
                                capture_output=True, text=True, check=True)
            print(f"    [CPU Z6-circ {row} COLD M={M6} (-> {M6*6}v)] " + r6.stdout.strip(), flush=True)
            if M6 >= 185 and "min_E=0" in r6.stdout:
                print(f"  *** WORLD RECORD d=6 >= {M6*6} FOUND IN Z6 CIRCULANT BOX {row}!! ***", flush=True)
        exported_circ6.append({"tag": tag, "row": list(row), "box_avg_deg": round(d2 / 15625.0, 4),
                               "q_n": q_n, "q_edges": len(q_edges), "q_avg_deg": round(q_avg_d, 3)})
        if len(seen_d2) >= 2:
            break

    # =========================================================================
    # PART 4: Build & Hammer W_d6_1092_555555 & W_d6_1109_555555 (15,625v)!!
    # =========================================================================
    print("\n=== PART 4: Full 15,625v Sheared 5^6 Waveguide Box Strike (1,092 -> 1,110 & 1,109 -> 1,110) ===", flush=True)
    for tag, ch, pts_seed, targets in [
        ("W_d6_1092_555555", ch1092, pts1092, [1092, 1095, 1100, 1110]),
        ("W_d6_1109_555555", ch1109, pts1109, [1109, 1110]),
    ]:
        gp, sp, A, Ainv, shifts, cap, avg_d = build_box_d6_graph(ch, pts_seed, tmp_dir, tag)
        cur_seed = sp
        for tgt in targets:
            op = os.path.join(tmp_dir, f"{tag}_M{tgt}.out")
            r = subprocess.run([sf_bin, gp, cur_seed, op, str(tgt), "12", "15000"],
                               capture_output=True, text=True, check=True)
            print(f"  [{tag} M={tgt}] " + r.stdout.strip(), flush=True)
            with open(op) as f:
                me = int(f.readline().strip())
                sol = [int(line.strip()) for line in f if line.strip()]
            if me == 0:
                pts_sol = [y_to_x(u, Ainv, shifts) for u in sol]
                assert len(pts_sol) == tgt and verify_c7_6(pts_sol)
                cur_seed = os.path.join(tmp_dir, f"{tag}_seed_{tgt}.txt")
                with open(cur_seed, "w") as f:
                    for u in sol:
                        f.write(f"{u}\n")
                if tgt >= 1093:
                    wp = f"/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_{tag}_M{tgt}v.txt"
                    with open(wp, "w") as wf:
                        for p in sorted(pts_sol):
                            wf.write(" ".join(map(str, p)) + "\n")
                    print(f"    SAVED VERIFIED {tgt}-IS -> {wp}", flush=True)
                if tgt >= 1110:
                    print(f"  *** PRIMAL WORLD RECORD alpha(C_7^6) >= {tgt} CERTIFIED!! ***", flush=True)
            else:
                break

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wb_s22_d6_sheared_box_forge.json"
    with open(out_p, "w") as f:
        json.dump({
            "ch1092": [(lk, list(nv), list(kp)) for lk, nv, kp in ch1092],
            "ch1109": [(lk, list(nv), list(kp)) for lk, nv, kp in ch1109],
            "top10_circ6": [{"row": list(r), "avg_deg": round(d2 / 15625.0, 4)} for d2, r in circ6_scores[:10]],
            "exported_circ6": exported_circ6,
            "elapsed_sec": round(time.time() - t0, 2),
        }, f, indent=2)
    print(f"\nDONE in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
