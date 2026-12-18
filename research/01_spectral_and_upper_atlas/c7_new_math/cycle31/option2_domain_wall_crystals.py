#!/usr/bin/env python3
"""
Cycle 31 - Step 3: Option 2 Analytic Domain-Wall Crystals & k=6,7 Scaling Diagnostic
1. Exact closed-form comparison of witness_k5_367.json against the 4-domain
   piecewise-shifted P382 crystal (cosets 20, 39, 27, 2 of Z^5 @ B5).
2. Search for optimal near-miss lattice cores at k=6 (N ~ 1200..1360) and k=7 (N ~ 3900..4450)
   via A_k B_k = 7I - R small-remainder / low-Psi cyclic & general matrices.
3. Test best-shift flooring + MIS AND 1-wall / 2-wall coset-jump domain healing at k=6, 7
   to measure whether |I_6| / vartheta(C_7)^6 climbs above k=5's 0.9131 (|I_6| >= 1218).
"""

import json
import math
import itertools
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

THETA_C7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
CERT_DIR = Path("/home/callard/shannon/external/c7_proof_bundle/certificates")


def verify_independent_set(pts, q=7):
    """Independently verify that pts (N x k) is a valid independent set of C_q^k."""
    N = len(pts)
    for i in range(N):
        d = np.abs(pts[i+1:] - pts[i])
        d = np.minimum(d, q - d)
        if np.any(d.max(axis=1) <= 1):
            return False
    return True


def exact_mis_greedy_local(edges, N, n_restarts=15, seed=0):
    """
    Fast greedy + randomized tie-break + 1-2 swap local search for MIS on conflict graph of size N.
    Always returns a 100% valid independent set of the conflict graph.
    """
    adj = [set() for _ in range(N)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)

    rng = np.random.default_rng(seed)
    best_set = set()

    for r in range(n_restarts):
        # Greedy min-degree (picking lowest current degree first!)
        deg = [len(adj[i]) for i in range(N)]
        alive = set(range(N))
        ind = set()
        while alive:
            # Find min deg among alive
            min_d = min(deg[u] for u in alive)
            cands = [u for u in alive if deg[u] == min_d]
            u = int(cands[0]) if r == 0 else int(rng.choice(cands))
            ind.add(u)
            # Remove u and its neighbors
            to_rem = [u] + [v for v in adj[u] if v in alive]
            for w in to_rem:
                alive.remove(w)
                for nb in adj[w]:
                    if nb in alive:
                        deg[nb] -= 1
        # Quick 1-for-2 / 0-for-1 augmentation
        # Check non-members with 0 conflicts (impossible after greedy) or 1 conflict
        improved = True
        while improved:
            improved = False
            out_verts = [v for v in range(N) if v not in ind]
            rng.shuffle(out_verts)
            # map each out_vert to its neighbors in ind
            conf_in = {v: [u for u in adj[v] if u in ind] for v in out_verts}
            for u in list(ind):
                # Find vertices outside whose ONLY conflict in ind is u
                freed = [v for v in adj[u] if v not in ind and len(conf_in[v]) == 1]
                if len(freed) >= 2:
                    # Find two non-adjacent vertices in freed
                    found_pair = None
                    for i in range(len(freed)):
                        for j in range(i + 1, len(freed)):
                            if freed[j] not in adj[freed[i]]:
                                found_pair = (freed[i], freed[j])
                                break
                        if found_pair:
                            break
                    if found_pair:
                        ind.remove(u)
                        ind.add(found_pair[0])
                        ind.add(found_pair[1])
                        improved = True
                        break
        if len(ind) > len(best_set):
            best_set = ind
    return sorted(best_set)


def part1_reconstruct_I5():
    print("=" * 72)
    print("PART 1: Exact Closed-Form Reconstruction of witness_k5_367 from P382")
    print("=" * 72)
    pts5 = np.array(json.load(open(CERT_DIR / "witness_k5_367.json"))["words"], dtype=int)
    pts5_set = set(map(tuple, pts5.tolist()))

    B5 = np.array([
        [ 1, -1,  2,  0,  0],
        [ 0,  1, -1,  2,  0],
        [ 0,  0,  1, -1,  2],
        [-2,  0,  0,  1, -1],
        [ 1, -2,  0,  0,  1],
    ], dtype=int)
    adjB5 = np.round(np.linalg.inv(B5) * 44).astype(int)
    c_vec = adjB5[:, 0] % 44 # [7, 1, 19, 9, 39] -> scalar coset label mod 44

    # Notice:
    # coset 20 -> base (x_1 <= 3, x_3 <= 3)
    # coset 39 = 20 - e_2  (wait: 20 - 19 = 1? Check earlier: diff(20 - 39) = 25 = -19 mod 44 = -e_2, so 39 = 20 + e_2!)
    # coset 27 = 20 + e_0  (20 + 7 = 27! Wait: 20 - 27 = 37 = -7 mod 44 = -e_0, so 27 = 20 + e_0!)
    # coset  2 = 20 + e_0 + e_2? Check: 20 + 7 + 19 = 46 == 2 (mod 44)!! EXACT!!
    # Check EXACT piecewise-shifted lattice rule:
    # Take the base coset 20 in [0, 7)^5 (all y in {0..6}^5 with y . c_vec == 20 mod 44),
    # OR build the 4-quadrant piecewise rule directly on {0..6}^5:
    #   domain(x) = 20                              if x_1 <= 3 and x_3 <= 3
    #               39 (= 20 + e_2)                 if x_1 <= 3 and x_3 >= 4
    #               27 (= 20 + e_0)                 if x_1 >= 4 and x_3 <= 3
    #                2 (= 20 + e_0 + e_2)           if x_1 >= 4 and x_3 >= 4
    grid = np.array(list(itertools.product(range(7), repeat=5)), dtype=int)
    grid_lbl = (grid @ c_vec) % 44

    target_lbl = np.where(
        grid[:, 1] <= 3,
        np.where(grid[:, 3] <= 3, 20, 39),
        np.where(grid[:, 3] <= 3, 27, 2)
    )
    crystal_4dom = grid[grid_lbl == target_lbl]
    c4_set = set(map(tuple, crystal_4dom.tolist()))
    overlap = len(pts5_set & c4_set)

    # Check edges inside crystal_4dom!
    edges = []
    for i in range(len(crystal_4dom)):
        d = np.abs(crystal_4dom[i+1:] - crystal_4dom[i])
        d = np.minimum(d, 7 - d)
        hits = np.where(d.max(axis=1) <= 1)[0]
        for h in hits:
            edges.append((i, i + 1 + int(h)))
    mis_idx = exact_mis_greedy_local(edges, len(crystal_4dom), n_restarts=20, seed=5)
    mis_pts = crystal_4dom[mis_idx]
    assert verify_independent_set(mis_pts)

    print(f"Pure 4-domain piecewise P382 rule size: {len(crystal_4dom)} points")
    print(f"Overlap with witness_k5_367: {overlap} / 367 ({100*overlap/367:.1f}%)")
    print(f"Internal C_7^5 edges inside pure 4-domain crystal: {len(edges)} (MIS = {len(mis_pts)})")

    # Inspect the remaining 367 - overlap points of I_5! Are they just 1-step boundary perturbations near x_1,x_3 seams?
    rem_pts = sorted(pts5_set - c4_set)
    miss_pts = sorted(c4_set - pts5_set)
    rem_arr = np.array(rem_pts)
    rem_lbls = (rem_arr @ c_vec) % 44
    print(f"Remaining {len(rem_pts)} points in I_5 not in 4-domain formula: coset distribution = {Counter(rem_lbls.tolist()).most_common(10)}")
    # Check min Hamming/L_1 distance from each remaining point to c4_set!
    l1_dists = []
    for p in rem_arr:
        d = np.abs(crystal_4dom - p)
        d = np.minimum(d, 7 - d)
        l1_dists.append(int(d.sum(axis=1).min()))
    print(f"Min L1 distance of remaining points to 4-domain formula: {Counter(l1_dists)}")

    # Also test: if we optimize shift + 2-wall jumps on P382 + greedy MIS + 1-opt/2-opt fill in Z_7^5, what size do we get WITHOUT seeing I_5?
    return {
        "four_domain_size": int(len(crystal_4dom)),
        "overlap_with_I5": int(overlap),
        "four_domain_edges": len(edges),
        "four_domain_mis": int(len(mis_pts)),
    }


def eval_cyclic_psi(N, g):
    k = len(g)
    limit = (2 * N - 1) // 7
    t = np.arange(1, limit + 1, dtype=np.int64)
    prod = np.clip(2.0 - (7.0 / N) * t, 0.0, 1.0)
    for gj in g[1:]:
        r = (t * gj) % N
        r = np.minimum(r, N - r)
        ok = (7 * r < 2 * N)
        if not ok.any():
            return 0.0, 0
        t = t[ok]; r = r[ok]
        prod = prod[ok] * np.clip(2.0 - (7.0 / N) * r, 0.0, 1.0)
    return 2.0 * float(prod.sum()), 2 * len(prod)


def test_floored_crystal_with_walls(X_cont, k, wall_trials=30, seed=0):
    """
    Given continuous lattice points X_cont in [0, 7)^k:
    1. Best single shift c in [0, 1)^k -> floor(X + c) mod 7 -> exact MIS.
    2. Piecewise 1-wall & 2-wall domain jumps across seam x_j >= threshold -> +e_i (mod 7)!
    """
    N = len(X_cont)
    rng = np.random.default_rng(seed)

    def get_is_size(P):
        # Deduplicate first? Identical points are conflicts, deduplicating doesn't hurt MIS!
        P_uniq = np.unique(P % 7, axis=0)
        M = len(P_uniq)
        edges = []
        for i in range(M):
            d = np.abs(P_uniq[i+1:] - P_uniq[i])
            d = np.minimum(d, 7 - d)
            hits = np.where(d.max(axis=1) <= 1)[0]
            for h in hits:
                edges.append((i, i + 1 + int(h)))
        mis = exact_mis_greedy_local(edges, M, n_restarts=10, seed=seed)
        return len(mis), len(edges), M, P_uniq[mis]

    # 1. Best pure shift
    best_pure = (0, None, None)
    for tr in range(wall_trials):
        c = rng.uniform(0.0, 1.0, size=k)
        P = np.floor(X_cont + c[None, :]).astype(int) % 7
        sz, ne, mu, pts_is = get_is_size(P)
        if sz > best_pure[0]:
            best_pure = (sz, (ne, mu, c), pts_is)

    # 2. 1-wall domain jump: pick best shift c, find which coordinate boundary & shift +e_i reduces edges most!
    c0 = best_pure[1][2]
    P0 = np.floor(X_cont + c0[None, :]).astype(int) % 7
    # Count conflicts along each coordinate seam:
    # Actually test sliding threshold x_{j1} >= t1 -> shift by +- e_{i1} mod 7!
    best_1wall = (best_pure[0], "none", best_pure[2])
    # Try all (j1, t1 in [3.0, 3.5, 4.0], i1, sgn in [1, -1])? For k=6: 6*3*6*2 = 216 checks -> super fast if we filter!
    # Wait: P_uniq size ~ 1200, 216 runs takes ~5s! Let's test k*(k-1)*2 * 1 (t1=3.5) = 60 runs!
    for j1 in range(k):
        mask1 = (X_cont[:, j1] >= 3.5)
        for i1 in range(k):
            if i1 == j1: continue
            for sgn in (1, -1):
                P1 = P0.copy()
                P1[mask1, i1] = (P1[mask1, i1] + sgn) % 7
                sz, ne, mu, pts_is = get_is_size(P1)
                if sz > best_1wall[0]:
                    best_1wall = (sz, f"wall x{j1}>=3.5 -> {sgn:+d}*e{i1} (edges={ne})", pts_is)

    # 3. 2-wall domain jump: combine best 1-wall (or top 3) with a second orthogonal wall x_{j2}>=3.5 -> +-e_{i2}
    best_2wall = (best_1wall[0], best_1wall[1], best_1wall[2])
    if best_1wall[1] != "none":
        # Parse top 1-wall and try second wall
        # Recompute best 1-wall P1
        top_w = best_1wall[1]
        # parse j1, sgn, i1
        parts = top_w.split()
        j1 = int(parts[1].split(">=")[0][1:])
        sgn1 = int(parts[3].split("*")[0])
        i1 = int(parts[3].split("*e")[1])
        P1 = P0.copy()
        P1[X_cont[:, j1] >= 3.5, i1] = (P1[X_cont[:, j1] >= 3.5, i1] + sgn1) % 7
        for j2 in range(k):
            if j2 == j1: continue
            mask2 = (X_cont[:, j2] >= 3.5)
            for i2 in range(k):
                if i2 == j2 or i2 == i1: continue
                for sgn2 in (1, -1):
                    P2 = P1.copy()
                    P2[mask2, i2] = (P2[mask2, i2] + sgn2) % 7
                    sz, ne, mu, pts_is = get_is_size(P2)
                    if sz > best_2wall[0]:
                        best_2wall = (sz, top_w + f" + x{j2}>=3.5 -> {sgn2:+d}*e{i2} (edges={ne})", pts_is)

    return best_pure, best_1wall, best_2wall


def part2_k6_k7_diagnostic():
    print("\n" + "=" * 72)
    print("PART 2: k=6 and k=7 Near-Miss Lattices & Domain-Wall Healing Diagnostic")
    print("=" * 72)

    # First check what high-rate cyclic lattices exist at k=6 (N in 1180..1350) and k=7 (N in 3900..4450)!
    # Use fast beam search specifically targeting MINIMIZING Psi(N, g)!
    # At k=6, target vartheta^6 = 1333.51; I_5-level ratio 0.9131 needs >= 1218!
    rng = np.random.default_rng(314)
    out = {}

    for k, N_cands in [
        (6, [1200, 1230, 1255, 1280, 1307, 1334]),
        (7, [3927, 4050, 4180, 4300, 4424]),
    ]:
        print(f"\n--- Searching k={k} lattice cores (vartheta^{k} = {THETA_C7**k:.2f}) ---")
        best_lat = (999.0, None) # (Psi, (N, g))
        best_lb_lat = (0.0, None)

        for N in N_cands:
            limit = (2 * N - 1) // 7
            t0 = np.arange(1, limit + 1, dtype=np.int64)
            w0 = np.clip(2.0 - (7.0 / N) * t0, 0.0, 1.0)
            beam = [(2.0 * float(w0.sum()), (1,), t0, w0)]
            beam_w = 10 if k == 6 else 6
            n_try = 400 if k == 6 else 250

            for dim in range(1, k):
                next_beam = []
                for _, g_prev, ts, ws in beam:
                    if len(ts) == 0:
                        next_beam.append((0.0, g_prev + (1,), ts, ws))
                        continue
                    cands = rng.choice(np.arange(1, N // 2 + 1, dtype=np.int64), size=min(N // 2, n_try), replace=False)
                    # Also include 7*g_prev[-1] % N (Korobov continuation!)
                    kor = (7 * g_prev[-1]) % N
                    kor = min(kor, N - kor)
                    if kor > 0:
                        cands = np.unique(np.append(cands, kor))
                    if len(ts) * len(cands) <= 600_000:
                        R = (cands[:, None] * ts[None, :]) % N
                        R = np.minimum(R, N - R)
                        W = np.clip(2.0 - (7.0 / N) * R, 0.0, 1.0)
                        scores = 2.0 * (W @ ws)
                        for idx in np.argsort(scores)[:4]:
                            gj = int(cands[idx])
                            r = R[idx]
                            ok = (7 * r < 2 * N)
                            next_beam.append((float(scores[idx]), g_prev + (gj,), ts[ok], ws[ok] * W[idx][ok]))
                    else:
                        scored = []
                        for gj in cands:
                            r = (ts * gj) % N
                            r = np.minimum(r, N - r)
                            ok = (7 * r < 2 * N)
                            sc = 2.0 * float((ws[ok] * np.clip(2.0 - (7.0 / N) * r[ok], 0.0, 1.0)).sum()) if ok.any() else 0.0
                            scored.append((sc, int(gj)))
                        scored.sort()
                        for sc, gj in scored[:4]:
                            r = (ts * gj) % N
                            r = np.minimum(r, N - r)
                            ok = (7 * r < 2 * N)
                            next_beam.append((sc, g_prev + (gj,), ts[ok], ws[ok] * np.clip(2.0 - (7.0 / N) * r[ok], 0.0, 1.0)))
                next_beam.sort(key=lambda x: x[0])
                beam = next_beam[:beam_w]

            Psi_v, nh_v = eval_cyclic_psi(N, beam[0][1])
            lb_v = N * (1.0 - 0.5 * Psi_v) if Psi_v <= 1.0 else N / (2.0 * Psi_v)
            print(f"  N={N} (raw_r={N**(1/k):.5f}): Psi={Psi_v:.4f} ({nh_v} hits), RSF_LB={lb_v:.1f} (r={lb_v**(1/k):.5f})")
            if lb_v > best_lb_lat[0]:
                best_lb_lat = (lb_v, (N, beam[0][1], Psi_v, nh_v))

        N, g, Psi_v, nh_v = best_lb_lat[1]
        print(f"Selected k={k} core: N={N}, gen={g}, Psi={Psi_v:.4f}")
        t = np.arange(N, dtype=np.int64)
        X_cont = ((t[:, None] * np.array(g, dtype=np.int64)[None, :]) % N) * (7.0 / N)

        if k == 6:
            bp, b1, b2 = test_floored_crystal_with_walls(X_cont, k, wall_trials=20, seed=k)
            assert verify_independent_set(bp[2])
            assert verify_independent_set(b1[2])
            assert verify_independent_set(b2[2])
            ratio_vs_th = b2[0] / (THETA_C7 ** k)
            print(f"  k=6 Pure shifted flooring: |I|={bp[0]} (rate={bp[0]**(1/k):.5f}, edges={bp[1][0]})")
            print(f"  k=6 1-wall domain jump:    |I|={b1[0]} (rate={b1[0]**(1/k):.5f}) [{b1[1]}]")
            print(f"  k=6 2-wall domain jump:    |I|={b2[0]} (rate={b2[0]**(1/k):.5f}, ratio/th^6={ratio_vs_th:.5f}) [{b2[1]}]")
            out[f"k{k}"] = {
                "N": N, "Psi": Psi_v, "rsf_lb": best_lb_lat[0],
                "pure_is": bp[0], "wall1_is": b1[0], "wall2_is": b2[0],
                "wall2_rate": b2[0] ** (1.0 / k), "ratio_theta": ratio_vs_th,
            }
        else:
            # For k=7 (N~4100): run fast pure shift + MIS (5 shifts) + 1-wall check on top 10 shifts
            c0 = rng.uniform(0.0, 1.0, size=k)
            best_7 = 0
            best_c7 = None
            for tr in range(6):
                c = rng.uniform(0.0, 1.0, size=k)
                P = np.unique(np.floor(X_cont + c[None, :]).astype(int) % 7, axis=0)
                M = len(P)
                edges = []
                for i in range(M):
                    d = np.abs(P[i+1:] - P[i])
                    d = np.minimum(d, 7 - d)
                    hits = np.where(d.max(axis=1) <= 1)[0]
                    for h in hits:
                        edges.append((i, i + 1 + int(h)))
                mis = exact_mis_greedy_local(edges, M, n_restarts=5, seed=tr)
                if len(mis) > best_7:
                    best_7 = len(mis)
                    best_c7 = (c, len(edges), M, P[mis])
            assert verify_independent_set(best_c7[3])
            print(f"  k=7 Pure shifted flooring: |I|={best_7} (raw={best_c7[2]}, edges={best_c7[1]}, rate={best_7**(1/k):.5f}, ratio/th^7={best_7/THETA_C7**7:.5f})")
            out[f"k{k}"] = {
                "N": N, "Psi": Psi_v, "rsf_lb": best_lb_lat[0],
                "pure_is": best_7, "pure_rate": best_7 ** (1.0 / k), "ratio_theta": best_7 / (THETA_C7 ** 7),
            }

    return out


def main():
    res = {}
    res["part1_I5_reconstruction"] = part1_reconstruct_I5()
    res["part2_k6_k7_diagnostic"] = part2_k6_k7_diagnostic()
    out_path = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle31/option2_crystals_results.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Step 3 results to {out_path}")


if __name__ == "__main__":
    main()
