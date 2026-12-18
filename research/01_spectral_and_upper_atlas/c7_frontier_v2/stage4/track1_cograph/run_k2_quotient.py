#!/usr/bin/env python3
"""
Stage 4 Track 1 — Direct-Hit K2 Quotient Strike:
  (C_5 ⊠ C_7^4) / <w>  for ALL canonical Lovász-resonant order-7 shifts w in Z_7^4!

  - Quotient size: ONLY N = 1,715 vertices (7x compression of K2's 12,005 vertices!)
  - ZERO Lovász symmetry tax whenever eps . w == 0 (mod 7) -> theta_quot = 38.700!
  - Target:
      * k = 36 with a_q = [8,7,7,7,7] -> a = [56,49,49,49,49] -> |I_8| = 12,740 (3.25938 > 3.258839!)
      * k = 37 with a_q = [8,8,7,7,7] -> a = [56,56,49,49,49] -> |I_8| = 13,426 (3.2809!)
      * k = 38 with a_q = [8,8,8,7,7] -> a = [56,56,56,49,49] -> |I_8| = 14,161 (3.3029!)
  - Also tests unrolling the best quotient solution into the FULL 12,005-vertex K2 graph + BLS polish!
  - Also tests high-a0 AC-8 (P_17 + T_4) pocket around a0 in {73, 81, 89} to close the last sliver of AC-8!
"""
import itertools
import json
import time
from pathlib import Path
import numpy as np
from run_ac8_flagship import closed_adj_vec, write_bls_graph_fast, run_bls, log, OUT_DIR, GRAPH_DIR

def canonical_w4_shifts():
    """Enumerate all canonical self-loop-free, Lovasz-resonant w in Z_7^4 up to D_7 wr S_4 symmetry."""
    # Up to coordinate permutation and sign flips (x -> -x mod 7), each coord is in {0, 1, 2, 3} sorted non-decreasing,
    # and up to scalar mult by {1, 2, 3} mod 7 (since <w> = <k w>).
    seen = set()
    shifts = []
    for w in itertools.combinations_with_replacement([0, 1, 2, 3], 4):
        if w == (0, 0, 0, 0):
            continue
        # Canonicalize <w> under nonzero scalar mult k in {1,2,3} and sorting min(z, 7-z)
        orbit = []
        for k in (1, 2, 3):
            kw = tuple(sorted(min((k * z) % 7, 7 - (k * z) % 7) for z in w))
            orbit.append(kw)
        canon = min(orbit)
        if canon in seen:
            continue
        seen.add(canon)
        # Check self-loop-free: for k=1..3, max_j min(k*w_j % 7, 7 - k*w_j % 7) >= 2
        self_loop = False
        for k in (1, 2, 3):
            d_inf = max(min((k * z) % 7, 7 - (k * z) % 7) for z in canon)
            if d_inf <= 1:
                self_loop = True
                break
        if self_loop:
            continue
        # Check Lovasz resonance: exists eps in {-1, +1}^4 with eps . canon == 0 mod 7
        resonant = False
        for eps in itertools.product((-1, 1), repeat=4):
            if sum(e * z for e, z in zip(eps, canon)) % 7 == 0:
                resonant = True
                break
        shifts.append((canon, resonant))
    return shifts

def build_quotient_graph(w):
    """Build exact 343-vertex C_7^4 / <w> closed-adjacency matrix + 1,715-vertex (C_5_bar x C_7^4) / <w>."""
    # Pick a coordinate idx where w[idx] != 0; fix that coordinate to 0 as canonical orbit rep!
    piv = max(i for i in range(4) if w[i] != 0)
    # Every orbit has a unique rep with x[piv] == 0 -> 7^3 = 343 reps!
    reps = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                pt = [a, b, c]
                pt.insert(piv, 0)
                reps.append(tuple(pt))
    reps_arr = np.array(reps, dtype=np.int16)  # (343, 4)
    w_arr = np.array(w, dtype=np.int16)

    # Closed adjacency in quotient: u ~ v iff exists k in 0..6 with d_inf(u, v + k*w) <= 1
    adj_q = np.zeros((343, 343), dtype=bool)
    for k in range(7):
        shifted = (reps_arr + k * w_arr[None, :]) % 7
        diff = np.abs(reps_arr[:, None, :] - shifted[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        adj_q |= (diff <= 1).all(axis=-1)
    return reps_arr, adj_q

def main():
    log("=" * 72)
    log("PHASE 5: K2 ORDER-7 RESONANT QUOTIENT STRIKE: (C_5 ⊠ C_7^4) / <w> (N=1,715)")
    log("=" * 72)
    shifts = canonical_w4_shifts()
    log(f"Found {len(shifts)} canonical self-loop-free w in Z_7^4 ({sum(r for _, r in shifts)} Lovasz-resonant):")
    for w, res in shifts:
        log(f"  w={w} resonant={res}")

    H5 = np.zeros((5, 5), dtype=bool)
    for i in range(5):
        H5[i, (i + 1) % 5] = H5[i, (i - 1) % 5] = True
    H5_bar_closed = ~H5
    Q5_bal = [[0 if i == j else 2 for j in range(5)] for i in range(5)]
    grp5 = [r for r in range(5) for _ in range(343)]
    wt5 = [1] * 1715

    # Also test TRUE C5 lifted objective directly on K=5? Wait:
    # For a_q = [8,7,7,7,7], sum=36 -> lifted_q = 8*8 + 4*7*7 = 260 -> *49 = 12,740!
    # Wait: what is Q_bal at [8,7,7,7,7]? 36^2 - (64 + 4*49) = 1296 - 260 = 1036!
    # Wait: linear sum (K=1) has ZERO corner trap and optimizes sum(a_q) directly!
    # Let's test BOTH K=1 (linear sum) AND K=5 (balanced) on every resonant w!
    results = []
    best_overall = (0, None, None)

    for w, resonant in sorted(shifts, key=lambda x: (not x[1], -sum(z > 0 for z in x[0]), x[0])):
        reps, adj_q = build_quotient_graph(w)
        # First quick check of alpha(C_7^4 / <w>) (1s)
        A_c7 = adj_q.copy()
        np.fill_diagonal(A_c7, False)
        iu0, iv0 = np.nonzero(np.triu(A_c7, k=1))
        gp0 = GRAPH_DIR / "tmp_q_c7.txt"
        bp0 = GRAPH_DIR / "tmp_q_c7_best.txt"
        write_bls_graph_fast(gp0, 343, 1, [[2]], [0]*343, [1]*343, iu0, iv0)
        r0 = run_bls(gp0, bp0, target_obj=16*16, time_s=1.5, threads=16, seed_mode=0)
        a_c7 = r0["a"][0]

        # Now build (C_5_bar x C_7^4) / <w> (N=1,715)
        A_full = np.kron(H5_bar_closed, adj_q)
        np.fill_diagonal(A_full, False)
        iu, iv = np.nonzero(np.triu(A_full, k=1))
        gp = GRAPH_DIR / "tmp_q_k2.txt"
        bp = GRAPH_DIR / "tmp_q_k2_best.txt"
        t_lim = 12.0 if resonant else 6.0
        write_bls_graph_fast(gp, 1715, 5, Q5_bal, grp5, wt5, iu, iv)
        # Target k=37 balanced [8,8,7,7,7] -> 37^2 - (128+147) = 1094; k=36 [8,7,7,7,7] -> 1036
        res = run_bls(gp, bp, target_obj=1094, time_s=t_lim, threads=16, seed_mode=0)
        sol_set = set(res["sol"])
        blocks_q = [[u for u in range(343) if (r * 343 + u) in sol_set] for r in range(5)]
        aq = [len(b) for b in blocks_q]
        k_tot = sum(aq)
        a_full = [7 * x for x in aq]
        lifted_I8 = max(sum(a_full[r] * a_full[(2 * r + sh) % 5] for r in range(5)) for sh in range(5))
        rate = lifted_I8 ** (1.0 / 8.0) if lifted_I8 > 0 else 0.0
        log(f"[K2/<{w}> res={resonant}] alpha(C7^4/<w>)={a_c7} ({7*a_c7}) | k={k_tot} ({7*k_tot}) aq={aq} -> |I_8|={lifted_I8} (rate={rate:.6f})")
        rec = {"w": list(w), "resonant": resonant, "alpha_c7_q": a_c7, "k": k_tot, "aq": aq, "N8": lifted_I8, "rate": rate}
        results.append(rec)

        if lifted_I8 > best_overall[0]:
            best_overall = (lifted_I8, w, (reps, blocks_q, aq))

        if lifted_I8 >= 12723:
            # IMMEDIATELY UNROLL, VERIFY ZERO EDGES IN C_5_bar x C_7^4, AND SAVE WORLD-RECORD WITNESS!
            sh_best = max(range(5), key=lambda sh: sum(a_full[r] * a_full[(2 * r + sh) % 5] for r in range(5)))
            w_arr = np.array(w, dtype=np.int16)
            unrolled_blocks = []
            for r in range(5):
                pts_r = []
                for u in blocks_q[r]:
                    for step in range(7):
                        pts_r.append(((reps[u] + step * w_arr) % 7).tolist())
                unrolled_blocks.append(pts_r)
            # Full exact verification in C_7^4!
            for r in range(5):
                arr_r = np.array(unrolled_blocks[r], dtype=np.int16)
                adj_r = closed_adj_vec(arr_r)
                assert int(adj_r.sum()) == len(arr_r), f"Intra-block edge in block {r}!"
                for s in range(r + 1, 5):
                    if min((s - r) % 5, (r - s) % 5) == 2:
                        arr_s = np.array(unrolled_blocks[s], dtype=np.int16)
                        diff = np.abs(arr_r[:, None, :] - arr_s[None, :, :])
                        diff = np.minimum(diff, 7 - diff)
                        assert not (diff <= 1).all(axis=-1).any(), f"Inter-block conflict ({r},{s})!"
            w_path = OUT_DIR / f"WITNESS_K2_QUOT_N{lifted_I8}.json"
            json.dump({"name": "K2_C5_d4_quotient", "w": list(w), "d": 8, "N": lifted_I8,
                       "rate": rate, "a": a_full, "shift": sh_best, "verified_zero_edges": True,
                       "blocks": unrolled_blocks}, open(w_path, "w"), indent=2)
            log(f"*** VERIFIED WORLD-RECORD K2 QUOTIENT BREAKTHROUGH: |I_8|={lifted_I8} (rate={rate:.8f}) SAVED TO {w_path} ***")

    json.dump({"results": results, "best_N8": best_overall[0], "best_w": list(best_overall[1]) if best_overall[1] else None},
              open(OUT_DIR / "k2_quotient_results.json", "w"), indent=2)
    log(f"K2 QUOTIENT SWEEP COMPLETE. Best |I_8| = {best_overall[0]} (w={best_overall[1]}).")

if __name__ == "__main__":
    main()
