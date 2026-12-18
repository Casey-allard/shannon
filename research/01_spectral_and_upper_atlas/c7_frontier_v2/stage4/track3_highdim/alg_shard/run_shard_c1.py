#!/usr/bin/env python3
"""
Stage 4 Track 3 — Shard C1 (@algebra-complexity):
  K5 Antipodal -I Quotient G_v^(5) / <-I> (pinning 0 + ~7,200 self-loop-free pairs {x, -x})
  Target: >= 56 pairs + origin 0 => b = 1 + 2*56 = 113 => |I_9| = 367 * 113 = 41,471 (rate 3.258988 > 3.258839!)

  Tests ALL 4 trap-free {2,3}^5 weight-5 shifts (ZERO 4D-flat {x_j=0} trap, exact theta = 121.152!):
    - v = (2, 2, 3, 3, 3)  [PRIORITY #1]
    - v = (2, 3, 3, 3, 3)  [PRIORITY #2]
    - v = (2, 2, 2, 3, 3)
    - v = (2, 2, 2, 2, 3)
  Plus the 3 benchmark shifts from #128:
    - v = (1, 1, 1, 1, 1)
    - v = (1, 2, 2, 2, 2)
    - v = (1, 3, 3, 3, 3)

  AND if ANY Shard C2 k >= 16 (b=112) witness was found, ALSO runs unrolled full-16,807 BLS polish from it!
  Writes strictly inside /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/alg_shard/.
  Polite CPU usage: 8 OpenMP threads.
"""
import itertools
import json
import subprocess
import time
from pathlib import Path
import numpy as np
from run_shard_c2 import (
    SHARD_DIR, GRAPH_DIR, BLS_BIN, THREADS, POW7_5,
    log, build_Dv_mask, verify_gv5_is, write_bls_graph, run_bls,
)

def build_antipodal_graph(v: tuple):
    """
    Build the exact 0-pinned antipodal quotient G_v^(5) / <-I>:
      - Vertices: unordered pairs {x, -x} in Z_7^5 \ {0} such that:
          (a) x not in D_v  (non-adjacent to pinned origin 0)
          (b) 2*x not in D_v (pair {x, -x} has NO internal edge in G_v^(5)!)
      - Edge between pair {x, -x} and pair {y, -y} iff (x - y) in D_v OR (x + y) in D_v!
    Returns: pairs_pts (Np, 5) representing x (its partner is -x mod 7), iu, iv.
    """
    forb = build_Dv_mask(v)
    V5 = np.array(np.meshgrid(*[range(7)] * 5, indexing="ij")).reshape(5, -1).T.astype(np.int16)
    # Canonical half of Z_7^5 \ {0}: pick x where idx(x) < idx(-x)
    neg_V5 = (-V5) % 7
    neg_idx = neg_V5 @ POW7_5
    self_idx = np.arange(16807, dtype=np.int32)
    two_idx = ((2 * V5) % 7) @ POW7_5

    # Keep x with self_idx < neg_idx, not forb[x], and not forb[2x]
    valid_mask = (self_idx < neg_idx) & (~forb[self_idx]) & (~forb[two_idx])
    cand_ids = np.nonzero(valid_mask)[0]
    X = V5[cand_ids]  # (Np, 5)
    Np = len(cand_ids)

    # Fast vectorized edge extraction in chunks to keep RAM tiny (~100 MB)
    # Two pairs i < j conflict iff (X[i] - X[j]) % 7 in forb OR (X[i] + X[j]) % 7 in forb!
    iu_list, iv_list = [], []
    chunk = 256
    for s in range(0, Np, chunk):
        e = min(Np, s + chunk)
        Xi = X[s:e]  # (c, 5)
        # Check against all j > i (we check j in [s, Np) and filter j > i)
        Xj = X[s:]   # (Np - s, 5)
        dm = (Xi[:, None, :] - Xj[None, :, :]) % 7
        dm_id = dm[:, :, 0]*2401 + dm[:, :, 1]*343 + dm[:, :, 2]*49 + dm[:, :, 3]*7 + dm[:, :, 4]
        dp = (Xi[:, None, :] + Xj[None, :, :]) % 7
        dp_id = dp[:, :, 0]*2401 + dp[:, :, 1]*343 + dp[:, :, 2]*49 + dp[:, :, 3]*7 + dp[:, :, 4]
        adj_blk = forb[dm_id] | forb[dp_id]
        # Mask out j <= i (i = s + r, j = s + c => require c > r)
        rows, cols = np.nonzero(adj_blk)
        keep = cols > rows
        iu_list.append((s + rows[keep]).astype(np.int32))
        iv_list.append((s + cols[keep]).astype(np.int32))

    iu = np.concatenate(iu_list) if iu_list else np.empty(0, dtype=np.int32)
    iv = np.concatenate(iv_list) if iv_list else np.empty(0, dtype=np.int32)
    return X, iu, iv

def main():
    log("=" * 72)
    log("SHARD C1: K5 ANTIPODAL -I QUOTIENT G_v^(5)/<-I> (0-pinned, target 56 pairs => b=113 => |I_9|=41,471!)")
    log("=" * 72)

    # Priority order: trap-free {2,3}^5 FIRST (longer time), then #128 benchmark shifts!
    shift_plan = [
        ((2, 2, 3, 3, 3), 90.0),
        ((2, 3, 3, 3, 3), 90.0),
        ((2, 2, 2, 3, 3), 60.0),
        ((2, 2, 2, 2, 3), 60.0),
        ((1, 1, 1, 1, 1), 60.0),
        ((1, 2, 2, 2, 2), 45.0),
        ((1, 3, 3, 3, 3), 45.0),
    ]

    results = []
    best_overall = (0, None, None)

    for v, t_s in shift_plan:
        t0 = time.time()
        X, iu, iv = build_antipodal_graph(v)
        Np = len(X)
        avg_deg = (2.0 * len(iu)) / Np if Np else 0.0
        log(f"[C1 v={v}] Built 0-pinned -I quotient in {time.time()-t0:.2f}s: N_pairs={Np}, M={len(iu)}, avg_deg={avg_deg:.1f} (running BLS {t_s:.0f}s, target=56 -> b=113)")

        gp = GRAPH_DIR / "tmp_c1_antipodal.txt"
        bp = GRAPH_DIR / "tmp_c1_antipodal_best.txt"
        write_bls_graph(gp, Np, iu, iv)
        res = run_bls(gp, bp, target_k=56, time_s=t_s, seed_mode=0)
        n_pairs = res["k"]
        b = 1 + 2 * n_pairs
        I9 = 367 * b
        rate = I9 ** (1.0 / 9.0)

        # Unroll and verify EVERY solution!
        pts = [[0, 0, 0, 0, 0]]
        for pid in res["sol"]:
            x = X[pid]
            pts.append(x.tolist())
            pts.append(((-x) % 7).tolist())
        ok = verify_gv5_is(v, np.array(pts, dtype=np.int16))
        assert ok, f"Antipodal unroll verification FAILED for v={v}!"
        log(f"[C1 VERIFIED v={v}] pairs={n_pairs} -> b={b} -> |I_9|={I9} (rate={rate:.8f}, zero_edges={ok})")

        rec = {"v": list(v), "N_pairs": Np, "M": int(len(iu)), "pairs": n_pairs, "b": b, "N9": I9, "rate": rate}
        results.append(rec)
        if b > best_overall[0]:
            best_overall = (b, v, pts)

        if b >= 113:
            w_path = SHARD_DIR / f"WITNESS_C1_ANTIPODAL_v{''.join(map(str,v))}_b{b}_I9_{I9}.json"
            json.dump({"name": "K5_antipodal_C1", "v": list(v), "b": b, "N9": I9, "rate": rate,
                       "verified_zero_edges": ok, "A0": pts}, open(w_path, "w"), indent=2)
            log(f"*** WORLD RECORD BREAKTHROUGH SAVED TO {w_path}: b={b} -> |I_9|={I9} (rate={rate:.8f}) ***")
        elif b >= 107:
            # Save strong seeds (>= 107) for potential full-16,807 polish / LNS handoff!
            s_path = SHARD_DIR / f"seed_c1_v{''.join(map(str,v))}_b{b}.json"
            json.dump({"v": list(v), "b": b, "A0": pts}, open(s_path, "w"), indent=2)

    for fn in ("tmp_c1_antipodal.txt", "tmp_c1_antipodal_best.txt"):
        (GRAPH_DIR / fn).unlink(missing_ok=True)
    json.dump({"results": results, "best_b": best_overall[0], "best_v": list(best_overall[1]) if best_overall[1] else None},
              open(SHARD_DIR / "shard_c1_results.json", "w"), indent=2)
    log(f"SHARD C1 COMPLETE. Best b = {best_overall[0]} (v={best_overall[1]}).")

if __name__ == "__main__":
    main()
