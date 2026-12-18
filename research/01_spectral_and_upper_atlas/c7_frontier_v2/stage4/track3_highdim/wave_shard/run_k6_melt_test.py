#!/usr/bin/env python3
"""
Shard B — Attack 4 (Final K6 Melt & Phason-Escape Test):
1. Tests K=2 and K=3 phason clouds around ref367_sigma+5 (730..1,100 vertices) in G_{sigma^2}^(5)
   to see if breaking the 5-cycle rigidity of ref367_sigma+5 immediately exceeds a=146!
2. Runs anti-ref367 melting Free-Universe CP-SAT LNS from ref367_sigma+5 (a=146), actively
   penalizing ref367_sigma+5 vertices in the plateau tie-breaker so CP-SAT is FORCED out of the
   73-5-cycle basin (with large windows |F| ~ 700..1,400)!
3. Runs Full 16,450-vertex Free-Universe CP-SAT LNS starting from the completely NON-sigma-invariant
   cold Q_negI (a=142) solution!
"""
import itertools
import json
import time
from pathlib import Path
import numpy as np

from run_k6_berry_phason import (
    ALL_PTS, POW7, TARGET_A, OUT_DIR,
    build_valid_k6_mask, solve_k6_mis_cpsat, verify_k6_witness, save_k6_breakthrough_if_any
)
from run_k6_lns import mark_k6_blocked


def main():
    t0 = time.time()
    valid_mask = build_valid_k6_mask()

    # Reconstruct ref367_sigma+5 (367 points in Z_7^5)
    data = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d5_N367.npz")
    pts0 = np.rint(2.0 * data["X"]).astype(np.int32) % 7
    signs = np.array([1, -1, 1, -1, 1], dtype=np.int32)
    t = np.array([0, 2, 0, 2, 0], dtype=np.int32)
    S_ref = ((pts0 * signs[None, :]) + t[None, :] + 5) % 7
    ref_ids = np.unique(S_ref @ POW7)
    ref_set = set(ref_ids.tolist())

    with open(OUT_DIR / "ref367_sigma_k6_seeds.json") as f:
        rseed = json.load(f)
    sol146 = rseed["full_ids"]

    # -------------------------------------------------------------------------
    # TEST 1: Phason cloud around ref367_sigma+5 (add +-1 single-coord neighbors!)
    # -------------------------------------------------------------------------
    print("=== K6 MELT TEST 1: Single-Coord & Random Phason Cloud around ref367_sigma+5 ===", flush=True)
    # 1a: Pick 1 random +-1 neighbor per point of ref367_sigma+5 (~700 verts) and solve exact MIS!
    rng = np.random.default_rng(2026)
    e10 = []
    for c in range(5):
        for s in (-1, 1):
            v = [0]*5; v[c] = s; e10.append(v)
    e10 = np.array(e10, dtype=np.int32)

    cloud_res = []
    for k_extra, tl in [(1, 8.0), (2, 12.0), (3, 15.0)]:
        extra = []
        for p in S_ref:
            picks = rng.choice(10, size=k_extra, replace=False)
            for pi in picks:
                extra.append((p + e10[pi]) % 7)
        U = np.unique(np.concatenate([ref_ids, (np.array(extra, dtype=np.int32) @ POW7)]))
        U = U[valid_mask[U]]
        sol, st, el = solve_k6_mis_cpsat(U, time_limit=tl, num_workers=10, warm_set=set(sol146), lb_hint=146)
        ver = verify_k6_witness(sol) if sol else {"a": 0, "N10": 0, "rate10": 0.0}
        out_of_ref = len(set(sol) - ref_set)
        print(f"  [PhasonCloud +{k_extra}/site] |U|={len(U):4d} -> a={ver['a']:3d} ({st}, {el:.2f}s, outside_ref={out_of_ref})", flush=True)
        cloud_res.append({"k_extra": k_extra, "U": len(U), "a": ver["a"], "st": st, "outside_ref": out_of_ref})
        if sol:
            save_k6_breakthrough_if_any(sol, f"K6_PhasonCloud_{k_extra}")

    # -------------------------------------------------------------------------
    # TEST 2: Anti-ref367 Melting LNS from a=146 (explicitly reward leaving ref367_sigma+5!)
    # -------------------------------------------------------------------------
    print("\n=== K6 MELT TEST 2: Anti-ref367 Large-Window Melting LNS from a=146 ===", flush=True)
    cur = list(sol146)
    best_melt = list(sol146)
    for rd in range(1, 36):
        a_cur = len(cur)
        # Alternate between 3-slice unfreeze and large spatial/random unfreeze (fix 60..82 verts!)
        if rd % 3 == 0:
            coord = int(rng.integers(0, 5))
            s0 = int(rng.integers(0, 7))
            unfr = {s0, (s0 + 1) % 7, (s0 + 2) % 7}
            fixed = [u for u in cur if ALL_PTS[u, coord] not in unfr]
        elif rd % 3 == 1:
            c_pt = rng.integers(0, 7, size=5)
            pts_c = ALL_PTS[cur]
            diff = np.minimum(np.abs(pts_c - c_pt[None, :]), 7 - np.abs(pts_c - c_pt[None, :]))
            l2 = (diff * diff).sum(axis=1)
            n_free = int(rng.integers(58, 82))
            fixed = [cur[i] for i in np.argsort(l2)[n_free:]]
        else:
            n_keep = int(rng.integers(64, 86))
            keep = rng.choice(a_cur, size=n_keep, replace=False)
            fixed = [cur[i] for i in keep]

        blocked = mark_k6_blocked(fixed, valid_mask)
        free_ids = np.flatnonzero(~blocked)
        fixed_set = set(fixed)
        rem_cur = [u for u in cur if u not in fixed_set]
        if len(free_ids) > 1350:
            rng.shuffle(rem_cur)
            while len(free_ids) > 1150 and len(rem_cur) > 30:
                u_add = rem_cur.pop()
                fixed.append(u_add)
                blocked |= mark_k6_blocked([u_add], valid_mask)
                free_ids = np.flatnonzero(~blocked)

        # Reward vertices OUTSIDE ref_set U cur (forcing CP-SAT to break out of the 73 5-cycles!)
        penalized = ref_set | set(cur)
        need_min = a_cur - len(fixed)
        sub_sol, st, el = solve_k6_mis_cpsat(
            free_ids, time_limit=5.0, num_workers=10,
            warm_set=set(cur), bonus_out_set=penalized, lb_hint=need_min
        )
        if not sub_sol:
            continue
        new_full = sorted(set(fixed) | set(sub_sol))
        out_ref = len(set(new_full) - ref_set)
        if len(new_full) > len(best_melt):
            ver = verify_k6_witness(new_full)
            best_melt = list(new_full)
            cur = list(new_full)
            print(f"  [Melt rd={rd:2d}] *** NEW BEST a={ver['a']} (N10={ver['N10']}, rate={ver['rate10']:.6f}) *** |F|={len(free_ids)} fix={len(fixed)} out_ref={out_ref} ({st}, {el:.2f}s)", flush=True)
            if save_k6_breakthrough_if_any(best_melt, f"K6_Melt_rd{rd}"):
                break
        elif len(new_full) >= a_cur:
            cur = list(new_full)
            if rd % 5 == 0 or out_ref > 0:
                print(f"  [Melt rd={rd:2d}] a={len(new_full)} |F|={len(free_ids)} fix={len(fixed)} out_ref={out_ref} ({st}, {el:.2f}s)", flush=True)

    # -------------------------------------------------------------------------
    # TEST 3: Full 16,450-vert Free-Universe LNS starting from NON-sigma Q_negI (a=142)!
    # -------------------------------------------------------------------------
    print("\n=== K6 MELT TEST 3: Full 16,450-vert LNS from Cold Non-Sigma Q_negI (a=142) ===", flush=True)
    with open(OUT_DIR / "k6_quotient_results.json") as f:
        qdata = {r["name"]: r["vertices_ids"] for r in json.load(f)}
    cur2 = sorted(qdata["Q_negI"])
    best_nonsig = list(cur2)
    print(f"  Start non-sigma Q_negI seed: a={len(cur2)} (overlap with ref367_sigma+5: {len(set(cur2) & ref_set)})", flush=True)

    for rd in range(1, 36):
        a_cur = len(cur2)
        n_keep = int(rng.integers(68, 92))
        keep = rng.choice(a_cur, size=n_keep, replace=False)
        fixed = [cur2[i] for i in keep]
        blocked = mark_k6_blocked(fixed, valid_mask)
        free_ids = np.flatnonzero(~blocked)
        fixed_set = set(fixed)
        rem_cur = [u for u in cur2 if u not in fixed_set]
        if len(free_ids) > 1300:
            rng.shuffle(rem_cur)
            while len(free_ids) > 1100 and len(rem_cur) > 30:
                u_add = rem_cur.pop()
                fixed.append(u_add)
                blocked |= mark_k6_blocked([u_add], valid_mask)
                free_ids = np.flatnonzero(~blocked)

        cur_set = set(cur2)
        need_min = a_cur - len(fixed)
        sub_sol, st, el = solve_k6_mis_cpsat(
            free_ids, time_limit=5.0, num_workers=10,
            warm_set=cur_set, bonus_out_set=cur_set, lb_hint=need_min
        )
        if not sub_sol:
            continue
        new_full = sorted(set(fixed) | set(sub_sol))
        chg = len(set(new_full) - cur_set)
        if len(new_full) > len(best_nonsig):
            ver = verify_k6_witness(new_full)
            best_nonsig = list(new_full)
            cur2 = list(new_full)
            print(f"  [NonSig rd={rd:2d}] *** NEW BEST a={ver['a']} (N10={ver['N10']}, rate={ver['rate10']:.6f}) *** |F|={len(free_ids)} fix={len(fixed)} chg={chg} ({st}, {el:.2f}s)", flush=True)
            if save_k6_breakthrough_if_any(best_nonsig, f"K6_NonSig_rd{rd}"):
                break
        elif len(new_full) >= a_cur and chg > 0:
            cur2 = list(new_full)
            if rd % 7 == 0:
                print(f"  [NonSig rd={rd:2d}] tunnel a={len(new_full)} |F|={len(free_ids)} fix={len(fixed)} chg={chg} ({st}, {el:.2f}s)", flush=True)

    out = {
        "phason_cloud": cloud_res,
        "melt_best_a": len(best_melt),
        "melt_out_ref": len(set(best_melt) - ref_set),
        "nonsig_start_a": len(qdata["Q_negI"]),
        "nonsig_best_a": len(best_nonsig),
        "elapsed_s": round(time.time() - t0, 1),
    }
    with open(OUT_DIR / "k6_melt_test_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== K6 MELT TEST COMPLETE: melt_best={len(best_melt)}, nonsig_best={len(best_nonsig)} ({time.time()-t0:.1f}s) ===", flush=True)


if __name__ == "__main__":
    main()
