"""Final reproducible summary for lq-p1-w07 (d=6 LNS/tabu from M=1118 seed).

Runs in ~30-40 s.  Captures:
  * exact two-method verification of the read-only seed d6 M=1118;
  * occupancy / slice / maximality / 1-for-2 local-optimality statistics;
  * deterministic bounded exact-MIS LNS probes (random removals, kicks, all
    735 two-coordinate pair-fiber removals);
  * explicit negative finding: no M > 1118 was found, so no witness is claimed.
Writes output.json next to this script; stdout is captured as output.txt.
"""
import hashlib
import itertools
import json
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

from z7core import (Core, load_points, SEED_D6, verify_direct, verify_bitmask,
                    flatten, unflatten, threshold_ok)
from lns_exact_probe import max_independent
from probe_lns import greedy_fill

HERE = Path(__file__).resolve().parent
D = 6
BASE = "3.2588407547461085"


def curP(core):
    return np.array([unflatten(v, D) for v in core.S], dtype=np.int16)


def main():
    t_all = time.time()
    rng = np.random.default_rng(777)
    seed_sha = hashlib.sha256(SEED_D6.read_bytes()).hexdigest()
    pts = load_points(SEED_D6, D)
    M0 = len(pts)
    print(f"seed: {SEED_D6.name} M={M0} sha256={seed_sha}", flush=True)

    t0 = time.time()
    vd = verify_direct(pts, D)
    print(f"exact verify method 1 (direct cyclic Chebyshev): {vd} ({time.time()-t0:.2f}s)", flush=True)
    t0 = time.time()
    vb = verify_bitmask(pts, D)
    print(f"exact verify method 2 (big-int bitmask, 3^6=729 offsets): {vb} ({time.time()-t0:.2f}s)", flush=True)
    assert vd[0] and vb[0]

    core = Core(D)
    core.populate(pts)
    free0 = len(core.free_vertices())
    print(f"occupancy: N=7^6={core.N}, K=3^6={core.K}, M={len(core.S)}, "
          f"cnt min/max/sum={int(core.cnt.min())}/{int(core.cnt.max())}/{int(core.cnt.sum())}", flush=True)
    print(f"free vertices before any removal: {free0} (maximal={free0 == 0})", flush=True)
    for j in range(D):
        h = [0] * 7
        for p in pts:
            h[p[j]] += 1
        print(f"coord {j} slice hist: {h}", flush=True)

    # 1-for-2 check: remove one selected point, inspect free pool.
    pool_sizes = []
    one_for_two = 0
    for v in list(core.S):
        p = unflatten(v, D)
        idx = core.nbr_indices(p)
        core.cnt[idx] -= 1
        cand = idx[core.cnt[idx] == 0]
        core.cnt[idx] += 1
        pool_sizes.append(int(len(cand)))
        if len(cand) >= 2:
            cps = [unflatten(int(u), D) for u in cand]
            for i in range(len(cps)):
                for j in range(i + 1, len(cps)):
                    if any(2 <= ((a - b) % 7) <= 5 for a, b in zip(cps[i], cps[j])):
                        one_for_two += 1
                        break
                else:
                    continue
                break
    print(f"1-for-2: remove-one free-pool sizes min/max/mean="
          f"{min(pool_sizes)}/{max(pool_sizes)}/{np.mean(pool_sizes):.4f}; "
          f"non-conflicting free pairs found={one_for_two}", flush=True)

    best_M = len(core.S)
    improvement_found = False

    def try_move(R, rnd=True, exact_cap=34, node_limit=30_000, greedy_trials=3):
        nonlocal best_M, improvement_found
        k = len(R)
        for v in R:
            core.remove(v)
        F = core.free_vertices()
        exact = True
        if len(F) <= exact_cap:
            T, exact = max_independent(F, D, randomize_rng=rng if rnd else None,
                                       node_limit=node_limit)
        else:
            T = greedy_fill(core, F, rng, trials=max(3, greedy_trials))
        if greedy_trials:
            Tg = greedy_fill(core, F, rng, trials=greedy_trials)
            if len(Tg) > len(T):
                T = Tg
        g = len(T) - k
        if g >= 0:
            for u in T:
                core.add(unflatten(u, D))
        else:
            for v in R:
                core.add(unflatten(v, D))
        if len(core.S) > best_M:
            best_M = len(core.S)
            improvement_found = True
            print(f"IMPROVEMENT FOUND: M={best_M} gain={g} F={len(F)} exact={exact}", flush=True)
        return int(g), int(len(F)), int(len(T)), bool(exact)

    # Deterministic exact-MIS random-removal probe.
    random_probe = {}
    for k in [1, 2, 3, 4, 6, 8, 12, 16, 20]:
        t0 = time.time()
        gs = []
        fs = []
        exflags = []
        trials = 30
        for _ in range(trials):
            R = [int(v) for v in rng.choice(core.S, size=k, replace=False)]
            g, nf, nt, exact = try_move(R, rnd=True, exact_cap=40, node_limit=100_000,
                                        greedy_trials=0)
            gs.append(g)
            fs.append(nf)
            exflags.append(exact)
        entry = {"k": k, "trials": trials, "gain_set": sorted(set(gs)),
                 "max_gain": max(gs), "max_F": max(fs), "mean_F": float(np.mean(fs)),
                 "all_exact": bool(all(exflags))}
        random_probe[str(k)] = entry
        print(f"random exact-MIS LNS k={k}: {entry} ({time.time()-t0:.2f}s)", flush=True)

    # Deterministic kick probe: remove selected conflict-neighbors of a random
    # non-selected vertex, then exact/greedy MIS on the freed pool.
    t0 = time.time()
    kick_gains = []
    kick_ks = []
    kick_fs = []
    for it in range(300):
        u = int(rng.integers(core.N))
        if core.cnt[u] == 0:
            core.add(unflatten(u, D))
            kick_gains.append(1)
            kick_ks.append(0)
            kick_fs.append(1)
            continue
        idx = core.nbr_indices(u)
        R = [int(v) for v in idx if int(v) in core.Sset]
        if len(R) > 60:
            continue
        g, nf, nt, exact = try_move(R, rnd=True, exact_cap=30,
                                    node_limit=30_000, greedy_trials=3)
        kick_gains.append(g)
        kick_ks.append(len(R))
        kick_fs.append(nf)
    kick_summary = {"trials": len(kick_gains),
                    "k_mean": float(np.mean(kick_ks)), "k_max": int(max(kick_ks)),
                    "max_F": int(max(kick_fs)),
                    "gain_hist": {str(int(k)): int(v) for k, v in
                                  zip(*np.unique(kick_gains, return_counts=True))},
                    "best_gain": int(max(kick_gains))}
    print(f"kick probe: {kick_summary} ({time.time()-t0:.2f}s)", flush=True)

    # All two-coordinate pair fibers (735), exact MIS for F<=34 else greedy.
    t0 = time.time()
    fiber_best_gain = -10
    fiber_count = 0
    fiber_exact_count = 0
    fiber_total_k = 0
    for j1, j2 in itertools.combinations(range(D), 2):
        for a in range(7):
            for b in range(7):
                P = curP(core)
                sel = np.flatnonzero(P[:, j1] == a)
                sel = sel[P[sel, j2] == b]
                R = [int(core.S[i]) for i in sel]
                if not R:
                    continue
                fiber_count += 1
                fiber_total_k += len(R)
                g, nf, nt, exact = try_move(R, rnd=True, exact_cap=34,
                                            node_limit=30_000, greedy_trials=3)
                if exact:
                    fiber_exact_count += 1
                if g > fiber_best_gain:
                    fiber_best_gain = g
                    print(f"pair-fiber new best gain={g} ({j1},{j2})=({a},{b}) "
                          f"k={len(R)} F={nf} T={nt} exact={exact}", flush=True)
    fiber_summary = {"total_pair_fibers": 735, "nonempty": fiber_count,
                     "mean_k": float(fiber_total_k / fiber_count),
                     "best_gain": int(fiber_best_gain),
                     "exact_MIS_count": fiber_exact_count,
                     "greedy_only_count": fiber_count - fiber_exact_count}
    print(f"pair-fiber sweep: {fiber_summary} ({time.time()-t0:.2f}s)", flush=True)

    # Verify the final search state exactly by both methods.
    final_pts = core.points()
    t0 = time.time()
    fvd = verify_direct(final_pts, D)
    fvb = verify_bitmask(final_pts, D)
    print(f"final state M={len(final_pts)} exact verify: direct={fvd}; bitmask={fvb} "
          f"({time.time()-t0:.2f}s)", flush=True)
    assert fvd[0] and fvb[0]
    assert len(final_pts) == best_M == M0, (len(final_pts), best_M, M0)

    b = Fraction(BASE)
    exact_threshold = {
        "baseline": BASE,
        "d": D,
        "M_verified_best": best_M,
        "M_beats_certified_baseline": bool(Fraction(best_M) > b ** D),
        "minimal_M_to_beat_baseline": 1198,
        "M_1198_beats_baseline": bool(Fraction(1198) > b ** D),
        "baseline_to_6th_power": str(b ** D),
    }
    print(f"threshold audit: {exact_threshold}", flush=True)

    result = {
        "agent": "lq-p1-w07",
        "pod": "pod1_lower_records",
        "d": D,
        "seed_file": "seeds/d6_M1118.txt",
        "seed_sha256": seed_sha,
        "best_verified_M": best_M,
        "improvement_over_seed_found": bool(improvement_found),
        "improves_certified_baseline": bool(Fraction(best_M) > b ** D),
        "witness_claimed_new": False,
        "status": "numerical",
        "exact_seed_verification": {
            "direct": list(vd),
            "bitmask": list(vb),
            "final_direct": list(fvd),
            "final_bitmask": list(fvb),
        },
        "occupancy": {
            "N": core.N, "K": core.K, "M_start": M0,
            "cnt_min": int(core.cnt.min()), "cnt_max": int(core.cnt.max()),
            "cnt_sum": int(core.cnt.sum()), "free_vertices_start": free0,
            "one_for_two_pairs_found": one_for_two,
            "pool_after_removal_one_min": min(pool_sizes),
            "pool_after_removal_one_max": max(pool_sizes),
            "pool_after_removal_one_mean": float(np.mean(pool_sizes)),
        },
        "random_exact_mis_probe": random_probe,
        "kick_probe": kick_summary,
        "pair_fiber_probe": fiber_summary,
        "threshold_audit": exact_threshold,
        "elapsed_seconds": round(time.time() - t_all, 2),
        "conclusion": (
            "No M>1118 independent set in C7^{boxtimes 6} was found by the "
            "LNS/exact-MIS probes. Best verified M remains the read-only seed "
            "M=1118 (exact two-method pass), below the certified-baseline "
            "threshold M>=1198. No new witness is claimed."
        ),
    }
    (HERE / "output.json").write_text(json.dumps(result, indent=2) + "\n")
    print("RESULT: best verified M =", best_M,
          "| improvement found =", improvement_found,
          "| beats certified baseline =", exact_threshold["M_beats_certified_baseline"],
          "| elapsed", result["elapsed_seconds"], "s", flush=True)


if __name__ == "__main__":
    main()
