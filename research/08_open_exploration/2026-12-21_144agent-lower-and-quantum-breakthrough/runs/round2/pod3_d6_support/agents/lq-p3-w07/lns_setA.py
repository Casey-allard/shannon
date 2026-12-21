#!/usr/bin/env python3
"""Round-2 Pod-3 LNS trajectory set A from the verified d=6 M=1120 code.

State: independent set S in Z_7^6 (117649 vertices), maintained with
incremental blocker-count arrays cnt[v] = |N[v] cap S| where N[v] is the
closed 3^6 neighborhood.  Moves:
  * swap1  : pick a vertex v not in S with cnt[v]=1, remove its unique blocker,
             add v, randomized greedy refill;
  * ball   : pick a random v not in S, remove all blockers N[v] cap S,
             add v, randomized greedy refill;
  * krem   : remove k random vertices from S, randomized greedy refill.
Acceptance: sideways (new size >= old size); strictly worse moves are reverted.
Randomized greedy refill repeatedly chooses a uniformly random zero-count vertex
and adds it, until no zero-count vertex remains.

Every new global best is checked by two independent exact verifications:
 (A) exact separable integer box sums of 1_S over Z7^6, asserting cnt[x]==1
     for every x in S (box/closed-neighborhood method);
 (B) direct cyclic-coordinate pairwise Chebyshev check using numpy int64.
For every best with M>1120 we write WITNESS_FORMAT discrete_z7 JSON and run
the shared verifier checks/verify_lower_and_quantum.py --witness PATH.

Run example:
 CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
   lns_setA.py --trajectories 4 --seconds 60 --seed-base 20261221
"""
from pathlib import Path
import argparse
import itertools
import json
import os
import random
import subprocess
import sys
import time

import numpy as np

sys.set_int_max_str_digits(0)
AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]          # .../2026-12-21_...breakthrough
BASE_WITNESS = CAMPAIGN / "runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json"
VERIFIER = CAMPAIGN / "checks/verify_lower_and_quantum.py"
PY = "/opt/homebrew/opt/python@3.15/bin/python3"
D = 6
WEIGHTS = [7 ** (D - 1 - i) for i in range(D)]
N = 7 ** D
BASELINE_NUM = 32588407547461085
BASELINE_DEN = 10 ** 16


def encode(pt):
    return sum(int(pt[i]) * WEIGHTS[i] for i in range(D))


def decode(idx):
    out = [0] * D
    for i in range(D):
        out[i] = (idx // WEIGHTS[i]) % 7
    return tuple(out)


def load_base():
    w = json.loads(BASE_WITNESS.read_text())
    pts = [tuple(int(x) for x in p) for p in w["points"]]
    assert len(pts) == 1120 and len(set(pts)) == 1120
    return pts


def build_neighbors():
    t0 = time.time()
    coords = np.empty((N, D), dtype=np.int8)
    idx = np.arange(N, dtype=np.int32)
    for pos in range(D):
        coords[:, pos] = (idx // WEIGHTS[pos]) % 7
    offs = list(itertools.product((-1, 0, 1), repeat=D))
    nb = np.empty((N, len(offs)), dtype=np.int32)
    for oi, e in enumerate(offs):
        s = np.zeros(N, dtype=np.int32)
        for pos in range(D):
            s += ((coords[:, pos].astype(np.int32) + e[pos]) % 7) * WEIGHTS[pos]
        nb[:, oi] = s
    print(f"built nb {nb.shape} in {time.time()-t0:.2f}s", flush=True)
    return coords, nb


def verify_method_A(points):
    occ = np.zeros(N, dtype=np.int32)
    ids = [encode(p) for p in points]
    assert len(set(ids)) == len(ids)
    occ[ids] = 1
    arr = occ.reshape((7,) * D)
    out = arr
    for ax in range(D):
        out = out + np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax)
    counts = out.reshape(-1)
    ok = bool(np.all(counts[ids] == 1))
    return {"ok": ok, "min_count_on_S": int(counts[ids].min()), "max_count_on_S": int(counts[ids].max())}


def verify_method_B(points):
    P = np.array(points, dtype=np.int64)
    assert P.shape == (len(points), D)
    assert P.min() >= 0 and P.max() <= 6
    M = len(points)
    ok = True
    for i in range(M):
        if i + 1 >= M:
            break
        diff = np.abs(P[i + 1:] - P[i]) % 7
        dc = np.minimum(diff, 7 - diff)
        if np.any(np.all(dc <= 1, axis=1)):
            ok = False
            break
    return {"ok": ok, "method": "direct pairwise cyclic Chebyshev, numpy int64"}


def verify_two_methods(points):
    a = verify_method_A(points)
    b = verify_method_B(points)
    return {"method_A_box_sum": a, "method_B_direct_pairwise": b, "both_ok": bool(a["ok"] and b["ok"])}


def run_shared_verifier(witness_path, out_path):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    cmd = [PY, "-B", "-W", "error", str(VERIFIER), "--witness", str(witness_path)]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    out_path.write_text(r.stdout)
    accepted = False
    try:
        j = json.loads(r.stdout)
        accepted = bool(j.get("ok")) and j.get("summary", {}).get("accepted_as_certificate") == 1
    except Exception:
        pass
    return {"exit_code": r.returncode, "accepted": accepted, "seconds": round(time.time() - t0, 2),
            "report_path": out_path.name, "stderr": r.stderr[:500]}


def write_witness(M, points, method, is_best=False):
    wid = f"lq-p3-w07-d6-M{M}-lns-setA-v1"
    obj = {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": M,
        "points": [list(p) for p in sorted(points)],
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w07", "method": method},
        "notes": "Round-2 LNS trajectory set A from d6 M=1120 base; incremental blocker-count arrays; sideways acceptance. Independent exact methods A (box sums) and B (direct pairwise) plus shared verifier captured separately.",
    }
    path = AGENT_DIR / f"witness_d6_M{M}_v1.json"
    # write deterministically compact; one point per line for readability optional
    path.write_text(json.dumps(obj, separators=(",", ":")) + "\n")
    return path, wid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trajectories", type=int, default=1)
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--seed-base", type=int, default=20261221)
    ap.add_argument("--tag", default="A")
    ap.add_argument("--p-swap1", type=float, default=0.45)
    ap.add_argument("--p-ball", type=float, default=0.35)
    ap.add_argument("--kmin", type=int, default=4)
    ap.add_argument("--kmax", type=int, default=40)
    ap.add_argument("--p-down", type=float, default=0.0,
                    help="probability of accepting a -1 size move (default 0 = strictly sideways)")
    args = ap.parse_args()

    base_pts = load_base()
    coords, nb = build_neighbors()
    NEG_ONE = None
    # initial state helper
    def init_state(pts):
        inS = np.zeros(N, dtype=np.bool_)
        cnt = np.zeros(N, dtype=np.int16)
        S = set()
        for p in pts:
            v = encode(p)
            assert not inS[v]
            inS[v] = True
            S.add(v)
            cnt[nb[v]] += 1
        # verify base independence via cnt on S
        for v in S:
            assert int(cnt[v]) == 1, (v, int(cnt[v]))
        return inS, cnt, S

    all_runs = []
    global_best_M = 0
    global_best_points = None
    baseline_relation = {}
    # ensure base known verified from disk
    base_check = verify_two_methods(base_pts)
    assert base_check["both_ok"]
    print("base M=1120 two-method check", base_check, flush=True)

    for traj in range(args.trajectories):
        seed = args.seed_base + 1000 * traj
        rng = random.Random(seed)
        inS, cnt, S = init_state(base_pts)
        start_len = len(S)
        t0 = time.time()
        it = 0
        log_best = [{"iter": 0, "t": 0.0, "M": len(S)}]
        move_counts = {"swap1": 0, "ball": 0, "krem": 0, "local": 0}
        accepted_counts = {"swap1": 0, "ball": 0, "krem": 0, "local": 0}
        improved_counts = {"swap1": 0, "ball": 0, "krem": 0, "local": 0}
        # per-iteration full log (compact lists) for exact trajectory reproducibility
        full_log = []
        bestM = len(S)
        bestS = set(S)
        best_pts = list(base_pts)
        # helper closures use local arrays; define as nested functions
        def add_v(v):
            inS[v] = True
            S.add(int(v))
            cnt[nb[v]] += 1

        def remove_v(v):
            inS[v] = False
            S.discard(int(v))
            cnt[nb[v]] -= 1

        def refill():
            added = 0
            while True:
                zeros = np.flatnonzero(cnt == 0)
                zn = len(zeros)
                if zn == 0:
                    break
                v = int(zeros[0]) if zn == 1 else int(zeros[rng.randrange(zn)])
                add_v(v)
                added += 1
            return added

        while True:
            elapsed = time.time() - t0
            if elapsed >= args.seconds:
                break
            it += 1
            old_len = len(S)
            snap_cnt = cnt.copy()
            snap_inS = inS.copy()
            snap_S = set(S)
            r = rng.random()
            if r < 0.15:
                kind = "swap1"
                ones = np.flatnonzero(cnt == 1)
                # exclude vertices in S; cnt==1 holds for every vertex in S
                cand = ones[~inS[ones]]
                if len(cand) == 0:
                    move_counts[kind] += 1
                    full_log.append([it, kind, old_len, old_len, 1, bestM])
                    continue
                v = int(cand[rng.randrange(len(cand))])
                blockers = nb[v][inS[nb[v]]]
                for u in blockers:
                    remove_v(int(u))
                add_v(v)
                refill()
            elif r < 0.60:
                kind = "ball"
                # low-blocker ball: sample v not in S with 2 <= cnt[v] <= 9
                v = None
                for _ in range(30):
                    candv = rng.randrange(N)
                    if not inS[candv] and 2 <= int(cnt[candv]) <= 9:
                        v = candv
                        break
                if v is None:
                    while True:
                        v = rng.randrange(N)
                        if not inS[v]:
                            break
                blockers = nb[v][inS[nb[v]]]
                for u in blockers:
                    remove_v(int(u))
                add_v(v)
                refill()
            elif r < 0.80:
                kind = "krem"
                k = rng.randint(args.kmin, args.kmax)
                k = min(k, len(S))
                victims = rng.sample(list(S), k) if k else []
                for u in victims:
                    remove_v(int(u))
                refill()
            else:
                kind = "local"
                # blockers of a low-count vertex plus extra random removals
                v = None
                for _ in range(20):
                    candv = rng.randrange(N)
                    if not inS[candv] and 2 <= int(cnt[candv]) <= 12:
                        v = candv
                        break
                Slist = list(S)
                extra = rng.sample(Slist, rng.randint(1, 15))
                # blockers of v are removed as part of a union
                blockers = set(int(u) for u in nb[v][inS[nb[v]]]) if v is not None else set()
                victims = list(blockers | set(extra))
                for u in victims:
                    remove_v(int(u))
                if v is not None and not inS[v]:
                    add_v(v)
                refill()
            move_counts[kind] += 1
            new_len = len(S)
            if new_len > old_len or new_len == old_len:
                accept = 1
                accepted_counts[kind] += 1
            elif new_len == old_len - 1 and args.p_down > 0 and rng.random() < args.p_down:
                accept = 1
                accepted_counts[kind] += 1
            else:
                accept = 0
                cnt[:] = snap_cnt
                inS[:] = snap_inS
                S = snap_S
                # refill()/add_v closures captured S by cell? `S` is local variable
                # in main; add_v uses S name from enclosing scope, rebinding S here
                # keeps consistency because closures look up the cell.
                new_len = len(S)
            if accept and new_len > bestM:
                improved_counts[kind] += 1
                bestM = new_len
                bestS = set(S)
                pts = [decode(v) for v in sorted(bestS)]
                # two exact methods
                vc = verify_two_methods(pts)
                if not vc["both_ok"]:
                    raise RuntimeError(f"verification failed at iter {it} M={bestM}: {vc}")
                # save witness immediately
                wpath, wid = write_witness(bestM, pts, f"LNS set A trajectory {traj} seed {seed} iter {it}")
                sv = run_shared_verifier(wpath, AGENT_DIR / f"verify_d6_M{bestM}_v1.json")
                if not sv["accepted"]:
                    raise RuntimeError(f"shared verifier rejected M={bestM}: {sv}")
                log_best.append({"iter": it, "t": round(time.time() - t0, 2), "M": bestM,
                                 "kind": kind, "verify": vc, "shared": sv})
                print(f"traj {traj} seed {seed} iter {it} NEW BEST M={bestM} kind={kind} t={time.time()-t0:.1f}s shared_ok={sv['accepted']}", flush=True)
                if bestM > global_best_M:
                    global_best_M = bestM
                    global_best_points = pts
                    baseline_relation = {
                        "D": D, "M": bestM,
                        "beats_certified_baseline": bool(bestM * (10 ** (16 * D)) > BASELINE_NUM ** D),
                        "baseline_threshold_D6": 1198,
                        "M_ge_1121": bool(bestM >= 1121),
                    }
                    # keep best witness copy
                    (AGENT_DIR / f"best_d6_M{bestM}.json").write_text(wpath.read_text())
            full_log.append([it, kind, old_len, len(S) if not accept else new_len, accept, bestM])
            if it % 5000 == 0:
                print(f"  traj {traj} it={it} t={time.time()-t0:.1f}s M={len(S)} best={bestM} moves={move_counts}", flush=True)

        end_len = len(S)
        run_info = {
            "trajectory": traj, "seed": seed, "requested_seconds": args.seconds,
            "elapsed_seconds": round(time.time() - t0, 2), "iterations": it,
            "start_M": start_len, "end_M": end_len, "best_M": bestM,
            "move_counts": move_counts, "accepted_counts": accepted_counts,
            "improved_best_counts": improved_counts,
            "best_events": log_best,
            "full_log_columns": ["iter", "kind", "before", "after_or_restored", "accepted", "bestM"],
            "full_log": full_log,
        }
        all_runs.append(run_info)
        print(f"traj {traj} done it={it} best={bestM} elapsed={run_info['elapsed_seconds']}s", flush=True)
        # save per-trajectory log immediately
        (AGENT_DIR / f"trajectory_{args.tag}_{traj}_log.json").write_text(json.dumps(run_info, separators=(",", ":")) + "\n")

    # final best file always saved (at least M=1120 base)
    final_M = global_best_M if global_best_M >= 1120 else 1120
    if global_best_points is None:
        global_best_points = base_pts
        final_path = AGENT_DIR / f"best_d6_M1120_base.json"
        obj = {
            "witness_id": "lq-p3-w07-d6-M1120-lns-setA-base-v1",
            "kind": "discrete_z7", "d": 6, "claimed_M": 1120,
            "points": [list(p) for p in sorted(base_pts)],
            "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w07", "method": "copied verified Round-1 base M=1120 (no improvement found by LNS set A)"},
            "notes": "No improvement >1120 found in this run; base witness re-verified by two exact methods.",
        }
        final_path.write_text(json.dumps(obj, separators=(",", ":")) + "\n")
        baseline_relation = {"D": 6, "M": 1120, "beats_certified_baseline": False, "baseline_threshold_D6": 1198, "M_ge_1121": False}
    else:
        final_path = AGENT_DIR / f"best_d6_M{final_M}.json"
        # final copy already written when new global best; ensure verifier report exists
    # final verification log summary
    summary = {
        "agent": "lq-p3-w07", "pod": "pod3_d6_support", "tag": args.tag,
        "base_witness": str(BASE_WITNESS),
        "parameters": {"trajectories": args.trajectories, "seconds_each": args.seconds,
                       "seed_base": args.seed_base, "p_swap1": args.p_swap1, "p_ball": args.p_ball,
                       "p_down": args.p_down, "kmin": args.kmin, "kmax": args.kmax},
        "base_two_method_check": base_check,
        "best_M": final_M,
        "best_M_gt_1120": bool(final_M > 1120),
        "baseline_relation": baseline_relation,
        "best_witness_path": final_path.name,
        "runs": [{k: v for k, v in r.items() if k != "full_log"} for r in all_runs],
    }
    (AGENT_DIR / f"lns_summary_{args.tag}.json").write_text(json.dumps(summary, indent=1) + "\n")
    print("DONE best_M", final_M, "wrote", final_path.name, flush=True)


if __name__ == "__main__":
    main()
