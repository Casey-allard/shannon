#!/usr/bin/env python3
"""Round-2 Pod3 d=6 support (task-31) — LNS trajectory set B.

Different algorithm from trajectory A: large-neighborhood destroy (5..100
points) + multi-start greedy refill with dynamic degree ordering + tabu-guided
destroy diversification / plateau acceptance + simulated-annealing acceptance.
Fixed RNG seeds; exact incremental conflict counts (centers' closed 3^6
neighborhoods) updated by +-1 on every add/remove.

Starting set: common/base/witness_d6_M1120.json (M=1120, sha256 ed86c4fe...).

Every new global best is verified immediately by:
  (a) big-integer bitmask / 3^6 box test  N[x] cap S == {x}
  (b) independent direct cyclic-coordinate Chebyshev pairwise loop
  (c) the shared campaign verifier checks/verify_lower_and_quantum.py
and saved as an explicit WITNESS_FORMAT discrete_z7 JSON on success.

Only writes inside the directory of this script (and /tmp for the shared
verifier report if needed; the report here is written under logs/).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
BASE_WITNESS = CAMPAIGN / "runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json"
SHARED_VERIFIER = CAMPAIGN / "checks/verify_lower_and_quantum.py"
BASE_EXPECTED_SHA = "ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7"
D = 6
V = 7 ** D
POW7 = 7 ** np.arange(D, dtype=np.int64)
COORDS = np.empty((V, D), dtype=np.int8)
_tmp = np.arange(V, dtype=np.int64)
for _j in range(D):
    COORDS[:, _j] = (_tmp % 7).astype(np.int8)
    _tmp //= 7
ALLPTS = COORDS.astype(np.int64)
OFFS_CLOSED = np.array(list(product((-1, 0, 1), repeat=D)), dtype=np.int16)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        h.update(f.read())
    return h.hexdigest()


def batch_neighbors(U, chunk: int = 512) -> np.ndarray:
    """Closed 3^6 neighborhoods (729 codes including self) for vertex codes."""
    U = np.asarray(U, dtype=np.int64)
    if U.size == 0:
        return np.empty((0, 729), dtype=np.int32)
    out = np.empty((U.size, 729), dtype=np.int32)
    for s in range(0, U.size, chunk):
        e = min(U.size, s + chunk)
        c = COORDS[U[s:e]].astype(np.int16)
        nc = (c[:, None, :] + OFFS_CLOSED[None, :, :]) % 7
        out[s:e] = (nc.astype(np.int64) @ POW7).astype(np.int32)
    return out


def load_base():
    raw_bytes = BASE_WITNESS.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    assert sha == BASE_EXPECTED_SHA, (sha, BASE_EXPECTED_SHA)
    with BASE_WITNESS.open() as f:
        w = json.load(f)
    pts = np.array(w["points"], dtype=np.int64)
    assert pts.shape == (1120, 6)
    codes = ((pts % 7) @ POW7).astype(np.int64)
    assert len(set(codes.tolist())) == 1120
    return w, pts, codes, sha


def base_cnt(codes):
    nbs = batch_neighbors(codes)
    return np.bincount(nbs.ravel(), minlength=V).astype(np.int16)


def verify_two_methods(points):
    """Exact independent verification: (a) big-int 3^6 box bitmask,
    (b) direct cyclic-coordinate Chebyshev pairwise loop."""
    pts = [tuple(int(x) for x in p) for p in points]
    M = len(pts)
    assert len(set(pts)) == M
    assert all(len(p) == 6 and all(0 <= x <= 6 for x in p) for p in pts)
    codes = [int(sum(p[j] * (7 ** j) for j in range(6))) for p in pts]
    # (a) big-integer bitmask / box method: for every center x in S,
    # S_mask & N_closed[x] must be exactly the bit x.
    S_mask = 0
    for c in codes:
        S_mask |= (1 << c)
    assert S_mask.bit_count() == M
    nbs = batch_neighbors(np.array(codes, dtype=np.int64))
    box_bad = []
    for i, c in enumerate(codes):
        nm = 0
        for x in nbs[i]:
            nm |= (1 << int(x))
        inter = S_mask & nm
        if inter != (1 << c):
            box_bad.append(c)
            if len(box_bad) >= 5:
                break
    # (b) direct cyclic Chebyshev loop, independent of bitmasks/numpy.
    direct_bad = []
    for i in range(M):
        a = pts[i]
        for j in range(i + 1, M):
            b = pts[j]
            conf = True
            for t in range(6):
                d = abs(a[t] - b[t])
                if min(d, 7 - d) >= 2:
                    conf = False
                    break
            if conf:
                direct_bad.append((a, b))
                if len(direct_bad) >= 5:
                    break
        if direct_bad:
            break
    return {
        "M": M,
        "bigint_bitmask_box": {"checked_centers": M, "bad_centers": len(box_bad),
                               "ok": not box_bad,
                               "method": "big_integer_bitmask_closed_3^6_box"},
        "direct_cyclic_chebyshev": {"checked_pairs": M * (M - 1) // 2,
                                    "conflicts": len(direct_bad),
                                    "ok": not direct_bad,
                                    "method": "direct_cyclic_coordinate_chebyshev"},
        "ok": (not box_bad) and (not direct_bad),
    }


def write_witness_and_verify(best_codes, best_M, seed, it, args):
    pts_np = ALLPTS[np.array(sorted(best_codes), dtype=np.int64)]
    points = [[int(v) for v in row] for row in pts_np]
    v = verify_two_methods(points)
    if not v["ok"]:
        raise RuntimeError(f"internal verification failed for M={best_M}: {v}")
    wid = f"lq-p3-w08-d6-M{best_M}-lns-trajectoryB-v1"
    out = {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": int(best_M),
        "points": points,
        "source": {
            "pod": "pod3_d6_support",
            "agent": "lq-p3-w08",
            "method": ("LNS trajectory B: large-neighborhood destroy 5..100 + "
                       "multi-start degree-ordered greedy refill + tabu-guided "
                       "destroy diversification/plateau approach + simulated-"
                       "annealing acceptance; exact incremental conflict counts"),
            "base_witness": "runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json",
            "base_sha256": BASE_EXPECTED_SHA,
            "seed": int(seed),
            "iteration_found": int(it),
            "parameters": {
                "kmin": args.kmin, "kmax": args.kmax, "kscheme": args.kscheme,
                "methods": args.methods, "modes": args.modes,
                "trials": args.trials, "T0": args.T0, "T1": args.T1,
                "phase_iters": args.phase_iters, "destroy_tabu": args.destroy_tabu,
                "reset_margin": args.reset_margin,
            },
        },
        "notes": (f"M={best_M} intermediate d=6 zero-conflict code found by "
                  "lq-p3-w08 Round-2 LNS trajectory B; not a baseline beat "
                  "(baseline needs M>=1198)."),
    }
    path = HERE / f"lq-p3-w08-discrete_z7-d6-M{best_M}-v1.json"
    with path.open("w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    sha = sha256_file(path)
    # Shared verifier (as required for every new best)
    logs = HERE / "logs"
    logs.mkdir(exist_ok=True)
    shared_json = logs / f"shared_verifier_M{best_M}.json"
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(SHARED_VERIFIER),
         "--witness", str(path), "--json-out", str(shared_json)],
        capture_output=True, text=True, env=env, cwd=str(CAMPAIGN))
    shared_ok = proc.returncode == 0 and shared_json.exists()
    if shared_ok:
        with shared_json.open() as f:
            rpt = json.load(f)
        shared_ok = rpt.get("summary", {}).get("failed", 1) == 0
    return {"witness_path": str(path), "sha256": sha,
            "two_methods": v, "shared_verifier_ok": bool(shared_ok),
            "shared_verifier_stdout_tail": proc.stdout[-1000:],
            "shared_verifier_stderr_tail": proc.stderr[-1000:],
            "shared_verifier_report": str(shared_json)}


def get_order(cnt, free, mode, rng):
    n = free.size
    if mode == "random":
        return rng.permutation(n)
    F = (cnt == 0).reshape((7,) * 6)
    s = F.astype(np.int16)
    for axis in range(6):
        s = s + np.roll(s, 1, axis=axis) + np.roll(s, -1, axis=axis)
    deg = s.reshape(V)[free].astype(np.int32) - 1
    rnd = rng.random(n)
    if mode == "deg_asc":
        return np.lexsort((rnd, deg))
    if mode == "deg_desc":
        return np.lexsort((rnd, -deg))
    raise ValueError(mode)


def do_destroy(cnt, S, method, k, rng, tabu_until=None, it=0):
    arr = np.fromiter(S, dtype=np.int64, count=len(S))
    m = arr.size
    k = min(k, m)
    if method == "mixed":
        method = str(rng.choice(["random", "ball", "ball_l1", "slab1", "slab2",
                                 "slab3", "hamming"]))
    tabu_pen = np.zeros(m, dtype=np.float64)
    if tabu_until is not None:
        tabu_pen = np.where(tabu_until[arr] > it, 1e6, 0.0)
    if method == "random":
        eligible = np.flatnonzero(tabu_pen == 0.0)
        if eligible.size >= k:
            idx = rng.choice(eligible, size=k, replace=False)
        else:
            # take all eligible plus random from the rest
            rest = np.flatnonzero(tabu_pen != 0.0)
            need = k - eligible.size
            idx = np.concatenate([eligible, rng.choice(rest, size=need, replace=False)])
        D = arr[idx]
    else:
        ci = int(rng.integers(m))
        c = ALLPTS[int(arr[ci])]
        spts = ALLPTS[arr]
        diff = np.abs(spts - c) % 7
        cd = np.minimum(diff, 7 - diff)
        if method == "ball":
            score = cd.max(axis=1)
        elif method == "ball_l1":
            score = cd.sum(axis=1)
        elif method == "slab1":
            j = int(rng.integers(6))
            score = cd[:, j]
        elif method == "slab2":
            js = rng.choice(6, size=2, replace=False)
            score = cd[:, js].max(axis=1)
        elif method == "slab3":
            js = rng.choice(6, size=3, replace=False)
            score = cd[:, js].max(axis=1)
        elif method == "hamming":
            score = (cd <= 1).sum(axis=1)
        else:
            raise ValueError(method)
        key = score.astype(np.float64) + rng.random(m) * 0.999 + 1e5 * tabu_pen
        idx = np.argpartition(key, k - 1)[:k]
        D = arr[idx]
    D = set(int(u) for u in D)
    Darr = np.fromiter(D, dtype=np.int64, count=len(D))
    bc = np.bincount(batch_neighbors(Darr).ravel(), minlength=V)
    cnt -= bc.astype(np.int16)
    S.difference_update(D)
    return D


def run_seed(seed, args, deadline, base_codes, cnt0):
    rng = np.random.default_rng(seed)
    cnt = cnt0.copy()
    S = set(int(u) for u in base_codes)
    cur = len(S)
    bestm = cur
    best = set(S)
    tabu_until = np.zeros(V, dtype=np.int32) if args.destroy_tabu > 0 else None
    logs = HERE / "logs"
    logs.mkdir(exist_ok=True)
    log_path = logs / f"trajectory_seed{seed}.jsonl"
    log = log_path.open("w")

    def emit(ev):
        ev["time"] = time.time()
        log.write(json.dumps(ev) + "\n")
        log.flush()

    emit({"event": "start", "seed": seed, "M": cur, "args": vars(args)})
    t0 = time.time()
    iters_done = 0
    new_best_events = []
    accept_counts = {"plateau": 0, "improve": 0, "sa_accept_down": 0, "reject": 0}
    for it in range(args.max_iters):
        if time.time() > deadline:
            break
        # k selection in 5..100
        if args.kscheme == "uniform":
            k = int(rng.integers(args.kmin, args.kmax + 1))
        elif args.kscheme == "log":
            k = int(round(math.exp(rng.uniform(math.log(args.kmin), math.log(args.kmax)))))
        elif args.kscheme == "cycle":
            ks = [5, 8, 12, 16, 20, 28, 36, 48, 64, 80, 100]
            k = ks[it % len(ks)]
        else:
            raise ValueError(args.kscheme)
        k = max(1, min(k, len(S)))
        # cyclic SA temperature within phase
        phase = (it % max(1, args.phase_iters)) / max(1, args.phase_iters - 1)
        T = args.T0 * ((args.T1 / args.T0) ** phase)
        cnt_before = cnt.copy()
        D = do_destroy(cnt, S, args.method, k, rng, tabu_until, it)
        free = np.flatnonzero(cnt == 0)
        nf = free.size
        if nf == 0:
            cnt = cnt_before
            S.update(D)
            iters_done += 1
            continue
        free_nb = batch_neighbors(free)
        best_added = None
        best_cnt = None
        chosen_mode = None
        for _ in range(args.trials):
            mode = args.modes[int(rng.integers(len(args.modes)))]
            order = get_order(cnt, free, mode, rng)
            ct = cnt.copy()
            added = []
            for idx in order:
                x = int(free[idx])
                if cnt[ x] == 0:  # local test on destroyed base; update below for sequential adds
                    pass
                if ct[x] == 0:
                    ct[free_nb[idx]] += 1
                    added.append(x)
            if best_added is None or len(added) > len(best_added):
                best_added = added
                best_cnt = ct
                chosen_mode = mode
        cnt = best_cnt
        S.update(best_added)
        newm = len(S)
        if newm > bestm:
            bestm = newm
            best = set(S)
            ver = write_witness_and_verify(best, bestm, seed, it, args)
            ev = {"event": "new_best", "seed": seed, "it": it, "M": bestm,
                  "k": k, "method": args.method, "refill_mode": chosen_mode,
                  "verification": ver}
            emit(ev)
            new_best_events.append(ev)
            # If a new best is found, mark all destroyed as tabu too
            if tabu_until is not None:
                for u in D:
                    tabu_until[u] = it + args.destroy_tabu
            cur = newm
            accept_counts["improve"] += 1
        else:
            accept = False
            if newm >= cur:
                accept = True
                accept_counts["plateau" if newm == cur else "improve"] += 1
            else:
                delta = newm - cur
                if newm >= bestm - args.reset_margin:
                    if rng.random() < math.exp(delta / max(T, 1e-9)):
                        accept = True
                        accept_counts["sa_accept_down"] += 1
            if accept:
                cur = newm
                if tabu_until is not None:
                    # only mark actual D not readded? tabu over destroyed centers
                    for u in D:
                        tabu_until[u] = it + args.destroy_tabu
            else:
                cnt = cnt_before
                S.difference_update(best_added)
                S.update(D)
                assert len(S) == cur
                accept_counts["reject"] += 1
        # phase reset to best (fresh temperature cycle)
        if args.phase_iters > 0 and (it + 1) % args.phase_iters == 0:
            cnt = base_cnt(np.fromiter(best, dtype=np.int64, count=len(best)))
            S = set(best)
            cur = bestm
        iters_done += 1
        if (it + 1) % args.log_every == 0:
            ev = {"event": "progress", "seed": seed, "it": it + 1, "cur": cur,
                  "best": bestm, "elapsed_s": round(time.time() - t0, 2),
                  "accept": accept_counts}
            emit(ev)
            if args.verbose:
                print(f"[seed {seed}] it {it+1} cur={cur} best={bestm} "
                      f"elapsed={time.time()-t0:.1f}s", flush=True)
    # final consistency check: recompute cnt from best and compare (if current==best)
    ok_final = True
    if cur == bestm and S == best:
        rec = base_cnt(np.fromiter(S, dtype=np.int64, count=len(S)))
        ok_final = bool(np.array_equal(rec, cnt))
    summary = {"event": "seed_done", "seed": seed, "iters_done": iters_done,
               "best_M": bestm, "elapsed_s": round(time.time() - t0, 2),
               "new_bests": len(new_best_events), "accept": accept_counts,
               "incremental_counts_match_at_end": ok_final}
    emit(summary)
    log.close()
    return {"seed": seed, "iters_done": iters_done, "best_M": bestm,
            "elapsed_s": round(time.time() - t0, 2),
            "new_bests": new_best_events, "accept": accept_counts,
            "incremental_counts_match_at_end": ok_final}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seeds", default="101,202,303,404")
    ap.add_argument("--seconds", type=float, default=180.0, help="total time budget")
    ap.add_argument("--max-iters", type=int, default=1000000)
    ap.add_argument("--kmin", type=int, default=5)
    ap.add_argument("--kmax", type=int, default=100)
    ap.add_argument("--kscheme", default="uniform", choices=["uniform", "log", "cycle"])
    ap.add_argument("--methods", default="mixed")
    ap.add_argument("--method", default="mixed")
    ap.add_argument("--modes", default="deg_asc,random,deg_desc")
    ap.add_argument("--trials", type=int, default=2)
    ap.add_argument("--T0", type=float, default=1.0)
    ap.add_argument("--T1", type=float, default=0.05)
    ap.add_argument("--phase-iters", type=int, default=300)
    ap.add_argument("--destroy-tabu", type=int, default=8)
    ap.add_argument("--reset-margin", type=int, default=6)
    ap.add_argument("--log-every", type=int, default=100)
    ap.add_argument("--verbose", action="store_true")
    ap.add_argument("--verify-only", default=None)
    args = ap.parse_args()
    args.modes = [m.strip() for m in args.modes.split(",") if m.strip()]
    logs = HERE / "logs"
    logs.mkdir(exist_ok=True)
    if args.verify_only:
        with open(args.verify_only) as f:
            w = json.load(f)
        res = verify_two_methods([tuple(p) for p in w["points"]])
        print(json.dumps(res, indent=1))
        return
    base_raw, base_pts, base_codes, base_sha = load_base()
    cnt0 = base_cnt(base_codes)
    assert np.all(cnt0[base_codes] == 1)
    seeds = [int(s) for s in args.seeds.split(",") if s.strip()]
    deadline = time.time() + args.seconds
    summaries = []
    for seed in seeds:
        if time.time() >= deadline:
            break
        summaries.append(run_seed(seed, args, deadline, base_codes, cnt0))
    overall_best = max([s["best_M"] for s in summaries] + [1120])
    out = {
        "agent": "lq-p3-w08",
        "task": "task-31",
        "base_witness_sha256": base_sha,
        "base_M": 1120,
        "overall_best_M": overall_best,
        "beats_base": overall_best > 1120,
        "args": vars(args),
        "seed_summaries": summaries,
        "note": ("LNS trajectory B bounded run; best M is an explicit verified "
                 "witness only if a new_best event was written; no optimality "
                 "claim; certified-baseline threshold is M>=1198."),
    }
    out_path = HERE / "lns_d6_output.json"
    with out_path.open("w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    print("DONE overall_best_M =", overall_best, "output:", out_path)
    for s in summaries:
        print(f"  seed {s['seed']}: iters={s['iters_done']} best={s['best_M']} "
              f"new_bests={len(s['new_bests'])} elapsed={s['elapsed_s']}s")


if __name__ == "__main__":
    main()
