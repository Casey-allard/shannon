#!/usr/bin/env python3
"""Sparse randomized drop-and-refill (iterated local search) around the d=10
M=134705 seed, with exact integer neighborhood-count maintenance.

State: an independent set S subset Z7^10, represented by its flat base-7 keys
and the exact int16 array f_S(q)=|N(q) cap S| (initialized from the cached
exact factorized seed counts; every accepted move updates f incrementally).

One iteration (move):
  1. pick k random points Rm of S (uniform, or biased toward the routed
     blocks {R x X0, R x XH, Q x XV, X0 x R, XH x Q, XV x R});
  2. T = union_{p in Rm} N(p) (all points that can possibly become addable
     after only deleting Rm; a touched-key array, no full-grid scan);
  3. f_S -= 1 on N(p) for p in Rm;
  4. newly addable candidates = {q in T : f_S(q) == 0};
  5. randomized greedy: repeatedly pick a uniformly random live candidate q,
     add q to the state, and increment f_S on N(q) (lazy deletion);
  6. accept if new size >= current size (plateau random walk), or with a small
     probability 'accept_worse_prob' for a downhill kick; revert otherwise.

Every neighborhood count is maintained exactly; a candidate is added only when
f_S(q)==0, so every accepted state is exactly independent. No floating point
is used in the search logic.

If a state with size > 134705 is found, the best keys are materialized to a
candidate witness JSON and an IMPROVEMENT_FOUND.json flag is written.
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm

AG = Path(__file__).resolve().parent
CACHE = AG / "_cache"
N5 = bm.N5
N10 = bm.N10
NEIGH_SIZE = 243 * 243  # 59049


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", type=int, default=1)
    ap.add_argument("--iterations", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--kmin", type=int, default=1)
    ap.add_argument("--kmax", type=int, default=12)
    ap.add_argument("--bias", type=float, default=0.5,
                    help="probability of sampling removals from routed-block points")
    ap.add_argument("--exclude-removed-prob", type=float, default=0.0)
    ap.add_argument("--accept-worse-prob", type=float, default=0.0)
    ap.add_argument("--checkpoint-every", type=int, default=25)
    ap.add_argument("--out-prefix", default="ils_chain")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    t_start = time.time()
    f = np.load(CACHE / "f_base_int16.npy").reshape(-1).copy()
    seed = np.load(CACHE / "seed_keys.npy").astype(np.int64)
    m = bm.BlockModel(with_f=False)
    n5 = m.n5
    # routed small blocks (indices 1..6)
    routed_keys = np.concatenate([m.block_keys(i) for i in range(1, 7)]).astype(np.int64)
    routed_sorted = np.sort(routed_keys)
    state = seed.copy()
    cur = len(state)
    best = cur
    best_keys = None
    iterations_run = 0
    total_added = 0
    total_removed = 0
    accepted = 0
    changed_moves = 0
    new_points_total = 0
    improved_events = []
    log_path = AG / f"{args.out_prefix}{args.chain}_log.txt"
    ckpt_path = AG / f"{args.out_prefix}{args.chain}_checkpoint.json"

    def neigh(key):
        x, y = divmod(int(key), N5)
        return (n5[x][:, None].astype(np.int32) * N5 + n5[y][None, :].astype(np.int32)).reshape(-1)

    def write_ckpt(done=False):
        obj = {"chain": args.chain, "seed": args.seed, "iterations_run": iterations_run,
               "iterations_target": args.iterations, "cur_size": int(cur),
               "best_size": int(best), "start_size": 134705,
               "accepted_moves": accepted, "changed_moves": changed_moves, "new_points_total": new_points_total, "total_added": total_added,
               "total_removed": total_removed, "improved_events": improved_events,
               "elapsed_seconds": round(time.time() - t_start, 2), "done": done,
               "kmin": args.kmin, "kmax": args.kmax, "bias": args.bias,
               "exclude_removed_prob": args.exclude_removed_prob,
               "accept_worse_prob": args.accept_worse_prob}
        with open(ckpt_path, "w") as fh:
            json.dump(obj, fh, indent=1)

    def log(msg):
        with open(log_path, "a") as fh:
            fh.write(msg + "\n")

    log(f"START chain={args.chain} seed={args.seed} iters={args.iterations} k=[{args.kmin},{args.kmax}] bias={args.bias}")
    for it in range(1, args.iterations + 1):
        t0 = time.time()
        k = int(rng.integers(args.kmin, args.kmax + 1))
        n = len(state)
        if rng.random() < args.bias:
            in_routed = np.isin(state, routed_sorted)
            ridx = np.flatnonzero(in_routed)
            if len(ridx) >= k:
                idx = rng.choice(ridx, size=k, replace=False)
            else:
                idx = rng.choice(n, size=k, replace=False)
        else:
            idx = rng.choice(n, size=k, replace=False)
        rem = state[idx]
        # build touched key set and neighborhood multiplicities
        concat = np.empty(k * NEIGH_SIZE, dtype=np.int32)
        for j, p in enumerate(rem):
            concat[j * NEIGH_SIZE:(j + 1) * NEIGH_SIZE] = neigh(int(p))
        T, counts = np.unique(concat, return_counts=True)
        # apply removals to f
        for p in rem:
            f[neigh(int(p))] -= 1
        cand = T[f[T] == 0].astype(np.int64)
        if args.exclude_removed_prob > 0 and len(cand):
            remset = set(int(p) for p in rem)
            if remset:
                keep = np.ones(len(cand), dtype=bool)
                for i in range(len(cand)):
                    c = int(cand[i])
                    if c in remset and rng.random() < args.exclude_removed_prob:
                        keep[i] = False
                cand = cand[keep]
        # randomized greedy maximal refill
        nn = len(cand)
        added = []
        while nn:
            i = int(rng.integers(nn))
            key = int(cand[i])
            if f[key] != 0:
                nn -= 1; cand[i] = cand[nn]; continue
            added.append(key)
            f[neigh(key)] += 1
            nn -= 1; cand[i] = cand[nn]
        new_size = cur - k + len(added)
        accept = (new_size >= cur) or (rng.random() < args.accept_worse_prob)
        if accept:
            state = np.concatenate([np.delete(state, idx), np.array(added, dtype=np.int64)])
            cur = new_size
            accepted += 1
            total_added += len(added)
            total_removed += k
            if set(int(a) for a in added) != set(int(r) for r in rem):
                changed_moves += 1
                new_points_total += len(set(int(a) for a in added) - set(int(r) for r in rem))
        else:
            for a in added:
                f[neigh(a)] -= 1
            for p in rem:
                f[neigh(int(p))] += 1
        iterations_run = it
        if cur > best:
            best = cur
            best_keys = state.copy()
            improved_events.append({"iteration": it, "size": int(best), "removed": k,
                                    "added": len(added), "seconds": round(time.time() - t_start, 2)})
            # materialize improved candidate + verify with independent coset checker
            canddir = AG / "candidates"
            canddir.mkdir(exist_ok=True)
            pts = bm.BlockModel.set_from_keys(m, best_keys) if False else None
            kk = best_keys.copy()
            arr = np.zeros((len(kk), 10), dtype=np.int64)
            tmp = kk.copy()
            for j in range(9, -1, -1):
                arr[:, j] = tmp % 7
                tmp //= 7
            pts = arr
            wit = {
                "witness_id": f"qd-p3-w11-ils-chain{args.chain}-d10-M{int(best)}-v1",
                "kind": "discrete_z7", "d": 10, "claimed_M": int(best),
                "points": pts.tolist(),
                "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w11",
                           "method": "sparse iterated local search drop-and-refill from d10 M134705 seed"},
                "notes": f"found at iteration {it} of ILS chain {args.chain}; exact incremental neighborhood counts; independent coset-bitset check follows",
            }
            wpath = canddir / f"ils_chain{args.chain}_d10_M{int(best)}.json"
            with open(wpath, "w") as fh:
                json.dump(wit, fh, separators=(",", ":"))
            import hashlib
            sha = hashlib.sha256(wpath.read_bytes()).hexdigest()
            # independent exact check
            import coset_bitset_checker as cbc
            chk, _ = cbc.check_independent(pts)
            imp = {"witness_path": str(wpath), "d": 10, "M": int(best), "sha256": sha,
                   "coset_bitset_independent": chk["independent"], "bad_fibers": chk["bad_fibers"],
                   "iteration": it, "chain": args.chain}
            with open(AG / "IMPROVEMENT_FOUND.json", "w") as fh:
                json.dump(imp, fh, indent=1)
            log(f"IMPROVEMENT it={it} size={best} path={wpath} sha={sha} coset_ok={chk['independent']}")
        if it % args.checkpoint_every == 0 or it == args.iterations:
            write_ckpt(done=(it == args.iterations))
            print(f"it={it} cur={cur} best={best} acc={accepted} t={round(time.time()-t_start,1)}s "
                  f"last(k={k},added={len(added)},dt={round(time.time()-t0,2)})", flush=True)
    write_ckpt(done=True)
    summary = {"chain": args.chain, "seed": args.seed, "iterations_run": iterations_run,
               "best_size": int(best), "cur_size": int(cur), "start_size": 134705,
               "gain_over_seed": int(best - 134705), "improved_events": improved_events,
               "elapsed_seconds": round(time.time() - t_start, 2),
               "accepted_moves": accepted, "changed_moves": changed_moves, "new_points_total": new_points_total, "total_added": total_added,
               "total_removed": total_removed}
    with open(AG / f"{args.out_prefix}{args.chain}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print("DONE", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
