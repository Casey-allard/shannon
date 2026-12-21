#!/usr/bin/env python3
"""Round-2 sparse randomized drop-and-refill ILS around a d=10 witness
(either the 134753 canonical-PS witness or the 134705 seed), exact integer
neighborhood-count maintenance.

Same exact move engine as round-1 ils_search.py, generalized to start from an
arbitrary cached state (keys + int16 f array) and with optional bias toward
points whose ORIGINAL first-layer coset fiber size is <= --bias-fiber-max.

Every accepted state is exactly independent: a candidate is added only when
f_S(q)==0 and f_S is updated incrementally on N(q).
"""
import argparse, hashlib, json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
AG = Path(__file__).resolve().parent
N5 = 16807
N10 = 7 ** 10
NEIGH_SIZE = 243 * 243


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--f-file", required=True)
    ap.add_argument("--keys-file", required=True)
    ap.add_argument("--start-M", type=int, required=True)
    ap.add_argument("--tag", default="w02")
    ap.add_argument("--chain", type=int, default=1)
    ap.add_argument("--iterations", type=int, default=500)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--kmin", type=int, default=1)
    ap.add_argument("--kmax", type=int, default=12)
    ap.add_argument("--bias", type=float, default=0.0)
    ap.add_argument("--bias-fiber-max", type=int, default=0)
    ap.add_argument("--exclude-removed-prob", type=float, default=0.0)
    ap.add_argument("--accept-worse-prob", type=float, default=0.0)
    ap.add_argument("--checkpoint-every", type=int, default=25)
    ap.add_argument("--out-prefix", default="ils2")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    t_start = time.time()
    f = np.load(args.f_file).reshape(-1).copy()
    state = np.load(args.keys_file).astype(np.int64)
    start_size = len(state)
    assert start_size == args.start_M, (start_size, args.start_M)
    # neighbor table in the same big-endian encoding as the flat keys
    import block_model as bm
    m = bm.BlockModel(with_f=False)
    n5 = m.n5

    # optional bias mask over CURRENT state points: original coset fiber size <= threshold
    def neigh(key):
        x, y = divmod(int(key), N5)
        return (n5[x][:, None].astype(np.int32) * N5 + n5[y][None, :].astype(np.int32)).reshape(-1)

    cur = start_size
    best = cur
    best_keys = None
    iterations_run = 0
    total_added = total_removed = accepted = changed_moves = new_points_total = 0
    improved_events = []
    log_path = AG / f"{args.out_prefix}_{args.tag}_chain{args.chain}_log.txt"
    ckpt_path = AG / f"{args.out_prefix}_{args.tag}_chain{args.chain}_checkpoint.json"
    if log_path.exists():
        log_path.unlink()

    def log(msg):
        with open(log_path, "a") as fh:
            fh.write(msg + "\n")

    def write_ckpt(done=False):
        obj = {"tag": args.tag, "chain": args.chain, "seed": args.seed,
               "iterations_run": iterations_run, "iterations_target": args.iterations,
               "start_size": int(start_size), "cur_size": int(cur), "best_size": int(best),
               "accepted_moves": accepted, "changed_moves": changed_moves,
               "new_points_total": new_points_total, "total_added": total_added,
               "total_removed": total_removed, "improved_events": improved_events,
               "elapsed_seconds": round(time.time() - t_start, 2), "done": done,
               "kmin": args.kmin, "kmax": args.kmax, "bias": args.bias,
               "bias_fiber_max": args.bias_fiber_max,
               "exclude_removed_prob": args.exclude_removed_prob,
               "accept_worse_prob": args.accept_worse_prob}
        with open(ckpt_path, "w") as fh:
            json.dump(obj, fh, indent=1)

    log(f"START tag={args.tag} chain={args.chain} seed={args.seed} iters={args.iterations} "
        f"k=[{args.kmin},{args.kmax}] bias={args.bias} bias_fiber_max={args.bias_fiber_max} "
        f"start_size={start_size}")

    for it in range(1, args.iterations + 1):
        t0 = time.time()
        k = int(rng.integers(args.kmin, args.kmax + 1))
        n = len(state)
        idx = None
        if args.bias > 0 and args.bias_fiber_max > 0 and rng.random() < args.bias:
            # compute original fiber sizes for state cosets
            xs = state // N5
            used_x, inv = np.unique(xs, return_inverse=True)
            # fiber sizes in the state
            counts_by_x = np.bincount(inv, minlength=len(used_x))
            xsizes = np.empty(N5, dtype=np.int32)
            xsizes[used_x] = counts_by_x
            # mask: points in current state whose current coset is small (<= threshold)
            small = xsizes[xs] <= args.bias_fiber_max
            ridx = np.flatnonzero(small)
            if len(ridx) >= k:
                idx = rng.choice(ridx, size=k, replace=False)
        if idx is None:
            idx = rng.choice(n, size=k, replace=False)
        rem = state[idx]
        concat = np.empty(k * NEIGH_SIZE, dtype=np.int32)
        for j, p in enumerate(rem):
            concat[j * NEIGH_SIZE:(j + 1) * NEIGH_SIZE] = neigh(int(p))
        T, counts = np.unique(concat, return_counts=True)
        for p in rem:
            f[neigh(int(p))] -= 1
        cand = T[f[T] == 0].astype(np.int64)
        if args.exclude_removed_prob > 0 and len(cand):
            remset = set(int(p) for p in rem)
            keep = np.ones(len(cand), dtype=bool)
            for i in range(len(cand)):
                c = int(cand[i])
                if c in remset and rng.random() < args.exclude_removed_prob:
                    keep[i] = False
            cand = cand[keep]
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
            canddir = AG / "candidates"
            canddir.mkdir(exist_ok=True)
            kk = best_keys.copy()
            arr = np.zeros((len(kk), 10), dtype=np.int64)
            tmp = kk.copy()
            for j in range(9, -1, -1):
                arr[:, j] = tmp % 7
                tmp //= 7
            wit = {
                "witness_id": f"qd-p3-w11-r2-ils-{args.tag}-chain{args.chain}-d10-M{int(best)}-v1",
                "kind": "discrete_z7", "d": 10, "claimed_M": int(best),
                "points": arr.tolist(),
                "source": {"pod": "pod3_d10_push", "agent": "qd-p3-w11",
                           "method": f"round2 sparse {args.tag} drop-and-refill ILS chain {args.chain}"},
                "notes": f"found at iteration {it}; search started from {args.tag} M={start_size}; exact incremental neighborhood counts; independent coset-bitset verification follows",
            }
            wpath = canddir / f"ils2_{args.tag}_chain{args.chain}_d10_M{int(best)}.json"
            with open(wpath, "w") as fh:
                json.dump(wit, fh, separators=(",", ":"))
            sha = hashlib.sha256(wpath.read_bytes()).hexdigest()
            import coset_bitset_checker as cbc
            chk, _ = cbc.check_independent(arr)
            imp = {"witness_path": str(wpath), "d": 10, "M": int(best), "sha256": sha,
                   "coset_bitset_independent": chk["independent"], "bad_fibers": chk["bad_fibers"],
                   "iteration": it, "chain": args.chain, "tag": args.tag,
                   "start_size": int(start_size)}
            with open(AG / f"IMPROVEMENT_FOUND_{args.tag}.json", "w") as fh:
                json.dump(imp, fh, indent=1)
            log(f"IMPROVEMENT it={it} size={best} path={wpath} sha={sha} coset_ok={chk['independent']}")
        if it % args.checkpoint_every == 0 or it == args.iterations:
            write_ckpt(done=(it == args.iterations))
            print(f"it={it} cur={cur} best={best} acc={accepted} t={round(time.time()-t_start,1)}s "
                  f"last(k={k},added={len(added)},dt={round(time.time()-t0,2)})", flush=True)
    write_ckpt(done=True)
    summary = {"tag": args.tag, "chain": args.chain, "seed": args.seed,
               "iterations_run": iterations_run, "start_size": int(start_size),
               "best_size": int(best), "cur_size": int(cur),
               "gain_over_start": int(best - start_size), "improved_events": improved_events,
               "elapsed_seconds": round(time.time() - t_start, 2),
               "accepted_moves": accepted, "changed_moves": changed_moves,
               "new_points_total": new_points_total,
               "total_added": total_added, "total_removed": total_removed}
    with open(AG / f"{args.out_prefix}_{args.tag}_chain{args.chain}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print("DONE", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
