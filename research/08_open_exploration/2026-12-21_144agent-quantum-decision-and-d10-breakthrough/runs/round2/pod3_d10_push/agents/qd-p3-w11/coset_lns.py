#!/usr/bin/env python3
"""Round-2 large-neighbourhood search: drop whole cosets / fibre subsets of a
d=10 witness and refill exactly, using the exact cached neighborhood-count
array f_base.

For a removed set R of state points:
  candidate set C(R) = { q : f_base(q) - |N(q) cap R| = 0 }
  (all newly addable points; includes the removed points themselves).
Every q addable to state\\R lies in T = union_{p in R} N(p), and is found as
T[f_base[T] == multiplicity_T].  Then we compute an independent subset of the
candidate graph C(R) (exact conflict graph, bitset randomized greedy + plateau
ILS) and compare its size with |R|.  A positive net gives an explicit improved
full Z7^10 witness, materialized and checked with the independent coset-bitset
checker.

Modes: single (all cosets with fibre<=small-max, plus sampled larger cosets),
pairs, triples, fibre-subset.
"""
import argparse, hashlib, json, sys, time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm
AG = Path(__file__).resolve().parent
N5 = 16807
N10 = 7 ** 10
NEIGH_SIZE = 59049
POW = np.array([7 ** k for k in range(5)], dtype=np.int64)


def dec_le(idx):
    idx = np.asarray(idx, dtype=np.int64)
    return np.stack([(idx // (7 ** k)) % 7 for k in range(5)], axis=-1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--f-file", required=True)
    ap.add_argument("--keys-file", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--mode", choices=["single", "pairs", "triples", "fibre-subset"], required=True)
    ap.add_argument("--small-max", type=int, default=30)
    ap.add_argument("--sample-large", type=int, default=0)
    ap.add_argument("--sample-pairs", type=int, default=0)
    ap.add_argument("--sample-triples", type=int, default=0)
    ap.add_argument("--fibre-subset-trials", type=int, default=0)
    ap.add_argument("--coset-list", default=None, help="comma-separated cosets to try in single mode")
    ap.add_argument("--passes", type=int, default=60)
    ap.add_argument("--plateau-iters", type=int, default=30)
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    t_start = time.time()
    f_base = np.load(args.f_file).reshape(-1)
    state = np.load(args.keys_file).astype(np.int64)
    start_M = len(state)
    m = bm.BlockModel(with_f=False)
    n5 = m.n5
    # digits of 5D indices (big-endian encoding used by keys/f arrays)
    D5 = np.stack([(np.arange(N5, dtype=np.int64) // (7 ** (4 - j))) % 7 for j in range(5)], axis=1).astype(np.int8)

    def neigh10(key):
        x, y = divmod(int(key), N5)
        return (n5[x][:, None].astype(np.int32) * N5 + n5[y][None, :].astype(np.int32)).reshape(-1)

    # cosets and fibres
    xs = state // N5
    # digit decode of x keys (big-endian 5D key) to digits array
    xdig = D5[xs]
    used, counts = np.unique(xs, return_counts=True)
    fibre_sizes = dict(zip(used.tolist(), counts.tolist()))
    print("state M", start_M, "used cosets", len(used), "fibre histogram",
          dict(sorted(Counter(counts.tolist()).items())), flush=True)

    results = []
    best_net = 0
    best_rec = None
    trials_done = 0
    t_trials = time.time()

    def solve_mis(C, passes, plateau_iters):
        m_ = len(C)
        if m_ == 0:
            return 0, np.zeros(0, dtype=np.int64), 'empty'
        C = np.sort(C.astype(np.int64))
        closed = [0] * m_
        if m_ <= 1200:
            Cx = C // N5
            Cy = C % N5
            Dx = D5[Cx].astype(np.int16)
            Dy = D5[Cy].astype(np.int16)
            for i in range(m_):
                dx = (Dx - Dx[i]) % 7
                okx = np.all((dx <= 1) | (dx >= 6), axis=1)
                dy = (Dy - Dy[i]) % 7
                oky = np.all((dy <= 1) | (dy >= 6), axis=1)
                mask = okx & oky
                closed[i] = int.from_bytes(np.packbits(mask, bitorder="little").tobytes(), "little")
        else:
            for i in range(m_):
                nk = neigh10(C[i]).astype(np.int64)
                idx = np.searchsorted(C, nk)
                valid = idx < m_
                idxv = idx[valid]
                nkv = nk[valid]
                matches = idxv[C[idxv] == nkv]
                b = 0
                for j in matches.tolist():
                    b |= (1 << j)
                b |= (1 << i)
                closed[i] = b
        full = (1 << m_) - 1
        if m_ <= 80:
            # exact maximum independent set via MILP (scipy HiGHS)
            try:
                from scipy.optimize import milp, LinearConstraint, Bounds
                import scipy.sparse as sp
                rows = []; cols = []; rr = 0
                for i in range(m_):
                    bits = closed[i] & ~(1 << i)
                    while bits:
                        lsb = bits & -bits
                        j = lsb.bit_length() - 1
                        bits ^= lsb
                        if j > i:
                            rows += [rr, rr]; cols += [i, j]; rr += 1
                if rr:
                    Amat = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(rr, m_)).tocsr()
                    cons = LinearConstraint(Amat, -np.inf, np.ones(rr))
                else:
                    cons = None
                res = milp(c=-np.ones(m_), integrality=np.ones(m_), bounds=Bounds(0, 1),
                           constraints=cons, options={"time_limit": 10.0, "mip_rel_gap": 0.0})
                if res.status == 0 and res.x is not None:
                    sel_idx = np.flatnonzero(np.asarray(res.x) > 0.5).tolist()
                    return len(sel_idx), C[sel_idx], "milp_exact_small"
            except Exception:
                pass
            # fallback: continue to heuristic below
        # randomized greedy passes
        bestc = 0; bestsel = 0
        orders = [np.arange(m_)]
        for p in range(passes):
            orders.append(rng.permutation(m_))
        for p, order in enumerate(orders):
            sel = 0; blocked = 0
            for v in order.tolist():
                if not ((blocked >> v) & 1):
                    sel |= (1 << v)
                    blocked |= closed[v]
            c = sel.bit_count()
            if c > bestc:
                bestc = c; bestsel = sel
        # plateau ILS
        cur = bestc; cur_sel = bestsel
        for it in range(plateau_iters):
            # pick k random selected bits to drop
            bits = cur_sel
            idxs = []
            while bits and len(idxs) < 3:
                lsb = bits & -bits
                idxs.append(lsb.bit_length() - 1)
                bits ^= lsb
            if not idxs:
                break
            k = int(rng.integers(1, len(idxs) + 1))
            drop = rng.choice(idxs, size=k, replace=False).tolist()
            s2 = cur_sel
            for v in drop:
                s2 &= ~(1 << v)
            # blocked by remaining selected
            blocked = 0
            b2 = s2
            while b2:
                lsb = b2 & -b2
                blocked |= closed[lsb.bit_length() - 1]
                b2 ^= lsb
            free = full & ~blocked
            # add random available vertices preserving independence
            order = rng.permutation(m_)
            for v in order.tolist():
                if (free >> v) & 1:
                    s2 |= (1 << v)
                    blocked |= closed[v]
                    free &= ~closed[v]
            c2 = s2.bit_count()
            if c2 >= cur or rng.random() < 0.02:
                cur = c2; cur_sel = s2
                if c2 > bestc:
                    bestc = c2; bestsel = s2
        # extract selected keys
        sel_idx = []
        b = bestsel
        while b:
            lsb = b & -b
            sel_idx.append(lsb.bit_length() - 1)
            b ^= lsb
        return bestc, C[sel_idx], 'heuristic'

    def try_removal(rem, label, extra=None):
        nonlocal trials_done, best_net, best_rec
        t0 = time.time()
        k = len(rem)
        concat = np.empty(k * NEIGH_SIZE, dtype=np.int32)
        for j, p in enumerate(rem):
            concat[j * NEIGH_SIZE:(j + 1) * NEIGH_SIZE] = neigh10(int(p))
        T, counts = np.unique(concat, return_counts=True)
        C = T[f_base[T].astype(np.int64) == counts]
        # candidate independent set
        passes = args.passes if len(C) <= 1500 else max(8, args.passes // 4)
        plat = args.plateau_iters if len(C) <= 1500 else max(3, args.plateau_iters // 4)
        bestc, sel, mis_method = solve_mis(C, passes, plat)
        net = int(bestc) - k
        rec = {"trial": trials_done + 1, "label": label, "removed": k,
               "candidate_addable": int(len(C)), "best_independent_candidates": int(bestc),
               "net_gain": net, "final_M": int(start_M + net),
               "mis_method": mis_method, "seconds": round(time.time() - t0, 2)}
        if extra:
            rec.update(extra)
        rec["_rem"] = rem
        rec["_sel"] = sel
        results.append({kk: vv for kk, vv in rec.items() if not kk.startswith("_")})
        trials_done += 1
        if net > best_net:
            best_net = net
            best_rec = rec
            print("NEW BEST NET", net, "label", label, "removed", k, "cand", len(C),
                  "best", bestc, "final_M", start_M + net, flush=True)
        if net > 0:
            # materialize improved witness
            keep = ~np.isin(state, rem)
            new_keys = np.concatenate([state[keep], sel.astype(np.int64)])
            # decode to coords
            tmp = new_keys.copy()
            arr = np.zeros((len(tmp), 10), dtype=np.int64)
            for j in range(9, -1, -1):
                arr[:, j] = tmp % 7
                tmp //= 7
            import coset_bitset_checker as cbc
            chk, _ = cbc.check_independent(arr)
            wit = {"witness_id": f"qd-p3-w11-r2-lns-{args.tag}-{args.mode}-d10-M{int(len(new_keys))}-v1",
                   "kind": "discrete_z7", "d": 10, "claimed_M": int(len(new_keys)),
                   "points": arr.tolist(),
                   "source": {"pod": "pod3_d10_push", "agent": "qd-p3-w11",
                              "method": f"round2 coset LNS {args.mode} on {args.tag}, label={label}"},
                   "notes": f"dropped {k} points ({label}), refilled {bestc} independent candidates; exact incremental/bitmask checks; coset bitset independent={chk['independent']}"}
            wp = AG / "candidates" / f"lns_{args.tag}_{args.mode}_M{len(new_keys)}_{trials_done}.json"
            with open(wp, "w") as fh:
                json.dump(wit, fh, separators=(",", ":"))
            sha = hashlib.sha256(wp.read_bytes()).hexdigest()
            imp = {"witness_path": str(wp), "d": 10, "M": int(len(new_keys)), "sha256": sha,
                   "coset_bitset_independent": chk["independent"], "bad_fibers": chk["bad_fibers"],
                   "net_gain": net, "label": label, "mode": args.mode, "tag": args.tag}
            with open(AG / f"IMPROVEMENT_FOUND_{args.tag}_lns.json", "w") as fh:
                json.dump(imp, fh, indent=1)
            print("IMPROVEMENT_FOUND", json.dumps(imp), flush=True)
        return net

    def save_out():
        out = {"tag": args.tag, "mode": args.mode, "start_M": start_M,
               "trials_done": trials_done, "best_net_gain": int(best_net),
               "best_final_M": int(start_M + best_net), "bad_net_gain": best_net <= 0,
               "results": results, "elapsed_seconds": round(time.time() - t_start, 2)}
        # omit huge temp? results already stripped
        with open(args.out, "w") as fh:
            json.dump(out, fh, indent=1)

    by_coset = {int(c): state[xs == c] for c in used.tolist()}

    if args.mode == "single":
        if args.coset_list:
            todo = [int(v) for v in args.coset_list.split(",")]
        else:
            small = [c for c in used.tolist() if fibre_sizes[int(c)] <= args.small_max]
            todo = list(small)
            large = [c for c in used.tolist() if fibre_sizes[int(c)] > args.small_max]
            if args.sample_large and large:
                # stratify by fibre size
                bysize = defaultdict(list)
                for c in large:
                    bysize[fibre_sizes[int(c)]].append(c)
                for sz, cs in sorted(bysize.items()):
                    take = min(len(cs), max(1, args.sample_large // len(bysize)) if args.sample_large >= len(bysize) else args.sample_large)
                    chosen = rng.choice(np.array(cs), size=take, replace=False).tolist()
                    todo.extend([int(c) for c in chosen])
        print("single coset trials", len(todo), flush=True)
        for i, c in enumerate(todo):
            try_removal(by_coset[c], f"coset{c}_fibre{len(by_coset[c])}", {"coset": int(c)})
            if (i + 1) % 25 == 0:
                save_out()
                print(f"done {i+1}/{len(todo)} best_net={best_net} t={round(time.time()-t_trials,1)}s", flush=True)
        save_out()

    elif args.mode in ("pairs", "triples", "fibre-subset"):
        nt = args.sample_pairs if args.mode == "pairs" else (args.sample_triples if args.mode == "triples" else args.fibre_subset_trials)
        all_cosets = used.tolist()
        small_cosets = [c for c in all_cosets if fibre_sizes[int(c)] <= args.small_max]
        pool = small_cosets if len(small_cosets) >= 10 else all_cosets
        for t in range(nt):
            if args.mode == "pairs":
                cs = rng.choice(np.array(pool), size=2, replace=False).tolist()
                rem = np.concatenate([by_coset[int(c)] for c in cs])
                label = f"pair_{'-'.join(map(str,map(int,cs)))}"
                extra = {"cosets": [int(c) for c in cs]}
            elif args.mode == "triples":
                cs = rng.choice(np.array(pool), size=3, replace=False).tolist()
                rem = np.concatenate([by_coset[int(c)] for c in cs])
                label = f"triple_{'-'.join(map(str,map(int,cs)))}"
                extra = {"cosets": [int(c) for c in cs]}
            else:
                c = int(rng.choice(np.array(all_cosets)))
                fib = by_coset[c]
                frac = float(rng.choice([0.1, 0.25, 0.5]))
                r = max(1, int(round(frac * len(fib))))
                rem = rng.choice(fib, size=r, replace=False).astype(np.int64)
                label = f"fibresubset_coset{c}_r{r}_off{len(fib)}"
                extra = {"coset": c, "subset_size": r, "fibre_size": int(len(fib))}
            try_removal(rem, label, extra)
            if (t + 1) % 10 == 0:
                save_out()
                print(f"done {t+1}/{nt} best_net={best_net} t={round(time.time()-t_trials,1)}s", flush=True)
        save_out()

    print("FINAL", {"mode": args.mode, "tag": args.tag, "trials": trials_done,
                    "best_net_gain": best_net, "best_final_M": start_M + best_net,
                    "elapsed_seconds": round(time.time() - t_start, 2)}, flush=True)


if __name__ == "__main__":
    main()
