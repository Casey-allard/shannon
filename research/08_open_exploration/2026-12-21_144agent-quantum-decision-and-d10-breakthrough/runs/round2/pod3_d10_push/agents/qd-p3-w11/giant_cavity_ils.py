#!/usr/bin/env python3
"""Plateau/force-add iterated local search for maximum independent sets of a
5D allowed set A_x (the giant cavity in coset x after dropping its whole fibre).

Starts from the existing fibre Y_x (an independent subset of A_x of size s).
Move: pick a random outside vertex v with few selected neighbours (t=|N(v)∩S|,
prefer t<=2), add v by removing its t selected neighbours, then greedily
maximalise: repeatedly add random free vertices (no selected neighbour).
Accept if size >= current (plateau random walk) or with small probability for
downhill.  Exact integer bitsets over A_x (m<=16807); all conflict checks exact.

If best size > fibre size, materializes the improved full d10 witness and runs
the independent coset-bitset checker.
"""
import argparse, hashlib, json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm
AG = Path(__file__).resolve().parent
N5 = 16807


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--f-file", required=True)
    ap.add_argument("--keys-file", required=True)
    ap.add_argument("--coset", type=int, required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--iterations", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--tmax", type=int, default=2)
    ap.add_argument("--accept-worse-prob", type=float, default=0.02)
    ap.add_argument("--out", default=None)
    ap.add_argument("--log-every", type=int, default=100)
    ap.add_argument("--random-drop-prob", type=float, default=0.0)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    f_base = np.load(args.f_file).reshape(-1)
    state = np.load(args.keys_file).astype(np.int64)
    m = bm.BlockModel(with_f=False)
    n5 = m.n5
    xs = state // N5
    fib_y = (state[xs == args.coset] - args.coset * N5).astype(np.int64)
    fibre_size = len(fib_y)
    # decode fibre y (big-endian 5D keys) to coordinates for box5
    tmp = fib_y.copy()
    coords = np.zeros((len(tmp), 5), dtype=np.int64)
    for j in range(4, -1, -1):
        coords[:, j] = tmp % 7
        tmp //= 7
    own = bm.box5(coords, dtype=np.int32)
    f_slice = f_base[args.coset * N5:(args.coset + 1) * N5].astype(np.int32)
    A = np.flatnonzero(f_slice - own == 0).astype(np.int64)
    msz = len(A)
    pos = np.full(N5, -1, dtype=np.int32)
    pos[A] = np.arange(msz, dtype=np.int32)
    # closed neighbourhood bitsets over A
    closed = [0] * msz
    for i in range(msz):
        js = pos[n5[A[i]]]
        js = js[js >= 0]
        mask = np.zeros(msz, dtype=bool)
        mask[js] = True
        closed[i] = int.from_bytes(np.packbits(mask, bitorder="little").tobytes(), "little")
    adjopen = [closed[i] & ~(1 << i) for i in range(msz)]
    full = (1 << msz) - 1
    # initial S = fibre Y_x (mapped into A indices)
    S = 0
    for y in fib_y.tolist():
        i = int(pos[y])
        assert i >= 0
        S |= (1 << i)
    assert S.bit_count() == fibre_size
    # sanity: S independent and maximal? check
    # (we trust state maximality but verify independent)
    def is_independent(sel_int):
        b = sel_int
        while b:
            lsb = b & -b
            i = lsb.bit_length() - 1
            b ^= lsb
            if adjopen[i] & sel_int:
                return False
        return True

    def maximalize(S_in):
        Nunion = 0
        b = S_in
        while b:
            lsb = b & -b
            Nunion |= closed[lsb.bit_length() - 1]
            b ^= lsb
        free = full & ~Nunion
        S2 = S_in
        added = 0
        while free:
            # extract indices of free set
            idxs = []
            b = free
            while b:
                lsb = b & -b
                idxs.append(lsb.bit_length() - 1)
                b ^= lsb
            # random order
            for v in rng.permutation(np.array(idxs, dtype=np.int64)).tolist():
                if (free >> v) & 1:
                    S2 |= (1 << v)
                    free &= ~closed[v]
                    added += 1
        return S2, added

    cur = fibre_size
    curS = S
    best = cur
    bestS = S
    iters_run = 0
    improvements = []
    for it in range(1, args.iterations + 1):
        iters_run = it
        if rng.random() < args.random_drop_prob:
            # perturbation: drop a random subset of 2..15 selected vertices, then maximalize
            sel_list = []
            bb = curS
            while bb:
                lsb = bb & -bb
                sel_list.append(lsb.bit_length() - 1)
                bb ^= lsb
            kd = int(rng.integers(2, min(16, len(sel_list)) + 1))
            drop = rng.choice(np.array(sel_list, dtype=np.int64), size=kd, replace=False).tolist()
            S2 = curS
            for vv in drop:
                S2 &= ~(1 << vv)
            S2, _added = maximalize(S2)
        else:
            # pick a random outside vertex with small selected-neighbour count
            v = None
            t = None
            for _try in range(80):
                cand = int(rng.integers(msz))
                if (curS >> cand) & 1:
                    continue
                tt = (adjopen[cand] & curS).bit_count()
                if tt <= args.tmax:
                    v = cand; t = tt; break
                if v is None:
                    v = cand; t = tt
            if v is None:
                continue
            S2 = curS & ~adjopen[v]
            S2 |= (1 << v)
            S2, _added = maximalize(S2)
        c2 = S2.bit_count()
        accept = (c2 >= cur) or (rng.random() < args.accept_worse_prob)
        if accept:
            cur = c2; curS = S2
            if c2 > best:
                best = c2; bestS = S2
                improvements.append({"iteration": it, "size": int(best), "seconds": round(time.time() - t0, 2)})
                print(f"NEW BEST it={it} size={best} fibre={fibre_size} net={best-fibre_size}", flush=True)
        if args.log_every and it % args.log_every == 0:
            print(f"it={it} cur={cur} best={best} t={round(time.time()-t0,1)}s", flush=True)
    # extract selected y
    sel_idx = []
    b = bestS
    while b:
        lsb = b & -b
        sel_idx.append(lsb.bit_length() - 1)
        b ^= lsb
    sel_y = [int(A[i]) for i in sel_idx]
    indep_ok = is_independent(bestS)
    out = {"tag": args.tag, "coset": int(args.coset), "fibre_size": int(fibre_size),
           "allowed_size": int(msz), "iterations_run": iters_run,
           "best_independent": int(best), "net_gain": int(best - fibre_size),
           "improved": bool(best > fibre_size), "selected_y": sel_y,
           "independent_check_internal": bool(indep_ok),
           "improvements": improvements,
           "seconds": round(time.time() - t0, 2), "seed": args.seed,
           "tmax": args.tmax, "accept_worse_prob": args.accept_worse_prob,
           "random_drop_prob": args.random_drop_prob}
    flag = False
    if best > fibre_size:
        # materialize improved full witness: replace fibre with sel_y
        keep = ~np.isin(state, state[xs == args.coset])
        new_keys = np.concatenate([state[keep], np.array([args.coset * N5 + y for y in sel_y], dtype=np.int64)])
        tmp = new_keys.copy()
        arr = np.zeros((len(tmp), 10), dtype=np.int64)
        for j in range(9, -1, -1):
            arr[:, j] = tmp % 7
            tmp //= 7
        import coset_bitset_checker as cbc
        chk, _ = cbc.check_independent(arr)
        wit = {"witness_id": f"qd-p3-w11-r2-giantcav-{args.tag}-coset{args.coset}-d10-M{int(len(new_keys))}-v1",
               "kind": "discrete_z7", "d": 10, "claimed_M": int(len(new_keys)),
               "points": arr.tolist(),
               "source": {"pod": "pod3_d10_push", "agent": "qd-p3-w11",
                          "method": f"round2 giant-cavity MIS ILS replacing fibre of coset {args.coset} in {args.tag}"},
               "notes": f"fibre {fibre_size} -> independent set {best} in allowed set {msz}; exact bitset ILS; coset-bitset independent={chk['independent']} bad_fibers={chk['bad_fibers']}"}
        wp = AG / "candidates" / f"giantcav_{args.tag}_coset{args.coset}_M{len(new_keys)}.json"
        with open(wp, "w") as fh:
            json.dump(wit, fh, separators=(",", ":"))
        sha = hashlib.sha256(wp.read_bytes()).hexdigest()
        out["candidate_witness_path"] = str(wp)
        out["candidate_sha256"] = sha
        out["coset_bitset_independent"] = bool(chk["independent"])
        out["bad_fibers"] = int(chk["bad_fibers"])
        out["M_candidate"] = int(len(new_keys))
        flag = True
        with open(AG / f"IMPROVEMENT_FOUND_{args.tag}_giantcav.json", "w") as fh:
            json.dump({"witness_path": str(wp), "d": 10, "M": int(len(new_keys)), "sha256": sha,
                       "coset_bitset_independent": chk["independent"], "coset": int(args.coset),
                       "tag": args.tag}, fh, indent=1)
        print("IMPROVEMENT", out["M_candidate"], "coset", args.coset, "sha", sha, "coset_ok", chk["independent"], flush=True)
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(out, fh, indent=1)
    print("RESULT", {k: v for k, v in out.items() if k != "selected_y"}, flush=True)


if __name__ == "__main__":
    main()
