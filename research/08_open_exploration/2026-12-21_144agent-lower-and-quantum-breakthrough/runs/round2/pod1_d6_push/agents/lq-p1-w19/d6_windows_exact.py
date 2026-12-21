"""d=6 exact window release-and-repack screen.

For a deterministic family of structured windows W, let R = I cap W.  Compute
the exact allowed pool pool(R) = {q : N(q) cap I subseteq R} via box-sum of the
release indicator and the precomputed cnt array.  Solve exact MIS on the
conflict graph induced by pool(R) (bitset branch-and-bound for moderate pools,
HiGHS MILP for larger ones).  Any alpha(pool(R)) > |R| yields an improved
point set (explicit coordinates saved).

Writes output_windows_exact.json incrementally.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import lns_engine as E  # noqa: E402
import d6_repack as Rm  # noqa: E402

D = 6
N = 7 ** D


def load_points(path):
    return Rm.load_points(path)


def save_points(path, P):
    Rm.save_points(path, P)


def make_windows(P, rng):
    """Yield (name, R_idx ndarray of indices into P)."""
    M = P.shape[0]
    Iidx = np.arange(M)
    # A. Hamming balls
    for rad, ntrial in ((0, 20), (1, 250), (2, 250), (3, 120), (4, 40)):
        for t in range(ntrial):
            c = rng.integers(0, 7, size=D)
            ham = np.sum(P != c[None, :], axis=1)
            yield f"hamming_r{rad}_t{t}", Iidx[ham <= rad]
    # B. cyclic boxes centered at random c with half-width h in all coords
    for h, ntrial in ((1, 250), (2, 80)):
        for t in range(ntrial):
            c = rng.integers(0, 7, size=D)
            dif = (P - c[None, :] + 3) % 7 - 3
            inb = np.all(np.abs(dif) <= h, axis=1)
            yield f"box_h{h}_t{t}", Iidx[inb]
    # C. asymmetric boxes with side lengths s_j in {1,2,3}, centered at c
    for t in range(400):
        s = rng.integers(1, 4, size=D)
        c = rng.integers(0, 7, size=D)
        # offsets from -floor((s-1)/2) .. +floor(s/2)
        lo = -(s - 1) // 2
        hi = s // 2
        dif = (P - c[None, :]) % 7
        ok = np.ones(M, dtype=bool)
        for j in range(D):
            vals = (np.arange(lo[j], hi[j] + 1)) % 7
            ok &= np.isin(dif[:, j], vals)
        yield f"abox_t{t}", Iidx[ok]
    # D. k-coordinate fibers
    for k, ntrial in ((2, 80), (3, 160), (4, 120)):
        for t in range(ntrial):
            coords = rng.choice(D, size=k, replace=False)
            vals = rng.integers(0, 7, size=k)
            mask = np.ones(M, dtype=bool)
            for cc, vv in zip(coords.tolist(), vals.tolist()):
                mask &= (P[:, cc] == vv)
            yield f"fiber{k}_t{t}", Iidx[mask]
    # E. k nearest I-points (cyclic L_inf distance) to a random center c
    for k in (2, 3, 4, 6, 8, 12, 18, 25, 40, 60):
        for t in range(60):
            c = rng.integers(0, 7, size=D)
            dif = np.abs(P - c[None, :])
            dif = np.minimum(dif, 7 - dif).astype(np.int16)
            dist = dif.max(axis=1)
            order = np.argsort(dist, kind="stable")
            yield f"near{k}_t{t}", order[:k].astype(np.int64)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default=os.path.join(HERE, "start_points.txt"))
    ap.add_argument("--out", dest="out", default=os.path.join(HERE, "output_windows_exact.json"))
    ap.add_argument("--rng-seed", type=int, default=20261221)
    ap.add_argument("--milp-time-limit", type=float, default=60.0)
    args = ap.parse_args()
    t0 = time.time()
    P = load_points(args.inp)
    M = P.shape[0]
    st = E.State(P, D)
    cntf = st.cnt.astype(np.int16).reshape(-1)
    rng = np.random.default_rng(args.rng_seed)
    out = {"input": args.inp, "M": int(M), "rng_seed": args.rng_seed,
           "windows": [], "positives": [], "counts": {}, "elapsed_s": 0}
    n_tot = 0
    n_eval = 0
    n_trivial = 0
    n_bb = 0
    n_milp = 0
    n_gain = 0
    n_open = 0
    hist_k = {}
    hist_pool_minus_k = {}
    for name, R_idx in make_windows(P, rng):
        n_tot += 1
        k = int(len(R_idx))
        if k == 0:
            continue
        mask = np.zeros(N, dtype=bool)
        mask[st.idx[R_idx]] = True
        a = mask.reshape((7,) * D).astype(np.int16)
        for ax in range(D):
            a = a + np.roll(a, 1, axis=ax) + np.roll(a, -1, axis=ax)
        pool = np.flatnonzero(cntf == a.reshape(-1))
        ps = int(pool.size)
        hist_k[str(k)] = hist_k.get(str(k), 0) + 1
        hist_pool_minus_k[str(ps - k)] = hist_pool_minus_k.get(str(ps - k), 0) + 1
        if ps == k:
            n_trivial += 1
            continue
        n_eval += 1
        t1 = time.time()
        method = None
        proved = False
        alpha = None
        chosen_global = None
        extra = {}
        if ps <= 260:
            method = "bitset_bb"
            adj = st.conflict_adj(pool)
            # quick greedy incumbent
            g = E.mis_greedy(ps, adj, rounds=3)
            best, nodes, proved = E.mis_exact(ps, adj, node_limit=3_000_000, init_best=g)
            alpha = len(best)
            if proved:
                chosen_global = pool[np.array(best, dtype=np.int64)]
                n_bb += 1
            extra = {"nodes": nodes}
        if not proved:
            method = "milp"
            Q = E.indices_to_points(pool, D)
            chosen_local, info = Rm.mis_milp(Q, time_limit=args.milp_time_limit)
            n_milp += 1
            alpha = len(chosen_local)
            extra = {"milp": info}
            if info["status"] == 0:
                proved = True
                chosen_global = pool[chosen_local]
            elif info.get("obj") is not None:
                chosen_global = pool[chosen_local]  # incumbent only
        gain = alpha - k
        rec = {"name": name, "k": k, "pool": ps, "alpha": int(alpha),
               "gain": int(gain), "method": method, "proved": bool(proved),
               "elapsed_s": round(time.time() - t1, 3)}
        rec.update(extra)
        if gain > 0:
            # explicit improved set: keep I \ R plus chosen pool points
            rem_mask = np.ones(M, dtype=bool)
            rem_mask[R_idx] = False
            newpts = np.vstack([P[rem_mask], E.indices_to_points(chosen_global, D)])
            rec["new_M"] = int(newpts.shape[0])
            rec["new_points_sha256"] = __import__("hashlib").sha256(
                "\n".join(",".join(map(str, r)) for r in sorted(map(tuple, newpts.tolist()))).encode()
            ).hexdigest()
            wpath = os.path.join(HERE, f"points_M{newpts.shape[0]}.txt")
            Rm.save_points(wpath, newpts)
            rec["saved"] = os.path.basename(wpath)
            out["positives"].append(rec)
            n_gain += 1
            print("POSITIVE", name, "k", k, "pool", ps, "alpha", alpha, "gain", gain,
                  "proved", proved, "saved", wpath, flush=True)
        if not proved and gain <= 0:
            n_open += 1
        out["windows"].append(rec)
        if n_eval % 50 == 0:
            print(f"eval={n_eval} tot={n_tot} k={k} pool={ps} alpha={alpha} gain={gain} "
                  f"method={method} proved={proved} t={time.time()-t0:.1f}s", flush=True)
        if n_eval % 25 == 0:
            out["elapsed_s"] = round(time.time() - t0, 1)
            with open(args.out, "w") as fh:
                json.dump(out, fh, indent=1)
    out["counts"] = {"windows_total": n_tot, "evaluated_nontrivial": n_eval,
                     "trivial_pool_eq_k": n_trivial, "bb_proved": n_bb,
                     "milp_calls": n_milp, "positives": n_gain, "open_unproved": n_open,
                     "k_hist": hist_k, "pool_minus_k_hist": hist_pool_minus_k}
    out["elapsed_s"] = round(time.time() - t0, 1)
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=1)
    print("DONE", out["counts"], "elapsed", out["elapsed_s"], flush=True)


if __name__ == "__main__":
    main()
