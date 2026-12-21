"""d=6 zero-conflict packing search: guided ruin-and-recreate with SA acceptance.

State is always a zero-conflict independent set S in Z_7^6 (occ field + exact box
conflict-count field F).  A move picks a low-F free target site x, removes its
F[x] blockers (optionally extra random points), then greedily refills the freed
zero-conflict candidate set to maximality.  Net size gains are accepted always;
equal-size moves and size losses are accepted with finite-temperature / plateau
probabilities (reheating schedule optional).  Every new best is written as a
candidate witness immediately and later checked by verify_witness.py.

Run with the locked environment (see README.md).
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d6_M1118.txt"
D = 6
N = 7 ** D
POW7 = (7 ** np.arange(D, dtype=np.int64))


def digits_of(flat):
    flat = np.asarray(flat, dtype=np.int64)
    return ((flat[:, None] // POW7[None, :]) % 7).astype(np.int64)


def flat_of(digits):
    return (np.asarray(digits, dtype=np.int64) @ POW7)


def load_seed_flat():
    pts = []
    with open(SEED, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append([int(x) for x in s.split()])
    a = np.array(sorted(pts), dtype=np.int64)
    return flat_of(a)


def box_sum(occ):
    F6 = occ.astype(np.int16).reshape((7,) * D)
    for ax in range(D):
        F6 = np.roll(F6, 1, axis=ax) + F6 + np.roll(F6, -1, axis=ax)
    return F6.reshape(-1)


def save_candidate(pts_flat, rng_seed, iters, outdir, best=False):
    pts = sorted(map(tuple, digits_of(pts_flat).tolist()))
    M = len(pts)
    obj = {
        "witness_id": f"pod1-d6-M{M}-lns-seed{rng_seed}-it{iters}",
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": M,
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod1_lower_records",
            "agent": "lq-p1-w08",
            "method": "guided ruin-and-recreate LNS + SA acceptance (d=6)",
        },
        "notes": (
            "CANDIDATE from lns_d6.py; status is unverified until "
            "verify_witness.py reports two independent exact zero-conflict checks. "
            f"rng_seed={rng_seed}, iteration={iters}."
        ),
    }
    (outdir / "candidates").mkdir(exist_ok=True)
    p = outdir / "candidates" / f"cand_d6_M{M}_seed{rng_seed}_it{iters}.json"
    p.write_text(json.dumps(obj, separators=(",", ":")))
    return p, pts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=600.0)
    ap.add_argument("--rng-seed", type=int, default=1)
    ap.add_argument("--out", type=str, default=str(HERE))
    ap.add_argument("--kmax", type=int, default=4)
    ap.add_argument("--kprobs", type=str, default="0.4,0.3,0.2,0.1")
    ap.add_argument("--extra-prob", type=float, default=0.0)
    ap.add_argument("--extra-max", type=int, default=3)
    ap.add_argument("--p-equal", type=float, default=0.5)
    ap.add_argument("--temp-low", type=float, default=0.35)
    ap.add_argument("--temp-high", type=float, default=1.5)
    ap.add_argument("--reheat-iters", type=int, default=0,
                    help="if >0, cycle temperature geometrically over this many iters")
    ap.add_argument("--damage-prob", type=float, default=0.5)
    ap.add_argument("--damage-sample", type=int, default=8)
    ap.add_argument("--init-npy", type=str, default="")
    ap.add_argument("--log-every", type=float, default=10.0)
    ap.add_argument("--tag", type=str, default="")
    args = ap.parse_args()

    outdir = Path(args.out)
    (outdir / "logs").mkdir(exist_ok=True)
    (outdir / "candidates").mkdir(exist_ok=True)

    nbr_path = HERE / "tmp" / "nbr_d6.npy"
    if not nbr_path.exists():
        # build the (N,729) int32 box-neighbour table (343 MB) once in tmp/
        import itertools
        (HERE / "tmp").mkdir(exist_ok=True)
        idx = np.arange(N, dtype=np.int64)
        digs = ((idx[:, None] // POW7[None, :]) % 7).astype(np.int8)
        offs = np.array([o for o in itertools.product((-1, 0, 1), repeat=D)],
                        dtype=np.int8)
        nbr_b = np.empty((N, 729), dtype=np.int32)
        for s in range(0, N, 4096):
            e = min(s + 4096, N)
            nd = (digs[s:e, None, :].astype(np.int16) + offs[None, :, :]) % 7
            nbr_b[s:e] = (nd.astype(np.int64) @ POW7).astype(np.int32)
        np.save(nbr_path, nbr_b)
        del nbr_b, digs
    nbr = np.load(nbr_path, mmap_mode="r")
    assert nbr.shape == (N, 729)

    if args.init_npy:
        flat = np.load(args.init_npy).astype(np.int64)
    else:
        flat = load_seed_flat()
    flat = np.unique(flat)
    M0 = len(flat)
    occ = np.zeros(N, dtype=bool)
    occ[flat] = True
    F = box_sum(occ)
    assert int(F[flat].min()) == 1 and int(F[flat].max()) == 1, "initial state not independent"

    rng = np.random.default_rng(args.rng_seed)
    kprobs = [float(x) for x in args.kprobs.split(",")]
    kprobs = kprobs[: args.kmax]
    if len(kprobs) < args.kmax:
        kprobs = kprobs + [0.0] * (args.kmax - len(kprobs))
    s = sum(kprobs)
    kprobs = [x / s for x in kprobs]
    kcum = np.cumsum(kprobs)

    pts_flat = flat.copy()
    M = M0
    best_M = M
    best_pts = pts_flat.copy()
    t_start = time.time()
    last_log = t_start
    iters = 0
    acc_improve = acc_equal = acc_worse = rejects = 0
    delta_hist = {}
    improve_hist = []
    best_pot = None
    tag = ("_" + args.tag) if args.tag else ""
    logpath = outdir / "logs" / f"lns_seed{args.rng_seed}{tag}.jsonl"
    logf = open(logpath, "a", encoding="utf-8")
    empty_wall = 0

    def log(rec):
        rec["t"] = round(time.time() - t_start, 3)
        logf.write(json.dumps(rec) + "\n")
        logf.flush()

    log({"event": "start", "rng_seed": args.rng_seed, "M0": M0,
         "kmax": args.kmax, "kprobs": kprobs, "p_equal": args.p_equal,
         "temp_low": args.temp_low, "temp_high": args.temp_high,
         "reheat_iters": args.reheat_iters, "extra_prob": args.extra_prob,
         "damage_prob": args.damage_prob, "damage_sample": args.damage_sample,
         "init_npy": args.init_npy})

    while True:
        if (iters & 127) == 0:
            now = time.time()
            if now - t_start >= args.seconds:
                break
            if now - last_log >= args.log_every:
                log({"event": "status", "iters": iters, "M": M, "best_M": best_M,
                     "rate": round(iters / (now - t_start), 1),
                     "acc_improve": acc_improve, "acc_equal": acc_equal,
                     "acc_worse": acc_worse, "rejects": rejects,
                     "best_pot": best_pot})
                last_log = now
        iters += 1

        # --- choose low-F free target site x ---
        lowmask = (F >= 1) & (F <= args.kmax) & (~occ)
        low = np.flatnonzero(lowmask)
        if len(low) == 0:
            # no low-F target; attempt random occupied kick
            empty_wall += 1
            R = pts_flat[rng.choice(len(pts_flat), size=min(args.kmax + 1, len(pts_flat)),
                                    replace=False)]
        else:
            r = rng.random()
            kc = int(np.searchsorted(kcum, r)) + 1
            if kc > args.kmax:
                kc = args.kmax
            fv = F[low]
            lowk = low[fv == kc]
            if len(lowk) == 0:
                lowk = low
            x = int(lowk[rng.integers(len(lowk))])
            nb = np.asarray(nbr[x])
            R = nb[occ[nb]].astype(np.int64)
            if args.extra_prob > 0 and rng.random() < args.extra_prob:
                n_extra = int(rng.integers(1, args.extra_max + 1))
                rset = set(R.tolist())
                for _ in range(n_extra):
                    cand = int(pts_flat[rng.integers(len(pts_flat))])
                    if cand not in rset:
                        rset.add(cand)
                        R = np.append(R, cand)
        k = len(R)

        # --- remove R ---
        for p in R.tolist():
            occ[p] = False
            F[np.asarray(nbr[p])] -= 1

        # --- candidate zero-conflict free sites ---
        Z = np.flatnonzero((F == 0) & (~occ))

        # --- greedy refill (random / min-damage sampling) ---
        isZ = np.zeros(N, dtype=bool)
        if len(Z):
            isZ[Z] = True
            alive = Z
        else:
            alive = Z
        added = []
        while len(alive):
            if (args.damage_prob > 0 and len(alive) > 1
                    and rng.random() < args.damage_prob):
                s = min(args.damage_sample, len(alive))
                idxs = rng.choice(len(alive), size=s, replace=False)
                cand = alive[idxs]
                # damage = number of currently alive candidates in q+B
                dmg = np.fromiter((int(isZ[np.asarray(nbr[int(c)])].sum())
                                   for c in cand), dtype=np.int64, count=s)
                q = int(cand[int(np.argmin(dmg))])
            else:
                q = int(alive[rng.integers(len(alive))])
            added.append(q)
            isZ[np.asarray(nbr[q])] = False
            alive = alive[isZ[alive]]
        n_added = len(added)
        net = n_added - k
        delta_hist[net] = delta_hist.get(net, 0) + 1

        # --- acceptance ---
        if net > 0:
            accept = True
            acc_improve += 1
        elif net == 0:
            accept = rng.random() < args.p_equal
            if accept:
                acc_equal += 1
            else:
                rejects += 1
        else:
            if args.reheat_iters > 0:
                phase = (iters % args.reheat_iters) / float(args.reheat_iters)
                T = args.temp_low * (args.temp_high / args.temp_low) ** phase
            else:
                T = args.temp_low
            accept = rng.random() < math.exp(net / max(T, 1e-9))
            if accept:
                acc_worse += 1
            else:
                rejects += 1

        if accept:
            for q in added:
                occ[q] = True
                F[np.asarray(nbr[q])] += 1
            Rset = R
            keep = ~np.isin(pts_flat, Rset)
            pts_flat = np.concatenate([pts_flat[keep], np.array(added, dtype=np.int64)])
            M = len(pts_flat)
            if M > best_M:
                best_M = M
                best_pts = pts_flat.copy()
                p, _ = save_candidate(best_pts, args.rng_seed, iters, outdir)
                np.save(outdir / "logs" / f"lns_best_seed{args.rng_seed}{tag}.npy", best_pts)
                improve_hist.append({"iter": iters, "M": M, "t": time.time() - t_start})
                log({"event": "improve", "iter": iters, "M": M, "best_M": best_M,
                     "candidate": str(p), "k": k, "n_added": n_added})
        else:
            for p in R.tolist():
                occ[p] = True
                F[np.asarray(nbr[p])] += 1

        # occasional potential diagnostic
        if (iters & 1023) == 0:
            pot = int(np.sum((F == 1) & (~occ)))
            if best_pot is None or pot > best_pot:
                best_pot = pot

    elapsed = time.time() - t_start
    summary = {
        "event": "done",
        "rng_seed": args.rng_seed,
        "seconds": round(elapsed, 3),
        "iters": iters,
        "rate": round(iters / elapsed, 1),
        "M0": M0,
        "final_M": M,
        "best_M": best_M,
        "acc_improve": acc_improve,
        "acc_equal": acc_equal,
        "acc_worse": acc_worse,
        "rejects": rejects,
        "improvements": improve_hist,
        "delta_hist": {str(k): v for k, v in sorted(delta_hist.items())},
        "best_pot": best_pot,
        "args": vars(args),
    }
    log(summary)
    logf.close()
    if best_M > M0:
        np.save(outdir / "logs" / f"lns_best_seed{args.rng_seed}{tag}.npy", best_pts)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
