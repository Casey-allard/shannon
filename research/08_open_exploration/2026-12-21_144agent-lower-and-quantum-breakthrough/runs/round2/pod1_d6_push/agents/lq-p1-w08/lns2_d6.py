"""Round-2 d=6 LNS (fast precomputed-neighbour version).

State is always a 0-conflict independent set in Z_7^6 (occ + exact box conflict
count F).  Moves:
  * ball(v): remove all blockers of a low-F free site v, then greedily refill;
  * rand(k): remove k random occupied points, then greedily refill;
  * local(v,k): blockers of a low-F site plus k random extra points, refill.
Accepted if refill size >= removed size (plateau walk); gains update best_M and
are written immediately as candidate witnesses (later exact-verified).
"""
import argparse
import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
D = 6
N = 7 ** D
POW7 = (7 ** np.arange(D, dtype=np.int64))
DEFAULT_START = CAMP / "runs" / "round2" / "pod1_d6_push" / "START_d6_M1120.json"


def digits_of(flat):
    flat = np.asarray(flat, dtype=np.int64)
    return ((flat[:, None] // POW7[None, :]) % 7).astype(np.int64)


def flat_of(digits):
    return (np.asarray(digits, dtype=np.int64) @ POW7)


def load_start(path):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    pts = np.array(sorted(data["points"]), dtype=np.int64)
    assert data.get("d") == D
    return flat_of(pts), data


def ensure_nbr(tmpdir):
    p = Path(tmpdir) / "nbr_d6.npy"
    if p.exists():
        return np.load(p, mmap_mode="r")
    p.parent.mkdir(parents=True, exist_ok=True)
    idx = np.arange(N, dtype=np.int64)
    digs = ((idx[:, None] // POW7[None, :]) % 7).astype(np.int8)
    offs = np.array([o for o in itertools.product((-1, 0, 1), repeat=D)], dtype=np.int8)
    nbr_b = np.empty((N, 729), dtype=np.int32)
    for s in range(0, N, 4096):
        e = min(s + 4096, N)
        nd = (digs[s:e, None, :].astype(np.int16) + offs[None, :, :]) % 7
        nbr_b[s:e] = (nd.astype(np.int64) @ POW7).astype(np.int32)
    np.save(p, nbr_b)
    return np.load(p, mmap_mode="r")


def box_sum(occ):
    F6 = occ.astype(np.int16).reshape((7,) * D)
    for ax in range(D):
        F6 = np.roll(F6, 1, axis=ax) + F6 + np.roll(F6, -1, axis=ax)
    return F6.reshape(-1)


def save_candidate(pts_flat, rng_seed, iters, outdir, tag):
    pts = sorted(map(tuple, digits_of(pts_flat).tolist()))
    M = len(pts)
    obj = {
        "witness_id": f"pod1-d6-M{M}-r2lns-{tag}-seed{rng_seed}-it{iters}",
        "kind": "discrete_z7",
        "d": D,
        "claimed_M": M,
        "points": [list(p) for p in pts],
        "source": {
            "pod": "pod1_d6_push",
            "agent": "lq-p1-w08",
            "method": "round-2 fast LNS (ball/rand/local ruin + greedy refill, precomputed neighbour table)",
        },
        "notes": (f"Round-2 candidate from lns2_d6.py; unverified until exact checks. "
                  f"rng_seed={rng_seed}, iter={iters}, tag={tag}."),
    }
    (outdir / "candidates").mkdir(exist_ok=True)
    p = outdir / "candidates" / f"cand_d6_M{M}_{tag}_seed{rng_seed}_it{iters}.json"
    p.write_text(json.dumps(obj, separators=(",", ":")))
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=600.0)
    ap.add_argument("--rng-seed", type=int, default=1)
    ap.add_argument("--start", type=str, default=str(DEFAULT_START))
    ap.add_argument("--init-npy", type=str, default="")
    ap.add_argument("--out", type=str, default=str(HERE))
    ap.add_argument("--kmin", type=int, default=4)
    ap.add_argument("--kmax", type=int, default=40)
    ap.add_argument("--ball-prob", type=float, default=0.55)
    ap.add_argument("--rand-prob", type=float, default=0.30)
    ap.add_argument("--ball-fmin", type=int, default=2)
    ap.add_argument("--ball-fmax", type=int, default=9)
    ap.add_argument("--local-fmax", type=int, default=12)
    ap.add_argument("--local-extra-max", type=int, default=20)
    ap.add_argument("--tries", type=int, default=2)
    ap.add_argument("--damage-prob", type=float, default=0.20)
    ap.add_argument("--damage-sample", type=int, default=4)
    ap.add_argument("--p-loss", type=float, default=0.0)
    ap.add_argument("--temp-loss", type=float, default=0.6)
    ap.add_argument("--log-every", type=float, default=15.0)
    ap.add_argument("--tag", type=str, default="r2")
    args = ap.parse_args()

    outdir = Path(args.out)
    (outdir / "logs").mkdir(parents=True, exist_ok=True)
    (outdir / "candidates").mkdir(exist_ok=True)
    (outdir / "tmp").mkdir(exist_ok=True)
    nbr = ensure_nbr(outdir / "tmp")

    if args.init_npy:
        flat = np.unique(np.load(args.init_npy).astype(np.int64))
    else:
        flat, _ = load_start(args.start)
    M0 = len(flat)
    occ = np.zeros(N, dtype=bool)
    occ[flat] = True
    F = box_sum(occ)
    assert int(F[flat].min()) == 1 and int(F[flat].max()) == 1, "initial state not independent"
    rng = np.random.default_rng(args.rng_seed)

    pts = flat.copy()
    flat2idx = {int(v): i for i, v in enumerate(pts.tolist())}
    M = M0
    best_M = M
    best_pts = pts.copy()
    t_start = time.time()
    last_log = t_start
    iters = 0
    accepted = 0
    gains = 0
    rejects = 0
    delta_hist = {}
    gains_log = []
    tag = args.tag
    logpath = outdir / "logs" / f"lns2_{tag}_seed{args.rng_seed}.jsonl"
    logf = open(logpath, "a", encoding="utf-8")

    def log(rec):
        rec["t"] = round(time.time() - t_start, 3)
        logf.write(json.dumps(rec) + "\n")
        logf.flush()

    log({"event": "start", "rng_seed": args.rng_seed, "M0": M0, "args": vars(args)})

    while True:
        if (iters & 127) == 0:
            now = time.time()
            if now - t_start >= args.seconds:
                break
            if now - last_log >= args.log_every:
                log({"event": "status", "iters": iters, "M": M, "best_M": best_M,
                     "rate": round(iters / (now - t_start), 1),
                     "accepted": accepted, "gains": gains, "rejects": rejects})
                last_log = now
        iters += 1
        u = rng.random()
        R = None
        if u < args.ball_prob:
            v = -1
            for _ in range(80):
                cand = int(rng.integers(0, N))
                fv = int(F[cand])
                if args.ball_fmin <= fv <= args.ball_fmax and not occ[cand]:
                    v = cand
                    break
            if v < 0:
                continue
            nb = np.asarray(nbr[v])
            R = nb[occ[nb]].astype(np.int64)
        elif u < args.ball_prob + args.rand_prob and M > 0:
            k = int(rng.integers(args.kmin, args.kmax + 1))
            k = min(k, M)
            R = rng.choice(pts, size=k, replace=False).astype(np.int64)
        else:
            v = -1
            for _ in range(40):
                cand = int(rng.integers(0, N))
                fv = int(F[cand])
                if 2 <= fv <= args.local_fmax and not occ[cand]:
                    v = cand
                    break
            if v < 0:
                continue
            nb = np.asarray(nbr[v])
            R = list(nb[occ[nb]].tolist())
            rset = set(R)
            n_extra = int(rng.integers(1, args.local_extra_max + 1))
            for _ in range(n_extra):
                c = int(pts[rng.integers(M)])
                if c not in rset:
                    rset.add(c)
                    R.append(c)
            R = np.array(R, dtype=np.int64)
        if R is None or len(R) == 0:
            continue
        k = len(R)

        # remove
        for p in R.tolist():
            occ[p] = False
            F[np.asarray(nbr[p])] -= 1

        C = np.flatnonzero((F == 0) & (~occ))
        if len(C) == 0:
            for p in R.tolist():
                occ[p] = True
                F[np.asarray(nbr[p])] += 1
            rejects += 1
            continue

        best_added = []
        for tr in range(args.tries):
            isZ = np.zeros(N, dtype=bool)
            isZ[C] = True
            alive = C
            added = []
            while len(alive):
                if (args.damage_prob > 0 and len(alive) > 1
                        and rng.random() < args.damage_prob):
                    s = min(args.damage_sample, len(alive))
                    idxs = rng.choice(len(alive), size=s, replace=False)
                    cand = alive[idxs]
                    dmg = np.fromiter((int(isZ[np.asarray(nbr[int(c)])].sum())
                                       for c in cand), dtype=np.int64, count=s)
                    q = int(cand[int(np.argmin(dmg))])
                else:
                    q = int(alive[int(rng.integers(len(alive)))])
                added.append(q)
                isZ[np.asarray(nbr[q])] = False
                alive = alive[isZ[alive]]
            if len(added) > len(best_added):
                best_added = added
        n_added = len(best_added)
        net = n_added - k
        delta_hist[net] = delta_hist.get(net, 0) + 1

        if net > 0:
            accept = True
        elif net == 0:
            accept = True
        else:
            accept = (args.p_loss > 0 and rng.random() <
                      args.p_loss * math.exp(net / max(args.temp_loss, 1e-9)))
        if accept:
            for q in best_added:
                occ[q] = True
                F[np.asarray(nbr[q])] += 1
            if n_added >= k:
                ridx = [flat2idx.pop(int(p)) for p in R.tolist()]
                for j in range(k):
                    idx = ridx[j]
                    q = best_added[j]
                    pts[idx] = q
                    flat2idx[q] = idx
                if n_added > k:
                    extra = np.array(best_added[k:], dtype=np.int64)
                    base = len(pts)
                    pts = np.concatenate([pts, extra])
                    for j, q in enumerate(best_added[k:]):
                        flat2idx[int(q)] = base + j
            else:
                for p in R.tolist():
                    del flat2idx[int(p)]
                keep = ~np.isin(pts, R)
                pts = np.concatenate([pts[keep], np.array(best_added, dtype=np.int64)])
                flat2idx = {int(v): i for i, v in enumerate(pts.tolist())}
            M = len(pts)
            accepted += 1
            if net > 0:
                gains += 1
                if M > best_M:
                    best_M = M
                    best_pts = pts.copy()
                    cp = save_candidate(best_pts, args.rng_seed, iters, outdir, tag)
                    np.save(outdir / "logs" / f"lns2_best_{tag}_seed{args.rng_seed}.npy", best_pts)
                    gains_log.append({"iter": iters, "M": M, "t": time.time() - t_start,
                                      "candidate": str(cp)})
                    log({"event": "improve", "iter": iters, "M": M, "best_M": best_M,
                         "k": k, "n_added": n_added, "candidate": str(cp)})
        else:
            for p in R.tolist():
                occ[p] = True
                F[np.asarray(nbr[p])] += 1
            rejects += 1

    elapsed = time.time() - t_start
    summary = {
        "event": "done", "tag": tag, "rng_seed": args.rng_seed,
        "seconds": round(elapsed, 3), "iters": iters,
        "rate": round(iters / elapsed, 1), "M0": M0,
        "final_M": M, "best_M": best_M, "accepted": accepted, "gains": gains,
        "rejects": rejects,
        "delta_hist": {str(k): v for k, v in sorted(delta_hist.items())},
        "improvements": gains_log, "args": vars(args),
    }
    log(summary)
    logf.close()
    if best_M > M0:
        np.save(outdir / "logs" / f"lns2_best_{tag}_seed{args.rng_seed}.npy", best_pts)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
