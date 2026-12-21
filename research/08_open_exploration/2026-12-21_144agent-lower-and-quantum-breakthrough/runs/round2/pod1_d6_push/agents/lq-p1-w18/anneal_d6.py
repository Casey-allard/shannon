"""Fast dense-conflict plateau walk / simulated annealing for Z7^6 independent sets.

State: occ (uint8 length 7^6=117649), conf (uint16: occupied count in closed
neighbourhood), points list of flat indices.  A neighbourhood is 3^6=729
points; updates are dense fancy-index +-1.  Counts are O(1) lookups.

Modes:
  plateau : random walk on 0-conflict states keeping M fixed (swaps p->q where
            q has unique conflict p); after each swap test whether a point in
            N(p) became conflict-free (conf==0) -> add it, M+=1.
  anneal  : target size M+1 (add the minimum-conflict empty point), then
            simulated-annealing relocation moves p->q (q sampled from N(p))
            with exact delta = conf[q] - conf[p]; success when E==0.
"""
import argparse
import json
import os
import random
import time
import numpy as np
import z7lib6

HERE = os.path.dirname(os.path.abspath(__file__))
D = 6
N = 7 ** D
BASES = 7 ** np.arange(D, dtype=np.int64)


def build_tables():
    # 3D tables for low/high halves (343 values)
    W = 343
    v = np.arange(W, dtype=np.int64)
    c = np.empty((W, 3), dtype=np.int64)
    t = v.copy()
    for j in range(3):
        c[:, j] = t % 7
        t //= 7
    off3 = np.array(np.meshgrid(*[[-1, 0, 1]] * 3, indexing="ij")).reshape(3, -1).T.astype(np.int64)  # (27,3)
    idx = (c[:, None, :] + off3[None, :, :]) % 7
    nbr3 = (idx * np.array([1, 7, 49])).sum(axis=2).astype(np.int64)  # (343,27)
    # shift table: SHIFT[v, d] = (coords(v)+off3[d])%7 flat
    shift = nbr3.astype(np.int32)  # same as neighbor table for each delta index d
    # delta index -> (dlo, dhi)
    delta_pairs = []
    for dl in range(27):
        for dh in range(27):
            if dl == 13 and dh == 13:
                continue  # all-zero offset
            delta_pairs.append((dl, dh))
    return nbr3, shift, delta_pairs


NB3, SHIFT3, DELTA_PAIRS = build_tables()
SHIFT3_LIST = [[int(x) for x in row] for row in SHIFT3]
# neighbor flat list cache for frequently used points
NB_CACHE = {}


def nbrs_flat(f):
    nb = NB_CACHE.get(f)
    if nb is not None:
        return nb
    lo = f % 343
    hi = f // 343
    nb = (NB3[lo][None, :] + 343 * NB3[hi][:, None]).ravel()
    if len(NB_CACHE) < 60000:
        NB_CACHE[f] = nb
    return nb


def full_conf(occ):
    a = occ.reshape((7,) * D).astype(np.int16)
    for ax in range(D):
        b = a.copy()
        b += np.roll(a, 1, axis=ax)
        b += np.roll(a, -1, axis=ax)
        a = b
    return a.reshape(-1)


def decode_points(occ):
    flats = np.flatnonzero(occ).astype(np.int64)
    P = np.empty((len(flats), D), dtype=np.int64)
    t = flats.copy()
    for j in range(D):
        P[:, j] = t % 7
        t //= 7
    return P


def save_witness(occ, path, witness_id, notes):
    P = decode_points(occ)
    pts = P.tolist()
    obj = {"witness_id": witness_id, "kind": "discrete_z7", "d": 6,
           "claimed_M": len(pts), "points": pts,
           "source": {"pod": "pod1_d6_push", "agent": "lq-p1-w18",
                      "method": "dense-conflict plateau walk / simulated annealing"},
           "notes": notes}
    with open(path, "w") as f:
        json.dump(obj, f)
    sha = z7lib6.sha256_file(path)
    with open(path + ".sha256", "w") as f:
        f.write("%s  %s\n" % (sha, os.path.basename(path)))
    pts_t = [tuple(int(c) for c in p) for p in pts]
    ok1, m1 = z7lib6.bitmask_verify(pts_t, 6)
    ok2, m2 = z7lib6.direct_verify(pts_t, 6)
    return sha, ok1, m1, ok2, m2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--mode", default="both")
    ap.add_argument("--moves", type=int, default=200000)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--T0", type=float, default=0.6)
    ap.add_argument("--T1", type=float, default=0.15)
    ap.add_argument("--attempts", type=int, default=8, help="anneal attempts per target M")
    ap.add_argument("--outdir", default=HERE)
    ap.add_argument("--tag", default="run")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    t_start = time.time()
    with open(args.input) as f:
        obj = json.load(f)
    pts = [tuple(int(c) for c in p) for p in obj["points"]]
    P = np.array(pts, dtype=np.int64)
    M = len(pts)
    flats = P @ BASES
    occ = np.zeros(N, dtype=np.uint8)
    occ[flats] = 1
    conf = full_conf(occ)
    assert int(conf[flats].min()) == 1 and int(conf[flats].max()) == 1
    E = 0
    logf = open(os.path.join(args.outdir, "anneal_log_%s.txt" % args.tag), "w")

    def log(s):
        line = "[%7.1fs] %s" % (time.time() - t_start, s)
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    points = flats.tolist()
    # map flat -> index in points
    pos = {int(f): i for i, f in enumerate(points)}
    log("start M=%d mode=%s seed=%d moves=%d T=%.2f->%.2f" % (M, args.mode, args.seed, args.moves, args.T0, args.T1))

    def add_point(q):
        nonlocal M, points, pos, E
        nq = nbrs_flat(q)
        conf[nq] += 1
        occ[q] = 1
        pos[int(q)] = len(points)
        points.append(int(q))
        M += 1

    def finish(Mnew):
        path = os.path.join(args.outdir, "witness_d6_M%d.json" % Mnew)
        sha, ok1, m1, ok2, m2 = save_witness(occ, path,
            "lq-p1-w18-d6-M%d-%s-s%d" % (Mnew, args.mode, args.seed),
            "found by d6 dense-conflict %s engine from %s" % (args.mode, os.path.basename(args.input)))
        log("SAVED %s sha256=%s verify_bitmask=%s/%s verify_direct=%s/%s" % (path, sha, ok1, m1, ok2, m2))
        return path

    # ---------------- plateau walk ----------------
    if args.mode in ("plateau", "both"):
        log("phase plateau: %d moves" % args.moves)
        stale = 0
        for it in range(args.moves):
            i = rng.randrange(M)
            p = points[i]
            nbp = nbrs_flat(p)
            cv = conf[nbp]
            ov = occ[nbp]
            cand_idx = np.flatnonzero((cv == 1) & (ov == 0))
            if len(cand_idx) == 0:
                stale += 1
                continue
            q = int(nbp[int(cand_idx[rng.randrange(len(cand_idx))])])
            if q == p:
                continue
            # apply plateau swap
            conf[nbp] -= 1
            occ[p] = 0
            nbq = nbrs_flat(q)
            conf[nbq] += 1
            occ[q] = 1
            points[i] = q
            del pos[int(p)]
            pos[q] = i
            # check zeros in N(p) after update
            zp = nbp[conf[nbp] == 0]
            if len(zp) > 0:
                x = int(zp[0])
                if occ[x] == 0:
                    log("PLATEAU FOUND ADDABLE x=%d after %d iters (M %d -> %d)" % (x, it, M, M + 1))
                    add_point(x)
                    finish(M)
                    pos[int(x)] = len(points) - 1
                    stale = 0
            if (it + 1) % 100000 == 0:
                log("plateau it=%d M=%d stale=%d" % (it + 1, M, stale))
        log("plateau phase done: M=%d" % M)

    # ---------------- anneal fixed target M+1 ----------------
    if args.mode in ("anneal", "both"):
        base_occ = occ.copy()
        base_conf = conf.copy()
        base_points = list(points)
        base_M = M
        for attempt in range(args.attempts):
            occ[:] = base_occ
            conf[:] = base_conf
            points[:] = base_points
            M = base_M
            E = 0
            # add best point (min conflict count among empty)
            cand = np.flatnonzero(occ == 0)
            cvals = conf[cand]
            mn = int(cvals.min())
            best_c = cand[cvals == mn]
            q0 = int(best_c[rng.randrange(len(best_c))])
            add_point(q0)
            E = int(conf[q0]) - 1  # adding q0 adds conf_old[q0] conflicts
            # note conf[q0] after add = old+1, conflicts involving q0 = old = conf[q0]-1
            log("anneal attempt %d: added q=%d (old conf %d) -> M=%d E=%d" % (attempt, q0, mn, M, E))
            nbr_cache_ok = True
            bestE = E
            # temperature schedule geometric
            T0 = args.T0 * (1.0 + 0.15 * attempt)
            T1 = args.T1
            logT0, logT1 = np.log(T0), np.log(T1)
            nmove = args.moves
            for it in range(nmove):
                if E == 0:
                    log("ANNEAL SUCCESS at it=%d attempt=%d: M=%d E=0" % (it, attempt, M))
                    finish(M)
                    # save as new base for further growth
                    base_occ = occ.copy(); base_conf = conf.copy(); base_points = list(points); base_M = M
                    # try plateau/add again: reset attempt loop state to grow further
                    break
                T = np.exp(logT0 + (logT1 - logT0) * (it / max(1, nmove - 1)))
                i = rng.randrange(M)
                p = points[i]
                cp = int(conf[p])
                dl, dh = DELTA_PAIRS[rng.randrange(728)]
                lo = p % 343
                hi = p // 343
                q = SHIFT3_LIST[lo][dl] + 343 * SHIFT3_LIST[hi][dh]
                if occ[q]:
                    continue
                cq = int(conf[q])
                delta = cq - cp
                if delta <= 0 or rng.random() < np.exp(-delta / T):
                    nbp = nbrs_flat(p)
                    conf[nbp] -= 1
                    occ[p] = 0
                    nbq = nbrs_flat(q)
                    conf[nbq] += 1
                    occ[q] = 1
                    points[i] = q
                    del pos[int(p)]
                    pos[int(q)] = i
                    E += delta
                    if E < bestE:
                        bestE = E
                    if E == 0:
                        log("ANNEAL SUCCESS at it=%d attempt=%d: M=%d E=0" % (it, attempt, M))
                        finish(M)
                        base_occ = occ.copy(); base_conf = conf.copy(); base_points = list(points); base_M = M
                        break
            if E != 0:
                log("attempt %d end: M=%d E=%d bestE=%d" % (attempt, M, E, bestE))
            # if we found success, continue loop attempts from new base_M (increment target)
            if E == 0:
                # restart the attempts loop bookkeeping: just continue; next attempt adds to new base
                continue
            # else next attempt restores base
        log("anneal phase done: M=%d" % M)

    log("DONE M=%d elapsed=%.1fs" % (M, time.time() - t_start))
    logf.close()


if __name__ == "__main__":
    main()
