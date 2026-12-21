"""Simulated annealing / tabu search for independent sets in Z_7^6.

Start: verified M=1120 base witness.  Incremental conflict energy uses closed
neighbourhood counts (size 3^6=729).  Moves:
  * fixed-cardinality 1-1 swaps (target K = 1120+1, 1120+2, ...): remove a
    vertex, add a non-member; energy = number of conflicting pairs;
  * variable-size SA on cost = E*penalty - |S|: add free (count==0),
    remove conflicting, add/remove random, 1-1 swap.

Every time an independent set (E=0) larger than the current best is found it
is verified with both exact methods and written immediately as a
WITNESS_FORMAT discrete_z7 JSON.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d6_core as C

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
BASE = os.path.join(ROOT, "runs", "round2", "pod3_d6_support", "common", "base",
                    "witness_d6_M1120.json")


def log(msg):
    print(msg, flush=True)


def adjacent_idx(p, q):
    dp = C.DIG[p].astype(np.int16)
    dq = C.DIG[q].astype(np.int16)
    d = (dp - dq) % 7
    return bool(np.all((d == 0) | (d == 1) | (d == 6)))


def choose_top_nons(state, k=16):
    """Indices of up to k non-members with smallest count (approximate stable
    by argpartition then exact sort)."""
    count = state.count
    inS = state.inS
    big = 30000
    masked = np.where(inS, big, count)
    k = min(k, C.N - state.size())
    if k <= 0:
        return []
    part = np.argpartition(masked, k - 1)[:k]
    part = part[np.argsort(masked[part], kind="stable")]
    return [(int(q), int(count[q])) for q in part]


def best_add_for_p(state, p, top_nons, tabu, it, bestE, rng=random):
    """Best q to add after removing p (p is currently in S)."""
    count = state.count
    inS = state.inS
    d = int(count[p]) - 1
    if d < 0:
        return None
    cand = []

    def consider(q, base_count, adj):
        delta = -d + base_count - (1 if adj else 0)
        if delta < -d:  # impossible sanity
            return
        tab = int(tabu[q]) > it
        asp = (bestE is not None and delta + 0 < bestE)  # sentinel; real E checked below
        cand.append((delta, int(q), tab))

    # 1) neighbours of p (their count drops by one after removing p)
    nb = state.neigh[p]
    nbn = nb[~inS[nb]]
    if len(nbn):
        # take all candidate neighbours sorted by count; only lowest counts matter
        order = nbn[np.argsort(count[nbn], kind="stable")]
        # evaluate up to first 24 non-tabu / lowest
        for q in order[:40]:
            delta = -d + int(count[q]) - 1
            cand.append((delta, int(q), int(tabu[q]) > it))
    # 2) global low-count non-members
    for q, cq in top_nons:
        if q == p or inS[q]:
            continue
        adj = adjacent_idx(p, q)
        delta = -d + int(count[q]) - (1 if adj else 0)
        cand.append((delta, q, int(tabu[q]) > it))
    if not cand:
        return None
    # dedupe by q keeping first (min delta)
    best_by_q = {}
    for delta, q, tab in cand:
        if q not in best_by_q or delta < best_by_q[q][0]:
            best_by_q[q] = (delta, tab)
    items = [(delta, q, tab) for q, (delta, tab) in best_by_q.items()]
    # aspiration: non-tabu first; if a tabu move would beat bestE global use it
    non_tabu = [x for x in items if not x[2]]
    pool = non_tabu if non_tabu else items
    # choose among near-best (best delta, random tie)
    pool.sort(key=lambda x: x[0])
    bd = pool[0][0]
    ties = [x for x in pool if x[0] <= bd]
    # random among ties to diversify
    return rng.choice(ties)


def make_start(K, seed):
    pts, obj = C.load_witness_points(BASE)
    base_idx = [int(x) for x in C.point_index(pts)]
    st = C.State(base_idx)
    rng = random.Random(seed)
    assert st.is_independent()
    while st.size() < K:
        nons = np.flatnonzero(~st.inS)
        mn = int(st.count[nons].min())
        low = nons[st.count[nons] == mn]
        q = int(rng.choice(low.tolist()))
        st.add(q)
    return st


def save_witness_if_new(idxs, M, tag, outdir, meta):
    pts = C.idx_to_points(idxs).tolist()
    ok1, info1 = C.direct_check(pts)
    ok2, info2 = C.bitmask_check(pts)
    if not (ok1 and ok2):
        raise RuntimeError(f"internal verification failed: {ok1} {info1} {ok2} {info2}")
    w = {
        "witness_id": f"lq-p3-w14-d6-M{M}-{tag}-v1",
        "kind": "discrete_z7", "d": 6, "claimed_M": M,
        "points": pts,
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w14",
                   "method": meta.get("method", "SA/tabu incremental conflict energy")},
        "notes": meta.get("notes", "Round-2 d=6 intermediate record candidate; exact two-method verification."),
    }
    path = os.path.join(outdir, f"witness_d6_M{M}_{tag}.json")
    with open(path, "w") as f:
        json.dump(w, f, indent=1)
        f.write("\n")
    return path, {"direct_ok": ok1, "bitmask_ok": ok2, "M": M, "sha256": sha256(path)}


def sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def tabu_fixed(K, seed, max_seconds, outdir, tag, tenure=10, max_iters=10**9,
               log_every=5000):
    t0 = time.time()
    rng = random.Random(seed)
    st = make_start(K, seed)
    E = st.energy()
    bestE = E
    best_set = None
    tabu = np.zeros(C.N, dtype=np.int32)
    it = 0
    best_valid_M = 1120
    top_nons = choose_top_nons(st, 24)
    log(f"[tabu K={K} seed={seed}] start size={st.size()} E={E} tenure={tenure}")
    while it < max_iters and time.time() - t0 < max_seconds:
        it += 1
        if it % 50 == 1:
            top_nons = choose_top_nons(st, 24)
        conf = [v for v in st.S_list if st.count[v] > 1]
        if E == 0:
            best_valid_M = max(best_valid_M, st.size())
            log(f"[tabu K={K} seed={seed}] FOUND independent size={st.size()} at iter={it} t={time.time()-t0:.2f}")
            res = {"path": None, "M": st.size(), "iters": it, "success": True}
            if st.size() > 1120:
                path, ver = save_witness_if_new(
                    st.copy_idxs(), st.size(), tag, outdir,
                    {"method": f"tabu fixed-K conflict-energy 1-1 swaps seed={seed} K={K}",
                     "notes": f"Round-2 d=6; found at iter {it}; exact two-method verified."})
                res.update({"path": path, "verification": ver})
            return res, st, it, E, bestE
        # choose p from conflicting vertices (sample if many)
        if len(conf) > 8:
            ps = rng.sample(conf, 8)
        else:
            ps = list(conf)
        # occasionally include a random non-conflicting S vertex for diversification
        if rng.random() < 0.15:
            p2 = rng.choice(st.S_list)
            if p2 not in ps:
                ps.append(p2)
        moves = []
        for p in ps:
            if int(tabu[p]) > it and E >= bestE:
                # can still consider only if aspiration; skip for speed
                pass
            m = best_add_for_p(st, p, top_nons, tabu, it, bestE, rng)
            if m is None:
                continue
            delta, q, _tab = m
            newE = E + delta
            # aspiration: allow tabu move if it improves best global energy
            if int(tabu[p]) > it and newE >= bestE:
                continue
            if int(tabu[q]) > it and newE >= bestE:
                continue
            moves.append((newE, delta, p, q))
        if not moves:
            # force a random move to escape tabu deadlock
            p = rng.choice(st.S_list)
            q = int(rng.choice(np.flatnonzero(~st.inS).tolist()))
            delta = -(int(st.count[p]) - 1) + int(st.count[q]) - (1 if adjacent_idx(p, q) else 0)
            moves = [(E + delta, delta, p, q)]
        # pick lowest newE, random tie (small uphill allowed by tabu even if all > E)
        moves.sort(key=lambda x: x[0])
        bE = moves[0][0]
        ties = [m for m in moves if m[0] == bE]
        # prefer improving/neutral; if all uphill pick best
        newE, delta, p, q = rng.choice(ties)
        # apply swap
        st.remove(p)
        st.add(q)
        E = newE
        # tabu tenure randomized slightly
        tabu[p] = it + tenure + rng.randrange(0, max(2, tenure // 2))
        tabu[q] = it + tenure + rng.randrange(0, max(2, tenure // 2))
        if newE < bestE:
            bestE = newE
            best_set = st.copy_idxs()
            log(f"[tabu K={K} seed={seed}] new best E={bestE} at iter={it} t={time.time()-t0:.2f}")
            if bestE == 0:
                continue
        if it % log_every == 0:
            log(f"[tabu K={K} seed={seed}] iter={it} E={E} bestE={bestE} size={st.size()} t={time.time()-t0:.2f}")
    E = st.energy()
    log(f"[tabu K={K} seed={seed}] stop iters={it} E={E} bestE={bestE} size={st.size()} t={time.time()-t0:.2f}")
    return ({"path": None, "M": None, "iters": it, "success": False,
             "final_E": E, "bestE": bestE}, st, it, E, bestE)


def sa_variable(seed, max_seconds, outdir, tag, penalty=1.0, T0=0.45, T1=0.02,
                max_iters=10**9, log_every=20000):
    """Simulated annealing over variable-size states with cost E*penalty-|S|.
    Moves include remove conflicting, add free, random add/remove, 1-1 swaps."""
    t0 = time.time()
    rng = random.Random(seed)
    nprng = np.random.default_rng(seed)
    pts, obj = C.load_witness_points(BASE)
    st = C.State([int(x) for x in C.point_index(pts)])
    E = st.energy()
    best_valid_M = 1120
    best_valid_set = set(st.S_list)
    best_cost = E * penalty - st.size()
    it = 0
    log(f"[sa_var seed={seed}] start M={st.size()} E={E} T0={T0} T1={T1}")
    while it < max_iters and time.time() - t0 < max_seconds:
        it += 1
        frac = min(1.0, (time.time() - t0) / max(1e-9, max_seconds))
        T = T0 * (T1 / T0) ** frac
        E = st.energy()
        size = st.size()
        cur_cost = E * penalty - size
        r = rng.random()
        # choose move type
        if r < 0.30:
            # add free if any; otherwise choose a non-member with low conflict count
            free = np.flatnonzero((st.count == 0) & (~st.inS))
            if len(free):
                q = int(rng.choice(free.tolist()))
            else:
                # sample random non-member (or low count via top-nons)
                top = choose_top_nons(st, 24)
                q = int(rng.choice(top)[0]) if top else int(nprng.integers(C.N))
            if st.inS[q]:
                continue
            d = int(st.count[q])
            newE = E + d
            new_size = size + 1
            new_cost = newE * penalty - new_size
            if new_cost <= cur_cost or rng.random() < math.exp(-(new_cost - cur_cost) / max(T, 1e-9)):
                st.add(q)
                E = newE
        elif r < 0.55:
            # remove conflicting vertex (or random S vertex)
            conf = [v for v in st.S_list if st.count[v] > 1]
            p = rng.choice(conf) if conf and rng.random() < 0.8 else rng.choice(st.S_list)
            d = int(st.count[p]) - 1
            newE = E - d
            new_size = size - 1
            new_cost = newE * penalty - new_size
            if new_cost <= cur_cost or rng.random() < math.exp(-(new_cost - cur_cost) / max(T, 1e-9)):
                st.remove(p)
                E = newE
        elif r < 0.85:
            # 1-1 swap
            p = rng.choice(st.S_list)
            # candidate q often among neighbours of p or top low-count non-members
            if rng.random() < 0.6 and len(st.S_list) > 0:
                nb = st.neigh[p]
                cand = nb[~st.inS[nb]]
                if len(cand):
                    q = int(rng.choice(cand.tolist()))
                else:
                    q = int(nprng.integers(C.N))
                    if st.inS[q]:
                        continue
            else:
                top = choose_top_nons(st, 24)
                q = int(rng.choice(top)[0]) if top else int(nprng.integers(C.N))
            if st.inS[q] or q == p:
                continue
            d_p = int(st.count[p]) - 1
            adj = adjacent_idx(p, q)
            add_conf = int(st.count[q]) - (1 if adj else 0)
            newE = E - d_p + add_conf
            new_cost = newE * penalty - size
            if new_cost <= cur_cost or rng.random() < math.exp(-(new_cost - cur_cost) / max(T, 1e-9)):
                st.remove(p)
                st.add(q)
                E = newE
        else:
            # random single add/remove (size diffusion)
            if rng.random() < 0.5:
                q = int(nprng.integers(C.N))
                if st.inS[q]:
                    continue
                d = int(st.count[q])
                newE = E + d
                new_cost = newE * penalty - (size + 1)
                if new_cost <= cur_cost or rng.random() < math.exp(-(new_cost - cur_cost) / max(T, 1e-9)):
                    st.add(q)
            else:
                p = rng.choice(st.S_list)
                d = int(st.count[p]) - 1
                newE = E - d
                new_cost = newE * penalty - (size - 1)
                if new_cost <= cur_cost or rng.random() < math.exp(-(new_cost - cur_cost) / max(T, 1e-9)):
                    st.remove(p)
        E = st.energy()
        if E == 0 and st.size() > best_valid_M:
            best_valid_M = st.size()
            best_valid_set = set(st.S_list)
            log(f"[sa_var seed={seed}] FOUND independent M={best_valid_M} iter={it} t={time.time()-t0:.2f}")
            path, ver = save_witness_if_new(
                list(best_valid_set), best_valid_M, tag, outdir,
                {"method": f"variable-size SA incremental conflict energy seed={seed}",
                 "notes": f"Round-2 d=6 found at iter {it}; exact two-method verified."})
            return ({"path": path, "M": best_valid_M, "verification": ver,
                     "iters": it, "success": True}, st, it, E)
        if it % log_every == 0:
            log(f"[sa_var seed={seed}] iter={it} size={st.size()} E={E} bestM={best_valid_M} T={T:.3f} t={time.time()-t0:.2f}")
    log(f"[sa_var seed={seed}] stop iter={it} size={st.size()} E={st.energy()} bestM={best_valid_M} t={time.time()-t0:.2f}")
    return ({"path": None, "M": best_valid_M, "iters": it, "success": best_valid_M > 1120}, st, it, st.energy())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["tabu", "sa_var"], default="tabu")
    ap.add_argument("--K", type=int, default=1121)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--seconds", type=float, default=30.0)
    ap.add_argument("--iters", type=int, default=10**9)
    ap.add_argument("--tenure", type=int, default=10)
    ap.add_argument("--tag", type=str, default=None)
    ap.add_argument("--outdir", type=str, default=HERE)
    ap.add_argument("--penalty", type=float, default=1.0)
    ap.add_argument("--T0", type=float, default=0.45)
    ap.add_argument("--T1", type=float, default=0.02)
    ap.add_argument("--log-every", type=int, default=5000)
    args = ap.parse_args()
    tag = args.tag or ("tabu" if args.mode == "tabu" else "savar")
    t0 = time.time()
    if args.mode == "tabu":
        res, st, it, E, bestE = tabu_fixed(args.K, args.seed, args.seconds, args.outdir, tag,
                                           tenure=args.tenure, max_iters=args.iters,
                                           log_every=args.log_every)
    else:
        res, st, it, E = sa_variable(args.seed, args.seconds, args.outdir, tag,
                                     penalty=args.penalty, T0=args.T0, T1=args.T1,
                                     max_iters=args.iters, log_every=args.log_every)
    res.update({"mode": args.mode, "seed": args.seed, "K": args.K,
                "seconds": round(time.time() - t0, 3), "best_valid_M": max(1120, res.get("M") or 0)})
    name = f"{tag}_seed{args.seed}_K{args.K if args.mode=='tabu' else 'var'}.json"
    with open(os.path.join(args.outdir, name), "w") as f:
        json.dump(res, f, indent=2)
        f.write("\n")
    log("RESULT " + json.dumps(res))


if __name__ == "__main__":
    main()
