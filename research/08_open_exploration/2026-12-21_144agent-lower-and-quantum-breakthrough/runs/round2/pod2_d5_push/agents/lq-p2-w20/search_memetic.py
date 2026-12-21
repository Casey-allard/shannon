#!/usr/bin/env python3
"""Population-based / memetic search for independent sets in Z_7^5, target M>=368.

Operators:
  * destroy-and-repair (mutation): remove k points (random or localized), refill with
    randomized greedy / min-residual-degree greedy, then plateau 1-1 swaps + (1,2)
    augmenting swap test;
  * population of distinct high-quality codes; crossover = maximum independent set of
    the bipartite conflict graph of A ∪ B (Koenig: |A∪B| - max matching) followed
    by greedy completion and local improvement;
  * path relinking between population members: force-add B-points, repair greedily.

Every improvement to size >= 368 is written immediately as WITNESS_FORMAT discrete_z7
and verified with exact pairwise checks.
"""
from __future__ import annotations

import argparse
import json
import os
import time
import sys
import numpy as np

import d5lib as L

ALL = L.ALL
CNB = None


def bits_from_np(idx):
    return L.bitset_from_indices([int(x) for x in idx])


class State:
    __slots__ = ("S", "cnt", "size")

    def __init__(self, S, cnt=None):
        self.S = int(S)
        self.size = self.S.bit_count()
        self.cnt = L.conflict_counts(self.S).astype(np.int16) if cnt is None else cnt

    def copy(self):
        st = State.__new__(State)
        st.S = self.S
        st.size = self.size
        st.cnt = self.cnt.copy()
        return st


def bitset_of_mask(arr_bool_or_idx):
    if arr_bool_or_idx.dtype == bool:
        idx = np.flatnonzero(arr_bool_or_idx)
    else:
        idx = arr_bool_or_idx
    x = 0
    for i in idx:
        x |= 1 << int(i)
    return x


def greedy_fill(A, S, rng, mode="minconf", cnb=None, sample=192):
    """Add vertices from available bitset A to independent set bitset S (returns S, added list)."""
    added = []
    if mode == "random":
        while A:
            c = A.bit_count()
            r = int(rng.integers(c))
            v = L.select_bit(A, r, rng)
            S |= 1 << v
            A &= ~cnb[v]
            added.append(v)
    elif mode == "minconf":
        while A:
            tot = A.bit_count()
            if tot <= sample:
                cand = L.indices_from_bitset(A)
            else:
                cand = []
                for _ in range(sample):
                    r = int(rng.integers(tot))
                    cand.append(L.select_bit(A, r, rng))
            best = None
            bestsc = None
            for v in cand:
                sc = (cnb[v] & A).bit_count()
                if bestsc is None or sc < bestsc:
                    bestsc = sc
                    best = v
            S |= 1 << best
            A &= ~cnb[best]
            added.append(best)
    elif mode == "maxconf":
        # biased random: prefer vertices blocking few, use score + noise
        while A:
            c = A.bit_count()
            r = int(rng.integers(c))
            v = L.select_bit(A, r, rng)
            S |= 1 << v
            A &= ~cnb[v]
            added.append(v)
    else:
        raise ValueError(mode)
    return S, added


def augment_12(S, cnt, rng, cnb):
    """Look for a (1->2) augmenting swap: remove s, add two non-conflicting free vertices.

    Returns (newS, (s,u,w)) or (None, None)."""
    mask1 = bitset_of_mask(np.flatnonzero(cnt == 1))
    x = S
    while x:
        lsb = x & -x
        s = lsb.bit_length() - 1
        cand = cnb[s] & mask1 & ~(1 << s)
        if cand.bit_count() >= 2:
            y = cand
            while y:
                lu = y & -y
                u = lu.bit_length() - 1
                others = cand & ~cnb[u]
                if others:
                    lw = others & -others
                    w = lw.bit_length() - 1
                    newS = (S ^ (1 << s)) | (1 << u) | (1 << w)
                    return newS, (s, u, w)
                y ^= lu
        x ^= lsb
    return None, None


def plateau_walk(state, rng, cnb, steps=50, check_aug=True, log=None):
    """Random 1-1 swaps (plateau moves), checking for (1,2) augment each step."""
    S = state.S
    cnt = state.cnt
    for _ in range(steps):
        if check_aug:
            newS, move = augment_12(S, cnt, rng, cnb)
            if newS is not None:
                return State(newS), ("augment", move)
        mask1 = bitset_of_mask(np.flatnonzero(cnt == 1))
        # list all available 1-1 swaps: pairs (s -> v)
        moves_s = []
        moves_v = []
        x = S
        while x:
            lsb = x & -x
            s = lsb.bit_length() - 1
            cand = cnb[s] & mask1 & ~(1 << s)
            while cand:
                lv = cand & -cand
                v = lv.bit_length() - 1
                moves_s.append(s)
                moves_v.append(v)
                cand ^= lv
            x ^= lsb
        if not moves_s:
            break
        j = int(rng.integers(len(moves_s)))
        s, v = moves_s[j], moves_v[j]
        # incremental cnt update
        cnt[L.CNI[s]] -= 1
        cnt[L.CNI[v]] += 1
        S = (S ^ (1 << s)) | (1 << v)
        state.S = S
        state.cnt = cnt
        state.size = S.bit_count()
    return state, None


def destroy_repair(state, rng, cnb, k, mode="minconf", localized=False):
    S = state.S
    Sidx = L.bits_to_np(S)
    n = Sidx.size
    if k >= n:
        return None
    if localized:
        # remove k points nearest to a random seed member (in Hamming distance of coords)
        s0 = int(Sidx[int(rng.integers(n))])
        c0 = L._DIG[s0].astype(np.int64)
        dd = L._DIG[Sidx].astype(np.int64) - c0
        dd = np.minimum(dd % 7, (-dd) % 7).max(axis=1)
        order = np.argsort(dd + rng.random(n) * 0.5)
        R = Sidx[order[:k]]
    else:
        R = Sidx[rng.choice(n, size=k, replace=False)]
    cnt = state.cnt.copy()
    for r in R:
        cnt[L.CNI[int(r)]] -= 1
    Srem = S
    for r in R:
        Srem ^= 1 << int(r)
    A_idx = np.flatnonzero(cnt == 0)
    A = bits_from_np(A_idx)
    S2, added = greedy_fill(A, Srem, rng, mode=mode, cnb=cnb)
    # incremental cnt for added
    for v in added:
        cnt[L.CNI[v]] += 1
    st = State(S2, cnt)
    return st


# ---------------- crossover via bipartite MIS ----------------

def hopcroft_karp(adj_left, n_right):
    """adj_left: list of lists of right indices; returns matchL, matchR."""
    n_left = len(adj_left)
    matchL = [-1] * n_left
    matchR = [-1] * n_right
    # greedy init
    for u in range(n_left):
        for v in adj_left[u]:
            if matchR[v] == -1:
                matchL[u] = v
                matchR[v] = u
                break
    dist = [0] * n_left
    from collections import deque

    def bfs():
        q = deque()
        found = False
        for u in range(n_left):
            if matchL[u] == -1:
                dist[u] = 0
                q.append(u)
            else:
                dist[u] = -1
        while q:
            u = q.popleft()
            for v in adj_left[u]:
                w = matchR[v]
                if w == -1:
                    found = True
                elif dist[w] == -1:
                    dist[w] = dist[u] + 1
                    q.append(w)
        return found

    def dfs(u):
        for v in adj_left[u]:
            w = matchR[v]
            if w == -1 or (dist[w] == dist[u] + 1 and dfs(w)):
                matchL[u] = v
                matchR[v] = u
                return True
        dist[u] = -1
        return False

    while bfs():
        for u in range(n_left):
            if matchL[u] == -1:
                dfs(u)
    return matchL, matchR


def bipartite_repair(SA, SB, cnb, rng, fill_mode="minconf"):
    """Max independent set inside SA ∪ SB (both independent), then greedy completion."""
    common = SA & SB
    LA = SA & ~SB
    RB = SB & ~SA
    A = L.bits_to_np(LA)
    B = L.bits_to_np(RB)
    nA, nB = A.size, B.size
    if nA == 0 or nB == 0:
        Su = SA | SB
        cnt = L.conflict_counts(Su).astype(np.int16)
        A_av = np.flatnonzero(cnt == 0)
        Sf, added = greedy_fill(bits_from_np(A_av), Su, rng, mode=fill_mode, cnb=cnb)
        return State(Sf)
    # adjacency from A to B: for each a, B vertices in cnb[a]
    Bmask = int(0)
    bpos = {}
    # build mapping vertex -> index in B
    # bitset of B vertices
    SB_bits = 0
    for j, b in enumerate(B):
        SB_bits |= 1 << int(b)
    adj = []
    for a in A:
        nb = cnb[int(a)] & SB_bits
        lst = []
        while nb:
            lv = nb & -nb
            v = lv.bit_length() - 1
            lst.append(v)
            nb ^= lv
        # map v -> index via dict
        adj.append(lst)
    # use vertex->right index lookup
    bmap = {int(b): j for j, b in enumerate(B)}
    adj_idx = [[bmap[v] for v in lst] for lst in adj]
    matchL, matchR = hopcroft_karp(adj_idx, nB)
    # Koenig: min vertex cover = (A \ Z_L) ∪ (B ∩ Z_R), Z = reachable from unmatched A
    from collections import deque
    ZL = [False] * nA
    ZR = [False] * nB
    q = deque()
    for u in range(nA):
        if matchL[u] == -1:
            ZL[u] = True
            q.append(u)
    while q:
        u = q.popleft()
        for v in adj_idx[u]:
            if not ZR[v] and matchL[u] != v:
                ZR[v] = True
                w = matchR[v]
                if w != -1 and not ZL[w]:
                    ZL[w] = True
                    q.append(w)
    keep = common
    for u in range(nA):
        if not ZL[u]:
            keep |= 1 << int(A[u])
    for v in range(nB):
        if not ZR[v]:
            keep |= 1 << int(B[v])
    # greedy completion outside union
    cnt = L.conflict_counts(keep).astype(np.int16)
    A_av = np.flatnonzero(cnt == 0)
    Sf, added = greedy_fill(bits_from_np(A_av), keep, rng, mode=fill_mode, cnb=cnb)
    return State(Sf)


def path_relink(SA, SB, cnb, rng, fill_mode="minconf"):
    """Force-add vertices of B\A into A (removing conflicting), greedy fill; returns list of states."""
    outs = []
    S = SA
    diff = SB & ~SA
    idx = L.bits_to_np(diff)
    rng.shuffle(idx)
    cnt = L.conflict_counts(S).astype(np.int16)
    for b in idx:
        b = int(b)
        if (S >> b) & 1:
            continue
        # remove all current points conflicting with b
        blocked = cnb[b] & S
        if blocked:
            rem = L.indices_from_bitset(blocked)
            for r in rem:
                S ^= 1 << r
                cnt[L.CNI[r]] -= 1
        # add b (b conflicts with nothing now)
        S |= 1 << b
        cnt[L.CNI[b]] += 1
        # snapshot occasionally
        if rng.random() < 0.3:
            outs.append(S)
    # greedy fill each snapshot? just fill final
    A_av = np.flatnonzero(cnt == 0)
    Sf, added = greedy_fill(bits_from_np(A_av), S, rng, mode=fill_mode, cnb=cnb)
    outs.append(Sf)
    return outs


def verify_and_save(S, rng, tag):
    Pts = L.bitset_to_pts(S)
    ok, why = L.check_independent(Pts)
    return ok, why, Pts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seconds", type=float, default=120.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tag", default="run1")
    ap.add_argument("--pop", type=int, default=24)
    ap.add_argument("--kmax", type=int, default=24)
    args = ap.parse_args()
    global CNB
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    CNB = L.get_cnb()
    seed_pts = L.load_seed()
    S0 = L.pts_to_bitset(seed_pts)
    best = State(S0)
    cur = best.copy()
    print(f"[{args.tag}] start size {best.size} free_fill check", flush=True)
    # populate initial pool with mutated seed variants
    pool = [best.copy()]
    log = {"tag": args.tag, "seed": args.seed, "best": best.size, "events": [], "iters": 0}
    it = 0
    outdir = os.path.dirname(os.path.abspath(__file__))
    logpath = os.path.join(outdir, f"progress_{args.tag}.jsonl")
    while time.time() - t0 < args.seconds:
        it += 1
        r = rng.random()
        # ----- operator selection -----
        if r < 0.62:
            # ILS mutation from current or best
            base = cur if rng.random() < 0.7 else best
            k = int(rng.integers(2, args.kmax + 1))
            if rng.random() < 0.35:
                k = int(rng.integers(args.kmax + 1, min(base.size - 5, 3 * args.kmax) + 1))
            mode = "minconf" if rng.random() < 0.75 else "random"
            localized = rng.random() < 0.45
            st = destroy_repair(base, rng, CNB, k, mode=mode, localized=localized)
        elif r < 0.85 and len(pool) >= 2:
            # crossover
            i, j = rng.choice(len(pool), size=2, replace=False)
            st = bipartite_repair(pool[i].S, pool[j].S, CNB, rng,
                                  fill_mode="minconf" if rng.random() < 0.7 else "random")
        elif len(pool) >= 2:
            # path relinking
            i, j = rng.choice(len(pool), size=2, replace=False)
            snaps = path_relink(pool[i].S, pool[j].S, CNB, rng,
                                fill_mode="minconf" if rng.random() < 0.7 else "random")
            Ssnap = snaps[int(rng.integers(len(snaps)))]
            cnt = L.conflict_counts(Ssnap).astype(np.int16)
            # fill
            A_idx = np.flatnonzero(cnt == 0)
            Sf, added = greedy_fill(bits_from_np(A_idx), Ssnap, rng, mode="minconf", cnb=CNB)
            st = State(Sf)
        else:
            k = int(rng.integers(2, args.kmax + 1))
            st = destroy_repair(best, rng, CNB, k, mode="minconf", localized=False)
        if st is None:
            continue
        # local improvement: plateau walk + augment checks
        if st.size >= best.size - 2 and rng.random() < 0.8:
            st, mv = plateau_walk(st, rng, CNB, steps=int(rng.integers(2, 30)), check_aug=True)
            if mv is not None and mv[0] == "augment":
                # augment found inside plateau walk -> size+1
                print(f"[{args.tag}] AUGMENT in plateau: {mv} size {st.size}", flush=True)
        if st.size > best.size:
            ok, why, Pts = verify_and_save(st.S, rng, args.tag)
            print(f"[{args.tag}] NEW BEST size {st.size} ok={ok} {why} it={it} elapsed={time.time()-t0:.1f}", flush=True)
            log["events"].append({"it": it, "size": st.size, "ok": ok,
                                  "elapsed": round(time.time() - t0, 2)})
            if ok:
                best = st.copy()
                log["best"] = best.size
                np.savetxt(os.path.join(outdir, f"best_{args.tag}.txt"), Pts, fmt="%d")
                if best.size >= 368:
                    w = {"witness_id": f"pod2-d5-M{best.size}-{args.tag}",
                         "kind": "discrete_z7", "d": 5,
                         "claimed_M": int(best.size),
                         "points": Pts.tolist(),
                         "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w20",
                                    "method": "memetic / destroy-repair / bipartite crossover (R2)"},
                         "notes": f"found by {args.tag} it={it}"}
                    wp = os.path.join(outdir, f"witness_d5_M{best.size}_{args.tag}.json")
                    with open(wp, "w") as f:
                        json.dump(w, f)
                    print(f"[{args.tag}] WROTE WITNESS {wp}", flush=True)
        # acceptance / pool management
        if st.size >= best.size - 1 or (st.size >= best.size - 3 and rng.random() < 0.05):
            cur = st
            if st.size >= best.size:
                # add to pool if diverse
                if all((st.S ^ p.S).bit_count() > 12 for p in pool):
                    pool.append(st.copy())
                    if len(pool) > args.pop:
                        # keep best + random diverse
                        pool = sorted(pool, key=lambda z: -z.size)[: args.pop // 2] + pool[args.pop // 2:][: args.pop // 2]
        if it % 20 == 0 and len(pool) < args.pop:
            # random restart mutations
            k = int(rng.integers(10, 60))
            st = destroy_repair(best, rng, CNB, k, mode="minconf", localized=False)
            if st is not None and st.size >= best.size - 2:
                if all((st.S ^ p.S).bit_count() > 12 for p in pool):
                    pool.append(st.copy())
        if it % 50 == 0:
            rec = {"it": it, "best": best.size, "cur": cur.size, "pool": len(pool),
                   "elapsed": round(time.time() - t0, 1), "tmp": round(rng.random(), 3)}
            with open(logpath, "a") as f:
                f.write(json.dumps(rec) + "\n")
            if it % 250 == 0:
                print(f"[{args.tag}] it={it} best={best.size} cur={cur.size} pool={len(pool)} elapsed={time.time()-t0:.1f}", flush=True)
        if best.size >= 368:
            break
    log["final_best"] = best.size
    log["iters"] = it
    log["elapsed"] = round(time.time() - t0, 2)
    with open(os.path.join(outdir, f"result_{args.tag}.json"), "w") as f:
        json.dump(log, f, indent=1)
    print(f"[{args.tag}] DONE best={best.size} iters={it} elapsed={time.time()-t0:.1f}", flush=True)


if __name__ == "__main__":
    main()
