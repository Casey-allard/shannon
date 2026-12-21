#!/usr/bin/env python3
"""Exhaustive exchange analysis: find R subset of seed, |R|=k, with >=k+1 pairwise
non-conflicting outside vertices whose seed-blocker sets are all contained in R.
Equivalent: remove k seed points and insert k+1 => size 368 (gain +1).
Enumerates k=1,2,3 exhaustively; reports per-k candidate R count and any hit."""
import itertools, json, sys, time
from collections import defaultdict
import numpy as np
import conf_core as C


def indep_exists(cand_encs, need):
    """Return list of `need` pairwise non-conflicting vertices from cand_encs, or None.
    Conflict iff difference has all coords in {-1,0,1} (mod 7)."""
    m = len(cand_encs)
    if m < need:
        return None
    co = C.coords_of(cand_encs)
    Bset = set(int(x) for x in C.enc(C.B_OFFSETS_MOD))
    # compatibility bitmasks (including self bit)
    comp = []
    for i in range(m):
        d = (co - co[i]) % 7
        e = C.enc(d)
        ok = np.array([int(x) not in Bset for x in e], dtype=bool)
        comp.append(int.from_bytes(np.packbits(ok.astype(np.uint8), bitorder='little').tobytes(), 'little'))
    full = (1 << m) - 1
    def rec(avail, chosen, need_left):
        if need_left == 0:
            return chosen
        if avail.bit_count() < need_left:
            return None
        aa = avail
        while aa:
            lb = aa & -aa
            i = lb.bit_length() - 1
            aa ^= lb
            res = rec(avail & comp[i] & ~((1 << (i + 1)) - 1), chosen + [i], need_left - 1)
            if res is not None:
                return res
        return None
    idxs = rec(full, [], need)
    if idxs is None:
        return None
    return [int(cand_encs[i]) for i in idxs]


def main():
    S = C.load_seed()
    S_encs = C.enc(S)
    counts = C.conflict_counts(S)
    Sset = set(int(x) for x in S_encs)
    bl = C.build_blockers(S, S_encs)
    # blocker sets for outside vertices
    low_by_size = defaultdict(dict)
    for v, lst in bl.items():
        c = len(lst)
        if c <= 5:
            low_by_size[c][int(v)] = frozenset(lst)
    out = {"seed_n": len(S), "hist": C.outside_hist(counts, S_encs), "k": {}}
    S_ids = list(range(len(S)))
    for k in (1, 2, 3):
        t0 = time.time()
        # blocker sets of vertices with conflict count <= k
        sets_by_sz = defaultdict(list)  # frozenset -> list of vertices
        for c in range(1, k + 1):
            for v, bs in low_by_size[c].items():
                sets_by_sz[bs].append(v)
        base_sets = list(sets_by_sz.keys())
        # close under unions up to size k (iterative, starting from all blocker sets size<=k)
        Rset = set(base_sets)
        changed = True
        it = 0
        while changed and it < k:
            changed = False; it += 1
            cur = list(Rset)
            for i in range(len(cur)):
                a = cur[i]
                for j in range(i, len(cur)):
                    b = cur[j]
                    u = a | b
                    if len(u) <= k and u not in Rset:
                        Rset.add(u); changed = True
        # evaluate each R
        hits = []
        best = (0, None, None)  # (num_candidates, R, vertices)
        nR = len(Rset)
        for R in Rset:
            cands = []
            for bs, vs in sets_by_sz.items():
                if bs <= R:
                    cands.extend(vs)
            if len(cands) > best[0]:
                best = (len(cands), sorted(R), cands)
            if len(cands) >= k + 1:
                sol = indep_exists(np.array(cands, dtype=np.int64), k + 1)
                if sol is not None:
                    hits.append({"R": sorted(R), "candidates": len(cands), "A": sol})
                    if len(hits) >= 20:
                        break
        out["k"][str(k)] = {
            "R_candidates": nR, "elapsed": round(time.time() - t0, 2),
            "max_candidates": best[0], "argmax_R": best[1],
            "argmax_R_candidate_coords": C.coords_of(np.array(best[2], dtype=np.int64)).tolist() if best[2] else [],
            "num_hits": len(hits), "hits": hits,
        }
        print(json.dumps({"k": k, "R_candidates": nR, "max_candidates": best[0],
                          "elapsed": round(time.time() - t0, 2), "hits": len(hits)}), flush=True)
        for h in hits[:3]:
            print("  HIT k=", k, json.dumps(h), flush=True)
        if hits:
            out["hit_k"] = k
            break
    with open("ejection_small_k.json", "w") as f:
        json.dump(out, f)
    print("done")


if __name__ == "__main__":
    main()
