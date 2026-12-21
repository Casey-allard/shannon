"""Exact k-point release trades from the owner table S(q)=N(q) cap I.

For every distinct S(q) with |S(q)| <= K (K from argv, default 4), build the
exact pool(R) = {q : S(q) subseteq R} and compute exact MIS on its conflict
graph.  Any alpha > |R| is an explicit improving trade.

Writes output_trades_K{K}.json.
"""
import json
import os
import sys
import time
from itertools import combinations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lns_engine as E  # noqa: E402

CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")
D = 8
N = 7 ** D


def load_seed():
    pts = []
    with open(SEED) as fh:
        for line in fh:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append([int(t) for t in s.split()])
    return np.array(pts, dtype=np.int64)


def coords_of(idx):
    return E.indices_to_points(np.asarray(idx, dtype=np.int64), D)


def small_mis(pool_coords, R_size):
    """Exact MIS on a small pool given coords array (k,d). Returns list of local
    indices. Uses pure-python bitset B&B."""
    k = pool_coords.shape[0]
    if k <= R_size:
        return list(range(min(k, R_size))) if k == R_size else []
    # adjacency bitsets
    diff = np.abs(pool_coords[:, None, :] - pool_coords[None, :, :])
    diff = np.minimum(diff, 7 - diff)
    conf = np.all(diff <= 1, axis=2)
    np.fill_diagonal(conf, False)
    adj = []
    for r in range(k):
        bits = 0
        for j in np.flatnonzero(conf[r]):
            bits |= 1 << int(j)
        adj.append(bits)
    best = []

    def rec(cand, chosen):
        nonlocal best
        if not cand:
            if len(chosen) > len(best):
                best = list(chosen)
            return
        if len(chosen) + cand.bit_count() <= len(best):
            return
        # max degree branching
        tmp = cand
        bv, bd = -1, -1
        while tmp:
            low = tmp & -tmp
            i = low.bit_length() - 1
            d = (adj[i] & cand).bit_count()
            if d > bd:
                bd = d
                bv = i
            tmp ^= low
        v = bv
        chosen.append(v)
        rec(cand & ~adj[v] & ~(1 << v), chosen)
        chosen.pop()
        rec(cand & ~(1 << v), chosen)

    rec((1 << k) - 1, [])
    return best


def main():
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t0 = time.time()
    P = load_seed()
    st = E.State(P, D)
    print(f"K={K} state {time.time()-t0:.2f}s M={st.M}", flush=True)
    # --- build owner table for all q with cnt(q) <= K ---
    q_list = []
    owner_list = []
    offs = st.offs
    chunk = 150
    for a0 in range(0, st.M, chunk):
        a1 = min(st.M, a0 + chunk)
        Rc = st.P[a0:a1]
        cand = (Rc[:, None, :] + offs[None, :, :]) % 7  # (chunk, 3^D, D)
        ci = E.encode(cand.reshape(-1, D), D).reshape(a1 - a0, -1)
        sel = st.cnt[ci] <= K
        rows, cols = np.nonzero(sel)
        qidx = ci[rows, cols]
        q_list.append(qidx)
        owner_list.append(np.repeat(np.arange(a0, a1, dtype=np.int64), sel.sum(axis=1)))
    q_all = np.concatenate(q_list)
    ow_all = np.concatenate(owner_list)
    print(f"pairs {q_all.size} built {time.time()-t0:.1f}s", flush=True)
    # group by q
    order = np.argsort(q_all, kind="stable")
    q_sorted = q_all[order]
    ow_sorted = ow_all[order]
    # boundaries
    uniq_q, starts = np.unique(q_sorted, return_index=True)
    ends = np.append(starts[1:], q_sorted.size)
    cnt_expected = st.cnt[uniq_q].astype(np.int64)
    if not np.all(ends - starts == cnt_expected):
        raise RuntimeError("owner count mismatch")
    # owner sets
    owner_sets = [tuple(sorted(ow_sorted[s:e].tolist())) for s, e in zip(starts, ends)]
    # mapping key -> list of q encoded indices (values)
    key_to_qs = {}
    for q, key in zip(uniq_q.tolist(), owner_sets):
        key_to_qs.setdefault(key, []).append(q)
    print(f"distinct keys {len(key_to_qs)} built {time.time()-t0:.1f}s", flush=True)
    # candidate releases: distinct keys with size<=K and that contain at least one
    # non-trivial structure; include all keys of size 2..K
    keys_by_size = {k: [key for key in key_to_qs if len(key) == k] for k in range(1, K + 1)}
    for k in range(1, K + 1):
        print("keys size", k, len(keys_by_size[k]), flush=True)
    out = {
        "K": K, "M": st.M,
        "keys_by_size": {str(k): len(keys_by_size[k]) for k in range(1, K + 1)},
        "positives": [],
        "max_gain": 0,
        "pool_minus_k_hist": {},
        "gain_hist": {},
        "evaluated": 0,
    }
    t1 = time.time()
    evaluated = 0
    for size in range(2, K + 1):
        for key in keys_by_size[size]:
            k = size
            R_set = set(key)
            # pool: union over nonempty subsets T of key of key_to_qs[T]
            pool_q = []
            for r in range(1, k + 1):
                for T in combinations(key, r):
                    lst = key_to_qs.get(T)
                    if lst:
                        pool_q.extend(lst)
            ps = len(pool_q)
            out["pool_minus_k_hist"][str(ps - k)] = out["pool_minus_k_hist"].get(str(ps - k), 0) + 1
            evaluated += 1
            if ps == k:
                continue
            pool_coords = coords_of(np.array(pool_q, dtype=np.int64))
            mis = small_mis(pool_coords, k)
            gain = len(mis) - k
            out["gain_hist"][str(gain)] = out["gain_hist"].get(str(gain), 0) + 1
            if gain > 0:
                out["positives"].append({
                    "key": list(key),
                    "k": k,
                    "pool_size": ps,
                    "mis_size": len(mis),
                    "gain": int(gain),
                    "pool_q": [int(x) for x in pool_q],
                    "mis_q": [int(pool_q[i]) for i in mis],
                })
                print("POSITIVE key", key, "k", k, "pool", ps, "mis", len(mis), "gain", gain, flush=True)
            if gain > out["max_gain"]:
                out["max_gain"] = int(gain)
            if evaluated % 5000 == 0:
                print(f"evaluated {evaluated} t={time.time()-t1:.1f}s max_gain={out['max_gain']}", flush=True)
    out["evaluated"] = evaluated
    out["elapsed_s"] = round(time.time() - t0, 1)
    with open(os.path.join(HERE, f"output_trades_K{K}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("done evaluated", evaluated, "max_gain", out["max_gain"], "pos", len(out["positives"]),
          "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
