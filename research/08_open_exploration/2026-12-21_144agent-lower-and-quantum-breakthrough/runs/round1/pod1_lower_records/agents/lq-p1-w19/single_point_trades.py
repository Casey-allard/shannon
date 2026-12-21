"""Single-point release-and-repack: for each p in I, pool = {p} cup private
neighbours q (cnt(q)==1 with unique I-neighbour p). Compute exact MIS of the
conflict graph on the pool; any alpha >= 2 gives M+1 (or more) improvement.

Writes output_single_point.json. Exact arithmetic only.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402

CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d8_M12143.txt")
D = 8
N = 7 ** D


def max_independent_exact(nodes, adj):
    """Exact maximum independent set via branch and bound with bitsets.
    nodes: list of original ids; adj: list of int bitmasks on local indices."""
    n = len(nodes)
    if n == 0:
        return []
    best = []

    def rec(cand, chosen):
        nonlocal best
        if not cand:
            if len(chosen) > len(best):
                best = list(chosen)
            return
        # bound: chosen + |cand| <= best
        if len(chosen) + cand.bit_count() <= len(best):
            return
        # pick vertex with max degree within cand (branching)
        tmp = cand
        v = -1
        bd = -1
        while tmp:
            low = tmp & -tmp
            i = low.bit_length() - 1
            d = (adj[i] & cand).bit_count()
            if d > bd:
                bd = d
                v = i
            tmp ^= low
        # branch include v
        chosen.append(v)
        rec(cand & ~adj[v] & ~(1 << v), chosen)
        chosen.pop()
        # branch exclude v
        rec(cand & ~(1 << v), chosen)

    rec((1 << n) - 1, [])
    return best


def main():
    pts = C.load_points(SEED, D)
    M = len(pts)
    P = np.array(pts, dtype=np.int64)
    idx = C.points_to_indices(pts)
    I = np.zeros(N, dtype=bool)
    I[idx] = True
    I2 = I.reshape((7,) * D)
    # exact cnt
    cnt = I2.astype(np.int16)
    for ax in range(D):
        cnt = cnt + np.roll(cnt, 1, axis=ax) + np.roll(cnt, -1, axis=ax)
    cntf = cnt.reshape(-1)
    q1 = np.flatnonzero(cntf == 1)
    # identify unique I neighbour for each q1 (look up I points in q+box)
    offs = np.array(np.meshgrid(*[[-1, 0, 1]] * D, indexing="ij")).reshape(D, -1).T  # (6561,8)
    lut = np.full(N, -1, dtype=np.int32)
    lut[idx] = np.arange(M, dtype=np.int32)
    Q1 = C.indices_to_points(q1, D)
    owner = np.full(q1.size, -1, dtype=np.int64)
    for a in range(0, q1.size, 500):
        b = min(q1.size, a + 500)
        QQ = Q1[a:b]
        cand = (QQ[:, None, :] + offs[None, :, :]) % 7
        ci = C.encode_points(cand.reshape(-1, D), D).reshape(b - a, -1)
        hits = lut[ci]
        for r in range(b - a):
            h = hits[r][hits[r] >= 0]
            if h.size != 1:
                raise RuntimeError(f"cnt1 mismatch at {q1[a + r]}: {h[:10]}")
            owner[a + r] = h[0]
    # group private neighbours by owner (only non-I q: q in q1 with lut[q2] == -1)
    isI = np.zeros(q1.size, dtype=bool)
    isI = I[q1]
    groups = {}
    for r in np.flatnonzero(~isI):
        groups.setdefault(int(owner[r]), []).append(int(q1[r]))
    out = {
        "M": M,
        "cnt1_vertices": int(q1.size),
        "cnt1_in_I": int(isI.sum()),
        "cnt1_private_nonI": int((~isI).sum()),
        "num_I_points_with_private": len(groups),
        "group_size_hist": {},
        "results": [],
    }
    sizes = [len(v) for v in groups.values()]
    if sizes:
        u, c = np.unique(sizes, return_counts=True)
        out["group_size_hist"] = {str(int(a)): int(b) for a, b in zip(u, c)}
    print("cnt1 total", q1.size, "in I", int(isI.sum()), "private", int((~isI).sum()),
          "groups", len(groups), "sizes", out["group_size_hist"])
    # For each group compute exact alpha of P_p and the MIS witness.
    best_gain = 0
    best_info = None
    num_gain_groups = 0
    gain_hist = {}
    for p_i, qlist in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        qs = [C.indices_to_points(np.array([q]), D)[0] for q in qlist]
        k = len(qs)
        # local adjacency: cyclic conflicts
        adj = [0] * k
        for a in range(k):
            for b in range(k):
                if a == b:
                    continue
                dd = np.abs(qs[a] - qs[b])
                dd = np.minimum(dd, 7 - dd)
                if np.all(dd <= 1):
                    adj[a] |= 1 << b
        mis = max_independent_exact(list(range(k)), adj)
        alpha = len(mis)
        gain = alpha - 1
        if gain > 0:
            num_gain_groups += 1
            gain_hist[str(gain)] = gain_hist.get(str(gain), 0) + 1
            if gain > best_gain:
                best_gain = gain
                best_info = {"p": int(p_i), "alpha": alpha, "group_size": k,
                             "chosen": [qlist[a] for a in mis],
                             "chosen_points": [list(map(int, qs[a])) for a in mis]}
            if len(out["results"]) < 50:
                out["results"].append({"p": int(p_i), "group_size": k, "alpha": alpha,
                                       "chosen_points": [list(map(int, qs[a])) for a in mis]})
        if gain >= 0 and alpha > 1 and len(out["results"]) < 60:
            pass
    out["num_gain_groups"] = num_gain_groups
    out["gain_hist"] = gain_hist
    out["best_gain"] = best_gain
    out["best_info"] = best_info
    print("gain groups:", num_gain_groups, "hist:", gain_hist, "best_gain:", best_gain)
    if best_info:
        print("best:", best_info["p"], best_info["alpha"], best_info["group_size"])
    with open(os.path.join(HERE, "output_single_point.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
