#!/usr/bin/env python3
"""Compare pinching DP lower bound for G_p(C7) with path base values:
 (i) rigorous alpha/block-identity bases (lead DP),
 (ii) same plus conjectural exact G_p(P_k)=clique-partition value.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

OUT = Path(__file__).resolve().parent.parent / "outputs"
P = 7
TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
adj = [0] * 7
for i in range(7):
    adj[i] = (1 << ((i + 1) % 7)) | (1 << ((i - 1) % 7))


def indep(S):
    return all(not ((adj[i] >> j) & 1) for i in S for j in S if i < j)


def alpha(S):
    S = list(S); best = 0
    for m in range(1 << len(S)):
        T = [S[i] for i in range(len(S)) if (m >> i) & 1]
        if indep(T): best = max(best, len(T))
    return best


def is_path(S):
    if len(S) <= 2:
        return True
    S = set(S)
    deg = {v: sum(1 for w in S if w != v and (adj[v] >> w) & 1) for v in S}
    # connected and max degree<=2 and exactly two degree1 (or all deg2 for cycle)
    if any(d > 2 for d in deg.values()) or any(d == 0 for d in deg.values()):
        return False
    # connected
    st = [next(iter(S))]; seen = set()
    while st:
        v = st.pop()
        if v in seen: continue
        seen.add(v); st += [w for w in S if w != v and (adj[v] >> w) & 1 and w not in seen]
    return len(seen) == len(S) and sum(d == 1 for d in deg.values()) == 2


def components(S):
    S = set(S); seen = set(); out = []
    for v in S:
        if v in seen: continue
        st = [v]; comp = set()
        while st:
            x = st.pop()
            if x in comp: continue
            comp.add(x); seen.add(x)
            for w in S:
                if w not in comp and (adj[x] >> w) & 1:
                    st.append(w)
        out.append(comp)
    return out


def partitions(items):
    items = list(items)
    if not items:
        yield []; return
    first = items[0]
    for rest in partitions(items[1:]):
        yield [[first]] + [b[:] for b in rest]
        for i in range(len(rest)):
            nb = [b[:] for b in rest]; nb[i].append(first)
            yield nb


def compute(p, use_path_conjecture):
    L = {}
    path_lens = {}
    for size in range(1, 8):
        for S in itertools.combinations(range(7), size):
            mask = sum(1 << i for i in S); sset = set(S)
            if indep(sset):
                L[mask] = float(size); continue
            comps = components(sset)
            if len(comps) > 1:
                L[mask] = sum(L[sum(1 << i for i in c)] for c in comps)
                continue
            best = max(float(size) ** p, float(alpha(sset)))
            if size == 2:
                best = max(best, 2.0 ** p)
            elif use_path_conjecture and is_path(sset):
                k = size
                best = max(best, (k // 2) * 2.0 ** p + (1.0 if k % 2 else 0.0))
                path_lens[mask] = k
            for parts in partitions(S):
                if len(parts) >= 2:
                    k = len(parts); tot = 0.0
                    for part in parts:
                        tot += L[sum(1 << i for i in part)]
                    best = max(best, k ** (p - 1) * tot)
            L[mask] = best
    return L[(1 << 7) - 1]


def main():
    ps = [0.02, 0.05, 0.08, 0.1, 0.12, 0.13, 0.14, 0.15, 0.2]
    out = {"theta": TH, "path_exact_values_conjecture": "G_p(P_k)=floor(k/2)2^p+(k mod2)",
           "results": {}}
    for p in ps:
        a = compute(p, False); b = compute(p, True)
        out["results"][str(p)] = {"rigorous_dp": a, "with_path_conjecture": b,
                                  "threshold_gain": b - a,
                                  "beats_theta_rigorous": a >= TH,
                                  "beats_theta_with_conjecture": b >= TH}
        print(p, "rigorous", a, "pathconj", b, "gain", b - a, flush=True)
    (OUT / "04_dp_with_path_values.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "04_dp_with_path_values.json")


if __name__ == "__main__":
    main()
