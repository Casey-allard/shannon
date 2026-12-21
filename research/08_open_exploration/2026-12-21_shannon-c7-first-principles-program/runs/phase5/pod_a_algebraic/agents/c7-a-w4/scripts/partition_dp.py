#!/usr/bin/env python3
"""Phase 5 (a): clean partition-pinching DP for G_p on induced subgraphs of C7.

Valid inequalities used (all proved in README):
  * independent set S: G_p(G[S]) = |S| exactly.
  * disconnected S: G_p additive over connected components (exact).
  * any graph on m vertices: G_p >= alpha(G), and G_p >= m^p (block-identity).
  * partition S into k nonempty parts: G_p(G[S]) >= k^{p-1} sum_i G_p(G[S_i]).
DP computes the largest bound obtainable from these rules for every subset.

Run with optional p; output JSON with values and optimal partition witnesses.
"""
import itertools
import json
import math
import os
import sys
from decimal import Decimal, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs", "partition_dp.json")
if len(sys.argv) > 1:
    OUT = sys.argv[1]
getcontext().prec = 80


def Dpow(base, p):
    return (Decimal(base).ln() * p).exp()


ADJ = [0] * 7
for i in range(7):
    ADJ[i] = (1 << ((i + 1) % 7)) | (1 << ((i - 1) % 7))


def is_indep(S):
    return all(not ((ADJ[i] >> j) & 1) for i in S for j in S if i < j)


def alpha_sub(S):
    S = list(S)
    best = 0
    for mask in range(1 << len(S)):
        T = [S[i] for i in range(len(S)) if (mask >> i) & 1]
        if is_indep(T):
            best = max(best, len(T))
    return best


def components(S):
    S = set(S)
    seen = set()
    comps = []
    for v in S:
        if v in seen:
            continue
        stack = [v]
        comp = set()
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp.add(x)
            seen.add(x)
            for j in S:
                if j not in comp and ((ADJ[x] >> j) & 1):
                    stack.append(j)
        comps.append(frozenset(comp))
    return comps


def set_partitions(items):
    items = list(items)
    if not items:
        yield []
        return
    first = items[0]
    for rest in set_partitions(items[1:]):
        yield [[first]] + [b[:] for b in rest]
        for i in range(len(rest)):
            nb = [b[:] for b in rest]
            nb[i].append(first)
            yield nb


def compute(pstr):
    p = Decimal(pstr)
    L = {}
    arg = {}
    for size in range(1, 8):
        for S in itertools.combinations(range(7), size):
            mask = sum(1 << i for i in S)
            Sset = set(S)
            if is_indep(Sset):
                L[mask] = Decimal(size)
                arg[mask] = ("independent",)
                continue
            comps = components(Sset)
            if len(comps) > 1:
                L[mask] = sum(L[sum(1 << i for i in c)] for c in comps)
                arg[mask] = ("components", [tuple(sorted(c)) for c in comps])
                continue
            a = alpha_sub(Sset)
            best = max(Dpow(size, p), Decimal(a))
            barg = ("block_identity",)
            for parts in set_partitions(S):
                if len(parts) < 2:
                    continue
                k = len(parts)
                tot = Decimal(0)
                ok = True
                for part in parts:
                    pm = sum(1 << i for i in part)
                    if pm == mask:
                        ok = False
                        break
                    tot += L[pm]
                if not ok:
                    continue
                val = Dpow(k, p - 1) * tot
                if val > best:
                    best = val
                    barg = ("partition", k, [tuple(sorted(x)) for x in parts])
            L[mask] = best
            arg[mask] = barg
    full = 127
    return L[full], arg[full], L


def main():
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    theta_lo = 3.2588407547461085
    ps = ["0.001", "0.005", "0.01", "0.02", "0.05", "0.08", "0.1", "0.12",
          "0.123", "0.124", "0.13", "0.15", "0.2", "0.3", "0.5", "0.6162986961"]
    out = {"theta": theta, "theta_lo": theta_lo, "values": {}, "witness": {}}
    for ps_ in ps:
        val, w, _ = compute(ps_)
        out["values"][ps_] = float(val)
        out["witness"][ps_] = w
        print(f"p={ps_:>12}: DP bound={float(val):.10f} beats_theta={float(val) >= theta}", flush=True)
    # bisection for threshold using high precision
    lo, hi = Decimal("0.10"), Decimal("0.15")
    for _ in range(40):
        mid = (lo + hi) / 2
        val, _, _ = compute(str(mid))
        if float(val) >= theta:
            hi = mid
        else:
            lo = mid
    valhi, whi, _ = compute(str(hi))
    vallo, wlo, _ = compute(str(lo))
    out["threshold_hi"] = str(hi)
    out["threshold_lo"] = str(lo)
    out["threshold_val_hi"] = float(valhi)
    out["threshold_val_lo"] = float(vallo)
    out["witness_threshold"] = whi
    print("threshold in (", lo, ",", hi, ")", "vals", float(vallo), float(valhi))
    print("witness at threshold:", whi)
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
