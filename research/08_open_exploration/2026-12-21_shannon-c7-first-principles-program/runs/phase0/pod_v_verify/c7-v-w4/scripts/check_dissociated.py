#!/usr/bin/env python3
"""Independent small search for dissociated sets in F_7^m (prior-art family
'edge-free linear codes' -> Theta_lin(C7)=7^{1-1/delta}).  A set S is
dissociated iff all 2^|S| subset sums are distinct.

Provides exact D_7(1), D_7(2) by exhaustive search and randomized/greedy
witness search for larger m, plus rate conversions:
  L_n dimension floor: Theta_lin = 7^{1-1/delta}, delta=D_7(m)/m.
Prints JSON.
"""
import itertools, json, random, sys

P = 7

def is_dissociated(S, m):
    # S: list of ints encoding base-7 vectors
    digits = [[(v // P**i) % P for i in range(m)] for v in S]
    sums = {0}
    # represent each vector's contribution; build sums as tuples incrementally
    sumset = {(0,)*m}
    for d in digits:
        new = set()
        for s in sumset:
            t = tuple((s[i] + d[i]) % P for i in range(m))
            if t in sumset or t in new:
                return False
            new.add(t)
        sumset |= new
        if len(sumset) != 2 ** (len(S) - len(digits) + 1) * (2 ** (len(digits)-1)):
            pass
    return len(sumset) == 2 ** len(S)

def vec(d, m):
    v = 0
    for i, x in enumerate(d):
        v += (x % P) * P**i
    return v

def exhaustive_D1():
    best = 0; bw = None
    for mask in range(1, 1 << P):
        S = [i for i in range(P) if (mask >> i) & 1]
        if is_dissociated(S, 1):
            if len(S) > best:
                best, bw = len(S), S
    return best, bw

def greedy_random(m, target, trials=5000, seed=0):
    rnd = random.Random(seed)
    N = P ** m
    allv = list(range(N))
    for tr in range(trials):
        # random greedy (shuffle)
        order = allv[:]
        rnd.shuffle(order)
        S = []
        for v in order:
            if len(S) >= target:
                break
            # quick check via subset sums
            cand = S + [v]
            if is_dissociated(cand, m):
                S = cand
        if len(S) >= target:
            return S
    return None

def exhaustive_m2(target):
    # DFS fixing e0=1,e1=7 WLOG for spanning sets; branch over all candidates
    N = 49
    allv = [v for v in range(N) if v not in (1, 7)]
    # precompute add table
    digits = [tuple((v // P**i) % P for i in range(2)) for v in range(N)]
    add = [[vec(tuple((digits[a][i]+digits[b][i]) % P for i in range(2)), 2) for b in range(N)] for a in range(N)]
    init = [1, 7]
    sums = frozenset({0, 1, 7, 8})
    sol = []
    def dfs(start, sums, S):
        if len(S) >= target:
            sol.append(list(S)); return True
        if len(S) + (N - 1) - start < target - len(S):
            return False
        for idx in range(start, len(allv)):
            v = allv[idx]
            shifted = {add[v][s] for s in sums}
            if shifted & sums:
                continue
            ns = sums | shifted
            if dfs(idx + 1, ns, S + [v]):
                return True
        return False
    found = dfs(0, sums, init)
    return sol[0] if found else None

if __name__ == "__main__":
    out = {}
    d1, w1 = exhaustive_D1()
    out["D7_m1"] = {"D": d1, "witness": w1}
    print("D7(1) =", d1, w1, flush=True)
    for n in (5, 6):
        w = exhaustive_m2(n)
        out[f"D7_m2_ge{n}"] = w
        print(f"D7(2) >= {n}:", w, flush=True)
    for n in (7, 8):
        w = greedy_random(3, n, trials=3000, seed=n)
        out[f"D7_m3_ge{n}"] = w
        print(f"D7(3) >= {n}:", w, flush=True)
        if w:
            print("  verified:", is_dissociated(w, 3), flush=True)
    print(json.dumps(out))
