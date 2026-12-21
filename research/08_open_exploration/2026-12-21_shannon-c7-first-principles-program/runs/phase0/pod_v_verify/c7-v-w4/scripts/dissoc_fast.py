#!/usr/bin/env python3
"""Fast bitset exact search for dissociated sets in F_7^m (D_7(m)).
A set S is dissociated iff no nonzero x in {-1,0,1}^|S| has sum x_i c_i = 0,
equivalently all 2^|S| subset sums are distinct (bitset of F_7^m values).
m=2: 49-bit masks; m=3: 343-bit masks.
"""
import sys, json, random, itertools, time

P = 7

def add_table(m):
    N = P ** m
    # digit vectors and translation tables for each v (permutation of values)
    digs = [tuple((v // P**i) % P for i in range(m)) for v in range(N)]
    def enc(t):
        return sum(t[i] * P**i for i in range(m))
    add = []
    for v in range(N):
        dv = digs[v]
        add.append([enc(tuple((digs[s][i] + dv[i]) % P for i in range(m))) for s in range(N)])
    return N, add

def shift_mask(mask, perm):
    out = 0
    x = mask
    while x:
        lsb = x & -x
        s = lsb.bit_length() - 1
        out |= 1 << perm[s]
        x ^= lsb
    return out

def check_bitset(S, add):
    mask = 1
    for v in S:
        sh = shift_mask(mask, add[v])
        if sh & mask:
            return False
        mask |= sh
    return True

def dfs_m2(target, verbose=False):
    N = 49; N2, add = add_table(2)
    assert N == N2
    init = [1, 7]
    mask = 1 | (1 << 1) | (1 << 7) | (1 << 8)
    allv = [v for v in range(N) if v not in (1, 7)]
    t0 = time.time()
    nodes = [0]
    sol = []
    def dfs(start, mask, S):
        nodes[0] += 1
        if len(S) >= target:
            sol.append(list(S)); return True
        if len(S) + (len(allv) - start) < target:
            return False
        for idx in range(start, len(allv)):
            v = allv[idx]
            sh = shift_mask(mask, add[v])
            if sh & mask:
                continue
            if dfs(idx + 1, mask | sh, S + [v]):
                return True
            if nodes[0] % 5000 == 0 and verbose:
                print("nodes", nodes[0], "depth", len(S), "t", time.time()-t0, flush=True)
        return False
    ok = dfs(0, mask, init)
    return (sol[0] if ok else None), nodes[0], time.time() - t0

def random_m(m, target, trials, seed=0):
    N, add = add_table(m)
    rng = random.Random(seed)
    for tr in range(trials):
        S = [P**i for i in range(m)]
        mask = 0
        for v in S:
            sh = shift_mask(mask, add[v]); mask = (mask | sh) | (1 << v) if False else None
        # simpler: recompute mask from set by shifting
        mask = 1
        for v in S:
            sh = shift_mask(mask, add[v])
            if sh & mask:
                break
            mask |= sh
        order = list(range(N)); rng.shuffle(order)
        for v in order:
            if v in S: continue
            if len(S) >= target: break
            sh = shift_mask(mask, add[v])
            if sh & mask: continue
            mask |= sh; S.append(v)
        if len(S) >= target:
            return S
    return None

if __name__ == "__main__":
    m = int(sys.argv[1]); target = int(sys.argv[2])
    if m == 2 and target == 6:
        sol, nodes, t = dfs_m2(6, verbose=True)
        print(json.dumps({"m": 2, "target": 6, "witness": sol, "nodes": nodes, "secs": round(t, 2)}), flush=True)
    elif m == 3:
        sol = random_m(3, target, 3000, seed=target)
        print(json.dumps({"m": 3, "target": target, "witness": sol, "verified": (check_bitset(sol, add_table(3)[1]) if sol else None)}), flush=True)
