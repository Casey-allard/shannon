#!/usr/bin/env python3
"""Wedge B / Cycle 2 / B3-I feasibility sampler.
For an anchored 33-orbit R (axis-0 slices S_0 ⊔ S_1 = R), estimate the fraction of splits that pass
  (W) inner-axis window-deficit filter: for each inner axis j, sum_u max(0, 3 - min(a_u, b_u)) <= 7
      (a_u = |S_0 ∩ slab_j(u,u+1)|, b_u = |S_1 ∩ slab_j(u,u+1)|; from alpha(P_6 ⊠ K_2 ⊠ C_7^2) = 30)
  (Z) size window 13 <= |S_0|, |S_1| <= 20
  (F) f(S) = alpha(C_7^3 - N[S]) >= 13 for S = S_0 and S = S_1  (residual must host S_6 / S_2)
Usage: wb_c2_split_sampler.py <oid> [samples]
"""
import sys, random, json
from itertools import product
sys.path.insert(0, '/home/callard/shannon/research/02_discovery_stages/stage20/probes')
from wb_b3_cpsat import load_orbits

IDX = {p: i for i, p in enumerate(product(range(7), repeat=3))}
NB = [0] * 343
for p, i in IDX.items():
    m = 0
    for d in product((-1, 0, 1), repeat=3):
        q = tuple((p[k] + d[k]) % 7 for k in range(3))
        m |= 1 << IDX[q]
    NB[i] = m
ALL = (1 << 343) - 1


def alpha_ge(cand, need, cur=0):
    """exact: is alpha(G[cand]) >= need ?  simple greedy-colouring bounded B&B on bitsets"""
    if cur >= need:
        return True
    if cur + bin(cand).count('1') < need:
        return False
    # colouring bound: greedy clique cover? use simple: pick vertex of max closed-nbhd in cand
    while cand:
        v = (cand & -cand).bit_length() - 1
        # branch include v
        if alpha_ge(cand & ~NB[v], need, cur + 1):
            return True
        cand &= ~(1 << v)
        if cur + bin(cand).count('1') < need:
            return False
    return False


def clique_cover_bound(cand):
    # greedy partition into 2x2x2 boxes cliques: upper bound on alpha
    cnt = 0
    c = cand
    while c:
        v = (c & -c).bit_length() - 1
        c &= ~NB[v]  # remove closed nbhd: this is a greedy IS -> lower bound, not upper; skip
        cnt += 1
    return cnt


def main():
    oid = int(sys.argv[1]); S = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    R = load_orbits()[oid]
    Ridx = [IDX[p] for p in R]
    rng = random.Random(oid)
    passW = passZW = passF = 0
    tested_F = 0
    for s in range(S):
        mask = [rng.random() < 0.5 for _ in range(33)]
        S0 = [Ridx[i] for i in range(33) if mask[i]]
        S1 = [Ridx[i] for i in range(33) if not mask[i]]
        if not (13 <= len(S0) <= 20 and 13 <= len(S1) <= 20):
            continue
        passZW += 0  # counted below
        ok = True
        for j in range(3):
            bad = 0
            for u in range(7):
                sl = {u, (u + 1) % 7}
                a = sum(1 for i, p in enumerate(R) if mask[i] and p[j] in sl)
                b = sum(1 for i, p in enumerate(R) if (not mask[i]) and p[j] in sl)
                bad += max(0, 3 - min(a, b))
            if bad > 7:
                ok = False; break
        if not ok:
            continue
        passW += 1
        if tested_F < 300:
            tested_F += 1
            m0 = 0
            for i in S0: m0 |= NB[i]
            m1 = 0
            for i in S1: m1 |= NB[i]
            if alpha_ge(ALL & ~m0, 13) and alpha_ge(ALL & ~m1, 13):
                passF += 1
    # fraction of all 2^33 splits in size window
    from math import comb
    zw = sum(comb(33, k) for k in range(13, 21)) / 2 ** 33
    print(json.dumps({"oid": oid, "samples": S, "size_window_frac": zw, "passW_frac": passW / S,
                      "F_tested": tested_F, "F_pass": passF,
                      "est_splits_passing_WZ": passW / S * 2 ** 33,
                      "est_splits_passing_WZF": (passW / S * 2 ** 33) * (passF / max(tested_F, 1))}))


if __name__ == '__main__':
    main()
