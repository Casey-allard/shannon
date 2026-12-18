#!/usr/bin/env python3
"""Check exact mixed S2a/S3b/C2 rates using MULTIPLE 5D realizations simultaneously
(e.g., baseR5 + b=9(c=366) + b=10(c=365) + any new witnesses)!"""
import math
import numpy as np

WAVE25 = 3.258839180620259

def sig(w):
    return (w[0], w[1], w[3], w[2], w[4], w[6], w[5])

def norm(w):
    m = max(w)
    if m <= 0:
        return (0.0,)*7, -1e300
    return tuple(x/m for x in w), math.log(m)

def s2a(a, la, b, lb):
    r = (
        a[0]*b[0] + a[5]*b[3] + a[6]*b[2] + a[3]*b[6] + a[2]*b[5],
        a[1]*b[1] + a[2]*b[2] + a[2]*b[3] + a[3]*b[2] + a[3]*b[3],
        a[2]*b[1] + a[1]*b[3],
        a[3]*b[1] + a[1]*b[2],
        a[4]*b[1] + a[1]*b[4],
        a[5]*b[1] + a[1]*b[6],
        a[6]*b[1] + a[1]*b[5],
    )
    rn, ln = norm(r)
    return rn, la + lb + ln

def s3b(a, la, b, lb, c, lc):
    r = (
        a[0]*b[0]*c[0] + a[0]*b[5]*c[2] + a[1]*b[2]*c[6] + a[1]*b[3]*c[5]
        + a[1]*b[6]*c[3] + a[2]*b[0]*c[5] + a[2]*b[5]*c[1] + a[2]*b[5]*c[3]
        + a[3]*b[0]*c[6] + a[3]*b[6]*c[1] + a[3]*b[6]*c[3] + a[5]*b[1]*c[3]
        + a[5]*b[3]*c[1] + a[5]*b[3]*c[3] + a[6]*b[1]*c[2] + a[6]*b[2]*c[0]
        + a[6]*b[3]*c[2],
        a[0]*b[6]*c[3] + a[1]*b[1]*c[1] + a[1]*b[6]*c[2] + a[2]*b[1]*c[5]
        + a[2]*b[3]*c[5] + a[2]*b[5]*c[1] + a[3]*b[1]*c[6] + a[3]*b[3]*c[5]
        + a[3]*b[5]*c[1] + a[5]*b[6]*c[3],
        a[1]*b[0]*c[2] + a[1]*b[2]*c[1] + a[2]*b[0]*c[0] + a[2]*b[2]*c[6] + a[2]*b[5]*c[2],
        a[1]*b[0]*c[3] + a[1]*b[3]*c[1] + a[3]*b[0]*c[0] + a[3]*b[2]*c[6] + a[3]*b[5]*c[2],
        0.0,
        a[1]*b[1]*c[5] + a[1]*b[5]*c[1] + a[5]*b[1]*c[1] + a[5]*b[6]*c[6],
        a[1]*b[1]*c[6] + a[1]*b[6]*c[1] + a[6]*b[1]*c[1] + a[6]*b[6]*c[6],
    )
    rn, ln = norm(r)
    return rn, la + lb + lc + ln

def eval_c2(a, la, b, lb):
    best = -1e300
    for aa in (a, sig(a)):
        for bb in (b, sig(b)):
            v = aa[0]*bb[0] + aa[1]*bb[6] + aa[2]*bb[5] + aa[3]*bb[6] + aa[5]*bb[3] + aa[6]*bb[1] + aa[6]*bb[2]
            if v > 0:
                lv = la + lb + math.log(v)
                if lv > best:
                    best = lv
    return best

def eval_family(name, base_list, max_k=24):
    # Pareto pool per k (keep top-4 distinct by B, N, H, C2)
    pools = {1: []}
    for w in base_list:
        wn, ln = norm(tuple(float(x) for x in w))
        pools[1].append((wn, ln))
    best_rate = 0.0
    best_desc = ""
    for k in range(2, max_k + 1):
        cands = []
        for i in range(1, k // 2 + 1):
            j = k - i
            for a, la in pools[i]:
                for b, lb in pools[j]:
                    for aa in (a, sig(a)):
                        w, l = s2a(aa, la, b, lb)
                        cands.append((w, l))
        for i in range(1, k // 3 + 1):
            for j in range(i, (k - i) // 2 + 1):
                m = k - i - j
                for a, la in pools[i]:
                    for b, lb in pools[j]:
                        for c, lc in pools[m]:
                            w, l = s3b(a, la, b, lb, c, lc)
                            cands.append((w, l))
        # Evaluate C2 between any pair in cands? First keep top-6 by different objectives!
        # Objectives: C2(w,w), log(B), log(N), log(H), log(B+H)
        scored = []
        for w, l in cands:
            lc2 = eval_c2(w, l, w, l)
            rate = math.exp(lc2 / (10.0 * k))
            if rate > best_rate:
                best_rate = rate
                best_desc = f"k={k} (d={10*k})"
            scored.append((lc2, l + math.log(max(w[0],1e-300)), l + math.log(max(w[1],1e-300)), l + math.log(max(w[5]+w[6],1e-300)), w, l))
        kept = []
        seen = set()
        for col in range(4):
            scored.sort(key=lambda x: x[col], reverse=True)
            for item in scored[:2]:
                key = tuple(round(v, 7) for v in item[4]) + (round(item[5], 5),)
                if key not in seen:
                    seen.add(key)
                    kept.append((item[4], item[5]))
        pools[k] = kept
    # Also check heterogeneous C2(pool[i], pool[j]) for i+j <= 2*max_k!
    for i in range(1, max_k + 1):
        for j in range(i, max_k + 1):
            for a, la in pools[i]:
                for b, lb in pools[j]:
                    lc2 = eval_c2(a, la, b, lb)
                    rate = math.exp(lc2 / (5.0 * (i + j)))
                    if rate > best_rate:
                        best_rate = rate
                        best_desc = f"hetC2 ({i},{j}) d={5*(i+j)}"
    print(f"[{name:30s}] best_rate = {best_rate:.12f} ({best_desc}) vs Wave25={WAVE25:.12f} {'>>> BEAT!!' if best_rate > WAVE25 else ''}")

R0 = (359, 322, 19, 26, 8, 8, 8)   # baseR5 (c=367, b=8)
R9 = (358, 317, 25, 24, 9, 9, 9)   # probe_pairs b=9 (c=366, N=317)
R10 = (357, 312, 26, 27, 10, 10, 10) # probe_pairs b=10 (c=365, N=312)

eval_family("baseR5 alone", [R0], max_k=16)
eval_family("baseR5 + b=9(c=366)", [R0, R9], max_k=16)
eval_family("baseR5 + b=9 + b=10", [R0, R9, R10], max_k=16)
# Test hypothetical: what if a NEW 367-crystal gives b=9, c=367, N=317 (only +1 port over baseR5!)?
eval_family("HYPO b=9, c=367, N=317", [(358, 317, 25, 25, 9, 9, 9)], max_k=16)
eval_family("HYPO b=9, c=367, N=310", [(358, 310, 28, 29, 9, 9, 9)], max_k=16)
eval_family("HYPO b=9, c=367, N=300", [(358, 300, 33, 34, 9, 9, 9)], max_k=16)
eval_family("HYPO b=9, c=367, N=290", [(358, 290, 38, 39, 9, 9, 9)], max_k=16)
# What if baseR5 + b=9(c=367, N=300) MIXED?
eval_family("baseR5 + HYPO(b=9,c=367,N=300)", [R0, (358, 300, 33, 34, 9, 9, 9)], max_k=16)
# What about asymmetric b0=9, b1=8, c=367 (I0=367, I1=366, B=358, H=9, V=8)?
eval_family("HYPO asym(367,366) b=(9,8) N=320", [(358, 320, 23, 24, 8, 9, 8)], max_k=16)
eval_family("HYPO asym(367,366) b=(10,9) N=318", [(357, 318, 24, 25, 9, 10, 9)], max_k=16)
eval_family("HYPO asym(367,366) b=(11,10) N=315", [(356, 315, 26, 26, 10, 11, 10)], max_k=16)
