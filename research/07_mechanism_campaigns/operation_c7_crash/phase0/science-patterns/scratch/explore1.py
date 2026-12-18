#!/usr/bin/env python3
"""Explore 980 optimal C7^2 10-codes: Fourier (7-fold diffraction), squares, dipole moments."""
import numpy as np, itertools, collections, json, math

TXT = "/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt"
lines = [l.strip() for l in open(TXT) if l.strip()]
print("n codes", len(lines))
codes = []
for l in lines:
    a = tuple(int(t) for t in l.split())
    codes.append(set((x // 7, x % 7) for x in a))
print("sizes", collections.Counter(len(c) for c in codes))

# Fourier spectrum on Z7^2
w = np.exp(2j * np.pi / 7)
freqs = [(a,b) for a in range(7) for b in range(7) if (a,b) != (0,0)]
maxabs = []
for C in codes:
    F = np.zeros(len(freqs), dtype=complex)
    for i,(a,b) in enumerate(freqs):
        F[i] = sum(w**((a*x + b*y) % 7) for (x,y) in C)
    maxabs.append(np.max(np.abs(F)))
maxabs = np.array(maxabs)
print("max |F| histogram:", collections.Counter(np.round(maxabs,3)).most_common(20))
print("max|F| mean", maxabs.mean())

# aggregate |F|^2 across frequencies and codes
agg = np.zeros(len(freqs))
for C in codes:
    for i,(a,b) in enumerate(freqs):
        agg[i] += abs(sum(w**((a*x + b*y) % 7) for (x,y) in C))**2
agg /= len(codes)
print("mean |F|^2 top:", [(freqs[i], round(agg[i],2)) for i in np.argsort(-agg)[:20]])

# look at the distribution of |F| for all (code,freq): is there a 'Bragg peak'?
allF = np.array([abs(sum(w**((a*x + b*y) % 7) for (x,y) in C)) for C in codes for (a,b) in freqs])
print("all |F| quantiles", np.round(np.quantile(allF, [0,.5,.9,.99,1]),2))

# phases on the top frequency
for i in np.argsort(-agg)[:5]:
    a,b = freqs[i]
    vals = np.array([sum(w**((a*x + b*y) % 7) for (x,y) in C) for C in codes])
    angs = np.round(np.angle(vals),2)
    print("freq", (a,b), "arg hist", collections.Counter(angs).most_common(10))

# 4-cycles in complement graph C7bar  (block differences in {+-2,+-3})
def n4cycles_diffset(D):
    # count 4-cycles through 0 in Cayley graph on Z7 with connection D
    n = 0
    for d1 in D:
        for d2 in D:
            for d3 in D:
                d4 = (-d1-d2-d3) % 7
                if d4 in D:
                    # partial sums distinct
                    s1 = d1 % 7; s2 = (d1+d2) % 7; s3 = (d1+d2+d3) %7
                    if len({0, s1, s2, s3}) == 4:
                        n += 1
    return n
print("4-cycles through vertex in C7bar:", n4cycles_diffset({2,3,4,5}))
print("4-cycles through vertex in C7:", n4cycles_diffset({1,6}))

# enumerate the 4-cycles starting at 0 in C7bar explicitly
cyc = []
for d1 in {2,3,4,5}:
    for d2 in {2,3,4,5}:
        for d3 in {2,3,4,5}:
            d4 = (-d1-d2-d3) % 7
            if d4 in {2,3,4,5}:
                s1 = d1 % 7; s2 = (d1+d2) % 7; s3 = (d1+d2+d3) %7
                if len({0,s1,s2,s3}) == 4:
                    cyc.append((0,s1,s2,s3))
print("num 4cycles through 0 =", len(cyc), cyc[:10])

# affine 'square' counts: rectangles {x,y,z,w}: x+y=z+w in codes (additive energy)
def additive_energy(S):
    cnt = collections.Counter()
    for a in S:
        for b in S:
            cnt[(a[0]+b[0])%7,(a[1]+b[1])%7] += 1
    return sum(v*v for v in cnt.values()), len(cnt)
ae = [additive_energy(C) for C in codes]
print("additive energy/sumset sizes hist:", collections.Counter(ae).most_common(10))

# Sum of coordinates (mean) mod 7 for each code
means = collections.Counter()
for C in codes:
    sx = sum(x for x,y in C)%7; sy = sum(y for x,y in C)%7
    means[(sx,sy)] += 1
print("sum-of-coords distribution: n distinct", len(means), "top", means.most_common(10))

# The "dipole" complex value D = sum over C of w^{x-y}? etc
dd = []
for C in codes:
    D = sum(w**((x-y)%7) for x,y in C)
    dd.append(abs(D))
print("dipole |sum w^{x-y}| mean", np.mean(dd), "max", max(dd), "hist", collections.Counter(np.round(dd,2)).most_common(8))
