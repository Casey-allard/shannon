"""Random search over P3-star-fitting tensors for flattening rank drops.

(A) all 8 free parameters of the translation-invariant P3 ansatz (not imposing
    reflection symmetry): T[a,b,c]=f(b-a,c-a), f(0,0)=1.
(B) general non-circulant P3 tensors with random integer/Binary coefficients.
We screen ranks modulo primes; if a prime gives rank 7 on a mode this pins the Q
rank to 7 on that mode.  Any candidate with all modular ranks <7 is rechecked exactly.
"""
import sys
sys.dont_write_bytecode = True
import os, json
from fractions import Fraction
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib_tensors import P, flatten_matrix, rank_mod, rank_int_bareiss
from families import _zero

def rank_modes(T, primes=(2,3,5,7,11)):
    A = np.asarray(T, dtype=object)
    out = []
    for m in range(3):
        M = flatten_matrix(A, 3, (m,))
        rr = {p: int(rank_mod(M,p)) for p in primes}
        out.append(rr)
    return out

def p3_allowed(a,b,c):
    return ((b-a)%P in (0,1,6)) and ((c-a)%P in (0,1,6))

rng = np.random.default_rng(12345)
found = []
# (A) circulant P3
pairs = [(db,dc) for db in (-1,0,1) for dc in (-1,0,1) if not (db==0 and dc==0)]
for trial in range(4000):
    vals = rng.choice([-3,-2,-1,0,1,2,3], size=8)
    T = _zero(3)
    T[(0,0,0)] = 1
    for v in range(P):
        T[(v,v,v)] = 1
    for (db,dc), val in zip(pairs, vals):
        for a in range(P):
            T[(a,(a+db)%P,(a+dc)%P)] = int(val)
    rr = rank_modes(T)
    if all(max(r.values()) < 7 for r in rr):
        # check exact
        ex = []
        A = np.asarray(T, dtype=object)
        for m in range(3):
            ex.append(int(rank_int_bareiss(flatten_matrix(A,3,(m,)))))
        found.append(("circulant", [int(x) for x in vals], ex, rr))
        print("circulant candidate", vals, ex, flush=True)
print("circulant search done, candidates:", len(found), flush=True)

# (B) general P3 random sparse/dense over integers
sup = [(a,b,c) for a,b,c in __import__('itertools').product(range(P),repeat=3) if p3_allowed(a,b,c)]
off = [t for t in sup if not (t[0]==t[1]==t[2])]
for trial in range(3000):
    T = _zero(3)
    for v in range(P): T[(v,v,v)] = 1
    mode = trial % 3
    if mode == 0:
        for t in off: T[t] = int(rng.choice([-2,-1,0,1,2]))
    elif mode == 1:
        k = int(rng.integers(4, 30))
        js = rng.choice(len(off), size=k, replace=False)
        for j in js: T[off[int(j)]] = int(rng.choice([-2,-1,1,2]))
    else:
        # Boolean over F_2-style entries
        for t in off: T[t] = int(rng.integers(0,2))
    rr = rank_modes(T)
    if all(max(r.values()) < 7 for r in rr):
        ex = []
        A = np.asarray(T, dtype=object)
        for m in range(3):
            ex.append(int(rank_int_bareiss(flatten_matrix(A,3,(m,)))))
        if any(e < 7 for e in ex):
            found.append(("general", mode, ex, rr))
            print("general candidate", mode, ex, rr, flush=True)
            if len(found) > 25: break
print("general search done, found total", len(found), flush=True)
out = os.path.join(HERE, "..", "outputs", "p3_rank_search.json")
with open(out, "w") as fh:
    json.dump(found, fh, indent=1, default=str)
