#!/usr/bin/env python3
"""Exact rational D4 certificates by block-map ansatz A=B=block-indicator partition of 7
into 4 nonempty blocks, C free. If the linear system for the 7 column vectors c_b is
consistent over Q, gives explicit rational maps. Also records numeric-certificate status."""
import sys, os, json, time, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
import w3p5_lib as L
from p1_candidates import get_candidates

def solve_linear_exact(A, b):
    m = len(A); n = len(A[0]) if m else 0
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(m)]
    piv = []; r = 0
    for c in range(n):
        pr = None
        for i in range(r, m):
            if M[i][c] != 0:
                pr = i; break
        if pr is None: continue
        M[r], M[pr] = M[pr], M[r]
        inv = Fraction(1) / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(n + 1)]
        piv.append(c); r += 1
        if r == m: break
    for i in range(r, m):
        if all(M[i][c] == 0 for c in range(n)) and M[i][n] != 0:
            return None
    x = [Fraction(0)] * n
    for i, c in enumerate(piv):
        x[c] = M[i][n]
    return x

def partitions_into_4():
    def rec(v, blocks):
        if v == 7:
            if len(blocks) == 4:
                yield [list(b) for b in blocks]
            return
        for i in range(len(blocks)):
            blocks[i].append(v); yield from rec(v+1, blocks); blocks[i].pop()
        if len(blocks) < 4:
            blocks.append([v]); yield from rec(v+1, blocks); blocks.pop()
    yield from rec(0, [])

PARTS = list(partitions_into_4())

def block_ansatz(T, blocks):
    blockof = {}
    for i, Bk in enumerate(blocks):
        for u in Bk:
            blockof[u] = i
    D = [[[Fraction(0) for _ in range(4)] for _ in range(4)] for _ in range(7)]
    for u in range(7):
        for a in range(7):
            for b in range(7):
                t = T[u][a][b]
                if t:
                    D[b][blockof[u]][blockof[a]] += t
    A = []; rhs = []
    for i in range(4):
        for j in range(4):
            for k in range(4):
                row = [Fraction(0)] * 28
                for b in range(7):
                    row[b*4 + k] += D[b][i][j]
                A.append(row); rhs.append(Fraction(1) if i == j == k else Fraction(0))
    sol = solve_linear_exact(A, rhs)
    if sol is None:
        return None
    # maps: A=B=M (4x7 indicator), C rows? c_b vectors: c_b(k)=sol[b*4+k]; C[k][b] = sol[b*4+k]
    As = [[Fraction(1) if blockof[u] == i else Fraction(0) for u in range(7)] for i in range(4)]
    Bs = [row[:] for row in As]
    Cs = [[sol[b*4 + k] for b in range(7)] for k in range(4)]
    return As, Bs, Cs

if __name__ == "__main__":
    cands = get_candidates()
    out = {"meta":{"agent":"c7-t-w3","phase":1,"method":"exact A=B block-indicator ansatz over all S(7,4)=350 partitions; C solved over Q"},
           "candidates":{}}
    t0 = time.time()
    for name, (T, desc) in cands.items():
        t = time.time()
        found = None
        for blocks in PARTS:
            maps = block_ansatz(T, blocks)
            if maps is not None:
                ok, Phi = L.verify_D4_exact(T, *maps)
                if ok:
                    found = (blocks, maps)
                    break
        rec = {"description": desc, "found_exact": found is not None}
        if found is not None:
            blocks, maps = found
            rec["blocks"] = blocks
            rec["maps_exact"] = [[[str(x) for x in row] for row in M] for M in maps]
        rec["seconds"] = round(time.time()-t, 2)
        out["candidates"][name] = rec
        print(name, "block_ansatz exact:", rec["found_exact"], (found[0] if found else ""), flush=True)
    out["elapsed_s"] = round(time.time()-t0, 2)
    with open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs", "p1_block_ansatz.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("elapsed", out["elapsed_s"])
