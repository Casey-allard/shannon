#!/usr/bin/env python3
"""Explore structured H in F_7^9 minimizing |F| = |image of cube in quotient|."""
import itertools, json, time, sys
import numpy as np
from lib import *

d = 9
cube = all_cube(d)

def Fsize_of(H, piv=None):
    if piv is None:
        H, piv = rref(H, d)
    if len(H) == 0:
        return None, len(H)
    Pmat = parity_check(H, d, piv)
    m = d - len(H)
    F = cube_image(Pmat, d, cube)
    return int(len(F)), len(H)

def test(name, rows):
    H, piv = rref(rows, d)
    if len(H) != len(rows):
        print(name, "dependent"); return
    ok = valid_subspace(H, d)
    if not ok:
        print(name, "INVALID H (contains cube vector)"); return
    n, k = Fsize_of(H, piv)
    print(f"{name:34s} k={k} |F|={n} density={n/7**(d-k):.4f}", flush=True)
    return n

test("(2,1,1)x3 blocks", [[2,1,1,0,0,0,0,0,0],[0,0,0,2,1,1,0,0,0],[0,0,0,0,0,0,2,1,1]])
test("(2,1,1)x3 shifted", [[0,2,1,1,0,0,0,0,0],[0,0,0,2,1,1,0,0,0],[0,0,0,0,0,0,2,1,1]])
test("chain 211-211-211 overlap1", [[2,1,1,0,0,0,0,0,0],[0,0,2,1,1,0,0,0,0],[0,0,0,0,2,1,1,0,0]])
test("chain 211 overlap2", [[2,1,1,0,0,0,0,0,0],[0,2,1,1,0,0,0,0,0],[0,0,2,1,1,0,0,0,0]])
test("k3 2111-chain", [[2,1,1,1,0,0,0,0,0],[0,0,2,1,1,1,0,0,0],[0,0,0,0,2,1,1,1,0]])
test("k3 spread supports 3/3/3", [[2,1,1,0,0,0,0,0,0],[0,0,0,2,1,1,0,0,0],[0,0,0,0,0,0,2,1,1]])
test("k3 (2,1,1,1,0..)+(0,2,1,1,1,0..)+(0,0,2,1,1,1,0..)", [[2,1,1,1,0,0,0,0,0],[0,2,1,1,1,0,0,0,0],[0,0,2,1,1,1,0,0,0]])
test("k3 blocks (3,3,3) mixed h=112,113,123", [[1,1,2,0,0,0,0,0,0],[0,0,0,1,1,3,0,0,0],[0,0,0,0,0,0,1,2,3]])
test("k2 (211)x2 disjoint", [[2,1,1,0,0,0,0,0,0],[0,0,0,2,1,1,0,0,0]])
test("k2 overlap (211)(0211..)", [[2,1,1,0,0,0,0,0,0],[0,2,1,1,0,0,0,0,0]])
test("k2 (2111)+(2111) disjoint", [[2,1,1,1,0,0,0,0,0],[0,0,0,0,2,1,1,1,0]])
test("k2 (21111)+(...) sparse", [[2,1,1,1,1,0,0,0,0],[0,0,0,0,0,2,1,1,1]])
test("k2 (2,1,1,1,1,1,0,0,0)+(0..2,1,1,1,1,1?)", [[2,1,1,1,0,0,0,0,0],[0,0,0,2,1,1,1,0,0]])
test("k2 (2,1)+(2,1)+(rest0)", [[2,1,0,0,0,0,0,0,0],[0,0,2,1,0,0,0,0,0]])
test("k4 blocks (211)x4 impossible d=12", [[2,1,1,0,0,0,0,0,0],[0,0,0,2,1,1,0,0,0],[0,0,0,0,0,0,2,1,1]])
