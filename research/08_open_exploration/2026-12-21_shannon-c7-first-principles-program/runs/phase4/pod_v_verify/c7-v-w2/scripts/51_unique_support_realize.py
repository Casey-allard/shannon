#!/usr/bin/env python3
"""Phase-4 independent attack on alpha(Q^2) in {21,22,23}.

Step A: verify all size-23 feasible row-count vectors are 0/1 (already done in
50_rowfibre_probe_verify: no feasible m with any m_x>=2).
Step B: enumerate the Aut(Q) orbit of one size-23 0/1 support (from my 43 ILP
witness), and solve the 49-var MILP with no-good cuts for all orbit members. If
infeasible, this orbit is the UNIQUE size-23 row support up to Aut(Q).
Step C: test whether that support R is realizable by an independent set in Q^2:
choose one column y_x in V(Q) for each x in R such that for every Q-edge xx' in
Q[R], y_x and y_x' are non-adjacent in Q. Any independent 23-set has column
counts also a size-23 row-type solution, hence 0/1 (by Step A symmetry), so
columns are distinct; enforced by column<=1 constraints (valid for size-23).
If Step C is infeasible, alpha(Q^2)<=22.
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import os
import time

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, csr_matrix, vstack

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE) + "/outputs"
spec = importlib.util.spec_from_file_location("q", os.path.join(HERE, "40_qh_verify.py"))
q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q)
A = q.build_Q((1, 2, 3))
V = [(a, b) for a in range(7) for b in range(7)]
idx = {v: i for i, v in enumerate(V)}
S = set(q.quotient_S((1, 2, 3)))
adjmask = []
for i, v in enumerate(V):
    m = 0
    for j, w in enumerate(V):
        if i != j and ((w[0] - v[0]) % 7, (w[1] - v[1]) % 7) in S:
            m |= 1 << j
    adjmask.append(m)
# maximal cliques BK
cl = []


def bk(R, P, X):
    if not P and not X:
        cl.append(R)
        return
    PX = P | X
    best = -1
    u = None
    t = PX
    while t:
        v = (t & -t).bit_length() - 1
        t &= t - 1
        c = (P & adjmask[v]).bit_count()
        if c > best:
            best = c
            u = v
    cand = P if u is None else (P & ~adjmask[u])
    while cand:
        bit = cand & -cand
        v = bit.bit_length() - 1
        cand &= ~bit
        bk(R | bit, P & adjmask[v], X & adjmask[v])
        P &= ~bit
        X |= bit


bk(0, (1 << 49) - 1, 0)
cl = [[i for i in range(49) if (mm >> i) & 1] for mm in cl]
print("maximal cliques", len(cl), flush=True)
rows = []
cols = []
vals = []
for r, C in enumerate(cl):
    for x in C:
        rows.append(r); cols.append(x); vals.append(1.0)
Mc = coo_matrix((vals, (rows, cols)), shape=(len(cl), 49)).tocsr()
ones = np.ones((1, 49))
# witness support from my 43 json (or Pod V)
w = json.load(open("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase3/pod_v_verify/c7-v-w2/outputs/43_rowcount_ilp.json"))["m"]
Rw = [i for i, x in enumerate(w) if x]
print("my witness support", Rw, "size", len(Rw), flush=True)
# Aut(Q): linear matrices preserving S
mats = []
for a, b, c, d in itertools.product(range(7), repeat=4):
    if (a * d - b * c) % 7 == 0:
        continue
    ok = True
    for x, y in S:
        if ((a * x + b * y) % 7, (c * x + d * y) % 7) not in S:
            ok = False
            break
    if ok:
        mats.append((a, b, c, d))
print("linear aut mats", len(mats), mats, flush=True)
assert len(mats) == 6
perms = []
for a, b, c, d in mats:
    for t1, t2 in itertools.product(range(7), repeat=2):
        perms.append([idx[((a * v[0] + b * v[1] + t1) % 7, (c * v[0] + d * v[1] + t2) % 7)] for v in V])
print("aut perms", len(perms), flush=True)


def orbit(mask):
    out = set()
    for p in perms:
        m = 0
        for i in range(49):
            if (mask >> i) & 1:
                m |= 1 << p[i]
        out.add(m)
    return out


wmask = sum(1 << i for i in Rw)
orb = orbit(wmask)
print("orbit size of witness support", len(orb), flush=True)
# verify each orbit member feasible size23 0/1 and no duplicate list
orb_list = sorted(orb)
# Step B MILP over m in {0,1}: sum=23, cliques<=4, no-good for orbit masks
rows_n = []
for om in orb_list:
    rows_n.append([1.0 if (om >> i) & 1 else 0.0 for i in range(49)])
A_ng = csr_matrix(np.array(rows_n))
A_all = vstack([Mc, A_ng, csr_matrix(ones)], format="csr")
lb = -np.inf * np.ones(A_all.shape[0]); ub = np.concatenate([4 * np.ones(len(cl)), 22 * np.ones(len(orb_list)), [23.0]])
lb[-1] = 23.0
# use equality for last row via lb=ub
t0 = time.time()
res = milp(c=-np.ones(49), integrality=np.ones(49), bounds=Bounds(0, 1),
           constraints=LinearConstraint(A_all, lb, ub), options={"time_limit": 60})
print("exclude-orbit MILP status", res.status, res.message, "obj", None if res.fun is None else -res.fun,
      "time", round(time.time() - t0, 2), flush=True)
unique_orbit = (res.status == 2)
out = {"num_cliques": len(cl), "aut_order": len(perms), "orbit_size": len(orb), "witness_support": Rw,
       "exclude_orbit_status": int(res.status), "exclude_orbit_message": str(res.message),
       "exclude_orbit_obj": None if res.fun is None else float(-res.fun), "unique_orbit": unique_orbit}
# Step C: realizability of support Rw (all orbit members equivalent under Aut(Q), which
# extends to Aut(Q^2) preserving independence; use Rw representative).
# variables z[x,y] for x in Rw, y in 0..48 ; index pos*49+y
R = Rw
nR = len(R)
varidx = {(x, y): p * 49 + y for p, x in enumerate(R) for y in range(49)}
rows_c = []; cols_c = []; data_c = []; ub_c = []
r = 0
# row sums = 1
for x in R:
    for y in range(49):
        rows_c.append(r); cols_c.append(varidx[(x, y)]); data_c.append(1.0)
    ub_c.append(1.0); r += 1
# column <= 1 (valid for size-23 independent sets: column count vector is a size-23 row-type solution, hence 0/1)
for y in range(49):
    for x in R:
        rows_c.append(r); cols_c.append(varidx[(x, y)]); data_c.append(1.0)
    ub_c.append(1.0); r += 1
# conflict constraints: for adjacent x,x' in Q[R], y' in N_Q(y) (distinct, adjacent)
edgesR = [(x, xp) for i, x in enumerate(R) for xp in R[i + 1:] if A[x, xp]]
print("induced edges on support", len(edgesR), flush=True)
for x, xp in edgesR:
    for y in range(49):
        # y' adjacent to y in Q
        for yp in range(49):
            if A[y, yp]:
                rows_c.append(r); cols_c.append(varidx[(x, y)]); data_c.append(1.0)
                rows_c.append(r); cols_c.append(varidx[(xp, yp)]); data_c.append(1.0)
                ub_c.append(1.0); r += 1
A_c = coo_matrix((data_c, (rows_c, cols_c)), shape=(r, nR * 49)).tocsr()
print("realizability MILP vars", nR * 49, "constraints", r, "nnz", A_c.nnz, flush=True)
t0 = time.time()
# first nR rows are row sums == 1; remaining are column<=1/conflicts<=1
lb_c = np.array([1.0] * nR + [-np.inf] * (r - nR))
res2 = milp(c=np.zeros(nR * 49), integrality=np.ones(nR * 49), bounds=Bounds(0, 1),
            constraints=LinearConstraint(A_c, lb_c, np.array(ub_c)), options={"time_limit": 180})
print("realizability MILP status", res2.status, res2.message, "time", round(time.time() - t0, 2), flush=True)
out["realize_status"] = int(res2.status)
out["realize_message"] = str(res2.message)
out["realize_sol"] = None
if res2.x is not None:
    z = np.round(res2.x).astype(int)
    sol = []
    for p, x in enumerate(R):
        ys = [y for y in range(49) if z[p * 49 + y]]
        sol.append((x, ys))
    out["realize_sol"] = sol
    print("realize solution first entries", sol[:5], flush=True)
    # verify it is an independent set in Q^2
    code = [(x, ys[0]) for x, ys in sol if len(ys) == 1]
    chk = q.verify_code(A, code, 2)
    print("realize verification", {k: v for k, v in chk.items() if k != "bad_sample"}, flush=True)
    out["realize_verified"] = {k: v for k, v in chk.items() if k != "bad_sample"}
with open(os.path.join(OUT, "51_unique_support_realize.json"), "w") as f:
    json.dump(out, f, indent=1)
print("DONE unique_orbit", unique_orbit, "realize_status", res2.status)
