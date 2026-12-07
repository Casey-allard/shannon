#!/usr/bin/env python3
"""EXACT minimum support of a translation-invariant strict colouring of H_d via implicit hitting sets.
Fact (Ville/Gordan): support S is feasible <=> no y>=0 (y!=0) on E with yhat(s)=sum_z y_z cos(2pi s.z/7) >= 0 for all s in S.
So every certificate y gives a set B_y={s: yhat(s)<0} that EVERY feasible S must hit; min hitting set of any
collected family (closed under the signed-permutation group) is a valid LOWER bound on m=k/2.
Loop: ILP hitting set H -> if LP-feasible, optimum found; else certificate y (sparse negativity) -> add orbit of B_y.
usage: ihs.py d timelimit"""
import sys, time, itertools
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
sys.path.insert(0, '.')
from ls_support import setup

d, tl = int(sys.argv[1]), float(sys.argv[2])
DELTA = 1e-6   # certificate must have yhat >= DELTA on H (sum y = 1); if none exists H is (numerically) feasible
R, Z, C = setup(d); e, N = C.shape
idx = {}
for i, r in enumerate(R):
    t = tuple(int(a) for a in r); idx[t] = i; idx[tuple((-a) % 7 for a in t)] = i
perms = []
for p in itertools.permutations(range(d)):
    for sg in itertools.product((1, -1), repeat=d):
        perms.append(np.array([idx[tuple((sg[k]*int(R[i][p[k]])) % 7 for k in range(d))] for i in range(N)]))
print(f"d={d} N={N} |E|={e} |G|={len(perms)}"); sys.stdout.flush()

def certificate(H):
    # vars y(e), n(N): min sum n ; sum y = 1 ; -C_H^T y <= 0 ; -C^T y - n <= 0
    A1 = np.hstack([-C[:, H].T, np.zeros((len(H), N))])
    A2 = np.hstack([-C.T, -np.eye(N)])
    r = linprog(np.r_[np.zeros(e), np.ones(N)], A_ub=np.vstack([A1, A2]), b_ub=np.r_[-DELTA*np.ones(len(H)), np.zeros(N)],
                A_eq=np.r_[np.ones(e), np.zeros(N)][None, :], b_eq=[1.0], bounds=[(0, None)]*(e+N), method="highs")
    if r.status != 0: return None
    return r.x[:e]

sets = set()
def add_orbit(B):
    new = 0
    for P in perms:
        fs = frozenset(int(P[b]) for b in B)
        if fs not in sets: sets.add(fs); new += 1
    return new

t0 = time.time(); H = []; lb = 0; it = 0
while time.time() - t0 < tl:
    it += 1
    y = certificate(H) if H else np.ones(e)/e
    if y is None:
        print(f"FEASIBLE support of size {len(H)} = ILP lower bound {lb}: k_{d} = {2*len(H)} EXACT"); print([tuple(int(a) for a in R[i]) for i in H]); break
    yh = C.T @ y
    B = [s for s in range(N) if yh[s] < DELTA/2]   # superset of {yhat<0}: valid; disjoint from H
    nn = add_orbit(B)
    # ILP
    rows, cols = [], []
    for j, fs in enumerate(sets):
        for s in fs: rows.append(j); cols.append(s)
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(sets), N))
    rem = max(1.0, tl - (time.time()-t0))
    r = milp(np.ones(N), constraints=[LinearConstraint(A, 1, np.inf)], integrality=np.ones(N),
             bounds=Bounds(0, 1), options={"time_limit": rem})
    if r.x is None: print("ILP failed", r.message); break
    H = [i for i in range(N) if r.x[i] > 0.5]
    gap = getattr(r, 'mip_gap', 0) or 0
    lb = max(lb, int(np.ceil(r.fun*(1-gap) - 1e-6))) if r.status == 0 else lb
    print(f"it={it} |B|={len(B)} +{nn} sets={len(sets)} ILP |H|={len(H)} status={r.status} LB m>={lb} (k>={2*lb}) t={time.time()-t0:.1f}s"); sys.stdout.flush()
