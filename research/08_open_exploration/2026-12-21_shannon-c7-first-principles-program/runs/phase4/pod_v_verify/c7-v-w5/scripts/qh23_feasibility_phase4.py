#!/usr/bin/env python3
"""Phase-4 independent exact-alpha(Q_H^2) check.

Any independent 23-set in Q^2 has row counts m_x in {0,1} (verified: no
size-23 row-fibre solution with m_x>=2) and support S of size23 satisfying
sum_{x in C}m_x<=4 for all maximal cliques C of Q.  We:
  1. enumerate all 0/1 supports of size23 satisfying clique constraints,
     via the orbit of our Phase-3 optimal m and no-good cuts;
  2. if one orbit is everything, test existence of a lift f:S->Q with
     f(x')-f(x) notin S0 for all adjacent x,x' in Q[S] (homomorphism
     Q[S] -> complement(Q), distinct on edges).  Any 23-set is equivalent
     to one over a support in the orbit, by Aut(Q) acting simultaneously on
     both coordinates.
A feasible f yields an independent 23-set in Q^2; infeasible for one
representative (all supports one orbit) proves alpha(Q^2)<=22.
"""
from __future__ import annotations
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
HERE = os.path.dirname(os.path.abspath(__file__)); W5 = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from qh_phase3 import build
OUT = {}


def main():
    S, S0, V, A = build((1, 2, 3))
    n = 49
    # maximal cliques + m0 from phase3 output
    with open(os.path.join(HERE, '..', '..', '..', '..', 'phase3', 'pod_v_verify', 'c7-v-w5', 'outputs', 'qh_fibre_ilp.json')) as f:
        src = json.load(f)
    m0 = src['ilp_all_maximal']['m']
    S0supp = tuple(i for i, v in enumerate(m0) if v)
    print('m0 support size', len(S0supp), S0supp, flush=True)
    # build maximal cliques
    adj = [int(sum((1 << j) for j in range(n) if A[i, j])) for i in range(n)]
    maxc = []
    def bk(R, P, X):
        if P == 0 and X == 0:
            maxc.append(R); return
        u = (P | X).bit_length() - 1 if (P | X) else -1
        cand = P & ~adj[u] if u >= 0 else P
        while cand:
            vb = cand & -cand; v = vb.bit_length() - 1
            bk(R | vb, P & adj[v], X & adj[v]); P &= ~vb; X |= vb; cand &= ~vb
    bk(0, (1 << n) - 1, 0)
    cl = [[i for i in range(n) if (c >> i) & 1] for c in maxc]
    print('maximal cliques', len(cl), flush=True)
    rows = np.zeros((len(cl), n))
    for r, C in enumerate(cl):
        for x in C: rows[r, x] = 1.0
    ones = np.ones((1, n))
    baseA = np.vstack([rows, ones]); lb = np.concatenate([-np.inf * np.ones(len(cl)), [23.0]]); ub = np.concatenate([4 * np.ones(len(cl)), [23.0]])
    # Aut(Q) stabilizer matrices
    def gl(M, x):
        a, b, c, d = M
        return ((a * x[0] + b * x[1]) % 7, (c * x[0] + d * x[1]) % 7)
    St = set(S)
    lin = [(a, b, c, d) for a, b, c, d in itertools.product(range(7), repeat=4)
           if (a * d - b * c) % 7 != 0 and {gl((a, b, c, d), s) for s in St} == St]
    print('linear stabilizer', len(lin), flush=True)
    Vlist = list(V); ix = {v: i for i, v in enumerate(Vlist)}
    perms = []
    for M in lin:
        for t in itertools.product(range(7), repeat=2):
            perm = []
            for v in Vlist:
                w = gl(M, v); nw = ((w[0] + t[0]) % 7, (w[1] + t[1]) % 7)
                perm.append(ix[nw])
            perms.append(perm)
    assert len(set(tuple(p) for p in perms)) == 294
    base_mask = sum(1 << i for i in S0supp)
    orbit = set()
    for p in perms:
        img = 0
        for i in S0supp:
            img |= 1 << p[i]
        orbit.add(img)
    print('support orbit size', len(orbit), flush=True)
    # ILP with all orbit no-good cuts: any other support?
    cut_rows = []
    for om in sorted(orbit):
        cut_rows.append([1.0 if (om >> i) & 1 else 0.0 for i in range(n)])
    Aall = np.vstack([baseA, np.array(cut_rows)])
    lb2 = np.concatenate([lb, -np.inf * np.ones(len(cut_rows))]); ub2 = np.concatenate([ub, 22.0 * np.ones(len(cut_rows))])
    t0 = time.time()
    res = milp(c=np.zeros(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(csr_matrix(Aall), lb2, ub2), options={'time_limit': 120.0})
    print(f'exclude orbit ILP: status={res.status} message={res.message} time={time.time()-t0:.2f}', flush=True)
    covered = res.status == 2
    OUT['supports'] = {'m0_size': len(S0supp), 'orbit_size': len(orbit), 'exclusion_status': int(res.status),
                       'exclusion_message': str(res.message), 'all_supports_in_orbit': bool(covered), 'seconds': time.time() - t0}
    if not covered:
        print('orbit does not exhaust supports; result 1 status not infeasible; cannot conclude', flush=True)
    # test lift feasibility for representative support S0supp
    xs = list(S0supp)
    # edges inside Q[S]
    edges = [(a, b) for ai, a in enumerate(xs) for b in xs[ai + 1:] if A[a, b]]
    print(f'Q[S] induced: |S|={len(xs)} edges={len(edges)}', flush=True)
    # variables z_{x,y}: index = xpos*49 + yidx
    nv = len(xs) * 49
    ri = []; ci = []; va = []; lo = []; hi = []
    r = 0
    def addrow(entries, l, h):
        nonlocal r
        for col, val in entries:
            ri.append(r); ci.append(col); va.append(val)
        lo.append(l); hi.append(h); r += 1
    # one y per x
    for xp in range(len(xs)):
        addrow([(xp * 49 + y, 1.0) for y in range(49)], 1.0, 1.0)
    # for each edge xx' and each y,y' with y'-y in S0: z_xy+z_x'y'<=1
    for (a, b) in edges:
        pa = xs.index(a); pb = xs.index(b)
        for ya in range(49):
            vv = Vlist[ya]
            for s in S0:
                yb = ix[((vv[0] + s[0]) % 7, (vv[1] + s[1]) % 7)]
                addrow([(pa * 49 + ya, 1.0), (pb * 49 + yb, 1.0)], -np.inf, 1.0)
    print(f'lift MILP: vars={nv} rows={r} nonzeros={len(va)}', flush=True)
    t0 = time.time()
    rr = milp(c=np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(0, 1),
              constraints=LinearConstraint(csr_matrix((va, (ri, ci)), shape=(r, nv)), np.array(lo), np.array(hi)),
              options={'time_limit': 180.0})
    print(f'lift MILP: status={rr.status} message={rr.message} time={time.time()-t0:.2f}', flush=True)
    lift = {'status': int(rr.status), 'message': str(rr.message), 'seconds': time.time() - t0, 'rows': r, 'vars': nv}
    if rr.status == 0 and rr.x is not None:
        assign = {}
        for xp, x in enumerate(xs):
            ys = [y for y in range(49) if rr.x[xp * 49 + y] > 0.5]
            assign[x] = Vlist[ys[0]]
        pts = [((0, 0), (0, 0))] + [(V[x], assign[x]) for x in xs]
        bad = 0
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                dx = ((pts[i][0][0] - pts[j][0][0]) % 7, (pts[i][0][1] - pts[j][0][1]) % 7)
                dy = ((pts[i][1][0] - pts[j][1][0]) % 7, (pts[i][1][1] - pts[j][1][1]) % 7)
                if dx in S0 and dy in S0:
                    bad += 1
        print(f'FEASIBLE lift: total points={len(pts)} bad_pairs={bad}', flush=True)
        lift.update({'feasible': True, 'witness_Q2_points': [[list(a), list(b)] for a, b in pts], 'bad_pairs': bad})
    else:
        lift['feasible'] = False if rr.status == 2 else None
        print('NO lift for representative (status2 means infeasible -> alpha(Q^2)<=22 if orbit covers all supports)', flush=True)
    OUT['lift'] = lift
    with open(os.path.join(W5, 'outputs', 'qh23_feasibility_phase4.json'), 'w') as f:
        json.dump(OUT, f, indent=1)


if __name__ == '__main__':
    main()
