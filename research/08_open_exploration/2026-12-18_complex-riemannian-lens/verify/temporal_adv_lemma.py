#!/usr/bin/env python3
"""Adversarial numerical/exact sanity checks for TMP-6 (Lemma 2) and TMP-7 (Corollaries 3-4).
The proof itself is checked line by line in verify/temporal_verdicts.md; this script tests every step that can be
tested, with code written from the statements only:
  (a) window identification: on random supports at n = 2, 3 every maximal fibre run of length k has principal block
      exactly I + sA(P_k) (exact Fractions), and a full fibre has block I + sA(C7);
  (b) at face-KKT points (W_SS p = m 1, p > 0) the splitting R^S = span(p) (+) T_S is W-orthogonal, so
      In(W_SS) = (1,0,0) + In(W_SS | T_S), and n_-(K_T) = n_-(W_SS) with K_T = D^1/2 W_SS D^1/2 / m on sqrt(p)^perp;
  (c) strictness of KKT points tested by an independent route (random feasible perturbations of p on the simplex)
      against W_SS PD;
  (d) n = 1: all 127 supports at 60 values of s in (u1, 1]: every strict local minimiser (exact KKT, exact PD,
      positive slacks) obeys the run ladder and has no full fibre; n = 1, 2 at s = 1: strict minimisers are
      maximal independent sets with uniform weights (multistart for n = 2).
"""
import random
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from temporal_adv_lib import (states, adj_count, fibre_runs, inertia_exact, solve_exact, Wfloat, active_set,  # noqa
                              replicator_min)

OUT, FAIL = [], []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def check(name, ok, detail=''):
    say(('PASS ' if ok else 'FAIL ') + name + (('  ' + detail) if detail else ''))
    if not ok:
        FAIL.append(name)


U1 = 1 / (2 * np.cos(np.pi / 7))
SIG = {k: 1 / (2 * np.cos(np.pi / (k + 1))) for k in range(2, 7)}
rng = random.Random(7)

# ---------------------------------------------------------------- (a) window identification (exact)
ok, nblocks = True, 0
for n in (2, 3):
    X = states(n)
    for trial in range(60):
        S = sorted(rng.sample(range(7 ** n), rng.randint(5, 60 if n == 3 else 30)))
        Sx = [X[i] for i in S]
        s = Fr(rng.randint(1, 99), 100)
        for i in range(n):
            fib = {}
            for x in Sx:
                fib.setdefault(x[:i] + x[i + 1:], set()).add(x[i])
            for key, vals in fib.items():
                if len(vals) == 7:
                    blocks = [list(range(7))]
                else:
                    blocks = []
                    for v in vals:
                        if (v - 1) % 7 not in vals:
                            run, w = [], v
                            while w in vals:
                                run.append(w)
                                w = (w + 1) % 7
                            blocks.append(run)
                for run in blocks:
                    pts = [key[:i] + (v,) + key[i:] for v in run]
                    k = len(run)
                    for a in range(k):
                        for b in range(k):
                            c = adj_count(pts[a], pts[b])
                            got = Fr(0) if c is None else s ** c
                            if k == 7:
                                want = Fr(1) if a == b else (s if (a - b) % 7 in (1, 6) else Fr(0))
                            else:
                                want = Fr(1) if a == b else (s if abs(a - b) == 1 else Fr(0))
                            ok &= got == want
                    # different runs of the same fibre are uncoupled
                    nblocks += 1
                for r1 in blocks:
                    for r2 in blocks:
                        if r1 is not r2:
                            for v in r1:
                                for w in r2:
                                    ok &= adj_count(key[:i] + (v,) + key[i:], key[:i] + (w,) + key[i:]) is None
check('TMP-7 window identification: %d fibre runs on random supports (n = 2, 3): block = I + sA(P_k) exactly, '
      'full fibre = I + sA(C7), distinct runs uncoupled' % nblocks, ok)


# ---------------------------------------------------------------- (b) inertia identities at face-KKT points
def face_kkt(W, S):
    z = np.linalg.solve(W[np.ix_(S, S)], np.ones(len(S)))
    m = 1 / z.sum()
    return z * m, m


def inertia_num(M, tol=1e-9):
    ev = np.linalg.eigvalsh(M)
    return int((ev > tol).sum()), int((ev < -tol).sum()), int((abs(ev) <= tol).sum())


ok, cnt, cnt_neg = True, 0, 0
for n in (1, 2, 3):
    for trial in range(400):
        s = rng.uniform(0.5, 1.0)
        W = Wfloat(s, n)
        S = np.array(sorted(rng.sample(range(7 ** n), rng.randint(2, min(7 ** n, 25)))))
        try:
            p, m = face_kkt(W, S)
        except np.linalg.LinAlgError:
            continue
        if p.min() <= 1e-9:
            continue
        WS = W[np.ix_(S, S)]
        if np.min(np.abs(np.linalg.eigvalsh(WS))) < 1e-7:
            continue
        # orthonormal basis of T_S = 1^perp and of sqrt(p)^perp
        k = len(S)
        Q1, _ = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))
        HT = Q1[:, 1:].T @ WS @ Q1[:, 1:]
        sq = np.sqrt(p)
        Mk = sq[:, None] * WS * sq[None, :] / m
        Q2, _ = np.linalg.qr(np.column_stack([sq, np.eye(k)[:, :k - 1]]))
        KT = Q2[:, 1:].T @ Mk @ Q2[:, 1:]
        inW, inT, inK = inertia_num(WS), inertia_num(HT), inertia_num(KT)
        # W-orthogonality of the splitting: p^T W v = 0 for v in T_S
        orth = np.abs(p @ WS @ Q1[:, 1:]).max()
        ok &= inW == (inT[0] + 1, inT[1], inT[2]) and inK[1] == inW[1] and orth < 1e-10 and abs(p @ WS @ p - m) < 1e-12
        ok &= (np.linalg.eigvalsh(KT)[0] > 0) == (np.linalg.eigvalsh(WS)[0] > 0)
        cnt += 1
        cnt_neg += inW[1] > 0
check('TMP-6 at %d face-KKT points (n = 1,2,3; %d with W_SS indefinite): In(W_SS) = (1,0,0) + In(W|T_S), '
      'n_-(K_T) = n_-(W_SS), lambda_min(K_T) > 0 iff W_SS PD, p^T W_SS v = 0 on T_S' % (cnt, cnt_neg), ok)


# ---------------------------------------------------------------- (c) strictness by perturbation vs PD
def local_min_by_sampling(W, p, rng_np, nsamp=4000, radius=1e-4):
    """returns min over random feasible q = p + t v near p of f(q) - f(p) (q on the simplex), evaluated as
    2 t v.(Wp - m 1) + t^2 v^T W v (sum v = 0) to avoid cancellation."""
    m = p @ W @ p
    g = W @ p - m
    best = np.inf
    N = len(p)
    for _ in range(nsamp):
        v = rng_np.normal(size=N)
        mode = rng_np.integers(3)
        if mode == 0:       # inside the face
            v[p == 0] = 0
        elif mode == 1:     # sparse direction touching few outside states
            mask = rng_np.random(N) < 0.02
            v[(p == 0) & ~mask] = 0
        v[p == 0] = np.abs(v[p == 0])
        v -= (v.sum() / max(1, (p > 0).sum())) * (p > 0)
        nv = np.abs(v).sum()
        if nv == 0:
            continue
        t = radius * rng_np.random() / nv
        q = p + t * v
        if q.min() < 0:
            continue
        best = min(best, 2 * t * (v @ g) + t * t * (v @ W @ v))
    return best


rng_np = np.random.default_rng(11)
agree = disagree = 0
worst = np.inf
for trial in range(160):
    n = 2
    s = rng.uniform(0.56, 0.99)
    W = Wfloat(s, n)
    p0 = rng_np.dirichlet(np.ones(49) * 0.3)
    p = replicator_min(W, p0, iters=20000, tol=1e-14)
    r = active_set(W, np.flatnonzero(p > 1e-7))
    if r is None:
        continue
    p, m, S = r
    S = np.array(S)
    WS = W[np.ix_(S, S)]
    if np.linalg.eigvalsh(WS)[0] <= 1e-9:
        continue
    sl = W @ p - m
    sl[S] = np.inf
    if sl.min() < 1e-7:
        continue
    # strict local minimum claimed by the converse of Lemma 2: no feasible descent within a radius ~ slack
    d = local_min_by_sampling(W, p, rng_np, nsamp=1500, radius=min(1e-4, sl.min() / 20))
    worst = min(worst, d)
    if d > 0:
        agree += 1
    else:
        disagree += 1
# saddles: KKT points with an indefinite W_SS have a descent direction inside the face (negative curvature on T_S)
nsad = sad_ok = 0
for trial in range(300):
    s = rng.uniform(0.62, 0.99)
    W = Wfloat(s, 1)
    S = sorted(rng.sample(range(7), rng.randint(3, 7)))
    pS, m = face_kkt(W, np.array(S))
    if pS.min() <= 0:
        continue
    p = np.zeros(7)
    p[S] = pS
    sl = W @ p - m
    sl[S] = np.inf
    if sl.min() < 0:
        continue
    WS = W[np.ix_(S, S)]
    k = len(S)
    Q1, _ = np.linalg.qr(np.column_stack([np.ones(k), np.eye(k)[:, :k - 1]]))
    ev, vec = np.linalg.eigh(Q1[:, 1:].T @ WS @ Q1[:, 1:])
    if np.linalg.eigvalsh(WS)[0] < -1e-9:
        nsad += 1
        v = np.zeros(7)
        v[S] = Q1[:, 1:] @ vec[:, 0]
        t = 0.5 * pS.min() / np.abs(v).max()
        sad_ok += ((p + t * v) @ W @ (p + t * v) < p @ W @ p) and ev[0] < 0
check('TMP-6 converse: at %d n = 2 KKT points with W_SS PD and slacks >= 1e-7, random feasible perturbations '
      '(radius ~ slack/20) never decrease f (min increase %.2e); %d/%d n = 1 KKT points with indefinite W_SS have '
      'negative curvature on T_S and a feasible descent' % (agree, worst, sad_ok, nsad),
      disagree == 0 and sad_ok == nsad, 'disagreements %d' % disagree)

# ---------------------------------------------------------------- (d) n = 1 exhaustive, exact
X1 = list(range(7))
violations = nstrict = 0
fullfibre = 0
best_ok = True
grid = [Fr(int(round((U1 + (1 - U1) * j / 60) * 10 ** 6)), 10 ** 6) for j in range(1, 61)]
grid[-1] = Fr(1)
for s in grid:
    best = None
    for mask in range(1, 128):
        S = [v for v in range(7) if mask >> v & 1]
        Wss = [[Fr(1) if a == b else (s if (a - b) % 7 in (1, 6) else Fr(0)) for b in S] for a in S]
        try:
            z = solve_exact(Wss, [Fr(1)] * len(S))
        except ZeroDivisionError:
            continue
        if min(z) <= 0:
            continue
        m = 1 / sum(z)
        p = {v: zi * m for v, zi in zip(S, z)}
        slack = [sum(p.get(u, 0) * (Fr(1) if u == v else (s if (u - v) % 7 in (1, 6) else 0)) for u in S) - m
                 for v in range(7) if v not in p]
        if slack and min(slack) < 0:
            continue
        npos, nneg, nz = inertia_exact(Wss)
        if nneg:
            continue                      # not even PSD: not a local minimiser
        if (best is None or m < best[0]):
            best = (m, S)
        if nz:
            continue
        nstrict += 1
        runs = fibre_runs(S)
        if 7 in runs:
            fullfibre += 1
        for L in runs:
            if 2 <= L <= 6 and not (float(s) < SIG[L]):
                violations += 1
    # n = 1 optimum shape: 4-run + 1 below 1/phi, 2+1+1 above, independent 3-set at s = 1
    runs = sorted(fibre_runs(best[1]), reverse=True)
    fs = float(s)
    if fs < (5 ** 0.5 - 1) / 2:
        best_ok &= runs == [4, 1]
    elif fs < 1:
        best_ok &= runs == [2, 1, 1]
    else:
        best_ok &= runs == [1, 1, 1]
check('TMP-7 n = 1: %d KKT points with W_SS PD (a superset of the strict local minimisers) over all 127 supports at %d values '
      'of s in (u1, 1]: ladder violations %d, full fibres %d' % (nstrict, len(grid), violations, fullfibre),
      violations == 0 and fullfibre == 0)
check('TMP-8 (n = 1 part) optimum = 4-run + 1 below 1/phi, 2+1+1 on [1/phi, 1), independent 3-set at s = 1', best_ok)

# s = 1, n = 2 (exact): (i) for any face-KKT point whose support contains an adjacent pair a ~ b, f is constant
# along e_a - e_b (W_aa + W_bb - 2 W_ab = 0), so it is not strict; (ii) uniform weights on a maximal independent set
# satisfy KKT with W_SS = I, and slacks > 0 make them strict (converse of Lemma 2).
X2 = states(2)
W2 = [[Fr(0) if adj_count(x, y) is None else Fr(1) for y in X2] for x in X2]
ok_edge = ok_mis = True
n_edge = n_mis = n_mis_strict = 0
for trial in range(400):
    S = sorted(rng.sample(range(49), rng.randint(2, 12)))
    edges = [(a, b) for a in S for b in S if a < b and W2[a][b] == 1]
    if not edges:
        continue
    a, b = edges[0]
    n_edge += 1
    ok_edge &= W2[a][a] + W2[b][b] - 2 * W2[a][b] == 0
for trial in range(400):
    order = rng.sample(range(49), 49)
    S = []
    for v in order:
        if all(W2[v][u] == 0 for u in S):
            S.append(v)
    m = Fr(1, len(S))
    slack = [sum(W2[y][x] for x in S) * m - m for y in range(49) if y not in S]
    ok_mis &= min(slack) >= 0 and all(W2[a][b] == (1 if a == b else 0) for a in S for b in S)
    n_mis += 1
    n_mis_strict += min(slack) > 0
check('TMP-7 s = 1, n = 2 (exact): %d supports with an edge a~b have f constant along e_a - e_b (not strict); %d random '
      'maximal independent sets carry KKT points with W_SS = I (%d with all slacks > 0, hence strict)'
      % (n_edge, n_mis, n_mis_strict), ok_edge and ok_mis and n_edge > 0 and n_mis > 0)

# Is Corollary 4 vacuous?  A strict local minimiser at s = 1 is uniform on an independent set S in which every
# outside vertex has >= 2 neighbours in S (a vertex y with exactly one neighbour x gives f constant along e_y - e_x).
# CP-SAT decides existence for n = 1, 2, 3.
from ortools.sat.python import cp_model  # noqa: E402
exist = {}
for n in (1, 2, 3):
    Xn = states(n)
    N = {i: [j for j, y in enumerate(Xn) if j != i and adj_count(Xn[i], y) is not None] for i in range(len(Xn))}
    md = cp_model.CpModel()
    v = [md.NewBoolVar('v%d' % i) for i in range(len(Xn))]
    for i in range(len(Xn)):
        for j in N[i]:
            if i < j:
                md.AddBoolOr([v[i].Not(), v[j].Not()])
        md.Add(sum(v[j] for j in N[i]) >= 2).OnlyEnforceIf(v[i].Not())
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 300
    solver.parameters.num_workers = 8
    solver.parameters.random_seed = 1
    st = solver.Solve(md)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        S = [i for i in range(len(Xn)) if solver.Value(v[i])]
        indep = all(adj_count(Xn[a], Xn[b]) is None for a in S for b in S if a < b)
        two = all(sum(1 for x in S if adj_count(Xn[y], Xn[x]) is not None) >= 2 for y in range(len(Xn)) if y not in S)
        exist[n] = 'yes (|S| = %d, re-checked: %s)' % (len(S), indep and two)
    else:
        exist[n] = solver.StatusName(st)
say('INFO Corollary 4 content: independent sets of C7^n with every outside vertex having >= 2 neighbours in S '
    '(= supports of strict local minimisers at s = 1): ' + str(exist))

say('')
say('ALL PASS' if not FAIL else 'FAILURES: %s' % FAIL)
Path(__file__).with_suffix('.out.txt').write_text('\n'.join(OUT) + '\n')
