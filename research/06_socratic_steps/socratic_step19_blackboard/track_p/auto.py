"""Finite-automaton (trellis) codes over the H_6 letter graph.

An automaton A = (K states, edge list (s, letter, t), start s0, accept set F).
Code_m(A) = label sequences of accepted paths of length m from s0.
Soundness: no two DISTINCT accepted paths of equal length whose label sequences are confusable
at every position (this also forces distinct paths to give distinct words).
Checked on the pair graph (s, t, diverged) by BFS.
Weight_m = e_s0^T M^m 1_F with M[s,t] = sum of w(letter) over edges s->t (exact big ints).
"""
import sys
from collections import deque
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import CONF, W


def sound(K, edges, s0, F):
    out = [[] for _ in range(K)]
    for e, (s, a, t) in enumerate(edges):
        out[s].append((e, a, t))
    Fs = set(F)
    S0 = [s0] if isinstance(s0, int) else list(s0)
    seen = set()
    for a in S0:
        for b in S0:
            st = (a, a, 0) if a == b else (min(a, b), max(a, b), 1)
            seen.add(st)
    dq = deque(seen)
    while dq:
        s, t, d = dq.popleft()
        if d == 1 and s in Fs and t in Fs:
            return False
        for e1, a, s2 in out[s]:
            for e2, b, t2 in out[t]:
                if not CONF[a][b]:
                    continue
                if d == 0 and e1 != e2:
                    nd = 1
                else:
                    nd = d
                if d == 0 and e1 == e2:
                    st = (s2, s2, 0)
                else:
                    st = (s2, t2, nd)
                    if nd == 1 and s2 > t2:
                        st = (t2, s2, 1)
                if st not in seen:
                    seen.add(st)
                    dq.append(st)
    return True


def matrix(K, edges, w=W):
    M = np.zeros((K, K))
    for s, a, t in edges:
        M[s, t] += w[a]
    return M


def perron(K, edges, w=W):
    M = matrix(K, edges, w)
    if not M.any():
        return 0.0
    return max(abs(np.linalg.eigvals(M)))


def weight_m(K, edges, s0, F, m, w=W):
    Mi = [[0] * K for _ in range(K)]
    for s, a, t in edges:
        Mi[s][t] += w[a]
    v = [0] * K
    for a in ([s0] if isinstance(s0, int) else s0):
        v[a] = 1
    for _ in range(m):
        nv = [0] * K
        for s in range(K):
            if v[s]:
                for t in range(K):
                    if Mi[s][t]:
                        nv[t] += v[s] * Mi[s][t]
        v = nv
    return sum(v[f] for f in F)


def words(K, edges, s0, F, m):
    out = [[] for _ in range(K)]
    for s, a, t in edges:
        out[s].append((a, t))
    res = []
    starts = [s0] if isinstance(s0, int) else s0
    def rec(s, pre):
        if len(pre) == m:
            if s in F:
                res.append(tuple(pre))
            return
        for a, t in out[s]:
            pre.append(a); rec(t, pre); pre.pop()
    for a in starts:
        rec(a, [])
    return res
