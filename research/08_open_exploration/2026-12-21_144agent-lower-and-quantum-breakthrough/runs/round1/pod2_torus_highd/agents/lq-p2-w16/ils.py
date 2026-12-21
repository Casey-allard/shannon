#!/usr/bin/env python3
"""ARW-style iterated local search for maximum independent set on Cayley graphs.

Uses explicit adjacency lists (fine for block graphs N<=~20000, degree<=~1000).
"""
from __future__ import annotations
import numpy as np
from lib import decode, encode, POW7


class Graph:
    def __init__(self, N, adj):
        # adj: list of np.int32 arrays
        self.N = int(N)
        self.adj = adj
        self.deg = np.array([len(a) for a in adj], dtype=np.int64)

    @staticmethod
    def from_cayley(m, F_ids):
        F = np.asarray(F_ids, dtype=np.int64)
        F = F[F != 0]
        Fdig = decode(F, m).astype(np.int32)
        N = 7 ** m
        pows = np.array(POW7[:m], dtype=np.int64)
        dig = decode(np.arange(N, dtype=np.int64), m).astype(np.int32)
        adj = []
        for u in range(N):
            v = ((Fdig + dig[u]) % 7) @ pows
            adj.append(v.astype(np.int32))
        return Graph(N, adj)

    def verify(self, S):
        from lib import encode
        Sset = set(int(x) for x in S)
        if len(Sset) != len(S):
            return False
        for u in S:
            for v in self.adj[int(u)]:
                if int(v) in Sset:
                    return False
        return True


class ARW:
    def __init__(self, G, seed=1):
        self.G = G
        self.rng = np.random.default_rng(seed)

    def greedy(self, order=None, S0=()):
        G = self.G
        N = G.N
        inS = np.zeros(N, dtype=bool)
        tight = np.zeros(N, dtype=np.int32)
        S = []
        for u in S0:
            u = int(u)
            if inS[u] or tight[u] > 0:
                continue
            inS[u] = True; S.append(u)
            for v in G.adj[u]:
                tight[int(v)] += 1
        if order is None:
            order = self.rng.permutation(N)
        for u in order:
            u = int(u)
            if not inS[u] and tight[u] == 0:
                inS[u] = True; S.append(u)
                for v in G.adj[u]:
                    tight[int(v)] += 1
        return S, inS, tight

    def local_search(self, S, inS, tight, max_steps=200000, max_seconds=None, plateau=True):
        """1-2 swap plateau search with free insertions."""
        import time
        G = self.G; N = G.N; adj = G.adj
        rng = self.rng
        best = list(S); best_len = len(S)
        t0 = time.time()
        steps = 0
        while steps < max_steps:
            if max_seconds is not None and time.time() - t0 > max_seconds:
                break
            steps += 1
            # free insertions
            free = np.nonzero((tight == 0) & (~inS))[0]
            if len(free):
                # add all free vertices one by one (recompute)
                for u in free:
                    u = int(u)
                    if tight[u] != 0 or inS[u]:
                        continue
                    inS[u] = True; S.append(u)
                    for v in adj[u]:
                        tight[int(v)] += 1
                if len(S) > best_len:
                    best = list(S); best_len = len(S)
                continue
            # find swap candidates: u outside with tight[u]==1
            cand = np.nonzero((tight == 1) & (~inS))[0]
            if len(cand) == 0:
                if not plateau:
                    break
                # random perturbation: remove p vertices
                p = max(2, min(len(S), int(rng.integers(2, 6))))
                rem = rng.choice(len(S), size=p, replace=False)
                remset = set(int(S[i]) for i in rem)
                S = [u for u in S if u not in remset]
                for v in remset:
                    inS[v] = False
                    for w in adj[v]:
                        tight[int(w)] -= 1
                continue
            # choose random candidate u
            pick = cand[rng.integers(len(cand))]
            u = int(pick)
            # find unique neighbor in S
            v = -1
            for w in adj[u]:
                if inS[int(w)]:
                    v = int(w); break
            if v < 0:
                continue
            # swap: remove v, add u
            inS[v] = False
            S.remove(v)
            for w in adj[v]:
                tight[int(w)] -= 1
            inS[u] = True; S.append(u)
            for w in adj[u]:
                tight[int(w)] += 1
            # free insertions get done at top of loop
        return S, inS, tight, best, best_len, steps

    def run(self, iters=50, ls_steps=50000, ls_seconds=2.0):
        G = self.G
        S, inS, tight = self.greedy()
        best = list(S)
        for it in range(iters):
            S, inS, tight, b, bl, steps = self.local_search(S, inS, tight,
                                                              max_steps=ls_steps, max_seconds=ls_seconds)
            if len(b) > len(best):
                best = list(b)
            # perturb from best
            S = list(best); inS = np.zeros(G.N, dtype=bool); tight = np.zeros(G.N, dtype=np.int32)
            for u in S:
                inS[u] = True
                for w in G.adj[u]:
                    tight[int(w)] += 1
            p = max(2, len(S) // 10)
            rem = self.rng.choice(len(S), size=min(p, len(S)), replace=False)
            remset = set(int(S[i]) for i in rem)
            S = [u for u in S if u not in remset]
            for v in remset:
                inS[v] = False
                for w in G.adj[v]:
                    tight[int(w)] -= 1
            # refill greedily
            order = self.rng.permutation(G.N)
            for u in order:
                u = int(u)
                if not inS[u] and tight[u] == 0:
                    inS[u] = True; S.append(u)
                    for w in G.adj[u]:
                        tight[int(w)] += 1
        return best
