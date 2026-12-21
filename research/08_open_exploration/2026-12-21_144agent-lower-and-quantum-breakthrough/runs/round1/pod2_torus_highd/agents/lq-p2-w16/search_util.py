#!/usr/bin/env python3
"""Independent-set heuristics on Cayley graphs Cay(Z_7^m, F\\{0})."""
from __future__ import annotations
import numpy as np
from lib import encode, decode, POW7


class Cayley:
    def __init__(self, m, F_ids):
        self.m = int(m)
        self.N = 7 ** self.m
        F = np.asarray(F_ids, dtype=np.int64)
        F = F[F != 0]
        self.F = np.unique(F)
        self.Fdig = decode(self.F, self.m).astype(np.int64)  # (K,m)
        self.K = len(self.F)
        self.pows = np.array(POW7[: self.m], dtype=np.int64)

    def nbrs(self, u):
        """neighbors of u (indices) = u+F (nonzero offsets)."""
        du = decode(np.int64(u), self.m).astype(np.int64)
        v = (self.Fdig + du) % 7
        return v @ self.pows

    def nbrs_vec(self, U):
        """neighbors of indices in U -> flat array of length len(U)*K."""
        U = np.asarray(U, dtype=np.int64)
        du = decode(U, self.m).astype(np.int64)  # (n,m)
        out = np.empty((len(U), self.K), dtype=np.int64)
        for i in range(len(U)):
            out[i] = (((self.Fdig + du[i]) % 7) @ self.pows)
        return out

    def check_independent(self, S):
        S = np.asarray(S, dtype=np.int64)
        assert len(np.unique(S)) == len(S)
        dig = decode(S, self.m).astype(np.int64)
        Fset = set(int(f) for f in self.F)
        for i in range(len(S)):
            for j in range(i):
                d = (dig[i] - dig[j]) % 7
                idx = int(d @ self.pows)
                if idx in Fset:
                    return False, (int(S[i]), int(S[j]), idx)
        return True, None

    # ---- greedy ----
    def greedy(self, rng, order=None):
        blocked = np.zeros(self.N, dtype=bool)
        if order is None:
            order = rng.permutation(self.N)
        chosen = []
        for u in order:
            u = int(u)
            if blocked[u]:
                continue
            chosen.append(u)
            blocked[self.nbrs(u)] = True
            # ensure u itself blocked? 0 not in F, so block u manually
            blocked[u] = True
        return chosen

    def mask_from(self, S):
        """bool array blocked by S (neighbors and members)."""
        blocked = np.zeros(self.N, dtype=bool)
        if len(S):
            S = np.asarray(S, dtype=np.int64)
            dig = decode(S, self.m).astype(np.int64)
            for i in range(len(S)):
                blocked[(((self.Fdig + dig[i]) % 7) @ self.pows)] = True
                blocked[int(S[i])] = True
        return blocked

    def greedy_completion(self, S, rng, tries=1, blocked=None):
        """Greedily extend independent set S; returns maximally extended list."""
        if blocked is None:
            blocked = self.mask_from(S)
        chosen = list(S)
        for _ in range(tries):
            order = rng.permutation(self.N)
            b = blocked.copy()
            ch = list(chosen)
            for u in order:
                u = int(u)
                if b[u]:
                    continue
                ch.append(u)
                b[self.nbrs(u)] = True
                b[u] = True
            if len(ch) > len(chosen):
                chosen = ch
                blocked = b
            if len(chosen) == len(ch):
                break
        return chosen

    def local_improve(self, S, rng, rounds=50):
        """Simple remove-one/re-add greedy perturbations (ruin & recreate)."""
        best = list(S)
        blocked_best = self.mask_from(best)
        for r in range(rounds):
            r_remove = rng.integers(1, max(2, len(best) // 4 + 2))
            idx = rng.choice(len(best), size=min(int(r_remove), len(best)), replace=False)
            keep = [best[i] for i in range(len(best)) if i not in set(int(x) for x in idx)]
            blocked = self.mask_from(keep)
            # randomize order slightly: prioritize neighbors of removed vertices
            cand = self.greedy_completion(keep, rng, blocked=blocked)
            if len(cand) >= len(best):
                best = cand
        return best


def search_block(m, F_ids, restarts=200, seed=1, local_rounds=0):
    cg = Cayley(m, F_ids)
    rng = np.random.default_rng(seed)
    best = []
    for t in range(restarts):
        S = cg.greedy(rng)
        if len(S) > len(best):
            best = S
    if local_rounds:
        best = cg.local_improve(best, rng, rounds=local_rounds)
    ok, bad = cg.check_independent(best)
    assert ok, bad
    return cg, best
