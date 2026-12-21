"""Bitset local search (add / 1-1 swap / occasional 2-1 kick) for max
independent set in a Cayley graph given bitset adjacency lists."""
from __future__ import annotations

import numpy as np


def greedy_mask(adj, rng, order=None):
    n = len(adj)
    if order is None:
        order = rng.permutation(n)
    sel = 0
    cnt = 0
    for v in order:
        v = int(v)
        if adj[v] & sel == 0:
            sel |= 1 << v
            cnt += 1
    return cnt, sel


def ils(adj, rng, iters=100000, restarts=8, kick_prob=0.02, verbose=False):
    n = len(adj)
    best_cnt = 0
    best_mask = 0
    for rr in range(restarts):
        cnt, sel = greedy_mask(adj, rng)
        if cnt > best_cnt:
            best_cnt, best_mask = cnt, sel
        for it in range(iters // restarts):
            v = int(rng.integers(0, n))
            if (sel >> v) & 1:
                continue
            conf = adj[v] & sel
            c = conf.bit_count()
            if c == 0:
                sel |= 1 << v
                cnt += 1
                if cnt > best_cnt:
                    best_cnt, best_mask = cnt, sel
                    if verbose:
                        print("  new best", best_cnt, flush=True)
            elif c == 1:
                sel ^= conf
                sel |= 1 << v
                # count unchanged
            elif c == 2 and rng.random() < kick_prob:
                sel &= ~conf
                sel |= 1 << v
                cnt -= 1
            # drift control: return to best
            if (it & 8191) == 8191 and cnt < best_cnt - 3:
                sel = best_mask
                cnt = best_cnt
    return best_cnt, best_mask


def mask_to_list(mask):
    out = []
    while mask:
        lsb = mask & -mask
        out.append(lsb.bit_length() - 1)
        mask ^= lsb
    return out
