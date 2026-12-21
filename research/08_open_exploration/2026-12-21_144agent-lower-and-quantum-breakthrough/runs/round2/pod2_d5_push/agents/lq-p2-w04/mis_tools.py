#!/usr/bin/env python3
"""Bitset maximum-independent-set tools for the k=1 coset-quotient graphs.

Vertices: G = (Z_7)^4, index(x) = x0 + 7 x1 + 49 x2 + 343 x3, N = 2401.
Connection set F (symmetric, 0 not in F); closed[v] = bitmask of {v} union
{v+f : f in F}; a set S is independent iff for all v in S: closed[v] & S == v-bit.
"""
from __future__ import annotations

import itertools
import random

import numpy as np

N = 2401
W = np.array([1, 7, 49, 343], dtype=np.int64)


def coords_of(N=N):
    idx = np.arange(N, dtype=np.int64)
    return np.stack([(idx // w) % 7 for w in (1, 7, 49, 343)], axis=1)


COORDS = coords_of()


def build_closed(F):
    """F: list of 4-tuples (nonzero, symmetric). Return list of N Python-int masks."""
    closed = [0] * N
    for f in F:
        g = np.array(f, dtype=np.int64)
        nb = (COORDS + g[None, :]) % 7
        nidx = (nb @ W).tolist()
        bits = [1 << int(x) for x in nidx]
        for v in range(N):
            closed[v] |= bits[v]
    for v in range(N):
        closed[v] |= (1 << v)
    return closed


def greedy_order(closed, order):
    sel = 0
    cnt = 0
    for v in order:
        b = 1 << v
        if not (sel & closed[v]):
            sel |= b
            cnt += 1
    return sel, cnt


def greedy_random(closed, rng, order=None):
    if order is None:
        order = list(range(N))
        rng.shuffle(order)
    return greedy_order(closed, order)


def greedy_min_degree_removal(closed, rng=None):
    """Pick random vertex among remaining, or min-degree greedy via masks."""
    # simple: random order among vertices sorted by degeneracy-style dynamic degree
    cand = (1 << N) - 1
    sel = 0
    cnt = 0
    while cand:
        # choose random candidate vertex
        k = rng.randrange(cand.bit_count())
        # find k-th set bit
        x = cand
        for _ in range(k):
            x &= x - 1
        v = (x & -x).bit_length() - 1
        sel |= 1 << v
        cnt += 1
        cand &= ~closed[v]
    return sel, cnt


def bits_list(mask):
    out = []
    while mask:
        lsb = mask & -mask
        out.append(lsb.bit_length() - 1)
        mask ^= lsb
    return out


def local_improve(closed, sel, rng, max_rounds=100):
    """(1,2)-swap and plateau local search for a maximal independent set."""
    mask_all = (1 << N) - 1
    members = bits_list(sel)
    # compute blocked mask = union of closed[v] for v in sel (includes sel)
    blocked = 0
    for v in members:
        blocked |= closed[v]
    improved = True
    rounds = 0
    while improved and rounds < max_rounds:
        improved = False
        rounds += 1
        members = bits_list(sel)
        order = members[:]
        rng.shuffle(order)
        for u in order:
            # remove u, recompute blocked without u
            if not (sel >> u) & 1:
                continue
            sel2 = sel ^ (1 << u)
            # recompute blocked (cheap enough: |sel| ~ 50-80, each OR of 2401-bit ints)
            blocked2 = 0
            for w in bits_list(sel2):
                blocked2 |= closed[w]
            free = mask_all & ~blocked2 & ~sel2
            if free == 0:
                continue
            # try add 2 non-adjacent free vertices; else 1
            fl = bits_list(free)
            rng.shuffle(fl)
            added = 0
            # choose first free vertex, see if another free non-neighbor exists
            v0 = fl[0]
            # compatible = free & ~closed[v0]
            comp = free & ~closed[v0] & ~(1 << v0)
            if comp:
                # take a random compatible
                cl = bits_list(comp)
                v1 = cl[rng.randrange(len(cl))]
                sel2 |= (1 << v0) | (1 << v1)
                added = 2
            else:
                sel2 |= (1 << v0)
                added = 1
            if added >= 1:
                sel = sel2
                improved = True
                break
    return sel, sel.bit_count()


def mis_size(members):
    return len(members)
