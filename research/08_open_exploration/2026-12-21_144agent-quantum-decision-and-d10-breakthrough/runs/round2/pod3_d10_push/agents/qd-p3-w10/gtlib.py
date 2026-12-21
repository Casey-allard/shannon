#!/usr/bin/env python3
"""Exact bitset toolkit for C7^boxtimes 10 packings decomposed into
Z7^5 x Z7^5 fibres.

All arithmetic is exact integer / Python int bitset; no floating point.

Conventions
-----------
A point of Z7^10 is written (x, y) with x, y in Z7^5.  Two points are
CONFUSABLE (adjacent in C7^boxtimes 10, including equality) iff every one
of the 10 cyclic coordinate differences lies in {-1, 0, 1} mod 7.

A set S is independent iff N[s] cap S = {s} for every s in S, where
N[s] = s + {-1,0,1}^10.  Writing S as a collection of y-fibres
fibres[x] = {y : (x,y) in S}, S is independent iff for every x:
  (i)  N5[y] cap fibres[x] = {y} for all y in fibres[x]  (self-fibre check)
  (ii) for every x' != x with x' in N5[x]: fibres[x'] is disjoint from
       N5[fibres[x]].
We encode subsets of Z7^5 as bitsets (Python ints, bit index = base-7
encoding of the 5-tuple).

The neighbourhood N5[q] = q + {-1,0,1}^5 is a product over the 5
coordinates, so OR-expansion over a neighbourhood is a separable
5-pass 1-D dilation (also exact).
"""
from itertools import product

P5 = 7 ** 5
POW7 = [1, 7, 49, 343, 2401]
FULL = (1 << P5) - 1
OFFS5 = list(product((-1, 0, 1), repeat=5))
OFFS5_PLUS = [o for o in OFFS5 if o != (0, 0, 0, 0, 0)]


def enc(t):
    return t[0] + 7 * t[1] + 49 * t[2] + 343 * t[3] + 2401 * t[4]


def dec(e):
    t = []
    for _ in range(5):
        t.append(e % 7)
        e //= 7
    return tuple(t)


def add5(a, b):
    return tuple((a[i] + b[i]) % 7 for i in range(5))


def sub5(a, b):
    return tuple((a[i] - b[i]) % 7 for i in range(5))


def conf5(a, b):
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(5))


def translate_index(e, shift_enc_terms):
    """Return enc(dec(e) + shift mod 7). shift_enc_terms = tuple of 5 ints."""
    return enc(tuple((dec(e)[i] + shift_enc_terms[i]) % 7 for i in range(5)))


def translate_bitset(bits, shift):
    """Translate a Z7^5 bitset by shift (5-tuple)."""
    out = 0
    b = bits
    while b:
        low = b & -b
        e = low.bit_length() - 1
        b ^= low
        y = dec(e)
        out |= 1 << enc(tuple((y[i] + shift[i]) % 7 for i in range(5)))
    return out


def build_nb():
    """NB[q] = bitset of N5[q] = q + {-1,0,1}^5, for all 7^5 q."""
    cur = [1 << q for q in range(P5)]
    for i in range(5):
        step = POW7[i]
        nxt = [0] * P5
        for q in range(P5):
            digit = (q // step) % 7
            qm = q - step if digit > 0 else q + 6 * step
            qp = q + step if digit < 6 else q - 6 * step
            nxt[q] = cur[q] | cur[qm] | cur[qp]
        cur = nxt
    return cur


def fibers_from_points(points):
    """dict x(tuple) -> set of y(tuple)."""
    fib = {}
    for p in points:
        x = tuple(p[:5])
        y = tuple(p[5:])
        fib.setdefault(x, set()).add(y)
    return fib


def fibers_from_dist(fib):
    """Convert dict x -> iterable of y into dict x -> set."""
    return {x: set(ys) for x, ys in fib.items()}


def bitset_of_set(ys):
    b = 0
    for y in ys:
        b |= 1 << enc(y)
    return b


def build_fiber_data(fib):
    """fib: dict x(tuple) -> set of y(tuple).
    Returns (fbits, Fbits): fbits[x] = bitset of fibre y's,
    Fbits[x] = bitset of N5[fibre] = OR_{y in fibre} NB[y]."""
    NB = build_nb()
    fbits = {}
    Fbits = {}
    for x, ys in fib.items():
        fb = 0
        F = 0
        for y in ys:
            fb |= 1 << enc(y)
            F |= NB[enc(y)]
        fbits[x] = fb
        Fbits[x] = F
    return fbits, Fbits, NB


def check_independent(fib, NB=None, Fbits=None, fbits=None, return_conflict=False):
    """Exact independence check of the set described by fibres fib.
    Returns (ok, list_of_conflict_examples)."""
    if NB is None:
        NB = build_nb()
    if fbits is None or Fbits is None:
        fbits, Fbits, NB = build_fiber_data(fib)
    conflicts = []
    # (i) self-fibre
    for x, ys in fib.items():
        n_in = (Fbits[x] & fbits[x]).bit_count()
        if n_in != len(ys):
            if return_conflict:
                conflicts.append(("self", x, n_in, len(ys)))
                if len(conflicts) >= 8:
                    return False, conflicts
            else:
                return False, [("self", x, n_in, len(ys))]
    # (ii) cross-fibre: enumerate x' in N5[x] via the 243 offsets
    for x in fib:
        for o in OFFS5_PLUS:
            xp = tuple((x[i] + o[i]) % 7 for i in range(5))
            if xp in fib:
                if Fbits[x] & fbits[xp]:
                    if return_conflict:
                        # recover one concrete pair
                        y_ex = None
                        y2_ex = None
                        b = fbits[x]
                        while b:
                            low = b & -b
                            y = dec(low.bit_length() - 1)
                            b ^= low
                            inter = NB[enc(y)] & fbits[xp]
                            if inter:
                                y_ex = y
                                y2_ex = dec((inter & -inter).bit_length() - 1)
                                break
                        conflicts.append(("cross", x, xp, y_ex, y2_ex))
                        if len(conflicts) >= 8:
                            return False, conflicts
                        break
                    else:
                        return False, [("cross", x, xp)]
    return (len(conflicts) == 0), conflicts


def forbidden_by_x(fib, NB=None, Fbits=None):
    """Return list `forb` of length P5 where forb[qx] (bitset over y) is
    OR over x in N5[qx] cap support of N5[fibre(x)].
    A point (qx, qy) is addable to S iff qy is NOT in forb[qx]."""
    if NB is None:
        NB = build_nb()
    if Fbits is None:
        _, Fbits, NB = build_fiber_data(fib)
    arr = [0] * P5
    for x, F in Fbits.items():
        arr[enc(x)] = F
    for i in range(5):
        step = POW7[i]
        nxt = [0] * P5
        for q in range(P5):
            digit = (q // step) % 7
            qm = q - step if digit > 0 else q + 6 * step
            qp = q + step if digit < 6 else q - 6 * step
            nxt[q] = arr[q] | arr[qm] | arr[qp]
        arr = nxt
    return arr


def addable_points(fib, NB=None, Fbits=None, forb=None):
    """Return sorted list of addable points (x-tuple, y-tuple) and forb."""
    if NB is None:
        NB = build_nb()
    if Fbits is None:
        _, Fbits, NB = build_fiber_data(fib)
    if forb is None:
        forb = forbidden_by_x(fib, NB, Fbits)
    add = []
    for qx in range(P5):
        missing = FULL ^ forb[qx]
        while missing:
            low = missing & -missing
            qy = low.bit_length() - 1
            missing ^= low
            add.append((dec(qx), dec(qy)))
    return add, forb


def greedy_augment_exact(fib, NB=None, max_rounds=20):
    """Greedily add addable points: each round compute exact addable set,
    compute conflict graph among addable points (edge if confusable), take a
    greedy independent subset (in lexicographic order), add it, repeat."""
    if NB is None:
        NB = build_nb()
    fib = {x: set(ys) for x, ys in fib.items()}
    trace = []
    added_all = []
    for rnd in range(max_rounds):
        add, forb = addable_points(fib, NB)
        if not add:
            trace.append({"round": rnd, "addable": 0, "added": 0,
                          "new_size": sum(len(v) for v in fib.values())})
            break
        accepted = []
        accepted_fib = {}
        for (x, y) in add:
            ok = True
            for o in OFFS5:
                xx = tuple((x[i] + o[i]) % 7 for i in range(5))
                if xx in accepted_fib:
                    for yy in accepted_fib[xx]:
                        if conf5(y, yy):
                            ok = False
                            break
                if not ok:
                    break
            if ok:
                accepted.append((x, y))
                accepted_fib.setdefault(x, set()).add(y)
        for (x, y) in accepted:
            fib.setdefault(x, set()).add(y)
        added_all.extend((x, y) for (x, y) in accepted)
        trace.append({"round": rnd, "addable": len(add), "added": len(accepted),
                      "new_size": sum(len(v) for v in fib.values())})
        if not accepted:
            break
    return fib, added_all, trace


def fibre_size_hist(fib):
    hist = {}
    for ys in fib.values():
        hist[len(ys)] = hist.get(len(ys), 0) + 1
    return dict(sorted(hist.items()))


def confusable_pair_10(p, q):
    return all(min((p[i] - q[i]) % 7, (q[i] - p[i]) % 7) <= 1 for i in range(10))
