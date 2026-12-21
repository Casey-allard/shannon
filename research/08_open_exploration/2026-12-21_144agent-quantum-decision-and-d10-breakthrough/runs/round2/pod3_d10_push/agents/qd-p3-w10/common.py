#!/usr/bin/env python3
"""Generic exact constraint analyser for fibre-translation twists.

Given a set S in Z7^10 written as fibres over an "outer" coordinate
fib[key] = set of inner values, a twist key -> key, inner -> inner + phi(key)
preserves independence iff for every confusable pair of outer support points
(key, key') one has

    phi(key') - phi(key) not in D[key, key']
    D[key, key'] = { c - c' + b : c in fib[key], c' in fib[key'], b in box }

D depends only on the fibre-contents class of key, key'.  This module
computes the exact allowed sets and the equality-forced graph (edges whose
allowed set is exactly {0}).

The primal call uses key=x (fibres over x); the dual call swaps x and y.
"""
import numpy as np
from itertools import product

OFFS5 = list(product((-1, 0, 1), repeat=5))


def arr_of(points):
    a = np.zeros((7, 7, 7, 7, 7), dtype=bool)
    for p in points:
        a[tuple(p)] = True
    return a


def box_of(a):
    out = a
    for axis in range(5):
        out = out | np.roll(out, 1, axis=axis) | np.roll(out, -1, axis=axis)
    return out


def transl(a, shift):
    out = a
    for axis in range(5):
        s = int(shift[axis]) % 7
        if s:
            out = np.roll(out, s, axis=axis)
    return out


def dec(e):
    return tuple((e // 7 ** i) % 7 for i in range(5))


def analyse(fib, verbose=True):
    """fib: dict tuple -> set of tuples (inner values).
    Returns dict with classes, allowed sets (bool arrays keyed (a,b)),
    edge pairs, zero-forced components."""
    # group outer keys by identical fibre-content
    groups = {}
    for k, v in fib.items():
        fs = frozenset(v)
        groups.setdefault(fs, set()).add(k)
    # label classes by size then first element for determinism
    items = sorted(groups.items(), key=lambda kv: (-len(kv[1]), min(kv[1])))
    names = [f"C{i}" for i in range(len(items))]
    cls_of = {}
    cls_keys = {}
    cls_fib = {}
    for name, (fs, keys) in zip(names, items):
        cls_keys[name] = set(keys)
        cls_fib[name] = set(fs)
        for k in keys:
            cls_of[k] = name
    if verbose:
        print("classes:")
        for n in names:
            print("  ", n, "outer size", len(cls_keys[n]), "fibre size", len(cls_fib[n]),
                  "sample outer", sorted(cls_keys[n])[:2], "sample fibre", sorted(cls_fib[n])[:2])

    # which class pairs have confusable outer pairs, and list all such pairs
    all_keys = set(fib)
    edge_pairs = {}
    for i, a in enumerate(names):
        for b in names[i:]:
            pairs = []
            for u in cls_keys[a]:
                for o in OFFS5:
                    v = tuple((u[d] + o[d]) % 7 for d in range(5))
                    if v in cls_keys[b]:
                        if a == b and v <= u:
                            continue  # each unordered pair once (no self loops)
                        pairs.append((u, v))
            if a == b:
                # ensure unordered pairs only: v<=u skip means u<v counted once
                pass
            if pairs:
                edge_pairs[(a, b)] = pairs
                if verbose:
                    print("  confusable outer pairs", a, b, len(pairs))
    # orient: for pair (a,b) keyed a<=b, D[a,b] is for shift phi(b)-phi(a)
    allowed = {}
    D_list = {}
    for (a, b), pairs in edge_pairs.items():
        D = np.zeros((7, 7, 7, 7, 7), dtype=bool)
        Fbox = box_of(arr_of(cls_fib[a]))
        for cp in cls_fib[b]:
            sh = tuple((-x) % 7 for x in cp)
            D |= transl(Fbox, sh)
        # sanity symmetry via random completed later
        allowed[(a, b)] = ~D
        D_list[(a, b)] = D
        if verbose:
            print(f"  D[{a},{b}] size {int(D.sum())} allowed {int((~D).sum())}")
    # zero-forced graph (ordered orientation handled via symmetric adjacency)
    adj = {}
    zero_pairs = []
    for (a, b), al in allowed.items():
        cnt = int(al.sum())
        is_zero_only = (cnt == 1 and bool(al[0, 0, 0, 0, 0]))
        if is_zero_only:
            zero_pairs.append((a, b))
        if verbose:
            print(f"  allowed[{a},{b}] = {cnt}", "ZERO-ONLY" if is_zero_only else "")
    # build adjacency on actual outer keys: for pairs (a,b) with a<=b, edges are unordered;
    # phi(a)=phi(b) forced when (a,b) zero-only (works for a==b? no self loops; ignore)
    for (a, b), pairs in edge_pairs.items():
        if (a, b) not in zero_pairs:
            continue
        if a == b:
            continue
        for (u, v) in pairs:
            adj.setdefault(u, set()).add(v)
            adj.setdefault(v, set()).add(u)
    # components among nodes appearing in zero-forced edges
    seen = set()
    comps = []
    for v in sorted(adj):
        if v in seen:
            continue
        st = [v]
        seen.add(v)
        comp = []
        while st:
            u = st.pop()
            comp.append(u)
            for w in adj[u]:
                if w not in seen:
                    seen.add(w)
                    st.append(w)
        comps.append(comp)
    if verbose:
        print("zero-forced pairs:", zero_pairs)
        print("zero-forced graph: nodes", len(adj), "components", len(comps),
              "component sizes", sorted([len(c) for c in comps], reverse=True)[:10])
    return {
        "names": names, "cls_of": cls_of, "cls_keys": cls_keys, "cls_fib": cls_fib,
        "edge_pairs": edge_pairs, "allowed": allowed, "D": D_list,
        "zero_pairs": zero_pairs, "adj": adj, "components": comps,
    }


def check_phi(res, phi):
    """phi: dict outer key -> 5-tuple (only support keys need values).
    Returns (ok, first_violation) where violation = (a, b, u, v, s)."""
    cls_of = res["cls_of"]
    allowed = res["allowed"]
    edge_pairs = res["edge_pairs"]
    for (a, b), pairs in edge_pairs.items():
        al = allowed[(a, b)]
        for (u, v) in pairs:
            s = tuple((phi[v][d] - phi[u][d]) % 7 for d in range(5))
            if not bool(al[s]):
                return False, (a, b, u, v, s)
    return True, None
