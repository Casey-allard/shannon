#!/usr/bin/env python3
"""Broad looped-hom-density monomial LP: features q_T(G) and q_T(Gbar) for all
connected T <= 5 plus n^a.  Tests gate inequalities + strong-product
submultiplicativity + validity on all graphs <= 5 and selected 6-vertex graphs.
All hom counts exact; expansion hom(T, Gbar^circ) = sum_{S subset E(T)} (-1)^|S| hom(S,G).
"""
from __future__ import annotations
import itertools, json, math, pickle, time
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import search_monomials as sm

HERE = Path(__file__).resolve().parent

# ---------- canonical keys for small graphs ----------
def canon(masks):
    return sm.canon(masks)

def edge_list(masks):
    return [(i, j) for i in range(len(masks)) for j in range(i + 1, len(masks)) if (masks[i] >> j) & 1]

def graph_from_edges(n, edges):
    masks = [0] * n
    for i, j in edges:
        masks[i] |= 1 << j
        masks[j] |= 1 << i
    return tuple(masks)

def subgraphs_T(Tmasks):
    """All edge subsets S of T as canonical (n,code) with multiplicities/signs,
    plus isolated vertices are carried by canonical decoding."""
    n = len(Tmasks)
    edges = edge_list(Tmasks)
    terms = {}
    for bits in range(1 << len(edges)):
        es = [edges[k] for k in range(len(edges)) if (bits >> k) & 1]
        S = graph_from_edges(n, es)
        c = canon(S)
        sign = -1 if (len(es) & 1) else 1
        terms[c] = terms.get(c, 0) + sign
    # drop zero coefficients
    return {c: coeff for c, coeff in terms.items() if coeff != 0}

def hom_small_graph_into_G(Qmasks, homs_conn, nG, cache):
    """hom(Q,G) from cached connected hom counts; Q may be disconnected."""
    key = canon(Qmasks)
    if key in cache:
        return cache[key]
    # components
    n = len(Qmasks)
    seen = 0
    val = 1
    for s in range(n):
        if (seen >> s) & 1:
            continue
        comp = []
        stack = [s]
        seen |= 1 << s
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in range(n):
                if ((Qmasks[u] >> v) & 1) and not ((seen >> v) & 1):
                    seen |= 1 << v
                    stack.append(v)
        if len(comp) == 1:
            val *= nG
        else:
            # rebuild induced masks on comp
            idx = {v: i for i, v in enumerate(comp)}
            cm = [0] * len(comp)
            for a, va in enumerate(comp):
                for b, vb in enumerate(comp):
                    if (Qmasks[va] >> vb) & 1:
                        cm[a] |= 1 << b
            ckey = canon(tuple(cm))
            if ckey not in homs_conn:
                # compute if missing (for small test graphs)
                homs_conn[ckey] = sm.hom_count(cm, None) if False else None
            val *= homs_conn[ckey]
    cache[key] = val
    return val

def compute_features_for_graph(masks, Tm, Tkeys, Tsubs):
    """returns (qG list, qGbar list) as Fractions for connected T list."""
    n = len(masks)
    # connected hom counts into G for all canonical connected <=5 needed
    # compute directly for all connected masks in Tm and all quotient graphs needed
    # Build dict canonical -> hom count
    needed = set()
    for t in range(len(Tm)):
        needed.add(Tkeys[t])
        for c in Tsubs[t]:
            needed.add(c)
    # compute hom for each needed q (all connected <=5 + possibly disconnected canonical from subsets)
    # We only need connected components; build by canonical keys of connected Tm
    conn_by_key = {Tkeys[t]: Tm[t] for t in range(len(Tm))}
    homs = {}
    for c in needed:
        if c in conn_by_key:
            homs[c] = sm.hom_count(conn_by_key[c], masks, loops=False)
        else:
            # disconnected: compute from components
            # reconstruct a graph with canonical key c: use canonical representative generation
            # simpler: rebuild masks from canonical code
            nn, code = c
            rm = [0] * nn
            for i in range(nn):
                for j in range(i + 1, nn):
                    if (code >> (i * nn + j)) & 1:
                        rm[i] |= 1 << j
                        rm[j] |= 1 << i
            homs[c] = sm.hom_count(tuple(rm), masks, loops=False)
    qG = [Fraction(homs[Tkeys[t]], n) for t in range(len(Tm))]
    qGbar = []
    for t in range(len(Tm)):
        h = 0
        for c, coeff in Tsubs[t].items():
            h += coeff * homs[c]
        assert h > 0, (t, n, h)
        qGbar.append(Fraction(h, n))
    return qG, qGbar

if __name__ == "__main__":
    G5 = sm.all_unlabeled_up_to(5)
    conn = {c: m for c, m in G5.items() if sm.is_connected(m) and c[0] >= 2}
    Tkeys = sorted(conn.keys(), key=lambda c: (c[0], c[1]))
    Tm = [conn[c] for c in Tkeys]
    nT = len(Tkeys)
    Tsubs = [subgraphs_T(Tm[t]) for t in range(nT)]
    print("nT", nT, "avg subset terms", sum(len(x) for x in Tsubs) / nT)

    C5, C7 = sm.cycle_masks(5), sm.cycle_masks(7)
    C7c = sm.complement_masks(C7)
    gates = {
        "Kbar_2": sm.empty_masks(2), "Kbar_3": sm.empty_masks(3), "Kbar_4": sm.empty_masks(4),
        "C5": C5, "C7": C7, "Cbar7": C7c,
        "C5_sq": sm.strong_masks(C5, C5),
        "C7_sq": sm.strong_masks(C7, C7),
        "C7_x_Cbar7": sm.strong_masks(C7, C7c),
    }
    # test graphs: all <=5 plus C6 (universal monomial killer)
    tests = dict(G5)
    tests[("C6", 0)] = sm.cycle_masks(6)

    cache_path = HERE / "features_cache.pkl"
    if cache_path.exists():
        with open(cache_path, "rb") as f:
            data = pickle.load(f)
    else:
        t0 = time.time()
        feats = {}
        for name, gm in gates.items():
            feats[name] = compute_features_for_graph(gm, Tm, Tkeys, Tsubs)
        for key, gm in tests.items():
            feats[("test", key)] = compute_features_for_graph(gm, Tm, Tkeys, Tsubs)
        data = {"feats": feats, "Tkeys": Tkeys}
        with open(cache_path, "wb") as f:
            pickle.dump(data, f)
        print("computed features in", time.time() - t0)
    feats = data["feats"]
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

    # variables: a (log n), b_t (qG), c_t (qGbar) -> 1+2nT
    def row_of(qG, qGbar, n):
        return np.concatenate([[math.log(n)],
                               [math.log(float(x)) for x in qG],
                               [math.log(float(x)) for x in qGbar]])
    # Kbar validity / gate: log phi(Kbar_m) = a log m + sum c_t (|T|-1) log m >= log m
    # -> a + sum c_t (|T|-1) >= 1
    mrow = np.zeros(1 + 2 * nT)
    mrow[0] = 1.0
    for t in range(nT):
        mrow[1 + nT + t] = Tkeys[t][0] - 1
    rows = [(mrow, 1.0, np.inf)]
    # gate rows
    q5 = feats["C5"]; q7 = feats["C7"]; qb = feats["Cbar7"]
    r5 = row_of(q5[0], q5[1], 5)
    r7 = row_of(q7[0], q7[1], 7)
    rb = row_of(qb[0], qb[1], 7)
    rows += [
        (r5, math.log(math.sqrt(5) / 5), np.inf),
        (r7, math.log(math.sqrt(10) / 7), math.log(theta / 7) - 1e-10),
        (rb, math.log(1 / theta) + 1e-10, np.inf),
        (r7 + rb, -math.log(7), np.inf),
    ]
    # submultiplicativity rows: log phi(G x H) - log phi(G) - log phi(H) <= 0
    for lhs, a_name, b_name in [("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")]:
        ql = feats[lhs]; qa = feats[a_name]; qbb = feats[b_name]
        rl = row_of(ql[0], ql[1], len(gates[lhs]))
        ra = row_of(qa[0], qa[1], len(gates[a_name]))
        rbb = row_of(qbb[0], qbb[1], len(gates[b_name]))
        rows.append((rl - ra - rbb, -np.inf, 0.0))
    # validity on tests
    for key, gm in tests.items():
        qG, qGb = feats[("test", key)]
        rr = row_of(qG, qGb, len(gm))
        alpha = sm.alpha_exact(gm)
        rows.append((rr, math.log(alpha / len(gm)), np.inf))
    A = np.array([r for r, _, _ in rows])
    lo = np.array([l for _, l, _ in rows])
    hi = np.array([u for _, _, u in rows])
    Aub = []
    bub = []
    for i in range(len(lo)):
        if np.isfinite(hi[i]):
            Aub.append(A[i]); bub.append(hi[i])
        if np.isfinite(lo[i]):
            Aub.append(-A[i]); bub.append(-lo[i])
    res = linprog(np.zeros(1 + 2 * nT), A_ub=np.array(Aub), b_ub=np.array(bub),
                  bounds=[(None, None)] * (1 + 2 * nT), method="highs")
    print("broad LP status:", res.status, res.message)
    if res.x is not None:
        x = res.x
        print("a=", x[0])
        print("b nz:", [(Tkeys[t], round(float(x[1 + t]), 4)) for t in range(nT) if abs(x[1 + t]) > 1e-6][:20])
        print("c nz:", [(Tkeys[t], round(float(x[1 + nT + t]), 4)) for t in range(nT) if abs(x[1 + nT + t]) > 1e-6][:20])
        with open(HERE / "broad_lp_solution.json", "w") as f:
            json.dump({"a": float(x[0]), "b": x[1:1 + nT].tolist(), "c": x[1 + nT:].tolist()}, f)
    else:
        # find IIS if infeasible? later
        pass
