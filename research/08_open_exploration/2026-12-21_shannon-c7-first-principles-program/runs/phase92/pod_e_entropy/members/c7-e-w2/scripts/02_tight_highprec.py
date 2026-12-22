#!/usr/bin/env python3
"""p92-w2 independent high-precision verification of the near-optimal subgraph.

Uses Decimal at prec=100 with our own implementations of:
  * u root of u^3-2u^2-u+1=0,
  * p(d)=u^{wt}/Z, target = sum p wt ln(1/u),
  * phi(C)=min entropy of 7-symbol law with collision C,
  * block partition by a coordinate prefix mask S,
  * edge cost cost(S,j)=sum_blocks mass*phi(C),
  * full sequential-trie Decimal evaluator.
Validates the 67 tight edges from outputs/tight_edges.txt and enumerates all
tight closed-lattice paths.
"""
import json, math, os, sys, time
from decimal import Decimal, getcontext
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
PREC = int(os.environ.get("P92_PREC", "100"))
getcontext().prec = PREC
N = 21


def build_dec():
    D = np.load(os.path.join(OUT, "D21.npy")).astype(np.int64)
    m = D.shape[0]
    wt = np.count_nonzero(D, axis=1).astype(np.int64)
    # u as root of u^3 - 2u^2 - u + 1 = 0 in (0,1), Newton
    x = Decimal("0.5549581320873711914221948")
    for _ in range(200):
        f = x * x * x - 2 * x * x - x + 1
        fp = 3 * x * x - 4 * x - 1
        nx = x - f / fp
        if nx == x:
            break
        x = nx
    u = +x
    ln1u = -(u.ln())
    ln7 = Decimal(7).ln()
    upow = [Decimal(1)]
    for _ in range(N + 2):
        upow.append(upow[-1] * u)
    w = [upow[int(t)] for t in wt.tolist()]
    Z = sum(w, Decimal(0))
    p = [wi / Z for wi in w]
    Ea = sum((Decimal(int(t)) * pi for pi, t in zip(p, wt.tolist())), Decimal(0))
    target = Ea * ln1u
    return D, wt, u, ln1u, ln7, p, target, Z, Ea


def phi_dec(C, ln7, cache):
    v = cache.get(C)
    if v is not None:
        return v
    if C >= 1:
        cache[C] = Decimal(0)
        return Decimal(0)
    if C <= Decimal(1) / 7:
        cache[C] = ln7
        return ln7
    best = None
    one = Decimal(1)
    for mm in range(2, 8):
        val = mm * C - one
        if val < 0:
            continue
        for k in range(1, mm):
            l = mm - k
            dd = (val / (Decimal(k) * Decimal(l))).sqrt()
            a = (one - Decimal(k) * dd) / Decimal(mm)
            if a < 0:
                continue
            b = a + dd
            H = Decimal(0)
            if b > 0:
                H -= Decimal(k) * b * b.ln()
            if a > 0:
                H -= Decimal(l) * a * a.ln()
            if best is None or H < best:
                best = H
    if best is None:
        raise ValueError("phi failed %s" % C)
    cache[C] = best
    return best


def trie_decimal(D, order, p, target, ln7):
    """Own sequential-trie Decimal evaluator."""
    m, n = D.shape
    order = list(order)
    dig = [[int(x) for x in row] for row in D.tolist()]
    phicache = {}
    groups = [(list(range(m)), Decimal(1))]
    Ephi = Decimal(0)
    Eneg = Decimal(0)
    EC = Decimal(0)
    for lev in range(n):
        c = order[lev]
        newgroups = []
        for idxs, pm in groups:
            b = [[], [], []]
            for r in idxs:
                b[dig[r][c] + 1].append(r)
            ms = [sum((p[r] for r in row), Decimal(0)) for row in b]
            C = Decimal(0)
            for mm in ms:
                if mm > 0:
                    q = mm / pm
                    C += q * q
            Ephi += pm * phi_dec(C, ln7, phicache)
            Eneg += pm * (-C.ln())
            EC += pm * C
            for row, mm in zip(b, ms):
                if mm > 0:
                    newgroups.append((row, mm))
        groups = newgroups
    return {
        "R_phi": Ephi - target,
        "R2": Eneg - target,
        "RJ": -EC.ln() - target,
        "Ephi": Ephi,
    }


def main():
    t0 = time.time()
    D, wt, u, ln1u, ln7, p, target, Z, Ea = build_dec()
    m, n = D.shape
    print("prec=%d m=%d target=%s" % (PREC, m, str(target)[:70]), flush=True)
    # tight edges / states
    edges = []
    with open(os.path.join(OUT, "tight_edges.txt")) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            sid, mask, coord, tid, tmask = map(int, parts[:5])
            cost, fwd, bwd, slack = map(float, parts[5:9])
            edges.append(dict(sid=sid, mask=mask, coord=coord, tid=tid,
                              tmask=tmask, cost_dbl=cost, fwd=fwd, bwd=bwd, slack=slack))
    print("tight edges loaded", len(edges), flush=True)
    masks = sorted(set([e["mask"] for e in edges] + [e["tmask"] for e in edges]))
    Dcol = (D + 1).astype(np.int64)

    # partition and high-precision edge costs for all masks that are sources
    src_edges = {}
    for e in edges:
        src_edges.setdefault(e["mask"], []).append(e)
    phicache = {}
    results = {}
    maxdiff = 0.0
    for mask in sorted(src_edges):
        # group rows by projection onto mask
        key = np.zeros(m, dtype=np.int64)
        for c in range(n):
            if (mask >> c) & 1:
                key = key * 3 + Dcol[:, c]
        uk, inv = np.unique(key, return_inverse=True)
        ng = len(uk)
        groups = [[] for _ in range(ng)]
        for r in range(m):
            groups[int(inv[r])].append(r)
        # Decimal block masses
        block_mass = [sum((p[r] for r in g), Decimal(0)) for g in groups]
        for e in src_edges[mask]:
            j = e["coord"]
            cost = Decimal(0)
            for g, gm in zip(groups, block_mass):
                if len(g) < 2:
                    continue
                ms = [Decimal(0), Decimal(0), Decimal(0)]
                for r in g:
                    ms[int(Dcol[r, j])] += p[r]
                C = sum((x * x for x in ms), Decimal(0)) / (gm * gm)
                if C > 1:
                    C = Decimal(1)
                if C >= 1:
                    continue
                cost += gm * phi_dec(C, ln7, phicache)
            e["cost_dec"] = cost
            diff = float(cost) - e["cost_dbl"]
            maxdiff = max(maxdiff, abs(diff))
            results[(mask, j)] = {"cost_dec": cost, "cost_dbl": e["cost_dbl"], "diff": diff}
        print("state mask=%d |S|=%d groups=%d edges=%d t=%.1fs" %
              (mask, bin(mask).count("1"), len(groups), len(src_edges[mask]), time.time() - t0),
              flush=True)
    print("max |cost_dec - cost_dbl| over tight edges = %.3e" % maxdiff, flush=True)

    # identity baseline via own Decimal trie
    t1 = time.time()
    base = trie_decimal(D, list(range(n)), p, target, ln7)
    print("own Decimal identity R_phi =", base["R_phi"], "t=%.1fs" % (time.time() - t1), flush=True)
    base_total = target + base["R_phi"]  # = Ephi total = sum of edge costs
    base_ephi = base["Ephi"]

    # enumerate all tight paths root -> full in the tight-edge DAG
    adj = {}
    for e in edges:
        adj.setdefault(e["mask"], []).append(e)
    full = (1 << n) - 1
    paths = []

    def dfs(mask, acc, chosen):
        if mask == full:
            paths.append((list(chosen), acc))
            return
        for e in adj.get(mask, []):
            chosen.append(e)
            dfs(e["tmask"], acc + e["cost_dec"], chosen)
            chosen.pop()

    dfs(0, Decimal(0), [])
    print("number of tight closed paths:", len(paths), flush=True)
    best_ephi = None
    for chosen, acc in paths:
        if best_ephi is None or acc < best_ephi:
            best_ephi = acc
    print("base Ephi (target+Rphi) =", base_ephi)
    print("best tight path Ephi sum =", best_ephi)
    print("best - base =", best_ephi - base_ephi)
    # check each path sum equals base_ephi
    n_eq = 0
    maxdev = Decimal(0)
    for chosen, acc in paths:
        dev = abs(acc - base_ephi)
        if dev > maxdev:
            maxdev = dev
        if dev < Decimal("1e-70"):
            n_eq += 1
    print("tight paths equal base within 1e-70:", n_eq, "/", len(paths), "maxdev =", maxdev, flush=True)

    # reconstruct coordinate order for each path and validate a sample via trie
    def order_from_path(chosen):
        S = 0
        order = []
        for e in chosen:
            j = e["coord"]
            T = e["tmask"]
            order.append(j)
            extra = T & ~(S | (1 << j))
            for k in range(n):
                if (extra >> k) & 1:
                    order.append(k)
            S = T
        return order

    orders = [order_from_path(ch) for ch, _ in paths]
    for o in orders:
        assert sorted(o) == list(range(n))
    uniq_orders = []
    seen = set()
    for o in orders:
        t = tuple(o)
        if t not in seen:
            seen.add(t)
            uniq_orders.append(o)
    print("distinct reconstructed coordinate orders in this canonical expansion:", len(uniq_orders), flush=True)
    # validate first 6 unique orders by full Decimal trie
    nval = min(6, len(uniq_orders))
    for i in range(nval):
        tr = trie_decimal(D, uniq_orders[i], p, target, ln7)
        dev = tr["R_phi"] - base["R_phi"]
        print("order", uniq_orders[i], "Rphi-base=", dev, flush=True)

    out = {
        "prec": PREC,
        "target": str(target),
        "identity_Rphi": str(base["R_phi"]),
        "identity_total": str(base_total),
        "n_tight_edges": len(edges),
        "n_tight_paths": len(paths),
        "max_cost_diff_double_vs_decimal": maxdiff,
        "max_path_deviation": str(maxdev),
        "n_paths_equal_base_1e-70": n_eq,
        "tight_path_orders_canonical": orders,
    }
    with open(os.path.join(OUT, "02_tight_highprec.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("done t=%.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
