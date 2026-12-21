#!/usr/bin/env python3
"""Targeted search for a 22-set in Q^2 via row-fibre supports.

Candidate 0/1 supports:
  (A) remove one row from each of the 147 size-23 optimal supports (Aut(Q)-orbit
      of the phase-4 representative);
  (B) random clique-feasible 0/1 size-22 supports from the row-count MILP.
For each support S0 we look for a graph homomorphism Q[S0] -> complement(Q)
(labels f(x) with f(x)-f(x') outside T for Q-edges), equivalent to a 22-set.
Search methods: randomized min-conflicts and forward-checking backtracking.
If found: exact verification of 231 pairs, lift to 1029? no 49*22=1078 words
in C7^6 and verification.
Outputs: outputs/search22.json, witness q2_22_witness.json/txt.
"""
import itertools, json, os, random, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
B = (1, 2, 3)

def red(x):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)

def build():
    S = {red(x) for x in itertools.product((6, 0, 1), repeat=3) if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    adjQ = [0] * 49
    for i, v in enumerate(verts):
        for s in S:
            j = idx[((v[0] + s[0]) % 7, (v[1] + s[1]) % 7)]
            if j != i:
                adjQ[i] |= 1 << j
    diff = [[((verts[a][0] - verts[b][0]) % 7, (verts[a][1] - verts[b][1]) % 7)
             for b in range(49)] for a in range(49)]
    bad = [[diff[a][b] in T for b in range(49)] for a in range(49)]
    return S, T, verts, idx, adjQ, diff, bad

def maximal_cliques(adjQ):
    cliques = []
    def bk(R, P, X):
        if P == 0 and X == 0:
            cliques.append(R); return
        ux = P | X; bu = -1; bc = -1; t = ux
        while t:
            low = t & -t; u = low.bit_length() - 1
            c = (P & adjQ[u]).bit_count()
            if c > bc: bc = c; bu = u
            t ^= low
        cand = P & ~adjQ[bu] if bu >= 0 else P
        while cand:
            low = cand & -cand; v = low.bit_length() - 1
            bk(R | low, P & adjQ[v], X & adjQ[v])
            P &= ~low; X |= low; cand ^= low
    bk(0, (1 << 49) - 1, 0)
    return cliques

def main():
    os.makedirs(OUT, exist_ok=True)
    S, T, verts, idx, adjQ, diff, bad = build()
    cliques = maximal_cliques(adjQ)
    print("cliques", len(cliques), flush=True)
    rows = len(cliques)
    A = lil_matrix((rows, 49))
    for r, R in enumerate(cliques):
        t = R
        while t:
            low = t & -t; v = low.bit_length() - 1
            A[r, v] = 1; t ^= low
    A = A.tocsr()
    # ---- candidates from phase-4 23-support orbit ----
    base = None
    p4 = os.path.join(HERE, "..", "..", "..", "..", "..", "phase4", "pod_l_lower",
                      "members", "c7-l-w5", "outputs", "rowfibre.json")
    if os.path.exists(p4):
        with open(p4) as f:
            base = tuple(json.load(f)["supports"][0])
    # GL stabilizer
    gl = [(a, b, c, d) for a in range(7) for b in range(7) for c in range(7)
          for d in range(7) if (a * d - b * c) % 7]
    stab = []
    for M in gl:
        a, b, c, d = M
        if {((a * x + b * y) % 7, (c * x + d * y) % 7) for x, y in S} == S:
            stab.append(M)
    cand = set()
    if base is not None:
        orbit = set()
        for sh in verts:
            for M in stab:
                a, b, c, d = M
                out = []
                for i in base:
                    x, y = verts[i]
                    x2 = (a * x + b * y + sh[0]) % 7
                    y2 = (c * x + d * y + sh[1]) % 7
                    out.append(idx[(x2, y2)])
                orbit.add(tuple(sorted(out)))
        print("23-supports orbit", len(orbit), flush=True)
        for sp in orbit:
            for rem in range(len(sp)):
                cand.add(tuple(x for i, x in enumerate(sp) if i != rem))
        print("candidates from orbit removals", len(cand), flush=True)
    # ---- random ILP 0/1 supports ----
    rng = random.Random(20261224)
    t0 = time.time()
    ones = np.ones((1, 49))
    for trial in range(int(os.environ.get("ILP_TRIALS", "15"))):
        if time.time() - t0 > float(os.environ.get("ILP_BUDGET", "12")):
            break
        obj = np.array([rng.uniform(-1, 1) for _ in range(49)])
        res = milp(c=-obj, integrality=np.ones(49), bounds=Bounds(0, 1),
                   constraints=[LinearConstraint(A, -np.inf * np.ones(rows), 4.0 * np.ones(rows)),
                                LinearConstraint(ones, 22, 22)],
                   options={"time_limit": 2, "mip_rel_gap": 0.0, "disp": False})
        if res.x is not None:
            sp = tuple(i for i in range(49) if res.x[i] > 0.5)
            if len(sp) == 22:
                cand.add(sp)
    print("total candidates", len(cand), flush=True)
    def ecount(sp):
        return sum(1 for i in range(len(sp)) for j in range(i + 1, len(sp))
                   if (adjQ[sp[i]] >> sp[j]) & 1)
    cand_list = sorted(cand, key=ecount)
    # ---- lifting methods ----
    fullmask = (1 << 49) - 1
    amask = []
    for a in range(49):
        m = 0
        for b in range(49):
            if not bad[a][b]:
                m |= 1 << b
        amask.append(m)
    def build_graph(support):
        n = len(support); adj = [[] for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if (adjQ[support[i]] >> support[j]) & 1:
                    adj[i].append(j); adj[j].append(i)
        return adj
    def min_conflicts(adj, budget, rng2):
        n = len(adj); t_start = time.time()
        while time.time() - t_start < budget:
            lab = [rng2.randrange(49) for _ in range(n)]
            def vcost(v, a):
                return sum(1 for w in adj[v] if bad[a][lab[w]])
            costs = [vcost(v, lab[v]) for v in range(n)]
            total = sum(costs) // 2
            for it in range(100000):
                if total == 0:
                    return lab
                if time.time() - t_start >= budget:
                    break
                conf = [v for v in range(n) if costs[v] > 0]
                if not conf:
                    return lab
                v = rng2.choice(conf)
                bestc = 10**9; bl = []
                for a in range(49):
                    c = vcost(v, a)
                    if c < bestc:
                        bestc = c; bl = [a]
                    elif c == bestc:
                        bl.append(a)
                a = rng2.choice(bl)
                if a != lab[v]:
                    old = lab[v]; oc = costs[v]
                    for w in adj[v]:
                        if bad[lab[w]][old]:
                            costs[w] -= 1
                        if bad[lab[w]][a]:
                            costs[w] += 1
                    lab[v] = a; costs[v] = bestc
                    total += bestc - oc
        return None
    def backtrack(adj, budget):
        n = len(adj); t_start = time.time()
        domains = [fullmask] * n
        domains[0] = 1  # fix label of vertex 0 to 0 (translation symmetry)
        def propagate(dom, changed):
            stack = list(changed)
            while stack:
                v = stack.pop()
                allowed = 0; t = dom[v]
                while t:
                    low = t & -t; a = low.bit_length() - 1
                    allowed |= amask[a]; t ^= low
                for w in adj[v]:
                    nd = dom[w] & allowed
                    if nd != dom[w]:
                        if nd == 0:
                            return False
                        dom[w] = nd; stack.append(w)
            return True
        if not propagate(domains, [0]):
            return None
        def rec(dom):
            if time.time() - t_start > budget:
                return None
            un = [v for v in range(n) if dom[v].bit_count() > 1]
            if not un:
                return [(d & -d).bit_length() - 1 for d in dom]
            v = min(un, key=lambda v: (dom[v].bit_count(), -len(adj[v])))
            bits = dom[v]; vals = []
            while bits:
                low = bits & -bits; vals.append(low.bit_length() - 1); bits ^= low
            rng2.shuffle(vals)
            for a in vals:
                nd = dom[:]; nd[v] = 1 << a
                if propagate(nd, [v]):
                    res = rec(nd)
                    if res is not None:
                        return res
                if time.time() - t_start > budget:
                    return None
            return None
        return rec(domains)
    rng2 = random.Random(9876)
    budget_start = time.time()
    total_budget = float(os.environ.get("SEARCH_BUDGET", "70"))
    tested = 0; results = []
    found = None
    for support in cand_list:
        if time.time() - budget_start > total_budget:
            break
        # skip supports with too many edges? test all in ascending edge order
        adj = build_graph(support)
        tested += 1
        lab = min_conflicts(adj, 0.20, rng2)
        meth = "min-conflicts"
        if lab is None:
            lab = backtrack(adj, 0.25)
            meth = "backtrack"
        if tested <= 10 or lab is not None:
            print("test", tested, "edges", ecount(support), "found", lab is not None, flush=True)
        if lab is not None:
            found = (support, lab); results.append({"support": list(support), "edges": ecount(support), "method": meth})
            break
    report = {"candidates_available": len(cand_list), "tested": tested,
              "budget_s": total_budget, "found": found is not None,
              "edge_min": ecount(cand_list[0]) if cand_list else None,
              "edge_max": ecount(cand_list[-1]) if cand_list else None,
              "found_method": results[0] if results else None}
    if found is not None:
        support, lab = found
        pts = [(verts[support[i]], verts[lab[i]]) for i in range(len(support))]
        ok = True
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                d1 = ((pts[i][0][0] - pts[j][0][0]) % 7, (pts[i][0][1] - pts[j][0][1]) % 7)
                d2 = ((pts[i][1][0] - pts[j][1][0]) % 7, (pts[i][1][1] - pts[j][1][1]) % 7)
                if d1 in T and d2 in T:
                    ok = False; break
            if not ok: break
        report["found_indices"] = [idx[a] * 49 + idx[b] for a, b in pts]
        report["verified_independent"] = ok
        report["points"] = [[list(a), list(b)] for a, b in pts]
        # lift to C7^6 code: each Q point (u,v) -> coset reps (H rep for u, H rep for v) + HxH
        # Q vertices are elements of Z7^2 = Z7^3/H via pivot0 reps
        Hvec = [tuple((t * x) % 7 for x in B) for t in range(7)]
        def qrep(q):
            x, y = verts[q]
            return (0, x, y)
        code = set()
        for a, b in pts:
            ra = qrep(idx[a]); rb = qrep(idx[b])
            for ha in Hvec:
                wa = tuple((ra[k] + ha[k]) % 7 for k in range(3))
                for hb in Hvec:
                    wb = tuple((rb[k] + hb[k]) % 7 for k in range(3))
                    code.add(wa + wb)
        report["lifted_code_size"] = len(code)
        # verify lifted code independence
        Sd6 = None
        ok_lift = True
        cl = list(code)
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                if all(((cl[i][k] - cl[j][k]) % 7) in (0, 1, 6) for k in range(6)):
                    ok_lift = False; break
            if not ok_lift: break
        report["lifted_verified"] = ok_lift
        with open(os.path.join(OUT, "q2_22_witness.json"), "w") as f:
            json.dump(report, f, indent=2)
        with open(os.path.join(OUT, "q2_22_witness.txt"), "w") as f:
            for k in report["found_indices"]:
                f.write(f"{k}\n")
        print("FOUND 22-set verified", ok, "lifted", len(code), ok_lift, flush=True)
    with open(os.path.join(OUT, "search22.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("done:", {k: v for k, v in report.items() if k not in ("found_indices", "points")}, flush=True)

if __name__ == "__main__":
    main()
