#!/usr/bin/env python3
"""Lift size-23 row-fibre supports to independent sets in Q^2 (22/23 search).

For a support S0 of 23 Q-vertices, choose f:S0->Z7^2 with
  x~_Q x'  =>  f(x)-f(x') not in T  (T=S_H union {0}).
Then {(x,f(x))} is an independent set of size |S0| in Q^2.
We run randomized min-conflicts search and a forward-checking backtracker.
Outputs: outputs/support_lift.json and witness if found.
"""
import itertools, json, os, random, re, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
B = (1,2,3)
def red(x):
    c = x[0] % 7
    return ((x[1]-c*B[1]) % 7, (x[2]-c*B[2]) % 7)
def main():
    outdir = os.path.join(HERE, "..", "outputs")
    with open(os.path.join(outdir, "rowfibre.json")) as f:
        rep = json.load(f)
    supports = [tuple(x) for x in rep["supports"]]
    # parse earlier longer log for more supports
    lp = os.path.join(outdir, "rowfibre.log")
    if os.path.exists(lp):
        for line in open(lp):
            m = re.match(r"new support \d+ \(([0-9, ]+)\)", line.strip())
            if m:
                sp = tuple(int(x) for x in m.group(1).split(","))
                if sp not in supports:
                    supports.append(sp)
    print("supports available", len(supports), flush=True)
    verts = [(a,b) for a in range(7) for b in range(7)]
    idx = {v:i for i,v in enumerate(verts)}
    S = {red(x) for x in itertools.product((6,0,1),repeat=3) if any(v!=0 for v in x)}
    T = S | {(0,0)}
    U = [v for v in verts if v not in T]
    Tset = T
    def diff(a,b):
        return ((verts[a][0]-verts[b][0])%7,(verts[a][1]-verts[b][1])%7)
    bad = [[diff(a,b) in Tset for b in range(49)] for a in range(49)]
    def build_graph(support):
        s = list(support); pos = {v:i for i,v in enumerate(s)}
        edges = []
        adj = [[] for _ in range(len(s))]
        for i in range(len(s)):
            for j in range(i+1,len(s)):
                d = ((verts[s[i]][0]-verts[s[j]][0])%7,(verts[s[i]][1]-verts[s[j]][1])%7)
                if d in S:
                    edges.append((i,j)); adj[i].append(j); adj[j].append(i)
        return s, edges, adj
    rng = random.Random(20261223)
    def min_conflicts(adj, budget, target=0):
        n = len(adj)
        t0 = time.time(); steps = 0
        while time.time()-t0 < budget:
            lab = [rng.randrange(49) for _ in range(n)]
            # fix first label 0 by translation symmetry? labels random okay; can shift later
            # total conflicts
            def vcost(v,a):
                return sum(1 for w in adj[v] if bad[a][lab[w]])
            costs = [vcost(v,lab[v]) for v in range(n)]
            total = sum(costs)//2
            for it in range(200000):
                steps += 1
                if total == 0:
                    return lab, steps
                if time.time()-t0 >= budget:
                    break
                conflicted = [v for v in range(n) if costs[v] > 0]
                if not conflicted:
                    return lab, steps
                v = rng.choice(conflicted)
                # find best labels
                bestc = 10**9; bestlabels = []
                for a in range(49):
                    c = vcost(v,a)
                    if c < bestc:
                        bestc = c; bestlabels = [a]
                    elif c == bestc:
                        bestlabels.append(a)
                a = rng.choice(bestlabels)
                if a != lab[v]:
                    old = costs[v]
                    # update costs of neighbors
                    oldlabel = lab[v]
                    # subtract old contribution from neighbors
                    for w in adj[v]:
                        if bad[lab[w]][oldlabel]:
                            costs[w] -= 1
                        if bad[lab[w]][a]:
                            costs[w] += 1
                    lab[v] = a
                    costs[v] = bestc
                    total += bestc - old
        return None, steps
    # exact-ish backtracking with forward checking domains (bitmasks)
    def backtrack(adj, time_budget):
        n = len(adj); t0 = time.time(); nodes = [0]
        # allowed masks: amask[a] bit b set iff NOT bad[a][b] (allowed diff)
        amask = []
        for a in range(49):
            m = 0
            for b in range(49):
                if not bad[a][b]:
                    m |= 1 << b
            amask.append(m)
        domains = [(1 << 49) - 1] * n
        # fix label of vertex 0 to 0
        domains[0] = 1
        # propagate domains along edges (arc consistency simple)
        def propagate(dom, changed):
            stack = list(changed)
            while stack:
                v = stack.pop()
                dv = dom[v]
                for w in adj[v]:
                    # allowed labels for w given some label in dom[v]:
                    allowed = 0
                    t = dv
                    while t:
                        low = t & -t; a = low.bit_length()-1
                        allowed |= amask[a]
                        t ^= low
                    newdw = dom[w] & allowed
                    if newdw != dom[w]:
                        if newdw == 0:
                            return False
                        dom[w] = newdw
                        stack.append(w)
            return True
        if not propagate(domains, [0]):
            return None, nodes[0]
        def rec(dom):
            nodes[0] += 1
            if time.time()-t0 > time_budget:
                return None
            unassigned = [v for v in range(n) if dom[v].bit_count() > 1]
            if not unassigned:
                # all singletons
                return [ (d & -d).bit_length()-1 for d in dom ]
            # MRV then degree
            v = min(unassigned, key=lambda v: (dom[v].bit_count(), -len(adj[v])))
            bits = dom[v]
            vals = []
            while bits:
                low = bits & -bits; vals.append(low.bit_length()-1); bits ^= low
            rng.shuffle(vals)
            for a in vals:
                nd = dom[:]
                nd[v] = 1 << a
                if propagate(nd, [v]):
                    res = rec(nd)
                    if res is not None:
                        return res
                if time.time()-t0 > time_budget:
                    return None
            return None
        res = rec(domains)
        return res, nodes[0]
    found = None
    results = []
    for si, support in enumerate(supports):
        s, edges, adj = build_graph(support)
        # local search with small budget
        lab, steps = min_conflicts(adj, budget=0.25)
        status = "local"
        if lab is None:
            lab, nodes = backtrack(adj, time_budget=0.6)
            status = "backtrack"
        results.append({"support_index": si, "support": list(support), "edges": len(edges),
                        "degrees": sorted([len(a) for a in adj], reverse=True),
                        "found": lab is not None, "method": status if lab is not None else "none"})
        print("support", si, "edges", len(edges), "maxdeg", max(len(a) for a in adj) if adj else 0,
              "found", lab is not None, flush=True)
        if lab is not None:
            found = (support, lab)
            break
    report = {"supports_tried": len(results), "results": results,
              "found": found is not None}
    if found is not None:
        support, lab = found
        pts = [(verts[support[i]], verts[lab[i]]) for i in range(len(support))]
        # verify independent set in Q^2
        ok = True
        for i in range(len(pts)):
            for j in range(i+1,len(pts)):
                d1 = ((pts[i][0][0]-pts[j][0][0])%7,(pts[i][0][1]-pts[j][0][1])%7)
                d2 = ((pts[i][1][0]-pts[j][1][0])%7,(pts[i][1][1]-pts[j][1][1])%7)
                if d1 in T and d2 in T:
                    ok = False; break
            if not ok: break
        report["found_size"] = len(pts); report["verified_independent"] = ok
        report["points"] = [[list(a),list(b)] for a,b in pts]
        report["indices_Q2"] = [idx[a]*49+idx[b] for a,b in pts]
        with open(os.path.join(outdir, f"q2_{len(pts)}_witness.json"), "w") as f:
            json.dump(report, f, indent=2)
        print("FOUND", len(pts), "verified", ok, flush=True)
    with open(os.path.join(outdir, "support_lift.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote support_lift.json", flush=True)
if __name__ == "__main__":
    main()
