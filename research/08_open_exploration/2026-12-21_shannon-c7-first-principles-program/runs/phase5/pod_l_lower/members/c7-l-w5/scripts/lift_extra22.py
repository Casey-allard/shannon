#!/usr/bin/env python3
"""Lift test for one representative of each Aut(Q)-orbit of 22-row supports."""
import itertools, json, os, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
B = (1, 2, 3)
def red(x):
    c = x[0] % 7
    return ((x[1] - c * B[1]) % 7, (x[2] - c * B[2]) % 7)
def main():
    S = {red(x) for x in itertools.product((6, 0, 1), repeat=3) if any(v != 0 for v in x)}
    T = S | {(0, 0)}
    verts = [(a, b) for a in range(7) for b in range(7)]
    idx = {v: i for i, v in enumerate(verts)}
    adjQ = [0] * 49
    for i, v in enumerate(verts):
        for s in S:
            j = idx[((v[0] + s[0]) % 7, (v[1] + s[1]) % 7)]
            if j != i: adjQ[i] |= 1 << j
    diff = [[((verts[a][0] - verts[b][0]) % 7, (verts[a][1] - verts[b][1]) % 7)
             for b in range(49)] for a in range(49)]
    bad = [[diff[a][b] in T for b in range(49)] for a in range(49)]
    amask = []
    for a in range(49):
        m = 0
        for b in range(49):
            if not bad[a][b]: m |= 1 << b
        amask.append(m)
    fullmask = (1 << 49) - 1
    with open(os.path.join(OUT, "extra22_orbits.json")) as f:
        od = json.load(f)
    reps = [tuple(x) for x in od["reps"]]
    # include the 9 random ILP supports from search22 not saved: regenerate optional
    def build_graph(support):
        n = len(support); adj = [[] for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if (adjQ[support[i]] >> support[j]) & 1:
                    adj[i].append(j); adj[j].append(i)
        return adj
    def ecount(sp):
        return sum(1 for i in range(len(sp)) for j in range(i + 1, len(sp))
                   if (adjQ[sp[i]] >> sp[j]) & 1)
    def min_conflicts(adj, budget, rng):
        n = len(adj); t0 = time.time()
        while time.time() - t0 < budget:
            lab = [rng.randrange(49) for _ in range(n)]
            def vcost(v, a): return sum(1 for w in adj[v] if bad[a][lab[w]])
            costs = [vcost(v, lab[v]) for v in range(n)]
            total = sum(costs) // 2
            for it in range(200000):
                if total == 0: return lab
                if time.time() - t0 >= budget: break
                conf = [v for v in range(n) if costs[v] > 0]
                if not conf: return lab
                v = rng.choice(conf)
                bestc = 10**9; bl = []
                for a in range(49):
                    c = vcost(v, a)
                    if c < bestc: bestc = c; bl = [a]
                    elif c == bestc: bl.append(a)
                a = rng.choice(bl)
                if a != lab[v]:
                    old = lab[v]; oc = costs[v]
                    for w in adj[v]:
                        if bad[lab[w]][old]: costs[w] -= 1
                        if bad[lab[w]][a]: costs[w] += 1
                    lab[v] = a; costs[v] = bestc; total += bestc - oc
        return None
    def backtrack(adj, budget, rng):
        n = len(adj); t0 = time.time()
        dom0 = [fullmask] * n; dom0[0] = 1
        def propagate(dom, changed):
            stack = list(changed)
            while stack:
                v = stack.pop(); allowed = 0; t = dom[v]
                while t:
                    low = t & -t; a = low.bit_length() - 1; allowed |= amask[a]; t ^= low
                for w in adj[v]:
                    nd = dom[w] & allowed
                    if nd != dom[w]:
                        if nd == 0: return False
                        dom[w] = nd; stack.append(w)
            return True
        if not propagate(dom0, [0]): return None
        def rec(dom):
            if time.time() - t0 > budget: return None
            un = [v for v in range(n) if dom[v].bit_count() > 1]
            if not un: return [(d & -d).bit_length() - 1 for d in dom]
            v = min(un, key=lambda v: (dom[v].bit_count(), -len(adj[v])))
            bits = dom[v]; vals = []
            while bits:
                low = bits & -bits; vals.append(low.bit_length() - 1); bits ^= low
            rng.shuffle(vals)
            for a in vals:
                nd = dom[:]; nd[v] = 1 << a
                if propagate(nd, [v]):
                    res = rec(nd)
                    if res is not None: return res
                if time.time() - t0 > budget: return None
            return None
        return rec(dom0)
    rng = random.Random(555)
    budget_local = float(os.environ.get("LOCAL_PER", "2.0"))
    budget_bt = float(os.environ.get("BT_PER", "1.2"))
    results = []; found = None
    for ri, rep in enumerate(reps):
        adj = build_graph(rep)
        t0 = time.time()
        lab = min_conflicts(adj, budget_local, rng)
        meth = "min-conflicts"
        if lab is None:
            lab = backtrack(adj, budget_bt, rng)
            meth = "backtrack"
        dt = time.time() - t0
        results.append({"rep_index": ri, "edges": ecount(rep), "found": lab is not None,
                        "method": meth if lab is not None else "none", "time_s": round(dt, 2)})
        print("rep", ri, "edges", ecount(rep), "found", lab is not None,
              "time", round(dt, 2), rep, flush=True)
        if lab is not None:
            found = (rep, lab); break
    report = {"num_orbits": len(reps), "results": results, "found": found is not None}
    if found is not None:
        support, lab = found
        pts = [(verts[support[i]], verts[lab[i]]) for i in range(len(support))]
        ok = True
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                d1 = ((pts[i][0][0] - pts[j][0][0]) % 7, (pts[i][0][1] - pts[j][0][1]) % 7)
                d2 = ((pts[i][1][0] - pts[j][1][0]) % 7, (pts[i][1][1] - pts[j][1][1]) % 7)
                if d1 in T and d2 in T: ok = False; break
            if not ok: break
        idxpts = [idx[a] * 49 + idx[b] for a, b in pts]
        report.update({"found_size": len(pts), "verified_independent": ok,
                       "points": [[list(a), list(b)] for a, b in pts],
                       "indices_Q2": idxpts})
        # lift to C7^6 and verify
        Hvec = [tuple((t * x) % 7 for x in B) for t in range(7)]
        code = set()
        for a, b in idxpts:
            u, v = divmod(a, 49)
            ra = (0, verts[u][0], verts[u][1]); rb = (0, verts[v][0], verts[v][1])
            for ha in Hvec:
                wa = tuple((ra[k] + ha[k]) % 7 for k in range(3))
                for hb in Hvec:
                    wb = tuple((rb[k] + hb[k]) % 7 for k in range(3))
                    code.add(wa + wb)
        cl = list(code); ok_lift = True
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                if all(((cl[i][k] - cl[j][k]) % 7) in (0, 1, 6) for k in range(6)):
                    ok_lift = False; break
            if not ok_lift: break
        report["lifted_code_size"] = len(cl); report["lifted_verified"] = ok_lift
        with open(os.path.join(OUT, "q2_22_witness_extra.json"), "w") as f: json.dump(report, f, indent=2)
        with open(os.path.join(OUT, "q2_22_witness.txt"), "w") as f:
            for k in idxpts: f.write(f"{k}\n")
        print("FOUND 22-set verified", ok, "lifted", len(cl), ok_lift, flush=True)
    with open(os.path.join(OUT, "lift_extra22.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("done", {k: v for k, v in report.items() if k not in ("points", "indices_Q2")}, flush=True)
if __name__ == "__main__":
    main()
