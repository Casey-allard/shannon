#!/usr/bin/env python3
"""Phase-13 strong bitset ILS/tabu search for independent sets in six 343-vertex
quotient graphs Q_H (H reps: (1,1,1,3),(1,1,1,2),(0,1,2,3),(1,1,2,2),(0,1,1,2),(0,1,1,3)).
Target >=15 (where 14 known) and 16.  Exact pairwise verification; lifts to C7^4.
Also time-limited exact maximum-clique branch-and-bound on complement(Q_H).
"""
import importlib.util, itertools, json, math, os, random, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "outputs")
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", ".."))
M4 = os.path.join(ROOT, "runs/phase12/pod_l_lower/members/c7-l-w5/scripts/m4_search.py")
spec = importlib.util.spec_from_file_location("m4", M4); m4 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m4)
REPS = [(1,1,1,3), (1,1,1,2), (0,1,2,3), (1,1,2,2), (0,1,1,2), (0,1,1,3)]

def search_graph(H, budget, seed):
    verts, idx, S, adj = m4.build_graph(H)
    FULL = (1 << 343) - 1
    rng = random.Random(seed)
    def bits(ch):
        m = 0
        for v in ch: m |= 1 << v
        return m
    def indep(ch):
        return all((adj[a] >> b) & 1 == 0 for i, a in enumerate(ch) for b in ch[i + 1:])
    def improve(ch):
        cm = bits(ch); improved = True
        while improved:
            improved = False
            for u in list(ch):
                other = cm ^ (1 << u); cover = 0
                for w in ch:
                    if w != u: cover |= adj[w]
                allowed = FULL & ~(other | cover) & ~(1 << u)
                a = allowed
                while a:
                    low = a & -a; v = low.bit_length() - 1
                    cand = allowed & ~adj[v] & ~low
                    if cand:
                        w2 = (cand & -cand).bit_length() - 1
                        ch = [x for x in ch if x != u] + [v, w2]
                        cm = (cm ^ (1 << u)) | (1 << v) | (1 << w2)
                        improved = True; break
                    a ^= low
                if improved: break
        return ch
    def greedy(order):
        cm = 0; ch = []
        for v in order:
            if adj[v] & cm == 0:
                cm |= 1 << v; ch.append(v)
        return ch
    best = []
    t0 = time.time()
    # many random greedy seeds
    for tr in range(120):
        order = list(range(343)); rng.shuffle(order)
        ch = improve(greedy(order))
        if len(ch) > len(best): best = ch[:]
    def two_to_three(ch):
        cm = bits(ch)
        for i in range(len(ch)):
            for j in range(i + 1, len(ch)):
                u, v = ch[i], ch[j]
                other = cm ^ (1 << u) ^ (1 << v); cover = 0
                for w in ch:
                    if w != u and w != v: cover |= adj[w]
                allowed = FULL & ~(other | cover) & ~(1 << u) & ~(1 << v)
                a = allowed
                while a:
                    low = a & -a; x = low.bit_length() - 1
                    rest = allowed & ~adj[x] & ~low
                    b = rest
                    while b:
                        low2 = b & -b; y = low2.bit_length() - 1
                        cand = rest & ~adj[y] & ~low2
                        if cand:
                            z = (cand & -cand).bit_length() - 1
                            return [w for w in ch if w != u and w != v] + [x, y, z]
                        b ^= low2
                    a ^= low
        return None
    while time.time() - t0 < budget:
        ch = best[:]
        cm = bits(ch)
        if rng.random() < 0.45:
            u = rng.choice(ch); other = cm ^ (1 << u); cover = 0
            for w in ch:
                if w != u: cover |= adj[w]
            allowed = FULL & ~(other | cover) & ~(1 << u)
            cands = []
            a = allowed
            while a:
                low = a & -a; cands.append(low.bit_length() - 1); a ^= low
            if not cands: continue
            ch = [x for x in ch if x != u] + [rng.choice(cands)]
            cm = bits(ch)
        else:
            r = rng.choice([1, 2, 3, 4, 5, 6, 7, 8])
            rem = set(rng.sample(range(len(ch)), min(r, len(ch))))
            ch = [ch[i] for i in range(len(ch)) if i not in rem]
            cm = bits(ch)
        cover = cm
        for w in ch: cover |= adj[w]
        allowed = FULL & ~cover
        cands = []
        a = allowed
        while a:
            low = a & -a; cands.append(low.bit_length() - 1); a ^= low
        rng.shuffle(cands)
        for v in cands:
            if adj[v] & cm == 0:
                cm |= 1 << v; ch.append(v)
        if len(ch) >= len(best) - 1:
            ch = improve(ch)
        if len(ch) > len(best):
            best = ch[:]
            # try 2->3 on new best
            n3 = two_to_three(best)
            if n3 is not None and indep(n3):
                best = improve(n3)
    # final 2->3 attempts
    for _ in range(20):
        n3 = two_to_three(best)
        if n3 is None or not indep(n3): break
        best = improve(n3)
    return best, verts, idx, S, adj

def max_clique_bb(adj, N, budget):
    """Time-limited exact maximum clique on complement (max independent in Q)
    using bitset greedy-coloring branch-and-bound."""
    # comp adjacency bitsets
    full = (1 << N) - 1
    comp = [(full ^ adj[i] ^ (1 << i)) & full for i in range(N)]
    t0 = time.time(); best = [0]; best_set = [[]]; nodes = [0]; timed = [False]
    def color_sort(P):
        # greedy sequential coloring of subgraph P; returns vertices ordered by colors and bounds
        order = []; bounds = []; color = 0
        rem = P
        while rem:
            color += 1
            avail = rem
            q = 0
            while avail:
                # choose vertex with max degree in avail? simple lowest bit
                low = avail & -avail; v = low.bit_length() - 1
                order.append(v); bounds.append(color)
                rem &= ~low
                # remove v and its neighbors from this color class (independent in comp? we need coloring where adjacent comp vertices differ: color class independent? Here use standard clique coloring on G=comp: color classes are independent in comp = cliques in Q? Actually greedy coloring of complement graph for clique bound uses proper coloring: color vertices so adjacent in comp get different colors; color bound = #colors. Simple greedy independent sets in comp = cliques? Let's use standard: in complement (candidate graph), color classes are independent in complement => no two adjacent in complement => vertices can't both be in clique in complement, so each color contributes <=1 to clique; yes partition into cliques of original Q / independent sets in comp.)
                avail &= ~(low | comp[v])
        return order, bounds
    def expand(P, R):
        nodes[0] += 1
        if time.time() - t0 > budget:
            timed[0] = True; return
        if P == 0:
            if len(R) > best[0]:
                best[0] = len(R); best_set[0] = R[:]
            return
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            v = order[idx]; bound = bounds[idx]
            if len(R) + bound <= best[0]:
                return
            low = 1 << v
            expand(P & comp[v], R + [v])
            if timed[0]: return
            P &= ~low
    # seed with greedy clique in comp = independent set in Q
    rng = random.Random(1)
    for _ in range(50):
        order = list(range(N)); rng.shuffle(order)
        cl = []
        for v in order:
            if all((comp[v] >> u) & 1 for u in cl): cl.append(v)
        if len(cl) > best[0]: best[0] = len(cl); best_set[0] = cl
    expand(full, [])
    return best[0], best_set[0], nodes[0], timed[0], round(time.time() - t0, 2)

def main():
    os.makedirs(OUT, exist_ok=True)
    per_budget = float(os.environ.get("PER_BUDGET", "8"))
    bb_budget = float(os.environ.get("BB_BUDGET", "3"))
    report = {"per_budget": per_budget, "bb_budget": bb_budget, "graphs": []}
    for gi, H in enumerate(REPS):
        t0 = time.time()
        best, verts, idx, S, adj = search_graph(H, per_budget, 2000 + gi)
        m = len(best)
        pts = [list(verts[i]) for i in best]
        ok = all((adj[best[i]] >> best[j]) & 1 == 0 for i in range(m) for j in range(i + 1, m))
        # lift
        size, ok_lift, cl = m4.lift_verify(H, pts)
        # B&B upper
        ub, bset, nodes, timed, bbtime = max_clique_bb(adj, 343, bb_budget)
        rec = {"H": list(H), "S_size": len(S), "best_size": m, "verified_independent": ok,
               "witness_Z7_3": pts, "lifted_code_size": size, "lifted_verified": ok_lift,
               "lift_rate": (7 * m) ** 0.25,
               "bb_lower": ub, "bb_nodes": nodes, "bb_timed_out": timed, "bb_time": bbtime,
               "search_time": round(time.time() - t0, 1)}
        report["graphs"].append(rec)
        print("H", H, "best", m, "verified", ok, "lift", size, ok_lift,
              "rate", round((7*m)**0.25, 9), "B&B lower", ub, "timed", timed, flush=True)
        with open(os.path.join(OUT, f"p13_witness_{gi}.json"), "w") as f:
            json.dump(rec, f, indent=2)
        if m >= 15:
            with open(os.path.join(OUT, f"p13_m15_{gi}.json"), "w") as f:
                json.dump(rec, f, indent=2)
        if m >= 16:
            with open(os.path.join(OUT, "p13_witness_best.json"), "w") as f:
                json.dump(rec, f, indent=2)
    with open(os.path.join(OUT, "p13_search.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote p13_search.json", flush=True)
if __name__ == "__main__":
    main()
