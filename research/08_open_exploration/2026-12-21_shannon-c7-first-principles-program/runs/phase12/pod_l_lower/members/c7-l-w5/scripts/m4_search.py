#!/usr/bin/env python3
"""Independent-set search in the five m=4 theta-tight quotient graphs Q_H.

H ranges over five independent-line orbit reps in F7^4 with
theta(Q_H)=theta(C7)^4/7=17.307456172184565:
  (1,1,1,3) |S|78, (1,1,2,3) |S|80, (0,1,2,3) |S|80, (1,1,2,2) |S|76, (1,1,1,2) |S|72.
Q_H = Cay(Z7^3, S_H), S_H = image of D4\\{0} under Z7^4 -> Z7^4/H.
Bitset greedy/ILS/tabu: random greedy, (1->2)-swap improvement, plateau
1-swaps, ruin-and-recreate.  Any independent set of size m in Q_H lifts to a
7m-word code in C7^4 (cosets of H); verify both exactly.
Outputs: outputs/m4_search.json, witness files.
"""
import itertools, json, os, random, time
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "outputs")
TH = 7 * __import__('math').cos(__import__('math').pi / 7) / (1 + __import__('math').cos(__import__('math').pi / 7))
D4 = [v for v in itertools.product((6, 0, 1), repeat=4) if any(x != 0 for x in v)]
REPS = [(1,1,1,3), (1,1,2,3), (0,1,2,3), (1,1,2,2), (1,1,1,2)]

def reduceH(x, H):
    p = next(i for i, z in enumerate(H) if z != 0)
    inv = pow(H[p], -1, 7)
    t = (x[p] * inv) % 7
    y = [(x[i] - t * H[i]) % 7 for i in range(4)]
    nonp = [i for i in range(4) if i != p]
    return tuple(y[i] for i in nonp)

def build_graph(H):
    verts = list(itertools.product(range(7), repeat=3))
    idx = {v: i for i, v in enumerate(verts)}
    S = sorted(set(reduceH(x, H) for x in D4))
    adj = [0] * 343
    for i, v in enumerate(verts):
        mask = 0
        for s in S:
            w = ((v[0] + s[0]) % 7, (v[1] + s[1]) % 7, (v[2] + s[2]) % 7)
            j = idx[w]
            if j != i:
                mask |= 1 << j
        adj[i] = mask
    return verts, idx, S, adj

def search(H, budget, seed):
    verts, idx, S, adj = build_graph(H)
    FULL = (1 << 343) - 1
    rng = random.Random(seed)
    def bits(ch):
        m = 0
        for v in ch: m |= 1 << v
        return m
    def is_indep(ch):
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
    best = []
    t0 = time.time()
    # random greedy seeds
    for tr in range(30):
        order = list(range(343)); rng.shuffle(order)
        cm = 0; ch = []
        for v in order:
            if adj[v] & cm == 0:
                cm |= 1 << v; ch.append(v)
        ch = improve(ch)
        if len(ch) > len(best):
            best = ch[:]
    # ILS: plateau + ruin
    while time.time() - t0 < budget:
        ch = best[:]
        cm = bits(ch)
        if rng.random() < 0.5:
            u = rng.choice(ch)
            other = cm ^ (1 << u); cover = 0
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
            r = rng.choice([1, 2, 3, 4, 5, 6])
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
    ok = is_indep(best)
    pts = [list(verts[i]) for i in best]
    return best, pts, ok, S

def lift_verify(H, pts):
    Hvec = list(itertools.product((6,0,1), repeat=4))
    # coset elements of H: k*H
    Hsub = [tuple((k * x) % 7 for x in H) for k in range(7)]
    # canonical rep for each point p in Z7^3 -> embed (0,p interleaved at nonpivot) ; easier reduce p as (0,..)
    p = next(i for i, z in enumerate(H) if z != 0)
    nonp = [i for i in range(4) if i != p]
    code = set()
    for q in pts:
        rep = [0] * 4
        for k, c in enumerate(nonp): rep[c] = q[k]
        for h in Hsub:
            code.add(tuple((rep[i] + h[i]) % 7 for i in range(4)))
    cl = list(code)
    ok = True
    for i in range(len(cl)):
        for j in range(i + 1, len(cl)):
            if all(((cl[i][k] - cl[j][k]) % 7) in (0, 1, 6) for k in range(4)):
                ok = False; break
        if not ok: break
    return len(cl), ok, cl

def main():
    os.makedirs(OUT, exist_ok=True)
    budget = float(os.environ.get("PER_BUDGET", "6"))
    report = {"theta_QH": TH ** 4 / 7, "per_budget": budget, "graphs": []}
    for gi, H in enumerate(REPS):
        t0 = time.time()
        best, pts, ok, S = search(H, budget, 1000 + gi)
        m = len(best)
        size, ok_lift, cl = lift_verify(H, pts)
        rate = (7 * m) ** 0.25 if m else 0
        rec = {"H": list(H), "S_size": len(S), "best_size": m,
               "verified_independent": ok, "witness_Z7_3": pts,
               "lifted_code_size": size, "lifted_verified": ok_lift,
               "lift_rate": rate, "theta_QH": TH ** 4 / 7}
        report["graphs"].append(rec)
        print("H", H, "|S|", len(S), "best", m, "verified", ok,
              "lift", size, ok_lift, "rate", round(rate, 9), flush=True)
        with open(os.path.join(OUT, f"m4_witness_{gi}.json"), "w") as f:
            json.dump(rec, f, indent=2)
        if m >= 15:
            print("FOUND >=15 for H", H, "size", m, flush=True)
            with open(os.path.join(OUT, "m4_witness_best.json"), "w") as f:
                json.dump(rec, f, indent=2)
    with open(os.path.join(OUT, "m4_search.json"), "w") as f:
        json.dump(report, f, indent=2)
    print("wrote m4_search.json")

if __name__ == "__main__":
    main()
