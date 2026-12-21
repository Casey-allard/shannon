"""Exact fiber-release / slice-release repacking around the d=5 M=367 seed.

For every removed set R (single seed points, 1D fibers, 2D slices, pairs), the
candidate cavity is C(R) = { x in Z_7^5 : every seed point conflicting with x
lies in R }.  Any independent set A in the induced conflict graph on C(R) gives
(S \\ R) union A; gain = |A| - |R|.  We compute alpha(C(R)) exactly by
bitset branch-and-bound (Tomita-style coloring bound), validated on random
small graphs by brute force.
"""
import json, os, sys, time, itertools, random
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEED = os.path.join(CAMPAIGN, "seeds", "d5_M367.txt")


def parse_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(t) for t in s.split()))
    return pts


def cdist(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def conflicts(p, q):
    return all(cdist(a, b) <= 1 for a, b in zip(p, q))


def vid_to_pt(idx):
    out = []
    for _ in range(5):
        out.append(idx % 7)
        idx //= 7
    return tuple(reversed(out))


def pt_to_vid(p):
    idx = 0
    for a in p:
        idx = idx * 7 + a
    return idx


def make_mis_solver(coords, time_limit=60.0):
    """Return (best_size, best_indices, timed_out). coords: list of points."""
    m = len(coords)
    # Maximum independent set in the conflict graph = maximum clique in the
    # compatibility (complement) graph.  adj[v] holds compatibility neighbors.
    adj = [0] * m
    for a in range(m):
        for b in range(a + 1, m):
            if not conflicts(coords[a], coords[b]):
                adj[a] |= 1 << b
                adj[b] |= 1 << a
    best = [0]
    best_set = [0]
    t0 = time.time()
    timed = [False]

    def color_sort(P):
        order = []
        colors = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored &= ~b
                avail &= ~b
                avail &= ~adj[v]
        return order, colors

    sys.setrecursionlimit(100000)

    def expand(P, size, chosen):
        if timed[0]:
            return
        if time.time() - t0 > time_limit:
            timed[0] = True
            return
        if not P:
            if size > best[0]:
                best[0] = size
                best_set[0] = chosen
            return
        order, colors = color_sort(P)
        for k in range(len(order) - 1, -1, -1):
            if size + colors[k] <= best[0]:
                return
            v = order[k]
            b = 1 << v
            newP = P & adj[v] & ~b
            if newP:
                expand(newP, size + 1, chosen | b)
            else:
                if size + 1 > best[0]:
                    best[0] = size + 1
                    best_set[0] = chosen | b
            P &= ~b
            if timed[0]:
                return

    expand((1 << m) - 1, 0, 0)
    chosen = [coords[i] for i in range(m) if (best_set[0] >> i) & 1]
    return best[0], chosen, timed[0]


def brute_mis(coords):
    m = len(coords)
    best = (0, [])
    for mask in range(1 << m):
        ok = True
        cs = [i for i in range(m) if (mask >> i) & 1]
        for a in range(len(cs)):
            for b in range(a + 1, len(cs)):
                if conflicts(coords[cs[a]], coords[cs[b]]):
                    ok = False
                    break
            if not ok:
                break
        if ok and len(cs) > best[0]:
            best = (len(cs), cs)
    return best[0]


def selftest():
    rng = random.Random(12345)
    for trial in range(30):
        m = rng.randint(1, 12)
        coords = [tuple(rng.randrange(7) for _ in range(5)) for _ in range(m)]
        a, _, _ = make_mis_solver(coords)
        b = brute_mis(coords)
        assert a == b, (trial, a, b, coords)
    print("selftest passed (30 random graphs, B&B == brute force)")


def main():
    selftest()
    pts = parse_seed(SEED)
    n = len(pts)
    V = 7 ** 5
    cov = [None] * V
    for i, p in enumerate(pts):
        for d0 in (-1, 0, 1):
            a0 = (p[0] + d0) % 7
            for d1 in (-1, 0, 1):
                a1 = (p[1] + d1) % 7
                for d2 in (-1, 0, 1):
                    a2 = (p[2] + d2) % 7
                    for d3 in (-1, 0, 1):
                        a3 = (p[3] + d3) % 7
                        for d4 in (-1, 0, 1):
                            a4 = (p[4] + d4) % 7
                            idx = ((((a0 * 7 + a1) * 7 + a2) * 7 + a3) * 7 + a4)
                            if cov[idx] is None:
                                cov[idx] = [i]
                            else:
                                cov[idx].append(i)
    assert all(c is not None for c in cov)
    groups = defaultdict(list)
    for idx, c in enumerate(cov):
        groups[tuple(c)].append(idx)

    def C_of_R(R):
        Rset = set(R)
        res = []
        # iterate over subsets of R present as coverage groups
        k = len(Rset)
        if k <= 16:
            Rl = list(Rset)
            for mask in range(1, 1 << k):
                sub = tuple(Rl[j] for j in range(k) if (mask >> j) & 1)
                if sub in groups:
                    # need exact tuple sorted; groups keys are sorted index tuples
                    key = tuple(sorted(sub))
                    res.extend(groups.get(key, []))
        else:
            for idx, c in enumerate(cov):
                if len(c) and all(i in Rset for i in c):
                    res.append(idx)
        return res

    out = {"selftest": True}

    # 1-out/2-in via private sets
    one = []
    for i in range(n):
        P = groups.get((i,), [])
        if len(P) >= 2:
            a, chosen, timed = make_mis_solver([vid_to_pt(x) for x in P])
            if a >= 2:
                one.append({"i": i, "removed": pts[i], "alpha_private": a,
                            "chosen": chosen})
    out["one_out_two_in_count"] = len(one)
    out["one_out_two_in"] = one
    print("1-out/2-in improving moves:", len(one))

    # 2-out/3-in: pairs with private groups
    two = []
    pairs_with_cav = 0
    for i in range(n):
        for j in range(i + 1, n):
            cav = groups.get((i,), []) + groups.get((j,), []) + groups.get((i, j), [])
            if len(cav) < 3:
                continue
            pairs_with_cav += 1
            a, chosen, timed = make_mis_solver([vid_to_pt(x) for x in cav], time_limit=2.0)
            if a >= 3:
                two.append({"pair": [i, j], "alpha": a, "chosen": chosen})
    out["pairs_with_cavity_ge3"] = pairs_with_cav
    out["two_out_three_in_count"] = len(two)
    out["two_out_three_in"] = two
    print("pairs with cavity>=3:", pairs_with_cav, "2-out/3-in improving:", len(two))

    # 2D slices
    slices = []
    for c1 in range(5):
        for c2 in range(c1 + 1, 5):
            for a1 in range(7):
                for a2 in range(7):
                    R = [i for i in range(n) if pts[i][c1] == a1 and pts[i][c2] == a2]
                    if not R:
                        continue
                    cav = C_of_R(R)
                    coords = [vid_to_pt(x) for x in cav]
                    av, chosen, timed = make_mis_solver(coords, time_limit=10.0)
                    rec = {"c1": c1, "c2": c2, "a1": a1, "a2": a2,
                           "removed": len(R), "cavity": len(cav),
                           "alpha": av, "gain": av - len(R), "timed_out": timed}
                    if av - len(R) > 0:
                        rec["witness"] = {
                            "remove": [list(pts[i]) for i in R],
                            "add": [list(x) for x in chosen],
                        }
                    slices.append(rec)
    out["slices"] = slices
    print("slice gain hist:", sorted(Counter(s["gain"] for s in slices).items()))
    print("slice timed_out count:", sum(1 for s in slices if s["timed_out"]))
    pos = [s for s in slices if s["gain"] > 0]
    print("improving slices:", len(pos), pos[:5])

    # 1D fibers
    fibers = []
    for c in range(5):
        for v in range(7):
            R = [i for i in range(n) if pts[i][c] == v]
            cav = C_of_R(R)
            coords = [vid_to_pt(x) for x in cav]
            t0 = time.time()
            av, chosen, timed = make_mis_solver(coords, time_limit=20.0)
            dt = time.time() - t0
            rec = {"coord": c, "value": v, "removed": len(R),
                   "cavity": len(cav), "alpha": av, "gain": av - len(R),
                   "timed_out": timed, "time": dt}
            if av - len(R) > 0 and not timed:
                rec["witness"] = {
                    "remove": [list(pts[i]) for i in R],
                    "add": [list(x) for x in chosen],
                }
            fibers.append(rec)
            print(f"fiber c{c}={v}: removed {len(R)}, cavity {len(cav)}, alpha {av}, gain {av-len(R)}, timed={timed}, {dt:.2f}s")
    out["fibers"] = fibers
    with open(os.path.join(HERE, "exact_release.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
