"""Generalized exact release probe for any d=5 witness file.

Usage: python release_probe.py <witness.txt|json> <tag>
For txt: lines of 5 integers (blank/# ignored).
For json: {"vertices": [[...],...]}.
Computes coverage stats, 1-out/2-in, 2-out/3-in counts, exact alpha for all
2D-slice and 1D-fiber cavities, and writes release_<tag>.json.
"""
import json, os, sys, time
from collections import Counter, defaultdict
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("er", os.path.join(HERE, "exact_release.py"))
er = importlib.util.module_from_spec(spec)
spec.loader.exec_module(er)


def load_points(path):
    if path.endswith(".json"):
        with open(path) as f:
            j = json.load(f)
        return [tuple(x) for x in j["vertices"]]
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append(tuple(int(t) for t in s.split()))
    return pts


def cdist(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)


def conflicts(p, q):
    return all(cdist(a, b) <= 1 for a, b in zip(p, q))


def vid_to_pt(idx, d=5):
    out = []
    for _ in range(d):
        out.append(idx % 7)
        idx //= 7
    return tuple(reversed(out))


def main():
    path, tag = sys.argv[1], sys.argv[2]
    pts = load_points(path)
    n = len(pts)
    # verify zero-conflict
    for i in range(n):
        for j in range(i + 1, n):
            assert not conflicts(pts[i], pts[j]), ("conflict", i, j)
    V = 7 ** 5
    cov = [[] for _ in range(V)]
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
                            cov[((((a0 * 7 + a1) * 7 + a2) * 7 + a3) * 7 + a4)].append(i)
    cs = Counter(len(c) for c in cov)
    groups = defaultdict(list)
    for idx, c in enumerate(cov):
        if c:
            groups[tuple(c)].append(idx)
    out = {"file": path, "M": n, "coverage_size_hist": sorted(cs.items()),
           "uncovered": cs.get(0, 0)}
    # private sets & 1-out/2-in
    one = 0
    for i in range(n):
        P = groups.get((i,), [])
        if len(P) >= 2:
            a, ch, timed = er.make_mis_solver([vid_to_pt(x) for x in P], time_limit=5.0)
            if a >= 2:
                one += 1
    out["one_out_two_in_improving_points"] = one
    two = 0
    pairs_cav3 = 0
    for i in range(n):
        Gi = groups.get((i,), [])
        for j in range(i + 1, n):
            cav = Gi + groups.get((j,), []) + groups.get((i, j), [])
            if len(cav) < 3:
                continue
            pairs_cav3 += 1
            a, ch, timed = er.make_mis_solver([vid_to_pt(x) for x in cav], time_limit=2.0)
            if a >= 3:
                two += 1
    out["pairs_cavity_ge3"] = pairs_cav3
    out["two_out_three_in_improving_pairs"] = two

    def C_of_R(R):
        Rset = set(R)
        res = []
        for idx, c in enumerate(cov):
            if c and all(i in Rset for i in c):
                res.append(idx)
        return res

    slices = []
    for c1 in range(5):
        for c2 in range(c1 + 1, 5):
            for a1 in range(7):
                for a2 in range(7):
                    R = [i for i in range(n) if pts[i][c1] == a1 and pts[i][c2] == a2]
                    if not R:
                        continue
                    cav = C_of_R(R)
                    av, ch, timed = er.make_mis_solver([vid_to_pt(x) for x in cav], time_limit=10.0)
                    slices.append({"pair": [c1, c2], "val": [a1, a2], "removed": len(R),
                                   "cavity": len(cav), "alpha": av, "gain": av - len(R), "timed": timed})
    out["slice_gain_hist"] = sorted(Counter(s["gain"] for s in slices).items())
    out["slice_timed"] = sum(s["timed"] for s in slices)
    out["slice_max_gain"] = max(s["gain"] for s in slices)
    out["slice_improving"] = [s for s in slices if s["gain"] > 0]
    fibers = []
    for c in range(5):
        for v in range(7):
            R = [i for i in range(n) if pts[i][c] == v]
            cav = C_of_R(R)
            t0 = time.time()
            av, ch, timed = er.make_mis_solver([vid_to_pt(x) for x in cav], time_limit=20.0)
            fibers.append({"coord": c, "value": v, "removed": len(R), "cavity": len(cav),
                           "alpha": av, "gain": av - len(R), "timed": timed, "time": time.time() - t0})
    out["fibers"] = fibers
    out["fiber_max_gain"] = max(f["gain"] for f in fibers)
    out["fiber_timed"] = sum(f["timed"] for f in fibers)
    out["fiber_gain_hist"] = sorted(Counter(f["gain"] for f in fibers).items())
    with open(os.path.join(HERE, f"release_{tag}.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(tag, "M", n, "covhist", out["coverage_size_hist"], "uncovered", out["uncovered"])
    print("1out2in", one, "2out3in", two, "pairs_cav>=3", pairs_cav3)
    print("slices gain hist", out["slice_gain_hist"], "max", out["slice_max_gain"], "timed", out["slice_timed"])
    print("fibers gain hist", out["fiber_gain_hist"], "max", out["fiber_max_gain"], "timed", out["fiber_timed"])


if __name__ == "__main__":
    main()
