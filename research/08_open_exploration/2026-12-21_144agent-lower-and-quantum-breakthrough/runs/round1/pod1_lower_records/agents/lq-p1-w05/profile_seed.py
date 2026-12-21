"""Profile the d=5 M=367 seed by 1D fibers and 2D slices.

Reads seeds/d5_M367.txt (read-only), verifies zero conflicts, and writes
profile.json + profile.txt in the agent directory.
"""
import json
import os
import sys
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
    d = abs(a - b) % 7
    return min(d, 7 - d)


def conflicts(p, q):
    return all(cdist(a, b) <= 1 for a, b in zip(p, q))


def verify(pts):
    n = len(pts)
    assert len(set(pts)) == n, "duplicate points"
    for i in range(n):
        for j in range(i + 1, n):
            if conflicts(pts[i], pts[j]):
                return False, (i, j, pts[i], pts[j])
    return True, None


def fiber_hist(pts, coord):
    c = Counter(p[coord] for p in pts)
    return [c.get(v, 0) for v in range(7)]


def slice_hist(pts, c1, c2):
    c = Counter((p[c1], p[c2]) for p in pts)
    return [[c.get((a, b), 0) for b in range(7)] for a in range(7)]


def main():
    pts = parse_seed(SEED)
    ok, bad = verify(pts)
    out = {"source": SEED, "M": len(pts), "zero_conflict": ok, "bad_pair": bad}
    if not ok:
        print("SEED HAS CONFLICT", bad)
        sys.exit(1)

    # 1D fiber occupancy over all 5 coordinates
    out["fiber_hist_by_coord"] = {}
    for c in range(5):
        h = fiber_hist(pts, c)
        out["fiber_hist_by_coord"][str(c)] = {
            "hist": h,
            "min": min(h), "max": max(h),
            "empty": [v for v in range(7) if h[v] == 0],
            "low_occ_0_1": [v for v in range(7) if h[v] <= 1],
        }

    # 2D slice occupancy over all 10 coordinate pairs
    out["slice_hist_by_pair"] = {}
    for c1 in range(5):
        for c2 in range(c1 + 1, 5):
            sh = slice_hist(pts, c1, c2)
            flat = [sh[a][b] for a in range(7) for b in range(7)]
            out["slice_hist_by_pair"][f"{c1}{c2}"] = {
                "hist": sh,
                "min": min(flat), "max": max(flat),
                "mean": sum(flat) / 49.0,
                "empty": [[a, b] for a in range(7) for b in range(7) if sh[a][b] == 0],
                "count_le1": sum(1 for x in flat if x <= 1),
                "count_le2": sum(1 for x in flat if x <= 2),
            }

    # Covered / uncovered points in Z7^5: a point x is "covered" if it conflicts
    # with at least one seed point (i.e., x cannot be added directly).
    # Uncovered => can be added to the seed directly.
    # We compute coverage via the {0,+-1}^5 neighborhood.
    covered = set()
    for p in pts:
        for d0 in (-1, 0, 1):
            for d1 in (-1, 0, 1):
                for d2 in (-1, 0, 1):
                    for d3 in (-1, 0, 1):
                        for d4 in (-1, 0, 1):
                            covered.add(((p[0] + d0) % 7, (p[1] + d1) % 7,
                                         (p[2] + d2) % 7, (p[3] + d3) % 7,
                                         (p[4] + d4) % 7))
    total = 7 ** 5
    uncovered = total - len(covered)
    out["coverage"] = {
        "total_vertices": total,
        "covered_vertices": len(covered),
        "uncovered_vertices": uncovered,
        "covered_fraction": len(covered) / total,
        "avg_ball_overlap": len(pts) * 243 / total,
    }

    # Occupancy of the seed inside each 1D fiber w.r.t. each coord:
    # For each coordinate c and value v, how many points of the seed lie in
    # that fiber; also classify the fiber as "P4-like" by induced conflict graph
    # among the remaining 4 coordinates.
    # Also: per 2D slice fixed (c1,c2) value, the induced set in Z7^3.
    # Check whether seed points with fixed first coordinate look like P4 tails.
    # Pairwise difference histogram (for structure).
    diffh = Counter()
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            diffh[tuple(sorted((pts[i][k] - pts[j][k]) % 7 for k in range(5)))] += 1

    with open(os.path.join(HERE, "profile.json"), "w") as f:
        json.dump(out, f, indent=1)

    with open(os.path.join(HERE, "output_profile.txt"), "w") as f:
        f.write(f"seed M={len(pts)} zero_conflict={ok}\n")
        f.write("1D fiber histograms (coord: hist | min max empty low<=1):\n")
        for c in range(5):
            e = out["fiber_hist_by_coord"][str(c)]
            f.write(f"  c{c}: {e['hist']}  min={e['min']} max={e['max']} empty={e['empty']} low={e['low_occ_0_1']}\n")
        f.write("2D slice histograms:\n")
        for key, e in out["slice_hist_by_pair"].items():
            f.write(f"  pair {key}: min={e['min']} max={e['max']} mean={e['mean']:.2f} empty={len(e['empty'])} le1={e['count_le1']} le2={e['count_le2']}\n")
            for a in range(7):
                f.write("    " + " ".join(f"{e['hist'][a][b]:2d}" for b in range(7)) + "\n")
        cov = out["coverage"]
        f.write(f"coverage: {cov['covered_vertices']}/{cov['total_vertices']} covered, "
                f"{cov['uncovered_vertices']} uncovered, avg ball overlap {cov['avg_ball_overlap']:.3f}\n")
    print("profile written; zero_conflict", ok, "uncovered", uncovered)
    for c in range(5):
        e = out["fiber_hist_by_coord"][str(c)]
        print("c", c, e["hist"], "empty", e["empty"], "low", e["low_occ_0_1"])
    print("coverage", cov)


if __name__ == "__main__":
    main()
