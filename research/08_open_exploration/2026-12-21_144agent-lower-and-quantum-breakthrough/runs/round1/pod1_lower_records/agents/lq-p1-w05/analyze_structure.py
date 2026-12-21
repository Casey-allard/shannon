"""Structural analysis of the d=5 M=367 seed: symmetries, difference
autocorrelation, induced structure per 1D fiber / 2D slice, and P4-tail scan."""
import json, os, sys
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


def main():
    pts = parse_seed(SEED)
    S = set(pts)
    n = len(pts)
    out = {}
    # translation stabilizers: t with S+t = S
    trans = []
    for t in [(a, b, c, d, e) for a in range(7) for b in range(7) for c in range(7)
              for d in range(7) for e in range(7)]:
        if all(((p[0] + t[0]) % 7, (p[1] + t[1]) % 7, (p[2] + t[2]) % 7,
                (p[3] + t[3]) % 7, (p[4] + t[4]) % 7) in S for p in pts[:20]):
            if all(((p[0] + t[0]) % 7, (p[1] + t[1]) % 7, (p[2] + t[2]) % 7,
                    (p[3] + t[3]) % 7, (p[4] + t[4]) % 7) in S for p in pts):
                trans.append(t)
    out["translation_stabilizers"] = trans

    # coordinate permutations preserving S
    import itertools
    perm_stab = []
    for perm in itertools.permutations(range(5)):
        if all(tuple(p[i] for i in perm) in S for p in pts):
            perm_stab.append(perm)
    out["coordinate_perm_stabilizers"] = perm_stab

    # affine sign symmetries: coordinate-wise x -> a*x+b mod 7? just negations
    neg_stab = []
    for signs in itertools.product([1, -1], repeat=5):
        if all(tuple((signs[i] * p[i]) % 7 for i in range(5)) in S for p in pts):
            neg_stab.append(signs)
    out["sign_stabilizers"] = neg_stab

    # difference autocorrelation: count ordered differences
    diff_counts = Counter()
    for i in range(n):
        for j in range(n):
            if i != j:
                d = tuple((pts[i][k] - pts[j][k]) % 7 for k in range(5))
                diff_counts[d] += 1
    # non-conflicting difference types: at least one coordinate in {2,3,4,5}
    top = diff_counts.most_common(30)
    out["top_differences"] = top
    # For each non-conflicting difference d (canonical under negation),
    # count pairs. If seed is a lattice-like "Delsarte" set, counts uniform.
    vals = sorted(diff_counts.values())
    out["diff_value_stats"] = {
        "distinct_diffs": len(diff_counts),
        "min": vals[0], "max": vals[-1],
        "mean": sum(vals) / len(vals),
    }
    # "neighbor" distribution: for each point how many seed points at max-dist 1
    # vs at some coordinate dist 2/3. Here every other point is non-conflicting.
    # Look for points whose difference vector has a coordinate pattern {0,1}
    # in many coordinates (i.e. "P4-tail" closeness): histogram of number of
    # coordinates at cyclic dist 1 and >=2.
    pat = Counter()
    for i in range(n):
        for j in range(i + 1, n):
            dif = [cdist(pts[i][k], pts[j][k]) for k in range(5)]
            pat[(tuple(sorted(dif)))] += 1
    out["pair_distance_patterns"] = [([list(k), v]) for k, v in pat.most_common()]

    # induced structure within each 1D fiber: for coordinate c and value v,
    # the points in that fiber, projected to remaining 4 coords. Conflict
    # relation in original = conflict in remaining coords (since coord c is equal).
    fiber_stats = {}
    for c in range(5):
        others = [k for k in range(5) if k != c]
        fst = {}
        for v in range(7):
            sub = [p for p in pts if p[c] == v]
            proj = [tuple(p[k] for k in others) for p in sub]
            # max independent subset in 4D? just count: any two share coord c
            # so must differ >=2 in another coord.
            # find "isolated-in-quotient" etc. Here just recompute conflict.
            conf_edges = 0
            for i in range(len(proj)):
                for j in range(i + 1, len(proj)):
                    if all(cdist(proj[i][k], proj[j][k]) <= 1 for k in range(4)):
                        conf_edges += 1
            fst[v] = {"size": len(sub), "conflict_edges": conf_edges}
        fiber_stats[str(c)] = fst
    out["fiber_structure"] = fiber_stats

    # 2D slice induced sets: sizes and conflict-free property in the slice
    slice_stats = {}
    for c1 in range(5):
        for c2 in range(c1 + 1, 5):
            others = [k for k in range(5) if k not in (c1, c2)]
            hist = [[0] * 7 for _ in range(7)]
            for p in pts:
                hist[p[c1]][p[c2]] += 1
            slice_stats[f"{c1}{c2}"] = hist
    out["slice_sizes"] = slice_stats

    # For the "P4-tail" hypothesis: check whether fixing first 3 coordinates
    # (triple) gives fibers with small "tail" sets in last 2 coordinates.
    triple_stats = {}
    for c1, c2, c3 in [(0, 1, 2), (0, 1, 3), (1, 2, 3), (2, 3, 4)]:
        cnt = Counter((p[c1], p[c2], p[c3]) for p in pts)
        vals = list(cnt.values())
        triple_stats[f"{c1}{c2}{c3}"] = {
            "distinct_triples": len(cnt), "min": min(vals), "max": max(vals),
            "hist": sorted(Counter(vals).items()),
        }
    out["triple_stats"] = triple_stats

    # For each 4D "line" fixing 4 coordinates (1D line along remaining coord):
    # seed intersection size distribution.
    line_stats = {}
    for c in range(5):
        others = [k for k in range(5) if k != c]
        cnt = Counter(tuple(p[k] for k in others) for p in pts)
        h = Counter(cnt.values())
        line_stats[str(c)] = {"distinct_lines": len(cnt),
                              "size_hist": sorted(h.items())}
    out["line_stats"] = line_stats

    with open(os.path.join(HERE, "structure.json"), "w") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(HERE, "output_structure.txt"), "w") as f:
        f.write("translation stabilizers: %s\n" % trans)
        f.write("coordinate perm stabilizers: %s\n" % perm_stab)
        f.write("sign stabilizers: %s\n" % neg_stab)
        f.write("diff stats: %s\n" % out["diff_value_stats"])
        f.write("top differences: %s\n" % top[:20])
        f.write("pair distance patterns: %s\n" % out["pair_distance_patterns"])
        f.write("fiber structure:\n")
        for c in range(5):
            f.write(f"  c{c}: {fiber_stats[str(c)]}\n")
        f.write("line stats:\n")
        for c in range(5):
            f.write(f"  c{c}: {line_stats[str(c)]}\n")
        f.write("triple stats:\n")
        for k, v in triple_stats.items():
            f.write(f"  {k}: {v}\n")
    print("done")


if __name__ == "__main__":
    main()
