"""Scan linear forms a.x mod 7 on the d=5 seed (official + func witness):
find normals with small support (waveguide / sheared box directions)."""
import json, os, sys, itertools
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
SEEDS = [("official", os.path.join(CAMPAIGN, "seeds", "d5_M367.txt")),
         ("func", os.path.join(CAMPAIGN, "..", "..", "02_discovery_stages", "stage22", "cycle1", "witness_func_c7_pow5_367v.json"))]


def load(path):
    if path.endswith(".json"):
        with open(path) as f:
            return [tuple(x) for x in json.load(f)["vertices"]]
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if s and not s.startswith("#"):
                pts.append(tuple(int(t) for t in s.split()))
    return pts


def main():
    for tag, path in SEEDS:
        pts = load(path)
        normals = []
        for a in itertools.product(range(7), repeat=5):
            if all(x == 0 for x in a):
                continue
            # canonical projective: first nonzero = 1
            fnz = next(x for x in a if x != 0)
            if fnz != 1:
                continue
            supp = sorted({sum(a[i] * p[i] for i in range(5)) % 7 for p in pts})
            if len(supp) <= 6:
                normals.append((a, supp))
        print("=" * 20, tag)
        print("total projective normals:", (7 ** 5 - 1) // 6)
        print("normals with support <=6:", len(normals),
              "by support size:", sorted(Counter(len(s) for _, s in normals).items()))
        for a, s in normals[:60]:
            print("  ", a, s)
        with open(os.path.join(HERE, f"linear_forms_{tag}.json"), "w") as f:
            json.dump([{"a": a, "supp": s} for a, s in normals], f, indent=1)


if __name__ == "__main__":
    main()
