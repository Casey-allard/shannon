#!/usr/bin/env python3
"""Layer / fiber structure of the d10 M=134705 seed, and structural maps.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error explore_layers.py
"""
import json
import itertools
from collections import Counter, defaultdict

ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
C = ROOT + "/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"


def load_d5():
    with open(C + "/seeds/d5_M367.txt") as f:
        toks = [int(x) for x in f.read().split()]
    return [tuple(toks[i:i + 5]) for i in range(0, len(toks), 5)]


def load_d10():
    with open(C + "/seeds/d10_M134705.json") as f:
        w = json.load(f)
    return [tuple(p) for p in w["points"]]


def conf5(a, b):
    for i in range(5):
        d = (a[i] - b[i]) % 7
        if d > 3:
            d = 7 - d
        if d > 1:
            return False
    return True


def main():
    I = load_d5()
    D = load_d10()
    print("=== d10 seed layer structure (first 5 coordinates) ===")
    layers = defaultdict(list)
    for p in D:
        layers[p[:5]].append(p[5:])
    sizes = Counter(len(v) for v in layers.values())
    print("num layers", len(layers), "fiber-size histogram", dict(sorted(sizes.items())))
    big = [(a, len(v)) for a, v in layers.items() if len(v) >= 100]
    small = [(a, len(v)) for a, v in layers.items() if len(v) < 100]
    print("large layers count", len(big), "sizes", Counter(s for _, s in big))
    print("small layers count", len(small), "sizes", Counter(s for _, s in small))
    # For each large layer, is the fiber a translate of something / subset of I?
    Iset = set(I)
    # consistency: check fibers are independent and cross-independence between
    # any two confusable layers
    print("checking all layer pairs confusable -> cross independent ...")
    layers_items = list(layers.items())
    # Use box structure to find confusable layer pairs efficiently via hashing
    first_set = list(layers.keys())
    # map from encoded vector -> layer index ; enumerate 3^5 neighborhoods
    enc = {}
    for a in first_set:
        e = 0
        for x in a:
            e = e * 7 + x
        enc[e] = a
    bad = 0
    max_conf_pairs = 0
    for a in first_set:
        for off in itertools.product((-1, 0, 1), repeat=5):
            if off == (0, 0, 0, 0, 0):
                continue
            b = tuple((a[i] + off[i]) % 7 for i in range(5))
            e = 0
            for x in b:
                e = e * 7 + x
            if e in enc:
                max_conf_pairs += 1
                # cross independence check
                Ca = layers[a]
                Cb = layers[b]
                # exact cross-independence: iterate over the smaller fiber y
                # and test its 3^5 neighbourhood against the other set.
                if len(Ca) <= len(Cb):
                    small, big = Ca, Cb
                    Sbig = set(Cb)
                else:
                    small, big = Cb, Ca
                    Sbig = set(Ca)
                found = False
                for y in small:
                    for o2 in itertools.product((-1, 0, 1), repeat=5):
                        z = tuple((y[i] + o2[i]) % 7 for i in range(5))
                        if z in Sbig:
                            bad += 1
                            found = True
                            print("CONFLICT", a, b, y, z)
                            break
                    if found:
                        break
    print("ordered confusable layer pairs fully cross-checked:", max_conf_pairs, "conflicts", bad)
    # Fiber containment relationships: compare each fiber to I
    print("\n=== fiber vs I ===")
    unions = defaultdict(int)
    for a, C_a in layers.items():
        s = set(C_a)
        # how many elements of fiber lie in I? lie in X? (X not available here)
        inter = len(s & Iset)
        unions[(len(s), inter)] += 1
    for k in sorted(unions):
        print("fiber size, #in I:", k, "count", unions[k])

    # first-block set A: check if it is independent
    A = list(layers.keys())
    Aconf = []
    for i in range(len(A)):
        for j in range(i + 1, len(A)):
            if conf5(A[i], A[j]):
                Aconf.append((A[i], A[j]))
    print("\nfirst-block set A size", len(A), "confusable pairs in A:", len(Aconf))
    if Aconf:
        print("examples:", Aconf[:5], "sizes of fibers:", [(len(layers[a]), len(layers[b])) for a, b in Aconf[:10]])

    # is A exactly I union something?
    print("A intersection I", len(set(A) & Iset), "A size", len(A))
    print("I minus A", len(Iset - set(A)))
    # Are first-blocks in A subset of I ∪ Q ∪ X...? print missing from I
    print("A \\ I count", len(set(A) - Iset))
    print("some A\\I:", sorted(set(A) - Iset)[:20])

    print("\n=== second-coordinate layer structure (last 5 coords) ===")
    layers2 = defaultdict(list)
    for p in D:
        layers2[p[5:]].append(p[:5])
    sizes2 = Counter(len(v) for v in layers2.values())
    print("num layers", len(layers2), "fiber-size histogram", dict(sorted(sizes2.items())))

    # Cross-check: every layer fiber independent?
    def independent(ps):
        ps = list(ps)
        for i in range(len(ps)):
            for j in range(i + 1, len(ps)):
                if conf5(ps[i], ps[j]):
                    return False
        return True
    print("all first-layer fibers independent:",
          all(independent(v) for v in layers.values()))
    print("all second-layer fibers independent:",
          all(independent(v) for v in layers2.values()))


if __name__ == "__main__":
    main()
