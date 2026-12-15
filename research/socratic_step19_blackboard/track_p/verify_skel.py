"""INDEPENDENT verifier (shares no code with the constructor): expands a marked-skeleton family JSON into the
explicit word list of length m, checks pairwise non-confusability in H_6^m by brute force, and recomputes the
total weight with exact integers.  usage: verify_skel.py family.json m"""
import sys, json, itertools

# H_6 written out by hand: pentagon B-A-V-H-D-B and pendant N-B.
EDGES = {frozenset(e) for e in [("B", "A"), ("A", "V"), ("V", "H"), ("H", "D"), ("D", "B"), ("B", "N")]}
WT = {"B": 359, "A": 19, "V": 8, "H": 8, "D": 26, "N": 322}


def confusable(x, y):
    for a, b in zip(x, y):
        if a != b and frozenset((a, b)) not in EDGES:
            return False
    return True


def expand(light, marks, m):
    t = len(light)
    out = []
    for comp in itertools.product(range(m - t + 1), repeat=t + 1):
        if sum(comp) != m - t:
            continue
        w = ""
        for k in range(t + 1):
            w += marks[k] * comp[k]
            if k < t:
                w += light[k]
        out.append(w)
    return out


with open(sys.argv[1]) as fh:
    fam = json.load(fh)["chosen"]
m = int(sys.argv[2])
words = []
for light, marks in fam:
    if len(light) <= m:
        words.extend(expand(light, marks, m))
assert len(words) == len(set(words)), "duplicate words"
total = 0
for w in words:
    p = 1
    for c in w:
        p *= WT[c]
    total += p
bad = 0
ws = words
for i in range(len(ws)):
    xi = ws[i]
    for j in range(i + 1, len(ws)):
        if confusable(xi, ws[j]):
            bad += 1
            if bad <= 3:
                print("CONFLICT", xi, ws[j])
print(f"m={m} words={len(words)} weight={total} conflicts={bad}")
