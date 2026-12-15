"""INDEPENDENT brute-force verifier for an explicit H_6^m word list (one word per line, first token)."""
import sys
EDGES = {frozenset(e) for e in [("B", "A"), ("A", "V"), ("V", "H"), ("H", "D"), ("D", "B"), ("B", "N")]}
WT = {"B": 359, "A": 19, "V": 8, "H": 8, "D": 26, "N": 322}
with open(sys.argv[1]) as fh:
    ws = [l.split()[0] for l in fh if l.strip()]
assert len(set(ws)) == len(ws) and len({len(w) for w in ws}) == 1
bad = sum(1 for i in range(len(ws)) for j in range(i + 1, len(ws))
          if all(a == b or frozenset((a, b)) in EDGES for a, b in zip(ws[i], ws[j])))
tot = 0
for w in ws:
    p = 1
    for c in w: p *= WT[c]
    tot += p
print(f"{sys.argv[1]}: m={len(ws[0])} words={len(ws)} weight={tot} conflicts={bad}")
