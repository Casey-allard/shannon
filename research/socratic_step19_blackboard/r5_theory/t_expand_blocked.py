"""Seat T: expand a blocked-pattern code (json from t_colour_run, names 'g0|l1|g1|...' over super-letters of
length s; lowercase = light letters) at M super-positions, plus the plain V-only all-B tail of levels L+1..m.
usage: t_expand_blocked.py code.json M out.txt"""
import sys, json, itertools
with open(sys.argv[1]) as fh:
    d = json.load(fh)
M = int(sys.argv[2]); out = sys.argv[3]
s, L = d["s"], d["L"]; m = s * M
words = []
for nm in d["patterns"]:
    parts = nm.split("|"); g = [p.upper() for p in parts[0::2]]; lam = [p.upper() for p in parts[1::2]]
    l = len(lam)
    for sup in itertools.combinations(range(M), l):
        w = []; j = 0
        for t in range(M):
            if j < l and sup[j] == t:
                w.append(lam[j]); j += 1
            else:
                w.append(g[j])
        words.append("".join(w))
for l in range(L + 1, m + 1):                    # plain V-only tail
    for sup in itertools.combinations(range(m), l):
        words.append("".join("V" if t in sup else "B" for t in range(m)))
with open(out, "w") as fh:
    fh.write("\n".join(words) + "\n")
print(len(words), "words", len(set(words)), "distinct")
