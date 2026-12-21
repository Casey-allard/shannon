"""Search for monomial degeneration <4> <=_deg T for P4-path-fitting support on C7.

P4 path edges {1,2},{2,3},{3,4}: support tuples v1-v2-v3-v4 with
v_{i+1} in {v_i-1,v_i,v_i+1} mod 7; 7*3^3 = 189 tuples.
A monomial degeneration via mode-wise vertex weights w1..w4 has leading minimisers
= paths minimising sum_i w_i(v_i).  If those contain 4 diagonal paths with distinct
values in every mode and no other minimiser in the corresponding 4x4x4x4 box, we get
<4> <=_deg T for every P4-fitting tensor nonzero on that 4-matching.
"""
import sys
sys.dont_write_bytecode = True
import os, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
P = 7
N = {a: [(a - 1) % P, a, (a + 1) % P] for a in range(P)}
support = [(a, b, c, d) for a in range(P) for b in N[a] for c in N[b] for d in N[c]]
print("P4 support size", len(support))
S = np.array(support)

def minimizers(w):
    vals = w[0][S[:, 0]] + w[1][S[:, 1]] + w[2][S[:, 2]] + w[3][S[:, 3]]
    mn = vals.min()
    return [tuple(S[i]) for i in np.where(vals == mn)[0]]

def has_matching4(M):
    # find 4 tuples in M with distinct coordinates all modes
    M = list(M)
    for i in range(len(M)):
        for j in range(i + 1, len(M)):
            if any(M[i][k] == M[j][k] for k in range(4)):
                continue
            for k in range(j + 1, len(M)):
                if any(M[k][q] in (M[i][q], M[j][q]) for q in range(4)):
                    continue
                for l in range(k + 1, len(M)):
                    if any(M[l][q] in (M[i][q], M[j][q], M[k][q]) for q in range(4)):
                        continue
                    D = [M[i], M[j], M[k], M[l]]
                    # within the cross box check that no other minimizer exists
                    A = [{t[q] for t in D} for q in range(4)]
                    box = [t for t in M if all(t[q] in A[q] for q in range(4))]
                    if len(box) == 4:
                        return D
    return None

rng = np.random.default_rng(777)
found = []
for trial in range(20000):
    # random small integer weights: create ties
    w = rng.integers(-2, 3, size=(4, P)).astype(int)
    # normalise translation on last mode? no
    M = minimizers(w)
    if 4 <= len(M) <= 60:
        D = has_matching4(M)
        if D is not None:
            found.append({"w": w.tolist(), "D": [list(t) for t in D], "num_min": len(M)})
            print("FOUND trial", trial, "num_min", len(M), "D", D, flush=True)
            if len(found) >= 5: break
    if trial % 2000 == 0:
        print("trial", trial, "found", len(found), flush=True)
print("done found", len(found))
out = os.path.join(HERE, "..", "outputs", "p4_degeneration_search.json")
with open(out, "w") as f:
    json.dump(found, f, indent=1)
