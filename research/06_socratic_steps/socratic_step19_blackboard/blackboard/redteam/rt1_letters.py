"""Red-team rt1: rebuild the baseR5 letter graph from raw C7^5 words (own code).
Checks: (i) each letter is independent in C7^5; (ii) pairwise Letter.sep (full separation);
(iii) resulting weighted letter graph; (iv) overlaps between letters."""
import json, itertools, sys
D = json.load(open('/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json'))
def digits(x):
    out = []
    for _ in range(5):
        out.append(x % 7); x //= 7
    assert x == 0
    return tuple(out)
def conf(a, b):  # confusable (equal or adjacent) in C7^5
    return all((p - q) % 7 in (0, 1, 6) for p, q in zip(a, b))
L = {k: [digits(x) for x in v] for k, v in D.items()}
for k, v in L.items():
    indep = all(not conf(a, b) for a, b in itertools.combinations(v, 2))
    print(f"{k:9s} size {len(v):4d} distinct {len(set(v)):4d} independent {indep}")
keys = [k for k in L if k not in ('I_tandon', 'X_tandon', 'I_wit')]
print("\nletter pair: #confusable cross pairs / overlap")
for a, b in itertools.combinations(keys, 2):
    sa, sb = set(L[a]), set(L[b])
    nconf = sum(1 for x in L[a] for y in L[b] if conf(x, y))
    print(f"{a:6s} {b:6s} conf_pairs={nconf:5d} overlap={len(sa & sb)} -> {'SEP' if nconf == 0 else 'ADJ'}")
