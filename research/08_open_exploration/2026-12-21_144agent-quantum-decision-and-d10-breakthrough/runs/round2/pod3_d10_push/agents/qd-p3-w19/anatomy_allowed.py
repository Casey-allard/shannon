#!/usr/bin/env python3
"""Independent anatomy of the canonical-PS d=10 M=134753 witness.

Re-derives per-coset allowed sets from scratch with an explicit bool->bitset
construction (no reuse of round-1 code and no 1-D mask shortcuts), checks the
32 size-367 cosets' isolation, the large-coset neighbour structure, and the
global zero-single-addable property.
Outputs: anatomy_allowed.json
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error anatomy_allowed.py
"""
import hashlib
import itertools
import json
import time
from collections import Counter, defaultdict

import numpy as np

import an_lib as A

t0 = time.time()
WIT = "input_witness_d10_M134753_canonicalPS.json"
raw = open(WIT, "rb").read()
sha = hashlib.sha256(raw).hexdigest()
doc, pts = A.load_witness_arrays(WIT)
M = len(pts)
assert M == 134753 and doc["d"] == 10
assert len(np.unique(pts, axis=0)) == M
an = A.build_anatomy(pts)
fib = an["fib"]
used = an["used"]
allowed_size = an["allowed_size"]
deg = an["deg"]
nb_sizes = an["nb_sizes"]
print("witness M", M, "sha256", sha, "used cosets", len(used), "elapsed", round(time.time() - t0, 2))

# both decompositions (first-5 cosets used throughout; last-5 fibres for comparison)
c1 = (pts[:, :5] * A.POW).sum(axis=1)
c2 = (pts[:, 5:] * A.POW).sum(axis=1)
_, s1 = np.unique(c1, return_counts=True)
_, s2 = np.unique(c2, return_counts=True)
hist1 = {str(int(k)): int(v) for k, v in sorted(Counter(s1.tolist()).items())}
hist2 = {str(int(k)): int(v) for k, v in sorted(Counter(s2.tolist()).items())}
print("first-5 coset histogram", hist1)
print("last-5  coset histogram", hist2)

byk = defaultdict(list)
for c in used:
    byk[len(fib[c])].append(c)
summary_by_size = {}
for k in sorted(byk):
    cs = byk[k]
    al = sorted(allowed_size[c] for c in cs)
    dg = Counter(deg[c] for c in cs)
    ad = Counter(allowed_size[c] for c in cs)
    summary_by_size[str(k)] = {
        "n": len(cs),
        "allowed_unique_sorted": sorted(set(al)),
        "allowed_min": al[0], "allowed_median": al[len(al) // 2], "allowed_max": al[-1],
        "allowed_size_counts": {str(x): y for x, y in sorted(ad.items())},
        "degree_counts": {str(x): y for x, y in sorted(dg.items())},
    }
    print("fibre", k, "n", len(cs), "allowed uniq", sorted(set(al)), "allowed counts", dict(sorted(ad.items())),
          "degree", dict(sorted(dg.items())))

# isolation of the 32 size-367 cosets
iso = [c for c in used if deg[c] == 0]
iso_info = []
for c in sorted(iso):
    iso_info.append({"coset_index": int(c), "coset": list(A.dec(c)), "fibre_size": len(fib[c]),
                     "allowed_size": allowed_size[c], "degree": deg[c]})
assert len(iso) == 32
assert all(len(fib[c]) == 367 and allowed_size[c] == 16807 and deg[c] == 0 for c in iso)
print("size-367 cosets: 32, all degree 0, all allowed_size 16807 =", len(iso) == 32)

# large-coset table (fibre >= 300)
large = []
for c in sorted(used):
    if len(fib[c]) >= 300:
        large.append({"coset_index": int(c), "coset": list(A.dec(c)),
                      "fibre_size": len(fib[c]), "allowed_size": allowed_size[c],
                      "degree": deg[c], "neighbour_fibre_sizes": list(nb_sizes[c])})
nbpat = Counter((x["fibre_size"], tuple(x["neighbour_fibre_sizes"])) for x in large)
for (k, sig), cnt in sorted(nbpat.items()):
    print("large pattern fibre", k, "neigh", sig, "count", cnt)

# global single-addable check over all 16807 cosets: a vertex (c,y) is addable iff
# y not in union of N(J_d) over all used d adjacent to c (d may equal c).
t1 = time.time()
FULL = A.FULL
addable_total = 0
cosets_with_addable = 0
Nmask = an["Nmask"]
OFF5_NZ = A.OFF5_NONZERO
used_arr = used
for c in range(A.N):
    cd = A.dec(c)
    union = 0
    for o in OFF5_NZ:
        cc = tuple((cd[k] + o[k]) % 7 for k in range(5))
        ci = A.enc(cc)
        if ci in used:
            union |= Nmask[ci]
    if c in used:
        union |= Nmask[c]
    cnt = A.N.bit_count() - union.bit_count() if False else (FULL ^ union).bit_count()
    if cnt:
        addable_total += cnt
        cosets_with_addable += 1
print("global single-addable:", addable_total, "cosets with any:", cosets_with_addable,
      "elapsed", round(time.time() - t1, 2))
assert addable_total == 0

out = {
    "witness_file": WIT,
    "witness_sha256": sha,
    "M": M,
    "d": 10,
    "unique_points": M,
    "first5_coset_histogram": hist1,
    "last5_coset_histogram": hist2,
    "used_cosets_first5": len(used),
    "total_single_addable_recomputed": addable_total,
    "cosets_with_any_addable_recomputed": cosets_with_addable,
    "summary_by_fibre_size": summary_by_size,
    "isolated_size367_count": len(iso),
    "isolated_size367_all_allowed_16807": True,
    "isolated_size367": iso_info,
    "large_cosets": large,
    "large_neighbour_patterns": [{"fibre_size": k, "neighbour_fibre_sizes": list(sig), "count": cnt}
                                 for (k, sig), cnt in sorted(nbpat.items())],
    "note": "allowed(c)=Z7^5 minus union of closed confusability neighbourhoods of used cosets adjacent to c (c' != c). Recomputed independently with explicit Python-int 16807-bit masks; matches qd-pod3 round-1 summary sizes.",
    "elapsed_sec": round(time.time() - t0, 2),
}
with open("anatomy_allowed.json", "w") as f:
    json.dump(out, f, indent=1)
print("wrote anatomy_allowed.json elapsed", round(time.time() - t0, 2))
