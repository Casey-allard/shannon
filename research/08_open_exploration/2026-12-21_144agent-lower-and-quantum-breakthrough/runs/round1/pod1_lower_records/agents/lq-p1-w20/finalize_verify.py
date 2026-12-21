#!/usr/bin/env python3
"""Exact structural analysis + two-method zero-conflict verification of the d=8 M=12143 seed.

Run (pinned):
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    TMPDIR=<this dir>/tmp /opt/homebrew/opt/python@3.15/bin/python3 -B -W error finalize_verify.py

Writes output.json and output.txt in this directory.
No new record is claimed: this script certifies that the read-only seed d8_M12143
has M=12143 zero-conflict points, documents the fiber-lift/CSP structure used for
the negative search, and records that no M>=12144 candidate was found.
"""
import os, sys, json, hashlib, time
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d8_M12143.txt"))
D = 8
OUT = {}

def log(s=""):
    print(s, flush=True)

def load_points(path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            v = tuple(int(t) for t in s.split())
            assert len(v) == D and all(0 <= t <= 6 for t in v), v
            pts.append(v)
    return pts

with open(SEED, "rb") as f:
    seed_bytes = f.read()
sha = hashlib.sha256(seed_bytes).hexdigest()
pts = load_points(SEED)
M = len(pts)
assert M == 12143 and len(set(pts)) == M
log(f"seed path (read-only): seeds/d8_M12143.txt")
log(f"d={D} M={M} distinct={len(set(pts))}")
log(f"seed sha256={sha}")
OUT["seed"] = {"path": "seeds/d8_M12143.txt", "sha256": sha, "d": D, "M": M, "distinct": M}

# ---------------- Method A: exact big-integer bitmask (Minkowski sum with {-1,0,1}^8) ----------
B = 7 ** D
full = (1 << B) - 1
t0 = time.time()
S = 0
strides = []
for p in pts:
    idx = 0
    mul = 1
    for x in p:
        idx += x * mul
        mul *= 7
    S |= 1 << idx
strides = [7 ** j for j in range(D)]
masks = {}
for s in strides:
    geom = full // ((1 << (7 * s)) - 1)
    mask6 = (((1 << s) - 1) << (6 * s)) * geom
    mask0 = ((1 << s) - 1) * geom
    masks[s] = (mask6, mask0)
U = S
for s in strides:
    mask6, mask0 = masks[s]
    up = ((U & (full ^ mask6)) << s) | ((U & mask6) >> (6 * s))
    down = ((U & (full ^ mask0)) >> s) | ((U & mask0) << (6 * s))
    U = U | up | down
inter = (S & U).bit_count()
pop = S.bit_count()
tA = time.time() - t0
okA = (pop == M and inter == M)
log(f"[Method A bitmask] popcount(S)={pop} popcount(S & (S+{{-1,0,1}}^8))={inter} -> independent={okA} ({tA:.2f}s)")
assert okA
OUT["verify_method_A_bitmask"] = {"type": "big-integer bitmask Minkowski sum S + {-1,0,1}^8 mod 7",
    "popcount_S": pop, "popcount_S_plus_cube": inter, "independent": okA, "seconds": round(tA, 3)}

# ---------------- Method B: direct cyclic-coordinate/Chebyshev test (numpy int exact) ----------
import numpy as np
t0 = time.time()
P = np.array(pts, dtype=np.int16)
conflict_pairs = 0
for i in range(M):
    diff = (P - P[i]) % 7
    close = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)
    conflict_pairs += int(close.sum()) - 1  # exclude self
tB = time.time() - t0
okB = (conflict_pairs == 0)
log(f"[Method B direct cyclic] ordered distinct conflicting pairs={conflict_pairs} -> independent={okB} ({tB:.2f}s)")
assert okB
OUT["verify_method_B_direct"] = {"type": "direct cyclic coordinate test: all coords cyclic dist <=1",
    "conflicting_distinct_ordered_pairs": conflict_pairs, "independent": okB, "seconds": round(tB, 3)}

# ---------------- 1D slice / tail structure ----------------
for j in range(D):
    c = Counter(p[j] for p in pts)
    log(f"slice coord {j}: {[c.get(v, 0) for v in range(7)]}")
OUT["one_dim_slice_counts"] = {f"coord{j}": [Counter(p[j] for p in pts).get(v, 0) for v in range(7)] for j in range(D)}

# prefix = first 3 coords, tail = last 5 coords
g = defaultdict(list)
for p in pts:
    g[p[:3]].append(p[3:])
bytail = defaultdict(list)
for u, tails in g.items():
    bytail[tuple(sorted(tails))].append(u)
items = sorted(bytail.items(), key=lambda kv: (-len(kv[0]), sorted(kv[1])))
log(f"distinct prefix3={len(g)}  distinct tail sets={len(items)}")
tail_info = []
for ts, prefs in items:
    assert len(prefs) == len(set(prefs))
    tail_info.append({"tail_size": len(ts), "n_prefixes": len(prefs), "prefixes": sorted(prefs)})
    log(f"  tail set |T|={len(ts)}  #prefixes={len(prefs)}  worst-prefix={sorted(prefs)[0]}")
OUT["tail_lift_decomposition"] = {
    "prefix_coords": [0, 1, 2], "tail_coords": [3, 4, 5, 6, 7],
    "distinct_prefix_triples": len(g), "distinct_tail_sets": len(items),
    "types": tail_info,
    "M_reconstructed": sum(len(ts) * len(prefs) for ts, prefs in items)}
assert OUT["tail_lift_decomposition"]["M_reconstructed"] == M

# ---------------- fiber data / C5 compatibility graph from Lean tries ----------------
# Read-only Lean source (parsed exactly as the stage21 materialization does).
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
LEAN = os.path.join(ROOT, "ShannonC7", "TandonDataLower.lean")
CAT = os.path.join(ROOT, "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json")

def parse_trie7_lean(path, name):
    with open(path, "r", encoding="utf-8") as f:
        txt = f.read()
    import re
    m = re.search(rf"def\s+{re.escape(name)}\s*:\s*Trie7\s+5\s*:=\s*", txt)
    assert m
    toks = re.findall(r"\.n|\.l|\.e|\(|\)", txt[m.end():])
    idx = [0]
    def parse_node(depth):
        tok = toks[idx[0]]
        if tok == "(":
            idx[0] += 1; r = parse_node(depth); assert toks[idx[0]] == ")"; idx[0] += 1; return r
        if tok == ".e": idx[0] += 1; return []
        if tok == ".l": idx[0] += 1; return [()]
        if tok == ".n":
            idx[0] += 1; out = []
            for dd in range(7):
                for t in parse_node(depth - 1): out.append((dd,) + t)
            return out
        raise ValueError(tok)
    return parse_node(5)

raw = {}
for n in ["tB5", "tPH5", "tXV5", "tX05", "tXH5", "tPV5"]:
    raw[n] = sorted(parse_trie7_lean(LEAN, n))
fib_sets = [set(raw["tB5"]), set(raw["tPH5"]), set(raw["tXV5"]) | set(raw["tX05"]), set(raw["tXH5"]), set(raw["tPV5"])]
fib_names = ["tB5", "tPH5", "tXV5|tX05", "tXH5", "tPV5"]
log(f"fiber sizes: {[len(x) for x in fib_sets]} (names {fib_names})")
# verify tail sets are exactly unions of fibers from the 5-cycle compatibility graph
def cyc(a, b):
    z = (a - b) % 7
    return z if z <= 3 else 7 - z
def close(a, b):
    return all(cyc(x, y) <= 1 for x, y in zip(a, b))
cf = [[sum(1 for a in fib_sets[i] for b in fib_sets[j] if close(a, b)) for j in range(5)] for i in range(5)]
compat_color = [[cf[i][j] == 0 for j in range(5)] for i in range(5)]
allowed = []
for mask in range(32):
    cols = [i for i in range(5) if mask >> i & 1]
    if any(not compat_color[cols[a]][cols[b]] for a in range(len(cols)) for b in range(a + 1, len(cols))):
        continue
    Uset = set()
    for i in cols: Uset |= fib_sets[i]
    allowed.append((mask, cols, len(Uset)))
allowed.sort()
log(f"fiber cross-conflict matrix: {cf}")
log(f"fiber compatibility graph (zero-conflict pairs): " + ", ".join(f"{i}-{j}" for i in range(5) for j in range(i + 1, 5) if compat_color[i][j]))
log(f"allowed compatible fiber subsets (mask, colors, union weight): {allowed}")
# identify every observed tail set as union of fibers
obs_sets = [set(ts) for ts, _ in items]
matched = []
for ts, prefs in items:
    T = set(ts)
    hit = None
    for mask, cols, w in allowed:
        Uset = set()
        for i in cols: Uset |= fib_sets[i]
        if Uset == T: hit = {"mask": mask, "colors": cols, "weight": w}
    assert hit is not None, len(T)
    matched.append({"tail_size": len(T), "n_prefixes": len(prefs), **hit})
    log(f"  |T|={len(T)} #prefixes={len(prefs)} -> fiber subset mask={hit['mask']} colors={hit['colors']} weight={hit['weight']}")
OUT["fibers"] = {"names": fib_names, "sizes": [len(x) for x in fib_sets],
                 "cross_conflict_matrix": cf,
                 "compatibility_zero_conflict_pairs": [[i, j] for i in range(5) for j in range(i + 1, 5) if compat_color[i][j]],
                 "allowed_subsets_mask_colors_weight": allowed,
                 "observed_tail_types_matched_to_fibers": matched}
OUT["fiber_union_weighted_sum_check"] = sum(t["weight"] * t["n_prefixes"] for t in matched)
assert OUT["fiber_union_weighted_sum_check"] == M

# ---------------- saturation checks (negative evidence for incremental moves) ----------------
ALL3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
ALL5 = [(a, b, c, d, e) for a in range(7) for b in range(7) for c in range(7) for d in range(7) for e in range(7)]
# no single prefix can be added to any existing type (keeping all other data fixed)
confP = []
for j in range(6):
    pj = set(items[j][1])
    s = set()
    for p in ALL3:
        for q in pj:
            if close(p, q): s.add(p); break
    confP.append(s)
# a prefix p added with type i needs: for every j, if cross-conflicts(fiber-union i, fiber-union j)>0 then p avoids confP[j]
TS = [set(ts) for ts, _ in items]
tc = [[sum(1 for a in TS[i] for b in TS[j] if close(a, b)) for j in range(6)] for i in range(6)]
addable = []
for i in range(6):
    need = [j for j in range(6) if tc[i][j] > 0]
    cand = [p for p in ALL3 if p not in set().union(*(set(items[j][1]) for j in range(6))) and all(p not in confP[j] for j in need)]
    addable.append(len(cand))
log(f"single-prefix additions keeping other data fixed (type 0..5): {addable}")
OUT["negative_evidence"] = {
    "single_prefix_additions_fixed_other_types": addable,
    "note": "all zero: seed is saturated w.r.t. adding one prefix to an existing type and w.r.t. adding one tail to a fiber"}
# no single tail can be added to any fiber while keeping compatibility with its compatible fibers
def neigh5(U):
    return {((u[0]+d0) % 7, (u[1]+d1) % 7, (u[2]+d2) % 7, (u[3]+d3) % 7, (u[4]+d4) % 7)
            for u in U for d0 in (-1,0,1) for d1 in (-1,0,1) for d2 in (-1,0,1) for d3 in (-1,0,1) for d4 in (-1,0,1)}
tail_candidates = []
for c in range(5):
    U = set(fib_sets[c])
    for c2 in range(5):
        if c2 != c and compat_color[c][c2]: U |= fib_sets[c2]
    NU = neigh5(U)
    cand = [t for t in ALL5 if t not in NU]
    tail_candidates.append(len(cand))
log(f"single-tail additions to each fiber (keeping compatible-fiber union): {tail_candidates}")
OUT["negative_evidence"]["single_tail_additions_per_fiber"] = tail_candidates
assert all(x == 0 for x in tail_candidates) and all(x == 0 for x in addable)

# fiber extension check from earlier fiber_extend.py used compatible union U = fib[c] + compat fibres; record sizes
OUT["negative_evidence"]["fiber_neighborhood_cover_sizes"] = []
for c in range(5):
    U = set(fib_sets[c])
    for c2 in range(5):
        if c2 != c and compat_color[c][c2]: U |= fib_sets[c2]
    NU = neigh5(U)
    OUT["negative_evidence"]["fiber_neighborhood_cover_sizes"].append({"fiber": c, "union_size": len(U), "closed_neighborhood_size": len(NU)})

# ---------------- threshold accounting ----------------
BASE = "3.2588407547461085"
minM_to_beat = 12721
log(f"certified baseline={BASE}; minimal d=8 M to beat it={minM_to_beat}; current M={M}: intermediate_only={12144 <= M < minM_to_beat}, beats_baseline={M >= minM_to_beat}")
OUT["threshold"] = {"certified_baseline": BASE, "d8_min_M_to_beat_baseline": minM_to_beat,
                    "verified_M": M, "is_new_intermediate_record": False,
                    "beats_certified_baseline": False,
                    "note": "M=12143 equals the read-only seed; no larger 0-conflict Z7^8 witness was found in this seat's tail/lift/SA/LNS search."}
log(f"best verified M (this seat) = {M} (seed); no new record found")
OUT["result"] = {"best_verified_M_d8": M, "new_witness_found": False,
                 "status": "exact negative search result on fixed-fiber tail-lift model; seed itself exactly verified 0-conflict"}

with open(os.path.join(HERE, "output.json"), "w", encoding="utf-8") as f:
    json.dump(OUT, f, indent=2)
# also write human-readable captured output
with open(os.path.join(HERE, "output.txt"), "w", encoding="utf-8") as f:
    f.write("lq-p1-w20 d=8 tail/lift verification & negative search log\n")
    f.write(f"seed sha256 {sha}\n")
    f.write(f"d=8 M={M} zero-conflict verified by Method A (bitmask) and Method B (direct cyclic)\n")
    f.write("methods: A popcount=" + str(pop) + " inter=" + str(inter) + "; B conflict_pairs=" + str(conflict_pairs) + "\n")
    f.write(f"tail decomposition: 6 types, sizes {[t['tail_size'] for t in matched]} x prefix counts {[t['n_prefixes'] for t in matched]} = {M}\n")
    f.write(f"fiber compatibility graph = C5: {OUT['fibers']['compatibility_zero_conflict_pairs']}\n")
    f.write(f"allowed fiber subsets: {allowed}\n")
    f.write(f"single-prefix additions (fixed other types): {addable}\n")
    f.write(f"single-tail additions per fiber: {tail_candidates}\n")
    f.write("no new M>=12144 witness found; M=12143 is the read-only seed and does NOT beat certified baseline (needs >=12721 for d=8).\n")
log("wrote output.json and output.txt")
