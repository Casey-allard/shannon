#!/usr/bin/env python3
"""Phase82 c7-e-w1 baseline verification: K24 D23163 exact checks."""
import json, sys, time
from pathlib import Path
import itertools
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n24lib as L

OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)
t0 = time.time()
res = {"member": "c7-pod-e/p82-w1", "phase": 82, "role": "w1_baseline_verification"}
K = L.K24.copy()
rr = L.rref_mod7(K)
R, piv = rr
res["K_rows"] = K.tolist()
res["rref_equals_input"] = bool(np.array_equal(R, K % 7))
res["pivots"] = list(piv)
res["pivots_expected"] = [0, 1, 2, 3, 4, 7, 11, 21]
res["pivots_match"] = list(piv) == [0, 1, 2, 3, 4, 7, 11, 21]
res["rank"] = 8
res["nonzero_coeff_total"] = 7 ** 8 - 1

t = time.time()
bad_fast = L.hit_bad_pivots(R, piv)
res["hit_bad_pivots_fast"] = int(bad_fast)
res["hit_bad_pivots_seconds"] = round(time.time() - t, 3)
assert bad_fast == 0

t = time.time()
bad_direct = L.hit_bad_direct(R)
res["hit_bad_direct_brute_all_7pow8"] = int(bad_direct)
res["hit_bad_direct_seconds"] = round(time.time() - t, 3)
assert bad_direct == 0

t = time.time()
D, wt = L.buildD(R)
res["D_MITM_12_12"] = int(len(D))
res["D_MITM_seconds"] = round(time.time() - t, 3)
res["D_equals_23163"] = bool(len(D) == 23163)
res["wt_check"] = bool(np.array_equal(wt, (D != 0).sum(axis=1)))

# independent 13+11 MITM split
t = time.time()
D2, wt2 = L.buildD_13_11(R)
res["D_MITM_13_11"] = int(len(D2))
res["D_MITM_13_11_seconds"] = round(time.time() - t, 3)
res["D_splits_same_count"] = bool(len(D) == len(D2))
s1 = sorted(map(lambda r: bytes((r % 7).astype(np.uint8)), D))
s2 = sorted(map(lambda r: bytes((r % 7).astype(np.uint8)), D2))
res["D_splits_same_set"] = bool(s1 == s2)
res["D_sha256_like_digest"] = __import__("hashlib").sha256(b"".join(s1)).hexdigest()

# product structure D23163 = D7721 x D_line(1,2,3)
D21, wt21 = L.buildD_n(L.K21_BASE)
res["D21_MITM"] = int(len(D21))
Dl = []
for x in itertools.product([0, 1, 6], repeat=3):
    if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0:
        Dl.append(x)
Dl = np.array(Dl, dtype=np.int8)
res["D_line_123"] = [list(map(int, r)) for r in Dl]
res["D_line_size"] = int(len(Dl))
prods = []
for a in D21:
    for b in Dl:
        prods.append(np.concatenate([a, b]))
prods = np.array(prods, dtype=np.int8)
res["D_product_size"] = int(len(prods))
sp = sorted(map(lambda r: bytes(r.astype(np.uint8)), prods))
res["D_product_equals_MITM_set"] = bool(sp == s1)

# float stats
st = L.stats_fast(D, wt, 24, want_levels=True)
res["float_stats"] = {k: st[k] for k in ["D", "R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z"]}
res["min_C_over_levels"] = float(min(min(x) for x in [])) if False else None
# recompute min C
r = None
w = np.array([L.U1 ** int(x) for x in wt], float)
r = w / w.sum()
prefix = np.zeros(len(D), dtype=np.int64)
minC = 1.0
maxC = 0.0
for i in range(24):
    if i == 0:
        inv = np.zeros(len(D), dtype=np.int64); ng = 1
    else:
        uq, inv = np.unique(prefix, return_inverse=True); ng = len(uq)
    gm = np.bincount(inv, weights=r, minlength=ng)
    sym = np.bincount(inv * 7 + D[:, i].astype(np.int64), weights=r, minlength=ng * 7).reshape(ng, 7)
    C = np.sum(sym * sym, axis=1) / (gm * gm)
    minC = min(minC, float(C.min())); maxC = max(maxC, float(C.max()))
    prefix = inv * 7 + D[:, i].astype(np.int64)
res["min_C"] = minC
res["max_C"] = maxC

# brief float checks
brief_float = {"R_phi": 1.0993884731217695, "R2": 0.6848302182853445,
               "R_J": 0.4974200783805323, "R_full": -0.3869241080500150,
               "E_a": 8.2594984699623137, "target": 4.8637097913066149,
               "C_full": 0.011369900944571849, "Z": 10.509473441956600}
res["brief_float_abs_diff"] = {k: abs(st[k] - v) for k, v in brief_float.items()}

# Decimal high precision (full trie)
t = time.time()
td = L.trie_decimal_fast(D, wt, prec=120)
res["decimal120_seconds"] = round(time.time() - t, 2)
res["decimal120"] = {k: str(td[k]) for k in ["R_phi", "R2", "R_J", "R_full", "Ea", "target", "C_full", "Z", "HminusL"]}
brief_dec100 = ("1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983465607")
ours = str(td["R_phi"])
res["brief_decimal100"] = brief_dec100
res["ours_Rphi_decimal120"] = ours
npref = 0
for a, b in zip(brief_dec100, ours):
    if a == b:
        npref += 1
    else:
        break
res["matching_prefix_chars_vs_brief_dec100"] = npref
res["ours_prefix_equal_brief_first_90_decimals"] = ours.startswith(brief_dec100[:92])
res["brief_float_range"] = [1.0993884731214152, 1.099388473121775]

# compare brief other metrics strings if given
res["seconds_total"] = round(time.time() - t0, 2)
L.save_json(OUT / "00_baseline_verification.json", res)
print(json.dumps(res, indent=1)[:4000])
print("SAVED", OUT / "00_baseline_verification.json")
