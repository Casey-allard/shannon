#!/usr/bin/env python3
"""Phase 66 w2: construct n18new = n15new (+) line(1,2,3), verify rank6,
hitting all 7^6-1=117648 nonzero codewords (brute), D=1617 (direct MITM and
product D15 x Dline), and exact full-product D-trie sequential statistics."""
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lib_eval as ev

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(exist_ok=True)
t0 = time.time()

K18 = ev.block_diag(ev.N15NEW, ev.LINE123)
out = {"phase": 66, "worker": "c7-e-w2", "name": "n18new = n15new (+) line(1,2,3)",
       "construction": "block rows [n15new rows | 0^3] + [0^15 | 1,2,3]",
       "K18new": K18}

rr = ev.rref_mod7(K18)
assert rr is not None
R, piv = rr
out["rref_equal_input"] = (list(R) == [list(r) for r in K18])
out["K18new_rref"] = [list(r) for r in R]
out["rank"] = len(R)
out["rank_expected"] = 6
out["pivots"] = list(piv)
out["pivots_expected"] = [0, 1, 2, 4, 5, 15]

t1 = time.time()
out["hitting_bad_brute_all_nonzero"] = ev.hitting_bad_brute(R)
out["nonzero_codewords"] = 7 ** 6 - 1
out["hitting_brute_wall_s"] = time.time() - t1
print("rank", out["rank"], "pivots", out["pivots"], "hitting_bad", out["hitting_bad_brute_all_nonzero"], "/", out["nonzero_codewords"], flush=True)

# Factor stats
D15 = ev.signed_kernel_mitm(ev.N15NEW)
Dline = ev.signed_kernel_mitm(ev.LINE123)
st15 = ev.sequential_stats(D15, n=15)
stline = ev.sequential_stats(Dline, n=3)
prod_D = ev.product_D(D15, Dline)
prod_D_sorted = sorted(prod_D)
add_st = ev.additive_metrics([st15, stline])

# Direct MITM D of the n18 kernel, with two splits
t2 = time.time()
D18 = ev.signed_kernel_mitm(R, split=9)
out["D_size_direct_mitm_9_9"] = len(D18)
out["D_mitm_wall_s"] = time.time() - t2
t3 = time.time()
D18b = ev.signed_kernel_mitm(R, split=8)
out["D_size_direct_mitm_8_10"] = len(D18b)
out["D_mitm_8_10_wall_s"] = time.time() - t3
# compare direct 8+10 to 9+9: signed tuples and weights
def canon(lst):
    return sorted((d, round(w, 17)) for d, w in lst)
out["D_mitm_9_9_equals_8_10"] = (canon(D18) == canon(D18b))
# product D set equality
out["D_size_product"] = len(prod_D)
out["D_direct_equals_product_signed_set"] = (sorted(d for d, w in D18) == sorted(d for d, w in prod_D))
# weight comparison after sorting by signed tuple
w_direct = {d: w for d, w in D18}
w_prod = {d: w for d, w in prod_D}
out["D_weight_max_abs_diff_direct_vs_product"] = max(abs(w_direct[d] - w_prod[d]) for d in w_direct)
out["D_product_weight_formula_max_abs_diff"] = max(
    abs(w - ev.U ** sum(1 for x in d if x != 0)) for d, w in prod_D)

# Full product D-trie sequential stats, n18 order = block order.
t4 = time.time()
st_prod = ev.sequential_stats(prod_D, n=18)
out["full_product_D_trie_wall_s"] = time.time() - t4
t5 = time.time()
st_direct = ev.sequential_stats(D18, n=18)
out["full_direct_D_trie_wall_s"] = time.time() - t5

out["full_product_D_trie"] = st_prod
out["full_direct_D_trie"] = st_direct
out["additive_factor_stats"] = add_st
out["factor_n15new"] = {k: st15[k] for k in ("D_size", "Z", "E_a", "target", "C_full", "EC", "Elog", "Ephi", "EH", "R2", "R_phi", "R_J", "R_full", "HminusL")}
out["factor_line123"] = {k: stline[k] for k in ("D_size", "Z", "E_a", "target", "C_full", "EC", "Elog", "Ephi", "EH", "R2", "R_phi", "R_J", "R_full", "HminusL")}

# Checks: exact full-triple vs additive vs brief predictions
pred = {"rank": 6, "D_size": 1617, "hitting_bad": 0,
        "R_phi": 0.8544368358573396, "R2": 0.510422673847386,
        "R_J": 0.399463905340992, "R_full": -0.106428676147787,
        "HminusL": 1.764207812222712}
ours = {"rank": out["rank"], "D_size": st_prod["D_size"], "hitting_bad": out["hitting_bad_brute_all_nonzero"],
        "R_phi": st_prod["R_phi"], "R2": st_prod["R2"], "R_J": st_prod["R_J"],
        "R_full": st_prod["R_full"], "HminusL": st_prod["HminusL"]}
checks = {}
for k, p in pred.items():
    g = ours[k]
    checks[k] = {"our_full_product_trie": g, "brief_prediction": p,
                 "diff": None if k in ("rank", "D_size", "hitting_bad") else g - p,
                 "ok": (g == p) if k in ("rank", "D_size", "hitting_bad") else abs(g - p) < 5e-12}
out["checks_vs_brief_prediction"] = checks

# identity of direct trie vs product trie vs additive arrays
diff_direct_prod = {k: abs(st_direct[k] - st_prod[k]) for k in ("R2", "R_phi", "R_J", "R_full", "HminusL", "E_a", "target", "C_full")}
diff_add_prod = {k: abs(add_st[k] - st_prod[k]) for k in ("R2", "R_phi", "R_J", "R_full", "HminusL", "E_a", "target", "C_full")}
out["max_abs_diff_direct_vs_product"] = diff_direct_prod
out["max_abs_diff_additive_vs_product"] = diff_add_prod
out["level_array_max_abs_diffs"] = {
    "EC": max(abs(a - b) for a, b in zip(st_prod["EC"], add_st["EC"])),
    "Elog": max(abs(a - b) for a, b in zip(st_prod["Elog"], add_st["Elog"])),
    "Ephi": max(abs(a - b) for a, b in zip(st_prod["Ephi"], add_st["Ephi"])),
    "EH": max(abs(a - b) for a, b in zip(st_prod["EH"], add_st["EH"])),
    "direct_vs_product_EC": max(abs(a - b) for a, b in zip(st_direct["EC"], st_prod["EC"])),
    "direct_vs_product_Rphi_level": max(abs(a - b) for a, b in zip(st_direct["Ephi"], st_prod["Ephi"])),
}
# additive scalars from brief predicted factor values
brief_add = {"R_phi": 0.7019461729036891 + 0.1524906629536505,
             "R2": 0.429171462758733 + 0.081251211088653,
             "R_J": 0.31821269425234 + 0.081251211088652,
             "R_full": -0.18767988723644 + 0.081251211088653,
             "HminusL": 1.47017317685226 + 0.2940346353704522}
out["brief_factor_sum"] = brief_add
out["all_checks_ok"] = all(c["ok"] for c in checks.values()) and out["rank"] == 6 and out["hitting_bad_brute_all_nonzero"] == 0 and out["D_direct_equals_product_signed_set"] and out["D_mitm_9_9_equals_8_10"]
out["wall_s"] = time.time() - t0
(OUT / "02_n18new.json").write_text(json.dumps(out, indent=2))
print("D direct", len(D18), "product", len(prod_D), "equal set", out["D_direct_equals_product_signed_set"])
print("full product trie: Rphi", st_prod["R_phi"], "R2", st_prod["R2"], "RJ", st_prod["R_J"], "Rfull", st_prod["R_full"], "H-L", st_prod["HminusL"])
print("additive:        Rphi", add_st["R_phi"], "R2", add_st["R2"], "RJ", add_st["R_J"], "Rfull", add_st["R_full"], "H-L", add_st["HminusL"])
print("direct trie:     Rphi", st_direct["R_phi"], "R2", st_direct["R2"], "RJ", st_direct["R_J"], "Rfull", st_direct["R_full"], "H-L", st_direct["HminusL"])
print("checks", {k: (c["ok"], c["diff"]) for k, c in checks.items()})
print("diff add-prod", out["max_abs_diff_additive_vs_product"])
print("all_checks_ok", out["all_checks_ok"], "wall", round(out["wall_s"], 2))
