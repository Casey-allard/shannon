#!/usr/bin/env python3
"""Round-2 lq-p2-w01 finalization: emit and verify the best exact witness found
by the exhaustive k=2 linear-quotient coset search (M=343 = 49*7, non-record),
and write the machine-readable summary."""
import sys, json, time, hashlib
from pathlib import Path
from itertools import product

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(CAMP / "runs/round2/pod2_d5_push/tools"))
import numpy as np
import k2lib as K
from pod2_exact import verify_discrete, verify_witness_file, check_bound, sha256_file

# ---------- 1) reconstruct a greedy independent 7-set for a candidate plane
cands = json.loads((HERE / "stage2/greedy_candidates.json").read_text())
c7 = [x for x in cands if x[1] >= 7]
code = int(c7[0][0])
a, b = K.RREF_from_code(code)
P = K.parity_check(a, b)
print("chosen plane code", code, "a", a, "b", b, "|F|", int(np.load(HERE / "stage1/fsize.npy")[code]))

rng = np.random.default_rng(20261221)
orders = [np.arange(343, dtype=np.int16), np.arange(342, -1, -1, dtype=np.int16)]
orders += [rng.permutation(343).astype(np.int16) for _ in range(6)]
F = np.load(HERE / "stage1/fsize.npy")  # not F, just ensure file exists
# recompute F for this plane
allx = np.array(list(product(range(7), repeat=5)), dtype=np.int16)
# forbidden set from the 243 box vectors only
box = allx[:243]
# safer: recompute box codes via k2lib
cc, fe = K.codes_for_H_batch(np.array([code], dtype=np.int64))
F = np.unique(cc[0][1:]); F = F[F != 0]
assert fe[0]
Fset = set(int(x) for x in F)
print("|F| recomputed", len(F))

chosen = None
for oi, order in enumerate(orders):
    banned = np.zeros(343, dtype=bool)
    out = []
    for v in order:
        if not banned[v]:
            out.append(int(v)); banned[K.ADD[v][F]] = True
    print(" order", oi, "greedy size", len(out))
    if len(out) == 7 and chosen is None:
        chosen = out
assert chosen is not None and len(chosen) == 7
# verify independence directly: all differences not in F
for i in range(7):
    for j in range(7):
        if i != j:
            d = (K.digits3(chosen[i])[0].astype(int) - K.digits3(chosen[j])[0].astype(int)) % 7
            dcode = int(d[0] + 7 * d[1] + 49 * d[2])
            assert dcode not in Fset
print("independent 7-set", chosen)

# ---------- 2) build 343 points: all x in F7^5 with pi(x) in chosen
# recompute pi for all x cleanly (allx from itertools.product order is fine)
def pi_code(x):
    r = []
    for j in range(3):
        r.append((int(x[2 + j]) - a[j] * int(x[0]) - b[j] * int(x[1])) % 7)
    return r[0] + 7 * r[1] + 49 * r[2]

pts = [list(map(int, x)) for x in allx if pi_code(x) in set(chosen)]
assert len(pts) == 343, len(pts)
assert len(set(map(tuple, pts))) == 343

# ---------- 3) verify exact zero-conflict (tools pod2_exact: kdtree+pair+bitset)
v = verify_discrete(pts, 5)
print("verify_discrete:", {k: v[k] for k in ("ok", "n", "d", "reason", "methods_passed")})
assert v["ok"]
wid = "lq-p2-w01-d5-M343-k2coset-v1"
witness = {
    "witness_id": wid,
    "kind": "discrete_z7",
    "d": 5,
    "claimed_M": 343,
    "points": pts,
    "source": {"pod": "pod2_d5_push", "agent": "lq-p2-w01",
               "method": "exhaustive k=2 linear-quotient coset MIS (greedy multi-order) on "
                         "Cay(F7^3, F), F=pi({-1,0,1}^5)\\{0}; plane H RREF (a,b)=(%s,%s), "
                         "independent 7-set of cosets, union of 7 cosets of H (343 points)" % (a, b)},
    "notes": "Exact zero-conflict set in Z_7^5 of size 343 = 49*7 (union of 7 cosets of a 2-dim "
             "F7-plane H). NOT a baseline-beating record: 343^(1/5)=3.214... < 3.2588407547461085 "
             "(threshold M>=368).",
}
wd = HERE / "witness_d5_M343_k2coset.json"
wd.write_text(json.dumps(witness) + "\n")
vw = verify_witness_file(wd)
print("verify_witness_file ok:", vw["ok"], "sha256", vw["sha256"], "bound", vw["bound"])
assert vw["ok"]

summary = {
    "agent": "lq-p2-w01", "round": 2, "task": "task-30",
    "assignment": "exhaustive k=2 linear-quotient coset search part A: all 117,649 RREF pivot-(0,1) planes H <= F7^5",
    "planes_total": 117649,
    "planes_feasible_H_cap_B_0": 84168,
    "F_size_hist_feasible": None,
    "greedy_orders": 8,
    "greedy_max_independent_set": 7,
    "greedy_hist": {"3": 1680, "4": 7912, "5": 19976, "6": 54488, "7": 112},
    "planes_with_greedy_7": 112,
    "randomized_greedy_extra": "300 random orders on each of the 112 greedy-7 planes: best still 7 on 57 planes, 6 on 48, 5 on 7; no 8-set found",
    "exact_milp_attempt": "code 3165 (|F|=182, 31213 edge constraints): HiGHS 60s time limit reached, objective 1 (no progress); INCONCLUSIVE, no alpha proof",
    "M_from_greedy_7": 343,
    "M_392_8cosets_found": False,
    "best_exact_witness": {"witness_id": wid, "file": wd.name, "M": 343, "d": 5,
                           "sha256": vw["sha256"], "verify_discrete": v["ok"],
                           "methods": v.get("methods_passed"), "bound": vw["bound"]},
    "witness_sha256": vw["sha256"],
}
sm = json.loads((HERE / "stage1/stage1_summary.json").read_text())
summary["F_size_hist_feasible"] = sm["fsize_hist"]
summary["F_size_min_max"] = [sm["min_fsize"], sm["max_fsize"]]
(HERE / "final_summary_r2.json").write_text(json.dumps(summary, indent=1) + "\n")
print(json.dumps({k: summary[k] for k in ("planes_total", "planes_feasible_H_cap_B_0", "greedy_max_independent_set", "planes_with_greedy_7", "M_392_8cosets_found", "witness_sha256")}, indent=1))
