#!/usr/bin/env python3
"""Assemble the Phase-64 crystal catalog inputs from prior saved outputs.

Reads only prior artefacts (read-only); writes only this member's outputs/.
Each entry records the basis K (n x n columns in evaluation order), rank, D,
and the saved R2/R_phi/etc values when available, with provenance.
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve()
MEMBER = HERE.parents[1]
PROG = HERE.parents[6]
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)


def load(rel):
    with open(PROG / rel, "r") as f:
        return json.load(f)


entries = []


def add(name, K, n, rank, source, saved, note="", D=None):
    e = {
        "name": name,
        "n": int(n),
        "rank": int(rank),
        "K": [[int(x) % 7 for x in row] for row in K],
        "source": source,
        "saved": saved,
        "note": note,
    }
    if D is not None:
        e["D"] = int(D)
    entries.append(e)


# ---- factors and products from Phase 63 tensor_products.json -------------
t63 = load("runs/phase63/pod_e_entropy/members/c7-e-w1/outputs/tensor_products.json")
F = t63["factors"]
P = t63["products"]


def saved_from_factor(v, extra=None):
    d = {k: v[k] for k in ["D", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full", "HminusL"]}
    d["rank"] = v["rank"]
    if extra:
        d.update(extra)
    return d


add("n3_line_L123", F["K3_line_L123"]["K"], 3, F["K3_line_L123"]["rank"],
    "phase63 tensor_products.json factors.K3_line_L123",
    saved_from_factor(F["K3_line_L123"], {"RJ": 0.08125121108865219, "Rfull": 0.08125121108865302}),
    "n3 hitting line H=(1,2,3); minimum-Rphi crystal")
add("n6_K6_Rphimin", F["K6_Rphimin"]["K"], 6, F["K6_Rphimin"]["rank"],
    "phase63 tensor_products.json factors.K6_Rphimin",
    saved_from_factor(F["K6_Rphimin"]),
    "R_phi-min n6 orbit")
add("n9_C1_Rphimin", F["K9_C1"]["K"], 9, F["K9_C1"]["rank"],
    "phase63 tensor_products.json factors.K9_C1",
    saved_from_factor(F["K9_C1"]),
    "global n9 R_phi minimum (C1)")
add("n12_D153_new", F["K12_D153"]["K"], 12, F["K12_D153"]["rank"],
    "phase63 tensor_products.json factors.K12_D153",
    saved_from_factor(F["K12_D153"]),
    "newest n12 R_phi record (D153, new row space)")

for key, name, note in [
    ("n15_D153_x_line", "n15_new_D153xline", "new n15 record .711579, D459"),
    ("n18_D153_x_K6min", "n18_new_D153xK6min", "new n18 record .855936, D1683"),
    ("n21_D153_x_K9C1", "n21_new_D153xC1", "new n21 record .988771, D6273"),
    ("n24_n12sq", "n24_D153sq", "best n24 additive record 1.118177, D23409"),
    ("n24_n15_x_n9", "n24_D153xlinexC1", "n24 alternative 1.141262, D18819"),
    ("n24_n12_x_K6sq", "n24_D153xK6min2", "n24 alternative 1.152783, D18513"),
    ("n24_K6pow4", "n24_K6min4", "n24 alternative 1.187390, D14641"),
]:
    v = P[key]
    add(name, v["K"], v["n"], v["rank"],
        "phase63 tensor_products.json products.%s" % key,
        saved_from_factor(v), note)


# ---- phase49 rphi_trie_extract: D141, K6min+C1, C1^2, C1^2+line -------
t49 = load("runs/phase49/pod_e_entropy/members/c7-e-w1/outputs/rphi_trie_extract.json")
for key, name, note in [
    ("n12", "n12_D141_old", "old n12 D141 order .569253"),
    ("n15", "n15_K6minxC1", "Phase49-era n15 minimizer .726530, D451"),
    ("n18", "n18_C1sq", "old n18 record .859366, D1681"),
    ("n21", "n21_C1sqxline", "old n21 s=0 baseline / full-shear best 1.011856, D5043"),
]:
    v = t49[key]
    b = v["base"]
    saved = {"D": b["D_size"], "Ea": b["Ea"], "target": b["target"],
             "C_full": b["C_full"], "R2": b["R2"], "R_phi": b["R_phi"],
             "RJ": b["R_J"], "Rfull": b["R_full"], "HminusL": b["HminusL"]}
    add(name, v["K"], v["n"], len(v["K"]),
        "phase49 rphi_trie_extract.json %s" % key,
        saved, note)


# ---- phase61 w2: D153 base and intermediate order .564248 --------------
s61 = load("runs/phase61/pod_e_entropy/members/c7-e-w2/outputs/01_d153_search.json")
v61 = load("runs/phase61/pod_e_entropy/members/c7-e-w2/outputs/02_verify_new.json")
Kbase = s61["baseline"]["K"]
# baseline values from the same output (R2 .3432971489908, Rphi .5650165430524)
add("n12_D153_base", Kbase, 12, s61["baseline"]["rank"],
    "phase61 w2 01_d153_search.json baseline.K",
    {"D": s61["baseline"]["D"], "rank": s61["baseline"]["rank"],
     "R2": s61["baseline"]["R2"], "R_phi": s61["baseline"]["R_phi"],
     "RJ": s61["baseline"]["R_J"], "Rfull": s61["baseline"]["R_full"]},
    "Phase60 D153 base order; Rphi .565017")
# phase61 w2 02_verify_new gives the RREF of the reordered D153 base
add("n12_D153_perm_564248", v61["K_rref"], 12, v61["rank"],
    "phase61 w2 02_verify_new.json K_rref (order_from_D153=%s)" % v61["order_from_D153"],
    {"D": v61["D"], "rank": v61["rank"], "Ea": v61["E_a"], "target": v61["target"],
     "C_full": v61["C_full"], "R2": v61["R2"], "R_phi": v61["R_phi"],
     "RJ": v61["R_J"], "Rfull": v61["R_full"], "EC": v61["EC"]},
    "Phase61 optimized coordinate order of D153 base, Rphi .564248")


# ---- phase46 R2-negative D171 and D149 witnesses ------------------------
v46 = load("runs/phase46/pod_e_entropy/members/c7-e-w2/outputs/02_verify_neg.json")
add("n12_D171_R2neg", v46["K"], 12, 4,
    "phase46 w2 02_verify_neg.json K (RREF of K0 reordered by %s)" % v46["order"],
    {"D": v46["D"], "Ea": v46["E_a"], "target": v46["target"], "C_full": v46["C_full"],
     "R2": v46["R2"], "R_phi": v46["R_phi"], "RJ": v46["R_J"], "Rfull": v46["R_full"],
     "EC": v46["EC"]},
    "D171 R2-.091654 / Rphi+.631184 finite counterexample to R2 positivity")
K0 = [[4, 5, 0, 5, 2, 1, 1, 3, 4, 4, 0, 0],
      [5, 3, 4, 5, 5, 6, 5, 3, 1, 2, 0, 0],
      [0, 0, 0, 0, 0, 0, 1, 2, 3, 2, 0, 0],
      [0, 0, 0, 0, 0, 0, 5, 0, 0, 1, 2, 3]]
K149 = [r[:] for r in K0]
assert K149[3][7] == 0
K149[3][7] = 5
add("n12_D149_R2neg", K149, 12, 4,
    "phase46 w1 n12_d171_search edit row3 col7 0->5 of K0; saved best_R2 row",
    {"D": 149, "R2": -0.012314902274765949, "R_phi": 0.6582381080606758,
     "RJ": -0.05320755704880886, "Rfull": -0.09618511177123912,
     "HminusL": 1.176138541481809},
    "D149 R2-.012315 / Rphi+.658238")


# ---- phase27 n6 variants: K, K*, R2-min orbit ---------------------------
s27 = load("runs/phase27/pod_e_entropy/members/c7-e-w2/outputs/01_scan_hitting_planes.json")
def n6_entry(tag, label, note, keyname):
    v = s27["summary"][keyname]
    add(label, [v["v1"], v["v2"]], 6, 2,
        "phase27 w2 01_scan_hitting_planes.json summary.%s v1/v2" % keyname,
        {"D": v["Hcube_size"], "Ea": v["E_a"], "target": v["target"],
         "C_full": v["C_full"], "R2": v["R2"], "R_phi": v["R_phi"],
         "RJ": v["R_J"], "Rfull": v["R_full"]},
        note)
n6_entry("K6_lead", "n6_K6_lead", "n6 K crystal: R_full<0 witness, Rphi .328820, R2 .190253", "min_R_full")
n6_entry("K6_star", "n6_Kstar", "n6 K* crystal: R_J<0 witness, Rphi .328195, R2 .030747", "min_R_J")
n6_entry("K6_R2min", "n6_R2min_orbit5", "n6 R2-min orbit5, R2 .021955, Rphi .327422", "min_R2")


# ---- n9 local R_phi crystals from Phase 35 / Phase 48 ------------------
g35 = load("runs/phase35/pod_e_entropy/members/c7-e-w1/outputs/grassmann_n9.json")
add("n9_n9best_R2min", g35["hillclimb"]["R2"]["final_K"], 9, 3,
    "phase35 w1 grassmann_n9.json hillclimb.R2.final_K",
    {"D": g35["hillclimb"]["R2"]["final"]["D_size"],
     "Ea": g35["hillclimb"]["R2"]["final"]["Ea"],
     "target": g35["hillclimb"]["R2"]["final"]["target"],
     "R2": g35["hillclimb"]["R2"]["final"]["R2"],
     "R_phi": g35["hillclimb"]["R2"]["final"]["R_phi"],
     "RJ": g35["hillclimb"]["R2"]["final"]["R_J"],
     "Rfull": g35["hillclimb"]["R2"]["final"]["R_full"],
     "HminusL": g35["hillclimb"]["R2"]["final"]["HminusL"]},
    "n9best R2-min plane, R2 .006291, Rphi .516432")
add("n9_local_Rphi_464076", g35["hillclimb"]["R_phi"]["final_K"], 9, 3,
    "phase35 w1 grassmann_n9.json hillclimb.R_phi.final_K",
    {"D": g35["hillclimb"]["R_phi"]["final"]["D_size"],
     "Ea": g35["hillclimb"]["R_phi"]["final"]["Ea"],
     "target": g35["hillclimb"]["R_phi"]["final"]["target"],
     "R2": g35["hillclimb"]["R_phi"]["final"]["R2"],
     "R_phi": g35["hillclimb"]["R_phi"]["final"]["R_phi"],
     "RJ": g35["hillclimb"]["R_phi"]["final"]["R_J"],
     "Rfull": g35["hillclimb"]["R_phi"]["final"]["R_full"],
     "HminusL": g35["hillclimb"]["R_phi"]["final"]["HminusL"]},
    "n9 local R_phi hillclimb .464076")
# localRphi444 rows from Phase48 w4 README
add("n9_local_Rphi_444148",
    [[1, 0, 0, 4, 5, 2, 4, 4, 6],
     [0, 1, 0, 2, 4, 0, 6, 0, 6],
     [0, 0, 1, 0, 0, 0, 4, 0, 5]], 9, 3,
    "phase48 w4 README C3 rows (also phase48 w4 coset_opt plane C3_n9Rphimin)",
    {"Ea": 2.6841010303153956, "target": 1.5805667268391328,
     "R2": 0.26692902997935586, "R_phi": 0.444148282113},
    "n9 local R_phi plane .444148, R2 .266929")
# local .464045 rows from Phase35 w2 best_rows
add("n9_local_Rphi_464045",
    [[1, 0, 0, 6, 0, 6, 6, 3, 5],
     [0, 1, 0, 3, 1, 5, 1, 0, 2],
     [0, 0, 1, 3, 2, 3, 3, 5, 6]], 9, 3,
    "phase35 w2 01_grassmann_search.json SA best_rows (n9best R_phi objective)",
    {"R2": 0.26129419735793125, "R_phi": 0.4640451913723733,
     "RJ": 0.1693648087921542},
    "n9 local R_phi .464045")


# ---- verify sources of constructed products later in 01 script ----------
cat = {
    "program": "Shannon C7 first-principles program",
    "phase": 64,
    "member": "c7-e-w2",
    "description": "Known u1 linear-code R_phi crystals n=3..24 plus n6/n9 variants and n9 coset vertices.",
    "entries": entries,
}
with open(OUT / "catalog_inputs.json", "w") as f:
    json.dump(cat, f, indent=1)
print("wrote", OUT / "catalog_inputs.json", "entries", len(entries))
for e in entries:
    print(e["name"], "n", e["n"], "rank", e["rank"], "K rows", len(e["K"]))
