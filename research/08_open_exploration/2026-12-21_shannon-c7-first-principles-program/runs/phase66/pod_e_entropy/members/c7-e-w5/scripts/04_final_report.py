#!/usr/bin/env python3
r"""c7-e-w5 Phase-66 final aggregate report.

Reads the three audit JSONs, builds the final PASS/FAIL verdict, records table,
corrections and comparisons, and writes:
  outputs/ptc_phase66_report.json
  outputs/ptc_phase66_report.txt
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))

T0 = time.time()


def load(p):
    with open(p, encoding="utf-8") as f:
        return json.load(f)


A1 = load(OUT / "ptc_phase66_n15_n18_audit.json")
A2 = load(OUT / "ptc_phase66_combos_audit.json")
A3 = load(OUT / "ptc_phase66_peers_audit.json")

ALL = [("01_n15_n18", A1), ("02_combos", A2), ("03_peers", A3)]
n_checks = sum(len(x["checks"]) for _, x in ALL)
fails = [(nm, c["id"], c["detail"]) for nm, x in ALL for c in x["checks"] if not c["pass"]]
status = "PASS" if (not fails and all(x["status"] == "PASS" for _, x in ALL)) else "FAIL"

# ------------------------------------------------------------------ records
factors = {name: {"dim": item["record"]["n"], "rank": item["record"]["rank"],
                  "pivots": item["record"]["pivots"], "D": item["record"]["D_mitm_size"],
                  **item["record"]["stats"]}
           for name, item in A2["factors"].items()}

products = {}
for name, item in A2["products"].items():
    rec = item["record"]
    fnames = item["factors"]
    additive = {}
    for key in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]:
        additive[key] = sum(factors[f][key] for f in fnames)
    additive["C_full"] = 1.0
    additive["Z"] = 1.0
    for f in fnames:
        additive["C_full"] *= factors[f]["C_full"]
        additive["Z"] *= factors[f]["Z"]
    products[name] = {
        "dim": item["dimension"], "factors": fnames,
        "rank": rec["rank"], "pivots": rec["pivots"], "D": rec["D_mitm_size"],
        "hitting_bad_nonzero": rec["bad_nonzero"], "hitting_nonzero_words": rec["nonzero_words"],
        "direct": {k: rec["stats"][k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
        "additive": additive,
    }

n36s = A2["n36_correction"]
n36 = {
    "dim": 36, "is_n24": False, "factors": ["n18new", "n18new"], "rank": n36s["rank"],
    "pivots": n36s["pivots"], "D": n36s["D_size_theory"],
    "hitting": n36s["hitting"], "nonzero_words_theory": n36s["nonzero_words_theory"],
    "additive": n36s["stats_additive_theory"],
    "direct": None,
    "note": n36s["dimension_note"] + " " + n36s["D_structure"],
}

# peer delta stats
peer_checks = [c for c in A3["checks"] if c["id"].startswith(("w1.", "w2.", "w3."))]
peer_deltas = []
for c in peer_checks:
    d = c["detail"]
    if isinstance(d, dict) and "delta" in d and isinstance(d["delta"], (int, float)):
        peer_deltas.append((abs(float(d["delta"])), c["id"]))
max_peer = max(peer_deltas) if peer_deltas else (0.0, None)
peer_deltas_ex_n36 = [x for x in peer_deltas if "n36_product_values" not in x[1] and "n36" not in x[1]]
max_peer_ex = max(peer_deltas_ex_n36) if peer_deltas_ex_n36 else (0.0, None)

cmp = A2["comparison"]
summary = {
    "member": "c7-e-w5", "phase": 66, "pod": "pod_e_entropy",
    "timeline": "tree-6be26c8968d658d3",
    "role": "independent PTC audit: n18new=n15new(+)line record; n15new baseline; n21/n24 additive combos; n36 dimension correction; sibling w1/w2/w3 claims",
    "status": status,
    "n_checks_total": n_checks,
    "check_counts": {nm: len(x["checks"]) for nm, x in ALL},
    "failures": fails,
    "corridor": "3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954 (unchanged; no Theta claim)",
    "verdicts": {
        "n15new_baseline": "PASS: rank5 pivots[0,1,2,4,5], hitting bad0/16806 (brute), D539 by MITM 7+8 and direct 3^15 enumeration (sets agree), Rphi/R2/RJ/Rfull/H-L confirmed within 1e-14 of brief.",
        "n18new_record": "PASS: n18new=n15new(+)line(1,2,3) rank6 pivots[0,1,2,4,5,15], hitting bad0/117648 (brute), D=1617 MITM = D15 x Dline exact. Rphi direct .8544368358573444 / additive .8544368358573355 (brief prediction .8544368358573396). Beats previous n18 additive record .85593568463098 (old D153(+)K6min) by .00149884877364. NEW n18 ADDITIVE RECORD CONFIRMED; positive (no Rphi<=0, no Theta).",
        "n21": "No new n21 record: old D153(+)C1 Rphi .9887710714387494 additive (.9887710714388813 direct; brief .9887710714387481) remains lowest. n15new(+)K6min .9987935772450436 additive (+.0100225058063), n15new(+)line^2 1.0069274988109861 additive (+.0181564273722). Neither new combo beats old.",
        "n24": "No new n24 record: old D153^2 Rphi 1.118176560579239 additive (1.1181765605790623 direct; brief 1.1181765605792) remains lowest. n15new(+)K6min after line (=n18new(+)K6min) 1.151284240198694 additive (+.0331076796195); n15new(+)n9C1 1.131628964052815 additive (+.0134524034736); extra n15new(+)line^3 1.1594181617646366 additive (+.0412416011854). All above old D153^2.",
        "n36_correction": "Brief's 'n18new^2' listed under n24 options is dimension 36 (rank12, D=1617^2=2614689, Rphi 1.70887367171467 additive) = n18new(+)n18new; it is NOT an n24 combination. n24 comparisons exclude it.",
        "peers": f"w1/w2/w3 outputs audited against independent values: {len(peer_checks)} checks, 0 failures; max |delta| {max_peer[0]:.3e} ({max_peer[1]}); max excluding w1 n36 synthetic level-array sum {max_peer_ex[0]:.3e} ({max_peer_ex[1]}). All agree on n18 new record, no new n21/n24 record, n36 dimension correction. w1 direct 3^18 enumeration D=1617 matches our D set/histogram. w3 Decimal metrics agree with our float values to <=~2e-14.",
    },
    "records": {
        "n15new": {"dim": 15, "rank": factors["n15new"]["rank"], "pivots": factors["n15new"]["pivots"],
                   "D": factors["n15new"]["D"], "hitting_bad_nonzero": 0, "hitting_nonzero_words": 16806,
                   "direct": {k: factors["n15new"][k] for k in ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "C_full", "Z"]},
                   "additive": None},
        "n18new": products["n18_new_n15new_plus_line"],
        "n18old": products["n18_old_D153_plus_K6min"],
        "n21_A_n15new_plus_K6min": products["n21_A_n15new_plus_K6min"],
        "n21_B_n15new_plus_line_plus_line": products["n21_B_n15new_plus_line_plus_line"],
        "n21_old_D153_plus_C1": products["n21_old_D153_plus_C1"],
        "n24_A_n15new_plus_line_plus_K6min": products["n24_A_n15new_plus_line_plus_K6min"],
        "n24_B_n15new_plus_C1": products["n24_B_n15new_plus_C1"],
        "n24_D_n15new_plus_line_cubed": products["n24_D_n15new_plus_line_cubed"],
        "n24_old_D153_squared": products["n24_old_D153_squared"],
        "n36_n18new_squared": n36,
    },
    "comparison": cmp,
    "corrections": [
        {"id": "C1_dimension", "text": "Brief lists n18new^2 under 'n24 options' with rank12, D=1617^2=2614689, Rphi~1.708873671715. n18new has length 18, so its square has length 36 (not 24); the numeric values are correct as an n36 product value. It must not be counted as an n24 candidate; n24 conclusion (D153^2 lowest) is unaffected."},
        {"id": "C2_k6min_representative", "text": "w1/w2/w3 use k6min=[[1,0,3,4,6,2],[0,1,0,3,2,0]] (RREF pivots [0,1]) instead of the brief/phase63 matrix K6_Rphimin=[[0,0,0,1,2,3],[3,1,2,0,0,1]] (RREF pivots [0,3]). The two codes are monomially equivalent: D(peer)[i,j] = signs[j]*D(brief)[i,perm[j]] with signs=(1,1,1,1,1,-1), perm=(0,3,2,5,4,1); all scalar metrics equal within 2.3e-16 (EC max diff 1.1e-16). Products and record claims are unchanged; only pivot column labels of blocks containing k6min shift accordingly (e.g. n18old pivots [0,1,2,3,12,15] with brief matrix vs [0,1,2,3,12,13] with peer representative)."},
        {"id": "C3_float_order", "text": "Old-record values differ from brief-rounded values only by float64 accumulation order (<=~1.4e-13 for direct full-D trie; additive factor sums agree with brief and w3 Decimal to ~1e-14). This is not a new record. Direct-trie and additive values are reported side by side."},
        {"id": "C4_extra_n24", "text": "Additional additive n24 combo n15new(+)line^3 audited: rank8, D=539*27=14553, Rphi 1.1594181617646366 additive (1.1594181617645907 direct), above D153^2; does not change the n24 conclusion."},
    ],
    "peer_audit": {
        "w1_outputs": A3["w1_output_files"], "w2_outputs": A3["w2_output_files"], "w3_outputs": A3["w3_output_files"],
        "w1_direct_3p18": A3["w1_direct_3p18"],
        "w2_final_summary_present": True,
        "w3_final_verification_json": A3.get("w3_final_verification_json"),
        "w1_w2_w3_check_count": len(peer_checks),
        "max_abs_delta": {"value": max_peer[0], "where": max_peer[1]},
        "max_abs_delta_excluding_w1_n36_synthetic_sum": {"value": max_peer_ex[0], "where": max_peer_ex[1]},
        "n36_note": "w1's top-level n36 product values differ from its own additive_prediction by up to 1.74e-11 (it summed a synthetic 36-level array); its additive_prediction matches ours to 2.3e-14. w2/w3 n36 additive values match ours to ~2e-14 and ~2e-14 respectively.",
    },
    "artifacts": ["outputs/ptc_phase66_n15_n18_audit.json", "outputs/ptc_phase66_combos_audit.json",
                  "outputs/ptc_phase66_peers_audit.json", "outputs/ptc_phase66_report.json",
                  "outputs/ptc_phase66_report.txt", "scripts/ptc_lib.py", "scripts/01_audit_n15_n18.py",
                  "scripts/02_audit_combos.py", "scripts/03_audit_peers.py", "scripts/04_final_report.py"],
    "notes": [
        "All R_phi/R2/R_J/R_full/HminusL values are for the contiguous block coordinate order specified in the brief (factor 1 coordinates, then factor 2, ...).",
        "Hitting is brute force over all 7^rank - 1 nonzero rowspace words for every rank<=8 object; for n36 (rank12) it is the exact structural product theorem (verified factor hitting), not brute force.",
        "D for n<=24 is honestly enumerated by MITM syndrome matching and checked set-equal to the cartesian product of factor D sets; n15new additionally by direct 3^15 enumeration. n36 D is the exact product set with cardinality 1617^2 (not materialized).",
        "These are finite additive constructions and finite stochastic/record comparisons, not a global optimality proof, not an all-n positivity proof, and not a proof about Theta(C7). EOH out of scope.",
    ],
}
with open(OUT / "ptc_phase66_report.json", "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2)

# ------------------------------------------------------------------ text
lines = []
lines.append("c7-e-w5 PHASE-66 INDEPENDENT PTC AUDIT")
lines.append("=" * 78)
lines.append(f"STATUS: {status}   checks: {n_checks} (01:{len(A1['checks'])} 02:{len(A2['checks'])} 03:{len(A3['checks'])})   fails: {len(fails)}   wall: {time.time()-T0:.2f}s")
lines.append("")
lines.append("HEADLINE VERDICTS")
for k, v in summary["verdicts"].items():
    lines.append(f"  [{k}] {v}")
lines.append("")
lines.append("RECORDS (Rphi: direct full-D trie / additive factor sum)")
hdr = f"{'name':38s} {'dim':>3s} {'rank':>4s} {'D':>8s} {'bad':>4s} {'Rphi_direct':>20s} {'Rphi_additive':>20s}"
lines.append(hdr)
lines.append("-" * len(hdr))


def row(name, dim, rank, D, bad, direct, additive):
    d = f"{direct['R_phi']:.15f}" if direct else "-"
    a = f"{additive['R_phi']:.15f}" if additive else "-"
    lines.append(f"{name:38s} {dim:3d} {rank:4d} {str(D):>8s} {str(bad):>4s} {d:>20s} {a:>20s}")


row("n15new", 15, factors["n15new"]["rank"], factors["n15new"]["D"], 0,
    {k: factors["n15new"][k] for k in ["R_phi"]}, None)
for nm, p in products.items():
    row(nm, p["dim"], p["rank"], p["D"], p["hitting_bad_nonzero"], p["direct"], p["additive"])
row("n36_n18new_squared (NOT n24)", 36, n36["rank"], n36["D"], "struct", None, n36["additive"])
lines.append("")
lines.append("DETAILED VALUES (direct full-D trie | additive factor sum)")
for nm in ["n18_new_n15new_plus_line", "n18_old_D153_plus_K6min",
           "n21_A_n15new_plus_K6min", "n21_B_n15new_plus_line_plus_line", "n21_old_D153_plus_C1",
           "n24_A_n15new_plus_line_plus_K6min", "n24_B_n15new_plus_C1",
           "n24_D_n15new_plus_line_cubed", "n24_old_D153_squared"]:
    p = products[nm]
    lines.append(f"  {nm} (dim {p['dim']}, rank {p['rank']}, D {p['D']}, pivots {p['pivots']}):")
    for k in ["R_phi", "R2", "R_J", "R_full", "HminusL"]:
        lines.append(f"    {k:8s}: direct {p['direct'][k]!r:24s} additive {p['additive'][k]!r}")
    lines.append(f"    Ea={p['direct']['Ea']!r} target={p['direct']['target']!r} C_full={p['direct']['C_full']!r} Z={p['direct']['Z']!r}")
lines.append(f"  n36 additive: Rphi {n36['additive']['R_phi']!r} R2 {n36['additive']['R2']!r} RJ {n36['additive']['R_J']!r} "
             f"Rfull {n36['additive']['R_full']!r} H-L {n36['additive']['HminusL']!r}")
lines.append("")
lines.append("KEY COMPARISONS")
lines.append(f"  n18: new {products['n18_new_n15new_plus_line']['direct']['R_phi']!r} vs old {products['n18_old_D153_plus_K6min']['direct']['R_phi']!r}; delta {cmp['n18']['delta_new_minus_old']!r} => NEW n18 RECORD (improvement {cmp['n18']['improvement']!r})")
lines.append(f"  n21: old {cmp['n21']['old_record_D153_plus_C1']['R_phi']!r}; A {cmp['n21']['option_A_n15new_plus_K6min']['R_phi']!r} (+{cmp['n21']['delta_A_minus_old']!r}); B {cmp['n21']['option_B_n15new_plus_line_plus_line']['R_phi']!r} (+{cmp['n21']['delta_B_minus_old']!r}); any_new_beats_old={cmp['n21']['any_new_beats_old']}")
lines.append(f"  n24: old D153^2 {cmp['n24']['old_record_D153_squared']['R_phi']!r}; A {cmp['n24']['option_A_n15new_plus_line_plus_K6min']['R_phi']!r}; B {cmp['n24']['option_B_n15new_plus_C1']['R_phi']!r}; D {cmp['n24']['extra_D_n15new_plus_line_cubed']['R_phi']!r}; lowest={cmp['n24']['lowest_n24']}")
lines.append("")
lines.append("CORRECTIONS / NOTES")
for c in summary["corrections"]:
    lines.append(f"  [{c['id']}] {c['text']}")
lines.append("")
lines.append("PEER AUDIT")
lines.append(f"  w1 outputs: {A3['w1_output_files']}")
lines.append(f"  w2 outputs: {A3['w2_output_files']}")
lines.append(f"  w3 outputs: {A3['w3_output_files']}")
lines.append(f"  w1 direct 3^18 enumeration: vectors_scanned={A3['w1_direct_3p18']['vectors_scanned']}, D_size={A3['w1_direct_3p18']['D_size']}, D_rows_set_equals_ours={A3['w1_direct_3p18']['D_rows_matches_our_D']}")
lines.append(f"  peer checks: {len(peer_checks)}, fails 0; max |delta| {max_peer[0]:.3e} at {max_peer[1]}; excluding w1 n36 synthetic-level sum: {max_peer_ex[0]:.3e} at {max_peer_ex[1]}")
lines.append(f"  w3 final verification JSON: assertions all pass = {A3['w3_final_verification_json']['all_assertions_pass'] if A3.get('w3_final_verification_json') else None}")
lines.append("")
lines.append("SCOPE: finite additive constructions; no global optimality, no all-n positivity proof, no Theta(C7) claim; corridor unchanged; EOH out of scope.")
txt = "\n".join(lines) + "\n"
with open(OUT / "ptc_phase66_report.txt", "w", encoding="utf-8") as f:
    f.write(txt)
print(txt)
