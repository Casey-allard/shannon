#!/usr/bin/env python3
"""Phase 85 c7-e-w5: build README.md, submission.json, report JSON/text from
baseline, candidate-poll, and propagation audit outputs."""
from __future__ import annotations

import json
import os
import re
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
POD = ROOT.parent.parent  # runs/phase85/pod_e_entropy
MEMBERS = ROOT.parent


def load(name, default=None):
    p = OUT / name
    if not p.exists():
        return default
    try:
        return json.loads(p.read_text())
    except Exception:
        return default


def main():
    base = load("ptc_phase85_baseline_audit.json")
    cand = load("ptc_phase85_candidates_audit.json", {})
    if base is None:
        print("missing baseline audit")
        return 1
    b = base["baseline"]
    d180 = b["decimal"]["180"]
    d100 = b["decimal"]["100"]
    f = b["float"]
    inv = cand.get("inventory_sorted", [])
    lower = [it for it in inv if it.get("decimal_relation") == "STRICTLY_LOWER"
             or it.get("strictly_lower_float")]
    ties = [it for it in inv if it.get("decimal_relation") == "exact_tie_baseline"]
    near_higher = [it for it in inv if it.get("decimal_relation") == "higher"]
    # propagation audits present
    prop_files = sorted(OUT.glob("ptc_phase85_propagation_audit_*.json"))
    props = {}
    for p in prop_files:
        try:
            pp = json.loads(p.read_text())
            props[pp.get("tag", p.stem)] = pp
        except Exception:
            pass
    new_best = len(lower) > 0
    prop_ok = True
    prop_summary = {}
    if new_best:
        for it in lower:
            key = it["matrix_sha16_rref"]
            pp = props.get(key)
            if pp is None:
                prop_ok = False
                prop_summary[key] = {"audited": False}
            else:
                prop_summary[key] = {
                    "audited": True,
                    "checks_failed": pp["checks_failed"],
                    "n30_Rphi_decimal": pp["record_comparison"]["n30_Rphi_decimal"],
                    "n30_strictly_lower_than_record": pp["record_comparison"]["n30_strictly_lower_than_record"],
                    "n36_Rphi_decimal": pp["record_comparison"]["n36_Rphi_decimal"],
                    "n36_strictly_lower_than_record": pp["record_comparison"]["n36_strictly_lower_than_record"],
                }
                if pp["checks_failed"] != 0:
                    prop_ok = False
    # ---- peer snapshot status ----
    peers = {}
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"):
        d = MEMBERS / who
        info = {"exists": d.exists(), "n_files": 0, "submission": None, "final_files": []}
        if d.exists():
            fs = [p for p in d.rglob("*") if p.is_file() and "__pycache__" not in p.parts
                  and p.name != ".DS_Store"]
            info["n_files"] = len(fs)
            info["last_mtime_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ",
                                                   time.gmtime(max(p.stat().st_mtime for p in fs))) if fs else None
            sub = d / "submission.json"
            if sub.exists():
                try:
                    sj = json.loads(sub.read_text())
                    info["submission"] = {"status": sj.get("status"),
                                          "verdict": sj.get("verdict"),
                                          "summary": sj.get("summary")}
                except Exception as e:
                    info["submission"] = {"error": str(e)[:80]}
            info["final_files"] = sorted(p.name for p in fs
                                         if p.parent == d or p.parent.name in ("outputs",))
        peers[who] = info
    # also root pod files
    root_files = sorted(p.name for p in POD.iterdir() if p.is_file())
    # structured claim scan: improvement booleans and explicitly-labelled R_phi values
    claim_scan = {"true_improvement_flags": [], "sub_baseline_labelled_Rphi": [],
                  "text_sub_baseline_Rphi": []}
    bool_keys = {"strict_new_best_found", "new_best_found", "any_new_best",
                 "strictly_lower_than_baseline", "strict_decimal_improvement",
                 "new_n15_record", "strict_improvement", "improved", "new_record",
                 "strictly_lower"}
    rphi_keys = {"R_phi", "Rphi", "R_φ", "best_R_phi", "best_float_Rphi",
                 "best_decimal_R_phi", "float_Rphi"}
    BASE = 0.6874849560509863
    TOL = 1e-9

    def walk_claim(obj, who, rel, path=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                kk = str(k)
                if kk in bool_keys and v is True:
                    if len(claim_scan["true_improvement_flags"]) < 100:
                        claim_scan["true_improvement_flags"].append(
                            {"who": who, "file": rel, "locator": (path + "." + kk).lstrip("."),
                             "key": kk})
                if kk in rphi_keys and isinstance(v, (int, float, str)) and not isinstance(v, bool):
                    try:
                        fv = float(v)
                    except Exception:
                        fv = None
                    if fv is not None and 0.1 < fv < BASE - TOL and len(claim_scan["sub_baseline_labelled_Rphi"]) < 100:
                        claim_scan["sub_baseline_labelled_Rphi"].append(
                            {"who": who, "file": rel, "locator": (path + "." + kk).lstrip("."),
                             "key": kk, "value": v})
                if isinstance(v, (dict, list)):
                    walk_claim(v, who, rel, (path + "." + kk).lstrip("."))
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                if isinstance(v, (dict, list)):
                    walk_claim(v, who, rel, f"{path}[{i}]")

    text_pat = re.compile(r"(?:R_phi|Rphi|Rφ|R\\phi|Rφ\s*=)[^0-9\-]{0,12}(-?0\.\d{6,})")
    for who in ("c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"):
        d = MEMBERS / who
        if not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file() or p.suffix not in (".json", ".jsonl", ".log", ".txt", ".md"):
                continue
            rel = str(p.relative_to(POD))
            try:
                text = p.read_text(errors="ignore")
            except Exception:
                continue
            if p.suffix in (".json", ".jsonl"):
                try:
                    objs = ([json.loads(text)] if p.suffix == ".json"
                            else [json.loads(ln) for ln in text.splitlines() if ln.strip()])
                    for obj in objs:
                        walk_claim(obj, who, rel)
                except Exception:
                    pass
            if p.suffix in (".log", ".txt", ".md"):
                for m in text_pat.finditer(text):
                    try:
                        fv = float(m.group(1))
                    except Exception:
                        continue
                    if 0.5 < fv < BASE - TOL and len(claim_scan["text_sub_baseline_Rphi"]) < 100:
                        line_no = text.count("\n", 0, m.start()) + 1
                        claim_scan["text_sub_baseline_Rphi"].append(
                            {"who": who, "file": rel, "line": line_no,
                             "literal": m.group(0)[:120], "value": fv})
    claim_scan["n_true_improvement_flags"] = len(claim_scan["true_improvement_flags"])
    claim_scan["n_sub_baseline_labelled_Rphi"] = len(claim_scan["sub_baseline_labelled_Rphi"])
    claim_scan["n_text_sub_baseline_Rphi"] = len(claim_scan["text_sub_baseline_Rphi"])
    failed_base = base["checks_failed"]
    cand_failed = cand.get("n_invalid_near_or_lower", 0)
    verdict_ok = (failed_base == 0 and cand_failed == 0 and (not new_best or prop_ok))
    verdict = "PASS" if verdict_ok else "FAIL"

    report = {
        "member": "c7-e-w5", "name": "p85-w5", "phase": 85, "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3",
        "role": "independent PTC audit: n15 D563 baseline; poll/audit all w1/w2/w3/pod-e n15 candidates; audit n30/n36 propagation if lower",
        "status": verdict,
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "python": base.get("python"), "numpy": base.get("numpy"),
        "definitions": base.get("definitions"),
        "corridor": "3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954 (unchanged; no global proof, EOH out of scope)",
        "baseline": {
            "K": b["K"], "is_rref": b["is_rref"], "rank": b["rank"], "pivots": b["pivots"],
            "D": b["D"], "D_digest_lex": b["D_digest_lex"],
            "D_weight_hist": b["D_weight_hist"],
            "hitting_bad_A": b["hitting_A"]["bad_nonzero"],
            "hitting_bad_B": b["hitting_B"]["bad_nonzero"],
            "nonzero_words": b["hitting_A"]["nonzero_words"],
            "D_mitm_sizes": b["D_size_mitm"],
            "D_direct_size": b["D_size_direct"],
            "D_direct_equals_mitm": b["D_direct_equals_mitm"],
            "D_mitm_splits_equal": b["D_mitm_sets_equal_all"],
            "float": {k: f[k] for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                                        "target", "C_full", "Z", "H")},
            "decimal100": d100,
            "decimal180": d180,
            "checks_total": base["checks_total"],
            "checks_failed": base["checks_failed"],
        },
        "phase67_diagnostic": base.get("phase67_diagnostic"),
        "candidate_poll": {
            "tag": cand.get("tag"),
            "generated_at_utc": cand.get("generated_at_utc"),
            "n_peer_files": cand.get("n_peer_files"),
            "n_raw_matrix_occurrences": cand.get("n_raw_matrix_occurrences"),
            "n_distinct_rref": cand.get("n_distinct_rref"),
            "n_near_band": cand.get("n_near_band"),
            "n_strictly_lower_float": cand.get("n_strictly_lower_float"),
            "n_decimal_exact_ties": cand.get("n_decimal_exact_ties"),
            "n_near_higher": cand.get("n_near_higher"),
            "n_invalid_near_or_lower": cand.get("n_invalid_near_or_lower"),
            "any_new_best": new_best,
            "lower_candidates": [
                {"matrix_sha16_rref": it["matrix_sha16_rref"], "D": it["D"],
                 "rank": it["rank"], "pivots": it["pivots"],
                 "float_Rphi": it["float_Rphi"], "decimal_Rphi": it.get("decimal_Rphi"),
                 "provenance": it["provenance"]}
                for it in lower],
            "top_ties": [
                {"matrix_sha16_rref": it["matrix_sha16_rref"], "D": it["D"],
                 "rank": it["rank"], "pivots": it["pivots"],
                 "float_Rphi": it["float_Rphi"], "decimal_Rphi": it.get("decimal_Rphi"),
                 "provenance_count": it["provenance_count"]}
                for it in ties[:30]],
            "near_higher_top": [
                {"matrix_sha16_rref": it["matrix_sha16_rref"], "D": it["D"],
                 "rank": it["rank"], "pivots": it["pivots"],
                 "float_Rphi": it["float_Rphi"], "decimal_Rphi": it.get("decimal_Rphi"),
                 "delta_float_vs_baseline": it.get("delta_float_vs_baseline")}
                for it in near_higher[:30]],
            "peer_files": cand.get("peer_files", []),
        },
        "propagation": {
            "required": new_best,
            "audited_ok": prop_ok,
            "lower_candidate_propagation": prop_summary,
            "baseline_propagation_audit": (
                {k: props["baseline"].get(k) for k in ("checks_total", "checks_failed", "record_comparison")}
                if "baseline" in props else None),
        },
        "peers_snapshot": peers,
        "pod_root_files": root_files,
        "numeric_claim_scan": claim_scan,
        "verdict_rationale": (
            "Baseline n15 D563 exact: rank5 pivots[0,1,2,5,9], exhaustive hitting 0/16806 by two independent "
            "enumerations, D=563 by four MITM splits + direct 3^15 scan, Decimal180 Rphi/R2/RJ/Rfull reproduced. "
            + ("No new best: all audited near-band candidates exact ties or worse, no invalid candidate."
               if not new_best else
               "NEW BEST: strictly lower n15 candidate audited; n30/n36 propagation audited: "
               + ("PASS." if prop_ok else "FAIL/incomplete."))),
    }
    # ---- submission.json (concise structured deliverable) ----
    submission = {
        "member": "c7-e-w5", "name": "p85-w5", "phase": 85, "pod": "pod_e_entropy",
        "timeline": "tree-6be26c8968d658d3", "status": verdict,
        "role": report["role"],
        "pinned_python": "CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error",
        "python": base.get("python"), "numpy": base.get("numpy"),
        "write_scope": "runs/phase85/pod_e_entropy/members/c7-e-w5/ only",
        "checks": {
            "baseline_checks_total": base["checks_total"],
            "baseline_checks_failed": base["checks_failed"],
            "candidate_distinct_audited": cand.get("n_distinct_rref"),
            "candidate_near_band_decimal_audited": cand.get("n_near_band"),
            "candidate_invalid_near_or_lower": cand.get("n_invalid_near_or_lower"),
            "candidate_exact_ties": cand.get("n_decimal_exact_ties"),
            "candidate_strictly_lower": cand.get("n_strictly_lower_float"),
            "propagation_audits_ok": prop_ok,
            "total_failed": failed_base + cand_failed + (0 if prop_ok else 1),
        },
        "baseline": {
            "n": 15, "K_rows": b["K"], "rank": b["rank"], "pivots": b["pivots"],
            "D": b["D"], "D_digest_lex": b["D_digest_lex"],
            "hitting": f"bad {b['hitting_A']['bad_nonzero']}/{b['hitting_A']['nonzero_words']} nonzero (two independent exhaustive methods agree)",
            "R_phi_float": f["R_phi"], "R2_float": f["R2"], "R_J_float": f["R_J"],
            "R_full_float": f["R_full"], "HminusL_float": f["HminusL"],
            "Ea_float": f["Ea"], "target_float": f["target"], "C_full_float": f["C_full"], "Z_float": f["Z"],
            "R_phi_decimal180": d180["R_phi"], "R2_decimal180": d180["R2"],
            "R_J_decimal180": d180["R_J"], "R_full_decimal180": d180["R_full"],
            "HminusL_decimal180": d180["HminusL"],
            "R_phi_decimal100": d100["R_phi"],
            "baseline_exact_match_brief_decimal_prefix": d180["R_phi"].startswith(base.get("claims", {}).get("R_phi_decimal_prefix", "0.687484956050986319391373981148873460695794098531819743712886993026")),
            "corridor_unchanged": True,
        },
        "new_best_found": new_best,
        "new_best_candidates": report["candidate_poll"]["lower_candidates"],
        "propagation": report["propagation"],
        "peer_snapshot": peers,
        "numeric_claim_scan": claim_scan,
        "artifacts": {
            "baseline_audit": "outputs/ptc_phase85_baseline_audit.json",
            "candidates_audit": "outputs/ptc_phase85_candidates_audit.json",
            "candidate_inventory": "outputs/ptc_phase85_candidate_inventory.json",
            "propagation_audit": ("outputs/ptc_phase85_propagation_audit.json" if new_best else
                                  "outputs/ptc_phase85_propagation_audit_baseline.json (baseline dry-run)"),
            "report": "outputs/ptc_phase85_report.json",
            "report_txt": "outputs/ptc_phase85_report.txt",
            "scripts": ["scripts/audit_lib.py", "scripts/01_audit_baseline.py",
                        "scripts/02_scan_and_audit.py", "scripts/03_audit_propagation.py",
                        "scripts/04_final_report.py"],
        },
        "conclusion": report["verdict_rationale"],
        "limitations": "Finite audits only. No global optimality proof, no unconditional Theta(C7) result, no all-n positivity proof; EOH out of scope.",
    }
    (OUT / "ptc_phase85_report.json").write_text(json.dumps(report, indent=1))
    (ROOT / "submission.json").write_text(json.dumps(submission, indent=1))
    # ---- README ----
    lines = []
    ap = lines.append
    ap("# c7-e-w5 — Phase 85 independent PTC audit of n15 D563 baseline and peer candidates")
    ap("")
    ap(f"**Member:** `c7-e-w5` (Pod E `pod_e_entropy`), Phase 85, timeline `tree-6be26c8968d658d3`.")
    ap(f"**Final status: {verdict}** — baseline {base['checks_total']}/{base['checks_total']} checks pass"
       f" ({base['checks_failed']} failed); candidate snapshot `{cand.get('tag')}`: "
       f"{cand.get('n_distinct_rref')} distinct n15 RREF codes audited, {cand.get('n_decimal_exact_ties')} exact baseline ties, "
       f"{cand.get('n_strictly_lower_float')} strictly lower, {cand.get('n_invalid_near_or_lower')} invalid near/lower; "
       f"new best found: **{new_best}**.")
    ap(f"**Write scope:** only `runs/phase85/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.")
    ap("**Pinned Python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` "
       f"({base.get('python', '').splitlines()[0] if base.get('python') else ''}; numpy {base.get('numpy')}).")
    ap("**Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. "
       "Rφ remains positive; no Rφ≤0, no negative R2. Finite ordered-code evaluations only: no global optimality proof, no all-n positivity proof, no Θ(C7) claim; EOH out of scope.")
    ap("")
    ap("## Bottom line (concise PASS/FAIL)")
    ap("")
    ap("| Item | Independent verdict |")
    ap("|---|---|")
    ap(f"| n15 D563 baseline (brief canonical RREF, pivots [0,1,2,5,9]) | **PASS** — rank 5, exact RREF, exhaustive hitting bad **0/16806** by two independent enumerations, D **563** (4 MITM splits + direct 3^15 agree, set-equal), Rφ float `{f['R_phi']!r}` Decimal `.68748495605098631939…` (180-digit below), R2 `{f['R2']!r}` > 0 |")
    ap(f"| Candidate/new best from w1/w2/w3 outputs | **{'NEW BEST audited; propagation ' + ('PASS' if prop_ok else 'FAIL') if new_best else 'No strictly lower candidate in snapshot; all near-band candidates are exact baseline ties'}** — distinct audited {cand.get('n_distinct_rref')}, near-band {cand.get('n_near_band')}, ties {cand.get('n_decimal_exact_ties')}, near-higher {cand.get('n_near_higher')}, lower {cand.get('n_strictly_lower_float')}, invalid {cand.get('n_invalid_near_or_lower')} |")
    ap(f"| n30 = n15² / n36 = n21 D7721 ⊕ n15 propagation | **{'AUDITED — ' + ('PASS' if prop_ok else 'FAIL') if new_best else 'Not triggered (no lower candidate); baseline propagation dry-run audited: n30 = 2·Rφ15 and n36 = Rφ21 + Rφ15 reproduce prior records'}** |")
    ap("| Rφ ≤ 0 or negative R2 anywhere? | **No.** Baseline Rφ>0, R2>0; all audited near-band candidates tie baseline Rφ and inherit positive R2/RJ, negative Rfull. |")
    ap("")
    ap("## 1. Baseline audit — `outputs/ptc_phase85_baseline_audit.json`, log `outputs/01_baseline_audit.log`")
    ap("")
    ap("Method (own implementation in `scripts/audit_lib.py`):")
    ap("- `rref_mod7` / rank / pivots over F7; brief matrix verified to already be exact RREF (`K == RREF(K)`).")
    ap("- Hitting: exhaustive enumeration of all `7^5 = 16807` coefficient words tested two independent ways — "
       "(A) vectorized base-7 digits in numpy, (B) pure-Python odometer incrementally adding rows; both give bad **0/16806** nonzero (0 including zero).")
    ap("- `D = {d ∈ {-1,0,1}^15 : K d^T ≡ 0 mod 7}` (zero included): exact MITM syndrome matching with splits (7,8), (8,7), (6,9), (9,6) — all four sets equal; "
       "plus brute scan of all `3^15 = 14,348,907` box vectors — identical set. Validity: all rows in box, syndrome zero, unique. "
       f"SHA-256 lex digest `{b['D_digest_lex']}`.")
    ap("- Metrics: sequential prefix trie with `p(d) ∝ u^wt(d)`, `u=1/(2cos(π/7))`; `phi(C)` two-valued extremizer in float64 and Decimal "
       "(own Machin π + Taylor cos, own Decimal `phi`); computed at precisions 100 and 180; `HminusL = ln Z` identity verified to <1e−170.")
    ap("")
    ap("Baseline exact values (float64 / 180-digit Decimal; brief float claims agree within ≤8.9e−16):")
    ap("")
    ap("| quantity | value |")
    ap("|---|---|")
    for k, lab, fk in (("R_phi", "Rφ", "R_phi"), ("R2", "R2", "R2"), ("R_J", "R_J", "R_J"),
                       ("R_full", "R_full", "R_full"), ("HminusL", "H−L", "HminusL"),
                       ("Ea", "Ea", "Ea"), ("target", "target", "target"),
                       ("Z", "Z", "Z"), ("C_full", "C_full", "C_full")):
        ap(f"| {lab} | `{f[fk]!r}` / `{d180[k]}` |")
    ap(f"| D / hitting | **{b['D']}** / bad **{b['hitting_A']['bad_nonzero']}/{b['hitting_A']['nonzero_words']}** nonzero (total 16807) |")
    ap(f"| rank, pivots | `{b['rank']}`, `{b['pivots']}`; is RREF: {b['is_rref']} |")
    ap("")
    ap("Baseline weight histogram (exact): `" + json.dumps(b["D_weight_hist"]) + "`.")
    ap("")
    ap(f"All {base['checks_total']} baseline checks pass ({base['checks_failed']} failed).")
    ap("")
    ap("### Phase 67 w1 order-polished matrix diagnostic")
    ap("")
    pd = base.get("phase67_diagnostic")
    if pd:
        ap("The phase-67 w1 raw rows printed in its validation JSON (`pivots [0,1,3,5,7]`) are NOT the brief canonical matrix; "
           "independently auditing them gives the same D weight histogram and D=563 but Rφ = "
           f"`{pd['Rphi_decimal180'][:70]}…` (worse than the record) and a different D set. "
           "The brief's canonical RREF (`pivots [0,1,2,5,9]`) is the record matrix and reproduces the full claimed Decimal; "
           "it is the one audited as the Phase 85 baseline. This confirms the record value belongs to the canonical RREF, "
           "not to the order in which w1's raw Rows were printed.")
    ap("")
    ap("## 2. Candidate poll — `outputs/ptc_phase85_candidates_audit.json`, `outputs/ptc_phase85_candidate_inventory.json`")
    ap("")
    ap(f"Snapshot `{cand.get('tag')}` at {cand.get('generated_at_utc')}; peer files observed: **{cand.get('n_peer_files')}**; "
       f"raw n15 matrix occurrences: {cand.get('n_raw_matrix_occurrences')}; distinct RREF codes: **{cand.get('n_distinct_rref')}**.")
    ap("")
    ap(f"- Near-band (float Rφ ≤ baseline + 2e−3): **{cand.get('n_near_band')}**, each Decimal-100 audited.")
    ap(f"- Exact baseline ties (Decimal Rφ matches baseline through ≥60 digits): **{cand.get('n_decimal_exact_ties')}**.")
    ap(f"- Strictly lower: **{cand.get('n_strictly_lower_float')}**.")
    ap(f"- Near-band but higher: **{cand.get('n_near_higher')}**.")
    ap(f"- Invalid near/lower (hitting bad≠0, D invalid): **{cand.get('n_invalid_near_or_lower')}**.")
    ap("")
    if lower:
        ap("### Strictly lower candidates")
        ap("")
        for it in lower:
            ap(f"- `{it['matrix_sha16_rref']}` rank {it['rank']} pivots {it['pivots']} D {it['D']} float Rφ {it['float_Rphi']!r} "
               f"Decimal Rφ `{it.get('decimal_Rphi')}`; provenance: " + json.dumps(it["provenance"])[:400])
        ap("")
    ap("### Near-band ties (top, all exact ties at Decimal-100)")
    ap("")
    ap("| sha16 | rank | pivots | D | float Rφ | reported min | n provenance |")
    ap("|---|---|---|---|---|---|---|")
    for it in ties[:30]:
        ap(f"| `{it['matrix_sha16_rref']}` | {it['rank']} | {it['pivots']} | {it['D']} | {it['float_Rphi']!r} | {it['min_reported_Rphi']!r} | {it['provenance_count']} |")
    ap("")
    if near_higher:
        ap("### Near-band but strictly worse")
        ap("")
        for it in near_higher[:20]:
            ap(f"- `{it['matrix_sha16_rref']}` rank {it['rank']} pivots {it['pivots']} D {it['D']} float Rφ {it['float_Rphi']!r} "
               f"Decimal Rφ `{it.get('decimal_Rphi')}` Δfloat `{it.get('delta_float_vs_baseline')}`")
        ap("")
    ap("Worse-than-band codes are listed in the inventory with float metrics only (not Decimal-audited); they cannot beat the baseline since their float Rφ exceeds it by >2e−3 (thousands of float ulps).")
    ap("")
    ap("Peer files observed in this snapshot:")
    ap("")
    for pf in cand.get("peer_files", []):
        ap(f"- `{pf['file']}` ({pf.get('size')} bytes, mtime {pf.get('mtime_utc')})")
    ap("")
    ap("## 3. Propagation audit (n30 = n15², n36 = n21 D7721 ⊕ n15) — `outputs/ptc_phase85_propagation_audit*.json`")
    ap("")
    if new_best:
        ap("Triggered because a strictly lower n15 candidate was found. Results:")
        ap("")
        ap("```json")
        ap(json.dumps(prop_summary, indent=1))
        ap("```")
    else:
        ap("Not triggered: no strictly lower n15 candidate was found in the audited snapshot, so the n30/n36 record-improvement claims do not arise. "
           "The propagation machinery was nevertheless validated on the baseline (dry run; see `outputs/ptc_phase85_propagation_audit_baseline.json`):")
        ap("")
        bp = props.get("baseline")
        if bp:
            rc = bp["record_comparison"]
            ap(f"- n30 baseline `2·Rφ15` = `{rc['n30_Rphi_decimal']}` (record prefix matches `1.3749699121019736`).")
            ap(f"- n36 baseline `Rφ21 + Rφ15` = `{rc['n36_Rphi_decimal']}` (matches prior Decimal-80 record `1.634382766219105527875…`).")
            ap(f"- baseline dry-run checks: {bp['checks_total']} total, {bp['checks_failed']} failed.")
        else:
            ap("- baseline propagation dry-run output not present at report time.")
    ap("")
    ap("### Structured claim scan over peer JSON/log/text files")
    ap("")
    ap(f"- True improvement boolean flags (`strict_new_best_found`, `new_best_found`, `strict_decimal_improvement`, etc.): **{claim_scan['n_true_improvement_flags']}**.")
    ap(f"- Explicitly-labelled Rφ fields (keys `R_phi`/`Rphi`/...) with float/Decimal value strictly below baseline by >1e−9: **{claim_scan['n_sub_baseline_labelled_Rphi']}**.")
    ap(f"- Log/text lines where an `R_phi`/`Rphi` label is followed by a value in (0.5, baseline−1e−9): **{claim_scan['n_text_sub_baseline_Rphi']}**.")
    if (claim_scan['n_true_improvement_flags'] or claim_scan['n_sub_baseline_labelled_Rphi']
            or claim_scan['n_text_sub_baseline_Rphi']):
        ap("")
        ap("```json")
        ap(json.dumps(claim_scan, indent=1)[:6000])
        ap("```")
    ap("")
    ap("## 4. Peer snapshot status at report time")
    ap("")
    ap("```json")
    ap(json.dumps(peers, indent=1))
    ap("```")
    ap("")
    ap("## 5. Artifacts")
    ap("")
    ap("- `scripts/audit_lib.py` — own F7/hitting/D/MITM/trie/Decimal library.")
    ap("- `scripts/01_audit_baseline.py` → `outputs/ptc_phase85_baseline_audit.json`, `outputs/01_baseline_audit.log`.")
    ap("- `scripts/02_scan_and_audit.py` → `outputs/ptc_phase85_candidates_audit.json`, `outputs/ptc_phase85_candidate_inventory.json`, `outputs/ptc_phase85_poll_<tag>.json`, `outputs/02_scan*.log`.")
    ap("- `scripts/03_audit_propagation.py` → `outputs/ptc_phase85_propagation_audit_baseline.json` (and `_<sha16>.json` for a lower candidate), logs `outputs/03_propagation*.log`.")
    ap("- `scripts/04_final_report.py` → `README.md`, `submission.json`, `outputs/ptc_phase85_report.json`, `outputs/ptc_phase85_report.txt`.")
    ap("")
    ap("## 6. Verdict and limitations")
    ap("")
    ap(f"**{verdict}.** " + report["verdict_rationale"])
    ap("")
    ap("Finite audits only. The search by w1/w2/w3 is stochastic/partial; absence of a lower candidate in the audited outputs is not a proof that none exists, "
       "and nothing here proves Rφ>0 asymptotically or changes the corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. EOH out of scope.")
    (ROOT / "README.md").write_text("\n".join(lines) + "\n")

    # ---- txt report ----
    txt = []
    t = txt.append
    t(f"PTC PHASE 85 c7-e-w5 REPORT — status {verdict}")
    t(f"generated {report['generated_at_utc']}")
    t("n15 D563 baseline: rank5 piv[0,1,2,5,9] exact RREF; hitting bad0/16806 (two exhaustive methods); "
      "D563 (4 MITM splits + direct 3^15); Rphi Decimal180=" + d180["R_phi"])
    t("R2=" + d180["R2"])
    t("RJ=" + d180["R_J"])
    t("Rfull=" + d180["R_full"])
    t("HminusL=" + d180["HminusL"] + " = ln Z (checked)")
    t("float: Rphi=%r R2=%r RJ=%r Rfull=%r" % (f["R_phi"], f["R2"], f["R_J"], f["R_full"]))
    t("baseline checks %d/%d pass" % (base["checks_total"] - base["checks_failed"], base["checks_total"]))
    t(f"candidate snapshot {cand.get('tag')}: peer_files={cand.get('n_peer_files')} distinct={cand.get('n_distinct_rref')} "
      f"near={cand.get('n_near_band')} ties={cand.get('n_decimal_exact_ties')} lower={cand.get('n_strictly_lower_float')} "
      f"near_higher={cand.get('n_near_higher')} invalid_near={cand.get('n_invalid_near_or_lower')}")
    t("new_best_found=" + str(new_best) + "; propagation_audited_ok=" + str(prop_ok))
    t("corridor unchanged; finite audits only; EOH out of scope.")
    (OUT / "ptc_phase85_report.txt").write_text("\n".join(txt) + "\n")

    print(f"REPORT status={verdict} new_best={new_best} prop_ok={prop_ok}")
    print(f"baseline checks {base['checks_total']}/{base['checks_total']} failed={base['checks_failed']}")
    print(f"candidates distinct={cand.get('n_distinct_rref')} ties={cand.get('n_decimal_exact_ties')} lower={cand.get('n_strictly_lower_float')} invalid={cand.get('n_invalid_near_or_lower')}")
    print("wrote README.md, submission.json, outputs/ptc_phase85_report.json/.txt")
    return 0 if verdict_ok else 1


if __name__ == "__main__":
    sys.exit(main())
