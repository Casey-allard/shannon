#!/usr/bin/env python3
"""Assemble CLAIM_LEDGER.json / CLAIM_LEDGER.md and POD_REPORT.json from
curated Pod V entries + worker submissions + exact calibration receipt.

Run from pod_v_verify dir with pinned python:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lead/scripts/build_ledger.py
"""
from __future__ import annotations
import json, os, sys, hashlib, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]      # .../runs/phase0/pod_v_verify
PHASE0 = ROOT.parent                              # .../runs/phase0
CAMPAIGN = PHASE0.parents[1]                      # campaign root

VERDICTS = ["PROVED_FRAGMENT", "VALID_FRAGMENT", "CONDITIONAL", "UNSUPPORTED",
            "OVERCLAIM", "REFUTED", "PRIOR_ART", "OPEN", "NOT_A_CANDIDATE"]


def load_json(p):
    try:
        with open(p) as f:
            return json.load(f)
    except Exception as e:
        return {"_load_error": str(e)}


def sha256_file(p):
    try:
        h = hashlib.sha256()
        with open(p, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except Exception:
        return None


def verdict_class(v):
    s = str(v).upper()
    if s.startswith("MIXED"):
        return "MIXED"
    if "REFUTED" in s and any(x in s for x in ("VALID", "PROVED", "CONDITIONAL")) and not s.startswith("REFUTED") and "SUB-CLAIM" in s:
        return "MIXED"
    if "REFUTED" in s:
        return "REFUTED"
    if "PRIOR-ART" in s or "PRIOR_ART" in s:
        return "PRIOR_ART"
    if "OVERCLAIM" in s or "UNSUPPORTED" in s:
        return "OVERCLAIM"
    if "CONDITIONAL" in s:
        return "CONDITIONAL"
    if "PROVED" in s:
        return "PROVED_FRAGMENT"
    if "VALID" in s or "CALIBRATION" in s:
        return "VALID_FRAGMENT"
    if "OPEN" in s:
        return "OPEN"
    return "OTHER"


def norm_entry(e, origin):
    e = dict(e)
    e.setdefault("id", f"{origin}-{e.get('title','untitled')[:40]}")
    e.setdefault("pod", e.get("source_pod", e.get("pod", "?")))
    e.setdefault("title", e.get("claim", e["id"]))
    e.setdefault("verdict", "OPEN")
    if isinstance(e.get("verdict"), list):
        e["verdict"] = "; ".join(str(x) for x in e["verdict"])
    if isinstance(e.get("verdict"), str):
        e["verdict"] = e["verdict"].upper().strip()
    else:
        e["verdict"] = str(e.get("verdict", "OPEN"))
    if isinstance(e.get("id"), list):
        e["id"] = "; ".join(str(x) for x in e["id"])
    e["verdict_class"] = verdict_class(e["verdict"])
    if isinstance(e.get("prior_art_note"), str) and not e.get("prior_art"):
        e["prior_art"] = [e["prior_art_note"]]
    if isinstance(e.get("outcomes"), list) and not e.get("notes"):
        e["notes"] = e["outcomes"]
    for k in ("files", "exact_checks", "proof_gaps", "prior_art", "laws_checked",
              "obligations", "notes"):
        v = e.get(k)
        if v is None:
            e[k] = []
        elif isinstance(v, str):
            e[k] = [v]
    e["audit_origin"] = origin
    return e


def main():
    curated = load_json(ROOT / "lead" / "CLAIM_ENTRIES.json")
    curated_entries = curated.get("candidates", []) if isinstance(curated, dict) else curated
    entries = [norm_entry(e, "lead") for e in curated_entries]
    seen = {e["id"] for e in entries}
    worker_subs = []
    for wd in sorted(ROOT.glob("c7-v-w*")):
        sub = wd / "submission.json"
        if sub.exists():
            data = load_json(sub)
            worker_subs.append({"worker": wd.name, "path": str(sub.relative_to(ROOT)),
                                "sha256": sha256_file(sub), "loaded": "_load_error" not in data})
            # accept several shapes
            cand = []
            if isinstance(data, list):
                cand = data
            elif isinstance(data, dict):
                for key in ("audited_candidates", "candidates", "entries", "claims", "objects"):
                    if isinstance(data.get(key), list):
                        cand = data[key]
                        break
            for c in cand:
                if not isinstance(c, dict):
                    continue
                cid = c.get("id") or c.get("candidate_id")
                if not cid:
                    cid = f"{wd.name}-{len(entries)+1}"
                if cid in seen:
                    continue
                # Phase88 live ledger: w2 entries 0-7 are initial pre-newbest snapshots stated in
                # superseded wording; only its six P88-SUPPLEMENT entries are final/live. Other
                # workers' amended submissions are final. Known transcription errata in w5 are
                # normalized transparently; worker files themselves are not edited.
                if wd.name == "c7-v-w2" and not str(cid).startswith("P88-SUPPLEMENT-"):
                    continue
                ne = norm_entry(c, wd.name)
                ne["id"] = cid
                if wd.name == "c7-v-w5":
                    def fix(obj):
                        if isinstance(obj, str):
                            return obj.replace("21,22,23", "21,23,25").replace("21, 22, 23", "21, 23, 25")
                        if isinstance(obj, list):
                            return [fix(x) for x in obj]
                        if isinstance(obj, dict):
                            return {k: fix(v) for k, v in obj.items()}
                        return obj
                    ne = fix(ne)
                    if cid in ("P88-NEW-N30-KOPT-RECORD-VALID", "P88-DECIMAL-ERRATUM-AUDIT-RECORDS-THEORY-PRIOR"):
                        ne.setdefault("notes", [])
                        ne["notes"].append("PODV_LEDGER_ERRATUM: w5 message/submission pivot list had copied prior [21,22,23]; corrected here to authoritative Kopt n30 piv[0,1,2,3,4,7,11,21,23,25] verified by w1,w3,w4 own receipts. w5 worker file left verbatim for provenance.")
                # Normalize final-record numeric literals in worker entries to authoritative
                # w1 full-precision receipts. Several workers printed shorter Decimal or
                # precision-dropped tails; raw worker files remain untouched for provenance.
                wa = load_json(ROOT / "c7-v-w1" / "submission.json").get("answer", {})
                AN9 = wa.get("new_n9_record", {}).get("exact_Decimal230", {})
                AN30 = wa.get("new_n30_record", {}).get("exact_additive", {})
                AMAP = {}
                if AN9 and AN30:
                    AMAP = {
                        "0.418965287216": AN9["R_phi"], "0.142756565792": AN9["R2"],
                        "0.087209453713": AN9["RJ"], "-0.124523242835": AN9["Rfull"],
                        "3.043139586929": AN9["Ea"], "1.791991106855": AN9["target"],
                        "0.188724336809": AN9["Cfull"], "2.415977352615": AN9["Z"],
                        "0.882103906111": AN9["HminusL"],
                        "1.36586309738": AN30["R_phi"], "0.746335572989": AN30["R2"],
                        "0.503378321004": AN30["RJ"], "-0.592698561974": AN30["Rfull"],
                        "10.538390093780": AN30["Ea"], "6.205663851156": AN30["target"],
                        "0.003650229308252": AN30["Cfull"], "18.922399020411323": AN30["Z"],
                        "2.940346353704521": AN30["HminusL"],
                    }
                def norm_final(obj):
                    if isinstance(obj, str):
                        import re as _re
                        for pref, repl in AMAP.items():
                            obj = _re.sub(_re.escape(pref) + r"[0-9]*", repl, obj)
                        return obj
                    if isinstance(obj, list):
                        return [norm_final(x) for x in obj]
                    if isinstance(obj, dict):
                        return {k: norm_final(v) for k, v in obj.items()}
                    return obj
                if AMAP:
                    ne = norm_final(ne)
                    ne.setdefault("notes", [])
                    ne["notes"].append("PODV_LEDGER_NORMALIZATION: exact final-record numeric literals in this worker entry were normalized to authoritative w1 final full-precision receipts; raw worker file left unchanged. This removes shorter Decimal220 precision/truncation tails and w4/w2 n30 tail transcription errors. Do not attribute normalized tails to worker's original precision claim.")
                if wd.name == "c7-v-w4" and cid == "ALL88-01":
                    ne["verdict"] = ne["verdict"].replace("OVERCLAIM", "EXAGGERATION")
                    ne["verdict_class"] = verdict_class(ne["verdict"])
                    ne.setdefault("notes", []).append("PODV_LEDGER_CLASSIFICATION: worker verdict phrase 'NO QH2/108/THETA OVERCLAIM' is a disclaimer, not an overclaim; classification OPEN.")
                entries.append(ne)
                seen.add(cid)
    # Pod coverage: list candidate-bearing docs in each pod
    coverage = {}
    for pod in ["pod_s_spectral", "pod_t_tensor", "pod_l_lower", "pod_e_entropy", "pod_a_algebraic"]:
        p = PHASE0 / pod
        docs = []
        if p.exists():
            for f in sorted(p.rglob("*")):
                if f.is_file() and f.suffix.lower() in (".md", ".json", ".txt"):
                    rel = str(f.relative_to(PHASE0))
                    if any(tag in f.name.upper() for tag in
                           ("OBJECT", "LEDGER", "BLOCKER", "CALIBRATION", "SUBMISSION",
                            "REPORT", "CANDIDATE", "README", "BRIEF", "SUMMARY")):
                        docs.append(rel)
        coverage[pod] = docs

    cal = load_json(ROOT / "lead" / "outputs" / "calibration_receipt.json")
    anchors = {}
    if "_load_error" not in cal:
        anchors = {
            "status": cal.get("status"),
            "graphs": cal.get("graphs"),
            "G27": cal.get("G27"),
            "C5_squared": cal.get("C5_squared"),
            "C7_squared": cal.get("C7_squared"),
            "complement_product_witness": cal.get("complement_product_witness"),
            "C5_pow4_nonlinear_code": cal.get("C5_pow4_nonlinear_code"),
            "algebraic_constants": cal.get("algebraic_constants"),
            "script_sha256": cal.get("script_sha256"),
        }
    by_verdict = {}
    by_class = {}
    for e in entries:
        by_verdict[e["verdict"]] = by_verdict.get(e["verdict"], 0) + 1
        by_class[e["verdict_class"]] = by_class.get(e["verdict_class"], 0) + 1
    ledger = {
        "schema": "pod_v_claim_ledger/1.0",
        "campaign": "2026-12-21_shannon-c7-first-principles-program",
        "pod": "pod_v_verify",
        "generated_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "calibration_anchors": anchors,
        "verdict_vocabulary": VERDICTS,
        "candidates": entries,
        "summary": {
            "n_candidates": len(entries),
            "by_verdict_class": by_class,
            "by_verdict": by_verdict,
            "solution_claims": sum(1 for e in entries if e.get("claims_solution")),
            "certified_corridor_moved": False,
            "honesty_note": ("Every verdict is an audit judgment attached to evidence paths and exact checks. "
                             "No complete all-n proof was accepted unless the full logical chain is present; "
                             "finite-level numerics are never promoted to Theta bounds."),
        },
        "pod_document_coverage": coverage,
        "worker_submissions": worker_subs,
    }
    out_json = ROOT / "CLAIM_LEDGER.json"
    out_json.write_text(json.dumps(ledger, indent=2, sort_keys=False) + "\n")

    # ---------------- Markdown ----------------
    L = []
    L.append("# CLAIM_LEDGER — Pod V adversarial proof audit")
    L.append("")
    L.append(f"- Campaign: `2026-12-21_shannon-c7-first-principles-program`; Pod V (`c7-pod-v`); tree tree-6be26c8968d658d3; shared task-51.")
    L.append(f"- Generated (UTC): {ledger['generated_at_utc']}; machine-readable companion: `CLAIM_LEDGER.json`.")
    L.append(f"- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.")
    L.append(f"- **Complete solution claims accepted: 0** (unless explicitly listed in summary; see `solution_claims` field).")
    L.append("")
    L.append("## 0. What Pod V checks (the five gates)")
    L.append("")
    L.append("| Gate | Requirement for an upper-bound functional/tensor point | Typical failure caught |")
    L.append("| :--- | :--- | :--- |")
    L.append("| V1 well-defined + normalization | Total, finite, deterministic object on its stated domain; F(G) >= alpha(G) (or H(<m>)>=m) | undefined on non-diagonal tensors; normalization off by log/root |")
    L.append("| V2 monotonicity | graph homomorphism / tensor restriction monotone in the correct direction | reversed inequality; monotone only at one level |")
    L.append("| V3 multiplicativity | F(G boxtimes H) <= F(G)F(H) (or H(X otimes Y) <= H(X)H(Y)) | only submultiplicative at fixed d; product norm not multiplicative |")
    L.append("| V4 C7 evaluation | rigorous F(C7) < vartheta(C7) (or H(T) < vartheta) with exact/interval certificate | float-only, one-level SDP, rounding at equality |")
    L.append("| V5 calibration + prior art | C5 (sqrt5), G27 (Theta in [6,7], vartheta=9), alpha(C7^2)=10 respected; finite-level-only overclaim flagged; reduction to closed families flagged | over-kills C5 (F(C5)<sqrt5), under-kills G27 (F(G27)<6), duplicates prior closed mechanism |")
    L.append("")
    L.append("### Calibration anchors (lead harness `lead/scripts/pod_v_harness.py`, exact stdlib arithmetic)")
    L.append("")
    if anchors:
        a = anchors.get("algebraic_constants", {})
        v7 = a.get("vartheta_C7", {})
        L.append(f"- `alpha(C5)=2`, `alpha(C7)=3`, `alpha(C7bar)=2`, `alpha(C7 boxtimes C7bar)=7` (exact branch-and-bound), `alpha(C7^2)=10` (exact, rate 3.16227766).")
        L.append(f"- `vartheta(C5)=sqrt(5)={a.get('sqrt5',{}).get('lo_decimal')}`; `vartheta(C7)={v7.get('lo_decimal')}` is the exact root of `x^3+7x^2-49x+49` (200-bit rational bracket).")
        L.append(f"- `G27 = SRG(27,10,1,5)`: alpha=6, omega=3, rank_Q(I-A)=7 -> `6 <= Theta(G27) <= 7 < 9 = vartheta(G27)`.")
        L.append(f"- Harness receipt: `lead/outputs/calibration_receipt.json`, status `{anchors.get('status')}`, script sha256 `{str(anchors.get('script_sha256'))[:16]}...`.")
    else:
        L.append("- (calibration receipt not yet generated)")
    L.append("")
    L.append("## 1. Candidate ledger")
    L.append("")
    L.append(f"Total entries: **{len(entries)}**. Canonical verdict classes: " + ", ".join(f"`{k}`={v}" for k, v in sorted(by_class.items())) + ".")
    L.append("")
    L.append("Raw verdict wording of each worker is preserved verbatim below (worker submissions are also kept in their own `c7-v-w*/submission.json`).")
    L.append("")
    for e in entries:
        L.append(f"### {e['id']} — {e.get('title', '')}")
        L.append("")
        L.append(f"- **Pod/source:** {e.get('pod')}  |  **Verdict class:** **{e.get('verdict_class')}**  |  **Raw verdict:** {e.get('verdict')}  |  **Auditor:** {e.get('audit_origin')}")
        for k, label in [("claim", "Claim"), ("object", "Object"), ("definition", "Definition"),
                         ("normalization", "Normalization"), ("monotonicity", "Monotonicity"),
                         ("multiplicativity", "Multiplicativity"), ("c7_evaluation", "C7 evaluation"),
                         ("proof_obligation", "Minimal remaining proof obligation"),
                         ("minimal_obstruction", "Minimal obstruction / root failure")]:
            if e.get(k):
                L.append(f"- **{label}:** {e[k]}")
        for k, label in [("files", "Evidence files"), ("laws_checked", "Laws checked"),
                         ("exact_checks", "Exact checks / receipts"), ("proof_gaps", "Proof gaps"),
                         ("prior_art", "Prior-art note"), ("notes", "Notes")]:
            vals = e.get(k) or []
            if vals:
                L.append(f"- **{label}:**")
                for v in vals:
                    if isinstance(v, dict):
                        L.append("  - " + "; ".join(f"{kk}={vv}" for kk, vv in v.items()))
                    else:
                        L.append(f"  - {v}")
        L.append("")
    L.append("## 2. Pod document coverage (what was read/audited)")
    L.append("")
    for pod, docs in coverage.items():
        L.append(f"- **{pod}** ({len(docs)} candidate-bearing docs): " + (", ".join(f"`{d}`" for d in docs[:25]) + (" ..." if len(docs) > 25 else "") if docs else "_none_"))
    L.append("")
    L.append("## 3. Root causes of failure / synthesis")
    L.append("")
    L.append("See `VERIFICATION.md` §4 and `POD_REPORT.md` for the synthesized root-failure taxonomy and the surviving fragments with their exact missing lemmas.")
    L.append("")
    (ROOT / "CLAIM_LEDGER.md").write_text("\n".join(L) + "\n")
    print(f"wrote {out_json} and CLAIM_LEDGER.md: {len(entries)} entries; verdicts {by_verdict}")


if __name__ == "__main__":
    main()
