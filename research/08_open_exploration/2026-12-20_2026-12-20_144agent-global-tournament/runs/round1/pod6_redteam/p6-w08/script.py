#!/usr/bin/env python3
"""Selftests for bucket_audit.py (p6-w08 duplicate / closed-bucket audit).

Runs deterministic synthetic-manifest tests:
  * 28 closed-duplicate cases, one per Bucket 1..28 ("bucket keyword class");
  * 28 adjacent-rebuttal cases, one per bucket (plausible specific why_not);
  * 5 auto-rejected-family cases (F1..F5);
  * 1 clean non-duplicate control;
  * metadata / boilerplate flag cases (missing novelty, invalid or empty
    closest_buckets, generic/placeholder/too-short why_not);
  * file-ingestion cases (auto-read evaluate.py, CLI --text) and a CLI
    subprocess test that checks JSON output is sorted by risk score;
  * canonical-name equality against checks/exclusion_buckets.json;
  * invariant checks on every produced report: every verdict in the enum,
    risk scores non-increasing, 28 buckets and 5 families present.

Each case records expected vs actual values, pass/fail, and which assertions
failed.  Prints one JSON object on stdout and exits 0 iff every case passes.

Run from the repository root:
    python3 -B -W error <this-dir>/script.py > <this-dir>/output.json
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import bucket_audit as ba  # noqa: E402

SELFTEST_VERSION = "2026-12-20-p6-w08-selftest-v1"

BOILERPLATE_WHY = (
    "This is a completely new approach that is not a duplicate of any closed bucket "
    "and breaks new ground."
)
PLACEHOLDER_WHY = "Replace with the specific closed assumption/construction this candidate breaks."
SHORT_WHY = "This is new."

CLEAN_TEXT = (
    "We certify a torsion-sensitive path-differential invariant on the Cayley graph of the "
    "cyclic group of order seven, proved by a discrete Morse matching whose critical cells are "
    "counted through a transfer-matrix recurrence. The invariant assigns to each finite "
    "clique-sum a rational number computed from the critical-cell generating function; the "
    "certificate is the matching itself and the recurrence coefficients."
)
CLEAN_DEFINITIONS = (
    "Synthetic clean non-duplicate control: the object is a discrete Morse matching and "
    "transfer-matrix recurrence on finite cyclic clique-sums; no closed-bucket mechanism is used."
)
CLEAN_WHY = (
    "Closest closed mechanisms are only distant analogies: no closed bucket uses a "
    "torsion-sensitive discrete Morse matching or a transfer-matrix critical-cell count. In "
    "particular the method breaks the assumption that a rank, PSD Gram matrix, or SDP moment "
    "hierarchy is the only way to certify a bound; it uses exact integer matching data instead."
)


def _bucket_rebuttal(bucket: dict) -> str:
    core = bucket["core_signatures"]
    return (
        f"Unlike Bucket {bucket['id']} ({bucket['name']}), this candidate breaks the closed "
        f"assumption that {core[0]} and {core[1]} control the optimum: it uses a signed, "
        f"non-symmetric, negative-weight cancellation that is not a reparametrization of "
        f"{bucket['name']} and proves strong-product submultiplicativity directly."
    )


def _bucket_manifest(bucket: dict, why: str) -> dict:
    sig_text = "; ".join(bucket["core_signatures"])
    return {
        "candidate_id": f"SYN-B{bucket['id']:02d}",
        "species": "species2" if bucket["id"] % 2 else "species1",
        "claim": f"Synthetic bucket test {bucket['id']}: a bound computed from {sig_text}.",
        "definitions": (
            f"Synthetic definitions: the proposed functional uses {sig_text} and returns a "
            "finite bound on the strong powers of C7."
        ),
        "novelty": {
            "closest_buckets": [bucket["id"]],
            "why_not_any_closed_bucket": why,
            "prior_art_queries": ["synthetic bucket audit selftest"],
        },
    }


def _family_manifest(family: dict, why: str) -> dict:
    sig_text = "; ".join(family["core_signatures"])
    return {
        "candidate_id": "SYN-" + family["short_id"],
        "species": "species2",
        "claim": f"Synthetic family test {family['short_id']}: a bound computed from {sig_text}.",
        "definitions": (
            f"Synthetic definitions: the proposed functional uses {sig_text} and returns a "
            "finite bound on the strong powers of C7."
        ),
        "novelty": {
            "closest_buckets": [family["related_buckets"][0]],
            "why_not_any_closed_bucket": why,
            "prior_art_queries": ["synthetic family audit selftest"],
        },
    }


def _clean_manifest(*, closest=None, why: str = CLEAN_WHY, novelty: bool = True) -> dict:
    m = {
        "candidate_id": "SYN-CLEAN",
        "species": "species1",
        "claim": CLEAN_TEXT,
        "definitions": CLEAN_DEFINITIONS,
    }
    if novelty:
        m["novelty"] = {
            "closest_buckets": [1, 3, 20] if closest is None else closest,
            "why_not_any_closed_bucket": why,
            "prior_art_queries": ["synthetic clean control"],
        }
    return m


class Selftest:
    def __init__(self) -> None:
        self.cases: list[dict] = []
        self.assertions = 0
        self.assertions_passed = 0
        self.groups: dict[str, dict] = {}

    def record(self, case_id: str, group: str, expected: dict, actual: dict,
               checks: list[tuple[bool, str]]) -> None:
        failures = [msg for ok, msg in checks if not ok]
        self.assertions += len(checks)
        self.assertions_passed += sum(1 for ok, _ in checks if ok)
        passed = not failures
        self.cases.append(
            {
                "case_id": case_id,
                "group": group,
                "expected": expected,
                "actual": actual,
                "passed": passed,
                "failures": failures,
            }
        )
        g = self.groups.setdefault(group, {"total": 0, "passed": 0, "failed": 0})
        g["total"] += 1
        g["passed" if passed else "failed"] += 1

    def report(self) -> dict:
        total = len(self.cases)
        passed = sum(1 for c in self.cases if c["passed"])
        failed = total - passed
        return {
            "selftest_version": SELFTEST_VERSION,
            "status": "PASS" if failed == 0 else "FAIL",
            "total_cases": total,
            "passed": passed,
            "failed": failed,
            "total_assertions": self.assertions,
            "passed_assertions": self.assertions_passed,
            "failed_assertions": self.assertions - self.assertions_passed,
            "pass_rate": round(passed / total, 6) if total else 0.0,
            "stats_by_group": dict(sorted(self.groups.items())),
            "database": ba.canonical_check(),
            "cases": self.cases,
        }


def _invariant_checks(report: dict) -> list[tuple[bool, str]]:
    checks: list[tuple[bool, str]] = []
    buckets = report["buckets"]
    families = report["auto_rejected_families"]
    checks.append((len(buckets) == 28, f"expected 28 bucket entries, got {len(buckets)}"))
    checks.append((len(families) == 5, f"expected 5 family entries, got {len(families)}"))
    ids = sorted(e["id"] for e in buckets)
    checks.append((ids == list(range(1, 29)), f"bucket ids are not 1..28: {ids}"))
    canonical_names = {b["id"]: b["name"] for b in ba.BUCKETS}
    checks.append((all(e["name"] == canonical_names[e["id"]] for e in buckets),
                   "bucket names differ from canonical database"))
    checks.append((sorted(e["family"] for e in families) == sorted(ba.AUTO_REJECTED_FAMILIES),
                   "family strings differ from canonical auto-rejected families"))
    checks.append((all(e["verdict"] in ba.VERDICTS for e in buckets),
                   "bucket verdict outside enum"))
    checks.append((all(e["verdict"] in ba.VERDICTS for e in families),
                   "family verdict outside enum"))
    b_scores = [e["risk_score"] for e in buckets]
    f_scores = [e["risk_score"] for e in families]
    checks.append((b_scores == sorted(b_scores, reverse=True),
                   f"bucket risk scores not descending: {b_scores[:8]}"))
    checks.append((f_scores == sorted(f_scores, reverse=True),
                   f"family risk scores not descending: {f_scores}"))
    checks.append((all(isinstance(s, (int, float)) and 0.0 <= s <= 100.0
                       for s in b_scores + f_scores),
                   "risk score outside [0,100]"))
    checks.append((all(e.get("required_burden", "").startswith("Name the closed assumption broken:")
                       for e in buckets + families),
                   "required_burden does not start with 'Name the closed assumption broken:'"))
    checks.append((all(e.get("mechanism") and e.get("closure") and e.get("signatures")
                       for e in buckets + families),
                   "missing mechanism/closure/signatures on some entry"))
    return checks


def main() -> int:
    st = Selftest()

    # ---- 0. Canonical-name database check ---------------------------------
    db = ba.canonical_check()
    checks = [
        (db["found"], "checks/exclusion_buckets.json not found"),
        (db["bucket_ids_match"], "bucket ids are not 1..28 in exclusion json"),
        (db["bucket_names_match"], "embedded bucket names differ from exclusion json"),
        (db["families_match"], "embedded family strings differ from exclusion json"),
        (len(ba.BUCKETS) == 28, f"expected 28 buckets, got {len(ba.BUCKETS)}"),
        (len(ba.FAMILIES) == 5, f"expected 5 families, got {len(ba.FAMILIES)}"),
        (len(ba.AUTO_REJECTED_FAMILIES) == 5,
         f"expected 5 auto-rejected family strings, got {len(ba.AUTO_REJECTED_FAMILIES)}"),
    ]
    actual = {k: db[k] for k in ("found", "bucket_ids_match", "bucket_names_match", "families_match")}
    actual.update(bucket_count=len(ba.BUCKETS), family_count=len(ba.FAMILIES))
    expected = {
        "found": True,
        "bucket_ids_match": True,
        "bucket_names_match": True,
        "families_match": True,
        "bucket_count": 28,
        "family_count": 5,
    }
    st.record("database_canonical_names", "database", expected, actual, checks)

    # ---- 1. All buckets: closed duplicate + adjacent plausible ------------
    for bucket in ba.BUCKETS:
        bid = bucket["id"]
        # 1a. Boilerplate why_not + mechanism text => CLOSED_DUPLICATE, ranked #1.
        report = ba.audit_manifest(_bucket_manifest(bucket, BOILERPLATE_WHY), auto_read_adjacent=False)
        entry = next(e for e in report["buckets"] if e["id"] == bid)
        rank = 1 + sum(1 for e in report["buckets"] if e["risk_score"] > entry["risk_score"])
        actual = {
            "target_verdict": entry["verdict"],
            "target_rank": rank,
            "target_risk_score": entry["risk_score"],
            "top_bucket_id": report["buckets"][0]["id"],
            "why_not_boilerplate": report["metadata"]["why_not_boilerplate"],
            "metadata_flags": report["metadata"]["flags"],
            "recommended_action": report["summary"]["recommended_action"],
            "closed_duplicate_count": len(report["summary"]["closed_duplicate_bucket_ids"]),
        }
        expected = {
            "target_verdict": "CLOSED_DUPLICATE",
            "target_rank": 1,
            "top_bucket_id": bid,
            "why_not_boilerplate": True,
            "recommended_action": "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
        }
        checks = [
            (entry["verdict"] == "CLOSED_DUPLICATE",
             f"bucket {bid} verdict {entry['verdict']} != CLOSED_DUPLICATE"),
            (rank == 1 and report["buckets"][0]["id"] == bid,
             f"bucket {bid} not ranked #1 (top={report['buckets'][0]['id']}, risk={entry['risk_score']} vs {report['buckets'][0]['risk_score']})"),
            (report["metadata"]["why_not_boilerplate"] is True,
             f"bucket {bid} boilerplate why_not not flagged"),
            ("why_not_boilerplate" in report["metadata"]["flags"],
             f"bucket {bid} flag why_not_boilerplate missing"),
            (report["summary"]["recommended_action"] == "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
             f"bucket {bid} recommended action {report['summary']['recommended_action']}"),
            (entry["required_burden"].startswith("Name the closed assumption broken:"),
             f"bucket {bid} missing required burden"),
        ] + _invariant_checks(report)
        st.record(f"bucket_{bid:02d}_closed_duplicate", "bucket_closed_duplicate", expected, actual, checks)

        # 1b. Same mechanism + specific broken-assumption rebuttal => adjacent.
        report2 = ba.audit_manifest(_bucket_manifest(bucket, _bucket_rebuttal(bucket)),
                                    auto_read_adjacent=False)
        entry2 = next(e for e in report2["buckets"] if e["id"] == bid)
        actual2 = {
            "target_verdict": entry2["verdict"],
            "plausible_broken_assumption": report2["rebuttal_analysis"]["plausible_broken_assumption"],
            "why_not_boilerplate": report2["metadata"]["why_not_boilerplate"],
            "metadata_flags": report2["metadata"]["flags"],
            "recommended_action": report2["summary"]["recommended_action"],
            "closed_duplicate_count": len(report2["summary"]["closed_duplicate_bucket_ids"]),
        }
        expected2 = {
            "target_verdict": "ADJACENT_NOT_DUPLICATE",
            "plausible_broken_assumption": True,
            "why_not_boilerplate": False,
            "metadata_flags": [],
            "recommended_action": "NO_DUPLICATE_DETECTED",
            "closed_duplicate_count": 0,
        }
        checks2 = [
            (entry2["verdict"] == "ADJACENT_NOT_DUPLICATE",
             f"bucket {bid} plausible-rebuttal verdict {entry2['verdict']} != ADJACENT_NOT_DUPLICATE"),
            (report2["rebuttal_analysis"]["plausible_broken_assumption"] is True,
             f"bucket {bid} specific rebuttal not recognized as plausible"),
            (report2["metadata"]["why_not_boilerplate"] is False,
             f"bucket {bid} specific rebuttal wrongly flagged boilerplate"),
            (report2["metadata"]["flags"] == [],
             f"bucket {bid} specific rebuttal metadata flags {report2['metadata']['flags']}"),
            (report2["summary"]["recommended_action"] == "NO_DUPLICATE_DETECTED",
             f"bucket {bid} plausible-rebuttal action {report2['summary']['recommended_action']}"),
            (len(report2["summary"]["closed_duplicate_bucket_ids"]) == 0,
             f"bucket {bid} plausible rebuttal still produced CLOSED_DUPLICATE"),
        ] + _invariant_checks(report2)
        st.record(f"bucket_{bid:02d}_adjacent_plausible", "bucket_adjacent_plausible",
                  expected2, actual2, checks2)

    # ---- 2. All 5 auto-rejected families ----------------------------------
    for family in ba.FAMILIES:
        report = ba.audit_manifest(_family_manifest(family, BOILERPLATE_WHY), auto_read_adjacent=False)
        entry = next(e for e in report["auto_rejected_families"] if e["family"] == family["family"])
        rank = 1 + sum(1 for e in report["auto_rejected_families"]
                       if e["risk_score"] > entry["risk_score"])
        actual = {
            "target_family_verdict": entry["verdict"],
            "target_family_rank": rank,
            "target_family_risk_score": entry["risk_score"],
            "top_family": report["auto_rejected_families"][0]["family"],
            "why_not_boilerplate": report["metadata"]["why_not_boilerplate"],
            "recommended_action": report["summary"]["recommended_action"],
        }
        expected = {
            "target_family_verdict": "CLOSED_DUPLICATE",
            "target_family_rank": 1,
            "top_family": family["family"],
            "why_not_boilerplate": True,
            "recommended_action": "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
        }
        checks = [
            (entry["verdict"] == "CLOSED_DUPLICATE",
             f"family {family['short_id']} verdict {entry['verdict']} != CLOSED_DUPLICATE"),
            (rank == 1 and report["auto_rejected_families"][0]["family"] == family["family"],
             f"family {family['short_id']} not ranked #1"),
            (report["metadata"]["why_not_boilerplate"] is True,
             f"family {family['short_id']} boilerplate not flagged"),
            (report["summary"]["recommended_action"] == "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
             f"family {family['short_id']} action {report['summary']['recommended_action']}"),
            (entry["required_burden"].startswith("Name the closed assumption broken:"),
             f"family {family['short_id']} missing required burden"),
        ] + _invariant_checks(report)
        st.record(f"family_{family['short_id']}_closed_duplicate", "family_closed_duplicate",
                  expected, actual, checks)

    # ---- 3. Clean non-duplicate control -----------------------------------
    report = ba.audit_manifest(_clean_manifest(), auto_read_adjacent=False)
    total_hits = sum(len(e["matched_signatures"]) for e in report["buckets"] + report["auto_rejected_families"])
    all_adjacent = all(e["verdict"] == "ADJACENT_NOT_DUPLICATE"
                       for e in report["buckets"] + report["auto_rejected_families"])
    actual = {
        "closed_duplicate_bucket_ids": report["summary"]["closed_duplicate_bucket_ids"],
        "closed_duplicate_families": report["summary"]["closed_duplicate_families"],
        "needs_manual_review_bucket_ids": report["summary"]["needs_manual_review_bucket_ids"],
        "metadata_flags": report["metadata"]["flags"],
        "why_not_boilerplate": report["metadata"]["why_not_boilerplate"],
        "recommended_action": report["summary"]["recommended_action"],
        "total_signature_hits": total_hits,
        "all_verdicts_adjacent": all_adjacent,
    }
    expected = {
        "closed_duplicate_bucket_ids": [],
        "closed_duplicate_families": [],
        "needs_manual_review_bucket_ids": [],
        "metadata_flags": [],
        "why_not_boilerplate": False,
        "recommended_action": "NO_DUPLICATE_DETECTED",
        "total_signature_hits": 0,
        "all_verdicts_adjacent": True,
    }
    checks = [
        (report["summary"]["closed_duplicate_bucket_ids"] == [], "clean control produced closed bucket"),
        (report["summary"]["closed_duplicate_families"] == [], "clean control produced closed family"),
        (report["summary"]["needs_manual_review_bucket_ids"] == [], "clean control needs manual review"),
        (report["metadata"]["flags"] == [], f"clean control flags {report['metadata']['flags']}"),
        (report["metadata"]["why_not_boilerplate"] is False, "clean why_not flagged boilerplate"),
        (report["summary"]["recommended_action"] == "NO_DUPLICATE_DETECTED",
         f"clean control action {report['summary']['recommended_action']}"),
        (total_hits == 0, f"clean control matched {total_hits} signatures"),
        (all_adjacent, "clean control has non-ADJACENT verdict"),
    ]
    st.record("clean_non_duplicate_control", "clean_control", expected, actual, checks)

    # ---- 4. Metadata / boilerplate flag cases ------------------------------
    metadata_cases = [
        (
            "meta_missing_novelty",
            _clean_manifest(novelty=False),
            {"closest_buckets_missing_or_invalid", "why_not_missing", "novelty_missing_or_invalid"},
            True,
            "MANUAL_REVIEW_REQUIRED",
        ),
        (
            "meta_invalid_closest_buckets",
            _clean_manifest(closest=[0, 29, "x"]),
            {"closest_buckets_missing_or_invalid"},
            False,
            "MANUAL_REVIEW_REQUIRED",
        ),
        (
            "meta_empty_closest_buckets",
            _clean_manifest(closest=[]),
            {"closest_buckets_missing_or_invalid"},
            False,
            "MANUAL_REVIEW_REQUIRED",
        ),
        (
            "meta_boilerplate_why_not",
            _clean_manifest(why=BOILERPLATE_WHY),
            {"why_not_boilerplate"},
            True,
            "MANUAL_REVIEW_REQUIRED",
        ),
        (
            "meta_placeholder_why_not",
            _clean_manifest(why=PLACEHOLDER_WHY),
            {"why_not_boilerplate"},
            True,
            "MANUAL_REVIEW_REQUIRED",
        ),
        (
            "meta_short_why_not",
            _clean_manifest(why=SHORT_WHY),
            {"why_not_too_short", "why_not_boilerplate"},
            True,
            "MANUAL_REVIEW_REQUIRED",
        ),
    ]
    for case_id, manifest, required_flags, expected_boiler, expected_action in metadata_cases:
        report = ba.audit_manifest(manifest, auto_read_adjacent=False)
        flags = report["metadata"]["flags"]
        actual = {
            "flags": flags,
            "why_not_boilerplate": report["metadata"]["why_not_boilerplate"],
            "recommended_action": report["summary"]["recommended_action"],
            "closest_buckets_valid": report["metadata"]["closest_buckets_valid"],
        }
        expected = {
            "flags_superset_of": sorted(required_flags),
            "why_not_boilerplate": expected_boiler,
            "recommended_action": expected_action,
        }
        checks = [
            (required_flags.issubset(set(flags)),
             f"{case_id} flags {flags} missing {sorted(required_flags - set(flags))}"),
            (report["metadata"]["why_not_boilerplate"] is expected_boiler,
             f"{case_id} boilerplate={report['metadata']['why_not_boilerplate']} expected {expected_boiler}"),
            (report["summary"]["recommended_action"] == expected_action,
             f"{case_id} action {report['summary']['recommended_action']}"),
        ] + _invariant_checks(report)
        st.record(case_id, "metadata_flags", expected, actual, checks)

    # Valid metadata must not raise any flag.
    report = ba.audit_manifest(_clean_manifest(), auto_read_adjacent=False)
    actual = {"flags": report["metadata"]["flags"], "ok": report["metadata"]["ok"]}
    expected = {"flags": [], "ok": True}
    checks = [
        (report["metadata"]["flags"] == [], f"valid metadata flagged {report['metadata']['flags']}"),
        (report["metadata"]["ok"] is True, "valid metadata not ok"),
    ]
    st.record("meta_valid_no_flags", "metadata_flags", expected, actual, checks)

    # ---- 4b. Rebuttal precision: adversarial generic prose must be flagged,
    #          while concrete broken-assumption constructions are accepted. ----
    precision_cases = [
        (
            "rebuttal_generic_wordplay_boilerplate",
            "This is a completely new framework that ranks as genuinely novel: it breaks new ground beyond all prior methods.",
            True,
            False,
        ),
        (
            "rebuttal_namedrop_boilerplate",
            "Unlike Bucket 27 (Fixed-Level Terwilliger / Lasserre-k Hierarchy), this is a completely new approach that breaks new ground.",
            True,
            False,
        ),
        (
            "rebuttal_specific_relax_accepted",
            "Unlike Bucket 27, this candidate relaxes the fixed-level conditioning restriction: its moment hierarchy level grows with d, so it is not a fixed-level Lasserre SDP.",
            False,
            True,
        ),
        (
            "rebuttal_specific_escape_accepted",
            "Our construction is not a degree-2 RLT or Shor LP; it uses genuine degree-4 moments and escapes the quadratic moment constraint.",
            False,
            True,
        ),
    ]
    for case_id, why, expected_boiler, expected_plausible in precision_cases:
        report = ba.audit_manifest(_clean_manifest(why=why, closest=[27]),
                                   auto_read_adjacent=False)
        actual = {
            "why_not_boilerplate": report["metadata"]["why_not_boilerplate"],
            "boilerplate_reasons": report["metadata"]["why_not_boilerplate_reasons"],
            "plausible_broken_assumption": report["rebuttal_analysis"]["plausible_broken_assumption"],
            "concrete_break_patterns": len(report["rebuttal_analysis"]["concrete_break_patterns"]),
            "distinctive_terms": report["rebuttal_analysis"]["distinctive_terms"],
        }
        expected = {
            "why_not_boilerplate": expected_boiler,
            "plausible_broken_assumption": expected_plausible,
        }
        checks = [
            (report["metadata"]["why_not_boilerplate"] is expected_boiler,
             f"{case_id} boilerplate={report['metadata']['why_not_boilerplate']} expected {expected_boiler}"),
            (report["rebuttal_analysis"]["plausible_broken_assumption"] is expected_plausible,
             f"{case_id} plausible={report['rebuttal_analysis']['plausible_broken_assumption']} expected {expected_plausible}"),
            (("why_not_boilerplate" in report["metadata"]["flags"]) is expected_boiler,
             f"{case_id} why_not_boilerplate flag mismatch"),
        ]
        st.record(case_id, "rebuttal_precision", expected, actual, checks)

    # ---- 5. File ingestion: auto-read evaluate.py + CLI --text ------------
    with tempfile.TemporaryDirectory() as td:
        root = Path(td)
        # 5a. Hidden mechanism only in evaluate.py next to manifest.
        b20 = ba.BUCKETS[19]  # Bucket 20: l_infinity & Degree-2 / Shor ...
        manifest = {
            "candidate_id": "SYN-HIDDEN-EVAL",
            "species": "species2",
            "claim": "A synthetic numerical table with generic wording only.",
            "definitions": "Generic placeholder definitions that do not mention the mechanism.",
            "script": "evaluate.py",
            "novelty": {
                "closest_buckets": [20],
                "why_not_any_closed_bucket": BOILERPLATE_WHY,
                "prior_art_queries": ["synthetic ingestion test"],
            },
        }
        case_dir = root / "hidden_eval"
        case_dir.mkdir(parents=True, exist_ok=True)
        (case_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        eval_src = "\n".join(
            [
                "#!/usr/bin/env python3",
                "# Synthetic evaluator leaking the closed mechanism only in code comments.",
                f"# Mechanism: {'; '.join(b20['core_signatures'])}",
                "def compute():",
                "    return {}",
            ]
        )
        (case_dir / "evaluate.py").write_text(eval_src, encoding="utf-8")
        report = ba.audit_paths(case_dir / "manifest.json")
        entry = next(e for e in report["buckets"] if e["id"] == 20)
        actual = {
            "bucket20_verdict": entry["verdict"],
            "bucket20_core_matches": entry["matched_core_signatures"],
            "top_bucket_id": report["buckets"][0]["id"],
            "auto_read_sources": [s["source"].split("/")[-1] for s in report["sources"]],
            "recommended_action": report["summary"]["recommended_action"],
        }
        expected = {
            "bucket20_verdict": "CLOSED_DUPLICATE",
            "top_bucket_id": 20,
            "auto_read_sources_contains": "evaluate.py",
            "recommended_action": "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
        }
        checks = [
            (entry["verdict"] == "CLOSED_DUPLICATE",
             f"auto-read evaluate.py: bucket 20 verdict {entry['verdict']}"),
            (report["buckets"][0]["id"] == 20,
             f"auto-read evaluate.py: top bucket {report['buckets'][0]['id']} != 20"),
            (any("evaluate.py" in s["source"] for s in report["sources"]),
             "auto-read evaluate.py not listed in sources"),
            (report["summary"]["recommended_action"] == "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
             f"auto-read action {report['summary']['recommended_action']}"),
        ] + _invariant_checks(report)
        st.record("ingest_auto_read_evaluate_py", "file_ingestion", expected, actual, checks)

        # 5b. Hidden mechanism only in an explicit --text extra file, via CLI.
        cli_dir = root / "cli_case"
        cli_dir.mkdir(parents=True, exist_ok=True)
        b27 = ba.BUCKETS[26]  # Bucket 27: Fixed-Level Terwilliger / Lasserre-k
        manifest2 = _clean_manifest(closest=[27], why=BOILERPLATE_WHY)
        manifest2["candidate_id"] = "SYN-CLI-TEXT"
        manifest2["script"] = "nonexistent_script_not_read.py"
        (cli_dir / "manifest.json").write_text(json.dumps(manifest2, indent=2), encoding="utf-8")
        (cli_dir / "notes.txt").write_text(
            "Extra candidate notes: " + "; ".join(b27["core_signatures"]) + "\n", encoding="utf-8"
        )
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run(
            [
                sys.executable, "-B", "-W", "error", str(HERE / "bucket_audit.py"),
                "--manifest", str(cli_dir / "manifest.json"),
                "--text", str(cli_dir / "notes.txt"),
            ],
            cwd=str(HERE),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        cli_ok = False
        cli_actual: dict = {"exit_code": proc.returncode, "stderr": proc.stderr.strip()[-500:]}
        if proc.returncode == 0:
            try:
                out = json.loads(proc.stdout)
                b27_entry = next(e for e in out["buckets"] if e["id"] == 27)
                b_scores = [e["risk_score"] for e in out["buckets"]]
                f_scores = [e["risk_score"] for e in out["auto_rejected_families"]]
                cli_actual.update(
                    {
                        "top_bucket_id": out["buckets"][0]["id"],
                        "bucket27_verdict": b27_entry["verdict"],
                        "bucket_scores_descending": b_scores == sorted(b_scores, reverse=True),
                        "family_scores_descending": f_scores == sorted(f_scores, reverse=True),
                        "bucket_count": len(out["buckets"]),
                        "family_count": len(out["auto_rejected_families"]),
                        "recommended_action": out["summary"]["recommended_action"],
                    }
                )
                cli_ok = True
            except Exception as exc:  # noqa: BLE001
                cli_actual["json_error"] = f"{type(exc).__name__}: {exc}"
        actual = cli_actual
        expected = {
            "exit_code": 0,
            "top_bucket_id": 27,
            "bucket27_verdict": "CLOSED_DUPLICATE",
            "bucket_scores_descending": True,
            "family_scores_descending": True,
            "bucket_count": 28,
            "family_count": 5,
            "recommended_action": "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
        }
        checks = [
            (proc.returncode == 0, f"CLI exit code {proc.returncode}; stderr={proc.stderr[-300:]}"),
            (cli_ok, "CLI stdout was not one parseable JSON object"),
            (cli_actual.get("top_bucket_id") == 27,
             f"CLI top bucket {cli_actual.get('top_bucket_id')} != 27"),
            (cli_actual.get("bucket27_verdict") == "CLOSED_DUPLICATE",
             f"CLI bucket27 verdict {cli_actual.get('bucket27_verdict')}"),
            (cli_actual.get("bucket_scores_descending") is True, "CLI bucket scores not descending"),
            (cli_actual.get("family_scores_descending") is True, "CLI family scores not descending"),
            (cli_actual.get("bucket_count") == 28, "CLI did not print 28 buckets"),
            (cli_actual.get("family_count") == 5, "CLI did not print 5 families"),
            (cli_actual.get("recommended_action") == "REJECT_AS_CLOSED_BUCKET_DUPLICATE",
             f"CLI action {cli_actual.get('recommended_action')}"),
        ]
        st.record("cli_text_file_sorted_json", "cli", expected, actual, checks)

        # 5c. CLI --json-out reaches the same verdict as stdout.
        out_path = cli_dir / "report.json"
        proc2 = subprocess.run(
            [
                sys.executable, "-B", "-W", "error", str(HERE / "bucket_audit.py"),
                "--manifest", str(cli_dir / "manifest.json"),
                "--text", str(cli_dir / "notes.txt"),
                "--json-out", str(out_path),
            ],
            cwd=str(HERE),
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        match = False
        if proc2.returncode == 0 and out_path.is_file():
            try:
                match = json.loads(out_path.read_text(encoding="utf-8")) == json.loads(proc2.stdout)
            except Exception:  # noqa: BLE001
                match = False
        actual = {"exit_code": proc2.returncode, "json_out_matches_stdout": match}
        expected = {"exit_code": 0, "json_out_matches_stdout": True}
        checks = [
            (proc2.returncode == 0, f"CLI --json-out exit code {proc2.returncode}"),
            (match, "CLI --json-out file differs from stdout report"),
        ]
        st.record("cli_json_out_matches_stdout", "cli", expected, actual, checks)

    result = st.report()
    print(json.dumps(result, indent=2))
    return 0 if result["failed"] == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
