#!/usr/bin/env python3
"""Validate the p6-w09 bucket-signature database against the obstruction map.

Checks (all deterministic, standard library only):
  * schema: bucket ids 1..28 exactly, required fields present and typed;
  * names byte-equal to checks/exclusion_buckets.json;
  * every signature regex compiles with re.IGNORECASE and each bucket has
    at least 4 patterns;
  * patterns are not bare generic words (banned list + generic-term boundary);
  * every bucket has negative_controls, none of which matches its own patterns;
  * closest_confusable_buckets reference valid, distinct bucket ids;
  * map_line points at the unique table row for that bucket id, and that row
    carries the bucket number and the substantive name tokens;
  * positive probes: one crafted probe per bucket must hit its own bucket at
    least probe_expected_min_hits (>=4) times and strictly more often than any
    other bucket; off-diagonal hits are reported as residual confusions;
  * auto_rejected_families: exact byte-equal copy of the five authoritative
    strings, per-bucket values null-or-member, coverage map complete and the
    exact inverse of the per-bucket values, and known anchor buckets present.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent

BANNED_GENERIC_PATTERNS = {
    "matrix", "matrices", "bound", "bounds", "graph", "graphs", "rank", "ranks",
    "theta", "vartheta", "sdp", "lp", "spectral", "fourier", "hilbert", "tensor",
    "tensors", "cone", "cones", "kernel", "kernels", "polynomial", "polynomials",
    "entropy", "energy", "clique", "cliques", "independent set", "shor", "psd",
    "haemers", "parseval", "phase", "leakage", "efficiency", "norm", "norms",
    "inequality", "relaxation", "idempotence", "booleanity", "pinching", "bessel",
    "slice rank", "projective", "semidefinite", "sos", "dnn", "ppt", "cp",
}

# Common/context-free terms: no signature pattern may match any of these alone.
GENERIC_TERMS = [
    "matrix", "matrices", "bound", "bounds", "graph", "graphs", "rank", "ranks",
    "theta", "vartheta", "sdp", "lp", "spectral", "fourier", "hilbert", "tensor",
    "tensors", "cone", "cones", "kernel", "kernels", "polynomial", "polynomials",
    "entropy", "energy", "clique", "cliques", "independent set", "shor", "psd",
    "haemers", "parseval", "phase", "leakage", "efficiency", "norm", "norms",
    "inequality", "relaxation", "function", "functions", "vector", "vectors",
    "measure", "value", "values", "mode", "modes", "block", "blocks", "field",
    "fields", "curve", "curves", "root", "roots", "ring", "code", "codes", "zero",
    "one", "two", "three", "degree", "linear", "positive", "negative", "global",
    "local", "upper bound", "lower bound", "product", "products", "dual", "primal",
    "complement", "cycle", "odd hole", "sos", "delta", "alpha", "beta", "gamma",
    "chi", "lambda", "rho", "sigma", "omega", "pi", "graphon", "booleanity",
    "idempotence", "3-tensor", "bessel", "slice rank", "signed", "weak", "strong",
    "scale", "radius", "projective", "semidefinite", "pinching", "polynomial method",
    "entropy method", "tensor rank", "zero-error",
]

REQUIRED_BUCKET_KEYS = (
    "id", "name", "auto_rejected_family", "signature_patterns",
    "negative_controls", "map_line", "closest_confusable_buckets",
)


def _find_campaign_root(start: Path) -> Path:
    for p in (start, *start.parents):
        if (p / "COMMON_BRIEF.md").is_file() and (p / "checks" / "exclusion_buckets.json").is_file():
            return p
    raise SystemExit("cannot locate campaign root containing COMMON_BRIEF.md and checks/exclusion_buckets.json")


def _find_repo_root(start: Path) -> Path:
    for p in (start, *start.parents):
        if (p / "lakefile.toml").is_file():
            return p
    raise SystemExit("cannot locate repository root containing lakefile.toml")


def _norm_tokens(text: str) -> list[str]:
    text = text.lower()
    text = re.sub(r"\\[a-z]+", " ", text)
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return [tok for tok in text.split() if tok]


def _name_overlap(bucket_name: str, row_line: str) -> float:
    name_tokens = _norm_tokens(bucket_name)
    if not name_tokens:
        return 0.0
    row_tokens = set(_norm_tokens(row_line))
    present = sum(1 for tok in name_tokens if tok in row_tokens)
    return present / len(name_tokens)


def _check(checks: list[dict], cid: str, passed: bool, detail: object) -> None:
    checks.append({"id": cid, "passed": bool(passed), "detail": detail})


def validate(signatures_path: Path, exclusion_path: Path, map_path: Path) -> dict:
    checks: list[dict] = []
    failures: list[str] = []

    def fail(msg: str) -> None:
        failures.append(msg)

    data = json.loads(signatures_path.read_text(encoding="utf-8"))
    exclusion = json.loads(exclusion_path.read_text(encoding="utf-8"))
    map_bytes = map_path.read_bytes()
    map_lines = map_bytes.decode("utf-8").splitlines()

    ex_buckets = exclusion["buckets"]
    ex_names = {b["id"]: b["name"] for b in ex_buckets}
    ex_ids = [b["id"] for b in ex_buckets]
    ex_families = list(exclusion["auto_rejected_families"])

    _check(checks, "schema.top_level_object", isinstance(data, dict), type(data).__name__)
    buckets = data.get("buckets") if isinstance(data, dict) else None
    _check(checks, "schema.buckets_is_list", isinstance(buckets, list), type(buckets).__name__)
    if not isinstance(buckets, list):
        buckets = []

    # --- ids -------------------------------------------------------------
    ids = [b.get("id") if isinstance(b, dict) else None for b in buckets]
    ids_ok = (
        ids == list(range(1, 29))
        and all(type(x) is int for x in ids)
        and ex_ids == list(range(1, 29))
    )
    _check(checks, "schema.ids_1_to_28_exact", ids_ok, {"signature_ids": ids, "exclusion_ids": ex_ids})
    if not ids_ok:
        fail(f"ids: expected 1..28 in order, got {ids}")

    # --- required fields ------------------------------------------------
    missing_fields: dict[int, list[str]] = {}
    for b in buckets:
        if not isinstance(b, dict):
            continue
        missing = [k for k in REQUIRED_BUCKET_KEYS if k not in b]
        if missing:
            missing_fields[b.get("id")] = missing
    _check(checks, "schema.required_fields", not missing_fields, missing_fields)
    if missing_fields:
        fail(f"required_fields: {missing_fields}")

    # --- names byte-equal to exclusion_buckets.json ----------------------
    name_mismatches = []
    for b in buckets:
        if not isinstance(b, dict):
            continue
        bid = b.get("id")
        got = b.get("name")
        want = ex_names.get(bid)
        if not isinstance(got, str) or not isinstance(want, str) or got.encode("utf-8") != want.encode("utf-8"):
            name_mismatches.append({"id": bid, "got": got, "expected": want})
    _check(checks, "schema.names_byte_equal", not name_mismatches and len(buckets) == 28, name_mismatches or "28/28 byte-equal")
    if name_mismatches:
        fail(f"names: {name_mismatches}")

    # --- regex compilation, count, distinctness, banned generics --------
    compile_errors: list[dict] = []
    count_shortfalls: list[dict] = []
    duplicate_patterns: list[dict] = []
    banned_hits: list[dict] = []
    generic_hits: list[dict] = []
    compiled: dict[int, list[re.Pattern[str]]] = {}
    pattern_global: dict[str, list[int]] = {}
    for b in buckets:
        if not isinstance(b, dict):
            continue
        bid = b.get("id")
        pats = b.get("signature_patterns")
        if not isinstance(pats, list):
            compile_errors.append({"id": bid, "error": "signature_patterns not a list"})
            compiled[bid] = []
            continue
        if len(pats) < 4:
            count_shortfalls.append({"id": bid, "count": len(pats)})
        seen_here: set[str] = set()
        regs: list[re.Pattern[str]] = []
        for pat in pats:
            if not isinstance(pat, str) or not pat.strip():
                compile_errors.append({"id": bid, "pattern": pat, "error": "not a non-empty string"})
                continue
            if pat in seen_here:
                duplicate_patterns.append({"id": bid, "pattern": pat})
            seen_here.add(pat)
            pattern_global.setdefault(pat, []).append(bid)
            try:
                reg = re.compile(pat, re.IGNORECASE)
            except re.error as exc:
                compile_errors.append({"id": bid, "pattern": pat, "error": str(exc)})
                continue
            regs.append(reg)
            if pat.strip().lower() in BANNED_GENERIC_PATTERNS:
                banned_hits.append({"id": bid, "pattern": pat})
            for term in GENERIC_TERMS:
                if reg.search(term):
                    generic_hits.append({"id": bid, "pattern": pat, "generic_term": term})
        compiled[bid] = regs
    _check(checks, "schema.patterns_compile", not compile_errors, compile_errors or "all regexes compile")
    _check(checks, "schema.patterns_min_4", not count_shortfalls and len(buckets) == 28, count_shortfalls or {"min": min((len(b["signature_patterns"]) for b in buckets), default=0)})
    _check(checks, "schema.patterns_distinct_within_bucket", not duplicate_patterns, duplicate_patterns or "no duplicates within a bucket")
    _check(checks, "schema.no_banned_generic_patterns", not banned_hits, banned_hits or "no banned generic patterns")
    _check(checks, "schema.generic_term_boundary", not generic_hits, generic_hits or f"0/{len(GENERIC_TERMS)} generic terms matched")
    for label, bad in (("compile", compile_errors), ("min4", count_shortfalls), ("dup", duplicate_patterns), ("banned", banned_hits), ("generic", generic_hits)):
        if bad:
            fail(f"patterns.{label}: {bad[:8]}")

    # --- negative controls ----------------------------------------------
    neg_problems: list[dict] = []
    neg_self_matches: list[dict] = []
    neg_total = 0
    for b in buckets:
        if not isinstance(b, dict):
            continue
        bid = b.get("id")
        negs = b.get("negative_controls")
        if not isinstance(negs, list) or not negs or not all(isinstance(x, str) and x.strip() for x in negs):
            neg_problems.append({"id": bid, "negative_controls": negs})
            continue
        for term in negs:
            neg_total += 1
            for pat, reg in zip(b.get("signature_patterns", []), compiled.get(bid, [])):
                if reg.search(term):
                    neg_self_matches.append({"id": bid, "negative_control": term, "pattern": pat})
    _check(checks, "schema.negative_controls_present", not neg_problems, neg_problems or {"buckets": 28, "controls": neg_total})
    _check(checks, "negative_controls.no_self_match", not neg_self_matches, neg_self_matches or f"{neg_total} controls tested, 0 self-matches")
    if neg_problems:
        fail(f"negative_controls.present: {neg_problems}")
    if neg_self_matches:
        fail(f"negative_controls.no_self_match: {neg_self_matches[:8]}")

    # --- closest confusable buckets -------------------------------------
    conf_problems: list[dict] = []
    for b in buckets:
        if not isinstance(b, dict):
            continue
        bid = b.get("id")
        conf = b.get("closest_confusable_buckets")
        ok = (
            isinstance(conf, list)
            and len(conf) >= 1
            and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28 for x in conf)
            and len(set(conf)) == len(conf)
            and bid not in conf
        )
        if not ok:
            conf_problems.append({"id": bid, "closest_confusable_buckets": conf})
    _check(checks, "schema.closest_confusable_valid", not conf_problems, conf_problems or "28/28 valid non-self references")
    if conf_problems:
        fail(f"closest_confusable: {conf_problems}")

    # --- map line checks -------------------------------------------------
    row_lines: dict[int, int] = {}
    row_re = re.compile(r"^\|\s*\*\*(\d+)\.")
    for lineno, line in enumerate(map_lines, start=1):
        m = row_re.match(line)
        if m:
            row_lines[int(m.group(1))] = lineno
    source_lines = str(exclusion.get("source_lines", ""))
    range_lo = range_hi = None
    m_range = re.fullmatch(r"(\d+)-(\d+)", source_lines.strip())
    if m_range:
        range_lo, range_hi = int(m_range.group(1)), int(m_range.group(2))
    map_problems: list[dict] = []
    map_details: dict[int, dict] = {}
    for b in buckets:
        if not isinstance(b, dict):
            continue
        bid = b.get("id")
        ml = b.get("map_line")
        line_text = map_lines[ml - 1] if type(ml) is int and 1 <= ml <= len(map_lines) else None
        id_marker = bool(line_text and re.match(rf"^\|\s*\*\*{bid}\.", line_text))
        overlap = _name_overlap(b.get("name", ""), line_text or "")
        in_source_range = bool(
            range_lo is not None and range_hi is not None and type(ml) is int and range_lo <= ml <= range_hi
        )
        ok = (
            type(ml) is int
            and 1 <= ml <= len(map_lines)
            and row_lines.get(bid) == ml
            and id_marker
            and overlap >= 0.6
            and in_source_range
        )
        map_details[bid] = {
            "map_line": ml,
            "expected_row_line": row_lines.get(bid),
            "id_marker": id_marker,
            "name_token_overlap": round(overlap, 4),
            "in_declared_source_range": in_source_range,
            "ok": ok,
        }
        if not ok:
            map_problems.append({"id": bid, **map_details[bid]})
    _check(checks, "map.lines_exist_and_match_rows", not map_problems and sorted(row_lines) == list(range(1, 29)), map_problems or {"rows_found": len(row_lines), "declared_source_lines": source_lines})
    if map_problems:
        fail(f"map_lines: {map_problems}")
    map_name_mismatch = [d for d in map_details.values() if not d["id_marker"] or d["name_token_overlap"] < 0.6]

    # --- probes ----------------------------------------------------------
    probe_structural_problems: list[dict] = []
    probe_min_hits_failures: list[dict] = []
    strict_max_failures: list[dict] = []
    residual_confusions: list[dict] = []
    residual_confusion_pairs: list[str] = []
    bucket_results: list[dict] = []
    score_matrix: list[dict] = []
    compiled_ids = [b["id"] for b in buckets if isinstance(b, dict)]
    for b in buckets:
        if not isinstance(b, dict):
            continue
        bid = b.get("id")
        probe = b.get("positive_probe")
        min_hits = b.get("probe_expected_min_hits", 4)
        if not isinstance(probe, str) or not probe.strip() or not isinstance(min_hits, int) or min_hits < 4:
            probe_structural_problems.append({"id": bid, "positive_probe": probe, "probe_expected_min_hits": min_hits})
            continue
        scores: dict[int, int] = {}
        matched: dict[int, list[str]] = {}
        for other in compiled_ids:
            hits = 0
            hit_pats: list[str] = []
            for pat, reg in zip(next(x for x in buckets if x["id"] == other)["signature_patterns"], compiled[other]):
                if reg.search(probe):
                    hits += 1
                    hit_pats.append(pat)
            scores[other] = hits
            matched[other] = hit_pats
        own = scores[bid]
        others = [(other, scores[other]) for other in compiled_ids if other != bid]
        top_other_id, top_other_hits = max(others, key=lambda t: (t[1], -t[0]))
        reported_top_other_id = top_other_id if top_other_hits > 0 else None
        strictly_max = own > top_other_hits
        min_ok = own >= min_hits
        off_diagonal = [
            {"bucket": other, "hits": scores[other], "matched_patterns": matched[other]}
            for other in compiled_ids
            if other != bid and scores[other] > 0
        ]
        if not min_ok:
            probe_min_hits_failures.append({"id": bid, "own_hits": own, "required_min": min_hits})
        if not strictly_max:
            strict_max_failures.append({"id": bid, "own_hits": own, "top_other": top_other_id, "top_other_hits": top_other_hits})
        for item in off_diagonal:
            rec = {
                "probe_bucket": bid,
                "other_bucket": item["bucket"],
                "other_hits": item["hits"],
                "own_hits": own,
                "margin": own - item["hits"],
                "matched_patterns": item["matched_patterns"],
            }
            residual_confusions.append(rec)
            residual_confusion_pairs.append(f"p6-w09:{bid}->{item['bucket']}({item['hits']})")
        score_matrix.append({"probe_bucket": bid, "scores": {str(other): scores[other] for other in compiled_ids}})
        bucket_results.append(
            {
                "id": bid,
                "name": b.get("name"),
                "auto_rejected_family": b.get("auto_rejected_family"),
                "map_line": b.get("map_line"),
                "map_line_ok": map_details.get(bid, {}).get("ok", False),
                "patterns": len(b.get("signature_patterns", [])),
                "own_hits": own,
                "min_hits_required": min_hits,
                "own_top_other_bucket": reported_top_other_id,
                "own_top_other_hits": top_other_hits,
                "own_margin": own - top_other_hits,
                "strictly_max": strictly_max,
                "positive_probe_ok": bool(min_ok and strictly_max),
                "off_diagonal_hits": off_diagonal,
                "negative_controls_checked": len(b.get("negative_controls", [])),
                "closest_confusable_buckets": b.get("closest_confusable_buckets"),
            }
        )
    _check(checks, "probes.structural", not probe_structural_problems and len(bucket_results) == 28, probe_structural_problems or "28/28 probes present with min_hits >= 4")
    _check(checks, "probes.positive_min_hits", not probe_min_hits_failures, probe_min_hits_failures or {"all_pass": True, "min_own_hits": min((r["own_hits"] for r in bucket_results), default=0)})
    _check(checks, "probes.strict_own_max", not strict_max_failures, strict_max_failures or {"all_pass": True, "max_off_diagonal_hits": max((h["hits"] for r in bucket_results for h in r["off_diagonal_hits"]), default=0)})
    _check(checks, "probes.cross_negative_no_offdiag_hits", not residual_confusions, {"count": len(residual_confusions), "pairs": residual_confusion_pairs})
    _check(checks, "probes.residual_confusions", True, {"count": len(residual_confusions), "pairs": residual_confusion_pairs})
    if probe_structural_problems:
        fail(f"probes.structural: {probe_structural_problems}")
    if probe_min_hits_failures:
        fail(f"probes.positive_min_hits: {probe_min_hits_failures}")
    if strict_max_failures:
        fail(f"probes.strict_own_max: {strict_max_failures}")

    # --- auto-rejected families -----------------------------------------
    fam_list = data.get("auto_rejected_families")
    fam_byte_equal = (
        isinstance(fam_list, list)
        and len(fam_list) == len(ex_families)
        and all(isinstance(a, str) and isinstance(b, str) and a.encode("utf-8") == b.encode("utf-8") for a, b in zip(fam_list, ex_families))
    )
    _check(checks, "auto_rejected.families_byte_equal", fam_byte_equal, fam_list)
    if not fam_byte_equal:
        fail(f"auto_rejected_families mismatch: {fam_list} vs {ex_families}")

    fam_set = set(ex_families)
    bad_values = [
        {"id": b.get("id"), "auto_rejected_family": b.get("auto_rejected_family")}
        for b in buckets
        if isinstance(b, dict) and b.get("auto_rejected_family") is not None and b.get("auto_rejected_family") not in fam_set
    ]
    _check(checks, "auto_rejected.values_valid", not bad_values, bad_values or "all values null or an exact family string")
    if bad_values:
        fail(f"auto_rejected.values: {bad_values}")

    inverse: dict[str, list[int]] = {fam: [] for fam in ex_families}
    for b in buckets:
        if isinstance(b, dict) and b.get("auto_rejected_family") in inverse:
            inverse[b["auto_rejected_family"]].append(b["id"])
    uncovered = [fam for fam in ex_families if not inverse[fam]]
    _check(checks, "auto_rejected.coverage_complete", not uncovered, {"coverage": inverse})
    if uncovered:
        fail(f"auto_rejected uncovered: {uncovered}")

    declared_cov = data.get("auto_rejected_family_coverage")
    cov_consistent = isinstance(declared_cov, dict) and list(declared_cov.keys()) == ex_families and all(
        declared_cov.get(fam) == inverse[fam] for fam in ex_families
    )
    _check(checks, "auto_rejected.coverage_consistent", cov_consistent, {"declared": declared_cov, "inverse": inverse})
    if not cov_consistent:
        fail(f"auto_rejected.coverage_consistent: declared {declared_cov}")

    # Anchors: the unambiguous bucket->family correspondences required by the map.
    anchors_by_index = {0: {27}, 1: {3}, 2: {2, 16, 28}, 3: {20, 25}, 4: {14, 24}}
    anchors = {ex_families[i]: sorted(anchors_by_index[i]) for i in range(len(ex_families))}
    anchor_failures = [
        {"family": fam, "required": anchors[fam], "covered": inverse.get(fam, [])}
        for fam in ex_families
        if not set(anchors[fam]).issubset(set(inverse.get(fam, [])))
    ]
    _check(checks, "auto_rejected.anchors_present", not anchor_failures, anchor_failures or anchors)
    if anchor_failures:
        fail(f"auto_rejected.anchors: {anchor_failures}")

    # --- global pattern duplicate report (informational) -----------------
    shared_patterns = {pat: ids_ for pat, ids_ in pattern_global.items() if len(ids_) > 1}

    # --- assemble deterministic output -----------------------------------
    passed = all(c["passed"] for c in checks)
    output = {
        "tool": "p6-w09.validate_signatures",
        "version": "1.0",
        "passed": passed,
        "files": {
            "signatures": str(signatures_path.name),
            "signatures_sha256": hashlib.sha256(signatures_path.read_bytes()).hexdigest(),
            "exclusion_buckets_sha256": hashlib.sha256(exclusion_path.read_bytes()).hexdigest(),
            "source_map_sha256": hashlib.sha256(map_bytes).hexdigest(),
        },
        "summary": {
            "buckets": len(bucket_results),
            "names_byte_equal": len(bucket_results) - len(name_mismatches),
            "map_lines_ok": sum(1 for d in map_details.values() if d["ok"]),
            "regex_patterns_compiled": sum(len(v) for v in compiled.values()),
            "patterns_per_bucket_min": min((len(b.get("signature_patterns", [])) for b in buckets), default=0),
            "patterns_per_bucket_max": max((len(b.get("signature_patterns", [])) for b in buckets), default=0),
            "shared_patterns_across_buckets": shared_patterns,
            "generic_terms_tested": len(GENERIC_TERMS),
            "generic_term_violations": len(generic_hits),
            "negative_controls_tested": neg_total,
            "negative_control_self_matches": len(neg_self_matches),
            "positive_probes_passed": sum(1 for r in bucket_results if r["positive_probe_ok"]),
            "min_own_probe_hits": min((r["own_hits"] for r in bucket_results), default=0),
            "max_off_diagonal_probe_hits": max((h["hits"] for r in bucket_results for h in r["off_diagonal_hits"]), default=0),
            "residual_confusion_count": len(residual_confusions),
            "auto_rejected_families": len(ex_families),
            "auto_rejected_covered": len(ex_families) - len(uncovered),
            "auto_rejected_family_coverage": inverse,
            "failed_check_count": sum(1 for c in checks if not c["passed"]),
        },
        "checks": checks,
        "bucket_results": bucket_results,
        "auto_rejected_family_coverage": inverse,
        "residual_confusions": residual_confusions,
        "residual_confusion_pairs": residual_confusion_pairs,
        "score_matrix": score_matrix,
        "failures": failures,
    }
    return output


def main(argv: list[str] | None = None) -> int:
    campaign = _find_campaign_root(HERE)
    repo = _find_repo_root(HERE)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--signatures", type=Path, default=HERE / "bucket_signatures.json")
    parser.add_argument("--exclusion", type=Path, default=campaign / "checks" / "exclusion_buckets.json")
    parser.add_argument("--map", type=Path, default=repo / "research" / "01_spectral_and_upper_atlas" / "MASTER_OBSTRUCTION_MAP_2026-12-20.md")
    args = parser.parse_args(argv)
    result = validate(args.signatures.resolve(), args.exclusion.resolve(), args.map.resolve())
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
