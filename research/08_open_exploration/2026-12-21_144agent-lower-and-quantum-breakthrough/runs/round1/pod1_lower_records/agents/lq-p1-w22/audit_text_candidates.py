#!/usr/bin/env python3
"""Independent audit of explicit text-coordinate candidate witnesses in Pod 1.

Explicitly covers (per lead lq-pod1 recovery request):
  - lq-p1-w09/output/lns_s13_M1120.txt  (d=6, expected M=1120)
  - lq-p1-w09/output/lns_s13_M1119.txt  (d=6, expected M=1119)
  - lq-p1-w09/output/lns_s12_M1119.txt  (d=6, expected M=1119)
and auto-discovers any other plain-text coordinate dump (>=500 coordinate
lines, consistent dimension, >=90% of data lines parse as integer vectors in
[0,6]^d) under lq-p1-w09 and lq-p1-w06.  For lq-p1-w06 it records the absence
of an M=1119 coordinate file and the retraction note.

Every candidate is verified by the same two independent exact methods as
verify_witness.py (big-integer 7^d-bit bitmask + direct cyclic Chebyshev
pairwise test), with exact SHA-256 and exact rational baseline flag.  Text
candidates are also compared by point set with any witness_*.json files.

Writes text_candidates_report.json. Audit only -- no record claim.
"""

from __future__ import annotations

import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import verify_witness as vw  # noqa: E402

CAMP = HERE.parents[4]
AGENTS = CAMP / "runs" / "round1" / "pod1_lower_records" / "agents"

EXPLICIT = [
    ("lq-p1-w09/output/lns_s13_M1120.txt", 6, 1120),
    ("lq-p1-w09/output/lns_s13_M1119.txt", 6, 1119),
    ("lq-p1-w09/output/lns_s12_M1119.txt", 6, 1119),
]
DISCOVERY_DIRS = ["lq-p1-w09", "lq-p1-w06"]
TEXT_SUFFIXES = {".txt", ".log", ".csv", ".dat"}


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def try_parse_coord_lines(path: Path, min_points: int = 500):
    """Return (d, points, n_valid, n_data) if path looks like a coordinate dump."""
    try:
        raw = path.read_bytes()
    except OSError:
        return None
    if len(raw) > 4_000_000:
        return None
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError:
        return None
    n_valid = 0
    n_data = 0
    dims = set()
    pts = []
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        n_data += 1
        toks = s.split()
        try:
            vals = [int(t) for t in toks]
        except ValueError:
            continue
        if not vals or any(v < 0 or v > 6 for v in vals):
            continue
        dims.add(len(vals))
        pts.append(tuple(vals))
        n_valid += 1
    if (
        n_valid >= min_points
        and n_data > 0
        and n_valid >= 0.9 * n_data
        and len(dims) == 1
    ):
        return {"d": dims.pop(), "points": pts, "n_valid": n_valid, "n_data": n_data}
    return None


def point_set_of_json(path: Path):
    try:
        obj = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:
        return {"error": "%s: %s" % (type(exc).__name__, exc)}
    if not isinstance(obj, dict):
        return {"error": "not an object"}
    pts = obj.get("points")
    if not isinstance(pts, list):
        return {"error": "points not a list"}
    try:
        s = set(tuple(int(v) for v in p) for p in pts)
    except Exception as exc:
        return {"error": "%s: %s" % (type(exc).__name__, exc)}
    return {
        "witness_id": obj.get("witness_id"),
        "d": obj.get("d"),
        "claimed_M": obj.get("claimed_M"),
        "n_points": len(pts),
        "n_distinct": len(s),
        "set": s,
    }


def main():
    t_all = time.perf_counter()
    out = {
        "agent": "lq-p1-w22",
        "pod": "pod1_lower_records",
        "role": "independent exact audit of explicit text-coordinate candidates (no record claim)",
        "generated_utc": utc_now(),
        "baseline": vw.BASELINE_STR,
        "explicit_candidates_requested": [
            {"path": "agents/" + rel, "d": d, "expected_M": m} for rel, d, m in EXPLICIT
        ],
        "candidates": [],
        "w06_status": {},
        "pairwise_text_relations": [],
        "json_witness_point_sets": [],
    }

    # ---- discover coordinate-like text files in the two named worker dirs ----
    discovered = {}
    for worker in DISCOVERY_DIRS:
        wd = AGENTS / worker
        if not wd.exists():
            continue
        for f in sorted(wd.rglob("*")):
            if not f.is_file() or f.suffix.lower() not in TEXT_SUFFIXES:
                continue
            rec = try_parse_coord_lines(f)
            if rec is not None:
                rel = f.relative_to(AGENTS).as_posix()
                discovered[rel] = rec

    # ---- build candidate list: explicit first, then additional discovered ----
    cand_specs = []
    seen = set()
    for rel, d, m in EXPLICIT:
        cand_specs.append((rel, d, m, "explicit_request"))
        seen.add(rel)
    for rel, rec in sorted(discovered.items()):
        if rel in seen:
            continue
        cand_specs.append((rel, rec["d"], rec["n_valid"], "auto_discovered_coordinate_dump"))
        seen.add(rel)

    # ---- JSON witness point sets for cross-comparison ----
    json_sets = {}
    for jf in sorted(AGENTS.rglob("witness_*.json")):
        if not jf.is_file():
            continue
        js = point_set_of_json(jf)
        rel = jf.relative_to(AGENTS).as_posix()
        entry = {
            "path": "agents/" + rel,
            "sha256": vw.sha256_bytes(jf.read_bytes()),
        }
        if "error" in js:
            entry["error"] = js["error"]
        else:
            entry.update(
                {
                    "witness_id": js["witness_id"],
                    "d": js["d"],
                    "claimed_M": js["claimed_M"],
                    "n_points": js["n_points"],
                    "n_distinct": js["n_distinct"],
                }
            )
            json_sets[rel] = js
        out["json_witness_point_sets"].append(entry)

    # ---- verify every text candidate ----
    candidate_sets = {}
    for rel, d, expM, why in cand_specs:
        path = AGENTS / rel
        if not path.exists():
            out["candidates"].append(
                {
                    "path": "agents/" + rel,
                    "d": d,
                    "expected_M": expM,
                    "pass": False,
                    "fail": True,
                    "error": "file not found",
                    "why_included": why,
                    "timestamp_utc": utc_now(),
                }
            )
            continue
        r = vw.verify_one_seed(path, d, expM)
        pts, _, bad, _ = vw.parse_seed_file(path, d)
        ps = set(pts)
        candidate_sets[rel] = {"d": d, "set": ps, "M": len(pts), "sha256": r["sha256"]}
        # point-set equality against JSON witnesses
        matches = []
        for jrel, js in json_sets.items():
            if "error" in js:
                continue
            if js["set"] == ps:
                matches.append(
                    {
                        "path": "agents/" + jrel,
                        "witness_id": js["witness_id"],
                        "same_point_set": True,
                    }
                )
            elif js["d"] == d:
                inter = len(js["set"] & ps)
                if inter > 0:
                    matches.append(
                        {
                            "path": "agents/" + jrel,
                            "witness_id": js["witness_id"],
                            "same_point_set": False,
                            "intersection_size": inter,
                            "union_size": len(js["set"] | ps),
                        }
                    )
        rec = {
            "path": "agents/" + rel,
            "why_included": why,
            "d": d,
            "expected_M": expM,
            "parsed_M": r["parsed_M"],
            "M_matches_expected": r["M_matches_expected"],
            "all_lines_parsed": r["all_lines_parsed"],
            "malformed_coordinate_lines": r["malformed_coordinate_lines"],
            "file_sha256": r["sha256"],
            "format_ok": r["format"]["ok"],
            "format_errors": r["format"]["errors"],
            "bitmask": r["methods"]["bitmask"],
            "direct_chebyshev": r["methods"]["direct_chebyshev"],
            "pass": r["pass"],
            "fail": r["fail"],
            "seed_check_pass": r["seed_check_pass"],
            "min_chebyshev_distance": r["methods"]["direct_chebyshev"].get(
                "min_chebyshev_distance_over_pairs"
            ),
            "conflict_pairs": r["methods"]["direct_chebyshev"].get("conflict_pairs"),
            "threshold_min_M_to_beat_certified_baseline": r[
                "threshold_min_M_to_beat_certified_baseline"
            ],
            "exact_inequality_M_gt_baseline_pow_d": r[
                "exact_inequality_M_gt_baseline_pow_d"
            ],
            "certified_baseline_improvement": r["certified_baseline_improvement"],
            "beats_seed_record": r["beats_seed_record"],
            "intermediate_record_only": r["intermediate_record_only"],
            "audit_note": r["audit_note"],
            "json_witness_point_set_matches": matches,
            "timestamp_utc": r["timestamp_utc"],
            "elapsed_s": r["elapsed_s"],
        }
        out["candidates"].append(rec)
        print(
            "text candidate %s | d=%d expected_M=%d parsed_M=%d bitmask=%s direct=%s conflict_pairs=%s pass=%s baseline_improvement=%s sha256=%s"
            % (
                rel,
                d,
                expM,
                r["parsed_M"],
                r["methods"]["bitmask"]["status"],
                r["methods"]["direct_chebyshev"]["status"],
                r["methods"]["direct_chebyshev"].get("conflict_pairs"),
                r["pass"],
                r["certified_baseline_improvement"],
                r["sha256"],
            )
        )

    # ---- pairwise relations among verified text candidates ----
    rels = list(candidate_sets.keys())
    for i in range(len(rels)):
        for j in range(i + 1, len(rels)):
            a, b = rels[i], rels[j]
            sa, sb = candidate_sets[a]["set"], candidate_sets[b]["set"]
            if candidate_sets[a]["d"] != candidate_sets[b]["d"]:
                continue
            out["pairwise_text_relations"].append(
                {
                    "a": "agents/" + a,
                    "b": "agents/" + b,
                    "a_M": len(sa),
                    "b_M": len(sb),
                    "intersection_size": len(sa & sb),
                    "a_subset_of_b": sa <= sb,
                    "b_subset_of_a": sb <= sa,
                    "same_point_set": sa == sb,
                }
            )

    # ---- lq-p1-w06 candidate status ----
    w06 = AGENTS / "lq-p1-w06"
    w06_files = sorted(p.relative_to(AGENTS).as_posix() for p in w06.rglob("*") if p.is_file()) if w06.exists() else []
    w06_coord = [rel for rel in w06_files if rel in discovered]
    w06_named_1119 = [rel for rel in w06_files if "1119" in rel.lower()]
    note_text = None
    note_path = w06 / "CORRECTION_NOTE.md"
    if note_path.exists():
        note_text = note_path.read_text(encoding="utf-8")
    out["w06_status"] = {
        "agent_dir": "agents/lq-p1-w06",
        "coordinate_like_text_files_found": w06_coord,
        "files_with_1119_in_name": w06_named_1119,
        "M1119_coordinate_witness_file_found": bool(w06_coord),
        "correction_note_exists": note_path.exists(),
        "correction_note_sha256": vw.sha256_bytes(note_path.read_bytes()) if note_path.exists() else None,
        "correction_note_excerpt": (
            note_text.strip().splitlines()[:8] if note_text else None
        ),
        "status": (
            "No explicit d=6 M=1119 coordinate file exists in lq-p1-w06; "
            "CORRECTION_NOTE.md retracts the earlier stale r=1 M=1119 report and "
            "states the corrected scan gives best gain 0 (no M=1119 witness from that route)."
            if not w06_coord
            else "Coordinate-like file(s) found in w06: see candidates[]."
        ),
        "timestamp_utc": utc_now(),
    }
    if w06_named_1119:
        print("w06 files with 1119 in name:", w06_named_1119)
    print(
        "w06 coordinate-like text candidates found: %d; M1119 coordinate witness found: %s"
        % (len(w06_coord), out["w06_status"]["M1119_coordinate_witness_file_found"])
    )

    out["n_candidates"] = len(out["candidates"])
    out["n_pass"] = sum(1 for c in out["candidates"] if c.get("pass") is True)
    out["n_fail"] = out["n_candidates"] - out["n_pass"]
    out["total_elapsed_s"] = round(time.perf_counter() - t_all, 3)
    p = HERE / "text_candidates_report.json"
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(
        "TEXT CANDIDATE SUMMARY: %d checked, %d pass, %d fail; wrote %s"
        % (out["n_candidates"], out["n_pass"], out["n_fail"], p)
    )


if __name__ == "__main__":
    main()
