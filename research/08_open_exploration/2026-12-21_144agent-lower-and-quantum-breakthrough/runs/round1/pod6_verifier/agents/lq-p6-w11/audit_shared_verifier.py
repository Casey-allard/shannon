"""Read-only audit of the shared verifier's discrete_witness validation path.

Imports checks/verify_lower_and_quantum.py (never modifies it), runs a battery
of strict-format cases through both the shared verifier and this worker's
prototype, and records any acceptance/spec mismatch.
"""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from discrete_format import validate_discrete_bytes

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
SHARED = ROOT / "checks" / "verify_lower_and_quantum.py"
RESULTS = HERE / "results"
OUT = RESULTS / "shared_verifier_audit.json"

spec = importlib.util.spec_from_file_location("campaign_verify_lower_and_quantum", SHARED)
shared = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shared)

SOURCE = {"pod": "pod6_verifier", "agent": "lq-p6-w11", "method": "audit"}


def base():
    return {
        "witness_id": "audit-valid",
        "kind": "discrete_z7",
        "d": 2,
        "claimed_M": 3,
        "points": [[0, 0], [2, 2], [4, 4]],
        "source": dict(SOURCE),
        "notes": "audit baseline",
    }


def raw_of(obj):
    return json.dumps(obj, ensure_ascii=True).encode("utf-8")


def changed(drop=(), **kw):
    w = base()
    for k in drop:
        w.pop(k, None)
    w.update(kw)
    return raw_of(w)


CASES = []


def add(name, raw, expected_ok):
    CASES.append((name, raw, expected_ok))


# valid controls (expected True)
add("valid_baseline", changed(), True)
add("valid_d1", changed(witness_id="audit-d1", d=1, claimed_M=3, points=[[0], [2], [4]]), True)
add("valid_d16_M2", changed(witness_id="audit-d16", d=16, claimed_M=2,
                            points=[[0] * 16, [2] + [0] * 15]), True)
add("valid_extra_fields", changed(extra=1, source={**SOURCE, "run": "r1"}), True)
add("valid_no_notes", changed(drop=("notes",)), True)

# mandatory provenance / optional field typing (strict rejects)
add("source_missing_method", changed(source={"pod": "p", "agent": "a"}), False)
add("source_empty_method", changed(source={**SOURCE, "method": ""}), False)
add("source_whitespace_method", changed(source={**SOURCE, "method": "  "}), False)
add("source_method_null", changed(source={**SOURCE, "method": None}), False)
add("source_method_int", changed(source={**SOURCE, "method": 3}), False)
add("source_missing_pod", changed(source={"agent": "a", "method": "m"}), False)
add("source_missing_agent", changed(source={"pod": "p", "method": "m"}), False)
add("source_missing", changed(drop=("source",)), False)
add("source_null", changed(source=None), False)
add("source_empty", changed(source={}), False)
add("source_pod_whitespace", changed(source={**SOURCE, "pod": "  "}), False)
add("notes_null", changed(notes=None), False)
add("notes_int", changed(notes=3), False)
add("notes_list", changed(notes=["x"]), False)
add("witness_id_empty", changed(witness_id=""), False)
add("witness_id_whitespace", changed(witness_id="   "), False)
add("witness_id_int", changed(witness_id=7), False)
add("witness_id_bool", changed(witness_id=True), False)
add("kind_int", changed(kind=42), False)
add("kind_null", changed(kind=None), False)
add("kind_wrong_case", changed(kind="DISCRETE_Z7"), False)

# JSON typing pitfalls in d, claimed_M, coordinates
add("d_bool", changed(d=True), False)
add("d_float", changed(d=2.0), False)
add("d_string", changed(d="2"), False)
add("d_null", changed(d=None), False)
add("d_zero", changed(d=0), False)
add("d_17", changed(d=17), False)
add("d_huge", changed(d=10 ** 100), False)
add("claimed_M_bool", changed(witness_id="a-bm", claimed_M=True, points=[[0, 0]]), False)
add("claimed_M_float", changed(claimed_M=3.0), False)
add("claimed_M_string", changed(claimed_M="3"), False)
add("claimed_M_null", changed(claimed_M=None), False)
add("claimed_M_zero", changed(claimed_M=0), False)
add("claimed_M_negative", changed(claimed_M=-1), False)
add("claimed_M_mismatch_high", changed(claimed_M=4), False)
add("claimed_M_mismatch_low", changed(claimed_M=2), False)
add("claimed_M_huge", changed(claimed_M=10 ** 100), False)
add("coord_bool", changed(witness_id="a-bc", points=[[True, 0], [2, 2], [4, 4]]), False)
add("coord_float_zero", changed(witness_id="a-f0", points=[[0.0, 0], [2, 2], [4, 4]]), False)
add("coord_float_one", changed(witness_id="a-f1", points=[[1.0, 0], [2, 2], [4, 4]]), False)
add("coord_string", changed(witness_id="a-str", points=[[0, "0"], [2, 2], [4, 4]]), False)
add("coord_null", changed(witness_id="a-null", points=[[0, None], [2, 2], [4, 4]]), False)
add("coord_nested_list", changed(witness_id="a-nest", points=[[0, [1]], [2, 2], [4, 4]]), False)
add("coord_dict", changed(witness_id="a-dict", points=[[0, {"v": 1}], [2, 2], [4, 4]]), False)
add("coord_neg1", changed(witness_id="a-neg", d=2, claimed_M=1, points=[[-1, 0]]), False)
add("coord_7", changed(witness_id="a-7", d=2, claimed_M=1, points=[[7, 0]]), False)
add("coord_huge", changed(witness_id="a-huge", d=2, claimed_M=1, points=[[10 ** 100, 0]]), False)
add("point_int", changed(witness_id="a-pint", points=[[0, 0], 3, [4, 4]]), False)
add("point_dict", changed(witness_id="a-pdict", points=[[0, 0], {"a": 1}, [4, 4]]), False)
add("points_dict", changed(points={"0": [0, 0]}), False)
add("points_empty_claimed0", changed(witness_id="a-empty0", claimed_M=0, points=[]), False)
add("points_empty_claimed1", changed(witness_id="a-empty1", claimed_M=1, points=[]), False)
add("row_short", changed(witness_id="a-short", points=[[0, 0], [2], [4, 4]]), False)
add("row_long", changed(witness_id="a-long", points=[[0, 0], [2, 2, 2], [4, 4]]), False)
for missing in ("witness_id", "kind", "d", "claimed_M", "points"):
    add("missing_" + missing, changed(drop=(missing,)), False)

# duplicates and conflicts
add("duplicate_pair", changed(witness_id="a-dup", points=[[0, 0], [2, 2], [2, 2]]), False)
add("conflict_last_pair", changed(witness_id="a-conf", d=4, claimed_M=3,
                                  points=[[0, 0, 0, 0], [2, 2, 2, 2], [3, 3, 3, 3]]), False)
add("conflict_wrap", changed(witness_id="a-wrap", d=2, claimed_M=2,
                             points=[[0, 0], [6, 1]]), False)
add("conflict_single_coord", changed(witness_id="a-1c", d=3, claimed_M=2,
                                     points=[[0, 0, 0], [0, 0, 1]]), False)

# raw strict-JSON cases
add("raw_nan", b'{"witness_id":"a-nan","kind":"discrete_z7","d":2,"claimed_M":1,'
    b'"points":[[NaN,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False)
add("raw_infinity", b'{"witness_id":"a-inf","kind":"discrete_z7","d":2,"claimed_M":Infinity,'
    b'"points":[[0,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False)
add("raw_1e400", changed(witness_id="a-1e400").replace(b'"claimed_M": 3', b'"claimed_M": 1e400'), False)
add("raw_duplicate_json_keys", b'{"witness_id":"a-dk","kind":"discrete_z7","d":2,"d":3,'
    b'"claimed_M":1,"points":[[0,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False)
add("raw_trailing", raw_of(base()) + b" trailing", False)
add("raw_truncated", b'{"witness_id":"a-tr","kind":"discrete_z7"', False)
add("raw_invalid_utf8", b'{"witness_id":"\xff"}', False)
add("raw_bom", b"\xef\xbb\xbf" + raw_of(base()), False)
add("raw_huge_int_literal", b'{"witness_id":"a-big","kind":"discrete_z7","d":2,"claimed_M":'
    + b"9" * 5000 + b',"points":[[0,0]],"source":{"pod":"p","agent":"a","method":"m"}}', False)
add("top_level_list", b"[[0,0]]", False)
add("top_level_null", b"null", False)


def run_shared(raw):
    try:
        obj = shared.loads_strict(raw)
    except shared.InputError as exc:
        return {"parsed": False, "accepted": False, "ok": False,
                "failed_checks": ["json.strict_parse"], "detail": str(exc)}
    try:
        res = shared.verify_loaded_object(obj, Path("audit.json"), raw, "audit.json")
    except Exception as exc:  # noqa: BLE001
        return {"parsed": True, "accepted": False, "ok": False,
                "failed_checks": ["exception"], "detail": "%s: %s" % (type(exc).__name__, exc)}
    return {
        "parsed": True,
        "accepted": res.get("accepted"),
        "ok": res.get("ok"),
        "status": res.get("status"),
        "failed_checks": [c["name"] for c in res.get("checks", []) if not c.get("ok")],
        "kind": res.get("kind"),
    }


def main():
    rows = []
    proto_failures = []
    shared_failures = []
    for name, raw, expected in CASES:
        p = validate_discrete_bytes(raw)
        s = run_shared(raw)
        proto_ok = bool(p["ok"])
        shared_accepted = bool(s["accepted"])
        proto_ok_expected = proto_ok == expected
        shared_ok_expected = shared_accepted == expected
        if not proto_ok_expected:
            proto_failures.append({"name": name, "expected": expected,
                                   "proto_ok": proto_ok, "codes": [e["code"] for e in p["errors"]]})
        if not shared_ok_expected:
            shared_failures.append({
                "name": name, "expected": expected, "shared_accepted": shared_accepted,
                "shared_failed_checks": s["failed_checks"], "detail": s.get("detail"),
                "proto_ok": proto_ok, "proto_codes": [e["code"] for e in p["errors"]],
                "classification": ("SHARED_FALSE_ACCEPT" if shared_accepted and not expected
                                   else "SHARED_FALSE_REJECT"),
            })
        rows.append({
            "name": name,
            "expected_strict_ok": expected,
            "prototype_ok": proto_ok,
            "prototype_codes": [e["code"] for e in p["errors"]],
            "shared_accepted": shared_accepted,
            "shared_ok": s.get("ok"),
            "shared_failed_checks": s["failed_checks"],
            "shared_detail": s.get("detail"),
            "proto_match": proto_ok_expected,
            "shared_match": shared_ok_expected,
        })
    print("cases=%d prototype_mismatches=%d shared_mismatches=%d"
          % (len(CASES), len(proto_failures), len(shared_failures)))
    for f in proto_failures:
        print("PROTO_MISMATCH", json.dumps(f, sort_keys=True))
    for f in shared_failures:
        print(f["classification"], json.dumps(f, sort_keys=True))

    # End-to-end CLI smoke on valid seed d4 and a source-method-missing witness.
    cli_results = {}
    try:
        seed = ROOT / "seeds" / "d4_M108.txt"
        pts = []
        with open(seed, encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                pts.append([int(x) for x in s.split()])
        valid_obj = {
            "witness_id": "audit-seed-d4", "kind": "discrete_z7", "d": 4,
            "claimed_M": len(pts), "points": pts,
            "source": {"pod": "seed", "agent": "campaign", "method": "materialized_record"},
        }
        missing_method = {
            "witness_id": "audit-missing-method", "kind": "discrete_z7", "d": 1,
            "claimed_M": 3, "points": [[0], [2], [4]],
            "source": {"pod": "p", "agent": "a"},
        }
        with tempfile.TemporaryDirectory(prefix="lq_p6_w11_audit_") as td:
            p1 = Path(td) / "valid.json"
            p2 = Path(td) / "missing_method.json"
            p1.write_text(json.dumps(valid_obj), encoding="utf-8")
            p2.write_text(json.dumps(missing_method), encoding="utf-8")
            proc = subprocess.run(
                [sys.executable, "-B", "-W", "error", str(SHARED), "--witness", str(p1), "--witness", str(p2)],
                capture_output=True, text=True, check=False,
            )
            cli_results = {"returncode": proc.returncode,
                           "stderr_tail": proc.stderr[-500:]}
            try:
                rep = json.loads(proc.stdout)
                cli_results["results"] = [
                    {"path": r.get("path"), "id": r.get("id"), "ok": r.get("ok"),
                     "accepted": r.get("accepted"), "status": r.get("status"),
                     "failed_checks": [c["name"] for c in r.get("checks", []) if not c.get("ok")]}
                    for r in rep.get("results", [])
                ]
            except Exception as exc:  # noqa: BLE001
                cli_results["parse_error"] = "%s: %s" % (type(exc).__name__, exc)
                cli_results["stdout_head"] = proc.stdout[:500]
    except Exception as exc:  # noqa: BLE001
        cli_results = {"exception": "%s: %s" % (type(exc).__name__, exc)}

    summary = {
        "agent": "lq-p6-w11",
        "suite": "shared_verifier_discrete_audit",
        "cases_total": len(CASES),
        "prototype_mismatches": proto_failures,
        "shared_mismatches": shared_failures,
        "shared_mismatch_count": len(shared_failures),
        "cli_smoke": cli_results,
        "rows": rows,
    }
    OUT.write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print("CLI smoke:", json.dumps(cli_results, sort_keys=True))
    print("->", OUT)
    return 0 if not proto_failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
