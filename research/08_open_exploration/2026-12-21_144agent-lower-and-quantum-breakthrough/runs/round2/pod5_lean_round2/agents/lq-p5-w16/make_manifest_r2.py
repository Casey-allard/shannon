#!/usr/bin/env python3
"""Build the strict v1.1.0 lean_manifest.json for the Round-2 clean copy.

Uses the shared verifier's parsers (read-only import):
parse_print_axioms_report, lean_static_scan, lean_declarations_and_imports.
Run from this directory with:
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_manifest_r2.py
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
sys.path.insert(0, str(CAMP / "checks"))
import verify_lower_and_quantum as V  # noqa: E402

PRIMARY = "lq-p5-w16.lean"
src_bytes = (HERE / PRIMARY).read_bytes()
text = src_bytes.decode("utf-8")
log_text = (HERE / "compile.log").read_text(encoding="utf-8")

report = V.parse_print_axioms_report(log_text)
assert not report["problems"], report["problems"]
parsed = report["parsed"]
assert parsed, "no #print axioms output parsed"
hits = V.lean_static_scan(text)
assert not hits, hits
imports, import_issues, src_decls = V.lean_declarations_and_imports(text)
assert not import_issues, import_issues
declarations = sorted(parsed.keys())
missing_src = [d for d in declarations if d not in src_decls]
assert not missing_src, missing_src

manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r2-lq-p5-w16",
    "files": [
        {
            "path": PRIMARY,
            "sha256": hashlib.sha256(src_bytes).hexdigest(),
            "declarations": declarations,
        }
    ],
    "lean": {
        "version": "4.32.2",
        "exit_code": int((HERE / "exit_code.txt").read_text().strip()),
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", PRIMARY],
    },
    "axioms": {name: list(parsed[name]) for name in declarations},
}
with open(HERE / "lean_manifest.json", "w", encoding="utf-8") as f:
    json.dump(manifest, f, indent=2)
    f.write("\n")
print("imports:", imports)
print("static scan hits:", len(hits))
print("source declarations extracted:", len(src_decls))
print("manifest declarations:", len(declarations))
print("axioms union:", sorted(set().union(*[set(v) for v in parsed.values()])))
