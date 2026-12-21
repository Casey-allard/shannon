#!/usr/bin/env python3
"""Build the strict v1.1.0 lean_manifest.json for lq-p5-w01 (Round 2).

Uses the shared verifier's own parsers/scanners so declaration names and axiom
lists are exactly what checks/verify_lower_and_quantum.py expects.
"""
import hashlib
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]  # campaign root
VERIFIER = ROOT / "checks" / "verify_lower_and_quantum.py"

spec = importlib.util.spec_from_file_location("v1", VERIFIER)
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

primary = HERE / "lq-p5-w01.lean"
raw = primary.read_bytes()
text = raw.decode("utf-8")
sha = hashlib.sha256(raw).hexdigest()

log_text = (HERE / "compile.log").read_text(encoding="utf-8")
report = v.parse_print_axioms_report(log_text)
assert report["problems"] == [], report["problems"]
parsed = report["parsed"]
assert parsed, "no #print axioms lines parsed"

hits = v.lean_static_scan(text)
assert not hits, hits
imports, import_issues, src_decls = v.lean_declarations_and_imports(text)
assert not import_issues, import_issues
assert all(i == "Init" or i.startswith("Init.") for i in imports), imports

decls = sorted(parsed.keys())
missing = [d for d in decls if d not in src_decls]
assert not missing, (missing, sorted(src_decls))

manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r2-lq-p5-w01",
    "files": [
        {
            "path": "lq-p5-w01.lean",
            "sha256": sha,
            "declarations": decls,
        }
    ],
    "lean": {
        "version": "4.32.2",
        "exit_code": 0,
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", "lq-p5-w01.lean"],
    },
    "axioms": {name: list(parsed[name]) for name in decls},
}
(HERE / "lean_manifest.json").write_text(
    json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
)
print("wrote lean_manifest.json with", len(decls), "declarations")
print("imports:", imports)
print("all source declarations:", sorted(src_decls))
print("sha256:", sha)
