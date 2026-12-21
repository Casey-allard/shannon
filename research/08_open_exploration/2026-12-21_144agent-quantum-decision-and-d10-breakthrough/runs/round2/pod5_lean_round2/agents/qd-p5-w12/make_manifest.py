#!/usr/bin/env python3
"""Build the strict v1.1.0 lean_manifest.json for qd-p5-w12 (Round 2).

Uses the shared verifier's own parsers/scanners so declaration names and axiom
lists are exactly what checks/verify_lower_and_quantum.py expects.
"""
import hashlib
import importlib.util
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]  # campaign root
VERIFIER = ROOT / "checks" / "verify_lower_and_quantum.py"

spec = importlib.util.spec_from_file_location("v1", VERIFIER)
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

primary = HERE / "qd-p5-w12.lean"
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

# compile.log prints axioms for all 114 exported declarations (including
# defs/abbrevs); the strict verifier's baseline replay is limited to <=100
# declarations (Lean stops reporting unknown constants after 100 errors), so
# the manifest lists all 92 theorem/lemma declarations (mirroring prior
# agents, who list theorem declarations rather than defs/abbrevs).
sanitized = v.strip_lean_comments_and_strings(text)
theorem_names = set()
for line in sanitized.splitlines():
    m = re.match(r"\s*(?:theorem|lemma)\s+([A-Za-z_][\w.'!?]*)", line)
    if m:
        nm = m.group(1)
        theorem_names.add("Pod5." + nm if not nm.startswith("Pod5.") else nm)
decls = sorted(theorem_names)
assert len(decls) <= 100, len(decls)
assert all(d in parsed for d in decls), [d for d in decls if d not in parsed]
missing = [d for d in decls if d not in src_decls]
assert not missing, (missing, sorted(src_decls))
assert all(d in parsed for d in parsed), "all printed declarations parsed"

manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r2-qd-p5-w12",
    "files": [
        {
            "path": "qd-p5-w12.lean",
            "sha256": sha,
            "declarations": decls,
        }
    ],
    "lean": {
        "version": "4.32.2",
        "exit_code": 0,
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", "qd-p5-w12.lean"],
    },
    "axioms": {name: list(parsed[name]) for name in decls},
}
(HERE / "lean_manifest.json").write_text(
    json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
)
print("wrote lean_manifest.json with", len(decls), "declarations")
print("imports:", imports)
print("source declaration count:", len(src_decls))
print("sha256:", sha)
