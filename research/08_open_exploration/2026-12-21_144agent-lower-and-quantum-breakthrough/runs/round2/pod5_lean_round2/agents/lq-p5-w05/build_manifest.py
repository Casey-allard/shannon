"""Rebuild the strict v1.1.0 lean_manifest.json for lq-p5-w05 (Round 2).

Uses the shared verifier's own parsers read-only.  Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_manifest.py
"""
import hashlib
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"

spec = importlib.util.spec_from_file_location("verify_lower_and_quantum", VERIFIER)
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)

primary = "lq-p5-w05.lean"
src = (HERE / primary).read_text(encoding="utf-8")
log = (HERE / "compile.log").read_text(encoding="utf-8")
exit_code = int((HERE / "exit_code.txt").read_text(encoding="utf-8").strip())

hits = v.lean_static_scan(src)
assert not hits, f"static scan hits: {hits}"
imports, issues, extracted = v.lean_declarations_and_imports(src)
assert not issues, f"import issues: {issues}"
report = v.parse_print_axioms_report(log)
assert not report["problems"], f"axiom parse problems: {report['problems']}"
parsed = report["parsed"]
assert parsed, "no #print axioms results parsed"
declarations = sorted(parsed)
for name in declarations:
    assert name in extracted or any(e.endswith("." + name) for e in extracted), name
axioms = {name: sorted(parsed[name]) for name in declarations}

sha = hashlib.sha256((HERE / primary).read_bytes()).hexdigest()
manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r2-lq-p5-w05",
    "files": [
        {
            "path": primary,
            "sha256": sha,
            "declarations": declarations,
        }
    ],
    "lean": {
        "version": "4.32.2",
        "exit_code": exit_code,
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", primary],
    },
    "axioms": axioms,
}
(HERE / "lean_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
print(f"manifest written: {len(declarations)} declarations; imports={imports}; sha256={sha}")
