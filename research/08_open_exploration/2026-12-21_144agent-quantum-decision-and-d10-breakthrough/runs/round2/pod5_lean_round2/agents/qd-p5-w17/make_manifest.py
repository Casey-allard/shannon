#!/usr/bin/env python3
"""Build the strict v1.1.0 lean_module manifest for qd-p5-w17."""
import hashlib, importlib.util, json, pathlib, sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[4]  # campaign root
VER = ROOT / "checks" / "verify_lower_and_quantum.py"
spec = importlib.util.spec_from_file_location("verifier_v110", VER)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

src = HERE / "qd-p5-w17.lean"
text = src.read_text(encoding="utf-8")
log_text = (HERE / "compile.log").read_text(encoding="utf-8")
report = mod.parse_print_axioms_report(log_text)
if report["problems"]:
    raise SystemExit(f"axiom parse problems: {report['problems']}")
parsed = report["parsed"]
hits = mod.lean_static_scan(text)
if hits:
    raise SystemExit(f"static scan hits: {hits}")
imports, issues, src_decls = mod.lean_declarations_and_imports(text)
if issues:
    raise SystemExit(f"import issues: {issues}")
missing = [n for n in parsed if n not in src_decls]
if missing:
    raise SystemExit(f"parsed declarations absent from source: {missing}")
unprinted = [n for n in src_decls if n not in parsed]
if unprinted:
    raise SystemExit(f"source declarations without axiom print: {unprinted}")
decls = sorted(parsed.keys())
manifest = {
    "manifest_kind": "lean_module",
    "schema": "lean_module/v1.1.0",
    "claim_id": "pod5r2-qd-p5-w17",
    "round": 2,
    "agent": "qd-p5-w17",
    "files": [{
        "path": "qd-p5-w17.lean",
        "sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
        "declarations": decls,
    }],
    "lean": {
        "version": "4.32.2",
        "exit_code": 0,
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", "qd-p5-w17.lean"],
    },
    "axioms": {name: list(parsed[name]) for name in decls},
}
(HERE / "lean_manifest.json").write_text(
    json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print("declarations:", len(decls))
print("imports:", imports)
print("static hits:", hits)
print("axiom problems:", report["problems"])
print("sha256:", manifest["files"][0]["sha256"])
print("axiom union:", sorted({a for v in parsed.values() for a in v}))
