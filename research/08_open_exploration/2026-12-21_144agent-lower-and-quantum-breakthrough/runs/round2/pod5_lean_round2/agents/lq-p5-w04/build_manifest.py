#!/usr/bin/env python3
"""Round-2 helper: build strict v1.1.0 lean_manifest.json from fresh logs."""
import sys, json, hashlib
from pathlib import Path
sys.dont_write_bytecode = True
here = Path(__file__).resolve().parent
campaign = here.parents[4]
sys.path.insert(0, str(campaign / "checks"))
import verify_lower_and_quantum as v

src = here / "lq-p5-w04.lean"
text = src.read_text(encoding="utf-8")
log = (here / "compile.log").read_text(encoding="utf-8")
report = v.parse_print_axioms_report(log)
assert not report["problems"], report["problems"]
parsed = report["parsed"]
decls = sorted(parsed)
hits = v.lean_static_scan(text)
imports, issues, src_decls = v.lean_declarations_and_imports(text)
assert not hits, hits
assert not issues, issues
assert imports == ["Init", "Init.Omega"], imports
missing = [d for d in decls if d not in src_decls]
assert not missing, missing
sha = hashlib.sha256(src.read_bytes()).hexdigest()
manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r2-lq-p5-w04",
    "title": "Pod 5 Round 2 lq-p5-w04: floor_transfer (clean Round-2 copy)",
    "files": [{"path": "lq-p5-w04.lean", "sha256": sha, "declarations": decls}],
    "lean": {
        "version": "4.32.2",
        "exit_code": 0,
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", "lq-p5-w04.lean"],
    },
    "axioms": {name: list(parsed[name]) for name in decls},
}
(here / "lean_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
print("manifest written; declarations =", len(decls))
print("imports =", imports)
print("static scan hits =", hits)
for name in decls:
    print(name, "->", list(parsed[name]))
