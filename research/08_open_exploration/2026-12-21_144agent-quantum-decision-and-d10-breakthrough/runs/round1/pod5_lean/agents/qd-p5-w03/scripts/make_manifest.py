#!/usr/bin/env python3
"""Build lean_manifest.json from the compiled Lean source and #print axioms log."""
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
lean_file = HERE / "qd-p5-w03.lean"
log_file = HERE / "compile.log"
manifest_file = HERE / "lean_manifest.json"

text = lean_file.read_text(encoding="utf-8")
decls = re.findall(r"^#print axioms (\S+)\s*$", text, re.M)
axioms = {}
for line in log_file.read_text(encoding="utf-8").splitlines():
    m = re.match(r"^'([^']+)' (?:does not depend on any axioms|depends on axioms: \[(.*)\])\s*$", line)
    if not m:
        continue
    name = m.group(1)
    ax = [] if m.group(2) is None else [s.strip() for s in m.group(2).split(",") if s.strip()]
    axioms[name] = ax
assert len(decls) == len(set(decls)) == 41, decls
assert set(decls) == set(axioms), (set(decls) ^ set(axioms))
manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r1-qd-p5-w03",
    "files": [
        {
            "path": "qd-p5-w03.lean",
            "sha256": hashlib.sha256(lean_file.read_bytes()).hexdigest(),
            "declarations": decls,
        }
    ],
    "lean": {
        "version": "4.32.2",
        "exit_code": int((HERE / "exit_code.txt").read_text().strip()),
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", "qd-p5-w03.lean"],
    },
    "axioms": {d: axioms[d] for d in decls},
}
manifest_file.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print("wrote", manifest_file, "declarations:", len(decls))
