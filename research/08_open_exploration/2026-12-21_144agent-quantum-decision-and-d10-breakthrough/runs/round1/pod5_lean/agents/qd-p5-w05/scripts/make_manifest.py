"""Build lean_manifest.json (strict v1.1.0 lean_module manifest) from compile outputs."""
import hashlib
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.abspath(os.path.join(HERE, ".."))
LEAN = os.path.join(AGENT, "qd-p5-w05.lean")
AXIOMS = os.path.join(AGENT, "axioms.log")
OUT = os.path.join(AGENT, "lean_manifest.json")

with open(LEAN, "rb") as f:
    raw = f.read()
sha = hashlib.sha256(raw).hexdigest()

axioms = {}
pat = re.compile(r"^'([^']+)' depends on axioms: \[(.*)\]$")
pat0 = re.compile(r"^'([^']+)' does not depend on any axioms$")
with open(AXIOMS) as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        m = pat.match(line)
        if m:
            name = m.group(1)
            vals = [x.strip() for x in m.group(2).split(",") if x.strip()]
            axioms[name] = sorted(vals)
            continue
        m0 = pat0.match(line)
        if m0:
            axioms[m0.group(1)] = []
            continue
        raise SystemExit("unparsed axioms.log line: " + line)

names = sorted(axioms)
manifest = {
    "manifest_kind": "lean_module",
    "claim_id": "pod5r1-qd-p5-w05",
    "files": [
        {
            "path": "qd-p5-w05.lean",
            "sha256": sha,
            "declarations": names,
        }
    ],
    "lean": {
        "version": "4.32.2",
        "exit_code": 0,
        "log_path": "compile.log",
        "command": ["/opt/homebrew/bin/lean", "qd-p5-w05.lean"],
    },
    "axioms": {name: axioms[name] for name in names},
}

with open(OUT, "w") as f:
    json.dump(manifest, f, indent=2, sort_keys=True)
    f.write("\n")
print("wrote", OUT, "sha256", sha, "declarations", len(names))
