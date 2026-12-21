#!/usr/bin/env python3
"""Rebuild lean_manifest.json for qd-p5-w18 from qd-p5-w18.lean + compile.log.

No third-party imports; deterministic. Run from this agent directory.
"""
import hashlib
import json
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
LEAN = HERE / "qd-p5-w18.lean"
LOG = HERE / "compile.log"

DEP_RE = re.compile(r"^'(?P<name>[^']+)' depends on axioms: \[(?P<body>[^\]]*)\]\s*$", re.M)
NONE_RE = re.compile(r"^'(?P<name>[^']+)' does not depend on any axioms\s*$", re.M)


def parse_axioms(text: str):
    out = {}
    for m in NONE_RE.finditer(text):
        out[m.group("name")] = []
    for m in DEP_RE.finditer(text):
        body = m.group("body").strip()
        ax = sorted({x.strip() for x in body.split(",") if x.strip()}) if body else []
        out[m.group("name")] = ax
    return out


def main():
    src = LEAN.read_bytes()
    log = LOG.read_text()
    axioms = parse_axioms(log)
    decls = sorted(axioms)
    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": "pod5r1-qd-p5-w18",
        "files": [
            {
                "path": "qd-p5-w18.lean",
                "sha256": hashlib.sha256(src).hexdigest(),
                "declarations": decls,
            }
        ],
        "lean": {
            "version": "4.32.2",
            "exit_code": int((HERE / "exit_code.txt").read_text().strip()),
            "log_path": "compile.log",
            "command": ["/opt/homebrew/bin/lean", "qd-p5-w18.lean"],
        },
        "axioms": {d: axioms[d] for d in decls},
    }
    (HERE / "lean_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"wrote lean_manifest.json with {len(decls)} declarations; sha256={manifest['files'][0]['sha256']}")


if __name__ == "__main__":
    main()
