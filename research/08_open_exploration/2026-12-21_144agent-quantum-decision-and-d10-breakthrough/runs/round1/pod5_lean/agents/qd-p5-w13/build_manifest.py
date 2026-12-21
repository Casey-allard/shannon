#!/usr/bin/env python3
"""Build the strict v1.1.0 lean_manifest.json for qd-p5-w13.

Reads compile.log (the captured #print axioms output), parses it with the
pinned verifier's fail-closed parser, and writes lean_manifest.json with the
exact declaration names, sha256 and axiom mapping.
"""
import hashlib
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CAMPAIGN_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
sys.path.insert(0, os.path.join(CAMPAIGN_ROOT, "checks"))
import verify_lower_and_quantum as V  # noqa: E402


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    src_path = os.path.join(HERE, "qd-p5-w13.lean")
    log_path = os.path.join(HERE, "compile.log")
    with open(src_path, "r", encoding="utf-8") as f:
        src_text = f.read()
    with open(log_path, "r", encoding="utf-8") as f:
        log_text = f.read()
    report = V.parse_print_axioms_report(log_text)
    assert not report["problems"], report["problems"]
    parsed = report["parsed"]
    names = sorted(parsed)
    # every declared name must be introduced by the source text
    imports, import_issues, src_decls = V.lean_declarations_and_imports(src_text)
    assert not import_issues, import_issues
    missing = [n for n in names if n not in src_decls]
    assert not missing, missing
    axioms = {n: sorted(parsed[n]) for n in names}
    allowed = set(V.ALLOWED_AXIOMS)
    for n, ax in axioms.items():
        assert set(ax) <= allowed, (n, ax)
    with open(os.path.join(HERE, "exit_code.txt"), "r", encoding="utf-8") as f:
        exit_code = int(f.read().strip())
    file_sha = sha256_file(src_path)
    # The strict verifier's Init-baseline check emits one unknown-constant
    # diagnostic per declaration and Lean stops after 100 diagnostics.  Keep
    # each declaration slice at <= 90 names; multiple entries reference the
    # same single source file (same sha256), and their union is all names.
    CHUNK = 90
    chunks = [names[i:i + CHUNK] for i in range(0, len(names), CHUNK)]
    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": "pod5r1-qd-p5-w13",
        "files": [
            {
                "path": "qd-p5-w13.lean",
                "sha256": file_sha,
                "declarations": chunk,
            }
            for chunk in chunks
        ],
        "lean": {
            "version": "4.32.2",
            "exit_code": exit_code,
            "log_path": "compile.log",
            "command": ["/opt/homebrew/bin/lean", "qd-p5-w13.lean"],
        },
        "axioms": axioms,
    }
    out = os.path.join(HERE, "lean_manifest.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, sort_keys=True)
        f.write("\n")
    print("wrote", out, "declarations:", len(names), "file_entries:", len(chunks))
    print("imports:", imports)
    print("sha256:", file_sha)


if __name__ == "__main__":
    main()
