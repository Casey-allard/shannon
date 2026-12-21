#!/usr/bin/env python3
"""Build strict v1.1.0 lean_manifest.json and submission.json for qd-p5-w06.

Run from this directory with the pinned interpreter:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_manifest.py
"""
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LEAN = ROOT / "qd-p5-w06.lean"
LOG = ROOT / "compile.log"
AX_RE = re.compile(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$")
NOAX_RE = re.compile(r"^'([^']+)' does not depend on any axioms$")


def parse_axioms(text: str):
    axioms = {}
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        m = AX_RE.match(line)
        if m:
            name = m.group(1)
            vals = [x.strip() for x in m.group(2).split(",") if x.strip()]
            axioms[name] = sorted(set(vals))
            continue
        m = NOAX_RE.match(line)
        if m:
            axioms[m.group(1)] = []
            continue
        raise SystemExit(f"unparsed compile.log line: {line!r}")
    if not axioms:
        raise SystemExit("no #print axioms lines found in compile.log")
    return axioms


def main():
    src = LEAN.read_text(encoding="utf-8")
    digest = hashlib.sha256(LEAN.read_bytes()).hexdigest()
    axioms = parse_axioms(LOG.read_text(encoding="utf-8"))
    # Every exported theorem must have its own #print axioms line.
    printed = re.findall(r"^#print axioms (\S+)\s*$", src, flags=re.M)
    if len(printed) != len(set(printed)):
        raise SystemExit("duplicate #print axioms lines")
    if set(printed) != set(axioms):
        raise SystemExit(
            f"#print axioms names and captured names differ: "
            f"{sorted(set(printed) ^ set(axioms))}"
        )
    declarations = sorted(axioms)
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name, ax in axioms.items():
        bad = set(ax) - allowed
        if bad:
            raise SystemExit(f"disallowed axioms for {name}: {sorted(bad)}")

    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": "pod5r1-qd-p5-w06",
        "title": (
            "Z7^d cyclic-L_infinity packing composition theorems: product, "
            "union/append, rectangle/fiber union, base+extras, shifted product"
        ),
        "files": [
            {
                "path": "qd-p5-w06.lean",
                "sha256": digest,
                "declarations": declarations,
            }
        ],
        "lean": {
            "version": "4.32.2",
            "exit_code": 0,
            "log_path": "compile.log",
            "command": ["/opt/homebrew/bin/lean", "qd-p5-w06.lean"],
        },
        "axioms": {name: axioms[name] for name in declarations},
    }
    (ROOT / "lean_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )

    submission = {
        "agent": "qd-p5-w06",
        "pod": "pod5_lean",
        "task": "z7_packing_composition_theorems",
        "claim": (
            "Pure-Lean 4.32.2 Init-only generic composition library for Z7^d "
            "cyclic-L_infinity packings (namespace Pod5Comp, point type Fin d -> Fin 7): "
            "(1) Cartesian product of packings is a packing of product size, with product "
            "conflict iff conflict in both factors; (2) append/union of two packings with "
            "all cross pairs nonconflicting is a packing; (3) union of a list of product "
            "rectangles A_i x B_i is a packing when all factors are packings and all "
            "cross-piece pairs are nonconflicting (binary and arbitrary-list forms), "
            "with crossFree factor-level criteria converting weak cross-conflict-freeness "
            "(plus factor disjointness or both-side weak crossFree plus product disjointness) "
            "into rectNonconflict; "
            "(4) base plus extras corollary and single-point snoc form; (5) shifted "
            "product with a translated second factor preserves packing and size."
        ),
        "status": "proved (Lean)",
        "theorems": [
            {"name": name, "axioms": axioms[name]} for name in declarations
        ],
        "files": [
            "qd-p5-w06.lean",
            "compile.log",
            "axioms.log",
            "time.log",
            "exit_code.txt",
            "lean_manifest.json",
            "make_manifest.py",
            "README.md",
            "submission.json",
            "verifier.log",
            "verifier_result.json",
        ],
        "scripts": ["make_manifest.py"],
        "outputs": [
            "compile.log",
            "axioms.log",
            "time.log",
            "exit_code.txt",
            "lean_manifest.json",
            "verifier.log",
            "verifier_result.json",
        ],
        "falsifier": (
            "Purely formal kernel proof: a soundness bug would require a Lean kernel "
            "inconsistency. The theorems are conditional composition rules; they do not "
            "themselves construct or verify a numerical point list. Any concrete witness "
            "must still be checked for membership, Nodup, and nonconflict of its factors "
            "or cross pairs."
        ),
        "closed_buckets_avoided": (
            "N/A - generic formal composition library; no upper-bound bucket used."
        ),
        "blockers": [],
    }
    (ROOT / "submission.json").write_text(
        json.dumps(submission, indent=2) + "\n", encoding="utf-8"
    )
    print(f"wrote lean_manifest.json and submission.json: {len(declarations)} declarations")
    print(f"sha256(qd-p5-w06.lean) = {digest}")


if __name__ == "__main__":
    main()
