#!/usr/bin/env python3
"""Build strict v1.1.0 lean_manifest.json and submission.json for Round-2 qd-p5-w06.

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
        "claim_id": "pod5r2-qd-p5-w06",
        "title": (
            "Round-2 n-ary rectangle-union and pairwise-separated-blocks "
            "packing theorems for Z7^d (9-rectangle d10 M=134753 cover) "
            "plus concrete 3-block instantiation"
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
        "round": 2,
        "task": "n_ary_rectangle_union_pairwise_separated_blocks",
        "claim": (
            "Round-2 extension of the pure-Lean 4.32.2 Init-only Z7^d packing "
            "composition library: includes all Round-1 product/append/rectangle/"
            "base+extras/shifted-product theorems (38) plus generic n-ary "
            "pairwise-separated-block rectangle-union theorems (26 new): "
            "blocksSeparated requires pairwise weak row and column crossFree "
            "(crossFree d S T := forall s in S, forall t in T, s != t -> not "
            "conflict s t) and pairwise product point-set disjointness; "
            "z7Packing_rectUnion_of_blocksSeparated yields z7Packing (d1+d2) "
            "(rectUnion pieces). Also exports rowsSeparated/colsSeparated/"
            "blocksSideSeparated variants, rectUnion_length/rectSizeSum for "
            "element counts, pairwise packaging helpers, and a kernel-checked "
            "concrete 3-block instantiation (ex_rectUnion_packing, "
            "ex_rectUnion_length = 3) in Z7^1 x Z7^1. Suitable for the d10 "
            "M=134753 9-rectangle decomposition S = union_i RC_i x F_i with "
            "all 36 unordered pairs row/col cross-free."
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
            "inconsistency. The n-ary theorem is conditional on factor packing, "
            "pairwise weak row/column crossFree, and pairwise product point-set "
            "disjointness; concrete numerical 9-rectangle data still requires "
            "a finite membership/conflict check by the d10 certificate builder."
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
