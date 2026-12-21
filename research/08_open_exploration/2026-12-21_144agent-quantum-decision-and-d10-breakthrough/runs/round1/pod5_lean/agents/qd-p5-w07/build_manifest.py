#!/usr/bin/env python3
"""Build axioms.log and strict v1.1.0 lean_manifest.json from compile.log.

The manifest mirrors the prior Pod-5 agents' lean_manifest.json fields:
manifest_kind, claim_id, files (path/sha256/declarations), lean (version,
exit_code, log_path, command), axioms (declaration -> sorted axiom names).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error build_manifest.py
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE / "qd-p5-w07.lean"
COMPILE_LOG = HERE / "compile.log"
EXIT_CODE_FILE = HERE / "exit_code.txt"
AXIOMS_LOG = HERE / "axioms.log"
MANIFEST = HERE / "lean_manifest.json"

LINE_RE = re.compile(
    r"^'(?P<name>[^']+)' depends on axioms: \[(?P<body>[^\]]*)\]\s*$")
NONE_RE = re.compile(r"^'(?P<name>[^']+)' does not depend on any axioms\s*$")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    log_text = COMPILE_LOG.read_text(encoding="utf-8")
    exit_code = int(EXIT_CODE_FILE.read_text(encoding="utf-8").strip())
    assert exit_code == 0, exit_code

    axioms: dict[str, list[str]] = {}
    for line in log_text.splitlines():
        m = LINE_RE.match(line)
        if m:
            name = m.group("name")
            items = [x.strip() for x in m.group("body").split(",") if x.strip()]
            assert name not in axioms, f"duplicate axiom line for {name}"
            axioms[name] = sorted(set(items))
            continue
        m = NONE_RE.match(line)
        if m:
            name = m.group("name")
            assert name not in axioms
            axioms[name] = []

    assert axioms, "no #print axioms lines parsed from compile.log"
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name, ax in axioms.items():
        assert set(ax) <= allowed, (name, ax)

    declarations = sorted(axioms)
    assert declarations == [
        "Pod5W07.absDiff_comm",
        "Pod5W07.blocksPoints_length",
        "Pod5W07.blocksPoints_mem_iff",
        "Pod5W07.blocksPoints_packing",
        "Pod5W07.cat_inj",
        "Pod5W07.cat_left",
        "Pod5W07.cat_right",
        "Pod5W07.conflict_cat_iff",
        "Pod5W07.conflict_symm",
        "Pod5W07.crossIndep_symm",
        "Pod5W07.cyc_comm",
        "Pod5W07.nodup_map_of_injOn",
        "Pod5W07.packing_append",
        "Pod5W07.packing_nil",
        "Pod5W07.pairList_length",
        "Pod5W07.pairList_mem",
        "Pod5W07.pairList_nodup",
        "Pod5W07.prodZ7_cross",
        "Pod5W07.prodZ7_disjoint",
        "Pod5W07.prodZ7_length",
        "Pod5W07.prodZ7_mem_iff",
        "Pod5W07.prodZ7_nodup",
        "Pod5W07.prodZ7_packing",
        "Pod5W07.rectangleUnion_packing",
    ], declarations

    manifest = {
        "manifest_kind": "lean_module",
        "claim_id": "pod5r1-qd-p5-w07",
        "files": [
            {
                "path": "qd-p5-w07.lean",
                "sha256": sha256_file(LEAN_FILE),
                "declarations": declarations,
            }
        ],
        "lean": {
            "version": "4.32.2",
            "exit_code": exit_code,
            "log_path": "compile.log",
            "command": ["/opt/homebrew/bin/lean", "qd-p5-w07.lean"],
        },
        "axioms": {name: axioms[name] for name in declarations},
    }
    MANIFEST.write_text(json.dumps(manifest, indent=1, sort_keys=False) + "\n", encoding="utf-8")

    audit_lines = ["# #print axioms audit for qd-p5-w07.lean (Lean 4.32.2, exit 0)", ""]
    for name in declarations:
        if axioms[name]:
            audit_lines.append(f"'{name}' depends on axioms: [{', '.join(axioms[name])}]")
        else:
            audit_lines.append(f"'{name}' does not depend on any axioms")
    audit_lines.append("")
    audit_lines.append("union of axioms: " + ", ".join(
        sorted(set().union(*(set(v) for v in axioms.values())))))
    audit_lines.append("allowed subset {propext, Classical.choice, Quot.sound}: True")
    AXIOMS_LOG.write_text("\n".join(audit_lines) + "\n", encoding="utf-8")

    print(f"wrote {MANIFEST.name}: {len(declarations)} declarations, "
          f"lean sha256 {manifest['files'][0]['sha256']}")
    print(f"wrote {AXIOMS_LOG.name}: axiom union "
          f"{sorted(set().union(*(set(v) for v in axioms.values())))}")


if __name__ == "__main__":
    main()
