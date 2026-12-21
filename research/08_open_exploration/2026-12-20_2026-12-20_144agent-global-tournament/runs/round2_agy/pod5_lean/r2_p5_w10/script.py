#!/opt/homebrew/opt/python@3.15/bin/python3
"""Verify standalone pure-kernel Lean 4.32.2 module Cbar9CoHom.lean and audit axioms."""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import time
from pathlib import Path

LEAN_EXE = Path("/opt/homebrew/bin/lean")
HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE.parent / "staging" / "Cbar9CoHom.lean"
LOG_FILE = HERE / "compile_axioms.log"
OUT_FILE = HERE / "output.json"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN_PATTERNS = {
    "import": r"^\s*import\s+",
    "sorry": r"\bsorry\b",
    "admit": r"\badmit\b",
    "native_decide": r"\bnative_decide\b",
    "axiom_decl": r"^\s*axiom\s+",
}


def main() -> None:
    src = LEAN_FILE.read_text(encoding="utf-8")
    sha256 = hashlib.sha256(src.encode("utf-8")).hexdigest()
    lines = src.splitlines()

    # Strip single-line comments and block comments for forbidden-token check.
    stripped = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    stripped = re.sub(r"--.*$", "", stripped, flags=re.MULTILINE)

    forbidden_hits: dict[str, int] = {}
    for label, pat in FORBIDDEN_PATTERNS.items():
        hits = re.findall(pat, stripped, flags=re.MULTILINE)
        forbidden_hits[label] = len(hits)

    t0 = time.monotonic()
    ver_proc = subprocess.run([str(LEAN_EXE), "--version"], capture_output=True, text=True, check=True)
    proc = subprocess.run([str(LEAN_EXE), str(LEAN_FILE)], capture_output=True, text=True, check=False)
    elapsed = round(time.monotonic() - t0, 3)

    combined = (proc.stdout + proc.stderr).strip()
    LOG_FILE.write_text(
        f"$ {LEAN_EXE} --version\n{ver_proc.stdout.strip()}\n"
        f"$ {LEAN_EXE} {LEAN_FILE}\n"
        f"exit_code={proc.returncode} elapsed_seconds={elapsed}\n\n"
        f"{combined}\n",
        encoding="utf-8",
    )

    axiom_re = re.compile(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$")
    theorems: dict[str, list[str]] = {}
    disallowed_axioms: dict[str, list[str]] = {}
    for line in combined.splitlines():
        m = axiom_re.match(line.strip())
        if m:
            name = m.group(1)
            raw_ax = m.group(2).strip()
            axs = [a.strip() for a in raw_ax.split(",") if a.strip()] if raw_ax else []
            theorems[name] = axs
            bad = [a for a in axs if a not in ALLOWED_AXIOMS]
            if bad:
                disallowed_axioms[name] = bad

    all_clean = (
        proc.returncode == 0
        and len(theorems) > 0
        and len(disallowed_axioms) == 0
        and all(v == 0 for v in forbidden_hits.values())
    )

    # Also record the exact witness maps verified in Cbar9CoHom.lean.
    witness_maps = {
        "K2_le_C9bar_01": [0, 1],
        "K2_edge_embed_C9bar_02": [0, 2],
        "Kbar2_le_C9bar": [0, 1],
        "C9bar_le_C7bar": [0, 1, 2, 3, 4, 5, 6, 0, 6],
        "C7bar_le_C5": [0, 2, 4, 1, 3, 0, 2],
        "C5bar_iso_C5": [0, 2, 4, 1, 3],
        "C7_le_C9": [0, 1, 2, 3, 4, 5, 6],
        "Kbar4_le_C9": [0, 2, 4, 6],
        "C7_le_Kbar4": [0, 0, 1, 1, 2, 2, 3],
        "Kbar4_le_Pet": [0, 2, 8, 9],
        "C7_le_Pet_via_Kbar4": [0, 0, 2, 2, 8, 8, 9],
        "C7_le_Pet_5img": [0, 0, 2, 2, 8, 6, 9],
        "Kbar2_le_Petbar": [0, 1],
        "P3_le_Kbar2": [0, 0, 1],
        "C4_le_Kbar2": [0, 0, 1, 1],
        "P6_le_Kbar3": [0, 0, 1, 1, 2, 2],
        "Kbar3_le_P6": [0, 2, 4],
        "P6_le_C7": [0, 0, 2, 2, 4, 4],
    }

    axiom_counts: dict[str, int] = {}
    for axs in theorems.values():
        key = ",".join(axs)
        axiom_counts[key] = axiom_counts.get(key, 0) + 1

    result = {
        "agent_id": "r2_p5_w10",
        "pod": "pod5_lean",
        "lean_file": "../staging/Cbar9CoHom.lean",
        "lean_version": ver_proc.stdout.strip(),
        "source_lines": len(lines),
        "source_bytes": len(src.encode("utf-8")),
        "source_sha256": sha256,
        "exit_code": proc.returncode,
        "elapsed_seconds": elapsed,
        "forbidden_token_counts": forbidden_hits,
        "theorem_count_audited": len(theorems),
        "allowed_axioms": sorted(ALLOWED_AXIOMS),
        "disallowed_axioms": disallowed_axioms,
        "axiom_signature_counts": axiom_counts,
        "all_checks_passed": all_clean,
        "witness_maps": witness_maps,
        "theorems": theorems,
    }
    OUT_FILE.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "all_checks_passed": all_clean,
        "exit_code": proc.returncode,
        "elapsed_seconds": elapsed,
        "theorem_count_audited": len(theorems),
        "forbidden_token_counts": forbidden_hits,
        "disallowed_axioms": disallowed_axioms,
        "axiom_signature_counts": axiom_counts,
    }, indent=2))
    if not all_clean:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
