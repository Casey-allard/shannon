#!/usr/bin/env python3
"""Read-only probe of checks/verify_lower_and_quantum.py shared scanner/parser.

Runs the w22 fixtures and targeted edge cases against the shared verifier's
`lean_static_scan` and `parse_print_axioms` functions and writes a JSON report.
Never modifies the shared verifier.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs"


def find_shared():
    for parent in [ROOT, *ROOT.parents]:
        candidate = parent / "checks" / "verify_lower_and_quantum.py"
        if candidate.is_file():
            return candidate
    raise FileNotFoundError("checks/verify_lower_and_quantum.py not found")


def load_shared(path: Path):
    spec = importlib.util.spec_from_file_location("shared_verify_w22", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def shared_hits(module, path: Path):
    text = path.read_text(encoding="utf-8")
    return module.lean_static_scan(text)


def main() -> int:
    shared_path = find_shared()
    shared = load_shared(shared_path)

    results: dict = {"shared_verifier": str(shared_path), "fixtures": {}, "parser": {}}

    for path in sorted((ROOT / "fixtures").glob("*.lean")):
        results["fixtures"][path.name] = {
            "shared_hits": shared_hits(shared, path),
        }

    # Parser: real Lean output.
    real_out = (OUT / "real_axiom_probe.out").read_text(encoding="utf-8")
    shared_parsed = shared.parse_print_axioms(real_out)
    results["parser"]["real_axiom_probe_out"] = {
        "shared_keys": sorted(shared_parsed),
        "shared_parsed": {k: list(v) for k, v in sorted(shared_parsed.items())},
    }

    # Parser: duplicate report masking.
    dup_bad_then_clean = (
        "'A' depends on axioms: [sorryAx]\n"
        "'A' does not depend on any axioms\n"
    )
    dup_clean_then_bad = (
        "'A' does not depend on any axioms\n"
        "'A' depends on axioms: [sorryAx]\n"
    )
    results["parser"]["duplicate_bad_then_clean"] = {
        "text": dup_bad_then_clean,
        "shared_parsed": shared.parse_print_axioms(dup_bad_then_clean),
    }
    results["parser"]["duplicate_clean_then_bad"] = {
        "text": dup_clean_then_bad,
        "shared_parsed": shared.parse_print_axioms(dup_clean_then_bad),
    }

    # Parser: malformed lines silently ignored by shared.
    malformed = [
        "'A' depends on axioms: [propext, sorryAx",
        "'A' depends on axioms: [propext] trailing",
        "'A' depends on axioms: [propext,, Quot.sound]",
    ]
    results["parser"]["malformed"] = {
        text: shared.parse_print_axioms(text) for text in malformed
    }

    # Parser: primed / French-quoted / unicode name keys.
    names_text = (
        "'foo'' depends on axioms: [propext]\n"
        "'foo'bar' does not depend on any axioms\n"
        "'«a:b;c»' does not depend on any axioms\n"
        "'α_thm' does not depend on any axioms\n"
    )
    results["parser"]["names"] = {
        "shared_keys": sorted(shared.parse_print_axioms(names_text)),
        "shared_parsed": {
            k: list(v) for k, v in sorted(shared.parse_print_axioms(names_text).items())
        },
    }

    # Parser: real bad and wrapped outputs.
    bad_out = (OUT / "real_kernel_bad_probe.out").read_text(encoding="utf-8")
    results["parser"]["real_kernel_bad_probe_out"] = {
        "shared_parsed": {
            k: list(v) for k, v in sorted(shared.parse_print_axioms(bad_out).items())
        }
    }
    wrap_out = (OUT / "real_axiom_wrap_probe.out").read_text(encoding="utf-8")
    results["parser"]["real_axiom_wrap_probe_out"] = {
        "shared_parsed": {
            k: list(v) for k, v in sorted(shared.parse_print_axioms(wrap_out).items())
        }
    }

    report_path = OUT / "shared_verifier_probe.json"
    report_path.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
