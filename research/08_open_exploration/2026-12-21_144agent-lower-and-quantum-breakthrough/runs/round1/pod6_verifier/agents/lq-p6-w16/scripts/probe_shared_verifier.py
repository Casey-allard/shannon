#!/usr/bin/env python3
"""Read-only probe of the published shared verifier's Lean capture parsing.

Does not import-modify the shared verifier; it only calls its functions and
prints concrete reproductions (offline unit probes + a real Lean 4.32.2 run for
the primed-name and JSON-wrapped-list cases).  Run with:

  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/probe_shared_verifier.py
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[5]
SHARED = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
LEAN = Path.home() / ".elan" / "toolchains" / "leanprover--lean4---v4.32.2" / "bin" / "lean"


def main() -> int:
    shared = Path(sys.argv[1]) if len(sys.argv) > 1 else SHARED
    spec = importlib.util.spec_from_file_location("shared_verifier_probe", shared)
    sv = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(sv)
    report: dict[str, object] = {"shared_verifier": str(shared), "parser_probes": {}, "acceptance_probes": {}, "static_scan_probes": {}, "real_lean_probes": {}}

    cases = {
        "plain_none": "'foo' does not depend on any axioms\n",
        "plain_wrapped": "'t_many' depends on axioms: [ax_alpha,\n ax_beta,\n ax_zeta]\n",
        "prime_name_none": "'foo'' does not depend on any axioms\n",
        "prime_name_dep": "'foo'' depends on axioms: [Quot.sound]\n",
        "dup_conflict_sorry_then_none": "'foo' depends on axioms: [sorryAx]\n'foo' does not depend on any axioms\n",
        "dup_conflict_none_then_sorry": "'foo' does not depend on any axioms\n'foo' depends on axioms: [sorryAx]\n",
        "json_wrapped": json.dumps({"data": "'t_many' depends on axioms: [ax_alpha,\n ax_beta,\n ax_zeta]", "severity": "information"}) + "\n",
        "fake_inside_error_text": "Fake.lean:1:0: error: expected 'foo' does not depend on any axioms\n",
    }
    for name, text in cases.items():
        try:
            parsed = sv.parse_print_axioms(text)
        except Exception as exc:  # noqa: BLE001
            parsed = f"{type(exc).__name__}: {exc}"
        report["parser_probes"][name] = parsed

    def sha(p: Path) -> str:
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def fails(r):
        return [c["name"] for c in r["checks"] if not c["ok"]]

    with tempfile.TemporaryDirectory(prefix="w16_shared_probe_") as td:
        root = Path(td)
        src = root / "Fake.lean"
        src.write_text("import Init\ntheorem bar : True := trivial\n", encoding="utf-8")
        fake_log = root / "fake.log"
        fake_log.write_text("'foo' does not depend on any axioms\n", encoding="utf-8")
        base = {
            "manifest_kind": "lean_module",
            "files": [{"path": "Fake.lean", "sha256": sha(src), "declarations": ["foo"]}],
            "lean": {"version": "4.32.2", "exit_code": 0, "stdout_path": "fake.log"},
            "axioms": {"foo": []},
        }
        obj = dict(base, claim_id="probe-fabricated-capture")
        r = sv.verify_lean(obj, "fake.json", json.dumps(obj).encode(), root)
        report["acceptance_probes"]["fabricated_capture_for_undeclared_foo"] = {"accepted": r["accepted"], "failures": fails(r)}

        obj2 = dict(base, claim_id="probe-nonlean-rerun")
        obj2["lean"] = {"version": "4.32.2", "exit_code": 0, "command": ["/usr/bin/printf", "'foo' does not depend on any axioms\n"]}
        r2 = sv.verify_lean(obj2, "fake2.json", json.dumps(obj2).encode(), root, rerun_lean=True)
        report["acceptance_probes"]["rerun_lean_executes_printf_and_accepts"] = {"accepted": r2["accepted"], "failures": fails(r2)}

        init_log = root / "init.log"
        init_log.write_text("'Classical.choice' depends on axioms: [Classical.choice]\n", encoding="utf-8")
        obj3 = dict(base, claim_id="probe-init-constant")
        obj3["files"] = [{"path": "Fake.lean", "sha256": sha(src), "declarations": ["Classical.choice"]}]
        obj3["lean"] = {"version": "4.32.2", "exit_code": 0, "stdout_path": "init.log"}
        obj3["axioms"] = {"Classical.choice": ["Classical.choice"]}
        r3 = sv.verify_lean(obj3, "fake3.json", json.dumps(obj3).encode(), root)
        report["acceptance_probes"]["init_constant_accepted_as_source_theorem"] = {"accepted": r3["accepted"], "failures": fails(r3)}

        dup_log = root / "dup.log"
        dup_log.write_text("'foo' does not depend on any axioms\n'foo' depends on axioms: [sorryAx]\n", encoding="utf-8")
        obj4 = dict(base, claim_id="probe-conflicting-duplicate")
        obj4["lean"] = {"version": "4.32.2", "exit_code": 0, "stdout_path": "dup.log"}
        r4 = sv.verify_lean(obj4, "fake4.json", json.dumps(obj4).encode(), root)
        report["acceptance_probes"]["conflicting_duplicate_accepted_as_empty"] = {
            "accepted": r4["accepted"],
            "failures": fails(r4),
            "parsed_axioms": r4["details"]["parsed_axioms"],
        }

        for tok in [
            '#eval IO.println "x"',
            "set_option debug.skipKernelTC true",
            "unsafe def u : Nat := 1",
            "partial def p : Nat := p",
            "initialize x : Nat ← pure 1",
            "run_cmd pure ()",
            "@[implemented_by foo] def bar := 1",
            "#guard_msgs in theorem bad : False := by exact (by sorry)",
        ]:
            report["static_scan_probes"][tok] = sv.lean_static_scan(tok + "\n")

        # Real Lean 4.32.2 output probes
        if LEAN.is_file() and sv is not None:
            (root / "Prime.lean").write_text("import Init\ntheorem foo' : True := trivial\n#print axioms foo'\n", encoding="utf-8")
            pr = subprocess.run([str(LEAN), "--json", "--trust=0", "Prime.lean"], cwd=str(root), capture_output=True, text=True)
            report["real_lean_probes"]["prime_json_stdout"] = pr.stdout.strip()
            report["real_lean_probes"]["prime_shared_parsed"] = sv.parse_print_axioms(pr.stdout)

            many_src = (HERE.parent / "logs" / "probes" / "03_json_wrapping" / "Many.lean").read_text(encoding="utf-8")
            (root / "Many.lean").write_text(many_src, encoding="utf-8")
            mr = subprocess.run([str(LEAN), "--json", "--trust=0", "Many.lean"], cwd=str(root), capture_output=True, text=True)
            report["real_lean_probes"]["many_json_stdout"] = mr.stdout.strip()
            report["real_lean_probes"]["many_shared_parsed"] = sv.parse_print_axioms(mr.stdout)

    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
