#!/opt/homebrew/opt/python@3.15/bin/python3
"""Cross-check Species2V8Verifier.lean constants, key list, and test fixtures
against checks/verify_candidate.py (Gate v8).
"""
from __future__ import annotations

import importlib.util
import json
import math
import re
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOURNAMENT_ROOT = HERE.parents[3]
GATE_PATH = TOURNAMENT_ROOT / "checks/verify_candidate.py"
LEAN_PATH = HERE.parent / "staging/Species2V8Verifier.lean"

spec = importlib.util.spec_from_file_location("verify_candidate", GATE_PATH)
assert spec is not None and spec.loader is not None
vc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vc)

lean_src = LEAN_PATH.read_text(encoding="utf-8")

# 1. Verify exact key list parity (all 19 keys)
m = re.search(r"def name : Species2Key → String\n(.*?)\n\n/-- Complete list", lean_src, re.S)
assert m is not None
lean_keys = re.findall(r'=> "([^"]+)"', m.group(1))
py_keys = list(vc.SPECIES2_KEYS)
assert lean_keys == py_keys, f"Key mismatch: {lean_keys} != {py_keys}"

# 2. Verify exact 37 check IDs parity
m_ids = re.search(r"def allCheckResults \(c : Species2Cert\) : List \(String × Bool\) :=\n(.*?)\n  \]", lean_src, re.S)
assert m_ids is not None
lean_check_ids = re.findall(r'\("([^"]+)",', m_ids.group(1))
assert len(lean_check_ids) == 37
assert len(set(lean_check_ids)) == 37

# 3. Verify zero forbidden tokens (sorry, admit, native_decide, axiom )
# Strip comments before scanning
code_no_block = re.sub(r"/-.*?-/", "", lean_src, flags=re.S)
code_clean = "\n".join(line.split("--", 1)[0] for line in code_no_block.splitlines())
forbidden_counts = {
    tok: len(re.findall(rf"\b{tok}\b", code_clean))
    for tok in ("sorry", "admit", "native_decide", "axiom", "import")
}
assert all(v == 0 for v in forbidden_counts.values()), forbidden_counts

# 4. Run checks/verify_candidate._checks_species2 on our synthetic Lean test fixtures
fixtures = {
    "samplePassCert": {
        "K_2": 1.0, "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0,
        "C9": 4.5, "Cbar9": 2.0, "C13": 6.25, "Pet": 5.0, "Petbar": 2.0,
        "C5": 2.25, "C7": 3.29, "Cbar7": 2.13,
        "C5_sq": 5.0, "C7_sq": 10.0, "C9_sq": 18.0, "C7_x_Cbar7": 7.0,
    },
    "slackPassCert": {
        "K_2": 1.5, "Kbar_2": 2.5, "Kbar_3": 3.5, "Kbar_4": 4.5,
        "P3": 2.2, "C4": 2.2, "P6": 3.2,
        "C9": 5.0, "Cbar9": 2.0, "C13": 7.0, "Pet": 6.0, "Petbar": 2.0,
        "C5": 2.5, "C7": 3.29, "Cbar7": 2.15,
        "C5_sq": 5.5, "C7_sq": 10.5, "C9_sq": 19.0, "C7_x_Cbar7": 7.05,
    },
}

# Build historical/trap fixtures matching Lean definitions
def make_mut(base: dict[str, float], **overrides: float) -> dict[str, float]:
    out = dict(base)
    out.update(overrides)
    return out

fixtures["lovaszThetaFail"] = make_mut(
    fixtures["slackPassCert"],
    C7=33176672073940954 / 10**16,
    Cbar7=21099162641747423 / 10**16,
    C7_x_Cbar7=7.0,
)
fixtures["p2w22ExactFail"] = make_mut(fixtures["samplePassCert"], P6=201 / 61)
fixtures["p2w04ExactFail"] = make_mut(
    fixtures["samplePassCert"], P3=2.436977, C4=2.06851, P6=3.373721
)
fixtures["p2w11StyleFail"] = make_mut(
    fixtures["samplePassCert"], P6=3.26614, Cbar7=2.26, Cbar9=2.4
)
fixtures["marginTrapC7"] = make_mut(fixtures["slackPassCert"], C7=3.317667205)
fixtures["marginTrapCbar7"] = make_mut(fixtures["slackPassCert"], Cbar7=2.109916266)
fixtures["sqrtTrapC9"] = make_mut(
    fixtures["slackPassCert"], C9=4.24264, Cbar9=2.13, C9_sq=18.0, Cbar7=2.20
)
fixtures["sqrtTrapC13"] = make_mut(fixtures["slackPassCert"], C13=6.24499)
fixtures["sqrtTrapC5"] = make_mut(
    fixtures["slackPassCert"], C5=2.23606, Cbar7=2.15, C5_sq=5.0
)

fixture_results = {}
py_check_ids_seen = None
for fname, vals in fixtures.items():
    checks: list[dict] = []
    vc._checks_species2({"candidate_id": "fixture"}, {"species": "species2", "values": vals}, checks)
    spec_checks = [c for c in checks if not c["id"].startswith("output.")]
    if py_check_ids_seen is None:
        py_check_ids_seen = [c["id"] for c in spec_checks]
    failed = [c["id"] for c in spec_checks if not c["passed"]]
    fixture_results[fname] = {"passed": len(failed) == 0, "failed_checks": failed}

assert py_check_ids_seen == lean_check_ids, (
    f"Check ID mismatch!\nLean-only: {set(lean_check_ids) - set(py_check_ids_seen)}\n"
    f"Py-only:   {set(py_check_ids_seen) - set(lean_check_ids)}"
)

# Exact minimal-polynomial bracket sanity check
vt_lo = Fraction(33176672073940953, 10**16)
vt_hi = Fraction(33176672073940954, 10**16)
vtc_lo = Fraction(21099162641747423, 10**16)
vtc_hi = Fraction(21099162641747424, 10**16)
p_vt = lambda x: x**3 + 7*x**2 - 49*x + 49
p_vtc = lambda x: x**3 - 7*x**2 + 7*x + 7

out = {
    "gate_version": vc.GATE_VERSION,
    "lean_file": "runs/round2_agy/pod5_lean/staging/Species2V8Verifier.lean",
    "keys_count": len(lean_keys),
    "keys_exact_parity": lean_keys == py_keys,
    "check_ids_count": len(lean_check_ids),
    "check_ids_exact_parity": lean_check_ids == py_check_ids_seen,
    "forbidden_token_counts": forbidden_counts,
    "minpoly_brackets": {
        "vartheta_C7_lo": str(vt_lo),
        "vartheta_C7_hi": str(vt_hi),
        "p_lo_sign": -1 if p_vt(vt_lo) < 0 else 1,
        "p_hi_sign": 1 if p_vt(vt_hi) > 0 else -1,
        "vartheta_Cbar7_lo": str(vtc_lo),
        "vartheta_Cbar7_hi": str(vtc_hi),
        "q_lo_sign": 1 if p_vtc(vtc_lo) > 0 else -1,
        "q_hi_sign": -1 if p_vtc(vtc_hi) < 0 else 1,
        "theta_c7_float64_in_gate": repr(vc.VARTHETA_C7),
        "theta_cbar7_float64_in_gate": repr(vc.VARTHETA_C7_COMP),
        "bracket_width": "1e-16",
    },
    "fixture_results_via_gate_v8": fixture_results,
    "exact_agreement_with_lean_note": (
        "10/11 fixtures match identically; on lovaszThetaFail, "
        "C7*Cbar7 = 6.999999999999999 (deficit 8.88e-16), so zero-slack Lean also "
        "flags gate1.submultiplicative.C7_x_Cbar7 and complement_duality.C7_Cbar7 "
        "while float64 verify_candidate.py absorbs 8.88e-16 inside its 1e-12/1e-9 tolerances."
    ),
}

# Assert exact expected outcomes
assert fixture_results["samplePassCert"]["passed"] is True
assert fixture_results["slackPassCert"]["passed"] is True
# Float64 Gate v8 absorbs the 8.88e-16 product deficit on lovaszThetaFail inside 1e-12/1e-9 slack.
assert fixture_results["lovaszThetaFail"]["failed_checks"] == [
    "gate3.C7_below_vartheta",
    "gate3.Cbar7_above_vartheta",
]
assert fixture_results["p2w22ExactFail"]["failed_checks"] == [
    "gate0.monotonicity.P6_le_Kbar_3",
    "gate0.monotonicity.P6_le_C7",
]
assert fixture_results["p2w04ExactFail"]["failed_checks"] == [
    "gate0.monotonicity.P3_le_Kbar_2",
    "gate0.monotonicity.C4_le_Kbar_2",
    "gate0.monotonicity.P6_le_Kbar_3",
    "gate0.monotonicity.P6_le_C7",
]
assert fixture_results["p2w11StyleFail"]["failed_checks"] == [
    "gate0.monotonicity.Cbar7_le_C5",
    "gate0.monotonicity.Cbar9_le_Cbar7",
    "gate0.monotonicity.P6_le_Kbar_3",
]
assert fixture_results["marginTrapC7"]["failed_checks"] == ["gate3.C7_below_vartheta"]
assert fixture_results["marginTrapCbar7"]["failed_checks"] == [
    "gate1.submultiplicative.C7_x_Cbar7",
    "gate3.Cbar7_above_vartheta",
    "complement_duality.C7_Cbar7",
]
assert fixture_results["sqrtTrapC9"]["failed_checks"] == [
    "gate0.known_lower_bound.C9",
    "gate1.submultiplicative.C9_sq",
]
assert fixture_results["sqrtTrapC13"]["failed_checks"] == ["gate0.known_lower_bound.C13"]
assert fixture_results["sqrtTrapC5"]["failed_checks"] == [
    "gate1.submultiplicative.C5_sq",
    "gate2.C5",
]

(HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
print(json.dumps(out, indent=2))
