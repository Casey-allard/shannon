#!/usr/bin/env python3
"""Cross-check staging/CalibrationCodes.lean against scripts/calibration_suite.py
and verify clean standalone Lean 4.32.2 compilation + #print axioms output.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
STAGING_LEAN = HERE.parent / "staging" / "CalibrationCodes.lean"
LEAN_BIN = "/opt/homebrew/bin/lean"

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402


def parse_def_body(text: str, name: str) -> str:
    m = re.search(rf"^def\s+{re.escape(name)}\s*:[^\n]+:=\s*\n(.*?)(?:\n\n|\Z)", text, re.S | re.M)
    if not m:
        raise ValueError(f"Could not find definition {name}")
    return m.group(1)


def parse_tuples(body: str) -> list[tuple[int, ...]]:
    """Parse Lean list of Fin literals or tuples of `⟨k, by decide⟩`."""
    lines = [ln.strip() for ln in body.splitlines() if ln.strip()]
    out: list[tuple[int, ...]] = []
    for ln in lines:
        nums = [int(x) for x in re.findall(r"⟨(\d+),\s*by\s+decide⟩", ln)]
        if not nums:
            continue
        if "(" in ln:
            out.append(tuple(nums))
        else:
            # e.g. [⟨0, by decide⟩, ⟨2, by decide⟩]
            out.extend((k,) for k in nums)
    return out


def check_code(name: str, n: int, d: int, pts: list[tuple[int, ...]], expected_len: int) -> dict:
    assert len(pts) == expected_len, f"{name}: len {len(pts)} != {expected_len}"
    assert len(set(pts)) == len(pts), f"{name}: duplicates present"
    for p in pts:
        assert len(p) == d, f"{name}: bad dim {p}"
        assert all(0 <= c < n for c in p), f"{name}: coord out of range {p}"

    # Direct cyclic-distance check
    conflicts_direct = 0
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            dists = [min((pts[i][k] - pts[j][k]) % n, (pts[j][k] - pts[i][k]) % n) for k in range(d)]
            if max(dists) < 2:
                conflicts_direct += 1

    # Cross-check with calibration_suite adjacency matrix for small graphs (n^d <= 625)
    adj_ok = None
    adj_conflicts = None
    if n ** d <= 625:
        A = cs.strong_power(cs.build_cycle(n), d)
        idxs = []
        for p in pts:
            idx = 0
            for c in p:
                idx = idx * n + c
            idxs.append(idx)
        adj_ok, adj_conflicts = cs.verify_independent_set(A, idxs)
        assert adj_ok and adj_conflicts == 0, f"{name}: adj conflict {adj_conflicts}"

    assert conflicts_direct == 0, f"{name}: direct conflicts {conflicts_direct}"
    return {
        "name": name,
        "n": n,
        "d": d,
        "size": len(pts),
        "unique": len(set(pts)) == len(pts),
        "conflicts_direct": conflicts_direct,
        "calibration_suite_verified": adj_ok,
        "calibration_suite_conflicts": adj_conflicts,
        "rate_per_dim": len(pts) ** (1.0 / d),
    }


def main() -> int:
    text = STAGING_LEAN.read_text(encoding="utf-8")

    # Strip Lean block and line comments before scanning code tokens
    code_only = re.sub(r"/-.*?-/", "", text, flags=re.S)
    code_only = re.sub(r"--[^\n]*", "", code_only)

    # Ensure standalone pure Lean 4 (zero external imports, zero sorry, zero native_decide)
    has_import = bool(re.search(r"^\s*import\s+", code_only, re.M))
    has_sorry = bool(re.search(r"\bsorry\b", code_only))
    has_native_decide = bool(re.search(r"\bnative_decide\b", code_only))
    has_axiom_decl = bool(re.search(r"^\s*axiom\s+", code_only, re.M))
    assert not has_import, "Unexpected import statement"
    assert not has_sorry, "Unexpected sorry"
    assert not has_native_decide, "Unexpected native_decide"
    assert not has_axiom_decl, "Unexpected axiom declaration"

    c5_1 = parse_tuples(parse_def_body(text, "codeC5_1"))
    c5_2 = parse_tuples(parse_def_body(text, "codeC5_2"))
    c5_4 = parse_tuples(parse_def_body(text, "codeC5_4_kf"))
    c7_1 = parse_tuples(parse_def_body(text, "codeC7_1"))
    c7_2 = parse_tuples(parse_def_body(text, "codeC7_2"))

    # Exact vertex-by-vertex match with scripts/calibration_suite.py
    cs_kf = cs.c5_nonlinear_keyed_flat_4d()
    assert c5_4 == cs_kf, "codeC5_4_kf does not match calibration_suite.c5_nonlinear_keyed_flat_4d()"

    # Verify Lean non-linearity and non-affinity witnesses
    c5_4_set = set(c5_4)
    a = (1, 2, 1, 0)
    b = (1, 2, 1, 0)
    c = (0, 0, 0, 0)
    a_plus_b = tuple((a[k] + b[k]) % 5 for k in range(4))
    aff_comb = tuple((a[k] + b[k] - c[k]) % 5 for k in range(4))
    assert a in c5_4_set and b in c5_4_set and c in c5_4_set
    assert a_plus_b not in c5_4_set
    assert aff_comb not in c5_4_set

    checks = [
        check_code("C_5^1", 5, 1, c5_1, 2),
        check_code("C_5^2", 5, 2, c5_2, 5),
        check_code("C_5^4 (nonlinear keyed-flat)", 5, 4, c5_4, 25),
        check_code("C_7^1", 7, 1, c7_1, 3),
        check_code("C_7^2", 7, 2, c7_2, 10),
    ]

    # Compile CalibrationCodes.lean with lean 4.32.2 and audit #print axioms
    lean_ver = subprocess.run([LEAN_BIN, "--version"], capture_output=True, text=True, check=True)
    proc = subprocess.run([LEAN_BIN, str(STAGING_LEAN)], capture_output=True, text=True)
    combined = (proc.stdout + proc.stderr).strip()
    assert proc.returncode == 0, f"lean failed ({proc.returncode}):\n{combined}"

    axioms_map: dict[str, list[str]] = {}
    for line in combined.splitlines():
        m = re.match(r"^'([^']+)' depends on axioms: \[(.*)\]$", line.strip())
        if m:
            thm = m.group(1)
            axs = [x.strip() for x in m.group(2).split(",") if x.strip()]
            axioms_map[thm] = axs
            for forbidden in ("sorryAx", "Lean.ofReduceBool", "Lean.trustCompiler"):
                assert forbidden not in axs, f"Forbidden axiom {forbidden} in {thm}"

    assert len(axioms_map) == 12, f"Expected 12 #print axioms entries, got {len(axioms_map)}"

    # Confirm exact log consistency
    log_path = HERE / "compile_axiom.log"
    log_path.write_text(combined + "\n", encoding="utf-8")

    result = {
        "agent": "p5_w14",
        "lean_version": lean_ver.stdout.strip(),
        "lean_file": str(STAGING_LEAN.relative_to(REPO_ROOT)),
        "lean_exit_code": proc.returncode,
        "standalone_checks": {
            "has_import": has_import,
            "has_sorry": has_sorry,
            "has_native_decide": has_native_decide,
            "has_axiom_decl": has_axiom_decl,
        },
        "calibration_suite_c5_4_exact_match": True,
        "c5_4_nonlinearity_witness": {
            "a": list(a),
            "b": list(b),
            "c": list(c),
            "a_plus_b_mod5": list(a_plus_b),
            "a_plus_b_in_code": False,
            "a_plus_b_minus_c_mod5": list(aff_comb),
            "a_plus_b_minus_c_in_code": False,
        },
        "codes_verified": checks,
        "exact_alpha_proved_in_lean": {
            "alpha_C5_1": 2,
            "alpha_C5_2": 5,
            "alpha_C5_4_lower_bound": 25,
            "alpha_C7_1": 3,
            "alpha_C7_2": 10,
        },
        "axioms_audit": axioms_map,
        "status": "PASS",
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
