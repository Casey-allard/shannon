#!/usr/bin/env python3
"""
Generate pure-kernel Lean 4 formalization of alpha(C_7^4) <= 114 and alpha(C_7^5) <= 399:
  - ShannonC7/AlphaC7Quad.lean
  - ShannonC7/Tests/AlphaC7QuadTests.lean

Splices:
  1. Section 1-4 (from gen_sec4_v3.py: CubeCensus33 + 1016-orbit completeness `threeThreeSet_in_orbits`),
     inserting `import ShannonC7.FinitePowerUpper`.
  2. Section 5 (from gen_sec5_v2.py: 364-orbit canonical window dictionary + SWAR-bitstream CSP
     for unique 17+16 split of orbit 206 + D_7 dihedral contradiction `QuadSlices.pop_le_114`
     and `ShannonC7.alpha_c7_pow4_le_114` / `ShannonC7.alpha_c7_pow5_le_399`).
"""

import argparse
import os
import subprocess
import sys
import tempfile
import time

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
U2_BUILD_DIR = "/mnt/nvme2tb/shannon_upper_scratch/u2_build"
GEN_SEC4 = os.path.join(U2_BUILD_DIR, "gen_sec4_v3.py")
SCRATCH_WIP = "/mnt/nvme2tb/shannon_upper_scratch/u2_wip"

TESTS_CONTENT = """import ShannonC7.AlphaC7Quad
import ShannonC7.FinitePowerUpper
import ShannonC7.AlphaC7Cube
import ShannonC7.SmallPowers
import ShannonC7.Defs
import ShannonC7.CycleC7

/-!
# Quartet Upper Bound Tests (`ShannonC7/Tests/AlphaC7QuadTests.lean`)

Validates the pure-kernel proofs of:
- `ShannonC7.alpha_c7_pow4_le_114 : (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114`
- `ShannonC7.alpha_c7_pow5_le_399 : (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399`
along with strict improvements over the baseline `≤ 115` / `≤ 401` bounds and explicit
`#print axioms` audits confirming standard axioms only (`{propext, Classical.choice, Quot.sound}`).
-/

namespace ShannonC7.Tests

theorem alpha_c7_pow4_le_114_contract :
    (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 :=
  ShannonC7.alpha_c7_pow4_le_114

theorem alpha_c7_pow5_le_399_contract :
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 :=
  ShannonC7.alpha_c7_pow5_le_399

theorem alpha_c7_pow4_lt_115 :
    (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum < 115 :=
  Nat.lt_succ_of_le ShannonC7.alpha_c7_pow4_le_114

theorem alpha_c7_pow5_lt_401 :
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum < 401 :=
  Nat.lt_of_le_of_lt ShannonC7.alpha_c7_pow5_le_399 (by decide)

theorem alpha_c7_pow5_via_pow4_lifting :
    (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399 :=
  ShannonC7.alpha_c7_pow5_le_of_pow4 ShannonC7.alpha_c7_pow4_le_114

example : 108 ≤ (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ∧
    (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114 :=
  ⟨ShannonC7.alpha_c7_pow4_ge, ShannonC7.alpha_c7_pow4_le_114⟩

#print axioms ShannonC7.alpha_c7_pow4_le_114
#print axioms ShannonC7.alpha_c7_pow5_le_399

end ShannonC7.Tests
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--out",
        default=os.path.join(REPO_ROOT, "ShannonC7", "AlphaC7Quad.lean"),
    )
    ap.add_argument(
        "--test-out",
        default=os.path.join(REPO_ROOT, "ShannonC7", "Tests", "AlphaC7QuadTests.lean"),
    )
    ap.add_argument(
        "--async-sec4",
        action="store_true",
        help="Flip Section 4 tbl_*/spl_* checks from Elab.async false to Elab.async true",
    )
    ap.add_argument(
        "--async-sec5",
        action="store_true",
        help="Add Elab.async true to Section 5 win_c*_ok and csp_g*_ok checks",
    )
    args = ap.parse_args()

    t0 = time.time()
    tmp_parent = SCRATCH_WIP if os.path.isdir(SCRATCH_WIP) else os.path.dirname(os.path.abspath(args.out))
    with tempfile.TemporaryDirectory(dir=tmp_parent) as tmpdir:
        tmp_sec4 = os.path.join(tmpdir, "sec4_full.lean")
        subprocess.run([sys.executable, "-B", GEN_SEC4, "--out", tmp_sec4], check=True)
        with open(tmp_sec4, "r") as f:
            sec4_text = f.read()

    if "import ShannonC7.FinitePowerUpper" not in sec4_text:
        target_imp = "import ShannonC7.AlphaC7Cube\n"
        assert target_imp in sec4_text, "Missing import ShannonC7.AlphaC7Cube in Section 4 output"
        sec4_text = sec4_text.replace(
            target_imp,
            target_imp + "import ShannonC7.FinitePowerUpper\n",
            1,
        )

    if args.async_sec4:
        sec4_text = sec4_text.replace(
            "set_option maxRecDepth 16384 in set_option maxHeartbeats 0 in set_option Elab.async false in\n",
            "set_option maxRecDepth 16384 in set_option maxHeartbeats 0 in set_option Elab.async true in\n",
        )

    end_marker = "end\nend ShannonC7.QuadCoreTest"
    idx = sec4_text.rfind(end_marker)
    assert idx >= 0, "Could not locate closing namespace marker in Section 4 output"
    sec4_head = sec4_text[:idx].rstrip() + "\n"

    sys.path.insert(0, U2_BUILD_DIR)
    import gen_sec5_v2  # noqa: E402

    sec5_code = gen_sec5_v2.emit_sec5_lean(sorry_rfls=False)
    if args.async_sec5:
        sec5_code = sec5_code.replace(
            "set_option maxRecDepth 16384 in set_option maxHeartbeats 0 in private lemma win_c",
            "set_option maxRecDepth 16384 in set_option maxHeartbeats 0 in set_option Elab.async true in private lemma win_c",
        )
        sec5_code = sec5_code.replace(
            "set_option maxRecDepth 16384 in set_option maxHeartbeats 0 in\nprivate lemma csp_g",
            "set_option maxRecDepth 16384 in set_option maxHeartbeats 0 in set_option Elab.async true in\nprivate lemma csp_g",
        )

    full_lean = sec4_head + "\n" + sec5_code
    assert "sorry" not in full_lean, "Unexpected sorry found in generated AlphaC7Quad.lean"
    assert "private axiom" not in full_lean, "Unexpected private axiom found in generated AlphaC7Quad.lean"
    assert "set_option exponentiation.threshold 2048" in full_lean, (
        "Missing set_option exponentiation.threshold 2048 in generated AlphaC7Quad.lean"
    )
    assert "push_neg" not in full_lean, "Unexpected deprecated push_neg in generated AlphaC7Quad.lean"

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as f:
        f.write(full_lean)

    os.makedirs(os.path.dirname(os.path.abspath(args.test_out)), exist_ok=True)
    with open(args.test_out, "w") as f:
        f.write(TESTS_CONTENT)

    dt = time.time() - t0
    lines = full_lean.count("\n")
    size_mb = len(full_lean.encode("utf-8")) / (1024.0 * 1024.0)
    print(f"Wrote {args.out} ({lines} lines, {size_mb:.2f} MB) and {args.test_out} in {dt:.2f}s")


if __name__ == "__main__":
    main()
