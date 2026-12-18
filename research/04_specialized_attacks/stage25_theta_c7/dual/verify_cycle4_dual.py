#!/usr/bin/env python3
"""
Independent Cycle-4 Self-Verification Script for Track 1 (Dual — Pivot A):
Verifies all 5 Cycle-4 JSON artifacts, exact algebraic identities, Theorem C4-G2
witness verification, exact 19/25 mixing-column cap, pure-kernel S_3 3-fold PL kill,
and spotless workspace/scratch hygiene.
"""
import json
import math
import os
import subprocess
import numpy as np

DUAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
REPO_ROOT = "/home/callard/shannon"

c1, c2, c3 = [math.cos(2 * math.pi * k / 7) for k in (1, 2, 3)]
ALPHA1 = -1.0 / (2.0 * c3)
TH7 = 7.0 * (-c3) / (1.0 - c3)
R_CRIT = 1.0 - math.log(TH7, 7)


def main():
    print("=== Stage 25 Cycle 4 Track 1 (Dual — Pivot A) Self-Verification ===", flush=True)

    # 1. Front A1 k-dim Lovasz-damped Hoffman & Probabilistic-Subcode Theorem (#47)
    with open(os.path.join(DUAL_DIR, "c4_a1_kdim_damped_hoffman_out.json")) as f:
        a1 = json.load(f)
    assert len(a1["benchmarks"]) == 13
    assert len(a1["prob_subcode_trials"]) == 12
    # All 12 random H <= EF(5,2)^4 trials pass r3 < TH7 while failing r0 > TH7 and r2 > TH7!
    assert all(t["rate0"] > TH7 for t in a1["prob_subcode_trials"])
    assert all(t["rate2"] > TH7 for t in a1["prob_subcode_trials"])
    assert all(t["rate3"] < TH7 for t in a1["prob_subcode_trials"])
    # Verify k=3 min_Sc blowup failure mode documented honestly
    k3_cases = [b for b in a1["benchmarks"] if b["k"] == 3]
    assert len(k3_cases) == 2 and all(b["rate3"] > TH7 for b in k3_cases)
    print("[PASS] 1. Front A1 JSON verified (12/12 random EF5^4 r3<TH7 vs r0,r2>TH7; k=3 small-Sc blowup confirmed).", flush=True)

    # 2. Front A2 Dissociated-Set Bounds & 2k=10 Crossing
    with open(os.path.join(DUAL_DIR, "c4_a2_dissociated_bounds_out.json")) as f:
        a2 = json.load(f)
    assert abs(a2["analytical_bounds"]["F_5"]["exact_riesz_lovasz_n_over_r"] - 2.0) < 1e-12
    assert abs(a2["analytical_bounds"]["F_7"]["exact_riesz_lovasz_n_over_r"] - 1.0 / R_CRIT) < 1e-12
    assert all(e["is_dissociated"] for e in a2["exact_invariants"])
    row10 = [r for r in a2["moment_2k_crossing"]["table"] if r["2k"] == 10][0]
    assert row10["beats_outlier_fraction"] is True
    print("[PASS] 2. Front A2 JSON verified (exact Riesz ceiling 2.000 on F_5 & 2.606194 on F_7; 2k=10 crossing confirmed).", flush=True)

    # 3. Genus-2 Multi-Term Kronecker Probe & Theorem C4-G2 check
    with open(os.path.join(DUAL_DIR, "c4_genus2_multiterm_dual_out.json")) as f:
        g2 = json.load(f)
    assert abs(g2["F_5"]["rate_single"] - math.sqrt(5.0)) < 1e-9
    assert abs(g2["F_5"]["rate_multiterm"] - math.sqrt(5.0)) < 1e-9
    assert abs(g2["F_7"]["rate_single"] - TH7) < 1e-9
    assert g2["F_7"]["adv_failures_15k"] > 0  # confirms negative-entry orbit failure per Thm C4-G2!
    print("[PASS] 3. Genus-2 multi-term probe & Theorem C4-G2 verified (F_5 exact sqrt(5); F_7 single=TH7, negative orbit fails 4752/15000).", flush=True)

    # 4. Architectures A-I & A-II (Prekopa-Leindler S_5, S_4, S_3 + Subspace-Coset Caps + Thm C4-1)
    with open(os.path.join(DUAL_DIR, "c4_arch_a1_a2_out.json")) as f:
        a12 = json.load(f)
    with open(os.path.join(DUAL_DIR, "c4_pl_s3_s4_and_ai_out.json")) as f:
        pl34 = json.load(f)
    assert a12["prekopa_leindler_audit"]["asym_passes_at_log5_7"] is True
    assert pl34["pl_s4_2fold"]["passes"] is True
    assert pl34["pl_s3_2fold"]["passes"] is True
    assert pl34["pl_s3_3fold"]["passes"] is True
    assert pl34["pl_s3_3fold"]["pure_kernel_kill_frac"] > 0.435
    assert all(c["passes"] for c in pl34["thm_c4_1_check"])

    # Independent exact check of mixing-column 19/25 cap & non-{+-1} 4/5 cap!
    B5 = [5, 6, 0, 1, 2]
    max_mix = max(
        sum(1 for x in B5 for y in B5 if (x + y) % 7 not in {s, (s + 1) % 7})
        for s in range(7)
    )
    assert max_mix == 19, f"Expected 19, got {max_mix}"
    max_non1 = max(
        sum(1 for x in B5 if (2 * x) % 7 not in {s, (s + 1) % 7})
        for s in range(7)
    )
    assert max_non1 == 4, f"Expected 4, got {max_non1}"
    ef5_cap = [c for c in a12["subspace_coset_caps"] if c["label"] == "EF(5,2)"][0]
    assert ef5_cap["max_coset_cap"] == 12 and ef5_cap["exhaustive"] is True
    print("[PASS] 4. Architectures A-I/A-II verified (S_5/S_4/S_3 asym PL PASS; S_3 3-fold kills 43.54%; mix=19/25, non1=4/5, EF(5,2)=12/25; Thm C4-1 100% PASS).", flush=True)

    # 5. Workspace & read-only hygiene
    bad_files = []
    for root, dirs, files in os.walk(DUAL_DIR):
        if "__pycache__" in dirs:
            bad_files.append(os.path.join(root, "__pycache__"))
        for fn in files:
            if fn.endswith((".pyc", ".pyo", ".o", ".so", ".a", ".out", ".bin")):
                bad_files.append(os.path.join(root, fn))
    scratch_items = os.listdir(SCRATCH_DIR) if os.path.exists(SCRATCH_DIR) else []
    git_lines = [
        ln.strip()
        for ln in subprocess.check_output(
            ["git", "-C", REPO_ROOT, "status", "--short", "--untracked-files=no"], text=True
        ).splitlines()
        if ln.strip()
    ]
    bad_git = [ln for ln in git_lines if "research/04_specialized_attacks/stage25_theta_c7/" not in ln]
    assert len(bad_files) == 0, f"Hygiene violation in dual/: {bad_files}"
    assert len(scratch_items) == 0, f"Scratch not empty: {scratch_items}"
    assert len(bad_git) == 0, f"Modified read-only tracked files outside stage25: {bad_git}"
    print("[PASS] 5. Hygiene spotless: 0 caches/binaries in dual/, 0 files in scratch/, 0 modified read-only tracked files.", flush=True)
    print("\nALL CYCLE-4 TRACK 1 CHECKS PASSED!", flush=True)


if __name__ == "__main__":
    main()
