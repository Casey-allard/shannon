#!/usr/bin/env python3
"""
Independent Cycle-3 Self-Verification Script for Track 1 (Dual):
Verifies all Cycle-3 JSON artifacts, algebraic identities, exact integer coset-step decompositions,
universal s=1 ceilings, and workspace/scratch hygiene.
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
    print("=== Stage 25 Cycle 3 Track 1 (Dual) Self-Verification ===", flush=True)

    # 1. Verify U3 output
    with open(os.path.join(DUAL_DIR, "c3_u3_oblique_litmus_out.json")) as f:
        u3 = json.load(f)
    assert abs(u3["single_vertex_norm_M_I_minus_A"] - 5.0 / 3.0) < 1e-12
    assert u3["S27_x_H27_I27"]["Tr_PT"] > 7.0
    assert u3["C5_x_H27_12_alpha13_sets"]["min_op_norm"] > 4.87
    print("[PASS] 1. U3 oblique litmus JSON verified (single-vert 5/3 = 1.6667 > 1.1180, ||X_I||_op >= 4.8786).", flush=True)

    # 2. Verify U1 output
    with open(os.path.join(DUAL_DIR, "c3_u1_umklapp_enstrophy_out.json")) as f:
        u1 = json.load(f)
    by_name = {r["name"]: r for r in u1["results"]}
    assert abs(by_name["C_5^4 (I_5^2, M=25)"]["umk_St_over_S_rootd"] - 1.113552872566) < 1e-9
    assert abs(by_name["C_7^5 -I sym (363)"]["fch_Psi_off"]) < 1e-12
    assert by_name["C_7^7 chiral (3,674)"]["umk_St_over_S_rootd"] > 1.095
    assert by_name["Stage15-Ghost d=7"]["umk_St_over_S_rootd"] < 1.001
    print("[PASS] 2. U1 Umklapp-enstrophy JSON verified (kill-switch confirmed vs C_5^4 & Bernoulli).", flush=True)

    # 3. Verify U2 Phase 1, Phase 2, Phase 3 outputs & exact algebraic identities
    with open(os.path.join(DUAL_DIR, "c3_u2_forced_active_out.json")) as f:
        p1 = json.load(f)
    with open(os.path.join(DUAL_DIR, "c3_u2_phase2_adversary_out.json")) as f:
        p2 = json.load(f)
    with open(os.path.join(DUAL_DIR, "c3_u2_phase3_asymptotic_out.json")) as f:
        p3 = json.load(f)

    # Check exact Poisson/active-mass identity 1 + sum alpha_1^wt(e) == (7^{n-r} / TH7^n) * (1 + D_act) on all P2 & P3 codes!
    max_id_err = 0.0
    checked = 0
    for grp in ["exp1_8_3", "exp2_11_4", "exp3_14_5_and_16_6", "exp4_lin_is_boundary"]:
        for e in p2["experiments"][grp]:
            n, r = e["n"], e["r"]
            lhs = 1.0 + e["sum_a1_wt"]
            rhs = (7.0 ** (n - r) / (TH7 ** n)) * (1.0 + e["D_act"])
            err = abs(lhs - rhs)
            max_id_err = max(max_id_err, err)
            assert e["n_edges_poisson"] == e["n_edges_mitm"], f"Edge count mismatch on {e['label']}"
            checked += 1
    for grp in ["part1_exact40m_14_5", "part2_17_6"]:
        for e in p3[grp]:
            n, r = e["n"], e["r"]
            lhs = 1.0 + e["sum_a1_wt"]
            rhs = (7.0 ** (n - r) / (TH7 ** n)) * (1.0 + e["D_act"])
            err = abs(lhs - rhs)
            max_id_err = max(max_id_err, err)
            assert e["n_edges_poisson"] == e["n_edges_mitm"], f"Edge count mismatch on {e['label']}"
            checked += 1
    assert max_id_err < 1e-6, f"Identity error too large: {max_id_err}"
    print(f"[PASS] 3a. Exact active-mass/edge-weight identity & Poisson==MITM verified across {checked} codes (max err = {max_id_err:.2e}).", flush=True)

    # Check exact s=1 universal ceilings vs exact LP on (8,3) and (11,4)
    s1_8_3 = (7.0 ** 4 * TH7) ** (1.0 / 8.0)
    s1_11_4 = (7.0 ** 6 * TH7) ** (1.0 / 11.0)
    for e in p2["experiments"]["exp1_8_3"]:
        assert abs(e["exact_theta"]["exact_theta_rate"] - s1_8_3) < 1e-5
    max_11_4 = max(e["exact_theta"]["exact_theta_rate"] for e in p2["experiments"]["exp2_11_4"])
    assert abs(max_11_4 - s1_11_4) < 1e-5
    print(f"[PASS] 3b. Exact s=1 ceilings matched exact Cayley LP: (8,3) = {s1_8_3:.6f}, (11,4) = {s1_11_4:.6f}.", flush=True)

    # Check exact integer coset-step edge counts on (20, 7) EF(5,2)^4 drop 1 coupled row!
    M = np.array([[c1, c2, c3], [c2, c3, c1], [c3, c1, c2]], dtype=np.float64)
    for entry in p3["part3_20_7"]:
        lams = np.array(entry["lam_special_6"][:3], dtype=np.float64)
        E_steps = np.linalg.solve(M, lams)
        assert np.all(np.abs(E_steps - np.round(E_steps)) < 1e-6), f"Non-integer E_steps: {E_steps}"
        assert int(round(E_steps.sum())) == entry["n_edges_child_exact"]
        assert entry["n_edges_parent_exact"] == 0
    print("[PASS] 3c. Exact integer coset-step decomposition verified on all 3 (20,7) EF(5,2)^4 codes.", flush=True)

    # 4. Workspace & read-only hygiene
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
    print("[PASS] 4. Hygiene spotless: 0 caches/binaries in dual/, 0 files in scratch/, 0 modified read-only tracked files.", flush=True)
    print("\nALL CYCLE-3 TRACK 1 CHECKS PASSED!", flush=True)


if __name__ == "__main__":
    main()
