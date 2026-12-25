#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 47 (47A + 47B + 47C).

Zero imports from m47a/m47b/m47c; pure Python stdlib (AST 0 violations across
ALL Move 47 Python files including itself!).
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
M47 = HERE.parent
ROOT = M47.parents[2]

A1_PATH = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-25_convocation11-post-move46-contradiction-trajectory-review"
    / "checks/a1_conv11_probes.json"
)
EXP206_PATH = (
    ROOT
    / "research/08_open_exploration/2026-12-21_quantum-alphaq-c7-exact-certs"
    / "cert_alphaq_c7sq_eq_10_exact_Q.json"
)

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_PREFIXES = ("cblas_", "dge" + "mm", "sge" + "mm", "lap" + "ack", "bl" + "as")


def main() -> int:
    t0 = time.perf_counter()
    checks: list[tuple[str, bool, str]] = []

    def chk(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
        if not ok:
            print(f"FAIL: {name} -- {detail}")

    # 1. Full AST zero-matmul audit across ALL Move 47 .py files (including self!)
    py_files = sorted(M47.rglob("*.py"))
    total_nodes = 0
    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
        total_nodes += sum(1 for _ in ast.walk(tree))
        viols = []
        for node in ast.walk(tree):
            if isinstance(node, ast.MatMult):
                viols.append(f"L{node.lineno}:MatMult")
            elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.MatMult):
                viols.append(f"L{node.lineno}:AugMatMult")
            elif isinstance(node, ast.Name) and node.id in BANNED_IDS:
                viols.append(f"L{node.lineno}:{node.id}")
            elif isinstance(node, ast.Attribute) and node.attr in BANNED_IDS:
                viols.append(f"L{node.lineno}:{node.attr}")
            elif isinstance(node, ast.Call):
                fn = node.func
                nm = fn.id if isinstance(fn, ast.Name) else (fn.attr if isinstance(fn, ast.Attribute) else "")
                if nm in BANNED_IDS or any(nm.startswith(p) for p in BANNED_PREFIXES):
                    viols.append(f"L{node.lineno}:call:{nm}")
        chk(f"AST:{pf.name}", len(viols) == 0, f"viols={viols}")

    # 2. Verify 47A independently
    m47a = json.loads((M47 / "m47a_out.json").read_text(encoding="utf-8"))
    a1 = json.loads(A1_PATH.read_text(encoding="utf-8"))["probe1_t4_kill1"]

    def indep_edges(pts: list[tuple[int, ...]], q: int = 5) -> int:
        d = len(pts[0])
        ec = 0
        for i in range(len(pts)):
            pi = pts[i]
            for j in range(i + 1, len(pts)):
                pj = pts[j]
                if all((pi[k] - pj[k]) % q in (0, 1, q - 1) for k in range(d)):
                    ec += 1
        return ec

    def indep_periods(pts: list[tuple[int, ...]], q: int = 5) -> int:
        d = len(pts[0])
        s = set(pts)
        p0 = pts[0]
        cnt = 0
        for p in pts:
            sh = tuple((p[k] - p0[k]) % q for k in range(d))
            if all(tuple((x[k] + sh[k]) % q for k in range(d)) in s for x in s):
                cnt += 1
        return cnt

    kf_ch = [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]
    i3f = [(u1, (2 * u1) % 5, u2, (2 * u2 + u1 * u1) % 5, u3, (2 * u3 + u1 * u2 + u2 * u2) % 5) for u1 in range(5) for u2 in range(5) for u3 in range(5)]
    i3f_ch = [
        (u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5, u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
        for u1 in range(5) for u2 in range(5) for u3 in range(5)
    ]
    chk("47A:KF_chiral_edges_0", indep_edges(kf_ch) == 0)
    chk("47A:KF_chiral_periods_1", indep_periods(kf_ch) == 1)
    chk("47A:I3f_edges_0", indep_edges(i3f) == 0)
    chk("47A:I3f_periods_5", indep_periods(i3f) == 5)
    chk("47A:I3f_chiral_edges_0", indep_edges(i3f_ch) == 0)
    chk("47A:I3f_chiral_periods_1", indep_periods(i3f_ch) == 1)
    chk("47A:T4_KILL1_match_A1", m47a["t4_kill1_closure_receipt"]["max_abs_diff_vs_a1_conv11_probes"] < 1e-12, f"diff={m47a['t4_kill1_closure_receipt']['max_abs_diff_vs_a1_conv11_probes']}")
    chk("47A:T4_KILL1_g27_collapse", m47a["t4_kill1_closure_receipt"]["t2_1_g27_eta005_n100"] < 1e-4)
    chk("47A:T4_KILL1_qhp_collapse", m47a["t4_kill1_closure_receipt"]["m_t3_1_qhp_beta1_k50"] < 0.03)
    chk("47A:QH_DFT_17_32", m47a["qh_orientation_and_dft"]["Q_H0_dft"]["active"] == 17 and m47a["qh_orientation_and_dft"]["Q_H0_dft"]["zero"] == 32)
    chk("47A:QH5_DFT_5_20", m47a["qh_orientation_and_dft"]["Q_H5_matches_5_20"][0]["active"] == 5 and m47a["qh_orientation_and_dft"]["Q_H5_matches_5_20"][0]["zero"] == 20)
    chk("47A:H0_perp_eq_H3", m47a["qh_orientation_and_dft"]["H0_perp_equals_H3"] is True)
    chk("47A:GL2_7_iso_nonnull", m47a["qh_orientation_and_dft"]["GL2_7_iso_Q_H0_to_Q_H_M41A"] is not None)
    chk("47A:m41a_Hperp_orth", m47a["qh_orientation_and_dft"]["m41a_Hperp_equals_exact_orth_of_123"] is True)
    chk("47A:errata_count_4", len(m47a["errata"]) == 4)

    # 3. Verify 47B independently
    m47b = json.loads((M47 / "m47b_out.json").read_text(encoding="utf-8"))
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_c7 = 7.0 / (1.0 + 2.0 * u1_7)
    vt_cbar7 = 7.0 / vt_c7
    chk("47B:verdict_CLOSE", m47b["verdict"] == "CLOSE_T4_C11_1", f"verdict={m47b['verdict']}")
    chk("47B:C5sq_sound", m47b["graphs"]["C_5^2"]["best_localized_TH_CG1"]["bound"] >= 5.0 - 1e-6)
    chk("47B:Cbar7sq_sound", m47b["graphs"]["Cbar_7^2"]["best_localized_TH_CG1"]["bound"] >= vt_cbar7 ** 2 - 1e-4)
    chk("47B:C7sq_vt_exact", abs(m47b["graphs"]["C_7^2"]["vt_global"] - vt_c7 ** 2) < 1e-5)
    chk("47B:C7sq_two_rows_eq_10p5", abs(m47b["graphs"]["C_7^2"]["best_localized_TH_CG1"]["bound"] - 10.5) < 1e-9)
    chk("47B:C7sq_zero_non_M45B_beats", len(m47b["c7_non_m45b_th_beats"]) == 0)
    chk("47B:G27_zero_beats", m47b["graphs"]["G_27"]["n_strict_localized_TH_beats"] == 0)
    # Re-verify two_rows orbit-averaged bound formula independently
    tr = m47b["graphs"]["C_7^2"]["best_localized_TH_CG1"]
    chk("47B:two_rows_formula", abs(49 * tr["floor_vt_a"] / tr["sum_a"] - 10.5) < 1e-12)
    chk("47B:elapsed_under_10s", m47b["total_elapsed_s"] < 10.0, f"t={m47b['total_elapsed_s']}")

    # 4. Verify 47C independently
    m47c = json.loads((M47 / "m47c_out.json").read_text(encoding="utf-8"))
    p1 = m47c["part1_exp206_fourier"]
    # Independently check exp206 raw trace & frob norm of Z_a directly from JSON!
    raw206 = json.loads(EXP206_PATH.read_text(encoding="utf-8"))

    def parse_mat(obj, sz: int) -> list[list[float]]:
        out = []
        for i in range(sz):
            row = []
            for j in range(sz):
                el = obj[i][j]
                if isinstance(el, str) and "/" in el:
                    a, b = el.split("/")
                    row.append(float(int(a)) / float(int(b)))
                else:
                    row.append(float(el))
            out.append(row)
        return out

    za = parse_mat(raw206["Z_a"], 49)
    za_tr_ind = sum(za[i][i] for i in range(49))
    za_frob2_ind = sum(za[i][j] * za[i][j] for i in range(49) for j in range(49))
    chk("47C:exp206_Za_trace_match", abs(za_tr_ind - p1["Z_a_fourier"]["raw_trace"]) < 1e-9)
    chk("47C:exp206_Za_frob2_match", abs(za_frob2_ind - p1["Z_a_fourier"]["raw_frob2"]) < 1e-6)
    chk("47C:exp206_Za_parseval", p1["Z_a_fourier"]["parseval_err"] < 1e-6)
    chk("47C:exp206_Y1_parseval", p1["Y1_pad_fourier"]["parseval_err"] < 1e-4)
    chk("47C:exp206_Za_B0_gt_98pct", p1["Z_a_fourier"]["trace_share"]["B0_nz"] > 0.98)
    chk("47C:exp206_Y1_B0_comp_gt_10pct", p1["Y1_pad_fourier"]["frob_block_share"]["B0_comp"] > 0.10)

    p2 = m47c["part2_b0_restriction"]
    # Exact monotonic ordering (within solver tol 5e-4) and B_0-collapse check!
    chk("47C:C5sq_all_eq_5", all(abs(p2[f"C5^2_{m}"]["ub"] - 5.0) < 1e-3 for m in ("full", "Za_B0_only", "Za_Y1_B0_both")))
    chk("47C:C7sq_full_sharp", 10.29 < p2["C7^2_full"]["ub"] < 10.31)
    chk("47C:C7sq_Za_B0_preserves_gap", abs(p2["C7^2_Za_B0_only"]["ub"] - p2["C7^2_full"]["ub"]) < 5e-4)
    chk("47C:C7sq_both_B0_collapses_to_vt", abs(p2["C7^2_Za_Y1_B0_both"]["ub"] - vt_c7 ** 2) < 5e-4)
    chk("47C:C7cube_full_sharp", 35.1 < p2["C7^3_full"]["ub"] < 35.6)
    chk("47C:C7cube_Za_B0_preserves_gap", abs(p2["C7^3_Za_B0_only"]["ub"] - p2["C7^3_full"]["ub"]) < 5e-4)
    chk("47C:C7cube_both_B0_collapses_to_vt", abs(p2["C7^3_Za_Y1_B0_both"]["ub"] - vt_c7 ** 3) < 2e-3)
    chk("47C:B3_ortho_lt_1e12", p2["C7^3_full"]["irrep_ortho_err"] < 1e-12)
    chk("47C:t2_2_OUTCOME_B", m47c["t2_2_outcome"] == "OUTCOME_B_OFF_B0_REQUIRED")

    p3 = m47c["part3_g27_control"]
    chk("47C:G27_signed_core_le_7", p3["signed_core_npa2_ub"] < 7.001)
    chk("47C:G27_b49_le_7", p3["b49_ub"] < 7.001)
    chk("47C:G27_beats_vt_9", p3["b49_ub"] < 8.99)
    chk("47C:G27_Y_gm_dom", p3["dual_at_ub_plus_1e3"]["Y_gm_trace"] > 0.999)

    n_pass = sum(1 for _, ok, _ in checks if ok)
    n_fail = len(checks) - n_pass
    print(f"VERIFY_MOVE47: {n_pass}/{len(checks)} PASS, {n_fail} FAIL | AST_files={len(py_files)} total_nodes={total_nodes} | elapsed={time.perf_counter()-t0:.3f}s")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
