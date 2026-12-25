#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 48 (48A + 48B).

Runs pure Python stdlib locally (single-threaded, -B -W error, zero imports
from m48a or m48b). Verifies:
  1. Strict AST zero-matmul law across ALL Move 48 Python files (incl. self)
     and embedded C_.*_SRC string constants.
  2. Move 48A (m48a_out.json): Stage 29 Thm S29-A1.2 d=2 controls
     (C_5^2, Cbar_7^2, C_7^2), exact independent CERT_UB formula recomputation,
     dual PSD floors, S29-A1.3 note, and honest Cbar_7^3 CSC/solver-wall receipt.
  3. Move 48B (m48b_out.json): Q_H / Q_H^+ / Q_{H_5} parameters, added-edge
     antipodal closure in Z_7^2, single-power B49 controls, Q_H^2 sanity
     (k=21.0 >= 0) & [22.8, 23.5] bracket, (Q_H^+)^2 [20.25, 20.5] breakthrough
     with RIG_UB(20.5) < 0 & RIG_UB(21.0) < 0 proving alpha((Q_H^+)^2) <= 20 < 21,
     dual PSD floors, monotonicity, weak-duality ordering, and exact r_{1->2}.
"""
from __future__ import annotations

import ast
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
M48A_JSON = ROOT / "m48a_out.json"
M48B_JSON = ROOT / "m48b_out.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_C_TOKS = ("dge" + "mm", "sge" + "mm", "cblas_", "lap" + "ack", "bl" + "as")

PASSED = 0
FAILED = 0


def check(name: str, cond: bool, detail: str = "") -> None:
    global PASSED, FAILED
    if cond:
        PASSED += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAILED += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def scan_ast_dir(directory: Path) -> tuple[int, int, list[str]]:
    py_files = sorted(directory.rglob("*.py"))
    total_nodes = 0
    viols: list[str] = []
    for p in py_files:
        src = p.read_text(encoding="utf-8")
        tree = ast.parse(src, filename=str(p))
        total_nodes += sum(1 for _ in ast.walk(tree))
        for n in ast.walk(tree):
            if isinstance(n, ast.MatMult):
                viols.append(f"{p.name}:L{n.lineno}:MatMult")
            elif isinstance(n, ast.AugAssign) and isinstance(n.op, ast.MatMult):
                viols.append(f"{p.name}:L{n.lineno}:AugMatMult")
            elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
                viols.append(f"{p.name}:L{n.lineno}:Name({n.id})")
            elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
                viols.append(f"{p.name}:L{n.lineno}:Attr({n.attr})")
            elif isinstance(n, ast.Assign):
                for t in n.targets:
                    if isinstance(t, ast.Name) and re.match(r"C_.*_SRC$", t.id):
                        if isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                            low = n.value.value.lower()
                            for tok in BANNED_C_TOKS:
                                if tok in low:
                                    viols.append(f"{p.name}:L{n.lineno}:{t.id}:{tok}")
    return len(py_files), total_nodes, viols


def vt_cycle(q: int) -> float:
    return q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))


def verify_48a() -> None:
    print("\n=== Verify 48A (Stage 29 Tracial-NPA_2 d=2 controls & Cbar_7^3 wall) ===")
    data = json.loads(M48A_JSON.read_text(encoding="utf-8"))
    check("48A status recorded", data.get("status") == "PARTIAL_D2_CERT_D3_WALL", str(data.get("status")))
    check("48A AST zero viol", data["ast_check"]["violations"] == 0, f"nodes={data['ast_check']['nodes']}")

    vt5 = vt_cycle(5)
    vt7 = vt_cycle(7)
    specs = {
        "C5^2": (25, 17, 84, vt5 ** 2, 5.0, 5.00001),
        "Cbar7^2": (49, 25, 190, (7.0 / vt7) ** 2, 4.054443, 4.060),
        "C7^2": (49, 41, 1043, vt7 ** 2, 10.063046, 10.09),
    }
    for name, (N, L, n_vars, vt_exact, s29_ref, cert_cap) in specs.items():
        g = data["graphs"][name]
        check(f"48A {name} dims", g["N"] == N and g["L"] == L and g["n_vars"] == n_vars,
              f"N={g['N']} L={g['L']} n={g['n_vars']}")
        check(f"48A {name} vt_ref exact", abs(g["vt_ref"] - vt_exact) < 1e-12,
              f"{g['vt_ref']:.12f}")
        check(f"48A {name} matches S29-A1.2", abs(g["primal_obj"] - s29_ref) < 5e-3,
              f"pri={g['primal_obj']:.6f} vs s29={s29_ref}")
        recomp_cert = g["z0_00_pos"] / (1.0 - g["sum_abs_r"] / float(N))
        check(f"48A {name} CERT_UB recomputed", abs(recomp_cert - g["cert_ub"]) < 1e-12,
              f"cert={g['cert_ub']:.9f}")
        check(f"48A {name} CERT_UB <= cap", g["cert_ub"] <= cert_cap,
              f"{g['cert_ub']:.6f} <= {cert_cap}")
        recomp_def = (vt_exact - g["primal_obj"]) / vt_exact
        check(f"48A {name} deficit_primal exact", abs(recomp_def - g["deficit_primal"]) < 1e-12,
              f"def={g['deficit_primal']:.6f}")
        check(f"48A {name} dual PSD floor", g["min_raw_dual_eig_global"] >= -1e-12,
              f"min_eig={g['min_raw_dual_eig_global']:.3e}")

    check("48A S29-A1.3 note present", "35.2437" in data["s29_a13_reconciliation"]["note"])
    w = data["d3_solver_wall"]["Cbar7^3"]
    check(
        "48A Cbar7^3 CSC & wall receipt",
        w["total_rows_svec"] == 482020
        and w["n_vars"] == 18959
        and w["total_nnz"] == 56355598
        and w["n_blocks"] == 20
        and w["max_block_dim"] == 220
        and w["cpu_indirect_probe"]["exit_code"] == 124
        and w["cpu_indirect_probe"]["iter_0_time_s"] > 0.0,
        f"m={w['total_rows_svec']} n={w['n_vars']} nnz={w['total_nnz']} exit={w['cpu_indirect_probe']['exit_code']}",
    )


def verify_48b() -> None:
    print("\n=== Verify 48B (Q_H^2 & (Q_H^+)^2 compression lab) ===")
    data = json.loads(M48B_JSON.read_text(encoding="utf-8"))
    check("48B status PASS", data.get("status") == "PASS" and data.get("verdict") == "ADVANCE_S5_QHP_RETENTION",
          f"{data.get('status')} / {data.get('verdict')}")
    check("48B AST zero viol", data["ast_check"]["violations"] == 0, f"nodes={data['ast_check']['nodes']}")

    vt7 = vt_cycle(7)
    vt_qh = (vt7 ** 3) / 7.0
    vt_qh2 = vt_qh ** 2
    def1 = (vt_qh - 4.0) / vt_qh

    fam = data["family"]
    check("48B Q_H/Q_H^+ degrees",
          fam["deg_qh"] == 26 and fam["non_qh"] == 22
          and fam["deg_qhp"] == 32 and fam["non_qhp"] == 16
          and fam["deg_qh"] + fam["non_qh"] == 48
          and fam["deg_qhp"] + fam["non_qhp"] == 48,
          f"Q_H={fam['deg_qh']}/{fam['non_qh']} Q_H^+={fam['deg_qhp']}/{fam['non_qhp']}")
    added = {tuple(e) for e in fam["added_edges"]}
    check("48B 6 added edges distinct non-zero",
          len(added) == 6 and (0, 0) not in added,
          str(sorted(added)))
    antipodal_ok = all(((-a) % 7, (-b) % 7) in added for a, b in added)
    check("48B 6 added edges antipodal mod 7", antipodal_ok)
    check("48B vt_qh & vt_qh2 exact",
          abs(fam["vt_qh"] - vt_qh) < 1e-12 and abs(fam["vt_qh2"] - vt_qh2) < 1e-12,
          f"vt={vt_qh:.9f} vt^2={vt_qh2:.9f}")
    check("48B deficit_1 exact", abs(fam["deficit_1"] - def1) < 1e-12, f"{def1:.9f}")

    c5 = data["qh5_ctrl"]
    check("48B Q_{H_5} control exact",
          c5["deg"] == 20 and c5["non"] == 4 and abs(c5["vt_lp"] - math.sqrt(5.0)) < 1e-12,
          f"vt_lp={c5['vt_lp']:.12f}")

    sp = {(r["name"], r["mode"]): r for r in data["single_power_b49"]}
    for nm in ("Q_H", "Q_H^+"):
        r = sp[(nm, "core")]
        check(f"48B 1-pow {nm} core brackets 4.0",
              r["lb"] <= 4.0 <= r["ub"] and (r["ub"] - r["lb"]) < 1e-3,
              f"[{r['lb']:.5f}, {r['ub']:.5f}]")
    check("48B 1-pow 6blk caveat present",
          sp[("Q_H", "6blk")]["ub"] < 4.0 and sp[("Q_H^+", "6blk")]["ub"] < 4.0,
          f"Q_H={sp[('Q_H', '6blk')]['ub']:.5f} Q_H^+={sp[('Q_H^+', '6blk')]['ub']:.5f}")

    def check_series(runs: list[dict], label: str, mode: str) -> dict[float, dict]:
        sub = sorted((r for r in runs if r["mode"] == mode), key=lambda r: r["k"])
        by_k = {r["k"]: r for r in sub}
        all_solved = all(r["status"] == "solved" for r in sub)
        check(f"48B {label} {mode} all solved", all_solved, f"n={len(sub)}")
        min_psd = min(r["min_y_psd_raw"] for r in sub)
        check(f"48B {label} {mode} dual PSD floor", min_psd >= -1e-12, f"min_y={min_psd:.3e}")
        mono = all(sub[i]["margin"] > sub[i + 1]["margin"] for i in range(len(sub) - 1))
        check(f"48B {label} {mode} margin strictly decreasing", mono)
        if mode == "cl":
            wd_ok = all(r["rig_ub_cl"] >= r["dual_ub_no_tcap"] - 1e-15 for r in sub)
            check(f"48B {label} cl weak-duality ordering", wd_ok)
        return by_k

    qh_core = check_series(data["qh2_runs"], "Q_H^2", "core")
    qh_cl = check_series(data["qh2_runs"], "Q_H^2", "cl")
    qhp_core = check_series(data["qhp2_runs"], "(Q_H^+)^2", "core")
    qhp_cl = check_series(data["qhp2_runs"], "(Q_H^+)^2", "cl")

    # Sanity: alpha(Q_H^2) = 21 => cl at k=21.0 must be feasible (margin >= 0, rig_ub_cl > 0)
    check("48B Q_H^2 cl k=21.0 sanity feasible",
          qh_cl[21.0]["margin"] > 0.0 and qh_cl[21.0]["rig_ub_cl"] > 0.0,
          f"mar={qh_cl[21.0]['margin']:.3e} rig={qh_cl[21.0]['rig_ub_cl']:.3e}")

    # Q_H^2 brackets [22.8, 23.5]
    check("48B Q_H^2 core bracket [22.8, 23.5]",
          qh_core[22.8]["margin"] > 0.0 and qh_core[23.5]["margin"] < 0.0,
          f"22.8:{qh_core[22.8]['margin']:+.3e} 23.5:{qh_core[23.5]['margin']:+.3e}")
    check("48B Q_H^2 cl bracket [22.8, 23.5] & RIG_UB<0",
          qh_cl[22.8]["margin"] > 0.0 and qh_cl[23.5]["margin"] < 0.0
          and qh_cl[23.5]["rig_ub_cl"] < 0.0 and qh_cl[24.0]["rig_ub_cl"] < 0.0,
          f"RIG(23.5)={qh_cl[23.5]['rig_ub_cl']:.3e} RIG(24.0)={qh_cl[24.0]['rig_ub_cl']:.3e}")

    # (Q_H^+)^2 breakthrough: [20.25, 20.5], RIG_UB(20.5) < 0 & RIG_UB(21.0) < 0 => alpha <= 20 < 21
    check("48B (Q_H^+)^2 core bracket [20.25, 20.5]",
          qhp_core[20.25]["margin"] > 0.0 and qhp_core[20.5]["margin"] < 0.0,
          f"20.25:{qhp_core[20.25]['margin']:+.3e} 20.5:{qhp_core[20.5]['margin']:+.3e}")
    check("48B (Q_H^+)^2 cl bracket [20.25, 20.5] & RIG_UB<0",
          qhp_cl[20.25]["margin"] > 0.0 and qhp_cl[20.5]["margin"] < 0.0
          and qhp_cl[20.5]["rig_ub_cl"] < 0.0 and qhp_cl[21.0]["rig_ub_cl"] < 0.0,
          f"RIG(20.5)={qhp_cl[20.5]['rig_ub_cl']:.3e} RIG(21.0)={qhp_cl[21.0]['rig_ub_cl']:.3e}")

    # Integer consequence: alpha((Q_H^+)^2) <= 20 < 21 = alpha(Q_H^2)
    alpha_ub_qhp2 = math.floor(20.5)
    check("48B strict alpha separation alpha((Q_H^+)^2) <= 20 < 21",
          alpha_ub_qhp2 == 20 and alpha_ub_qhp2 < 21 and qhp_cl[20.5]["rig_ub_cl"] < 0.0,
          f"ub={alpha_ub_qhp2} < 21")

    # Summary & r_{1->2} recomputation
    for key, lo, hi in (
        ("Q_H^2_core", 22.8, 23.5),
        ("Q_H^2_cl", 22.8, 23.5),
        ("(Q_H^+)^2_core", 20.25, 20.5),
        ("(Q_H^+)^2_cl", 20.25, 20.5),
    ):
        s = data["summary"][key]
        mid = 0.5 * (lo + hi)
        dmid = (vt_qh2 - mid) / vt_qh2
        r12 = dmid / def1
        check(f"48B summary {key} exact",
              s["bracket"] == [lo, hi]
              and abs(s["mid"] - mid) < 1e-12
              and abs(s["deficit_mid"] - dmid) < 1e-12
              and abs(s["r_1_to_2_mid"] - r12) < 1e-12,
              f"mid={mid} r12={r12:.6f}")

    check("48B (Q_H^+)^2 super-retention r_{1->2} > 1.0",
          data["summary"]["(Q_H^+)^2_cl"]["r_1_to_2_mid"] > 1.0
          and data["summary"]["(Q_H^+)^2_core"]["r_1_to_2_mid"] > 1.0,
          f"r12={data['summary']['(Q_H^+)^2_cl']['r_1_to_2_mid']:.6f}")
    check("48B rig_ub_neg_k_min exact",
          data["rig_ub_neg_k_min"]["Q_H^2_cl"] == 23.5
          and data["rig_ub_neg_k_min"]["(Q_H^+)^2_cl"] == 20.5)


def main() -> int:
    print("=== AST Zero-Matmul Scan (all Move 48 .py files incl. self) ===")
    n_files, n_nodes, viols = scan_ast_dir(ROOT)
    check("Move 48 AST zero-matmul", len(viols) == 0,
          f"{n_files} files, {n_nodes} nodes, {len(viols)} viol" + (f": {viols}" if viols else ""))
    verify_48a()
    verify_48b()
    print(f"\nSUMMARY: {PASSED}/{PASSED + FAILED} PASS, {FAILED} FAIL")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
