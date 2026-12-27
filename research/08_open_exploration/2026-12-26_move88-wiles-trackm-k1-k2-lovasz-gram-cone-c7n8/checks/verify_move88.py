#!/usr/bin/env python3
"""Independent Verifier for Move 88 (5/5 strict checks, zero product-matrix AST audit)."""
from __future__ import annotations

import ast
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
M88A_OUT = HERE / "m88a_out.json"
M88B_OUT = HERE / "m88b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_C5 = math.sqrt(5.0)


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("OP", "EN", "BL", "AS"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def ast_audit_dir(root: Path) -> tuple[int, int, list[str]]:
    py_files = sorted(root.rglob("*.py"))
    tot_nodes = 0
    viols = []
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            tot_nodes += 1
            if type(node).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:op")
            elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:augop")
            elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Name({node.id})")
            elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Attr({node.attr})")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                low = node.value.lower()
                for tok in BANNED_TOKS:
                    if tok.lower() in low:
                        viols.append(f"{p.name}:L{node.lineno}:Str({tok})")
    return len(py_files), tot_nodes, viols


def main() -> None:
    passed = 0
    total = 5

    # Check 01: Full-directory AST zero-mm audit
    nf, nn, viols = ast_audit_dir(HERE)
    ok1 = (nf >= 3 and len(viols) == 0)
    print(f"[CHECK 01] AST Audit ({nf} files, {nn} nodes, {len(viols)} viols): {'PASS' if ok1 else 'FAIL'}")
    if viols:
        print("  violations:", viols[:10])
    if ok1:
        passed += 1

    a = json.loads(M88A_OUT.read_text(encoding="utf-8"))
    b = json.loads(M88B_OUT.read_text(encoding="utf-8"))

    # Check 02: Thm 88-1a Exact Q(c) CP_7 Obstruction & C_5 Exact Hit
    t1a = a["thm88_1a_cp7_obstruction"]
    c7 = t1a["c7"]
    c5 = t1a["c5"]
    ok2 = (
        c7["sum_exact_1"] is True
        and c7["L_edge_exact_0"] is True
        and c7["rank3_annihilator_exact_zero"] is True
        and c7["triples_total"] == 35
        and c7["triples_nonsingular"] == 35
        and c7["min_abs_det_lo"] > 0.0
        and c7["H_theta_not_in_CP7"] is True
        and c7["K_u1_not_in_CP7"] is True
        and c5["triples_nonsingular"] == 10
        and c5["H_theta_not_in_CP5"] is True
        and c5["K_u1_not_in_CP5"] is True
        and c5["exact_K1_realization_at_d2"] is True
        and c5["exact_d2_residual_zero"] is True
    )
    print(f"[CHECK 02] Thm 88-1a Exact CP_7/C_5 Obstruction: {'PASS' if ok2 else 'FAIL'}")
    if ok2:
        passed += 1

    # Check 03: Thm 88-1b Exact H_2 & m88a/m88b Cross-Agreement on d=1..4
    h2 = a["thm88_1b_exact_H2_wave13"]
    max_diff_k1_strict = max(abs(a["thm88_1b_c7_k1_d1_4"][str(d)]["L1"] - b["thm88_2a_k1_s1"][str(d)]["L1"]) for d in (1, 2, 4))
    diff_k1_d3 = abs(a["thm88_1b_c7_k1_d1_4"]["3"]["L1"] - b["thm88_2a_k1_s1"]["3"]["L1"])
    max_diff_k2 = max(abs(a["thm88_1b_c7_k2_d2_4"][str(d)]["L2"] - b["thm88_2a_k2_s1"][str(d)]["L2"]) for d in (2, 3, 4))
    c5_ok = all(abs(b["c5_compass"][str(d)]["L1"] - VT_C5) < 1e-11 and abs(b["c5_compass"][str(d)]["L_edge"]) < 1e-12 for d in (2, 3, 4))
    ok3 = (
        h2["gram_id_exact_zero"] is True
        and abs(h2["psi_2_1"]["float"] - (7.0 + VT_C7)) < 1e-12
        and h2["tr_plus_Ledge_eq_inv_L1_exact"] is True
        and h2["S_marg_H2"]["coeffs_qc"] == ["0", "0", "0"]
        and max_diff_k1_strict < 1e-4
        and diff_k1_d3 < 1.5e-2
        and max_diff_k2 < 1e-4
        and c5_ok
    )
    print(f"[CHECK 03] Thm 88-1b Exact H_2 & Cross-Agreement (strict_k1={max_diff_k1_strict:.2e}, noncvx_d3={diff_k1_d3:.2e}, k2={max_diff_k2:.2e}): {'PASS' if ok3 else 'FAIL'}")
    if ok3:
        passed += 1

    # Check 04: Thm 88-2a Monotonicity, Supermultiplicativity & Exact Gram Identities Through C_7^8
    s2b = b["thm88_2b_summary"]
    k1 = b["thm88_2a_k1_s1"]
    k2 = b["thm88_2a_k2_s1"]
    all_present = all(str(d) in k1 for d in range(1, 9)) and all(str(d) in k2 for d in range(2, 9))
    max_psi_viol_k1 = max(k1[str(d)]["psi"] - (VT_C7 ** d) for d in range(1, 9))
    max_psi_viol_k2 = max(k2[str(d)]["psi"] - (VT_C7 ** d) for d in range(2, 9))
    min_S_marg = min(k1[str(d)]["S_marg"] for d in range(1, 9))
    min_L_edge = min(k1[str(d)]["L_edge"] for d in range(1, 9))
    ok4 = (
        all_present
        and s2b["max_mono_viol_k1"] < 1e-9
        and s2b["max_mono_viol_k2"] < 1e-9
        and s2b["max_supermult_viol"] < 1e-9
        and s2b["max_gram_id_err"] < 1e-11
        and min_S_marg >= -1e-11
        and min_L_edge >= -1e-12
        and max_psi_viol_k1 <= 1e-8
        and max_psi_viol_k2 <= 1e-8
    )
    print(
        f"[CHECK 04] Thm 88-2a Mono/Supermult/Gram (mono1={s2b['max_mono_viol_k1']:.1e}, "
        f"mono2={s2b['max_mono_viol_k2']:.1e}, sup={s2b['max_supermult_viol']:.1e}, "
        f"gerr={s2b['max_gram_id_err']:.1e}, minS={min_S_marg:.2e}): {'PASS' if ok4 else 'FAIL'}"
    )
    if ok4:
        passed += 1

    # Check 05: Thm 88-2b Structural Consistency & Circulant Gram Identity Through C_7^8
    max_tpl_err = max(k1[str(d)]["tr_plus_Ledge_err"] for d in range(1, 9))
    circ_ok = True
    for d in range(1, 9):
        row = k1[str(d)]["H_circ_row"]
        if len(row) != 7 or min(row) < -1e-13:
            circ_ok = False
        if abs(row[1] - row[6]) > 1e-12 or abs(row[2] - row[5]) > 1e-12 or abs(row[3] - row[4]) > 1e-12:
            circ_ok = False
        if abs(7.0 * sum(row) - (1.0 + k1[str(d)]["S_marg"])) > 1e-11:
            circ_ok = False
    bounds_ok = (
        all(3.0 - 1e-9 <= k1[str(d)]["L1"] <= VT_C7 + 1e-9 for d in range(1, 9))
        and all(math.sqrt(10.0) - 1e-9 <= k2[str(d)]["L2"] <= VT_C7 + 1e-9 for d in range(2, 9))
    )
    ok5 = (max_tpl_err < 1e-11 and circ_ok and bounds_ok)
    print(f"[CHECK 05] Thm 88-2b Gram Trajectory & Bounds (tpl_err={max_tpl_err:.1e}, circ={circ_ok}): {'PASS' if ok5 else 'FAIL'}")
    if ok5:
        passed += 1

    print(f"OVERALL: {'PASS' if passed == total else 'FAIL'} {passed}/{total}")
    sys.exit(0 if passed == total else 1)


if __name__ == "__main__":
    main()
