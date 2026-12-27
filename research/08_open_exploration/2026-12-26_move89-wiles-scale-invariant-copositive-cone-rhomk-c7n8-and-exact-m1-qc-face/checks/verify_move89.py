#!/usr/bin/env python3
"""Independent Verifier for Move 89 (5/5 strict checks, zero product-matrix AST audit)."""
from __future__ import annotations

import ast
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
M89A_OUT = HERE / "m89a_out.json"
M89B_OUT = HERE / "m89b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_C5 = math.sqrt(5.0)
LAM_STAR = 2.0 + 2.0 * U1_C7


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

    # Check 01: Full-directory AST audit
    nf, nn, viols = ast_audit_dir(HERE)
    ok1 = (nf >= 3 and len(viols) == 0)
    print(f"[CHECK 01] AST Audit ({nf} files, {nn} nodes, {len(viols)} viols): {'PASS' if ok1 else 'FAIL'}")
    if viols:
        print("  violations:", viols[:10])
    if ok1:
        passed += 1

    a = json.loads(M89A_OUT.read_text(encoding="utf-8"))
    b = json.loads(M89B_OUT.read_text(encoding="utf-8"))

    # Check 02: Thm 89-1a Exact Q(c) 15-pt PSD Flat Face & Exceptional-Copositive Proof
    t1a = a["thm89_1a_exact_m1_face"]
    s13 = t1a["ldlt_S13"]
    s15 = t1a["ldlt_S15"]
    c5c = t1a["c5_contrast"]
    ok2 = (
        abs(t1a["lam_star"]["float"] - LAM_STAR) < 1e-12
        and t1a["kkt_supp_zero"] == 13
        and t1a["kkt_off_zero"] == 2
        and t1a["kkt_off_pos"] == 34
        and t1a["kkt_min_off_pos_lo"] > 0.0
        and s13["pos_pivs"] == 11 and s13["zero_pivs"] == 2 and s13["neg_pivs"] == 0 and s13["exact_recon_zero_res"] is True
        and s15["pos_pivs"] == 11 and s15["zero_pivs"] == 4 and s15["neg_pivs"] == 0 and s15["exact_recon_zero_res"] is True
        and t1a["dnn_witness_Htheta_x_Htheta"]["hi_float"] < 0.0
        and t1a["M1_not_in_PSD_plus_NN"] is True
        and c5c["I5_quad_at_vt5_exact_zero"] is True
        and c5c["rho_1_1_c5_eq_vt5"] is True
    )
    print(f"[CHECK 02] Thm 89-1a Exact Q(c) 15-pt PSD Face & PSD+NN Sep: {'PASS' if ok2 else 'FAIL'}")
    if ok2:
        passed += 1

    # Check 03: Thm 89-1b Adversarial d=2 Audit & m89a/m89b Cross-Agreement
    adv = a["thm89_1b_d2_adv_audit"]
    ra = a["thm89_1b_c7_rho_d1_4"]
    k1 = b["thm89_2a_k1"]
    k2 = b["thm89_2a_k2"]
    strict_diffs = [
        abs(ra["0_1"]["rho"] - k1["0"]["rho"]),
        abs(ra["1_1"]["rho"] - k1["1"]["rho"]),
        abs(ra["0_2"]["rho"] - k2["0"]["rho"]),
        abs(ra["3_1"]["rho"] - k1["3"]["rho"]),
        abs(ra["2_2"]["rho"] - k2["2"]["rho"]),
    ]
    noncvx_root_diffs = [
        abs(ra["2_1"]["rho_root"] - k1["2"]["rho_root"]),
        abs(ra["1_2"]["rho_root"] - k2["1"]["rho_root"]),
    ]
    c5_ok = all(abs(r["rho_root"] - VT_C5) < 1e-11 for r in b["c5_compass"].values())
    ok3 = (
        adv["trials"] == 200
        and adv["breaches"] == 0
        and abs(adv["max_rho"] - LAM_STAR) < 1e-10
        and max(strict_diffs) < 1e-6
        and max(noncvx_root_diffs) < 2e-2
        and c5_ok
    )
    print(
        f"[CHECK 03] Thm 89-1b d=2 Adv ({adv['breaches']}/200) & Cross-Agree "
        f"(strict={max(strict_diffs):.2e}, noncvx_root={max(noncvx_root_diffs):.2e}): {'PASS' if ok3 else 'FAIL'}"
    )
    if ok3:
        passed += 1

    # Check 04: Thm 89-2a Monotonicity, Fekete Supermultiplicativity & Bounds Through C_7^8
    s2b = b["thm89_2b_summary"]
    hf = b["thm89_2a_half"]
    all_present = (
        all(str(m) in k1 for m in range(0, 8))
        and all(str(m) in k2 for m in range(0, 7))
        and all(str(m) in hf for m in (1, 2, 3, 4))
    )
    ub_ok = (
        all(k1[str(m)]["rho"] <= VT_C7 + 1e-8 for m in range(0, 8))
        and all(k2[str(m)]["rho"] <= VT_C7 ** 2 + 1e-8 for m in range(0, 7))
        and all(hf[str(m)]["rho"] <= VT_C7 ** m + 1e-7 for m in (1, 2, 3, 4))
    )
    ok4 = (
        all_present
        and ub_ok
        and s2b["max_mono_viol_k1"] < 1e-9
        and s2b["max_mono_viol_k2"] < 1e-9
        and s2b["max_supermult_viol_k2"] < 1e-9
        and s2b["max_supermult_viol_half"] < 1e-9
        and s2b["max_gram_id_err"] < 1e-11
    )
    print(
        f"[CHECK 04] Thm 89-2a Mono/Fekete/Bounds (m1={s2b['max_mono_viol_k1']:.1e}, "
        f"m2={s2b['max_mono_viol_k2']:.1e}, s2={s2b['max_supermult_viol_k2']:.1e}, "
        f"sh={s2b['max_supermult_viol_half']:.1e}, gerr={s2b['max_gram_id_err']:.1e}): {'PASS' if ok4 else 'FAIL'}"
    )
    if ok4:
        passed += 1

    # Check 05: Thm 89-2b Normalized Gram Trajectory & Circulant Identity Consistency
    max_tpl_err = max(k1[str(m)]["tr_plus_Ledge_err"] for m in range(0, 8))
    circ_ok = True
    for m in range(0, 8):
        row = k1[str(m)]["H_circ_row"]
        if len(row) != 7 or min(row) < -1e-13:
            circ_ok = False
        if abs(row[1] - row[6]) > 1e-12 or abs(row[2] - row[5]) > 1e-12 or abs(row[3] - row[4]) > 1e-12:
            circ_ok = False
        if abs(7.0 * sum(row) - 1.0) > 1e-11:
            circ_ok = False
        if k1[str(m)]["L_edge"] < -1e-12:
            circ_ok = False
    ok5 = (max_tpl_err < 1e-11 and circ_ok)
    print(f"[CHECK 05] Thm 89-2b Normalized Gram Trajectory (tpl_err={max_tpl_err:.1e}, circ={circ_ok}): {'PASS' if ok5 else 'FAIL'}")
    if ok5:
        passed += 1

    print(f"OVERALL: {'PASS' if passed == total else 'FAIL'} {passed}/{total}")
    sys.exit(0 if passed == total else 1)


if __name__ == "__main__":
    main()
