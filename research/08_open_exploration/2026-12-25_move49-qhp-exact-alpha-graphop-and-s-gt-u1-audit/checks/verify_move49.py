#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 49 (49A + 49B).

Pure Python stdlib locally (single-threaded, -B -W error, zero imports from m49a/m49b).
Verifies:
  1. Strict AST zero-matmul law across ALL Move 49 .py files (incl. self) and C_.*_SRC strings.
  2. Move 49A (m49a_out.json): independent Q_H/Q_H^+ rebuild, exact 0-edge checks on saved
     witnesses W_qhp2 (17v), W_qhp_c7sq (43v), lifted C_7^5 (301v), and W_qh3 (84v);
     [17, 20] bracket, controls, graphop bucket sums, C_5 period tags, and 8 Q_26 lines.
  3. Move 49B (m49b_out.json): C_5 even-power m=5^{-n/2}, G_27 & C_7^{1..4} Danskin integrals,
     C_1 >= 0 across all certified rows, Delta <= F_s(Lambda) everywhere, random-set immunity,
     I_3686/I_12143 detachment receipts, T1-2 exact mu_W, MC-vs-exact U^3, and CLOSE_T1_2_WY_U3.
"""
from __future__ import annotations

import ast
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
M49A_JSON = ROOT / "m49a_out.json"
M49B_JSON = ROOT / "m49b_out.json"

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


def build_qh_sets() -> tuple[set[tuple[int, int]], set[tuple[int, int]]]:
    def strong3(u, v):
        return u != v and all(((u[k] - v[k]) % 7) in (0, 1, 6) for k in range(3))

    def cbar3(u, v):
        return u != v and all(((u[k] - v[k]) % 7) not in (1, 6) for k in range(3))

    S_q = {
        (a, b) for a in range(7) for b in range(7)
        if (a, b) != (0, 0) and any(strong3((0, 0, 0), (t, (a + 2 * t) % 7, (b + 3 * t) % 7)) for t in range(7))
    }
    S_qp_non = {
        (a, b) for a in range(7) for b in range(7)
        if (a, b) != (0, 0) and cbar3((0, 0, 0), (a, (2 * b) % 7, (2 * a + b) % 7))
    }
    S_qp = {(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in S_qp_non}
    return S_q, S_qp


def vt_cycle(q: int) -> float:
    return q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))


def verify_49a() -> None:
    print("\n=== Verify 49A (S4 exact alpha((Q_H^+)^2), Q_H^+ x C_7^2, Q_H^3, graphop) ===")
    d = json.loads(M49A_JSON.read_text(encoding="utf-8"))
    check("49A status PASS", d.get("status") == "PASS", str(d.get("status")))
    check("49A AST zero viol", d["ast_check"]["violations"] == 0, f"nodes={d['ast_check']['nodes']}")

    S_q, S_qp = build_qh_sets()
    S_add = S_qp - S_q
    fam = d["family"]
    check("49A Q_H/Q_H^+ degrees & S_add",
          len(S_q) == 26 and len(S_qp) == 32 and len(S_add) == 6
          and fam["deg_qh"] == 26 and fam["deg_qhp"] == 32
          and {tuple(e) for e in fam["added_edges"]} == S_add)
    check("49A IS counts exact",
          fam["cnt_qh"] == {"0": 1, "1": 49, "2": 539, "3": 1372, "4": 735, "5": 0}
          and fam["cnt_qhp"] == {"0": 1, "1": 49, "2": 392, "3": 637, "4": 294, "5": 0})
    check("49A 147 8-cliques in Q_H^+", fam["max_clique_hist_qhp"].get("8") == 147,
          str(fam["max_clique_hist_qhp"]))

    ctrl = d["controls"]
    check("49A controls (C5^2=5, Q_H^2=21, C7^2 MILP=10)",
          ctrl["C5^2_ils"] == 5 and ctrl["Q_H^2_ils"] == 21 and ctrl["C7^2_milp"]["alpha"] == 10,
          str(ctrl))

    # Independent 0-edge checks on ALL saved witnesses
    S_qp_cl = S_qp | {(0, 0)}
    S_q_cl = S_q | {(0, 0)}

    # W_qhp2 (4D in (Q_H^+)^2)
    w2 = [tuple(p) for p in d["qhp_sq_exact"]["witness_4d"]]
    ed2 = 0
    for i in range(len(w2)):
        a1, b1, a2, b2 = w2[i]
        for j in range(i + 1, len(w2)):
            c1, d1, c2, d2 = w2[j]
            if (((a1 - c1) % 7, (b1 - d1) % 7) in S_qp_cl) and (((a2 - c2) % 7, (b2 - d2) % 7) in S_qp_cl):
                ed2 += 1
    check("49A W_qhp2 distinct & 0 edges in (Q_H^+)^2",
          len(w2) == d["qhp_sq_exact"]["lb"] and len(set(w2)) == len(w2) and ed2 == 0,
          f"|W|={len(w2)} edges={ed2}")
    check("49A (Q_H^+)^2 bracket [17, 20] & no M48B conflict",
          17 <= d["qhp_sq_exact"]["lb"] <= d["qhp_sq_exact"]["ub"] <= 20
          and not d["qhp_sq_exact"]["contradicts_m48b"],
          f"[{d['qhp_sq_exact']['lb']}, {d['qhp_sq_exact']['ub']}]")

    # W_qhp_c7sq (4D in Q_H^+ x C_7^2) + explicit 7x lift in C_7^5
    wqc = [tuple(p) for p in d["qhp_x_c7sq"]["witness_4d"]]
    ed_qc = 0
    for i in range(len(wqc)):
        a1, b1, c0, c1 = wqc[i]
        for j in range(i + 1, len(wqc)):
            a2, b2, d0, d1 = wqc[j]
            ok_q = ((a1 - a2) % 7, (b1 - b2) % 7) in S_qp_cl
            ok_c = (((c0 - d0) % 7) in (0, 1, 6)) and (((c1 - d1) % 7) in (0, 1, 6))
            if ok_q and ok_c:
                ed_qc += 1
    check("49A W_qhp_c7sq distinct & 0 edges in Q_H^+ x C_7^2",
          len(wqc) == d["qhp_x_c7sq"]["alpha_lb"] and len(set(wqc)) == len(wqc) and ed_qc == 0,
          f"|W|={len(wqc)} edges={ed_qc}")

    lift = [(t, (a + 2 * t) % 7, (b + 3 * t) % 7, c0, c1) for (a, b, c0, c1) in wqc for t in range(7)]
    ed_lift = 0
    for i in range(len(lift)):
        p = lift[i]
        for j in range(i + 1, len(lift)):
            q_pt = lift[j]
            if all(((p[k] - q_pt[k]) % 7) in (0, 1, 6) for k in range(5)):
                ed_lift += 1
    check("49A C_7^5 explicit lift distinct & 0 edges",
          len(lift) == 7 * len(wqc) == d["qhp_x_c7sq"]["lift_c7_5"] and len(set(lift)) == len(lift) and ed_lift == 0,
          f"lift={len(lift)} edges={ed_lift}")

    # W_qh3 (6D in Q_H^3)
    w3 = [tuple(p) for p in d["qh3"]["witness_6d"]]
    ed3 = 0
    for i in range(len(w3)):
        p = w3[i]
        for j in range(i + 1, len(w3)):
            q_pt = w3[j]
            if (
                (((p[0] - q_pt[0]) % 7, (p[1] - q_pt[1]) % 7) in S_q_cl)
                and (((p[2] - q_pt[2]) % 7, (p[3] - q_pt[3]) % 7) in S_q_cl)
                and (((p[4] - q_pt[4]) % 7, (p[5] - q_pt[5]) % 7) in S_q_cl)
            ):
                ed3 += 1
    check("49A W_qh3 distinct & 0 edges in Q_H^3",
          len(w3) == d["qh3"]["alpha_lb"] and len(set(w3)) == len(w3) and ed3 == 0,
          f"|W|={len(w3)} edges={ed3}")

    # Graphop census checks
    cens = {r["name"]: r for r in d["graphop_census"]}
    all_sum_ok = True
    all_ed0 = True
    for nm, r in cens.items():
        if r["edges"] != 0:
            all_ed0 = False
        if sum(r["local_counts_4"]) != r["local_total_pairs"] or abs(sum(r["local_fracs_4"]) - 1.0) > 1e-12:
            all_sum_ok = False
        if sum(r["global_counts_4"]) != r["global_total_pairs"] or abs(sum(r["global_fracs_4"]) - 1.0) > 1e-12:
            all_sum_ok = False
    check("49A graphop all 0-edge & bucket sums == 1.0", all_ed0 and all_sum_ok, f"n={len(cens)}")
    check("49A C_5 control periods exact (5 and 1)",
          cens["C5^6_I3f_p5"]["periods"] == 5 and cens["C5^6_I3ch_p1"]["periods"] == 1)
    check("49A 8 Q_26 lines swept on I_1120",
          len(d["q26_lines"]) == 8 and len(d["q26_lines_d6_sweep"]) == 8)

    s_seq = [cens[k]["local_sadd_cond"] for k in ("C7^3_I33", "C7^5_I367", "C7^6_I1120", "C7^7_I3686", "C7^8_I12143")]
    check("49A I_12143 local S_add cond < unif 6/22",
          s_seq[-1] < 6.0 / 22.0 and s_seq[-1] < s_seq[0],
          f"seq={[round(x, 4) for x in s_seq]} vs unif=0.2727")
    check("49A 3 null families recorded (d=3,5,6)",
          [x["d"] for x in d["graphop_nulls"]] == [3, 5, 6]
          and all(x["n_trials"] == 5 for x in d["graphop_nulls"]))


def danskin_recomp(rows: list[dict], u1: float, vt: float) -> float:
    pts = sorted(rows, key=lambda r: r["s"])
    xs = [u1] + [r["s"] for r in pts]
    ys = [pts[0]["Lambda"]] + [r["Lambda"] for r in pts]
    integ = sum(0.5 * (ys[i] + ys[i + 1]) * math.log(xs[i + 1] / xs[i]) for i in range(len(xs) - 1) if xs[i + 1] > xs[i])
    return math.log(vt) - integ


def verify_49b() -> None:
    print("\n=== Verify 49B (s > u_1 C_1/SP/Danskin & T1-2 W(y)/U^3) ===")
    d = json.loads(M49B_JSON.read_text(encoding="utf-8"))
    check("49B status PASS", d.get("status") == "PASS", str(d.get("status")))
    check("49B AST zero viol", d["ast_check"]["violations"] == 0, f"nodes={d['ast_check']['nodes']}")

    sg = d["s_gt_u1"]
    vt7 = vt_cycle(7)
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    # C_5 even-power controls
    for nm, n in (("C5^2", 2), ("C5^4_KFch", 4), ("C5^6_I3ch", 6)):
        rows = sg["C5"][nm]
        m_exp = 5.0 ** (-n / 2.0)
        ok = (
            abs(rows[0]["m"] - m_exp) < 1e-8
            and all(abs(r["Delta"]) < 1e-8 for r in rows)
            and min(r["C1"] for r in rows) >= -1e-9
        )
        check(f"49B {nm} m=5^{{-{n//2}}}, Delta=0, C1>=0", ok, f"m0={rows[0]['m']:.9f}")

    # G_27 control + Danskin
    g_rows = sg["G27"]
    dan_g = danskin_recomp(g_rows, 0.2, 9.0)
    check("49B G_27 C1>=0 & Danskin~ln(6)",
          min(r["C1"] for r in g_rows) >= -1e-9 and abs(dan_g - math.log(6.0)) < 0.02,
          f"min_C1={min(r['C1'] for r in g_rows):+.3e} exp={math.exp(dan_g):.4f} vs 6")

    # C_7^{1..6}: C_1 >= 0, Delta <= F_s(Lambda) everywhere
    all_c1_ok = True
    all_fs_ok = True
    min_c1_all = 1e9
    for n in range(1, 7):
        rows = sg["C7"][f"C7^{n}"]
        mn = min(r["C1"] for r in rows)
        if mn < min_c1_all:
            min_c1_all = mn
        if mn < -1e-9:
            all_c1_ok = False
        if not all(r["delta_le_fs"] for r in rows):
            all_fs_ok = False
    check("49B C_7^{1..6} C_1 >= 0 everywhere", all_c1_ok and d["c1_verdict"] == "C1_GE_0_SURVIVES_S_GT_U1",
          f"min_C1={min_c1_all:+.3e} verdict={d['c1_verdict']}")
    check("49B C_7^{1..6} Delta <= F_s(Lambda) everywhere", all_fs_ok)

    # C_7^{1..4} Danskin integrals recomputed
    for n, alpha_ref in ((1, 3), (2, 10), (3, 33), (4, 108)):
        pred = danskin_recomp(sg["C7"][f"C7^{n}"], u1_7, vt7)
        ref = math.log(alpha_ref) / float(n)
        check(f"49B C_7^{n} Danskin integral",
              abs(pred - ref) < 0.02,
              f"pred={math.exp(pred):.4f} vs {alpha_ref**(1/n):.4f} (err={abs(pred - ref):.4e})")

    # High-d detachment
    hd = sg["high_d_detachment"]
    check("49B I_3686 & I_12143 detachment receipts",
          hd["I3686_d7"]["M"] == 3686 and hd["I12143_d8"]["M"] == 12143
          and u1_7 < hd["I3686_d7"]["s_c_code_opt"] <= 1.0
          and u1_7 < hd["I12143_d8"]["s_c_code_opt"] <= 1.0,
          f"s_c7={hd['I3686_d7']['s_c_code_opt']:.4f} s_c8={hd['I12143_d8']['s_c_code_opt']:.4f}")

    # Random-set immunity
    imm_ok = True
    for r in sg["random_set_immunity"]:
        base = (1.0 + 2.0 * r["s"]) * vt7 / 7.0
        if not (base > 1.0 and abs(r["base_factor"] - base) < 1e-12 and abs(r["blowup_n100"] - base ** 100) / (base ** 100) < 1e-9):
            imm_ok = False
    check("49B random-set immunity blowup > 1 at s > u_1", imm_ok)

    # T1-2 diagnostic
    t12 = d["t1_2_diagnostic"]
    by_nm = {r["name"]: r for r in t12["rows"]}
    mu_ok = True
    for nm, r in by_nm.items():
        if r["M"] > 0:
            mu_ex = 1.0 - ((2.0 / float(r["q"])) ** r["n"]) * float(r["M"])
            if abs(r["mu_W_exact"] - mu_ex) > 1e-12:
                mu_ok = False
    check("49B T1-2 exact mu_W == 1 - (2/q)^n |I|", mu_ok, f"n={len(by_nm)}")

    mc_ok = True
    max_mc_err = 0.0
    for nm, r in by_nm.items():
        if r["u3_exact_norm"] is not None:
            err = abs(r["u3_mc_norm"] - r["u3_exact_norm"])
            max_mc_err = max(max_mc_err, err)
            if err > 0.02:
                mc_ok = False
    check("49B T1-2 MC-vs-exact U^3 agreement", mc_ok, f"max_err={max_mc_err:.4f}")

    c5_b0_max = max(by_nm[k]["W_B0_frac"] for k in ("C5^2_I5", "C5^4_KFch", "C5^6_I3f_p5", "C5^6_I3ch_p1"))
    p_b0_max = max(by_nm["P4_u1_min"]["W_B0_frac"], by_nm["P5_u1_min"]["W_B0_frac"])
    check("49B T1-2 C_5 & P_4/P_5 W_B0_frac == 0", c5_b0_max < 1e-25 and p_b0_max < 1e-9,
          f"C5_max={c5_b0_max:.2e} P_max={p_b0_max:.2e}")
    check("49B T1-2 verdict CLOSE_T1_2_WY_U3",
          t12["verdict"] == "CLOSE_T1_2_WY_U3"
          and t12["u3_c7_hi_max"] < t12["u3_c5_i3ch_p1"],
          f"c7_hi={t12['u3_c7_hi_max']:.4f} < c5_i3ch={t12['u3_c5_i3ch_p1']:.4f}")


def main() -> int:
    print("=== AST Zero-Matmul Scan (all Move 49 .py files incl. self) ===")
    n_files, n_nodes, viols = scan_ast_dir(ROOT)
    check("Move 49 AST zero-matmul", len(viols) == 0,
          f"{n_files} files, {n_nodes} nodes, {len(viols)} viol" + (f": {viols}" if viols else ""))
    verify_49a()
    verify_49b()
    print(f"\nSUMMARY: {PASSED}/{PASSED + FAILED} PASS, {FAILED} FAIL")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
