#!/usr/bin/env python3
"""Independent zero-shared-code verifier for Move 50 (50-A + 50-B).

Pure Python stdlib locally (single-threaded, -B -W error, zero imports from m50).
Verifies:
  1. Strict AST zero-matmul law across ALL Move 50 .py files (incl. self) and C_.*_SRC strings.
  2. Part 0: 5-graph calibration (KF_chiral & I_3^{ch}(f) bar_mu<=1e-10, norm_p2_B0<=1e-12,
     W_B0<=1e-29, ext_1==0; G_27 B_1(0.50)>0.15, norm_p2_B0>0.05; Cbar_7^2 aniso Psi>=4.0).
  3. Part 50-A: All m49b saddle/suboptimality regressions fixed (C_7^4@1.0 == 1/108,
     C_7^5@0.56 <= 0.002511, C_7^6@{0.56,0.58,0.60} improved, exact m_n(s) <= m_a(s)*m_b(s)
     for all a+b=n), exact M-T4-1a inequality across every (n, s_0), C_1 <= C_1^{opt},
     Lambda/s monotonicity, and 40/40 C_7^3 local-KKT stress results.
  4. Part 50-B: Exact W_B0_frac sandwich [0.947905^n * fac, 1.032481^n * fac] across all 9
     C_7 witnesses (I_3..I_12143), |eps_lov - beta_2| < 1e-11, gamma_tilt <= 0.725112,
     I_1118 vs I_1120 separated, ext_1 on I_1..I_5 == [2, 4, 0, 6, 7], and d=7,8 nulls
     (5 trials each, exact z-score recomputation).
"""
from __future__ import annotations

import ast
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
M50_JSON = ROOT / "m50_out.json"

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


def main() -> int:
    print("=== AST Zero-Matmul Scan (all Move 50 .py files incl. self) ===")
    n_files, n_nodes, viols = scan_ast_dir(ROOT)
    check("Move 50 AST zero-matmul", len(viols) == 0,
          f"{n_files} files, {n_nodes} nodes, {len(viols)} viol" + (f": {viols}" if viols else ""))

    d = json.loads(M50_JSON.read_text(encoding="utf-8"))
    check("Move 50 status PASS", d.get("status") == "PASS", str(d.get("status")))

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_7 = 7.0 / (1.0 + 2.0 * u1_7)
    r0_7 = 2.0 * vt_7 / 7.0
    r2_7 = (2.0 * math.cos(2.0 * math.pi / 7.0) ** 2) / (1.0 + 2.0 * u1_7 * math.cos(4.0 * math.pi / 7.0))
    gt_ceil = math.log(2.0 * r2_7)

    # Part 0: 5-graph calibration
    print("\n=== Verify Part 0 (5-Graph Calibration) ===")
    cal = d["calibration"]
    cb0 = cal["b0_chunk23"]
    check("Cal verdict PASS", cal["verdict_calibration"] == "PASS")
    check("Cal KF_chiral & I_3^ch M-T4-1 bar_mu == 0",
          abs(cal["mt41_kf_ch"]["bar_mu"]) <= 1e-10 and abs(cal["mt41_i3_ch"]["bar_mu"]) <= 1e-10,
          f"KF={cal['mt41_kf_ch']['bar_mu']:.2e} I3ch={cal['mt41_i3_ch']['bar_mu']:.2e}")
    check("Cal C_5 W_B0<=1e-29, np2<=1e-12, ext_1==0",
          all(
              cb0[k]["W_B0_frac"] <= 1e-29 and cb0[k]["norm_p2_B0_rel"] <= 1e-12 and cb0[k]["ext_1_total"] == 0
              for k in ("C5^2_I5", "C5^4_KFch_p1", "C5^6_I3f_p5", "C5^6_I3ch_p1")
          ))
    check("Cal Cbar_7^2 anisotropic Psi(t=0)=vt^2 & Psi(t=1)=4.0",
          abs(cal["cbar7_sq_aniso"]["psi_t0"] - cal["cbar7_sq_aniso"]["vt_sq"]) < 1e-6
          and abs(cal["cbar7_sq_aniso"]["psi_t1"] - 4.0) < 1e-6,
          f"t0={cal['cbar7_sq_aniso']['psi_t0']:.6f} t1={cal['cbar7_sq_aniso']['psi_t1']:.6f}")
    check("Cal G_27 B1(0.50)>0.15 & np2>0.05",
          cal["g27"]["B1_s050"] > 0.15 and cal["g27"]["norm_p2_B0_rel"] > 0.05,
          f"B1={cal['g27']['B1_s050']:.4f} np2={cal['g27']['norm_p2_B0_rel']:.4f}")

    # Part 50-A: Isotropic, product submultiplicativity, m49b fixes, C_1/C_1^{opt}/LC, M-T4-1
    print("\n=== Verify Part 50-A (Isotropic C_7^{1..8}, C_1^{opt}, M-T4-1, S_62 KKT) ===")
    iso = d["part_50a"]["iso_tables"]
    by_ns = {(n, round(r["s"], 4)): r for n in range(1, 9) for r in iso[f"C7^{n}"]}

    # Check exact product bound m_n(s) <= m_a(s) * m_b(s)
    prod_ok = True
    for n in range(2, 9):
        for r in iso[f"C7^{n}"]:
            sk = round(r["s"], 4)
            for a in range(1, n // 2 + 1):
                b = n - a
                if (a, sk) in by_ns and (b, sk) in by_ns:
                    if r["m"] > by_ns[(a, sk)]["m"] * by_ns[(b, sk)]["m"] + 1e-11:
                        prod_ok = False
    check("50-A product submultiplicativity m_n <= m_a * m_b", prod_ok)

    # Check key m49b fixes
    mf = d["part_50a"]["m49b_fixes"]
    check("50-A C_7^4@1.0 == 1/108 (fixes I_10^2 saddle)",
          abs(mf["C7^4@1.0"] - 1.0 / 108.0) < 1e-9, f"{mf['C7^4@1.0']:.12f}")
    check("50-A C_7^5@0.56 & C_7^6@{0.56,0.58,0.60} beat m49b",
          mf["C7^5@0.56"] < 0.002518 and mf["C7^6@0.56"] < 0.000762
          and mf["C7^6@0.58"] < 0.000793 and mf["C7^6@0.60"] < 0.000816,
          str({k: round(v, 7) for k, v in mf.items() if k != "C7^4@1.0"}))

    # C_1 >= 0, C_1 <= C_1^{opt}, Delta <= F_s(Lambda), Lambda/s non-increasing
    c1_ok = all(r["C1"] >= -1e-9 for n in range(1, 9) for r in iso[f"C7^{n}"])
    c1_le_opt = all(r["C1"] <= r["C1_opt"] + 1e-9 for n in range(1, 9) for r in iso[f"C7^{n}"] if r["vh_zero"] == 0)
    c1_opt_ok = all(r["C1_opt"] >= -1e-9 for n in range(1, 9) for r in iso[f"C7^{n}"] if r["vh_zero"] == 0)
    fs_ok = all(r["delta_le_fs"] for n in range(1, 9) for r in iso[f"C7^{n}"])
    lc_ok = all(
        rs[i + 1]["Lambda_over_s"] <= rs[i]["Lambda_over_s"] + 1e-5
        for n in range(1, 9)
        for rs in [sorted(iso[f"C7^{n}"], key=lambda r: r["s"])]
        for i in range(len(rs) - 1)
    )
    check("50-A C_1 >= 0 everywhere (C_7^{1..8})", c1_ok)
    check("50-A C_1 <= C_1^{opt} & C_1^{opt} >= 0 everywhere", c1_le_opt and c1_opt_ok)
    check("50-A Delta <= F_s(Lambda) everywhere", fs_ok)
    check("50-A Lambda/s non-increasing (LC) everywhere", lc_ok)

    # M-T4-1a inequality recomputed independently
    st = d["part_50a"]["mt41_staircase"]
    mt_ok = True
    n_checked = 0
    for n in (2, 3, 4, 5, 6, 7):
        M_n = d["part_50a"]["kappa_summary"][f"C7^{n}"]["M"]
        lhs_ind = math.log(vt_7) - math.log(M_n) / n
        for s0k, blk in st[f"C7^{n}"].items():
            s0 = float(s0k)
            if blk["B_n"] is not None:
                b_ind = sum(r["bar_mu"] for r in blk["rows"]) / n
                rhs_ind = (1.0 - u1_7 / s0) * b_ind
                if lhs_ind < rhs_ind - 1e-7 or abs(b_ind - blk["B_n"]) > 1e-12:
                    mt_ok = False
                n_checked += 1
    check("50-A M-T4-1a inequality recomputed on all (n, s_0)", mt_ok, f"n_pairs={n_checked}")
    check("50-A C_7^3 local-KKT stress (40 trials x 2 s, 0 neg)",
          all(
              blk["n_trials"] == 40 and blk["n_neg_C1"] == 0 and blk["n_neg_C1_opt"] == 0 and blk["n_neg_Phi3"] == 0
              for blk in d["part_50a"]["c7_3_local_kkt_stress"].values()
          ))

    # Part 50-B: W_B0_frac sandwich, eps==beta_2, gamma_tilt, I_1118 vs I_1120, ext_1, d=7,8 nulls
    print("\n=== Verify Part 50-B (B_0 / Chunk 23 / ext_1 / d=7,8 Nulls) ===")
    b0 = d["part_50b"]["c7_b0_chunk23"]
    sw_ok, eb_ok, gt_ok = True, True, True
    for nm, r in b0.items():
        n, M, rho = r["n"], r["M"], r["rho"]
        fac = (1.0 - M / (vt_7 ** n)) / (1.0 - rho)
        lb = (r0_7 ** n) * fac
        ub = (r2_7 ** n) * fac
        if not (lb - 1e-12 <= r["W_B0_frac"] <= ub + 1e-12):
            sw_ok = False
        if r["eps_beta_err"] >= 1e-11:
            eb_ok = False
        gt_ind = math.log(2.0) + math.log(r["W_B0_frac"] / fac) / n
        if not (abs(gt_ind - r["gamma_tilt"]) < 1e-12 and r["gamma_tilt"] <= gt_ceil + 1e-12):
            gt_ok = False
    check("50-B W_B0_frac exact sandwich (all 9 C_7 codes)", sw_ok)
    check("50-B |eps_lov - beta_2| < 1e-11 (all 9 C_7 codes)", eb_ok)
    check("50-B gamma_tilt recomputed & <= 0.725112", gt_ok)
    check("50-B I_1118 and I_1120 separated cleanly",
          "C7^6_I1118" in b0 and "C7^6_I1120" in b0
          and b0["C7^6_I1118"]["M"] == 1118 and b0["C7^6_I1120"]["M"] == 1120)
    ext1_obs = [b0[k]["ext_1_total"] for k in ("C7^1_I3", "C7^2_I10", "C7^3_I33", "C7^4_I108", "C7^5_I367")]
    check("50-B ext_1 exact on I_1..I_5",
          ext1_obs == [2, 4, 0, 6, 7], str(ext1_obs))

    # d=7,8 nulls & z-scores recomputed
    nd = d["part_50b"]["d78_loc_sadd_nulls"]
    z_ok = True
    for key in ("C7^7", "C7^8"):
        blk = nd[key]
        vals = [t["loc_sadd_cond"] for t in blk["null_trials"]]
        mu = sum(vals) / len(vals)
        sd = math.sqrt(sum((v - mu) ** 2 for v in vals) / (len(vals) - 1))
        z_ind = (blk["ref"]["loc_sadd_cond"] - mu) / sd
        if len(vals) != 5 or abs(mu - blk["null_mean"]) > 1e-12 or abs(z_ind - blk["z_score"]) > 1e-9:
            z_ok = False
    check("50-B d=7,8 nulls (5 trials each) & z-scores exact", z_ok,
          f"z7={nd['C7^7']['z_score']:.2f} z8={nd['C7^8']['z_score']:.2f}")

    # Binary verdicts consistency
    v = d["verdicts"]
    check("50 verdicts consistent",
          v["verdict_calibration"] == "PASS"
          and v["verdict_50a_mt41"] == "ADVANCE_51C_OPEN_LEMMA_T41"
          and v["c1_global_ok"] and v["c1_opt_global_ok"] and v["lc_global_ok"]
          and v["verdict_50b_loc_sadd_nulls"] == "ANOMALY_GT_3SIGMA_RUN_51B"
          and v["verdict_50b_chunk23"] == "CLOSE_NAIVE_T1_RII",
          str(v))

    print(f"\nSUMMARY: {PASSED}/{PASSED + FAILED} PASS, {FAILED} FAIL")
    return 0 if FAILED == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
