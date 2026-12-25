#!/usr/bin/env python3
r"""Independent zero-shared-code, zero-matmul verifier for Move 44 (M44-A/B/C).
Runs single-threaded locally with `python3 -B -W error`.
"""
from __future__ import annotations

import ast
import json
import math
import os
import re
import subprocess
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

HERE = Path(__file__).resolve().parent.parent
REPO = HERE.parent.parent.parent
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
VT_H9 = 3.3135386222446943

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")

PASS = 0
FAIL = 0


def check(name: str, ok: bool, detail: str = "") -> None:
    global PASS, FAIL
    if ok:
        PASS += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))


def ast_audit_dir() -> None:
    py_files = sorted(HERE.glob("*.py")) + sorted((HERE / "checks").glob("*.py"))
    tot = 0; viols = []
    for p in py_files:
        t = ast.parse(p.read_text())
        tot += sum(1 for _ in ast.walk(t))
        for n in ast.walk(t):
            if isinstance(n, ast.MatMult):
                viols.append(f"{p.name}:MatMult@{n.lineno}")
            elif isinstance(n, ast.Name) and n.id in BANNED_IDS:
                viols.append(f"{p.name}:Name({n.id})@{n.lineno}")
            elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS:
                viols.append(f"{p.name}:Attr({n.attr})@{n.lineno}")
            elif isinstance(n, ast.Assign):
                for tg in n.targets:
                    if isinstance(tg, ast.Name) and re.match(r"C_.*_SRC$", tg.id) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low:
                                viols.append(f"{p.name}:{tg.id}:{tok}@{n.lineno}")
    check("AST zero-matmul (all Move 44 .py + C_*_SRC)", len(viols) == 0,
          f"{len(py_files)} files / {tot} nodes / {len(viols)} viol")


def indep_trie(text: str, name: str, depth: int) -> list[tuple[int, ...]]:
    m = re.search(rf"def {re.escape(name)}\s*:\s*Trie7\s+{depth}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, name
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = [0]
    def rd():
        t = toks[pos[0]]; pos[0] += 1
        if t == "(":
            v = rd(); assert toks[pos[0]] == ")"; pos[0] += 1; return v
        if t == ".empty": return None
        if t == ".leaf": return "L"
        if t == ".node": return [rd() for _ in range(7)]
        raise ValueError(t)
    pts = []
    def walk(nd, pre):
        if nd is None: return
        if nd == "L": pts.append(pre); return
        for i, ch in enumerate(nd): walk(ch, pre + (i,))
    walk(rd(), ())
    return pts


def indep_fiber(words: list[tuple[int, ...]], q: int, a1: int) -> tuple[int, int, int, int, float]:
    d = len(words[0]); u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    # Verify independence
    edges = 0
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            if all(((words[i][c] - words[j][c]) % q) in (0, 1, q - 1) for c in range(d)):
                edges += 1
    S: dict[tuple[int, ...], int] = {}
    for w in words:
        k = w[1:]; S[k] = S.get(k, 0) + 1
    viol = 0; ea2 = 0; ea3 = 0
    pts = list(S.keys())
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if all(((pts[i][c] - pts[j][c]) % q) in (0, 1, q - 1) for c in range(d - 1)):
                si, sj = S[pts[i]], S[pts[j]]
                if si + sj > a1: viol += 1
                if si >= 2 and sj >= 2: ea2 += 1
                if (si == a1 and sj >= 1) or (sj == a1 and si >= 1): ea3 += 1
    r1_vals = []
    for x, sx in S.items():
        if sx != 1: continue
        tot = 0.0
        for y, sy in S.items():
            kv = 1.0
            for c in range(d - 1):
                df = (x[c] - y[c]) % q
                if df == 0: continue
                elif df == 1 or df == q - 1: kv *= u1
                else: kv = 0.0; break
            tot += kv * sy
        r1_vals.append(tot)
    return edges, max(S.values()), viol, ea2 + ea3, sum(r1_vals) / len(r1_vals)


def verify_m44a() -> None:
    d = json.loads((HERE / "m44a_phi_shannon_and_flat_rader_out.json").read_text())
    ng = d["part1_phi_r2_nogo"]
    check("M44-A Phi_R2 No-Go all eta*n>=1 killed", ng["all_eta_n_ge_1_killed"] is True)
    for n, eta in ((100, 0.01), (200, 0.005), (200, 0.01), (500, 0.01)):
        row = [r for r in ng["rows"] if r["n"] == n and r["eta"] == eta][0]
        # Independent formula check
        ln_a2 = math.log(math.exp(eta * n) - 1.0) - n * LN_VT7 - math.log1p(-VT_C7 ** (-n))
        h2_exp = -ln_a2 / n
        check(f"M44-A No-Go (n={n}, eta={eta})", abs(row["H2_div_n"] - h2_exp) < 1e-6 and row["H2_div_n"] < LN_VT7,
              f"H2/n={row['H2_div_n']:.6f} < {LN_VT7:.6f}")

    c5 = d["part2_phi_sh"]["controls_c5"]
    check("M44-A Phi_Sh C_5^2/4 exact delta==0", c5["n_2"]["delta"] < 1e-12 and c5["n_4"]["delta"] < 1e-12)
    c7_1 = {c["eta"]: c["best"]["delta"] for c in d["part2_phi_sh"]["c7"]["n_1"]["curve"] if c["best"]}
    c7_3 = {c["eta"]: c["best"]["delta"] for c in d["part2_phi_sh"]["c7"]["n_3"]["curve"] if c["best"]}
    c7_5 = {c["eta"]: c["best"]["delta"] for c in d["part2_phi_sh"]["c7"]["n_5"]["curve"] if c["best"]}
    check("M44-A Phi_Sh C_7^1 eta=0.01 matches anchor (~0.1683)", abs(c7_1[0.01] - 0.16833) < 1e-3, f"val={c7_1[0.01]:.6f}")
    check("M44-A Phi_Sh C_7^3 eta=0 matches H_3 (~0.09801)", abs(c7_3[0.0] - 0.0980115) < 1e-4, f"val={c7_3[0.0]:.6f}")
    check("M44-A Phi_Sh C_7^5 eta=0.02 hits 0.0 (I_367)", abs(c7_5[0.02]) < 1e-4, f"val={c7_5[0.02]:.6f}")

    fl_c5 = d["part3_phi_flat"]["controls_c5"]
    check("M44-A Phi_flat C_5^2/4 exact l2*vt^n==1",
          abs(fl_c5["n_2"]["l2_times_vt_n"] - 1.0) < 1e-6 and abs(fl_c5["n_4"]["l2_times_vt_n"] - 1.0) < 1e-6)
    fl_5 = {c["eta"]: c["best"]["gap_vs_lnvt"] for c in d["part3_phi_flat"]["c7"]["n_5"]["curve"] if c["best"]}
    check("M44-A Phi_flat C_7^5 eta=0>0 and eta=0.02~-0.02", fl_5[0.0] > 0.0 and -0.021 <= fl_5[0.02] <= -0.019,
          f"eta=0:{fl_5[0.0]:.5f}, eta=0.02:{fl_5[0.02]:.5f}")


def verify_m44b() -> None:
    d = json.loads((HERE / "m44b_fiber_multiplicity_obstruction_out.json").read_text())
    p1 = d["part1_anatomy"]
    I5 = [(a, (2 * a) % 5) for a in range(5)]
    KF_ch = [(a,(2*a)%5,(b+(a*a+a*a*a))%5,(2*(b+(a*a+a*a*a)))%5) for a in range(5) for b in range(5)]
    I3f = [(a,(2*a)%5,(b+a*a)%5,(2*(b+a*a))%5,(c+a*b+b*b)%5,(2*(c+a*b+b*b))%5) for a in range(5) for b in range(5) for c in range(5)]
    for nm, ws in [("C5_I5", I5), ("C5_4_KF_chiral", KF_ch), ("C5_6_I3f", I3f)]:
        e, ms, vl, ea, r1 = indep_fiber(ws, 5, 2)
        check(f"M44-B {nm} maxS=1 r1=sqrt(5)", e == 0 and ms == 1 and vl == 0 and ea == 0 and abs(r1 - math.sqrt(5.0)) < 1e-12,
              f"r1={r1:.6f}")

    sp = (REPO / "ShannonC7/SmallPowers.lean").read_text()
    I10 = [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
    I33 = indep_trie(sp, "c7Pow3Trie", 3)
    I108 = indep_trie(sp, "c7Pow4Trie", 4)
    for nm, ws in [("I_10", I10), ("I_33", I33), ("I_108", I108)]:
        e, ms, vl, ea, _ = indep_fiber(ws, 7, 3)
        check(f"M44-B {nm} fiber indep/sum/A2/A3", e == 0 and ms <= 3 and vl == 0 and ea == 0 and p1[nm]["tot_viol_sum"] == 0,
              f"maxS={ms}")
    check("M44-B I_1109 maxS=3 r_3=1.0", p1["I_1109"]["max_S"] == 3 and abs(p1["I_1109"]["local_ratio_mean"]["3"] - 1.0) < 1e-12)
    check("M44-B I_12143 (12144 rows) indep & max_S2=6 e_A6=0",
          p1["I_12143"]["M"] == 12144 and p1["I_12143"]["n_edges"] == 0 and p1["I_12143"]["tot_viol_sum"] == 0
          and p1["I_12143"]["k2_fiber"]["max_S2"] == 6 and p1["I_12143"]["k2_fiber"]["e_A_ge_thr"] == 0)

    p2 = d["part2_lp_ceilings"]
    check("M44-B LP/MILP C_7^2=10.5/10 & C_7^3=36.75/35",
          abs(p2["C7_2"]["lp"]["val"] - 10.5) < 1e-9 and abs(p2["C7_2"]["milp"]["val"] - 10.0) < 1e-9
          and abs(p2["C7_3"]["lp"]["val"] - 36.75) < 1e-9 and abs(p2["C7_3"]["milp"]["val"] - 35.0) < 1e-9)


def verify_m44c() -> None:
    d = json.loads((HERE / "m44c_h9pow4_b4_wedderburn_oddf1_out.json").read_text())
    r2 = d["runs"]["h9_2_odd_f1_full"]
    r3 = d["runs"]["h9_3_odd_f1_full"]
    r4 = d["runs"]["h9_4_odd_f1_full"]
    check("M44-C B_2/B_3/B_4 ortho_err < 1e-12 & B_4 20 blks max 160",
          r2["max_ortho_err"] < 1e-12 and r3["max_ortho_err"] < 1e-12 and r4["max_ortho_err"] < 1e-12
          and r4["n_blocks"] == 20 and r4["max_blk"] == 160,
          f"B4_ortho={r4['max_ortho_err']:.2e}")
    check("M44-C H_9^2 certified < vt(H_9)",
          abs(r2["ub_rig"] - (r2["max_diag"] + max(0.0, -r2["min_eig_jacobi"]))) < 1e-10 and r2["root_rig"] < VT_H9,
          f"rt={r2['root_rig']:.8f}, k*gap={r2['k_times_gap_rig']:.6f}")
    check("M44-C H_9^3 certified < vt(H_9)",
          abs(r3["ub_rig"] - (r3["max_diag"] + max(0.0, -r3["min_eig_jacobi"]))) < 1e-10 and r3["root_rig"] < VT_H9,
          f"rt={r3['root_rig']:.8f}, k*gap={r3['k_times_gap_rig']:.6f}")
    tp = HERE / "m44c_h9pow4_tight_out.json"
    if tp.exists():
        rt4 = json.loads(tp.read_text())["runs"]["h9_4_odd_f1_full_tight"]
        check("M44-C H_9^4 tight ub_rig formula exact",
              abs(rt4["ub_rig"] - (rt4["max_diag"] + max(0.0, -rt4["min_eig_jacobi"]))) < 1e-9,
              f"raw={rt4['raw_lam']:.6f}, min_eig={rt4['min_eig_jacobi']:.2e}, ub_rig={rt4['ub_rig']:.6f}, rt_rig={rt4['root_rig']:.8f}")
    else:
        check("M44-C H_9^4 ub_rig formula exact",
              abs(r4["ub_rig"] - (r4["max_diag"] + max(0.0, -r4["min_eig_jacobi"]))) < 1e-9,
              f"ub_rig={r4['ub_rig']:.6f}")
    diff = subprocess.check_output(["git", "diff", "--stat", "ShannonC7/"], cwd=REPO, text=True).strip()
    check("ShannonC7/ untouched (empty git diff)", diff == "")


def main() -> None:
    print("=== Independent Zero-Matmul Verifier: Move 44 ===")
    ast_audit_dir()
    verify_m44a()
    verify_m44b()
    verify_m44c()
    print(f"=== SUMMARY: {PASS} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
