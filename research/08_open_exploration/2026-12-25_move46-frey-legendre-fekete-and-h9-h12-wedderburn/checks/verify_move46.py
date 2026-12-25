#!/usr/bin/env python3
r"""Independent zero-shared-code, zero-matmul verifier for Move 46 (M46-A/B/C).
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
VT_C7 = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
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
            if isinstance(n, ast.MatMult): viols.append(f"{p.name}:MatMult@{n.lineno}")
            elif isinstance(n, ast.Name) and n.id in BANNED_IDS: viols.append(f"{p.name}:Name({n.id})@{n.lineno}")
            elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS: viols.append(f"{p.name}:Attr({n.attr})@{n.lineno}")
            elif isinstance(n, ast.Assign):
                for tg in n.targets:
                    if isinstance(tg, ast.Name) and re.match(r"C_.*_SRC$", tg.id) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                        low = n.value.value.lower()
                        for tok in BANNED_C_TOKS:
                            if tok in low: viols.append(f"{p.name}:{tg.id}:{tok}@{n.lineno}")
    check("AST zero-matmul (all Move 46 .py + C_*_SRC)", len(viols) == 0,
          f"{len(py_files)} files / {tot} nodes / {len(viols)} viol")


def verify_m46a() -> None:
    d = json.loads((HERE / "m46a_legendre_fekete_d6_out.json").read_text())
    c5_2 = d["controls_c5"]["n_2"]["max_abs_psi"]
    c5_4 = d["controls_c5"]["n_4"]["max_abs_psi"]
    check("M46-A C_5^2/4 exact |psi| <= 1e-12", c5_2 <= 1e-12 and c5_4 <= 1e-12, f"C5_2={c5_2:.2e}, C5_4={c5_4:.2e}")
    check("M46-A ALL 9 Fekete pairs n<=6 max_viol <= 1e-12",
          len(d["fekete_checks"]) == 9 and d["fekete_max_viol"] <= 1e-12,
          f"max_viol={d['fekete_max_viol']:.2e}")
    for n in (1, 2, 3, 4, 5, 6):
        rec = d["c7"][f"n_{n}"]
        ce_exp = math.log(VT_C7 / (rec["alpha_n"] ** (1.0 / n)))
        check(f"M46-A C_7^{n} code_eta exact & psi<=beta*code_eta",
              abs(rec["code_eta"] - ce_exp) < 1e-12
              and all(c["best"]["psi"] <= c["beta"] * ce_exp + 1e-9 for c in rec["curve"]),
              f"code_eta={ce_exp:.5f}, max_ent={rec['max_entangled_gain']:.5f}")
    # Direct H_3^{ox 2} check at n=6, beta=40
    h3x2_psi = d["c7"]["n_6"]["curve"][-1]["best"]["psi"]
    h3_exact = (2.0 / 3.0) * math.log(7.0) - math.log(VT_C7)
    check("M46-A C_7^6 beta=40 locks onto H_3 x H_3", abs(h3x2_psi - h3_exact) < 1e-6,
          f"psi={h3x2_psi:.8f} vs {h3_exact:.8f}")


def verify_m46b() -> None:
    d = json.loads((HERE / "m46b_h12_s3_wedderburn_schrijver_out.json").read_text())
    check("M46-B H_12 vt/vt' match Move 26A",
          abs(d["vt_h12"] - 3.31472348) < 1e-6 and abs(d["vtp_h12"] - 3.31093041) < 1e-6,
          f"vt={d['vt_h12']:.8f}, vtp={d['vtp_h12']:.8f}")
    check("M46-B H_12 H_0[diag+E] > 0 (analytic M_k(1/k)>=J applies!)", d["min_h0_e"] > 0.0,
          f"min_H0_E={d['min_h0_e']:.6f}")
    k2 = d["k_2"]; k3 = d["k_3"]
    check("M46-B S_2 dims=[78,66] & sum f*b=144 & ortho<1e-12",
          k2["block_dims"] == [78, 66] and sum(k2["block_dims"]) == 144 and k2["max_ortho_err"] < 1e-12)
    check("M46-B S_3 dims=[364,572,220] & sum f*b=1728 & ortho<1e-12",
          k3["block_dims"] == [364, 572, 220] and (364 + 2 * 572 + 220) == 1728 and k3["max_ortho_err"] < 1e-12)
    for tag, rk in (("k_2", k2), ("k_3", k3)):
        ub_chk = rk["max_diag"] + max(0.0, -rk["min_eig_jacobi"])
        check(f"M46-B H_12^{rk['k']} ub_rig formula exact",
              abs(rk["ub_rig"] - ub_chk) < 1e-9 and rk["max_F_coeff"] <= 1e-12,
              f"ub_rig={rk['ub_rig']:.6f}, rt={rk['root_rig']:.8f}, k*gap={rk['k_times_gap_rig']:.6f}")
    check("M46-B H_12^2 strictly < vt(H_12)", k2["root_rig"] < d["vt_h12"], f"{k2['root_rig']:.8f} < {d['vt_h12']:.8f}")


def verify_m46c() -> None:
    d = json.loads((HERE / "m46c_h9pow4_all_f1_schrijver_out.json").read_text())
    check("M46-C B_4 20 blks max 160 ortho<1e-12 & Z_4^* Ebar<=1e-10",
          d["n_blocks"] == 20 and d["max_blk"] == 160 and d["max_ortho_err"] < 1e-12 and d["z4star_max_ebar"] <= 1e-10,
          f"ortho={d['max_ortho_err']:.2e}, Z4_eb={d['z4star_max_ebar']:.2e}")
    check("M46-C exact orbit counts (odd=966, even=134, total=1100)",
          d["n_odd_F1"] == 966 and d["n_even_F1"] == 134 and d["n_total_F1"] == 1100)
    ub_chk = d["max_diag"] + max(0.0, -d["min_eig_jacobi"]) + (6560) * max(0.0, d["max_f1_val"])
    check("M46-C ub_rig exact & rt_rig < vt(H_9)",
          abs(d["ub_rig"] - ub_chk) < 1e-9 and d["root_rig"] < VT_H9,
          f"ub_rig={d['ub_rig']:.6f}, rt={d['root_rig']:.8f}, 4*gap={d['k_times_gap_rig']:.6f}")
    diff = subprocess.check_output(["git", "diff", "--stat", "ShannonC7/"], cwd=REPO, text=True).strip()
    check("ShannonC7/ untouched (empty git diff)", diff == "")


def main() -> None:
    print("=== Independent Zero-Matmul Verifier: Move 46 ===")
    ast_audit_dir()
    verify_m46a()
    verify_m46b()
    verify_m46c()
    print(f"=== SUMMARY: {PASS} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
