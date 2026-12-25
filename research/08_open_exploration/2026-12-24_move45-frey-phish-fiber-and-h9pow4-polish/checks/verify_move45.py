#!/usr/bin/env python3
r"""Independent zero-shared-code, zero-matmul verifier for Move 45 (M45-A/B/C).
Runs single-threaded locally with `python3 -B -W error`.
"""
from __future__ import annotations

import ast
import json
import math
import os
import re
import subprocess
from itertools import product
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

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
    check("AST zero-matmul (all Move 45 .py + C_*_SRC)", len(viols) == 0,
          f"{len(py_files)} files / {tot} nodes / {len(viols)} viol")


def indep_fiber_milp(q: int, d: int, k: int, ak: int) -> tuple[float, int]:
    ds = d - k
    pts = list(product(range(q), repeat=ds))
    N = len(pts)
    rr, cc, vv, ub = [], [], [], []
    for rc, shift in enumerate(pts):
        for bits in product((0, 1), repeat=ds):
            v = tuple((shift[j] + bits[j]) % q for j in range(ds))
            idx = 0
            for x in v: idx = idx * q + x
            rr.append(rc); cc.append(idx); vv.append(1.0)
        ub.append(float(ak))
    A = csc_matrix((vv, (rr, cc)), shape=(len(pts), N))
    c = -np.ones(N)
    lp = linprog(c, A_ub=A, b_ub=np.array(ub), bounds=(0.0, float(ak)), method="highs")
    mp = milp(c, integrality=np.ones(N), bounds=Bounds(0.0, float(ak)),
              constraints=LinearConstraint(A, -np.inf, np.array(ub)))
    assert lp.success and mp.success
    return -float(lp.fun), int(round(-float(mp.fun)))


def verify_m45a() -> None:
    d = json.loads((HERE / "m45a_legendre_free_energy_out.json").read_text())
    c5_2 = max(abs(c["best"]["psi"]) for c in d["controls_c5"]["n_2"]["curve"])
    c5_4 = max(abs(c["best"]["psi"]) for c in d["controls_c5"]["n_4"]["curve"])
    check("M45-A C_5^2/4 exact |psi| <= 1e-12", c5_2 <= 1e-12 and c5_4 <= 1e-12, f"C5_2={c5_2:.2e}, C5_4={c5_4:.2e}")

    for n in (1, 2, 3, 4, 5):
        rec = d["c7"][f"n_{n}"]
        ce_exp = math.log(VT_C7 / (rec["alpha_n"] ** (1.0 / n)))
        check(f"M45-A C_7^{n} code_eta exact & psi<=beta*code_eta",
              abs(rec["code_eta"] - ce_exp) < 1e-12
              and all(c["best"]["psi"] <= c["beta"] * ce_exp + 1e-9 for c in rec["curve"]),
              f"code_eta={ce_exp:.5f}, beta_c={rec['beta_c']}")

    fks = {tuple(x["pair"]): x["max_viol"] for x in d["fekete_checks"]}
    check("M45-A Fekete (1,1)->2 and (1,2)->3 exact (<=1e-9)",
          fks[(1, 1)] <= 1e-9 and fks[(1, 2)] <= 1e-9,
          f"(1,1)={fks[(1,1)]:.2e}, (1,2)={fks[(1,2)]:.2e}")
    # Direct recomputation of n=1 beta=0.2 (u_I3)
    b0 = d["c7"]["n_1"]["curve"][0]
    check("M45-A C_7^1 beta=0.2 u_I3 exact", abs(b0["best"]["psi"] - 0.2 * math.log(VT_C7 / 3.0)) < 1e-12)


def verify_m45b() -> None:
    d = json.loads((HERE / "m45b_fiber_milp_d4_d5_out.json").read_text())["cases"]
    for key, q, d_dim, k, ak in [
        ("C5_4_S2", 5, 4, 2, 5),
        ("C7_2_S1", 7, 2, 1, 3),
        ("C7_3_S1", 7, 3, 1, 3),
        ("C7_4_S2", 7, 4, 2, 10),
    ]:
        lp_v, mp_v = indep_fiber_milp(q, d_dim, k, ak)
        rec = d[key]
        check(f"M45-B {key} indep LP/MILP match",
              abs(rec["lp_val"] - lp_v) < 1e-8 and rec["incumbent_lb"] == mp_v and rec["optimal"] is True and rec["max_clq_viol"] <= 0,
              f"LP={lp_v:.4f}, MILP={mp_v}")
    check("M45-B C_7^5 S_2 exact MILP=427 (> vt^5)",
          d["C7_5_S2"]["optimal"] is True and d["C7_5_S2"]["incumbent_lb"] == 427 and d["C7_5_S2"]["max_clq_viol"] <= 0
          and d["C7_5_S2"]["beats_vt_d"] is False)
    check("M45-B C_7^4 S_1 valid bracket [119, 122]",
          d["C7_4_S1"]["incumbent_lb"] == 119 and abs(d["C7_4_S1"]["dual_ub"] - 122.0) < 1e-6 and d["C7_4_S1"]["max_clq_viol"] <= 0)


def verify_m45c() -> None:
    d = json.loads((HERE / "m45c_h9pow4_b4_e2_and_z4star_out.json").read_text())
    z4 = d["z4star_baseline"]
    check("M45-C B_4 ortho_err < 1e-12 (20 blks, max 160)",
          d["n_blocks"] == 20 and d["max_blk"] == 160 and d["max_ortho_err"] < 1e-12,
          f"ortho={d['max_ortho_err']:.2e}")
    check("M45-C Z_4^* baseline matches Move 35A (<=119.99, max_Ebar<=1e-10)",
          z4["max_ebar"] <= 1e-10 and z4["ub_rig"] <= 119.99 and z4["w1_min_eig"] >= -1e-7,
          f"ub_rig={z4['ub_rig']:.6f}, max_Ebar={z4['max_ebar']:.2e}")
    for key in ("h9_4_odd_f1_e2", "h9_4_z4star_plus_oddf1_e2"):
        r = d["runs"][key]
        ub_chk = r["max_diag"] + max(0.0, -r["min_eig_jacobi"])
        check(f"M45-C {key} certified ub_rig exact & < vt(H_9)",
              abs(r["ub_rig"] - ub_chk) < 1e-9 and r["max_odd_F1_coeff"] <= 1e-12 and r["root_rig"] < VT_H9,
              f"ub_rig={r['ub_rig']:.6f}, rt={r['root_rig']:.8f}, 4*gap={r['k_times_gap_rig']:.6f}")
    r_z4 = d["runs"]["h9_4_z4star_plus_oddf1_e2"]
    check("M45-C NEW RECORD beats Move 35A (119.988748) & k=3 (0.014306)",
          r_z4["ub_rig"] < 119.988748 and r_z4["k_times_gap_rig"] > 0.014306,
          f"{r_z4['ub_rig']:.6f} < 119.988748, 4*gap={r_z4['k_times_gap_rig']:.6f}")
    diff = subprocess.check_output(["git", "diff", "--stat", "ShannonC7/"], cwd=REPO, text=True).strip()
    check("ShannonC7/ untouched (empty git diff)", diff == "")


def main() -> None:
    print("=== Independent Zero-Matmul Verifier: Move 45 ===")
    ast_audit_dir()
    verify_m45a()
    verify_m45b()
    verify_m45c()
    print(f"=== SUMMARY: {PASS} PASS, {FAIL} FAIL ===")
    raise SystemExit(0 if FAIL == 0 else 1)


if __name__ == "__main__":
    main()
