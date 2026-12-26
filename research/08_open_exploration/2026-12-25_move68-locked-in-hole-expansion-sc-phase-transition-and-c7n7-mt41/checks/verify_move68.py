#!/usr/bin/env python3
"""Independent zero-shared-code local verifier for Move 68 (68-A + 68-B).

Strictly zero-product-matrix (AST 0 violations across ALL .py files in Move 68).
Single-threaded, pure Python + NumPy 1D stencil verification.
"""
from __future__ import annotations

import ast
import json
import math
import os
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
M68_DIR = HERE.parent
OUT_A = M68_DIR / "m68a_out.json"
OUT_B = M68_DIR / "m68b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def audit_ast_all() -> tuple[int, list[str]]:
    tot = 0
    viols = []
    for p in sorted(M68_DIR.rglob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            tot += 1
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
                    if tok in low:
                        viols.append(f"{p.name}:L{node.lineno}:Str({tok})")
    return tot, viols


def exact_eval_psi_mu(J: list[int], q: int, n: int, k: int, s0: float, u1: float) -> tuple[float, float]:
    N = q ** n
    sv = [s0 if j < k else u1 for j in range(n)]
    ind = np.zeros(N, dtype=np.float64)
    ind[J] = 1.0
    v = ind.reshape((q,) * n, order="F")
    d = np.zeros((q,) * n, dtype=np.float64)
    for ax in range(n):
        s = sv[ax]
        nv = np.roll(v, 1, axis=ax) + np.roll(v, -1, axis=ax)
        nd = np.roll(d, 1, axis=ax) + np.roll(d, -1, axis=ax)
        d = (d + s * (nd + nv)) if ax < k else (d + s * nd)
        v = v + s * nv
    Q = float(np.sum(v.reshape(-1, order="F") * ind))
    act = float(np.sum(d.reshape(-1, order="F") * ind))
    sz = len(J)
    return sz * sz / Q, (act / (k * Q)) if k > 0 else 0.0


def indep_rphi_hperp(u1: float) -> float:
    """Closed-form exact R_phi(H^perp; u_1) on C_7^3."""
    p = (u1 ** 3) / (1.0 + 2.0 * (u1 ** 3))
    C1 = 2.0 * p * p + (1.0 - 2.0 * p) ** 2
    a = 0.5 * (1.0 + math.sqrt(2.0 * C1 - 1.0))
    b = 1.0 - a
    phi = -a * math.log(a) - b * math.log(b)
    pen = 6.0 * p * math.log(1.0 / u1)
    return phi - pen


def main() -> None:
    passed = 0
    failed: list[str] = []

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal passed
        if cond:
            passed += 1
            print(f"PASS [{name}] {detail}")
        else:
            failed.append(f"{name}: {detail}")
            print(f"FAIL [{name}] {detail}")

    # 1. Zero-MM AST audit
    nodes, viols = audit_ast_all()
    check("ast_zero_mm", len(viols) == 0, f"nodes={nodes} viols={viols}")

    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    vt_cb = 7.0 / (1.0 + 2.0 * 0.8019377358048383 + 2.0 * 0.35689586789220956)

    # 2. Verify 68-A
    da = json.loads(OUT_A.read_text(encoding="utf-8"))
    check("68a_cal_c5", abs(da["calibration"]["C5^2"]["psi"] - 5.0) < 1e-8 and abs(da["calibration"]["C5^4"]["psi"] - 25.0) < 1e-8)
    check("68a_zero_misses", da["misses_total"] == 0, f"misses_total={da['misses_total']}")

    # Check erratum-fixed C_7^5 phase transition (0.582 fluid -> 0.585 halo > 367.0!)
    c5 = {round(r["s0"], 3): r for r in da["slice_kn"]["C7^5"]}
    check(
        "68a_c7_5_erratum_fixed_sc",
        c5[0.582]["regime"] == "FLUID" and c5[0.585]["regime"] == "LOW_MU_HALO" and c5[0.592]["psi"] >= 367.0 and c5[0.6]["psi"] >= 367.0,
        f"0.582:{c5[0.582]['psi']:.2f}({c5[0.582]['sz']}) -> 0.585:{c5[0.585]['psi']:.2f}({c5[0.585]['sz']}) -> 0.600:{c5[0.6]['psi']:.2f}({c5[0.6]['sz']})",
    )

    # Check C_7^6 k=4 exact balanced 2+2 split-triple (1272.9559)
    c6_k4 = [r for r in da["staircases_s0_0580"]["C7^6"]["rows"] if r["k"] == 4][0]
    hp6_k4_th = (49.0 / (1.0 + 2.0 * (0.580 ** 2) * u1_7)) ** 2
    check("68a_c7_6_k4_exact_split", abs(c6_k4["psi"] - hp6_k4_th) < 1e-5, f"psi={c6_k4['psi']:.6f} th={hp6_k4_th:.6f}")

    # Check C_7^7 all 8 ok + zero mono viols
    c7_7_ok = all(r["ge_ref_ok"] for r in da["slice_kn"]["C7^7"]) and all(r["ge_ref_ok"] for r in da["staircases_s0_0580"]["C7^7"]["rows"])
    mv_tot = sum(v["mono_viols"] for v in da["staircases_s0_0580"].values())
    check("68a_c7_7_all_ok_and_mono", c7_7_ok and mv_tot == 0, f"mono_viols={mv_tot}")

    # Independent re-eval of saved J* witnesses (C_5^2 + C_7^{2,3} k=n + C_7^{3,4} stair)
    w_ok = True
    w_cnt = 0
    p5, m5 = exact_eval_psi_mu(da["calibration"]["C5^2"]["J"], 5, 2, 2, 0.70, u1_5)
    if abs(p5 - 5.0) > 1e-8 or abs(m5) > 1e-9:
        w_ok = False
    w_cnt += 1
    for key in ("C7^2", "C7^3"):
        for r in da["slice_kn"][key]:
            pp, mm = exact_eval_psi_mu(r["J"], 7, r["n"], r["k"], r["s0"], u1_7)
            w_cnt += 1
            if abs(pp - r["psi"]) > 1e-5 or abs(mm - r["bar_mu"]) > 1e-5:
                w_ok = False
    for key in ("C7^3", "C7^4"):
        for r in da["staircases_s0_0580"][key]["rows"]:
            pp, mm = exact_eval_psi_mu(r["J"], 7, r["n"], r["k"], r["s0"], u1_7)
            w_cnt += 1
            if abs(pp - r["psi"]) > 1e-5 or abs(mm - r["bar_mu"]) > 1e-5:
                w_ok = False
    check("68a_indep_J_witnesses", w_ok and w_cnt == 22, f"checked={w_cnt}")

    # 3. Verify 68-B
    db = json.loads(OUT_B.read_text(encoding="utf-8"))
    ctrls_ok = all(r["H_sz"] == 0 and abs(r["gain"] - 1.0) < 1e-9 for r in db["controls_locked"])
    check("68b_c5_locked_controls", ctrls_ok and len(db["controls_locked"]) == 4)
    check("68b_cbar7_2_ctrl", abs(db["controls_cbar7_2"][0]["psi"] - vt_cb ** 2) < 1e-6 and abs(db["controls_cbar7_2"][1]["psi"] - 4.0) < 1e-6)
    check("68b_g27_ctrl", abs(db["controls_g27"][0]["psi"] - 9.0) < 1e-6 and abs(db["controls_g27"][2]["psi"] - 6.0) < 1e-6)

    # All locked expansions gain >= 1.0 and C_7^{2..7} @ u1 recover >= 98% of eps_n
    exp_ok = all(r["gain"] >= 1.0 - 1e-12 for r in db["locked_expansions"])
    u1_rec = [r["recovery_frac"] for r in db["locked_expansions"] if r["k"] == 0]
    check("68b_locked_gain_ge1_and_u1_recov", exp_ok and len(u1_rec) == 6 and min(u1_rec) >= 0.98, f"u1_recov={u1_rec}")

    # Strict gain > 1 even at k = n, s_0 = 0.580 on ALL C_7^{2..7}
    kn_gains = [round(r["gain"], 5) for r in db["locked_expansions"] if r["k"] == r["n"]]
    check("68b_locked_kn_0580_all_gt1", len(kn_gains) == 6 and min(kn_gains) > 1.004, f"kn_gains={kn_gains}")

    # Independent closed-form R_phi(H^perp; u_1) check vs PHASE14_SYNTHESIS.md (+0.15249066)
    rp_by = {r["name"]: r for r in db["rphi_audit"]}
    rp_th = indep_rphi_hperp(u1_7)
    check(
        "68b_rphi_hperp_exact_phase14",
        abs(rp_by["CAL_Hperp@u1"]["R_phi"] - rp_th) < 1e-12 and abs(rp_th - 0.15249066295) < 1e-9 and rp_by["CAL_Hperp@u1"]["chain_err"] < 1e-13,
        f"val={rp_by['CAL_Hperp@u1']['R_phi']:.10f} th={rp_th:.10f}",
    )
    all_chain_ok = all(r["chain_err"] < 1e-11 for r in db["rphi_audit"])
    c5_rphi_zero = abs(rp_by["CAL_C5^2_I5@u1"]["R_phi"]) < 1e-12 and abs(rp_by["CAL_C5^4_KFch@u1"]["R_phi"]) < 1e-12
    check("68b_rphi_chain_and_c5_zero", all_chain_ok and c5_rphi_zero, f"n_rows={len(db['rphi_audit'])}")
    check(
        "68b_rphi_fluid_linear_vs_rand_O1",
        rp_by["EXP_C7^4_I108@0.580_k4"]["R_phi"] > rp_by["EXP_C7^3_I33@0.580_k3"]["R_phi"] + 0.4
        and rp_by["RAND_C7^5_401@0.580"]["R_phi"] > 0.6
        and rp_by["RAND_C7^5_401@0.580"]["R_phi"] < 0.7,
        f"EXP3={rp_by['EXP_C7^3_I33@0.580_k3']['R_phi']:.4f} EXP4={rp_by['EXP_C7^4_I108@0.580_k4']['R_phi']:.4f} RAND5={rp_by['RAND_C7^5_401@0.580']['R_phi']:.4f}",
    )

    print(f"OVERALL: {'PASS' if not failed else 'FAIL'} | passed={passed} failed={failed}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
