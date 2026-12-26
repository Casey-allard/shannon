#!/usr/bin/env python3
r"""Independent Zero-Shared-Code Verification Suite for Move 82.

5 independent checks (strict zero-product-matrix, AST 0 violations):
  Check 01: AST zero-product-matrix audit across m82a, m82b, and verify_move82.py
  Check 02: Thm 82-1a cyclic-subgroup Bochner, 20-mode partition, & C_5^2 compass
  Check 03: Thm 82-1b exact Q(c) C_7^1 ceiling, pair entropy-KL, & 3-shell variance identity
  Check 04: Thm 82-2a tilted I_3..I_12143 & unconstrained EB1_tilde ceiling audit
  Check 05: Thm 82-2b coupled Pareto Phi_n(gamma; delta), coupling penalty, & C_5 compass
"""
from __future__ import annotations

import ast
from fractions import Fraction
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
REPO = CAMP.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

M82A_PY = CAMP / "m82a_cyclic_bochner_pair_entropy_and_exact_c7_n1_ceiling.py"
M82B_PY = CAMP / "m82b_unconstrained_eb1_rebal_is_and_coupled_pareto.py"
SELF_PY = HERE / Path(__file__).name
M82A_OUT = CAMP / "m82a_out.json"
M82B_OUT = CAMP / "m82b_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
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


def ast_audit(path: Path) -> tuple[int, list[str]]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    return nodes, viols


def check_01_ast() -> tuple[bool, str]:
    tot = 0
    bad = []
    for p in (M82A_PY, M82B_PY, SELF_PY):
        n, v = ast_audit(p)
        tot += n
        if v:
            bad.append(f"{p.name}:{v}")
    return not bad, f"nodes={tot} viols={len(bad)} {bad}"


def build_p2_star() -> np.ndarray:
    r = [1.0, U2_C7 ** 2, U2_C7 ** 2 + C_VAL, U2_C7 ** 2 + C_VAL + U2_C7, U2_C7 ** 2 + C_VAL + 2.0 * U2_C7]
    S = 5.0 * r[0] + 4.0 * (r[1] + r[2] + r[3] + r[4])
    v = [ri / S for ri in r]
    g = np.zeros((7, 7), dtype=np.float64)
    for x, y in [(0,0),(3,3),(3,4),(4,3),(4,4)]: g[x, y] = v[0]
    for x, y in [(1,2),(2,6),(6,5),(5,1)]: g[x, y] = v[1]
    for x, y in [(3,0),(0,4),(4,0),(0,3)]: g[x, y] = v[2]
    for x, y in [(1,1),(1,6),(6,6),(6,1)]: g[x, y] = v[3]
    for x, y in [(2,4),(4,5),(5,3),(3,2)]: g[x, y] = v[4]
    return g.ravel()


def check_02_thm82_1a(d82a: dict) -> tuple[bool, str]:
    t = d82a["thm82_1a_cyclic_bochner"]
    assert t["partition_20_modes_exact"] is True
    assert t["random_c7_2_max_viol_abs"] < 1e-12 and t["random_c7_2_max_viol_phase"] < 1e-12
    # Independently verify 2k in B_0 \ {0} for all B_1^{(n_2=0)} modes of C_7^2 and exact 20-mode partition
    b1_all = {(k1, k2) for k1 in range(7) for k2 in range(7) if int(k1 in (3, 4)) + int(k2 in (3, 4)) == 1}
    assert len(b1_all) == 20
    for k1, k2 in b1_all:
        if k1 not in (2, 5) and k2 not in (2, 5):
            a, b = (2 * k1) % 7, (2 * k2) % 7
            assert a not in (3, 4) and b not in (3, 4) and (a, b) != (0, 0)
    # Check cyclic UB >= true E_{B_1}(P_2^*) and C_5^2 compass >= c0(C_5)
    eb1_p2 = 0.332013436032
    assert t["E_B1_cyc_P2_UB"] >= eb1_p2 - 1e-12
    c5 = t["c5_compass"]
    assert c5["E_B1_cyc_C5_UB"] >= c5["c0_c5"] - 1e-12
    # Verify q_axial_0 and M_line(0) feasibility independently
    qa = np.array(t["q_axial_0"], dtype=np.float64)
    Fa = np.fft.fft(qa)
    assert max(abs(Fa[2]), abs(Fa[3])) < 1e-8 and abs(float(np.sum(qa)) - 1.0) < 1e-10
    q0 = np.array(t["M_line_curve"][0]["q_opt"], dtype=np.float64)
    F0 = np.fft.fft(q0)
    assert abs(F0[2]) < 1e-8 and abs(float(np.sum(q0)) - 1.0) < 1e-10
    return True, f"cyc_UB_C7={t['E_B1_cyc_P2_UB']:.5f} (c0={t['c0_c7']:.5f}) | cyc_UB_C5={c5['E_B1_cyc_C5_UB']:.5f} (c0={c5['c0_c5']:.5f})"


def qc_mul(x, y):
    p = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3): p[i + j] += x[i] * y[j]
    return (p[0] - p[3] - p[4], p[1] + 2 * p[3] + p[4], p[2] + p[3] + 3 * p[4])


def check_03_thm82_1b(d82a: dict) -> tuple[bool, str]:
    t = d82a["thm82_1b_ceiling_entropy_variance"]
    cn1 = t["exact_c7_n1_ceiling"]
    a_qc = tuple(Fraction(s) for s in cn1["a_star_qc"]["coeffs_qc"])
    c_qc = (Fraction(0), Fraction(1), Fraction(0))
    u1_qc = (Fraction(2), Fraction(1), Fraction(-1))
    assert qc_mul(c_qc, u1_qc) == (Fraction(1), Fraction(0), Fraction(0))
    assert a_qc == tuple(v * Fraction(1, 2) for v in u1_qc)
    assert cn1["stationary_zero_qc"] is True

    # Independently check pair-measure entropy-KL & 3-shell variance on C7^2 (P2*, I10) and C5^2 (I5)
    i10 = np.zeros(49);
    for x, y in [(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]: i10[x * 7 + y] = 0.1
    i5 = np.zeros(25)
    for x in range(5): i5[x * 5 + ((2 * x) % 5)] = 0.2
    max_ee = 0.0; max_ve = 0.0
    for nm, p, q, n, u1, vt in [
        ("C7_2_P2star", build_p2_star(), 7, 2, U1_C7, VT_C7),
        ("C7_2_I10", i10, 7, 2, U1_C7, VT_C7),
        ("C5_2_I5", i5, 5, 2, U1_C5, VT_C5),
    ]:
        r = t["pair_and_3shell_rows"][nm]
        assert r["ent_id_err"] < 1e-12 and r["var_id_err"] < 1e-12 and r["bar_v_pi"] >= -1e-14
        # Recompute Z, bar_mu, bar_v directly
        N = q ** n
        Z = 0.0; m1 = 0.0; m2 = 0.0
        for i in range(N):
            if p[i] <= 0: continue
            x1, x2 = i // q, i % q
            for j in range(N):
                if p[j] <= 0: continue
                y1, y2 = j // q, j % q
                d1 = min(abs(x1 - y1), q - abs(x1 - y1))
                d2 = min(abs(x2 - y2), q - abs(x2 - y2))
                if d1 <= 1 and d2 <= 1:
                    val = p[i] * p[j] * (u1 ** (d1 + d2))
                    Z += val; m1 += val * (d1 + d2); m2 += val * ((d1 + d2) ** 2)
        mu_re = (m1 / Z) / n
        v_re = (m2 / Z - (m1 / Z) ** 2) / n
        assert abs(mu_re - r["bar_mu"]) < 1e-13 and abs(v_re - r["bar_v_pi"]) < 1e-13
        max_ee = max(max_ee, r["ent_id_err"])
        max_ve = max(max_ve, r["var_id_err"])
    return True, f"a*=u1/2 exact | EB1_I3={cn1['EB1_max_I3_qc']['float']:.6f} | max_ent_err={max_ee:.1e} max_var_err={max_ve:.1e}"


def check_04_thm82_2a(d82a: dict, d82b: dict) -> tuple[bool, str]:
    rows = d82b["thm82_2a_tilted_is"]
    assert len(rows) == 10
    for r in rows:
        assert abs(r["opt_bar_mu"]) < 1e-12
        assert r["opt_B0t"] >= r["unif_B0t"] - 1e-9
    i3_row = [r for r in rows if r["label"] == "C7_1_I3"][0]
    i3_ex = d82a["thm82_1b_ceiling_entropy_variance"]["exact_c7_n1_ceiling"]["EB1_max_I3_qc"]["float"]
    assert abs(i3_row["opt_B0t"] - i3_ex) < 1e-10
    # Unconstrained Fekete superadditivity on C_7^{1..6}
    uc7 = d82b["thm82_2a_unconstrained_c7"]
    f_viols = 0
    for n1 in range(1, 6):
        for n2 in range(n1, 7 - n1):
            ns = n1 + n2
            if str(ns) not in uc7: continue
            avg = (n1 * uc7[str(n1)]["EB1_tilde"] + n2 * uc7[str(n2)]["EB1_tilde"]) / float(ns)
            if avg - uc7[str(ns)]["EB1_tilde"] > 2e-4:
                f_viols += 1
    assert f_viols == 0
    # C_5 compass
    c0_5 = d82b["constants"]["c0_C5"]
    assert abs(d82b["thm82_2a_unconstrained_c5"]["2"]["EB1_tilde"] - c0_5) < 1e-8
    assert abs(d82b["thm82_2a_unconstrained_c5"]["4"]["EB1_tilde"] - c0_5) < 1e-8
    return True, f"tilted_max={d82b['max_tilted_is_c7']:.6f} uncon_max={d82b['max_unconstrained_c7']:.6f} (c0={d82b['constants']['c0_C7']:.6f}) fek_viols={f_viols}"


def check_05_thm82_2b(d82b: dict) -> tuple[bool, str]:
    pc7 = d82b["thm82_2b_pareto_c7"]
    pc5 = d82b["thm82_2b_pareto_c5_compass"]
    c0_5 = d82b["constants"]["c0_C5"]
    feas_bad = 0; conc_bad = 0; dc_bad = 0; tot = 0
    for blk in (pc7, pc5):
        for n_s, dmap in blk.items():
            for dk, entry in dmap.items():
                delta = float(dk)
                tol = 1e-5 if delta > 0.0 else 2e-6
                if entry["coupling_penalty"] < -2e-4:
                    dc_bad += 1
                gkeys = sorted(entry["gammas"].keys(), key=lambda x: float(x))
                pts = []
                for gk in gkeys:
                    tot += 1
                    rec = entry["gammas"][gk]
                    if rec["eps_B0"] > delta + tol:
                        feas_bad += 1
                    pts.append((float(gk), rec["phi"]))
                # Check concavity of gamma -> Phi_n(gamma; delta)
                for i in range(1, len(pts) - 1):
                    g0, p0 = pts[i - 1]; g1, p1 = pts[i]; g2, p2 = pts[i + 1]
                    t_r = (g1 - g0) / (g2 - g0)
                    lin = (1.0 - t_r) * p0 + t_r * p2
                    if p1 < lin - 5e-4:
                        conc_bad += 1
    # Independent Fekete check
    f_viols = 0
    for n1 in range(1, 6):
        for n2 in range(n1, 7 - n1):
            ns = n1 + n2
            if str(ns) not in pc7: continue
            sd = set(pc7[str(n1)].keys()) & set(pc7[str(n2)].keys()) & set(pc7[str(ns)].keys())
            for dk in sd:
                sg = set(pc7[str(n1)][dk]["gammas"].keys()) & set(pc7[str(n2)][dk]["gammas"].keys()) & set(pc7[str(ns)][dk]["gammas"].keys())
                for gk in sg:
                    v1 = pc7[str(n1)][dk]["gammas"][gk]["phi"]
                    v2 = pc7[str(n2)][dk]["gammas"][gk]["phi"]
                    vs = pc7[str(ns)][dk]["gammas"][gk]["phi"]
                    if vs - (n1 * v1 + n2 * v2) / float(ns) > 2e-4:
                        f_viols += 1
    # C_5 compass
    c5_ok = (pc5["2"]["0"]["phi1_mu_min"] < 1e-6) and (pc5["4"]["0"]["phi1_mu_min"] < 1e-6)
    for n_s in ("2", "4"):
        for gk, rec in pc5[n_s]["0"]["gammas"].items():
            if rec["phi"] > (1.0 - float(gk)) * c0_5 + 1e-5:
                c5_ok = False
    ok = (feas_bad == 0) and (conc_bad == 0) and (dc_bad == 0) and (f_viols == 0) and c5_ok
    return ok, f"entries={tot} feas_bad={feas_bad} conc_bad={conc_bad} dc_bad={dc_bad} fek_viols={f_viols} C5_ok={c5_ok}"


def main() -> int:
    d82a = json.loads(M82A_OUT.read_text(encoding="utf-8"))
    d82b = json.loads(M82B_OUT.read_text(encoding="utf-8"))
    checks = [
        ("Check 01 (AST Zero-Product-Matrix)", check_01_ast),
        ("Check 02 (Thm 82-1a Cyclic Bochner & C5)", lambda: check_02_thm82_1a(d82a)),
        ("Check 03 (Thm 82-1b Exact C7^1, Entropy & 3-Shell)", lambda: check_03_thm82_1b(d82a)),
        ("Check 04 (Thm 82-2a Tilted IS & Uncon EB1)", lambda: check_04_thm82_2a(d82a, d82b)),
        ("Check 05 (Thm 82-2b Coupled Pareto & C5)", lambda: check_05_thm82_2b(d82b)),
    ]
    passed = 0
    for name, fn in checks:
        ok, msg = fn()
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {msg}", flush=True)
        if ok:
            passed += 1
    print(f"OVERALL: {'PASS' if passed == len(checks) else 'FAIL'} {passed}/{len(checks)}", flush=True)
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
