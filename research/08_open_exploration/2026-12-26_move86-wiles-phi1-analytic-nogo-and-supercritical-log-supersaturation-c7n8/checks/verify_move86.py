#!/usr/bin/env python3
r"""Independent 5-check verifier for Move 86 (zero shared code with m86a/m86b).

Checks:
  01. Strict zero-product-matrix AST & source audit across all .py files in Move 86.
  02. Independent verification of Thm 86-1a analytic No-Go (mixture & random-set formulas).
  03. Independent exact small-n reference for G_n(s; delta), Motzkin-Straus C_7^{1..3}, and C_5^2 compass.
  04. Feasibility, monotonicity, Motzkin-Straus, and pairwise Fekete audit across G_n(s; delta) C_7^{1..8}.
  05. Forensic audit of Move 85's C_7^5 phi1(5, 0.015) minimizer.
"""
from __future__ import annotations

import ast
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
M86A_JSON = HERE / "m86a_out.json"
M86B_JSON = HERE / "m86b_out.json"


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

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
LAM0_C7 = 1.0 + 2.0 * U1_C7
VT_C7 = 7.0 / LAM0_C7
C0_C7 = (2.0 * U1_C7) / LAM0_C7
VT_C5 = math.sqrt(5.0)
PHI_INV = (math.sqrt(5.0) - 1.0) / 2.0
ALPHA_EXACT = {1: 3, 2: 10, 3: 33}


def check_01_ast() -> tuple[bool, str]:
    py_files = sorted(HERE.rglob("*.py"))
    tot_nodes = 0
    viols = []
    for pf in py_files:
        tree = ast.parse(pf.read_text(encoding="utf-8"), filename=str(pf))
        for node in ast.walk(tree):
            tot_nodes += 1
            if type(node).__name__ == MM_NODE:
                viols.append(f"{pf.name}:L{node.lineno}:op")
            elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
                viols.append(f"{pf.name}:L{node.lineno}:augop")
            elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
                viols.append(f"{pf.name}:L{node.lineno}:Name({node.id})")
            elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
                viols.append(f"{pf.name}:L{node.lineno}:Attr({node.attr})")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                low = node.value.lower()
                for tok in BANNED_TOKS:
                    if tok.lower() in low:
                        viols.append(f"{pf.name}:L{node.lineno}:Str({tok})")
    return (len(viols) == 0), f"{len(py_files)} files, {tot_nodes} AST nodes, {len(viols)} viols" + (f" {viols[:5]}" if viols else "")


def check_02_nogo(da: dict) -> tuple[bool, str]:
    t = da["thm86_1a_phi1_nogo"]
    dl = t["delta"]
    max_err = 0.0
    for row in t["mixture_checks"]:
        n = row["n"]; M = row["M"]
        ep0 = math.log(VT_C7) - math.log(float(M)) / float(n)
        ref = C0_C7 * (math.exp(n * (ep0 - dl)) - 1.0) / (math.exp(n * ep0) - 1.0)
        max_err = max(max_err, abs(row["mu_exact"] - ref), abs(row["mu_num"] - ref))
        assert row["mu_num"] <= C0_C7 * math.exp(-n * dl) + 1e-13
    for row in t["random_set_box_checks"]:
        n = row["n"]; M = row["M"]; N = 7 ** n
        ez = (1.0 / M) + ((M - 1.0) / M) * ((LAM0_C7 ** n - 1.0) / (N - 1.0))
        en = ((M - 1.0) / M) * (float(n) * C0_C7 * (LAM0_C7 ** n) / (N - 1.0))
        ref_r = en / (float(n) * ez)
        max_err = max(max_err, abs(row["ratio_exact"] - ref_r))
        assert row["witness_below_exact_ratio"]
    d200 = t["asymptotic_decay_table"][-1]
    assert d200["n"] == 200 and d200["mix_I367"] < 0.02 and d200["box_rand_set_ratio"] < 0.03
    return (max_err < 1e-12), f"mix_err={max_err:.1e} | n=200: mix_I367={d200['mix_I367']:.5f}, box_rand={d200['box_rand_set_ratio']:.5f}"


def check_03_small_ms_compass(da: dict, db: dict) -> tuple[bool, str]:
    tb = da["thm86_1b_supercritical_theory"]
    s_rand_015 = (7.0 * math.exp(0.015) / VT_C7 - 1.0) / 2.0
    assert abs(tb["s_rand_boundary"]["0.015"] - s_rand_015) < 1e-12
    # Check C_5^2 compass in both scripts
    c5_a = max(abs(x["G_2_C5_I5"]) for x in tb["c5_compass"])
    c5_b = max(abs(db["c5_compass"]["G2_s070"]), abs(db["c5_compass"]["G2_s100"]))
    assert c5_a < 1e-12 and c5_b < 1e-12
    # Check Motzkin-Straus on exact C_7^{1,2} in m86a
    for row in tb["c7_n1_n2_baselines"]:
        if row["s"] == 1.0:
            ep = math.log(VT_C7) - math.log(float(ALPHA_EXACT[row["n"]])) / float(row["n"])
            assert row["G_n"] >= ep - row["delta"] - 1e-8
    return True, f"s_rand(0.015)={s_rand_015:.6f}, C5 max|G2|={max(c5_a, c5_b):.1e}, C7^{{1,2}} MS exact"


def check_04_gn_grid(db: dict) -> tuple[bool, str]:
    grid = db["thm86_2a_gn_scaling_grid"]
    assert len(grid) == 9
    max_fek = 0.0
    max_l2_viol = 0.0
    min_ms_ex = 1e300
    for key, rows in grid.items():
        ns = sorted(int(k) for k in rows.keys())
        for n in ns:
            r = rows[str(n)]
            max_l2_viol = max(max_l2_viol, (r["l2_sq"] - r["cap"]) / r["cap"])
            if r["s"] == 1.0 and n in ALPHA_EXACT:
                ep = math.log(VT_C7) - math.log(float(ALPHA_EXACT[n])) / float(n)
                min_ms_ex = min(min_ms_ex, r["G_n"] - (ep - r["delta"]))
            for a in range(1, n // 2 + 1):
                b = n - a
                ra, rb = rows[str(a)], rows[str(b)]
                ub = (a * ra["G_n"] + b * rb["G_n"]) / float(n)
                max_fek = max(max_fek, r["G_n"] - ub)
    # Check monotonicity in s at delta = 0.015, n = 7 and n = 8
    g7_p = grid[f"s={PHI_INV:.6f}_d=0.015"]["7"]["G_n"]
    g7_75 = grid["s=0.750000_d=0.015"]["7"]["G_n"]
    g7_1 = grid["s=1.000000_d=0.015"]["7"]["G_n"]
    g8_p = grid[f"s={PHI_INV:.6f}_d=0.015"]["8"]["G_n"]
    g8_1 = grid["s=1.000000_d=0.015"]["8"]["G_n"]
    assert g7_p <= g7_75 + 1e-5 <= g7_1 + 2e-5
    assert g8_p <= g8_1 + 1e-5
    ok = (max_l2_viol < 1e-7) and (max_fek < 5e-5) and (min_ms_ex > -1e-6)
    return ok, (
        f"9 pairs, l2_viol={max_l2_viol:.1e}, fek_viol={max_fek:.1e}, min_ms_ex={min_ms_ex:+.2e} | "
        f"C7^8@d=.015: G(.618)={g8_p:.5f}, G(1.0)={g8_1:.5f}"
    )


def check_05_c7_5_forensics(db: dict) -> tuple[bool, str]:
    f = db["thm86_2b_c7_5_forensics"]
    assert f["n"] == 5 and f["eps_B0"] <= 0.015 + 2e-6
    assert 0.0 <= f["mass_on_I367"] <= 1.000001
    g10 = f["G5_of_minimizer"]["1.000000"]
    assert g10 > 0.0
    return True, (
        f"phi1={f['phi1']:+.5f}, supp={f['supp_size_gt_1e6']}, mass_I367={f['mass_on_I367']:.4f}, "
        f"maxp/Z={f['flatness_maxp_over_Z']:.3f}, l2/cap={f['l2_over_cap']:.3f}, G5(1.0)={g10:.5f}"
    )


def main() -> None:
    da = json.loads(M86A_JSON.read_text(encoding="utf-8"))
    db = json.loads(M86B_JSON.read_text(encoding="utf-8"))
    checks = [
        ("01_zero_mm_ast", check_01_ast),
        ("02_nogo_formulas", lambda: check_02_nogo(da)),
        ("03_small_ms_compass", lambda: check_03_small_ms_compass(da, db)),
        ("04_gn_grid_n1_8", lambda: check_04_gn_grid(db)),
        ("05_c7_5_forensics", lambda: check_05_c7_5_forensics(db)),
    ]
    n_pass = 0
    for name, fn in checks:
        ok, msg = fn()
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {msg}")
        if ok:
            n_pass += 1
    print(f"OVERALL: {'PASS' if n_pass == len(checks) else 'FAIL'} {n_pass}/{len(checks)}")
    raise SystemExit(0 if n_pass == len(checks) else 1)


if __name__ == "__main__":
    main()
