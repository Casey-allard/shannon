#!/usr/bin/env python3
"""Independent verification for p5_w08 ZrhoRing.lean and exact Z[rho]/Q[rho] arithmetic."""

from fractions import Fraction
import json
import math
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
STAGING_LEAN = HERE.parent / "staging" / "ZrhoRing.lean"
LOCAL_LEAN = HERE / "ZrhoRing.lean"
LEAN_BIN = "/opt/homebrew/bin/lean"

# Minimal polynomial f(x) = x^3 - x^2 - 2x + 1 = 1 - 2x - x^2 + x^3
F_POLY = [1, -2, -1, 1]


def zmul(x, y):
    c0 = x[0] * y[0]
    c1 = x[0] * y[1] + x[1] * y[0]
    c2 = x[0] * y[2] + x[1] * y[1] + x[2] * y[0]
    c3 = x[1] * y[2] + x[2] * y[1]
    c4 = x[2] * y[2]
    return (c0 - c3 - c4, c1 + 2 * c3 + c4, c2 + c3 + 3 * c4)


def zadd(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def zsub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def pmul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def psub(p, q):
    n = max(len(p), len(q))
    pp = list(p) + [0] * (n - len(p))
    qq = list(q) + [0] * (n - len(q))
    out = [a - b for a, b in zip(pp, qq)]
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def eval_at(r, x):
    r2 = zmul(r, r)
    return (
        x[0] + x[1] * r[0] + x[2] * r2[0],
        x[1] * r[1] + x[2] * r2[1],
        x[1] * r[2] + x[2] * r2[2],
    )


def main():
    assert LOCAL_LEAN.read_bytes() == STAGING_LEAN.read_bytes(), "staging and local ZrhoRing.lean differ"

    proc = subprocess.run(
        [LEAN_BIN, str(STAGING_LEAN)],
        capture_output=True,
        text=True,
        check=False,
    )
    stdout = proc.stdout.strip()
    stderr = proc.stderr.strip()
    assert proc.returncode == 0, f"lean failed: {stderr}\n{stdout}"
    assert stderr == "", f"unexpected lean stderr: {stderr}"
    assert "sorryAx" not in stdout, "sorryAx found in axiom output"
    assert "warning:" not in stdout, f"warning found: {stdout}"

    axiom_lines = [line for line in stdout.splitlines() if "depends on axioms" in line or "does not depend on any axioms" in line]

    one = (1, 0, 0)
    rho = (0, 1, 0)
    rho2 = (-1, -1, 1)
    rho3 = (2, 0, -1)
    e_lov = (2, 1, -1)
    v_cbar7 = (5, 2, -2)
    two_plus_rho = (2, 1, 0)
    inv_2pr_x7 = (4, -3, 1)
    v_c7 = (-1, 6, -2)

    def norm(x):
        n = zmul(zmul(x, eval_at(rho2, x)), eval_at(rho3, x))
        assert n[1] == 0 and n[2] == 0
        return n[0]

    assert zmul(rho, e_lov) == one
    assert zadd(one, zmul((0, 0, 0), rho)) == one
    assert zadd(one, zmul(e_lov, (0, -1, 0))) == (0, 0, 0)
    assert v_cbar7 == zadd(one, (2 * e_lov[0], 2 * e_lov[1], 2 * e_lov[2]))
    assert zmul(rho, v_cbar7) == two_plus_rho
    assert zmul(two_plus_rho, inv_2pr_x7) == (7, 0, 0)
    assert v_c7 == zmul(rho, inv_2pr_x7)
    assert zmul(two_plus_rho, v_c7) == (0, 7, 0)
    assert zmul(v_c7, v_cbar7) == (7, 0, 0)

    # Exact polynomial clearing modulo f(x) = 1 - 2x - x^2 + x^3
    assert psub(pmul(list(rho), list(e_lov)), [1]) == pmul([-1], F_POLY)
    assert psub(pmul(list(rho), list(v_cbar7)), list(two_plus_rho)) == pmul([-2], F_POLY)
    assert psub(pmul(list(two_plus_rho), list(inv_2pr_x7)), [7]) == pmul([1], F_POLY)
    assert psub(pmul(list(two_plus_rho), list(v_c7)), [0, 7]) == pmul([-2], F_POLY)
    assert psub(pmul(list(v_c7), list(v_cbar7)), [7]) == pmul([-12, 4], F_POLY)

    # Exact rational bracket checks
    def f_eval(q: Fraction) -> Fraction:
        return q**3 - q**2 - 2 * q + 1

    assert f_eval(Fraction(1801937735, 10**9)) < 0
    assert f_eval(Fraction(1801937736, 10**9)) > 0
    assert f_eval(Fraction(-2)) < 0
    assert f_eval(Fraction(-1)) > 0
    assert f_eval(Fraction(0)) > 0
    assert f_eval(Fraction(1)) < 0

    # Floating-point sanity cross-check against math.cos(pi/7)
    r_f = 2.0 * math.cos(math.pi / 7.0)
    ev = lambda t: t[0] + t[1] * r_f + t[2] * (r_f**2)
    vc7_ref = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vcbar7_ref = 1.0 + 1.0 / math.cos(math.pi / 7.0)
    elov_ref = 1.0 / (2.0 * math.cos(math.pi / 7.0))

    assert abs(ev(e_lov) - elov_ref) < 1e-14
    assert abs(ev(v_cbar7) - vcbar7_ref) < 1e-14
    assert abs(ev(v_c7) - vc7_ref) < 1e-14
    assert abs(ev(v_c7) * ev(v_cbar7) - 7.0) < 1e-13

    code_no_comments = re.sub(r"/-.*?-/", "", STAGING_LEAN.read_text(), flags=re.S)
    code_no_comments = re.sub(r"--[^\n]*", "", code_no_comments)
    sorry_code_count = len(re.findall(r"\bsorry\b", code_no_comments))
    assert sorry_code_count == 0, f"sorry token found in Lean code: {sorry_code_count}"

    out = {
        "agent": "p5_w08",
        "lean_version": "4.32.2",
        "lean_file": "runs/round1/pod5_lean/staging/ZrhoRing.lean",
        "lean_exit_code": proc.returncode,
        "lean_stderr": stderr,
        "sorry_count": sorry_code_count,
        "axiom_lines": axiom_lines,
        "has_sorryAx": "sorryAx" in stdout,
        "has_classical_choice": "Classical.choice" in stdout,
        "minimal_polynomial": "x^3 - x^2 - 2x + 1",
        "exact_zrho": {
            "rho": [0, 1, 0],
            "rho2": [-1, -1, 1],
            "rho3": [2, 0, -1],
            "e_Lov": list(e_lov),
            "vartheta_Cbar7": list(v_cbar7),
            "two_plus_rho": list(two_plus_rho),
            "inv_two_plus_rho_times_7": list(inv_2pr_x7),
            "vartheta_C7": list(v_c7),
        },
        "exact_norms": {
            "N_rho": norm(rho),
            "N_e_Lov": norm(e_lov),
            "N_two_plus_rho": norm(two_plus_rho),
            "N_vartheta_Cbar7": norm(v_cbar7),
            "N_vartheta_C7": norm(v_c7),
            "N_product": norm(v_c7) * norm(v_cbar7),
            "N_7": norm((7, 0, 0)),
        },
        "exact_poly_clearings": {
            "rho*e_Lov - 1": "(-1) * f(x)",
            "rho*vartheta_Cbar7 - (2+rho)": "(-2) * f(x)",
            "(2+rho)*(4-3*rho+rho^2) - 7": "1 * f(x)",
            "(2+rho)*vartheta_C7 - 7*rho": "(-2) * f(x)",
            "vartheta_C7*vartheta_Cbar7 - 7": "(-12 + 4*x) * f(x)",
        },
        "root_isolation_exact": {
            "rho_interval": ["1.801937735", "1.801937736"],
            "other_roots_in": [["-2", "-1"], ["0", "1"]],
        },
        "float64_cross_check": {
            "rho": r_f,
            "e_Lov": ev(e_lov),
            "e_Lov_err": abs(ev(e_lov) - elov_ref),
            "vartheta_Cbar7": ev(v_cbar7),
            "vartheta_Cbar7_err": abs(ev(v_cbar7) - vcbar7_ref),
            "vartheta_C7": ev(v_c7),
            "vartheta_C7_err": abs(ev(v_c7) - vc7_ref),
            "product_err": abs(ev(v_c7) * ev(v_cbar7) - 7.0),
        },
        "new_upper_bound_below_vartheta_C7": False,
        "bucket13_note": "Exact zero-drift Lean arithmetic for Bucket 13; not a new upper bound.",
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({"ok": True, "axioms_checked": len(axiom_lines), "has_sorryAx": out["has_sorryAx"], "has_classical_choice": out["has_classical_choice"]}))


if __name__ == "__main__":
    main()
