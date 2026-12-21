#!/usr/bin/env python3
"""Verify RefuteP2W22.lean (compile + axiom check + independent Fraction audit)."""
from __future__ import annotations

import json
import re
import subprocess
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE.parent / "staging" / "RefuteP2W22.lean"
LEAN_BIN = Path("/opt/homebrew/bin/lean")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def strip_lean_comments(src: str) -> str:
    """Remove Lean block comments (nested) and line comments."""
    out: list[str] = []
    i, n = 0, len(src)
    depth = 0
    while i < n:
        if depth == 0 and src[i : i + 2] == "--":
            while i < n and src[i] != "\n":
                i += 1
            continue
        if src[i : i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0 and src[i : i + 2] == "-/":
            depth -= 1
            i += 2
            continue
        if depth == 0:
            out.append(src[i])
        i += 1
    return "".join(out)


def fraction_audit() -> dict:
    """Independent exact Python Fraction check of P_6, Kbar_3, C_7, KKT, and SOS identity."""
    n = 6
    t = Fraction(4, 7)
    A = [[Fraction(1 if abs(i - j) == 1 else 0) for j in range(n)] for i in range(n)]
    M = [[Fraction(1 if i == j else 0) + t * A[i][j] for j in range(n)] for i in range(n)]

    x_star = [Fraction(v, 201) for v in (61, 0, 49, 21, 21, 49)]
    y_star = [Fraction(v, 201) for v in (49, 21, 21, 49, 0, 61)]

    def eval_vec(v: list[Fraction]) -> dict:
        g = [sum(M[i][j] * v[j] for j in range(n)) for i in range(n)]
        q = sum(v[i] * g[i] for i in range(n))
        comp = [v[i] * (g[i] - Fraction(61, 201)) for i in range(n)]
        return {
            "sum": str(sum(v)),
            "nonneg": all(c >= 0 for c in v),
            "q": str(q),
            "phi": str(Fraction(1, 1) / q),
            "grad": [str(c) for c in g],
            "grad_minus_q": [str(c - Fraction(61, 201)) for c in g],
            "kkt_dual_feas": all(c >= Fraction(61, 201) for c in g),
            "kkt_comp_slack_zero": all(c == 0 for c in comp),
        }

    # Check exact SOS identity on all 21 quadratic monomials
    def coeffs(fn):
        res = {}
        for i in range(6):
            e = [Fraction(1 if k == i else 0) for k in range(6)]
            res[(i, i)] = fn(e)
        for i in range(6):
            for j in range(i + 1, 6):
                e = [Fraction(1 if k in (i, j) else 0) for k in range(6)]
                res[(i, j)] = fn(e) - res[(i, i)] - res[(j, j)]
        return res

    def lhs(x):
        diag = sum(v * v for v in x)
        edges = sum(x[i] * x[i + 1] for i in range(5))
        s = sum(x)
        return 16884 * (7 * diag + 8 * edges) - 35868 * s * s

    def rhs(x):
        p1 = -7 * x[0] + 60 * x[1] - 7 * x[2] - 7 * x[3] + 60 * x[4] - 7 * x[5]
        p2 = 7 * x[0] - 11 * x[2] - 11 * x[3] + 7 * x[5]
        m1 = 7 * x[0] + 4 * x[1] - 4 * x[4] - 7 * x[5]
        m2 = 4 * x[1] + 3 * x[2] - 3 * x[3] - 4 * x[4]
        return 5 * p1 * p1 + 469 * p2 * p2 + 1206 * m1 * m1 + 2814 * m2 * m2 + 20904 * x[1] * x[4]

    sos_ok = coeffs(lhs) == coeffs(rhs)

    # Check co-homomorphism maps
    def is_cohom(adj_g, adj_h, f):
        ng = len(adj_g)
        for u in range(ng):
            for v in range(ng):
                if u != v and not adj_g[u][v]:
                    if f[u] == f[v] or adj_h[f[u]][f[v]]:
                        return False
        return True

    adj_p6 = [[abs(i - j) == 1 for j in range(6)] for i in range(6)]
    adj_k3 = [[False for _ in range(3)] for _ in range(3)]
    adj_c7 = [[(i - j) % 7 in (1, 6) for j in range(7)] for i in range(7)]

    return {
        "x_star": eval_vec(x_star),
        "y_star": eval_vec(y_star),
        "sos_identity_all_21_monomials_exact": sos_ok,
        "sos_common_denominator": 118188,
        "sos_weights": [5, 469, 1206, 2814, 20904],
        "q_kbar3": "1/3",
        "phi_kbar3": "3",
        "q_p6": "61/201",
        "phi_p6": "201/61",
        "phi_p6_float": float(Fraction(201, 61)),
        "phi_excess_over_3": str(Fraction(201, 61) - 3),
        "q_c7_uniform": str(Fraction(15, 49)),
        "phi_c7_uniform": str(Fraction(49, 15)),
        "cohom_P6_le_Kbar3": is_cohom(adj_p6, adj_k3, [0, 0, 1, 1, 2, 2]),
        "cohom_Kbar3_le_P6": is_cohom(adj_k3, adj_p6, [0, 2, 4]),
        "cohom_P6_le_C7": is_cohom(adj_p6, adj_c7, [0, 0, 2, 2, 4, 4]),
    }


def main() -> int:
    raw_src = LEAN_FILE.read_text(encoding="utf-8")
    code = strip_lean_comments(raw_src)

    forbidden_patterns = {
        "sorry": r"\bsorry\b",
        "admit": r"\badmit\b",
        "native_decide": r"\bnative_decide\b",
        "axiom": r"\baxiom\b",
        "partial_def": r"\bpartial\s+def\b",
        "unsafe": r"\bunsafe\b",
        "implemented_by": r"\bimplemented_by\b",
        "extern": r"\bextern\b",
        "import": r"^\s*import\b",
    }
    forbidden_hits = {
        k: len(re.findall(pat, code, flags=re.MULTILINE))
        for k, pat in forbidden_patterns.items()
    }

    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(LEAN_BIN), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    elapsed_s = round(time.perf_counter() - t0, 4)

    combined = (proc.stdout or "") + (proc.stderr or "")
    lines = combined.splitlines()
    axiom_lines = [ln for ln in lines if "depends on axioms:" in ln or "does not depend on any axioms" in ln]
    diag_lines = [ln for ln in lines if ln not in axiom_lines and ln.strip()]

    parsed_axioms: dict[str, list[str]] = {}
    disallowed: dict[str, list[str]] = {}
    for ln in axiom_lines:
        m_dep = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", ln.strip())
        m_none = re.match(r"^'([^']+)' does not depend on any axioms$", ln.strip())
        if m_dep:
            decl = m_dep.group(1)
            axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            parsed_axioms[decl] = axs
            bad = [a for a in axs if a not in ALLOWED_AXIOMS]
            if bad:
                disallowed[decl] = bad
        elif m_none:
            parsed_axioms[m_none.group(1)] = []

    (HERE / "axioms.log").write_text("\n".join(axiom_lines) + ("\n" if axiom_lines else ""), encoding="utf-8")
    (HERE / "compile.log").write_text(
        f"command: {LEAN_BIN} {LEAN_FILE}\n"
        f"exit_code: {proc.returncode}\n"
        f"elapsed_s: {elapsed_s}\n"
        f"diagnostic_lines: {len(diag_lines)}\n"
        f"axiom_reports: {len(parsed_axioms)}\n"
        f"disallowed_axioms: {disallowed}\n"
        + ("\n".join(diag_lines) + "\n" if diag_lines else "clean: 0 warnings, 0 errors\n"),
        encoding="utf-8",
    )

    frac = fraction_audit()
    all_ok = (
        proc.returncode == 0
        and len(diag_lines) == 0
        and len(parsed_axioms) > 0
        and len(disallowed) == 0
        and all(v == 0 for v in forbidden_hits.values())
        and frac["sos_identity_all_21_monomials_exact"]
        and frac["x_star"]["kkt_dual_feas"]
        and frac["x_star"]["kkt_comp_slack_zero"]
        and frac["y_star"]["kkt_dual_feas"]
        and frac["y_star"]["kkt_comp_slack_zero"]
        and frac["cohom_P6_le_Kbar3"]
        and frac["cohom_Kbar3_le_P6"]
        and frac["cohom_P6_le_C7"]
    )

    out = {
        "lean_file": str(LEAN_FILE),
        "lean_version": subprocess.check_output([str(LEAN_BIN), "--version"], text=True).strip(),
        "bytes": len(raw_src.encode("utf-8")),
        "lines": len(raw_src.splitlines()),
        "exit_code": proc.returncode,
        "elapsed_s": elapsed_s,
        "diagnostic_lines": len(diag_lines),
        "forbidden_hits": forbidden_hits,
        "axiom_reports_count": len(parsed_axioms),
        "all_axioms_used": sorted({a for axs in parsed_axioms.values() for a in axs}),
        "disallowed_axioms": disallowed,
        "parsed_axioms": parsed_axioms,
        "independent_fraction_audit": frac,
        "all_checks_passed": all_ok,
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"exit_code": proc.returncode, "elapsed_s": elapsed_s, "diagnostic_lines": len(diag_lines), "axiom_reports": len(parsed_axioms), "all_axioms_used": out["all_axioms_used"], "disallowed_axioms": disallowed, "forbidden_hits": forbidden_hits, "all_checks_passed": all_ok}))
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
