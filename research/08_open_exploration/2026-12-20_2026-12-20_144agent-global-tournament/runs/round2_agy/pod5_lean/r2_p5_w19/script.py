"""Verify Bucket36PolarRecip.lean (Lean 4.32.2) and cross-check exact arithmetic/graphs."""
from __future__ import annotations

from fractions import Fraction
import json
import pathlib
import re
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
LEAN_FILE = HERE.parent / "staging" / "Bucket36PolarRecip.lean"
LEAN_BIN = "/opt/homebrew/bin/lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def cycle_adj(n: int, u: int, v: int) -> bool:
    return (u + 1) % n == v or (v + 1) % n == u


def strong_prod_adj(n1: int, adj1, n2: int, adj2, p, q) -> bool:
    if p == q:
        return False
    c1 = p[0] == q[0] or adj1(n1, p[0], q[0])
    c2 = p[1] == q[1] or adj2(n2, p[1], q[1])
    return c1 and c2


def compl_adj(adj_fn, p, q) -> bool:
    return p != q and not adj_fn(p, q)


def count_edges_and_deg0(verts, adj_fn) -> tuple[int, int]:
    deg0 = sum(1 for q in verts if adj_fn(verts[0], q))
    directed = sum(1 for p in verts for q in verts if adj_fn(p, q))
    assert directed % 2 == 0
    return deg0, directed // 2


def main() -> int:
    assert LEAN_FILE.is_file(), f"Missing {LEAN_FILE}"
    lean_ver = subprocess.run(
        [LEAN_BIN, "--version"], capture_output=True, text=True, check=True
    ).stdout.strip()
    proc = subprocess.run(
        [LEAN_BIN, str(LEAN_FILE)], capture_output=True, text=True
    )
    combined = (proc.stdout + proc.stderr).strip()
    (HERE / "lean_check.log").write_text(combined + "\n", encoding="utf-8")

    # Parse #print axioms output
    axiom_reports: dict[str, list[str]] = {}
    forbidden_axioms: dict[str, list[str]] = {}
    for m in re.finditer(
        r"'([^']+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)",
        combined,
        flags=re.S,
    ):
        name = m.group(1)
        raw = m.group(2)
        axioms = [] if raw is None else [a.strip() for a in raw.split(",") if a.strip()]
        axiom_reports[name] = axioms
        bad = [a for a in axioms if a not in ALLOWED_AXIOMS]
        if bad:
            forbidden_axioms[name] = bad

    source = LEAN_FILE.read_text(encoding="utf-8")
    code_lines = [ln for ln in source.splitlines() if not ln.lstrip().startswith("--")]
    # Strip block comments before scanning for forbidden proof keywords
    stripped = re.sub(r"/-.*?-/", "", source, flags=re.S)
    keyword_hits = {
        kw: len(re.findall(rf"\b{kw}\b", stripped))
        for kw in ("sorry", "admit", "native_decide", "axiom")
    }
    # Ignore "axiom" only if zero
    has_warnings = "warning:" in combined
    has_errors = "error:" in combined or proc.returncode != 0

    # Exact Fraction cross-checks
    f5_k005 = {
        "C7": Fraction(3, 1),
        "Cbar7": Fraction(7, 3),
        "C7_sq": Fraction(10, 1),
        "Cbar7_sq_pol": Fraction(49, 10),
    }
    r_c7 = f5_k005["C7_sq"] / (f5_k005["C7"] ** 2)
    r_cbar7 = f5_k005["Cbar7_sq_pol"] / (f5_k005["Cbar7"] ** 2)
    assert f5_k005["C7"] * f5_k005["Cbar7"] == 7
    assert f5_k005["C7_sq"] * f5_k005["Cbar7_sq_pol"] == 49
    assert r_c7 * r_cbar7 == 1
    assert f5_k005["Cbar7_sq_pol"] < f5_k005["Cbar7"] ** 2
    assert f5_k005["C7_sq"] > f5_k005["C7"] ** 2

    # Exact bracket check for p2_w19 F5 kappa=0.0005
    b_c7_hi = Fraction(32672423, 10_000_000)
    b_c7sq_lo = Fraction(108079184, 10_000_000)
    b_cbar7_lo = Fraction(21424796, 10_000_000)
    b_cbar7sq_hi = Fraction(45337130, 10_000_000)
    assert b_c7_hi ** 2 < b_c7sq_lo
    assert b_cbar7sq_hi < b_cbar7_lo ** 2

    # Exact graph checks on C7^2 (49 vertices)
    v7 = [(a, b) for a in range(7) for b in range(7)]
    adj_c7sq = lambda p, q: strong_prod_adj(7, cycle_adj, 7, cycle_adj, p, q)
    adj_c7sq_compl = lambda p, q: compl_adj(adj_c7sq, p, q)
    adj_c7bar_sq = lambda p, q: strong_prod_adj(
        7, lambda n, u, v: u != v and not cycle_adj(n, u, v),
        7, lambda n, u, v: u != v and not cycle_adj(n, u, v),
        p, q,
    )
    deg0_c7sq, e_c7sq = count_edges_and_deg0(v7, adj_c7sq)
    deg0_compl_c7sq, e_compl_c7sq = count_edges_and_deg0(v7, adj_c7sq_compl)
    deg0_c7bar_sq, e_c7bar_sq = count_edges_and_deg0(v7, adj_c7bar_sq)
    edge_subset_ok = all(
        (not adj_c7bar_sq(p, q)) or adj_c7sq_compl(p, q) for p in v7 for q in v7
    )
    assert edge_subset_ok
    assert (deg0_c7sq, deg0_compl_c7sq, deg0_c7bar_sq) == (8, 40, 24)
    assert (e_c7sq, e_compl_c7sq, e_c7bar_sq) == (196, 980, 588)

    # Exact graph checks on C5^2 (25 vertices) + 5-set witness
    v5 = [(a, b) for a in range(5) for b in range(5)]
    adj_c5sq = lambda p, q: strong_prod_adj(5, cycle_adj, 5, cycle_adj, p, q)
    adj_c5sq_compl = lambda p, q: compl_adj(adj_c5sq, p, q)
    adj_c5bar_sq = lambda p, q: strong_prod_adj(
        5, lambda n, u, v: u != v and not cycle_adj(n, u, v),
        5, lambda n, u, v: u != v and not cycle_adj(n, u, v),
        p, q,
    )
    ind5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    ind5_in_c5bar_sq = all(not adj_c5bar_sq(p, q) for p in ind5 for q in ind5)
    ind5_has_edge_in_compl_c5sq = adj_c5sq_compl((0, 0), (1, 2))
    assert ind5_in_c5bar_sq and ind5_has_edge_in_compl_c5sq

    # Exact graph checks on C5 x C7 (35 vertices)
    v57 = [(a, b) for a in range(5) for b in range(7)]
    adj_c57 = lambda p, q: strong_prod_adj(5, cycle_adj, 7, cycle_adj, p, q)
    adj_c57_compl = lambda p, q: compl_adj(adj_c57, p, q)
    adj_c5bar_c7bar = lambda p, q: strong_prod_adj(
        5, lambda n, u, v: u != v and not cycle_adj(n, u, v),
        7, lambda n, u, v: u != v and not cycle_adj(n, u, v),
        p, q,
    )
    deg0_c57, e_c57 = count_edges_and_deg0(v57, adj_c57)
    deg0_compl_c57, e_compl_c57 = count_edges_and_deg0(v57, adj_c57_compl)
    deg0_c5bar_c7bar, e_c5bar_c7bar = count_edges_and_deg0(v57, adj_c5bar_c7bar)
    assert all(
        (not adj_c5bar_c7bar(p, q)) or adj_c57_compl(p, q) for p in v57 for q in v57
    )

    out = {
        "agent": "r2_p5_w19",
        "lean_file": str(LEAN_FILE.relative_to(HERE.parents[5])),
        "lean_version": lean_ver,
        "lean_exit_code": proc.returncode,
        "lean_warnings": has_warnings,
        "lean_errors": has_errors,
        "theorem_axiom_audit_count": len(axiom_reports),
        "forbidden_axioms": forbidden_axioms,
        "source_keyword_hits": keyword_hits,
        "axiom_reports": axiom_reports,
        "exact_checks": {
            "f5_kappa_0_05": {
                "C7": str(f5_k005["C7"]),
                "Cbar7": str(f5_k005["Cbar7"]),
                "C7_sq": str(f5_k005["C7_sq"]),
                "Cbar7_sq_pol": str(f5_k005["Cbar7_sq_pol"]),
                "ratio_C7_sq": str(r_c7),
                "ratio_Cbar7_sq_pol": str(r_cbar7),
                "reciprocal_product": str(r_c7 * r_cbar7),
                "Cbar7_sq_pol_lt_Cbar7_sq": True,
                "C7_sq_gt_C7_sq": True,
            },
            "f5_kappa_0_0005_bracket": {
                "C7_hi_sq_lt_C7sq_lo": True,
                "Cbar7sq_hi_lt_Cbar7_lo_sq": True,
                "C7_hi": str(b_c7_hi),
                "C7sq_lo": str(b_c7sq_lo),
                "Cbar7_lo": str(b_cbar7_lo),
                "Cbar7sq_hi": str(b_cbar7sq_hi),
            },
            "f1_stab_c5_sq_ratio": str(Fraction(5, 4)),
            "C7_sq_graphs": {
                "vertices": 49,
                "deg0_C7_sq": deg0_c7sq,
                "edges_C7_sq": e_c7sq,
                "deg0_compl_C7_sq": deg0_compl_c7sq,
                "edges_compl_C7_sq": e_compl_c7sq,
                "deg0_Cbar7_sq": deg0_c7bar_sq,
                "edges_Cbar7_sq": e_c7bar_sq,
                "edge_gap_per_vertex": deg0_compl_c7sq - deg0_c7bar_sq,
                "edge_gap_total": e_compl_c7sq - e_c7bar_sq,
                "E_Cbar7_sq_subset_E_compl_C7_sq": edge_subset_ok,
            },
            "C5_sq_witness": {
                "ind5": ind5,
                "ind5_independent_in_Cbar5_sq": ind5_in_c5bar_sq,
                "edge_00_12_in_compl_C5_sq": ind5_has_edge_in_compl_c5sq,
            },
            "C5_x_C7_graphs": {
                "vertices": 35,
                "deg0_C5xC7": deg0_c57,
                "edges_C5xC7": e_c57,
                "deg0_compl_C5xC7": deg0_compl_c57,
                "edges_compl_C5xC7": e_compl_c57,
                "deg0_Cbar5xCbar7": deg0_c5bar_c7bar,
                "edges_Cbar5xCbar7": e_c5bar_c7bar,
                "edge_gap_per_vertex": deg0_compl_c57 - deg0_c5bar_c7bar,
                "edge_gap_total": e_compl_c57 - e_c5bar_c7bar,
            },
        },
        "all_passed": (
            proc.returncode == 0
            and not has_errors
            and not has_warnings
            and not forbidden_axioms
            and all(v == 0 for v in keyword_hits.values())
            and len(axiom_reports) == 35
        ),
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "all_passed": out["all_passed"],
        "lean_exit_code": out["lean_exit_code"],
        "lean_warnings": out["lean_warnings"],
        "theorem_axiom_audit_count": out["theorem_axiom_audit_count"],
        "forbidden_axioms": out["forbidden_axioms"],
        "source_keyword_hits": out["source_keyword_hits"],
    }, indent=2))
    return 0 if out["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
