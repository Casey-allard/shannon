#!/usr/bin/env python3
"""Independent Python 3.15 cross-check and Lean audit for Paley(17) SRG(17,8,3,4)."""

from __future__ import annotations

import hashlib
import itertools
import json
import pathlib
import re
import subprocess

BASE_DIR = pathlib.Path(__file__).resolve().parent
LEAN_FILE = BASE_DIR.parent / "staging" / "Paley17SRG.lean"
LOG_FILE = BASE_DIR / "compile_axiom_log.txt"
OUTPUT_FILE = BASE_DIR / "output.json"
LEAN_BIN = pathlib.Path("/opt/homebrew/bin/lean")

ALLOWED_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}
FORBIDDEN_PATTERNS = [
    r"\bsorry\b",
    r"\badmit\b",
    r"\bnative_decide\b",
    r"\baxiom\b",
    r"\bpartial\b",
    r"\bunsafe\b",
    r"^import\s+",
    r"\bLean\.ofReduceBool\b",
    r"\bLean\.trustCompiler\b",
]


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_paley17_python() -> dict:
    p = 17
    qr = sorted({(x * x) % p for x in range(1, p)})
    qr_set = set(qr)
    nqr = [d for d in range(1, p) if d not in qr_set]

    adj = [[(u != v) and (((v - u) % p) in qr_set) for v in range(p)] for u in range(p)]

    irrefl = all(not adj[u][u] for u in range(p))
    symm = all(adj[u][v] == adj[v][u] for u in range(p) for v in range(p))
    degs = sorted({sum(adj[u]) for u in range(p)})
    num_edges = sum(adj[u][v] for u in range(p) for v in range(u + 1, p))

    lam_vals = sorted(
        {
            sum(adj[u][w] and adj[v][w] for w in range(p))
            for u in range(p)
            for v in range(u + 1, p)
            if adj[u][v]
        }
    )
    mu_vals = sorted(
        {
            sum(adj[u][w] and adj[v][w] for w in range(p))
            for u in range(p)
            for v in range(u + 1, p)
            if not adj[u][v]
        }
    )

    srg_eq_holds = all(
        sum(int(adj[u][w]) * int(adj[w][v]) for w in range(p))
        + int(adj[u][v])
        - (4 if u == v else 0)
        == 4
        for u in range(p)
        for v in range(p)
    )

    self_comp_mul3 = all(
        adj[(3 * u) % p][(3 * v) % p] == (u != v and not adj[u][v])
        for u in range(p)
        for v in range(p)
    )
    mul3_mul6_inv = all((6 * ((3 * u) % p)) % p == u and (3 * ((6 * u) % p)) % p == u for u in range(p))

    clique3_witness = [0, 1, 2]
    indep3_witness = [0, 3, 6]
    assert all(adj[a][b] for a, b in itertools.combinations(clique3_witness, 2))
    assert all(not adj[a][b] for a, b in itertools.combinations(indep3_witness, 2))

    cliques3 = sum(
        1
        for a, b, c in itertools.combinations(range(p), 3)
        if adj[a][b] and adj[a][c] and adj[b][c]
    )
    indep3 = sum(
        1
        for a, b, c in itertools.combinations(range(p), 3)
        if not adj[a][b] and not adj[a][c] and not adj[b][c]
    )
    cliques4 = sum(
        1
        for S in itertools.combinations(range(p), 4)
        if all(adj[a][b] for a, b in itertools.combinations(S, 2))
    )
    indep4 = sum(
        1
        for S in itertools.combinations(range(p), 4)
        if all(not adj[a][b] for a, b in itertools.combinations(S, 2))
    )

    triangles_at_zero = sum(
        1 for x, y in itertools.combinations(qr, 2) if (y - x) in qr_set
    )

    # Check exact SRG invariants
    assert irrefl and symm
    assert degs == [8] and num_edges == 68
    assert lam_vals == [3] and mu_vals == [4]
    assert srg_eq_holds and self_comp_mul3 and mul3_mul6_inv
    assert cliques3 == 68 and indep3 == 68 and triangles_at_zero == 12
    assert cliques4 == 0 and indep4 == 0

    return {
        "n": p,
        "qr": qr,
        "nqr": nqr,
        "irreflexive": irrefl,
        "symmetric": symm,
        "degree_set": degs,
        "sum_degrees": 2 * num_edges,
        "edges": num_edges,
        "lambda_set": lam_vals,
        "mu_set": mu_vals,
        "srg_matrix_eq_A2_plus_A_minus_4I_eq_4J": srg_eq_holds,
        "self_complementary_mul3": self_comp_mul3,
        "mul3_mul6_inverse": mul3_mul6_inv,
        "clique3_witness": clique3_witness,
        "indep3_witness": indep3_witness,
        "triangles_at_zero": triangles_at_zero,
        "cliques3_count": cliques3,
        "indep3_count": indep3,
        "cliques4_count": cliques4,
        "indep4_count": indep4,
        "omega": 3,
        "alpha": 3,
    }


def audit_lean_file() -> dict:
    src = LEAN_FILE.read_text(encoding="utf-8")
    # Strip block and line comments before scanning forbidden tokens
    src_no_comments = re.sub(r"/-.*?-/", "", src, flags=re.S)
    src_no_comments = re.sub(r"--.*", "", src_no_comments)

    hits: dict[str, int] = {}
    for pat in FORBIDDEN_PATTERNS:
        matches = re.findall(pat, src_no_comments, flags=re.M)
        if matches:
            hits[pat] = len(matches)

    proc = subprocess.run(
        [str(LEAN_BIN), str(LEAN_FILE)],
        capture_output=True,
        text=True,
        check=False,
    )
    stdout = proc.stdout
    stderr = proc.stderr
    LOG_FILE.write_text(stdout + stderr, encoding="utf-8")

    # Parse #print axioms output
    axioms_by_theorem: dict[str, list[str]] = {}
    unexpected_axioms: dict[str, list[str]] = {}
    for line in stdout.splitlines():
        m1 = re.match(r"'([^']+)' depends on axioms: \[([^\]]*)\]", line.strip())
        m2 = re.match(r"'([^']+)' does not depend on any axioms", line.strip())
        if m1:
            thm = m1.group(1)
            ax = [a.strip() for a in m1.group(2).split(",") if a.strip()]
            axioms_by_theorem[thm] = ax
            bad = [a for a in ax if a not in ALLOWED_AXIOMS]
            if bad:
                unexpected_axioms[thm] = bad
        elif m2:
            axioms_by_theorem[m2.group(1)] = []

    ver_proc = subprocess.run(
        [str(LEAN_BIN), "--version"],
        capture_output=True,
        text=True,
        check=True,
    )

    assert proc.returncode == 0, f"Lean failed:\n{stdout}\n{stderr}"
    assert not hits, f"Forbidden tokens found: {hits}"
    assert not unexpected_axioms, f"Unexpected axioms: {unexpected_axioms}"

    return {
        "lean_version": ver_proc.stdout.strip(),
        "lean_file": str(LEAN_FILE),
        "lean_file_sha256": sha256_file(LEAN_FILE),
        "lean_file_lines": len(src.splitlines()),
        "lean_exit_code": proc.returncode,
        "stderr": stderr,
        "forbidden_token_hits": hits,
        "decide_count": len(re.findall(r"\bdecide\b", src_no_comments)),
        "theorem_count": len(re.findall(r"^theorem\s+", src_no_comments, flags=re.M)),
        "printed_axiom_reports": len(axioms_by_theorem),
        "axioms_by_theorem": axioms_by_theorem,
        "unexpected_axioms": unexpected_axioms,
        "log_file_sha256": sha256_file(LOG_FILE),
    }


def main() -> None:
    result = {
        "agent": "r2_p5_w09",
        "pod": "pod5_lean",
        "graph": "Paley(17)",
        "srg_parameters": [17, 8, 3, 4],
        "python_verification": verify_paley17_python(),
        "lean_verification": audit_lean_file(),
    }
    OUTPUT_FILE.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "lean_exit_code": result["lean_verification"]["lean_exit_code"],
        "theorem_count": result["lean_verification"]["theorem_count"],
        "printed_axiom_reports": result["lean_verification"]["printed_axiom_reports"],
        "unexpected_axioms": result["lean_verification"]["unexpected_axioms"],
        "forbidden_token_hits": result["lean_verification"]["forbidden_token_hits"],
        "omega": result["python_verification"]["omega"],
        "alpha": result["python_verification"]["alpha"],
        "cliques3": result["python_verification"]["cliques3_count"],
        "indep3": result["python_verification"]["indep3_count"],
        "cliques4": result["python_verification"]["cliques4_count"],
        "indep4": result["python_verification"]["indep4_count"],
    }, indent=2))


if __name__ == "__main__":
    main()
