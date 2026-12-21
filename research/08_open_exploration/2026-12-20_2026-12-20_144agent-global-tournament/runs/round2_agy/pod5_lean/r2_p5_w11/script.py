"""Independent Python 3.15 cross-check and Lean axiom audit for SmallPosetCoHom.lean."""
from __future__ import annotations

import itertools
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN_FILE = HERE.parent / "staging" / "SmallPosetCoHom.lean"
AXIOM_LOG = HERE / "lean_check.log"
OUT_JSON = HERE / "output.json"

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN_PATTERNS = [
    r"\bsorry\b",
    r"\badmit\b",
    r"\bnative_decide\b",
    r"\bunsafe\b",
    r"\bimplemented_by\b",
    r"\bextern\b",
    r"(?m)^\s*axiom\b",
    r"(?m)^\s*import\b",
]


def adj_kbar(n: int) -> list[list[bool]]:
    return [[False] * n for _ in range(n)]


def adj_path(n: int) -> list[list[bool]]:
    return [[abs(i - j) == 1 for j in range(n)] for i in range(n)]


def adj_cycle(n: int) -> list[list[bool]]:
    return [
        [i != j and ((i + 1) % n == j or (j + 1) % n == i) for j in range(n)]
        for i in range(n)
    ]


def adj_pet() -> list[list[bool]]:
    n = 10
    mat = [[False] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            if i < 5 and j < 5:
                mat[i][j] = ((i + 1) % 5 == j) or ((j + 1) % 5 == i)
            elif i >= 5 and j >= 5:
                i2, j2 = i - 5, j - 5
                mat[i][j] = ((i2 + 2) % 5 == j2) or ((j2 + 2) % 5 == i2)
            elif i < 5:
                mat[i][j] = i + 5 == j
            else:
                mat[i][j] = j + 5 == i
    return mat


def adj_compl(mat: list[list[bool]]) -> list[list[bool]]:
    n = len(mat)
    return [[i != j and not mat[i][j] for j in range(n)] for i in range(n)]


def check_cohom(g: list[list[bool]], h: list[list[bool]], mapping: list[int]) -> bool:
    n = len(g)
    if len(mapping) != n:
        return False
    m = len(h)
    if not all(0 <= x < m for x in mapping):
        return False
    for a in range(n):
        for b in range(n):
            if a != b and not g[a][b]:
                if mapping[a] == mapping[b] or h[mapping[a]][mapping[b]]:
                    return False
    return True


def is_indep(mat: list[list[bool]], verts: list[int]) -> bool:
    if len(set(verts)) != len(verts):
        return False
    for i, a in enumerate(verts):
        for b in verts[i + 1 :]:
            if mat[a][b]:
                return False
    return True


def exact_alpha(mat: list[list[bool]]) -> tuple[int, int]:
    n = len(mat)
    best = 0
    count = 0
    for mask in range(1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        if len(verts) < best:
            continue
        if is_indep(mat, verts):
            if len(verts) > best:
                best = len(verts)
                count = 1
            elif len(verts) == best:
                count += 1
    return best, count


def main() -> None:
    graphs = {
        "Kbar2": adj_kbar(2),
        "Kbar3": adj_kbar(3),
        "Kbar4": adj_kbar(4),
        "P3": adj_path(3),
        "C4": adj_cycle(4),
        "P6": adj_path(6),
        "C7": adj_cycle(7),
        "Pet": adj_pet(),
    }
    graphs["Petbar"] = adj_compl(graphs["Pet"])

    cohom_specs = [
        ("P3_coHom_Kbar2", "P3", "Kbar2", [0, 0, 1]),
        ("P3_coHom_Kbar2_alt", "P3", "Kbar2", [0, 1, 1]),
        ("Kbar2_coHom_P3", "Kbar2", "P3", [0, 2]),
        ("C4_coHom_Kbar2", "C4", "Kbar2", [0, 0, 1, 1]),
        ("C4_coHom_Kbar2_alt", "C4", "Kbar2", [0, 1, 1, 0]),
        ("Kbar2_coHom_C4", "Kbar2", "C4", [0, 2]),
        ("P6_coHom_C7", "P6", "C7", [0, 0, 2, 2, 4, 4]),
        ("P6_coHom_C7_alt", "P6", "C7", [0, 0, 4, 4, 2, 2]),
        ("P6_coHom_Kbar3", "P6", "Kbar3", [0, 0, 1, 1, 2, 2]),
        ("Kbar3_coHom_P6", "Kbar3", "P6", [0, 2, 4]),
        ("Kbar3_coHom_C7", "Kbar3", "C7", [0, 2, 4]),
        ("Kbar4_coHom_Pet", "Kbar4", "Pet", [0, 2, 8, 9]),
        ("Kbar2_coHom_Petbar", "Kbar2", "Petbar", [0, 1]),
    ]
    cohoms = {}
    for name, src, dst, mapping in cohom_specs:
        ok = check_cohom(graphs[src], graphs[dst], mapping)
        assert ok, f"CoHom failed: {name}"
        cohoms[name] = {"src": src, "dst": dst, "map": mapping, "valid": ok}

    # Check P6 <= C7 factorization through Kbar3
    p6_k3 = [0, 0, 1, 1, 2, 2]
    k3_c7 = [0, 2, 4]
    composed = [k3_c7[x] for x in p6_k3]
    assert composed == [0, 0, 2, 2, 4, 4]

    witness_specs = {
        "P3": ([0, 2], 2),
        "C4": ([0, 2], 2),
        "P6": ([0, 2, 4], 3),
        "C7": ([0, 2, 4], 3),
        "Pet": ([0, 2, 8, 9], 4),
        "Petbar": ([0, 1], 2),
    }
    alphas = {}
    for name, (w, expected) in witness_specs.items():
        w_ok = is_indep(graphs[name], w) and len(w) == expected
        a_val, a_cnt = exact_alpha(graphs[name])
        assert w_ok and a_val == expected, f"Alpha mismatch for {name}"
        alphas[name] = {
            "alpha": a_val,
            "num_max_indep_sets": a_cnt,
            "witness": w,
            "witness_valid": w_ok,
        }

    # Verify Pet <-> KG(5,2) isomorphism
    pet_to_kg = [
        (0, 1), (2, 3), (0, 4), (1, 2), (3, 4),
        (2, 4), (1, 4), (1, 3), (0, 3), (0, 2),
    ]
    assert len(set(pet_to_kg)) == 10
    assert set(pet_to_kg) == set(itertools.combinations(range(5), 2))
    pet_mat = graphs["Pet"]
    for i in range(10):
        for j in range(10):
            disj = len(set(pet_to_kg[i]) & set(pet_to_kg[j])) == 0
            assert pet_mat[i][j] == disj, f"Iso mismatch at ({i},{j})"
    pet_edges = sum(pet_mat[i][j] for i in range(10) for j in range(i + 1, 10))
    pet_degrees = sorted({sum(row) for row in pet_mat})

    # Verify Lean file text and axiom log
    lean_text = LEAN_FILE.read_text(encoding="utf-8")
    forbidden_hits = {}
    # Strip block comments /- ... -/ and line comments -- ... before keyword scan
    code_only = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    code_only = re.sub(r"--.*", "", code_only)
    for pat in FORBIDDEN_PATTERNS:
        hits = re.findall(pat, code_only)
        if hits:
            forbidden_hits[pat] = hits
    assert not forbidden_hits, f"Forbidden tokens in Lean code: {forbidden_hits}"

    log_lines = [ln.strip() for ln in AXIOM_LOG.read_text(encoding="utf-8").splitlines() if ln.strip()]
    axiom_audit = {}
    for ln in log_lines:
        m = re.fullmatch(r"'([^']+)' depends on axioms: \[([^\]]*)\]", ln)
        assert m, f"Unexpected line in lean_check.log: {ln}"
        decl = m.group(1)
        axs = [x.strip() for x in m.group(2).split(",") if x.strip()]
        bad = [x for x in axs if x not in ALLOWED_AXIOMS]
        assert not bad, f"Disallowed axioms for {decl}: {bad}"
        axiom_audit[decl] = axs

    result = {
        "lean_file": str(LEAN_FILE.relative_to(HERE.parent.parent.parent.parent)),
        "lean_bytes": LEAN_FILE.stat().st_size,
        "lean_lines": len(lean_text.splitlines()),
        "forbidden_token_hits": forbidden_hits,
        "axiom_audit_count": len(axiom_audit),
        "all_axioms_standard": True,
        "distinct_axioms_used": sorted({a for axs in axiom_audit.values() for a in axs}),
        "cohomomorphisms_verified": len(cohoms),
        "cohoms": cohoms,
        "p6_c7_factorization_ok": composed == [0, 0, 2, 2, 4, 4],
        "exact_alphas": alphas,
        "pet_kg52_isomorphism_verified": True,
        "pet_edges": pet_edges,
        "pet_degrees": pet_degrees,
        "pet_indep_witness_in_kg52": [list(pet_to_kg[v]) for v in [0, 2, 8, 9]],
        "axioms": axiom_audit,
    }
    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"OK: {len(cohoms)} co-homs, {len(alphas)} exact alphas, {len(axiom_audit)} Lean decls audited (standard axioms only).")


if __name__ == "__main__":
    main()
