"""Choose endpoint signs for the two-axis Hall construction."""
from itertools import product
from pathlib import Path
import json

ROOT = next(p for p in Path(__file__).resolve().parents if (p/"lakefile.toml").exists())
HERE = Path(__file__).resolve().parent


def choose(clauses):
    if not clauses:
        return set()
    for a in sorted(min(clauses, key=len)):
        more = choose([c - {-a} for c in clauses if a not in c])
        if more is not None:
            return more | {a}
    return None


def make_clause(code, v, i):
    clause = set()
    for j, w in enumerate(code, 1):
        if all((x-y)%7 in (0, 1, 6) for x, y in zip(v,w)):
            if v[i] == w[i]:
                return None
            clause.add(j if (v[i]-w[i])%7 == 1 else -j)
    return clause


def signs(code, i, a, b):
    clauses = []
    axes = [[a, (a+1)%7], [b, (b+1)%7]]
    axes.insert(i, range(7))
    for v in product(*axes):
        clause = make_clause(code, v, i)
        if clause is not None:
            clauses.append(clause)
    chosen = choose(clauses)
    if chosen is None:
        raise ValueError((i, a, b))
    return ''.join('+' if j in chosen else '-' for j in range(1,34))


if __name__ == "__main__":
    B = json.loads((ROOT/"external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())["words"]
    rows = [f"{i} {a} {b} {signs(B,i,a,b)}" for i,a,b in product(range(3),range(7),range(7))]
    (HERE/"data/edge_signs.txt").write_text('\n'.join(rows)+'\n')
