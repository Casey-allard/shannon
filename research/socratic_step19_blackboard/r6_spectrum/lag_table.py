"""Exact vs spectral thresholds for small relations  C7bar^n <= c*C5^m ⊔ K̄_b  (shadow model, Lemma S6-0).
For each (n, m, c): smallest b such that the relation is TRUE (exact, CP-SAT) vs smallest b allowed by
theta and chi_f (necessary). Witnesses checked by check_relation.py; infeasibility of b-1 is CP-SAT only
(cross-checked by CaDiCaL+LRAT for the n=2 rows in the report)."""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shadow_model import solve
TH7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)); THB = 7 / TH7
rows = []
for (n, m, c) in [(1, 1, 0), (2, 1, 1), (2, 1, 2), (2, 2, 0), (1, 0, 0), (2, 0, 0)]:
    spec_b = max(math.ceil((7 / 3) ** n - c * 2.5 ** m - 1e-9), math.ceil(THB ** n - c * 5 ** (m / 2) - 1e-9), 0)
    b = spec_b
    while True:
        right = []
        if c: right.append({"mult": c, "factors": ["C5"] * m})
        if b: right.append({"mult": b, "factors": []})
        r = solve("C7bar", n, right, workers=1, time_limit=600)
        if r["status"] in ("OPTIMAL", "FEASIBLE"):
            spec = {"left": [{"mult": 1, "factors": ["C7bar"] * n}], "right": right}
            fn = f"witnesses/lag_n{n}_m{m}_c{c}_b{b}.json"
            with open(fn, "w") as fh:
                json.dump({"spec": spec, "witness": r["witness"]}, fh)
            break
        if r["status"] != "INFEASIBLE":
            b = None; break
        b += 1
    row = {"n": n, "m": m, "c": c, "spectral_min_b": spec_b, "exact_min_b": b}
    print(json.dumps(row), flush=True); rows.append(row)
with open("logs/lag_table.json", "w") as fh:
    json.dump(rows, fh, indent=1)
