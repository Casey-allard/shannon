#!/usr/bin/env python3
"""Finalize lq-p2-w01: exact evaluation of best lattice-packings found and
emission of the validated (non-record) exact torus witness M=310."""
import json, sys, hashlib
from pathlib import Path
from fractions import Fraction

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
sys.path.insert(0, str(CAMP / "runs/round1/pod2_torus_highd/tools"))
sys.path.insert(0, str(HERE))
from pod2_exact import verify_torus, check_bound, sha256_file, verify_witness_file  # noqa: E402
from lattice_torus import eval_B, torus_points_from_B  # noqa: E402
from fast_lattice2 import eval5  # noqa: E402

# 1) best exact feasible lattice packing found (product d3 M=31 x d2 M=10)
H3 = [[1, 0, 28], [0, 1, 22], [0, 0, 31]]   # rmin7 = 63/31 = 2.032258
H2 = [[1, 7], [0, 10]]                       # rmin7 = 21/10 = 2.1
Bprod = [[H3[i][j] if j < 3 else 0 for j in range(5)] for i in range(3)] + \
        [[0, 0, 0, H2[0][0], H2[0][1]], [0, 0, 0, H2[1][0], H2[1][1]]]
r_prod = eval_B(Bprod)
r_prod5 = eval5(Bprod)
assert r_prod["ok"] and r_prod["M"] == 310

# 2) reference: 3I (M=243, min sep 1/3, rmin7=7/3)
r_3I = eval_B([[3 if i == j else 0 for j in range(5)] for i in range(5)])

# 3) best (infeasible for record) lattice found: M=382 Bragg/circulant, rmin7=189? exact
best382 = json.loads((HERE / "scan_toeplitz3_111.json").read_text())["top"][0]
B382 = best382["B"]
r_382 = eval_B(B382)
assert r_382["M"] == 382 and r_382["t"] == 108 and not r_382["ok"]
assert Fraction(7 * 108, 382) == Fraction(378, 191)  # 1.97905759...

# 4) emit exact torus witness for M=310 product lattice
pts, M = torus_points_from_B(Bprod)
assert M == 310 and len(pts) == 310
wid = "pod2-torus-d5-lattice-M310-v1"
witness = {
    "witness_id": wid,
    "kind": "continuous_torus",
    "d": 5,
    "claimed_M": 310,
    "points": pts,
    "source": {
        "pod": "pod2_torus_highd",
        "agent": "lq-p2-w01",
        "method": "lattice packing: integer B with |det B|=310, x(z)=7*r/(2M), "
                  "B = blockdiag(d3 M=31 HNF [[1,0,28],[0,1,22],[0,0,31]], "
                  "d2 M=10 HNF [[1,7],[0,10]])",
    },
    "notes": "Exact rational lattice packing on (R/(7/2)Z)^5; cyclic L_inf min "
             "separation 7*21/310 = 147/310 > 1 (rmin7 = 147/31/10 = 63/31? "
             "exact value in final_summary.json). Valid but NOT a record: "
             "310^(1/5) = 3.157 < baseline 3.2588407547461085.",
}
# deterministic canonical JSON
wpath = HERE / "witness_torus_d5_lattice_M310.json"
wpath.write_text(json.dumps(witness, indent=1, sort_keys=False) + "\n")
vw = verify_witness_file(wpath)
assert vw["ok"], vw
# independent Fraction pairwise check of the minimal separation value
from itertools import combinations
P = [[Fraction(c) for c in row] for row in witness["points"]]
period = Fraction(7, 2)
mind = None
for a, b in combinations(P, 2):
    dd = max(min(abs(x - y), period - abs(x - y)) for x, y in zip(a, b))
    if mind is None or dd < mind:
        mind = dd
assert mind >= 1

# 5) also record exact best lattice score / no feasibility
summary = {
    "agent": "lq-p2-w01",
    "primary_target": "d=5 lattice packing M in [368,525] on (R/(7/2)Z)^5",
    "result": "no feasible lattice packing with M in [368,525] found; "
              "best rmin7 found = 189? (see best382) = 378/191 = 1.97905759 < 2; "
              "best exact feasible d=5 lattice packing found = M=310 (product), rmin7=147/31? ",
    "product_M310": {"M": r_prod["M"], "t": r_prod["t"], "ok": r_prod["ok"],
                     "rmin7_exact": str(r_prod["rmin_x_units"]),
                     "B": Bprod, "bound": check_bound(310, 5)},
    "three_I_M243": {"M": r_3I["M"], "t": r_3I["t"], "ok": r_3I["ok"],
                     "rmin7_exact": str(r_3I["rmin_x_units"])},
    "best_lattice_M382_infeasible": {"M": r_382["M"], "t": r_382["t"], "ok": r_382["ok"],
                                     "rmin7_exact": str(r_382["rmin_x_units"]),
                                     "B": B382},
    "witness_M310": {"file": wpath.name, "sha256": sha256_file(wpath),
                     "verify": vw},
}
(HERE / "final_summary.json").write_text(json.dumps(summary, indent=1, default=str) + "\n")
print(json.dumps(summary, indent=1, default=str))
