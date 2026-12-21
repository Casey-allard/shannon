#!/usr/bin/env python3
"""Verify the best exact d=8 lattice packing found: block-diagonal product of
four 2D M=10 lattices (B2=[[10,0],[3,1]]).  No floats enter the certificate."""
import json
import numpy as np
from search_tools import evaluate_B
from lattice_lib import adjugate_fast, subgroup_from_adjugate, score_from_R, verify_R_condition_exact

B2 = [[10, 0], [3, 1]]
e2 = evaluate_B(B2)
B8 = [[0] * 8 for _ in range(8)]
for k in range(4):
    for i in range(2):
        for j in range(2):
            B8[2 * k + i][2 * k + j] = B2[i][j]
e8 = evaluate_B(B8)
# independent exact pure-python recheck
M, C = adjugate_fast(B8)
C = [[int(x) for x in row] for row in C.tolist()]
R = subgroup_from_adjugate(C, M)
ok_pure, msg = verify_R_condition_exact(R, M)
mn, ratio, ok2 = score_from_R(R, M)
out = {
    "d2_seed": {"B": B2, "M": e2["M"], "min_cyc": e2["min_cyc"], "ratio": e2["ratio"], "ok": e2["ok"]},
    "d8_block_lattice": {"B": B8, "M": int(M), "min_cyc": int(mn), "lhs_7min": 7 * int(mn),
                         "rhs_2M": 2 * int(M), "ratio": float(ratio), "ok": bool(ok_pure and ok2),
                         "root_float": float(int(M)) ** (1.0 / 8), "pure_check": [ok_pure, msg],
                         "len_R": int(len(R))},
    "note": "B8 = blockdiag(B2,B2,B2,B2); exact integer check 7*min_cyc >= 2*M passes. M=10000 < 12721 target; root=10000^(1/8)=3.16227766.",
}
with open("best_lattice_result.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))
