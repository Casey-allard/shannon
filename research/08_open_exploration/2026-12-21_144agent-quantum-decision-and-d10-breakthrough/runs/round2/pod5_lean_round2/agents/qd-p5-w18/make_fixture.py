#!/usr/bin/env python3
"""Deterministic rational_farkas fixture (4 equations? no: L=3, 3 PSD blocks, 2 free vars)."""
import json, hashlib
from fractions import Fraction as F

def rat(q, d=None):
    q = F(q) if d is None else F(q, d)
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"

def mat_dense(M):
    return [[rat(x) for x in row] for row in M]

# equations k=0..2, multipliers y = (1, -1/2, 1/3)
y = [F(1), F(-1,2), F(1,3)]
rhs = [F(1), F(3), F(0)]
# free variables F0, F1 with y . F_v = 0
free = [
    {"name": "z0", "coeffs": [rat(0), rat(2), rat(3)]},
    {"name": "z1", "coeffs": [rat(1), rat(0), rat(-3)]},
]

def sym2(a,b,c):
    return [[a,b],[b,c]]

def I2(): return sym2(F(1),F(0),F(1))
def J2(): return sym2(F(1),F(2),F(0))
def K2(): return sym2(F(0),F(1),F(0))

# Desired S_b = sum_k y_k C_{b,k}
S = {
    "B0": sym2(F(2),F(1),F(2)),
    "B1": sym2(F(1),F(1),F(1)),
    "B2": [[F(1)]],
}
# C_{b,1}, C_{b,2} chosen; C_{b,0} := S_b - y1*C1 - y2*C2
C1 = {"B0": I2(), "B1": I2(), "B2": [[F(2)]]}
C2 = {"B0": J2(), "B1": K2(), "B2": [[F(3)]]}
def sub(A,B): return [[A[i][j]-B[i][j] for j in range(len(A))] for i in range(len(A))]
def scal(q,A): return [[q*A[i][j] for j in range(len(A))] for i in range(len(A))]
def add(A,B): return [[A[i][j]+B[i][j] for j in range(len(A))] for i in range(len(A))]

blocks = []
for name,n in [("B0",2),("B1",2),("B2",1)]:
    C0 = sub(sub(S[name], scal(y[1], C1[name])), scal(y[2], C2[name]))
    blocks.append({
        "name": name,
        "size": n,
        "constraint_coeffs": [mat_dense(C0), mat_dense(C1[name]), mat_dense(C2[name])],
    })
system = {"psd_blocks": blocks, "rhs": [rat(x) for x in rhs], "free_variables": free}
def cjson(o):
    return json.dumps(o, sort_keys=True, separators=(",",":"), ensure_ascii=True, allow_nan=False).encode()
def h(o): return hashlib.sha256(cjson(o)).hexdigest()

# non-identity reconstruction map: reduced_y=(1,1/3), y = map @ reduced_y
red_y = [rat(1), rat(1,3)]
map_rows = [[rat(1),rat(0)], [rat(0),rat(-3,2)], [rat(0),rat(1)]]
manifest = {
    "manifest_kind": "rational_farkas",
    "claim_id": "pod5r2-qd-p5-w18-fixture",
    "claim_type": "exclusion_certificate",
    "system": system,
    "certificate": {
        "kind": "infeasibility_farkas",
        "claimed_dual_objective": rat(sum(y[k]*rhs[k] for k in range(3))),
        "claimed_margin": rat(-sum(y[k]*rhs[k] for k in range(3))),
    },
    "reconstruction": {
        "map": map_rows,
        "reduced_y": red_y,
        "system_sha256": h(system),
        "blocks_sha256": h(blocks),
        "equations_sha256": h({"rhs": system["rhs"], "free_variables": free}),
    },
}
from pathlib import Path
Path("fixture_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
print("y=", [rat(x) for x in y], "y.rhs=", rat(sum(y[k]*rhs[k] for k in range(3))))
print("S=", {k:[[rat(x) for x in r] for r in v] for k,v in S.items()})
print("C0=", {b["name"]: b["constraint_coeffs"][0] for b in blocks})
