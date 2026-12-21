#!/usr/bin/env python3
"""Audit lead O7 coordinate-blocking escape/block certificate, w4 escape lists,
and the scope of w3's Krawczyk validation on O34."""
import sys, os, json, itertools
from fractions import Fraction
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", ".."))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from lib_exact import cycle_adj, rank_mod_p
A7 = cycle_adj(7)
def adj(u, v): return bool(u == v or A7[u, v])
def p3(t): return adj(t[0], t[1]) and adj(t[0], t[2])
def mask(t):
    r = 0
    if adj(t[0], t[1]): r |= 1
    if adj(t[0], t[2]): r |= 2
    if adj(t[1], t[2]): r |= 4
    return r
ALL = list(itertools.product(range(7), repeat=3))
p3off = [t for t in ALL if p3(t) and not (t[0] == t[1] == t[2])]
R = {}
# --- O7 ---
O7 = [(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]
Ws = list(itertools.combinations(range(7), 4))
R["O7"] = {
    "size": len(O7), "all_P3_offdiag": all(p3(t) and not(t[0]==t[1]==t[2]) for t in O7),
    "coordinate_W_blocked": sum(1 for W in Ws if any(set(t) <= set(W) for t in O7)),
    "coordinate_W_total": len(Ws),
    "inclusion_minimal_blocker": all(sum(1 for W in Ws if not any(set(u) <= set(W) for u in [x for x in O7 if x != t])) == 1 for t in O7),
}
M = np.zeros((len(Ws), len(p3off)))
for r, W in enumerate(Ws):
    WS = set(W)
    for j, t in enumerate(p3off):
        if set(t) <= WS: M[r, j] = 1
res = milp(np.ones(len(p3off)), constraints=LinearConstraint(M, 1, np.inf), integrality=np.ones(len(p3off)), bounds=Bounds(0,1), options={"presolve": True})
R["O7"]["milp_min_coordinate_blocker"] = int(round(res.fun)); R["O7"]["milp_status"] = int(res.status)
# escape P3 (phase0 w4 matchings) and F357 (phase1 w4)
with open(os.path.join(ROOT, "phase0", "pod_t_tensor", "agents", "c7-t-w4", "outputs", "p3_degeneration_matchings.json")) as f:
    d3 = json.load(f)
P3edges = [frozenset(tuple(t) for t in D if not (t[0]==t[1]==t[2])) for D in d3["D"]]
with open(os.path.join(ROOT, "phase1", "pod_t_tensor", "agents", "c7-t-w4", "outputs", "enum77_F357.json")) as f:
    d77 = json.load(f)
F77edges = [frozenset(tuple(t) for t in D if not (t[0]==t[1]==t[2])) for D in d77["feasible_D"]]
R["O7"]["escapes_P3_monomial"] = bool(not any(e <= set(O7) for e in P3edges))
R["O7"]["escapes_F357_monomial"] = bool(not any(e <= set(O7) for e in F77edges))
# O7 block certificate
T = {}
for v in range(7): T[(v,v,v)] = Fraction(1)
for t in O7: T[t] = Fraction(1)
blocks = [(0,1,2,5),(3,),(4,),(6,)]
A = [[Fraction(1) if v in bl else Fraction(0) for v in range(7)] for bl in blocks]
C = [[Fraction(0),Fraction(1,2),Fraction(0),Fraction(0),Fraction(0),Fraction(0),Fraction(0)],
     [Fraction(0),Fraction(-1),Fraction(1),Fraction(0),Fraction(0),Fraction(0),Fraction(0)],
     [Fraction(0),Fraction(0),Fraction(0),Fraction(0),Fraction(1),Fraction(0),Fraction(0)],
     [Fraction(1),Fraction(-1,2),Fraction(0),Fraction(0),Fraction(0),Fraction(0),Fraction(0)]]
resT = {(i,j,k): Fraction(0) for i in range(4) for j in range(4) for k in range(4)}
for (a,b,c),v in T.items():
    for i in range(4):
        if A[i][a]==0: continue
        for j in range(4):
            if A[j][b]==0: continue
            for k in range(4):
                if C[k][c]!=0: resT[(i,j,k)] += A[i][a]*A[j][b]*C[k][c]*v
ok = all(resT[(i,i,i)]==1 for i in range(4)) and all(resT[(i,j,k)]==0 for i in range(4) for j in range(4) for k in range(4) if not(i==j==k))
R["O7"]["block_certificate_exact"] = bool(ok)
R["O7"]["block_certificate_diag"] = [str(resT[(i,i,i)]) for i in range(4)]
R["O7"]["block_certificate_offdiag_nonzero"] = sum(1 for k,v in resT.items() if not(k[0]==k[1]==k[2]) and v!=0)
# --- w4 escape77 supports: escape + maximal check ---
with open(os.path.join(ROOT, "phase2", "pod_t_tensor", "agents", "c7-t-w4", "outputs", "escape77_milp.json")) as f:
    e77 = json.load(f)
off70 = [t for t in ALL if any((mask(t)&m)==m for m in (3,5,7)) and not (t[0]==t[1]==t[2])]
bad_escape = 0; maximal_bad = 0; sizes = {}
for rec in e77["supports"]:
    O = set(tuple(t) for t in rec["O"]); sizes[len(O)] = sizes.get(len(O),0)+1
    if any(e <= O for e in F77edges): bad_escape += 1
    # maximal: adding any t in off70\O creates an E_D subset
    if any(any(e <= (O | {t}) for e in F77edges) == False for t in off70 if t not in O):
        # there exists addable t with no E_D created -> not maximal
        maximal_bad += 1
R["escape77_milp"] = {"num_supports": len(e77["supports"]), "size_hist": {str(k): v for k,v in sorted(sizes.items())},
                      "non_escape_supports": bad_escape, "non_maximal_supports": maximal_bad,
                      "all_escape": bad_escape == 0, "all_maximal": maximal_bad == 0}
# --- Krawczyk scope ---
with open(os.path.join(ROOT, "phase2", "pod_t_tensor", "agents", "c7-t-w3", "outputs", "p2_krawczyk.json")) as f:
    kr = json.load(f)
with open(os.path.join(ROOT, "phase2", "pod_v_verify", "c7-v-w3", "outputs", "audit_krawczyk.json")) as f:
    ka = json.load(f)
R["krawczyk_audit"] = {
    "w3_status": {fam: v.get("status") for fam, v in kr["families"].items()},
    "w3_claim": "validated Krawczyk inclusion is said to prove existence of a full (A,B,C) solution of (AxBxC)T=D4 (hence Q(T)>=4)",
    "actual_scope": "w3 Krawczyk is on a 36x36 square subsystem (36 selected equations, 20 variables fixed); full system has 64 equations / 56 symmetric variables.",
    "podv_audit": ka,
    "conclusion": "Krawczyk PASS certifies a root of the 36-equation selected subsystem only; the remaining 28 equations are NOT enforced. PodV's audit shows the square-subsystem solution leaves unselected residual ~1e-6 (not <1e-10). Therefore the full D4<=T claim for O34 is NOT proved by this Krawczyk run; O34 remains numeric-only pending another exact/certified argument.",
}
with open(os.path.join(OUT, "audit_O7_escape_krawczyk.json"), "w") as f:
    json.dump(R, f, indent=1)
print(json.dumps(R, indent=1)[:4000])
