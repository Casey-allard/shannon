#!/usr/bin/env python3
"""w10 read-only structural probe + tiny CLARABEL dual-sign check (CPU only).

Reads prior alpha-star NPA result JSONs read-only; writes only
probe_output.json in this directory.  No solvers other than CLARABEL for the
toy SDP (cvxpy is used only for that toy check).
"""
from __future__ import annotations

import json
import math
import os
import sys
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[7]  # .../shannon
assert (ROOT / "research").is_dir(), ROOT
OLD = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq"
CLOSE = ROOT / "research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close"

OUT = {"checks": [], "notes": []}
def rec(name, ok, detail=None):
    e = {"name": name, "pass": bool(ok)}
    if detail is not None:
        e["detail"] = detail
    OUT["checks"].append(e)
    print(("PASS " if ok else "FAIL ") + name + ("" if detail is None else f" :: {detail}"))
    return bool(ok)


def load(p):
    with open(p, "r", encoding="utf-8") as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------
# 1. Read-only audit of prior result JSONs
# ---------------------------------------------------------------------------
d_sdp = load(CLOSE / "results/npa2_sdp.json")
d_ver = load(CLOSE / "results/npa2_verify.json")
d_probe = load(OLD / "results/npa_probe.json")

rec("close_verify_summary_38_pass_0_fail",
    d_ver["summary"]["n_checks"] == 38 and d_ver["summary"]["n_pass"] == 38 and d_ver["summary"]["n_fail"] == 0,
    d_ver["summary"])

bc = d_sdp["counts"]
npar_found = bc["counts"]["11"]["npar"]
rec("degree3_npar_found_392", npar_found == 392, {"npar": npar_found,
    "n_level1": bc["counts"]["11"]["n_level1"], "n_third_real": bc["counts"]["11"]["n_third_real"]})
bs = d_sdp["expected_block_sizes"]
rec("degree3_10_blocks_total_112",
    bs["sizes"] == [21, 10, 6, 3, 12, 6, 12, 6, 24, 12] and sum(bs["sizes"]) == 112 and len(bs["sizes"]) == 10,
    {"sizes": bs["sizes"], "sum": sum(bs["sizes"])})
m10 = d_sdp["m10_sanity"]["CLARABEL_max_p"]
rec("degree3_m10_status_optimal_inaccurate", m10["status"] == "optimal_inaccurate", {"status": m10["status"]})
rec("degree3_m10_p_about_1_over_49", abs(m10.get("objective_p", 0) - 1/49) < 1e-7,
    {"objective_p": m10.get("objective_p")})
cl11 = d_sdp["m11"]["CLARABEL_unscaled_max_p"]
rec("degree3_m11_clarabel_failed_not_certificate",
    cl11["status"] in ("solver_error", "infeasible_inaccurate", None) or cl11.get("status") not in ("optimal",),
    {"status": cl11.get("status"), "warnings": cl11.get("warnings", [])[:1]})
scs = d_sdp["m11"]["fixed_p_SCS"]
rec("degree3_m11_scs_only_near_feasible",
    scs["0.0005"]["residuals"]["block_min_eigs"]["E_triv"]["min_eig"] < 0
    and abs(scs["0.0005"]["residuals"]["p"] - 0.0005) < 1e-12,
    {"p": scs["0.0005"]["residuals"]["p"], "min_block_eig": scs["0.0005"]["residuals"]["block_min_eigs"]["E_triv"]["min_eig"],
     "note": "negative eigenvalue means not exact feasible; SCS status is not a proof"})

lvl1 = d_probe["level1_moment_relaxation"]
rec("level1_full_dim_540_m11", lvl1["full_unreduced_moment_matrix_dim_m11"] == 540,
    {"dim": lvl1["full_unreduced_moment_matrix_dim_m11"]})
rec("level1_threshold_about_theta_sq", abs(lvl1["lp_subfamily"]["m_star"] - 11.006915699018135) < 1e-9,
    {"m_star": lvl1["lp_subfamily"]["m_star"]})

# ---------------------------------------------------------------------------
# 2. Independent graph / symmetry / orbit counts for C7 strong C7
# ---------------------------------------------------------------------------
V = [(x, y) for x in range(7) for y in range(7)]
def n7(x):
    return min(x % 7, (-x) % 7)
def conf(u, v):
    return n7(v[0] - u[0]) <= 1 and n7(v[1] - u[1]) <= 1
closed = [[conf(u, v) for v in V] for u in V]
rec("graph_N49_closed_nbh_9_ordered_441_edges_196",
    len(V) == 49 and all(sum(r) == 9 for r in closed)
    and sum(sum(r) for r in closed) == 441
    and sum(1 for i in range(49) for j in range(i + 1, 49) if closed[i][j]) == 196)

# D4 action r(x,y)=(-y,x), s(x,y)=(x,-y)
def act(g, u):
    x, y = u
    if g == 0: return (x, y)
    if g == 1: return ((-y) % 7, x)
    if g == 2: return ((-x) % 7, (-y) % 7)
    if g == 3: return (y, (-x) % 7)
    if g == 4: return (x, (-y) % 7)
    if g == 5: return (y, x)            # r*s? r(s(x,y))=r(x,-y)=(y,x)
    if g == 6: return ((-x) % 7, y)
    if g == 7: return ((-y) % 7, (-x) % 7)
    raise ValueError(g)
# group closure of actions as permutations
perms = [tuple(V.index(act(g, u)) for u in V) for g in range(8)]
perm_set = set(perms)
comp_ok = all(tuple(p[q[i]] for i in range(49)) in perm_set for p in perms for q in perms)
rec("d4_order_8_closed", len(perm_set) == 8 and comp_ok)

# fixed points of each D4 element and isotypic multiplicities (character table)
fix = [sum(1 for i in range(49) if p[i] == i) for p in perms]
# identify classes: e=g0, r^2=g2, r/r^3 = g1,g3, reflections g4..g7
# character values: A1=(1,1,1,1,1), A2=(1,1,1,-1,-1), B1=(1,1,-1,1,-1), B2=(1,1,-1,-1,1), E=(2,-2,0,0,0)
# order classes in list: e, r, r2, r3, s, rs, r2s, r3s with fix counts calculated instead of assumed
chi = {
    "A1": [1, 1, 1, 1, 1, 1, 1, 1],
    "A2": [1, 1, 1, 1, -1, -1, -1, -1],
    "B1": [1, -1, 1, -1, 1, -1, 1, -1],
    "B2": [1, -1, 1, -1, -1, 1, -1, 1],
    "E":  [2, 0, -2, 0, 0, 0, 0, 0],
}
# Determine class assignment robustly: verify chi are characters via orthogonality first
inner = {}
for a in chi:
    for b in chi:
        inner[(a, b)] = sum(chi[a][g] * chi[b][g] for g in range(8)) / 8.0
rec("d4_character_table_orthonormal", all(abs(inner[(a, b)] - (1.0 if a == b else 0.0)) < 1e-12 for a in chi for b in chi))
# for E at reflections take 0; at rotations g1,g3 = 0? E char at r, r3 = 0? D4 E character: e=2, r2=-2, r,r3=0, reflections=0. yes.
mults = {name: round(sum(chi[name][g] * fix[g] for g in range(8)) / 8.0) for name in chi}
rec("d4_multiplicities_10_3_6_6_12",
    [mults["A1"], mults["A2"], mults["B1"], mults["B2"], mults["E"]] == [10, 3, 6, 6, 12],
    {"fix": fix, "multiplicities": mults,
     "dim_check": mults["A1"] + mults["A2"] + mults["B1"] + mults["B2"] + 2 * mults["E"]})

# ordered pair orbits under Aut = translations + D4 on difference
def canon_diff(d):
    return min(act(g, d) for g in range(8))
orbits = {}
for d in V:
    c = canon_diff(d)
    orbits[c] = orbits.get(c, 0) + 1
counts = [orbits[c] for c in sorted(orbits)]
reps = sorted(orbits)
rec("pair_orbits_10_counts_1_4_4_4_4_8_8_4_8_4",
    len(orbits) == 10 and counts == [1, 4, 4, 4, 4, 8, 8, 4, 8, 4],
    {"reps": reps, "counts": counts})
closed_orb = {canon_diff(d) for d in V if n7(d[0]) <= 1 and n7(d[1]) <= 1}
rec("closed_pair_orbits_three", len(closed_orb) == 3, {"closed_orbits": sorted(closed_orb)})

# ordered vertex triple orbits: translate u to 0, pair (v-u, w-u) modulo D4
def canon_triple(d1, d2):
    return min((act(g, d1), act(g, d2)) for g in range(8))
def cyc_key(d1, d2):
    return tuple(sorted((canon_triple(d1, d2),
                         canon_triple(((d2[0]-d1[0]) % 7, (d2[1]-d1[1]) % 7), ((-d1[0]) % 7, (-d1[1]) % 7)),
                         canon_triple(((-d2[0]) % 7, (-d2[1]) % 7), ((d1[0]-d2[0]) % 7, (d1[1]-d2[1]) % 7)))))
keys_vo = set()
keys_cy = set()
rev_fixed_same = set()
rev_fixed_dist = set()
VO_KEYS = []
for d1 in V:
    for d2 in V:
        k = canon_triple(d1, d2)
        VO_KEYS.append((k, d1, d2))
        keys_vo.add(k)
        keys_cy.add(cyc_key(d1, d2))
rec("vertex_triple_orbits_325", len(keys_vo) == 325, {"VO": len(keys_vo)})
rec("cyclic_vertex_triple_orbits_109", len(keys_cy) == 109, {"CY": len(keys_cy)})

# reversal-fixed cyclic orbits and zero-product orbit counts
def in_closed_pair(d):
    return n7(d[0]) <= 1 and n7(d[1]) <= 1
cyc_map = {}
for k in keys_cy:
    cyc_map[k] = k
# build canonical representative per cyc key
cyc_reps = {}
for d1 in V:
    for d2 in V:
        k = cyc_key(d1, d2)
        if k not in cyc_reps:
            cyc_reps[k] = (d1, d2)
fixed_same = 0
zero_dist = 0
for k, (d1, d2) in cyc_reps.items():
    # reversal (u,v,w)->(w,v,u): set w=0; d1'=v-w=d1-d2, d2'=u-w=-d2
    rk = cyc_key(((d1[0]-d2[0]) % 7, (d1[1]-d2[1]) % 7), ((-d2[0]) % 7, (-d2[1]) % 7))
    if rk == k:
        fixed_same += 1
    if in_closed_pair(d1) or in_closed_pair(((d2[0]-d1[0]) % 7, (d2[1]-d1[1]) % 7)) or in_closed_pair(d2):
        zero_dist += 1
# two-equal family: canonical ordered pair orbits under reversal (u,v,w)->(v,u,w) (swap first two)
# VO_KEYS keyed by canonical (d1,d2); for rep, reversal: translate v to 0 -> (-d1, d2-d1)
vo_reps = {}
for k, d1, d2 in VO_KEYS:
    vo_reps.setdefault(k, (d1, d2))
fixed_two = 0
zero_two = 0
for k, (d1, d2) in vo_reps.items():
    rk = canon_triple(((-d1[0]) % 7, (-d1[1]) % 7), ((d2[0]-d1[0]) % 7, (d2[1]-d1[1]) % 7))
    if rk == k:
        fixed_two += 1
    # zero if v~w or w~u; translate u=0: v=d1, w=d2 -> closed(d2-d1) or closed(d2)
    if in_closed_pair(((d2[0]-d1[0]) % 7, (d2[1]-d1[1]) % 7)) or in_closed_pair(d2):
        zero_two += 1
rec("family_counts_vo325_cy109_rev_fixed_37_37",
    fixed_same == 37 and fixed_two == 37 and len(keys_vo) == 325 and len(keys_cy) == 109,
    {"fixed_same_or_dist": fixed_same, "fixed_two": fixed_two})
rec("zero_product_orbit_kills_117_55",
    zero_two == 117 and zero_dist == 55,
    {"zero_two_of_325": zero_two, "zero_dist_of_109": zero_dist})
nthird = 109 + (325 - zero_two) + (109 - zero_dist)
rec("nonzero_third_params_371_plus_21_eq_392",
    109 + (325 - zero_two) + (109 - zero_dist) == 371 and nthird == 371 and nthird + 21 == 392,
    {"same": 109, "two": 325 - zero_two, "dist": 109 - zero_dist})

# ---------------------------------------------------------------------------
# 3. Toy CLARABEL SDP: empirical primal/dual sign convention (CVXPY)
# ---------------------------------------------------------------------------
try:
    import cvxpy as cp
    p = cp.Variable()
    B = cp.bmat([[1.0, p], [p, 1.0]])
    con_psd = B >> 0
    con_nn = p >= 0
    prob = cp.Problem(cp.Maximize(p), [con_psd, con_nn])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    Y = np.asarray(con_psd.dual_value, dtype=float)
    z = np.asarray(con_nn.dual_value, dtype=float).ravel()
    pstar = float(p.value)
    trYC = float(np.trace(Y @ np.eye(2)))          # <Y,C>, C=I
    trYA = float(np.trace(Y @ np.array([[0., 1.], [1., 0.]])))  # <Y,A>, A=[[0,1],[1,0]]
    toy = {
        "solver": "CLARABEL",
        "cvxpy_status": prob.status,
        "primal_objective": pstar,
        "psd_dual_Y": Y.tolist(),
        "ineq_dual_z": z.tolist(),
        "trace_YC": trYC,
        "trace_YA": trYA,
        "Y_min_eig": float(np.linalg.eigvalsh(0.5 * (Y + Y.T))[0]),
        "z": z.tolist(),
        "convention_notes": (
            "Primal: max p s.t. B(p)=C+pA=[[1,p],[p,1]] >> 0 (plus convention C+pA), p >= 0, opt p*=1. "
            "Empirically CVXPY dual Y=con_psd.dual_value has <Y,A>=-1 (NOT +1), <Y,C>=Tr(Y)=1 >= p*. "
            "So for plus-convention blocks C+sum x_i A_i >> 0 the valid upper-bound dual uses "
            "<Y,A_i>=-c_i; using +c_i would be the sign trap."
        ),
    }
    # assert the relation we expect under the plus convention C+xA: Y PSD, <Y,A> == -c = -1,
    # upper bound <Y,C> == 1 >= p*, inequality dual z >= 0.
    ok = (prob.status in ("optimal", "optimal_inaccurate")
          and abs(pstar - 1.0) < 1e-7 and trYC >= pstar - 1e-7
          and abs(trYC - 1.0) < 1e-6 and abs(trYA + 1.0) < 1e-6
          and toy["Y_min_eig"] >= -1e-8 and z[0] >= -1e-8)
    rec("toy_clarabel_plus_convention_dual_A_equals_minus_c", ok, toy)
    OUT["toy_sdp_dual_convention"] = toy
except Exception as exc:  # pragma: no cover
    rec("toy_clarabel_plus_convention_dual_A_equals_minus_c", False, {"exception": f"{type(exc).__name__}: {exc}"})

OUT["summary"] = {
    "n_checks": len(OUT["checks"]),
    "n_pass": sum(1 for c in OUT["checks"] if c["pass"]),
    "n_fail": sum(1 for c in OUT["checks"] if not c["pass"]),
}
with open(HERE / "probe_output.json", "w", encoding="utf-8") as fh:
    json.dump(OUT, fh, indent=2)
print("SUMMARY", OUT["summary"])
print("wrote", HERE / "probe_output.json")
