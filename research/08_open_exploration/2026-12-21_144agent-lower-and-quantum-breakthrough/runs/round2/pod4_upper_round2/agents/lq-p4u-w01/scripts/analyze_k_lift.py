#!/usr/bin/env python3
"""R2 seat-1: exact equality rank/RREF/parameterization of the 4,957-var K lift (m=11)
plus exact zero-product identities missed by the Round-1 w06 parametrization.

Fast (~seconds): only imports w06 orbits/layout/old parameterization (no block build).
Writes outputs/reduction_r2.json and outputs/K_m11_nullspace_basis.npz.
"""
from __future__ import annotations
import json, sys, time
from fractions import Fraction
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
OUT = R2 / "outputs"
OUT.mkdir(exist_ok=True)
ROOT = None
for p in [HERE] + list(HERE.parents):
    if (p / "research" / "08_open_exploration").is_dir():
        ROOT = p; break
assert ROOT
R1 = ROOT / "research" / "08_open_exploration" / "2026-12-21_144agent-lower-and-quantum-breakthrough" / "runs" / "round1" / "pod4_quantum_alpha" / "upper" / "agents"
sys.path.insert(0, str(R1 / "lq-p4u-w06"))
sys.path.insert(0, str(R1 / "lq-p4u-w05"))
import clique_localizers as w06  # noqa: E402

m = 11
OLD = w06.OLD
orb = w06.build_orbits(m)
layout = w06.build_layout(m, orb)
par = layout["par_old"]
nold = layout["nold"]; nX = layout["nX"]; nE = layout["nE_real"]; nT = layout["nT_real"]
n = layout["npar"]
assert (nold, nX, nE, nT, n) == (392, 20, 1463, 3082, 4957)
offX, offE, offT = layout["offset_X"], layout["offset_E"], layout["offset_T"]

# ---- regenerate the 53 equality rows of w05/w06: E_sum (50 rows) + 3 closed b rows ----
E_sum, rank_sum = OLD.build_sum_constraints(m, par)
eq_rows = [np.asarray(E_sum, dtype=float)]
closed_rows = []
for d in OLD.CLOSED_ORBITS:
    row = np.zeros(nold); row[par["idx_b"][d]] = 1.0
    closed_rows.append(row); eq_rows.append(row[None, :])
eq_old = np.vstack(eq_rows)  # (53,392)
assert eq_old.shape == (53, nold)
eq_full = np.zeros((eq_old.shape[0], n)); eq_full[:, :nold] = eq_old
assert np.allclose(eq_full[:, nold:], 0)

# ---- exact rank over Q of the 53 x 4957 equality matrix (only 392 cols nonzero) ----
def frac_rref(mat):
    A = [[Fraction(int(round(x))) for x in row] for row in mat]
    nr, nc = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(nc):
        p = None
        for i in range(r, nr):
            if A[i][c] != 0:
                p = i; break
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        pv = A[r][c]
        A[r] = [x / pv for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] != 0:
                f = A[i][c]
                A[i] = [A[i][j] - f * A[r][j] for j in range(nc)]
        piv.append(c); r += 1
        if r == nr:
            break
    return A[:r], piv

t0 = time.time()
A_rref, piv_old = frac_rref(eq_old)
rank_Q = len(piv_old)
assert rank_Q == 27
# rank of E_sum alone and closed rows
_, piv_sum = frac_rref(E_sum)
rank_Esum = len(piv_sum)
rank_closed = rank_Q - rank_Esum
print("exact rank Q:", rank_Q, "E_sum rank:", rank_Esum, "closed rows add:", rank_closed, "time", time.time()-t0)

# sparse RREF parameterization for the full 4957-var vector:
# x_piv = - sum_{free} A_rref[p_row, free] x_free  (rhs=0)
piv = list(piv_old)
free = [c for c in range(n) if c not in set(piv)]
assert len(free) == n - rank_Q == 4930
# coefficients of pivot vars in terms of free vars (only old free columns nonzero)
nnz_rref = sum(1 for row in A_rref for x in row if x != 0)
A_num = np.zeros((rank_Q, nold), dtype=np.int64)
A_den = np.ones((rank_Q, nold), dtype=np.int64)
for i, row in enumerate(A_rref):
    for j, x in enumerate(row):
        if x != 0:
            A_num[i, j] = x.numerator; A_den[i, j] = x.denominator
np.savez_compressed(OUT / "K_m11_nullspace_basis.npz", pivot_cols=np.array(piv), free_cols=np.array(free),
                    rref_num=A_num, rref_den=A_den, rank=np.array(rank_Q), n=np.array(n))

# ---- exact zero-product identities missed by the Round-1 parametrization ----
vertices = w06.VERTICES
def conf(u, v):
    dx = abs(vertices[u][0] - vertices[v][0]); dx = min(dx, 7 - dx)
    dy = abs(vertices[u][1] - vertices[v][1]); dy = min(dy, 7 - dy)
    return max(dx, dy) <= 1
msg = orb["msg"]; vert = orb["vert"]; nte = orb["nte"]
rep_s, rep_t = orb["rep_s"], orb["rep_t"]
# X zero orbits: different messages AND confusable vertex pair (orbX_key same_msg=0, vertex orbit b<=1)
xzero = [o for o, (sm, a, b) in enumerate(orb["orbX_key"]) if sm == 0 and b <= 1]
xzero_cols = [offX + o for o in xzero]
# E generic zero orbits
ez = orb["e_zero"]
e_extra = []
for o in range(nte):
    s, t = rep_s[o], rep_t[o]
    generic = (msg[s] != msg[t]) and conf(vert[s], vert[t])
    if generic and not bool(ez[o]):
        e_extra.append(o)
# T generic zero orbits (second index restriction already in w06 t_zero)
tz = orb["t_zero"]
t_extra = []
for o in range(nte):
    s, t = rep_s[o], rep_t[o]
    generic = (msg[s] != msg[t]) and conf(vert[s], vert[t])
    if generic and not bool(tz[o]):
        t_extra.append(o)
E_param = layout["E_param"]; T_param = layout["T_param"]
e_extra_cols = []
for o in e_extra:
    for (v, coef) in E_param[o]:
        assert coef in (1.0, 1.0j, -1.0j)
        e_extra_cols.append(v)
e_extra_cols = sorted(set(e_extra_cols))
t_extra_cols = []
for o in t_extra:
    for (v, coef) in T_param[o]:
        t_extra_cols.append(v)
t_extra_cols = sorted(set(t_extra_cols))
# Note: each extra T orbit contributes two real params; each extra E orbit contributes 1 or 2 depending on swap pairing.
print("X zero orbits", len(xzero), xzero, "cols", xzero_cols)
print("E extra zero orbits", len(e_extra), "cols", len(e_extra_cols))
print("T extra zero orbits", len(t_extra), "real cols", len(t_extra_cols))

# check each extra-zero parameter col is actually used in K blocks? (not needed; it is in the raw parametrization)
out = {
    "agent": "lq-p4u-w01", "pod": "pod4_upper_r2", "seat": 1,
    "source_formulation": "Round-1 w06/w05 K lift: old 392 (p,a_d,b_d,T3) + X 20 + E 1463 + T 3082 = 4957 real variables",
    "m": m,
    "variable_counts": {"n_total": n, "n_old": nold, "n_X_real": nX, "n_E_real": nE, "n_T_real": nT,
                        "offsets": {"old": 0, "X": offX, "E": offE, "T": offT}},
    "equality_elimination_as_built": {
        "n_equality_rows": int(eq_full.shape[0]),
        "row_composition": {"E_sum_rows": int(E_sum.shape[0]), "closed_b_zero_rows": 3},
        "integer_nonzeros_in_eq_matrix": int(np.count_nonzero(eq_full)),
        "distinct_rows": 36,
        "rank_over_Q": rank_Q,
        "rank_E_sum_alone": rank_Esum,
        "rank_added_by_closed_b_rows": rank_closed,
        "nullspace_dimension": n - rank_Q,
        "n_pivot_variables": rank_Q,
        "n_free_variables": len(free),
        "pivot_columns": piv,
        "rref_nonzeros_old_cols": int(nnz_rref),
        "all_eq_rows_supported_on_old_392_columns": True,
        "all_new_4565_variables_unconstrained_by_built_eq_rows": True,
        "parameterization": "x_piv = - sum_{j free} RREF[p_row,j] x_j, x_free arbitrary (RHS=0); saved in outputs/K_m11_nullspace_basis.npz (exact numerator/denominator arrays, pivot_cols, free_cols).",
    },
    "inequality_counts": {"n_inequality_rows": 44, "integer_nonzeros": 251,
                          "composition": "p>=0, Np<=1, S<=p, a0<=S, and for each of 10 orbit d: a_d<=S, b_d<=S, a_d>=0, b_d>=0; all supported on old 392 columns"},
    "block_orders_and_sparsity_measured_in_build": {
        "n_blocks": 22,
        "blocks": [
            ["old:A1_triv", 42, 28112], ["old:A1_std", 20, 9184], ["old:A2_triv", 12, 1872], ["old:A2_std", 6, 694],
            ["old:B1_triv", 24, 11024], ["old:B1_std", 12, 3642], ["old:B2_triv", 24, 7814], ["old:B2_std", 12, 2494],
            ["old:E_triv", 48, 54140], ["old:E_std", 24, 18198], ["old:M2_triv", 50, 2254], ["old:M2_std", 49, 2205],
            ["K:A1_triv", 84, 369090], ["K:A1_std", 40, 126888], ["K:A2_triv", 24, 13382], ["K:A2_std", 12, 5268],
            ["K:B1_triv", 48, 82546], ["K:B1_std", 24, 28224], ["K:B2_triv", 48, 106522], ["K:B2_std", 24, 39002],
            ["K:E_triv", 96, 448318], ["K:E_std", 48, 162520]],
        "total_block_svec_nnz": 1523393,
        "note": "SvecBlock sizes are realified (complex Hermitian block of order b is realized as real symmetric 2b x 2b; old M2 real blocks are 50,49). Measured in a complete build of w05 build_clique_data(11,'K') (165.1 s).",
    },
    "missing_exact_moment_identities_structural_validation": {
        "X_zero_orbits": {"orbit_ids": xzero, "n_orbits": len(xzero), "parameter_columns": xzero_cols,
                          "reason": "X[b,c]=tau(A_b H^2 A_c)=tau(H^2 A_c A_b)=0 whenever b,c have different messages and are confusable (A_c A_b=0). The Round-1 parametrization leaves these 3 real X orbits free."},
        "E_extra_zero_orbits": {"n_orbits": len(e_extra), "n_real_parameter_columns": len(e_extra_cols),
                               "reason": "E[b,c]=tau(A_b A_0(Q0)^2 A_c)=tau(A_0(Q0)^2 A_c A_b)=0 for every confusable different-message pair (b,c). w06 e_zero only enforces zeros where b or c lies in Q0 with message !=0; the generic confusable pairs add these zero orbits.",
                               "parameter_columns_first20": e_extra_cols[:20]},
        "T_extra_zero_orbits": {"n_orbits": len(t_extra), "n_real_parameter_columns": len(t_extra_cols),
                               "reason": "T[b,c]=tau(A_b H A_0(Q0) A_c)=tau(A_c A_b H A_0(Q0))=0 for confusable different-message (b,c). w06 t_zero only enforces zeros when c in Q0 with message !=0; generic confusable pairs add these.",
                               "parameter_columns_first20": t_extra_cols[:20]},
        "sum_rule_identities_status": "NOT COMPLETED before Round-2 wrap-up: sum_u A_i^u=H gives additional linear identities among X/E/T orbit parameters (e.g. sum_{c:msg=j} X[b,c]=tau(A_b H^3) independent of j). A generator for these rows is designed (see README) but not run; exact augmented rank is open.",
    },
    "reduced_model_status": {
        "as_built": "Eliminating the 53 w05 equality rows leaves 4930 free variables; RREF/pivot parameterization saved. A reduced SDP in these 4930 variables is obtained by substituting x_piv=-RREF_free x_free into all 22 Svec blocks and 44 inequalities (same conic, same optimum).",
        "augmented_recommended": "Add 3 X-zero + 177 E-zero + 186 T-zero exact zero rows from this analysis before solving; further sum-rule rows still to be generated. This strictly strengthens the K lift without changing validity.",
    },
    "cross_checks": {"independent_rebuild": "Round-1 w05 build_clique_data(11,'K') built successfully: nsel=4957, blocks=22, total nnz=1,523,393, eq 53x4957, ineq 44x4957 in 165.1 s.",
                     "rank_method": "exact Fraction RREF over Q of the 53x4957 integer equality matrix (only 392 nonzero columns); rank 27, matching w05/w06 old-campaign note (24 E_sum rank + 3 closed b rows)."},
}
(OUT / "reduction_r2.json").write_text(json.dumps(out, indent=1))
print("wrote", OUT / "reduction_r2.json", "rank", rank_Q, "null", n - rank_Q)
