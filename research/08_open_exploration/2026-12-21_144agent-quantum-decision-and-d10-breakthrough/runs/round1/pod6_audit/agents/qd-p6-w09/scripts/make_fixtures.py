#!/usr/bin/env python3
"""Deterministically generate the qd-p6-w09 adversarial fixture suite.

Fixtures target checks/verify_rational_farkas.py v1.0.1 (manifest_kind
"rational_farkas"; sha256 37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232).
Expected verdicts are mathematical ground truth, not a
recording of the current verifier's behaviour.  Each generated fixture is
cross-checked against the independent exact reference semantics in
rf_fixture_lib.py; generation fails if any expectation disagrees.

Run (from anywhere):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/make_fixtures.py
"""
from __future__ import annotations

import copy
import hashlib
import json
import shutil
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
FIX = ROOT / "fixtures"
SUPPORT = FIX / "support"
sys.path.insert(0, str(HERE))

import rf_fixture_lib as rf  # noqa: E402

enc = rf.enc
enc_vec = rf.enc_vec
enc_mat = rf.enc_mat
canonical_json = rf.canonical_json
canonical_sha256 = rf.canonical_sha256
system_hashes = rf.system_hashes

TEN30 = 10 ** 30

# ---------------------------------------------------------------------------
# Basic builders (system / manifest / reconstruction)
# ---------------------------------------------------------------------------

def sys_obj(blocks, rhs, free_vars=None):
    """blocks: [(name, size, [raw symmetric matrices])]; rhs: raw rational list."""
    out_blocks = []
    for name, size, coeffs in blocks:
        out_blocks.append({
            "name": name,
            "size": size,
            "constraint_coeffs": [enc_mat(c) if isinstance(c, list) else c for c in coeffs],
        })
    out = {"psd_blocks": out_blocks, "rhs": enc_vec(rhs)}
    if free_vars is None:
        out["free_variables"] = []
    elif isinstance(free_vars, list):
        out["free_variables"] = [{"name": n, "coeffs": enc_vec(c)} for n, c in free_vars]
    else:
        out["free_variables"] = free_vars
    return out


def identity_rows(L):
    return [[1 if i == j else 0 for j in range(L)] for i in range(L)]


def rec_for(system, map_rows, reduced_y):
    hs = system_hashes(system)
    return {
        "map": [enc_vec(row) for row in map_rows],
        "reduced_y": enc_vec(reduced_y),
        **hs,
    }


def farkas_manifest(claim_id, system, y_full, *, map_rows=None, reduced_y=None,
                    cert_extra=None, claim_type="exclusion_certificate"):
    L = len(system["rhs"])
    if map_rows is None:
        map_rows = identity_rows(L)
    if reduced_y is None:
        reduced_y = list(y_full)
    cert = {"kind": "infeasibility_farkas"}
    if cert_extra:
        cert.update(cert_extra)
    return {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "system": system,
        "certificate": cert,
        "reconstruction": rec_for(system, map_rows, reduced_y),
    }


def feas_manifest(claim_id, system, cert_blocks, free_values=None,
                  claim_type="feasibility_certificate", cert_extra=None):
    L = len(system["rhs"])
    cert = {"kind": "feasibility_primal",
            "blocks": {k: (v if isinstance(v, dict) else enc_mat(v))
                       for k, v in cert_blocks.items()}}
    if free_values is not None:
        cert["free_values"] = enc_vec(free_values)
    if cert_extra:
        cert.update(cert_extra)
    return {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "system": system,
        "certificate": cert,
        "reconstruction": rec_for(system, identity_rows(L), [0] * L),
    }


def mat_neg(A):
    return [[-x for x in row] for row in A]


def mat_identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def mat_diag(ds):
    n = len(ds)
    return [[ds[i] if i == j else 0 for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------
# Catalog
# ---------------------------------------------------------------------------

CATALOG = []


def pretty(obj):
    return json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False) + "\n"


def emit(name, manifest_or_text, expected, category, rationale, *,
         raw=False, known_anomaly=None):
    path = FIX / (name + ".json")
    if raw:
        assert isinstance(manifest_or_text, str)
        path.write_text(manifest_or_text, encoding="utf-8")
    else:
        path.write_text(pretty(manifest_or_text), encoding="utf-8")
    CATALOG.append({
        "id": name,
        "file": f"fixtures/{name}.json",
        "expected": expected,
        "expected_accepted": expected == "accept",
        "category": category,
        "rationale": rationale,
        "known_verifier_anomaly": known_anomaly,
    })


def resign_system(m):
    """Recompute reconstruction hashes after a (valid-structure) system edit."""
    m["reconstruction"].update(rf.system_hashes(m["system"]))
    return m


# ---------------------------------------------------------------------------
# Reusable exact toy systems
# ---------------------------------------------------------------------------

I2 = [[1, 0], [0, 1]]
SX = [[0, 1], [1, 0]]
SYS_PD = sys_obj([("X", 2, [I2, SX])], [1, 2])

# The PSD/non-PSD matrices that expose the symmetric_psd_evidence defect.
M_IND3 = [[2, -1, 2], [-1, 2, 0], [2, 0, 2]]            # det = -2, diag (2,2,2)
M_PSD3 = [[2, 1, 1], [1, 2, 2], [1, 2, 2]]             # PSD rank 2, diag (2,2,2)
M_IND4 = [[1, 1, 1, 1], [1, 2, 1, 0], [1, 1, 1, 0], [1, 0, 0, 2]]  # minor(0,2,3)=-1
M_PSD4 = [[3, 0, 1, 1], [0, 2, 1, 1], [1, 1, 1, 1], [1, 1, 1, 1]]  # PSD (principal minors >=0)
M_PD3_CHAIN = [[2, 1, 0], [1, 2, 1], [0, 1, 2]]
M_IND3_PIVOT = [[1, 2, 0], [2, 1, 0], [0, 0, 1]]       # classic negative second pivot -3

# Sanity: the constructed matrices have the claimed PSD status.
assert not rf.all_principal_minors_nonnegative(M_IND3)
assert rf.all_principal_minors_nonnegative(M_PSD3)
assert not rf.all_principal_minors_nonnegative(M_IND4)
assert rf.all_principal_minors_nonnegative(M_PSD4)
assert rf.all_principal_minors_nonnegative(M_PD3_CHAIN)
assert not rf.all_principal_minors_nonnegative(M_IND3_PIVOT)
assert rf.all_principal_minors_nonnegative(I2)

S2 = SYS_PD


def base_valid():
    return farkas_manifest(
        "base_valid", copy.deepcopy(S2), [3, -2],
        cert_extra={
            "y": enc_vec([3, -2]),
            "claimed_dual_objective": enc(-1),
            "claimed_margin": enc(1),
        },
    )


def system_with_block_x(size, coeffs, rhs, free_vars=None):
    return sys_obj([("X", size, coeffs)], rhs, free_vars)


# ===========================================================================
# MUST-ACCEPT FIXTURES (mathematical ground truth: accepted == True)
# ===========================================================================

def emit_accepts():
    # --- Farkas infeasibility, exact rational toy SDPs ---------------------
    emit("accept_farkas_2x2_pd", base_valid(),
         "accept", ["farkas", "exact_2x2_pd"],
         "System <I,X>=1, <sigma_x,X>=2 with X 2x2 PSD is infeasible. "
         "y=(3,-2): S=3I-2*sigma_x=[[3,-2],[-2,3]] is positive definite, "
         "y.rhs=3*1-2*2=-1<0. Exact Farkas obstruction.")

    sys_sing = sys_obj([("X", 2, [I2, SX])], [1, 2])
    emit("accept_farkas_2x2_singular_slack",
         farkas_manifest("accept_farkas_2x2_singular_slack", sys_sing, [2, -2],
                         cert_extra={"claimed_dual_objective": enc(-2),
                                     "claimed_margin": enc(2)}),
         "accept", ["farkas", "singular_psd", "zero_pivot_tail"],
         "Same system. y=(2,-2): S=2(I-sigma_x)=[[2,-2],[-2,2]] is PSD rank 1 "
         "(trailing zero pivot); y.rhs=2-4=-2<0. Singular PSD S must be accepted.")

    # Reduced map R=1 < L=3 with a redundant repeated constraint.
    sys_red = sys_obj([("X", 2, [I2, SX, I2])], [1, 2, 1])
    emit("accept_farkas_reduced_map_r1",
         farkas_manifest("accept_farkas_reduced_map_r1", sys_red, [3, -2, -1],
                         map_rows=[[3], [-2], [-1]], reduced_y=[1],
                         cert_extra={"claimed_dual_objective": enc(-2),
                                     "claimed_margin": enc(2)}),
         "accept", ["farkas", "reduced_map"],
         "L=3 equations, reduced_y length R=1, map column (3,-2,-1); "
         "y_full=map@reduced_y=(3,-2,-1) gives S=3I-2*sigma_x-I=2(I-sigma_x) PSD "
         "and y.rhs=3-4-1=-2<0.")

    emit("accept_farkas_scalar_1x1",
         farkas_manifest("accept_farkas_scalar_1x1",
                         sys_obj([("x", 1, [[[-1]]])], [1]), [-1]),
         "accept", ["farkas", "scalar_1x1"],
         "-x=1 with x>=0: y=-1 gives S=1 PSD and y.rhs=-1<0.")

    sys_fv = sys_obj([("x", 1, [[[-1]], [[0]]])], [1, 0], free_vars=[("z", [1, 1])])
    emit("accept_farkas_free_variable_stationary",
         farkas_manifest("accept_farkas_free_variable_stationary", sys_fv, [-1, 1]),
         "accept", ["farkas", "free_variable"],
         "Equations -x+z=1 and z=0. y=(-1,1): S=1 PSD, obj=-1<0, and "
         "sum_k y_k F_{z,k}=-1+1=0 exactly (free-variable stationarity).")

    M = M_PD3_CHAIN
    emit("accept_farkas_3x3_pd_chain",
         farkas_manifest("accept_farkas_3x3_pd_chain",
                         sys_obj([("X", 3, [mat_neg(M)])], [1]), [-1]),
         "accept", ["farkas", "exact_3x3_pd"],
         "M=[[2,1,0],[1,2,1],[0,1,2]] is PD (Sylvester pivots 2,3/2,4/3). "
         "System <-M,X>=1 is infeasible; y=-1 gives S=M PSD, y.rhs=-1<0.")

    sys_two = sys_obj([("X1", 2, [I2, SX]), ("X2", 2, [I2, SX])], [1, 2])
    emit("accept_farkas_two_blocks_pd",
         farkas_manifest("accept_farkas_two_blocks_pd", sys_two, [3, -2]),
         "accept", ["farkas", "multi_block"],
         "Two 2x2 PSD blocks; y=(3,-2) yields S_b=[[3,-2],[-2,3]] PD in BOTH "
         "blocks, y.rhs=-1<0.")

    emit("accept_farkas_two_blocks_singular",
         farkas_manifest("accept_farkas_multi_block_singular", sys_two, [2, -2]),
         "accept", ["farkas", "multi_block", "singular_psd"],
         "Same two-block system. y=(2,-2) yields S_b=2(I-sigma_x) PSD rank 1 "
         "in both blocks; y.rhs=-2<0.")

    emit("accept_farkas_weights_factor",
         farkas_manifest("accept_farkas_weights_factor", sys_two, [2, -2],
                         cert_extra={"psd_factors": {
                             "X1": {"weights": enc_vec([2]), "vectors": [enc_vec([1, -1])]},
                             "X2": {"weights": enc_vec([2]), "vectors": [enc_vec([1, -1])]},
                         }}),
         "accept", ["farkas", "psd_factor_weights_vectors"],
         "S_b=2(I-sigma_x)=2*[1,-1]^T[1,-1] in each block; explicit "
         "weights/vectors factorization matches S_b exactly.")

    L_factor = [[1, 0], [Fraction(-2, 3), 1]]
    D_factor = [3, Fraction(5, 3)]
    emit("accept_farkas_ldl_factor",
         farkas_manifest("accept_farkas_ldl_factor", copy.deepcopy(S2), [3, -2],
                         cert_extra={"psd_factors": {
                             "X": {"L": enc_mat(L_factor), "D": enc_vec(D_factor)},
                         }}),
         "accept", ["farkas", "psd_factor_ldl"],
         "S=[[3,-2],[-2,3]]=L diag(3,5/3) L^T with L=[[1,0],[-2/3,1]]; "
         "explicit rational LDL^T identity holds exactly.")

    # Huge integers (beyond float64 exactness).
    N = TEN30
    sys_big = {
        "psd_blocks": [{
            "name": "X", "size": 2,
            "constraint_coeffs": [[[N, 0], [0, N]], [[0, N], [N, 0]]],
        }],
        "rhs": [N, 2 * N],
        "free_variables": [],
    }
    emit("accept_farkas_huge_integers",
         farkas_manifest("accept_farkas_huge_integers", sys_big, [3, -2],
                         map_rows=identity_rows(2), reduced_y=[3, -2],
                         cert_extra={"claimed_dual_objective": enc(-N),
                                     "claimed_margin": enc(N)}),
         "accept", ["farkas", "exact_bigint"],
         "All constraints scaled by 10^30 as JSON integers. y=(3,-2): "
         "S=10^30[[3,-2],[-2,3]] PSD, y.rhs=-10^30<0. Tests arbitrary-precision "
         "exactness (float64 loses the low digits).")

    # Accepted string grammar: leading '+', non-reduced fractions, leading zeros.
    sys_str = sys_obj(
        [("X", 2, [[["+1", "0"], ["0", "003/001"]],
                   [["0", "+10/10"], ["1", "0"]]])],
        ["+1", "2/1"],
    )
    emit("accept_farkas_rational_string_grammar",
         farkas_manifest("accept_farkas_rational_string_grammar", sys_str, [3, -2],
                         map_rows=[["1", "0"], ["0", "1"]],
                         reduced_y=["+6/2", "-4/2"],
                         cert_extra={"claimed_dual_objective": "-3/3",
                                     "claimed_margin": "+2/2"}),
         "accept", ["farkas", "rational_grammar_positive"],
         "Same certificate written with accepted grammar forms: '+1', "
         "'003/001', '+10/10', '+6/2', '+2/2'. Must be accepted with the "
         "same exact value as accept_farkas_2x2_pd.")

    # Zero slack matrix S=0 (all pivots zero) is PSD.
    emit("accept_farkas_zero_slack",
         farkas_manifest("accept_farkas_zero_slack",
                         sys_obj([("x", 1, [[[1]], [[-1]]])], [1, -2]), [1, 1]),
         "accept", ["farkas", "zero_slack"],
         "Equations x=1, -x=-2 are inconsistent. y=(1,1): S=1-1=0 (PSD), "
         "y.rhs=1-2=-1<0. Zero matrix is PSD.")

    emit("accept_farkas_zero_slack_empty_factor",
         farkas_manifest("accept_farkas_zero_slack_empty_factor",
                         sys_obj([("x", 1, [[[1]], [[-1]]])], [1, -2]), [1, 1],
                         cert_extra={"psd_factors": {
                             "x": {"weights": [], "vectors": []}}}),
         "accept", ["farkas", "zero_slack", "psd_factor_empty_sum"],
         "S=0 represented by the empty weighted rank-one sum (weights=vectors=[]); "
         "must be accepted.")

    emit("accept_farkas_leading_zero_pivot",
         farkas_manifest("accept_farkas_leading_zero_pivot",
                         sys_obj([("X", 2, [[[0, 0], [0, -2]]])], [1]), [-1]),
         "accept", ["farkas", "singular_psd", "zero_pivot_lead"],
         "y=-1 gives S=diag(0,2) PSD with a leading zero pivot; system "
         "-2*X22=1 is infeasible for X>=0.")

    tiny = Fraction(1, TEN30)
    emit("accept_farkas_tiny_negative_objective",
         farkas_manifest("accept_farkas_tiny_negative_objective",
                         sys_obj([("x", 1, [[[-1]]])], [tiny]), [-1],
                         cert_extra={"claimed_dual_objective": enc(-tiny),
                                     "claimed_margin": enc(tiny)}),
         "accept", ["farkas", "tiny_margin", "exactness"],
         "y=-1 gives S=1 PSD and y.rhs=-10^-30<0, margin 10^-30. Any strictly "
         "negative rational objective is a valid Farkas certificate; no "
         "float tolerance or arbitrary minimum margin may be imposed.")

    # --- Farkas accepts that expose the PSD-elimination defect --------------
    emit("accept_farkas_3x3_psd",
         farkas_manifest("accept_farkas_3x3_psd",
                         sys_obj([("X", 3, [mat_neg(M_PSD3)])], [1]), [-1]),
         "accept", ["farkas", "exact_3x3_psd", "regression_v101_psd_fix"],
         "S=M=[[2,1,1],[1,2,2],[1,2,2]] is PSD (all principal minors >=0: "
         "leading minors 2,3,0; exact LDL d=(2,3/2,0)). y=-1 gives S=M and "
         "y.rhs=-1<0. VALID certificate, but v1.0.0 symmetric_psd_evidence "
         "corrupts the pivot row and falsely rejects.",
         known_anomaly=None)

    emit("accept_farkas_3x3_psd_with_ldl_factor",
         farkas_manifest("accept_farkas_3x3_psd_with_ldl_factor",
                         sys_obj([("X", 3, [mat_neg(M_PSD3)])], [1]), [-1],
                         cert_extra={"psd_factors": {"X": {
                             "L": enc_mat([[1, 0, 0],
                                            [Fraction(1, 2), 1, 0],
                                            [Fraction(1, 2), 1, 1]]),
                             "D": enc_vec([2, Fraction(3, 2), 0]),
                         }}}),
         "accept", ["farkas", "exact_3x3_psd", "psd_factor_ldl", "regression_v101_psd_fix"],
         "Same PSD slack S=M with an explicit exact factorization "
         "M=L diag(2,3/2,0) L^T, L=[[1,0,0],[1/2,1,0],[1/2,1,1]]. Even a "
         "correct explicit PSD proof is rejected because the independent "
         "elimination check is buggy.",
         known_anomaly=None)

    emit("accept_farkas_4x4_psd",
         farkas_manifest("accept_farkas_4x4_psd",
                         sys_obj([("X", 4, [mat_neg(M_PSD4)])], [1]), [-1]),
         "accept", ["farkas", "exact_4x4_psd", "regression_v101_psd_fix"],
         "S=[[3,0,1,1],[0,2,1,1],[1,1,1,1],[1,1,1,1]] is PSD: every principal "
         "minor is >=0 and it is a limit of PD matrices (rank 3). y=-1 gives "
         "S PSD and y.rhs=-1<0. VALID certificate; v1.0.0 falsely rejects.",
         known_anomaly=None)

    # --- Feasibility primal certificates -----------------------------------
    sys_toy = sys_obj([("X", 2, [[[1, 0], [0, -1]]])], [1])
    emit("accept_feasibility_toy_x_ge_1",
         feas_manifest("accept_feasibility_toy_x_ge_1", sys_toy,
                       {"X": [[1, 0], [0, 0]]}),
         "accept", ["feasibility", "toy_x_ge_1"],
         "min 3x s.t. x>=1 encoded as X=diag(x,s)>=0, <diag(1,-1),X>=1. "
         "X=diag(1,0) is feasible, so optimum primal value 3 is attained at "
         "X*=diag(1,0) (see accept_farkas_toy_optimum_sublevel_* for the dual "
         "lower-bound half).")

    emit("accept_feasibility_toy_x_ge_1_strict",
         feas_manifest("accept_feasibility_toy_x_ge_1_strict", copy.deepcopy(sys_toy),
                       {"X": [[2, 0], [0, 1]]}),
         "accept", ["feasibility", "toy_x_ge_1"],
         "Same system, X=diag(2,1): x-s=1 exactly, strictly positive definite "
         "feasible point (not optimum).")

    sys_psd2 = sys_obj([("X", 2, [I2, SX])], [2, 1])
    emit("accept_feasibility_psd_block_2x2",
         feas_manifest("accept_feasibility_psd_block_2x2", sys_psd2,
                       {"X": [[1, Fraction(1, 2)], [Fraction(1, 2), 1]]}),
         "accept", ["feasibility", "psd_block", "interior_pd"],
         "Small PSD block example: X=[[1,1/2],[1/2,1]] is positive definite "
         "(det=3/4), tr(X)=2 and 2*X12=1: both equations satisfied exactly.")

    sys_psd2r = sys_obj([("X", 2, [I2, SX])], [2, 2])
    emit("accept_feasibility_psd_block_2x2_rank1",
         feas_manifest("accept_feasibility_psd_block_2x2_rank1", sys_psd2r,
                       {"X": [[1, 1], [1, 1]]}),
         "accept", ["feasibility", "psd_block", "rank1_singular"],
         "X=[[1,1],[1,1]] is PSD rank 1; tr(X)=2 and 2*X12=2. Singular "
         "feasibility block must be accepted.")

    sys_fv2 = sys_obj([("x", 1, [[[-1]]])], [1], free_vars=[("z", [1])])
    emit("accept_feasibility_free_variable",
         feas_manifest("accept_feasibility_free_variable", sys_fv2,
                       {"x": [[0]]}, free_values=[1]),
         "accept", ["feasibility", "free_variable"],
         "-x+z=1 with x>=0 and free z; x=0, z=1 satisfies the equation exactly.")

    sys_two1 = sys_obj([("x", 1, [[[1]]]), ("s", 1, [[[1]]])], [3])
    emit("accept_feasibility_two_blocks_1x1",
         feas_manifest("accept_feasibility_two_blocks_1x1", sys_two1,
                       {"x": [[3]], "s": [[0]]}),
         "accept", ["feasibility", "multi_block"],
         "x+s=3 with x,s>=0; x=3,s=0 feasible.")

    emit("accept_feasibility_psd_3x3",
         feas_manifest("accept_feasibility_psd_3x3",
                       sys_obj([("X", 3, [mat_identity(3)])], [6]),
                       {"X": M_PSD3}),
         "accept", ["feasibility", "exact_3x3_psd", "regression_v101_psd_fix"],
         "X=M=[[2,1,1],[1,2,2],[1,2,2]] is PSD with tr(X)=6, satisfying "
         "<I3,X>=6. VALID primal certificate; v1.0.0 falsely rejects.",
         known_anomaly=None)

    emit("accept_feasibility_psd_4x4",
         feas_manifest("accept_feasibility_psd_4x4",
                       sys_obj([("X", 4, [mat_identity(4)])], [7]),
                       {"X": M_PSD4}),
         "accept", ["feasibility", "exact_4x4_psd", "regression_v101_psd_fix"],
         "X=[[3,0,1,1],[0,2,1,1],[1,1,1,1],[1,1,1,1]] is PSD with trace 7, "
         "satisfying <I4,X>=7. VALID primal certificate; v1.0.0 falsely rejects.",
         known_anomaly=None)

    # --- Exact rational dual optimality for min 3x s.t. x>=1 ----------------
    # Primal feasible point X=diag(1,0) has value <C,X>=3 (above).  A dual
    # lower bound is proven by Farkas infeasibility of the sublevel system
    # <diag(1,-1),X>=1 and <C,X>=3-delta with C=diag(3,0), delta>0 rational.
    for delta_name, delta in (("1e-6", Fraction(1, 10 ** 6)), ("tiny", Fraction(1, 10 ** 30))):
        delta_rhs2 = Fraction(3) - delta
        sys_sub = sys_obj(
            [("X", 2, [[[1, 0], [0, -1]], [[3, 0], [0, 0]]])],
            [1, delta_rhs2],
        )
        # y1=-3, y2=1: S = -3*diag(1,-1) + 1*diag(3,0) = diag(0,3) PSD;
        # y.rhs = -3 + (3-delta) = -delta < 0.
        emit(f"accept_farkas_toy_optimum_sublevel_{delta_name}",
             farkas_manifest(f"accept_farkas_toy_optimum_sublevel_{delta_name}",
                             sys_sub, [-3, 1],
                             cert_extra={"claimed_dual_objective": enc(-delta),
                                         "claimed_margin": enc(delta)}),
             "accept", ["farkas", "toy_x_ge_1", "rational_dual"],
             f"Dual lower-bound half for min 3x s.t. x>=1: the LP dual y=(y1,y2) "
             f"with S=diag(y1+3*y2,-y1)=diag(0,3)>=0, y1=-3,y2=1, certifies "
             f"infeasibility of the sublevel <C,X>=3-delta (delta={delta_name}). "
             f"Together with the primal feasible X=diag(1,0) of value 3, the "
             f"optimum is squeezed to [3-delta,3]; delta can be any positive "
             f"rational, so the exact optimum is 3. Margin 10^-30 version also "
             f"tests exact arithmetic.")

    # --- Sparse symmetric coefficient encoding (v1.0.1) ---------------------
    sys_sp = sys_obj([("X", 2, [{"sparse": [[0, 0, -1], [1, 1, -2]]}])], [1])
    emit("accept_farkas_sparse_coefficients",
         farkas_manifest("accept_farkas_sparse_coefficients", sys_sp, [-1]),
         "accept", ["farkas", "sparse_coefficients"],
         "C={'sparse':[[0,0,-1],[1,1,-2]]} encodes C=-diag(1,2). y=-1 gives "
         "S=diag(1,2) PSD and y.rhs=-1<0; sparse unspecified entries are zero.")

    sys_sp2 = sys_obj([("X", 2, [{"sparse": [[0, 0, -3], [0, 1, 2], [1, 1, -3]]}])], [1])
    emit("accept_farkas_sparse_offdiagonal",
         farkas_manifest("accept_farkas_sparse_offdiagonal", sys_sp2, [-1]),
         "accept", ["farkas", "sparse_coefficients"],
         "C={'sparse':[[0,0,-3],[0,1,2],[1,1,-3]]} (upper-triangular entry "
         "[0,1,2] sets C[0][1]=C[1][0]=2) encodes -[[3,-2],[-2,3]]. y=-1 gives "
         "S=[[3,-2],[-2,3]] PSD, y.rhs=-1<0.")

    emit("accept_feasibility_sparse_block",
         feas_manifest("accept_feasibility_sparse_block", copy.deepcopy(sys_toy),
                       {"X": {"sparse": [[0, 0, 1]]}}),
         "accept", ["feasibility", "sparse_coefficients"],
         "Feasibility block X=diag(1,0) written as {'sparse':[[0,0,1]]}; "
         "<diag(1,-1),X>=1 exactly and X PSD.")

    # --- External system reference + coherent reduced system ---------------
    payload_obj = sys_obj([("X", 2, [I2, SX])], [1, 2])
    payload_path = SUPPORT / "system_ref_payload.json"
    payload_path.write_text(pretty(payload_obj), encoding="utf-8")
    payload_bytes = payload_path.read_bytes()
    m_ext = farkas_manifest("accept_farkas_external_system_ref", payload_obj, [3, -2])
    m_ext["system"] = {"path": "support/system_ref_payload.json",
                       "sha256": hashlib.sha256(payload_bytes).hexdigest()}
    emit("accept_farkas_external_system_ref", m_ext,
         "accept", ["farkas", "external_system_ref"],
         "System supplied by relative path 'support/system_ref_payload.json' with "
         "matching raw-file sha256. Must load, hash and accept exactly like the "
         "inline equivalent.")

    # Coherent reduced_system: one aggregated equation <S,X>=-1, R=1 map
    # y_full = [[3],[-2]] * y_red(=1) = (3,-2), same S=3I-2*sigma_x PSD.
    S_agg = [[3, -2], [-2, 3]]
    reduced_sys = sys_obj([("X", 2, [S_agg])], [-1])
    m_red = farkas_manifest("accept_farkas_reduced_system_and_map",
                            copy.deepcopy(payload_obj), [3, -2],
                            map_rows=[[3], [-2]], reduced_y=[1],
                            cert_extra={"claimed_dual_objective": enc(-1),
                                        "claimed_margin": enc(1)})
    m_red["reduced_system"] = reduced_sys
    m_red["reconstruction"]["reduced_system_sha256"] = system_hashes(reduced_sys)["system_sha256"]
    emit("accept_farkas_reduced_system_and_map", m_red,
         "accept", ["farkas", "reduced_map", "reduced_system"],
         "Reduced 1-equation system <3I-2*sigma_x,X>=-1 with multiplier 1 maps "
         "via map=[[3],[-2]] to full y=(3,-2). Also supplies reduced_system and "
         "its matching reconstruction.reduced_system_sha256.")


# ===========================================================================
# MUST-REJECT FIXTURES (mathematical ground truth: accepted == False)
# ===========================================================================

def emit_rejects():
    B = base_valid()
    sys_two = sys_obj([("X1", 2, [I2, SX]), ("X2", 2, [I2, SX])], [1, 2])

    def fresh():
        return copy.deepcopy(B)

    # ------------------------------------------------------------------
    # 1. Floats / non-exact rational encodings
    # ------------------------------------------------------------------
    sys = sys_obj([("X", 2, [I2, SX])], ["1.0", "2"])
    emit("reject_float_string_rhs",
         farkas_manifest("reject_float_string_rhs", sys, [3, -2]),
         "reject", ["rational_encoding", "float_string"],
         "rhs[0] is the float string '1.0'; exact rationals only.")
    sys = sys_obj([("X", 2, [[["1.0", "0"], ["0", "1"]], SX])], [1, 2])
    emit("reject_float_string_coefficient",
         farkas_manifest("reject_float_string_coefficient", sys, [3, -2]),
         "reject", ["rational_encoding", "float_string"],
         "constraint coefficient is '1.0' (float string).")
    emit("reject_float_string_scientific",
         farkas_manifest("reject_float_string_scientific",
                         sys_obj([("x", 1, [[["-1e0"]]])], [1]), [-1]),
         "reject", ["rational_encoding", "float_string"],
         "coefficient '-1e0' is an exponential float string.")
    sys = sys_obj([("x", 1, [[[Fraction(-3, 2)]]])], [1])
    # exact system encoded as strings; replace one coefficient with JSON float
    sys_float = sys_obj([("X", 2, [I2, SX])], [1.0, 2])
    emit("reject_json_float_number_rhs",
         farkas_manifest("reject_json_float_number_rhs", sys_float, [3, -2]),
         "reject", ["rational_encoding", "json_float"],
         "rhs[0] is the JSON float 1.0, not an integer or rational string.")
    sys_fc = sys_obj([("x", 1, [[[-1.0]]])], [1])
    emit("reject_json_float_number_coefficient",
         farkas_manifest("reject_json_float_number_coefficient", sys_fc, [-1]),
         "reject", ["rational_encoding", "json_float"],
         "constraint coefficient is JSON float -1.0.")
    m = fresh(); m["certificate"]["claimed_margin"] = "1.0"
    emit("reject_float_string_claimed_margin", m, "reject", ["rational_encoding", "float_string"],
         "claimed_margin is the float string '1.0'.")
    m = fresh(); m["certificate"]["claimed_dual_objective"] = "-1.0"
    emit("reject_float_string_claimed_objective", m, "reject", ["rational_encoding", "float_string"],
         "claimed_dual_objective is the float string '-1.0'.")
    m = fresh(); m["certificate"]["claimed_margin"] = 1.0
    emit("reject_json_float_number_claimed_margin", m, "reject", ["rational_encoding", "json_float"],
         "claimed_margin is a JSON float 1.0.")
    m = fresh(); m["certificate"]["y"] = [3.0, -2]
    emit("reject_json_float_number_explicit_y", m, "reject", ["rational_encoding", "json_float"],
         "certificate.y[0] is JSON float 3.0.")
    m = fresh(); m["reconstruction"]["map"][0][0] = 1.0
    emit("reject_json_float_number_map_entry", m, "reject", ["rational_encoding", "json_float"],
         "reconstruction.map[0][0] is JSON float 1.0.")
    m = fresh(); m["reconstruction"]["reduced_y"][0] = 3.0
    emit("reject_json_float_number_reduced_y", m, "reject", ["rational_encoding", "json_float"],
         "reconstruction.reduced_y[0] is JSON float 3.0.")
    emit("reject_json_float_number_factor_weight",
         farkas_manifest("reject_json_float_number_factor_weight",
                         sys_obj([("X", 2, [I2, SX])], [1, 2]), [2, -2],
                         cert_extra={"psd_factors": {"X": {
                             "weights": [2.0], "vectors": [[1, -1]]}}}),
         "reject", ["rational_encoding", "json_float", "psd_factor"],
         "psd_factors weight is JSON float 2.0.")
    emit("reject_float_string_factor_D",
         farkas_manifest("reject_float_string_factor_D",
                         sys_obj([("X", 2, [I2, SX])], [1, 2]), [3, -2],
                         cert_extra={"psd_factors": {"X": {
                             "L": [[1, 0], ["-2/3", 1]], "D": ["3.0", "5/3"]}}}),
         "reject", ["rational_encoding", "float_string", "psd_factor"],
         "psd_factors D[0] is the float string '3.0'.")
    # Raw scientific literal 1e0 in an otherwise hash-consistent manifest.
    sys_sci = sys_obj([("X", 2, [I2, SX])], [1.0, 2])
    m_sci = farkas_manifest("reject_raw_scientific_literal_1e0", sys_sci, [3, -2])
    text_sci = canonical_json(m_sci).replace('"rhs":[1.0,"2"]', '"rhs":[1e0,"2"]', 1)
    assert "1e0" in text_sci
    emit("reject_raw_scientific_literal_1e0", text_sci, "reject",
         ["rational_encoding", "json_float", "raw_text"],
         "Raw JSON number 1e0 parses to float 1.0; rejected as non-rational "
         "(canonical hash still matches because 1e0 -> 1.0).", raw=True)

    # ------------------------------------------------------------------
    # 2. Zero / negative denominators and malformed rational strings
    # ------------------------------------------------------------------
    sys = sys_obj([("X", 1, [[["1/0"]]])], [1])
    emit("reject_zero_denominator_coefficient",
         farkas_manifest("reject_zero_denominator_coefficient", sys, [-1]),
         "reject", ["rational_encoding", "zero_denominator"],
         "coefficient '1/0' has zero denominator.")
    sys = sys_obj([("x", 1, [[[-1]]])], ["0/0"])
    emit("reject_zero_over_zero_rhs",
         farkas_manifest("reject_zero_over_zero_rhs", sys, [-1]),
         "reject", ["rational_encoding", "zero_denominator"],
         "rhs '0/0' has zero denominator.")
    sys = sys_obj([("X", 1, [[["1/-2"]]])], [1])
    emit("reject_negative_denominator_coefficient",
         farkas_manifest("reject_negative_denominator_coefficient", sys, [-1]),
         "reject", ["rational_encoding", "negative_denominator"],
         "coefficient '1/-2' has a negative denominator.")
    m = fresh(); m["reconstruction"]["reduced_y"] = ["3", "2/-1"]
    emit("reject_negative_denominator_reduced_y", m, "reject",
         ["rational_encoding", "negative_denominator"],
         "reduced_y[1]='2/-1' has a negative denominator.")
    for nm, bad in (("leading_space", " 1"), ("trailing_space", "1 "),
                    ("leading_decimal_point", ".5"), ("hex", "0x1"),
                    ("underscore", "1_0"), ("unicode_digits", "\u0661"),
                    ("nan_string", "NaN"), ("inf_string", "Infinity"),
                    ("minus_inf_string", "-Infinity")):
        sys = sys_obj([("X", 2, [I2, SX])], [bad, "2"])
        emit(f"reject_rational_string_{nm}",
             farkas_manifest(f"reject_rational_string_{nm}", sys, [3, -2]),
             "reject", ["rational_encoding", "malformed_string"],
             f"rhs[0]={bad!r} is not in the exact rational grammar "
             f"^[+-]?[0-9]+(/[0-9]+)?$ with positive denominator.")
    sys = sys_obj([("X", 2, [I2, SX])], [True, "2"])
    emit("reject_bool_as_rational_rhs",
         farkas_manifest("reject_bool_as_rational_rhs", sys, [3, -2]),
         "reject", ["rational_encoding", "bool"],
         "rhs[0]=true is a JSON boolean, not an integer rational.")
    sys = sys_obj([("X", 2, [I2, SX])], [None, "2"])
    emit("reject_null_as_rational_rhs",
         farkas_manifest("reject_null_as_rational_rhs", sys, [3, -2]),
         "reject", ["rational_encoding", "null"],
         "rhs[0]=null is not a rational.")

    # ------------------------------------------------------------------
    # 3. Raw JSON hygiene: NaN/Infinity literals, duplicate keys, truncation
    # ------------------------------------------------------------------
    base_text = canonical_json(B)
    assert '"rhs":["1","2"]' in base_text
    assert '"claimed_margin":"1"' in base_text
    assert '"claim_id":"base_valid"' in base_text
    assert '"free_variables":[]' in base_text
    assert '"claimed_dual_objective":"-1"' in base_text
    assert '"reduced_y":["3","-2"]' in base_text
    assert '"name":"X"' in base_text

    emit("reject_raw_nan_literal_certificate",
         base_text.replace('"claimed_margin":"1"', '"claimed_margin":NaN', 1),
         "reject", ["json_hygiene", "nan_raw"], "Raw NaN JSON literal.", raw=True)
    emit("reject_raw_infinity_literal_certificate",
         base_text.replace('"claimed_margin":"1"', '"claimed_margin":Infinity', 1),
         "reject", ["json_hygiene", "inf_raw"], "Raw Infinity JSON literal.", raw=True)
    emit("reject_raw_neg_infinity_literal_certificate",
         base_text.replace('"claimed_margin":"1"', '"claimed_margin":-Infinity', 1),
         "reject", ["json_hygiene", "inf_raw"], "Raw -Infinity JSON literal.", raw=True)
    emit("reject_raw_nan_literal_system_rhs",
         base_text.replace('"rhs":["1","2"]', '"rhs":[NaN,"2"]', 1),
         "reject", ["json_hygiene", "nan_raw"], "Raw NaN literal inside system rhs.", raw=True)
    emit("reject_raw_overflow_1e309",
         base_text.replace('"rhs":["1","2"]', '"rhs":[1e309,"2"]', 1),
         "reject", ["json_hygiene", "overflow_float"],
         "Raw 1e309 overflows to +inf float; not a rational and hashes become "
         "non-canonicalisable.", raw=True)
    emit("reject_raw_duplicate_top_level_key",
         base_text.replace('"claim_id":"base_valid"',
                           '"claim_id":"base_valid","claim_id":"base_valid"', 1),
         "reject", ["json_hygiene", "duplicate_key"],
         "Duplicate top-level 'claim_id' key; strict JSON reader must reject.", raw=True)
    emit("reject_raw_duplicate_system_key",
         base_text.replace('"free_variables":[]',
                           '"free_variables":[],"free_variables":[]', 1),
         "reject", ["json_hygiene", "duplicate_key"],
         "Duplicate 'free_variables' key inside system object.", raw=True)
    emit("reject_raw_duplicate_certificate_key",
         base_text.replace('"claimed_dual_objective":"-1"',
                           '"claimed_dual_objective":"-1","claimed_dual_objective":"-1"', 1),
         "reject", ["json_hygiene", "duplicate_key"],
         "Duplicate 'claimed_dual_objective' key inside certificate object.", raw=True)
    emit("reject_raw_duplicate_reconstruction_key",
         base_text.replace('"reduced_y":["3","-2"]',
                           '"reduced_y":["3","-2"],"reduced_y":["3","-2"]', 1),
         "reject", ["json_hygiene", "duplicate_key"],
         "Duplicate 'reduced_y' key inside reconstruction object.", raw=True)
    emit("reject_raw_duplicate_block_key",
         base_text.replace('"name":"X"', '"name":"X","name":"X"', 1),
         "reject", ["json_hygiene", "duplicate_key"],
         "Duplicate 'name' key inside a psd_blocks entry.", raw=True)
    emit("reject_raw_truncated_json", base_text[:-20], "reject",
         ["json_hygiene", "malformed_json"], "Truncated JSON manifest.", raw=True)
    emit("reject_raw_top_level_array", "[1,2,3]", "reject",
         ["json_hygiene", "top_level_type"], "Top-level JSON value is an array.", raw=True)
    emit("reject_raw_top_level_string", '"rational_farkas"', "reject",
         ["json_hygiene", "top_level_type"], "Top-level JSON value is a string.", raw=True)

    # ------------------------------------------------------------------
    # 4. Top-level / claim type / certificate kind structure
    # ------------------------------------------------------------------
    m = fresh(); m["manifest_kind"] = "farkas"
    emit("reject_manifest_kind_wrong", m, "reject", ["structure", "manifest_kind"],
         "manifest_kind is 'farkas', not 'rational_farkas'.")
    m = fresh(); del m["manifest_kind"]
    emit("reject_missing_manifest_kind", m, "reject", ["structure", "missing_field"],
         "manifest_kind missing.")
    m = fresh(); del m["claim_id"]
    emit("reject_missing_claim_id", m, "reject", ["structure", "missing_field"],
         "claim_id missing.")
    m = fresh(); m["claim_id"] = ""
    emit("reject_empty_claim_id", m, "reject", ["structure", "claim_id"],
         "claim_id is the empty string.")
    m = fresh(); m["claim_id"] = "   "
    emit("reject_whitespace_claim_id", m, "reject", ["structure", "claim_id"],
         "claim_id is whitespace only.")
    m = fresh(); m["claim_type"] = "theorem"
    emit("reject_claim_type_unknown", m, "reject", ["structure", "claim_type"],
         "claim_type 'theorem' is not one of exclusion_certificate, "
         "feasibility_certificate, diagnostic.")
    m = fresh(); del m["claim_type"]
    emit("reject_missing_claim_type", m, "reject", ["structure", "missing_field"],
         "claim_type missing.")
    m = fresh(); del m["system"]
    emit("reject_missing_system", m, "reject", ["structure", "missing_field"],
         "system missing.")
    m = fresh(); m["system"] = []
    emit("reject_system_not_object", m, "reject", ["structure", "system_type"],
         "system is a list, not an object.")
    m = fresh(); del m["certificate"]
    emit("reject_missing_certificate", m, "reject", ["structure", "missing_field"],
         "certificate missing.")
    m = fresh(); del m["reconstruction"]
    emit("reject_missing_reconstruction", m, "reject", ["reconstruction", "missing_field"],
         "reconstruction object missing (no map, no reduced_y, no hashes).")
    m = fresh(); m["certificate"]["kind"] = "farkas"
    emit("reject_certificate_kind_unknown", m, "reject", ["structure", "certificate_kind"],
         "certificate.kind 'farkas' is unknown.")
    m = fresh(); m["certificate"] = []
    emit("reject_certificate_not_object", m, "reject", ["structure", "certificate_kind"],
         "certificate is a list, not an object.")
    m = fresh(); m["claim_type"] = "feasibility_certificate"
    emit("reject_claim_type_exclusion_kind_mismatch", m, "reject",
         ["structure", "claim_type_mismatch"],
         "claim_type feasibility_certificate paired with infeasibility_farkas kind.")
    m = feas_manifest("x", sys_obj([("x", 1, [[[1]]])], [1]), {"x": [[1]]})
    m["claim_type"] = "exclusion_certificate"
    emit("reject_claim_type_feasibility_kind_mismatch", m, "reject",
         ["structure", "claim_type_mismatch"],
         "claim_type exclusion_certificate paired with feasibility_primal kind.")
    m = fresh(); m["certificate"]["kind"] = "feasibility_primal"
    emit("reject_claim_type_mismatch_inverse", m, "reject",
         ["structure", "claim_type_mismatch"],
         "exclusion_certificate with feasibility_primal kind.")

    # ------------------------------------------------------------------
    # 5. System structure and dimension mismatches
    # ------------------------------------------------------------------
    m = fresh(); del m["system"]["rhs"]
    emit("reject_system_missing_rhs", m, "reject", ["system_structure", "missing_field"],
         "system.rhs missing.")
    m = fresh(); del m["system"]["psd_blocks"]
    emit("reject_system_missing_psd_blocks", m, "reject", ["system_structure", "missing_field"],
         "system.psd_blocks missing.")
    sys_nf = copy.deepcopy(S2); del sys_nf["free_variables"]
    emit("reject_system_missing_free_variables",
         farkas_manifest("reject_system_missing_free_variables", sys_nf, [3, -2]),
         "reject", ["system_structure", "missing_field"],
         "system.free_variables key missing (parse_system requires it even "
         "though system_hashes uses .get).")
    sys = {"psd_blocks": [{"name": "X", "size": 1, "constraint_coeffs": []}],
           "rhs": [], "free_variables": []}
    emit("reject_system_rhs_empty",
         {"manifest_kind": "rational_farkas", "claim_id": "reject_system_rhs_empty",
          "claim_type": "exclusion_certificate", "system": sys,
          "certificate": {"kind": "infeasibility_farkas"},
          "reconstruction": rec_for(sys, [], [])},
         "reject", ["system_structure", "dimension"],
         "rhs is empty: no equations; must be rejected.")
    m = fresh(); m["system"]["rhs"] = "-1"
    emit("reject_rhs_not_list", m, "reject", ["system_structure", "dimension"],
         "rhs is a scalar string, not a list.")
    sys = sys_obj([("X", 2, [I2, SX])], ["1"])
    emit("reject_rhs_length_coeff_mismatch",
         farkas_manifest("reject_rhs_length_coeff_mismatch", sys, [3]),
         "reject", ["system_structure", "dimension"],
         "rhs has L=1 but block lists 2 constraint coefficient matrices.")
    sys = sys_obj([("X", 2, [[[1, 0, 0], [0, 1, 0], [0, 0, 1]]])], [1])
    emit("reject_coeff_matrix_shape_mismatch",
         farkas_manifest("reject_coeff_matrix_shape_mismatch", sys, [-1]),
         "reject", ["system_structure", "dimension"],
         "block size 2 but constraint_coeffs matrix is 3x3.")
    sys = {"psd_blocks": [{"name": "X", "size": 2,
                           "constraint_coeffs": [[1, 0, 0, 1]]}],
           "rhs": ["1"], "free_variables": []}
    emit("reject_coeff_matrix_flat_list",
         farkas_manifest("reject_coeff_matrix_flat_list", sys, [-1]),
         "reject", ["system_structure", "dimension"],
         "constraint coefficient matrix supplied as flat list [1,0,0,1].")
    for nm, size in (("zero", 0), ("negative", -1), ("float", 2.0), ("bool", True), ("string", "2")):
        sys = {"psd_blocks": [{"name": "X", "size": size,
                               "constraint_coeffs": [[[ -1 if size in (1, -1) else "0" ]]] if False else []}],
               "rhs": ["1"], "free_variables": []}
        # give a structurally plausible list; parse rejects on size first
        emit(f"reject_block_size_{nm}",
             {"manifest_kind": "rational_farkas", "claim_id": f"reject_block_size_{nm}",
              "claim_type": "exclusion_certificate", "system": sys,
              "certificate": {"kind": "infeasibility_farkas"},
              "reconstruction": rec_for(sys, [[1]], [-1])},
             "reject", ["system_structure", "block_size"],
             f"psd_blocks[0].size={size!r} is not a positive Python int.")
    sys = {"psd_blocks": [], "rhs": ["1"], "free_variables": []}
    emit("reject_psd_blocks_empty",
         {"manifest_kind": "rational_farkas", "claim_id": "reject_psd_blocks_empty",
          "claim_type": "exclusion_certificate", "system": sys,
          "certificate": {"kind": "infeasibility_farkas"},
          "reconstruction": rec_for(sys, [[1]], [-1])},
         "reject", ["system_structure", "dimension"],
         "psd_blocks is empty.")
    sys = sys_obj([("X", 1, [[[-1]]]), ("X", 1, [[[-1]]])], [1])
    emit("reject_duplicate_block_names",
         farkas_manifest("reject_duplicate_block_names", sys, [1]),
         "reject", ["system_structure", "duplicate_name"],
         "Two psd_blocks entries share the name 'X'.")
    sys = sys_obj([("x", 1, [[[-1]]])], [1], free_vars=[("z", [0]), ("z", [0])])
    emit("reject_duplicate_free_variable_names",
         farkas_manifest("reject_duplicate_free_variable_names", sys, [1]),
         "reject", ["system_structure", "duplicate_name"],
         "Two free_variables entries share the name 'z'.")
    sys = sys_obj([("x", 1, [[[-1]]])], [1])
    sys["free_variables"] = [{"coeffs": [0]}]
    emit("reject_free_variable_missing_name",
         farkas_manifest("reject_free_variable_missing_name", sys, [1]),
         "reject", ["system_structure", "free_variable"],
         "free variable object has no name.")
    sys = sys_obj([("x", 1, [[[-1]]])], [1], free_vars=[("", [0])])
    emit("reject_free_variable_empty_name",
         farkas_manifest("reject_free_variable_empty_name", sys, [1]),
         "reject", ["system_structure", "free_variable"],
         "free variable name is empty.")
    sys = {"psd_blocks": [{"name": "x", "size": 1, "constraint_coeffs": [[[-1]]]}],
           "rhs": ["1"],
           "free_variables": [{"name": "z", "coeffs": [0, 0]}]}
    emit("reject_free_variable_coeffs_length_mismatch",
         farkas_manifest("reject_free_variable_coeffs_length_mismatch", sys, [1]),
         "reject", ["system_structure", "dimension"],
         "free variable coeffs length 2 differs from L=1.")
    sys = {"psd_blocks": [{"name": "x", "size": 1, "constraint_coeffs": [[[-1]]]}],
           "rhs": ["1"], "free_variables": [{"name": "z", "coeffs": 0}]}
    emit("reject_free_variable_coeffs_not_list",
         farkas_manifest("reject_free_variable_coeffs_not_list", sys, [1]),
         "reject", ["system_structure", "free_variable"],
         "free variable coeffs is a scalar, not a list.")
    sys = sys_obj([("", 1, [[[-1]]])], [1])
    emit("reject_block_name_empty",
         farkas_manifest("reject_block_name_empty", sys, [1]),
         "reject", ["system_structure", "block_name"],
         "block name is empty.")
    sys = sys_obj([("X", 1, [[[-1]]])], [1]); del sys["psd_blocks"][0]["name"]
    emit("reject_block_missing_name",
         farkas_manifest("reject_block_missing_name", sys, [1]),
         "reject", ["system_structure", "block_name"],
         "block object has no name.")
    sys = sys_obj([("X", 1, [[[-1]]])], [1]); del sys["psd_blocks"][0]["constraint_coeffs"]
    emit("reject_block_missing_constraint_coeffs",
         farkas_manifest("reject_block_missing_constraint_coeffs", sys, [1]),
         "reject", ["system_structure", "missing_field"],
         "block has no constraint_coeffs.")
    sys = sys_obj([("X", 2, [I2])], [1, 2])
    emit("reject_constraint_coeffs_length_mismatch",
         farkas_manifest("reject_constraint_coeffs_length_mismatch", sys, [3, -2]),
         "reject", ["system_structure", "dimension"],
         "L=2 equations (rhs length 2) but block provides only one coefficient matrix.")

    # ------------------------------------------------------------------
    # 5b. Sparse symmetric coefficient encoding: malformed inputs (v1.0.1)
    # ------------------------------------------------------------------
    def sparse_sys(sparse_value, size=2, name="reject_sparse"):
        return farkas_manifest(name, sys_obj([("X", size, [sparse_value])], [1]),
                               [-1] if size == 2 else [-1])

    for nm, val, why in (
        ("duplicate_entry", {"sparse": [[0, 1, -1], [0, 1, -1]]}, "duplicate (i,j)"),
        ("lower_triangle_entry", {"sparse": [[1, 0, -1]]}, "i>j lower-triangle entry"),
        ("negative_index", {"sparse": [[-1, 0, -1]]}, "negative index"),
        ("index_out_of_range", {"sparse": [[0, 2, -1]]}, "index j=n out of range"),
        ("index_float", {"sparse": [[0.0, 0, -1]]}, "float index 0.0"),
        ("index_bool", {"sparse": [[False, 0, -1]]}, "bool index false"),
        ("index_string", {"sparse": [["0", 0, -1]]}, "string index '0'"),
        ("entry_wrong_length", {"sparse": [[0, 0]]}, "entry with 2 elements"),
        ("entry_not_list", {"sparse": ["abc"]}, "string entry instead of [i,j,r]"),
        ("entries_not_list", {"sparse": 5}, "sparse payload is not a list"),
        ("value_float_string", {"sparse": [[0, 0, "-1.0"]]}, "float string value"),
        ("value_json_float", {"sparse": [[0, 0, -1.0]]}, "JSON float value"),
        ("value_zero_denominator", {"sparse": [[0, 0, "-1/0"]]}, "zero denominator"),
        ("value_bool", {"sparse": [[0, 0, True]]}, "bool value"),
    ):
        name = f"reject_sparse_{nm}"
        emit(name, sparse_sys(val, name=name), "reject",
             ["sparse_coefficients", "malformed"],
             f"Sparse coefficient encoding with {why} must be rejected.")
    sys_spdict = sys_obj([("X", 2, [{"entries": [[0, 0, -1]]}])], [1])
    emit("reject_sparse_dict_missing_key",
         farkas_manifest("reject_sparse_dict_missing_key", sys_spdict, [-1]),
         "reject", ["sparse_coefficients", "malformed"],
         "Coefficient is an object without a 'sparse' key; not a valid dense "
         "list or sparse encoding.")
    emit("reject_sparse_factor_L_not_allowed",
         farkas_manifest("reject_sparse_factor_L_not_allowed", copy.deepcopy(S2), [3, -2],
                         cert_extra={"psd_factors": {"X": {
                             "L": {"sparse": [[0, 0, 1], [1, 0, "-2/3"], [1, 1, 1]]},
                             "D": ["3", "5/3"]}}}),
         "reject", ["psd_factor", "sparse_coefficients", "malformed"],
         "psd_factors L is parsed with symmetric=False, so sparse encoding is "
         "forbidden for L; L must be a dense n x n rational matrix.")

    # ------------------------------------------------------------------
    # 6. Non-symmetric matrices
    # ------------------------------------------------------------------
    sys = sys_obj([("X", 2, [[[-1, 1], [0, -1]]])], [1])
    emit("reject_nonsymmetric_constraint_coefficient",
         farkas_manifest("reject_nonsymmetric_constraint_coefficient", sys, [-1]),
         "reject", ["symmetry", "system"],
         "constraint coefficient matrix [[-1,1],[0,-1]] is not symmetric.")
    sys = sys_obj([("X", 2, [I2])], [1])
    emit("reject_nonsymmetric_feasibility_block",
         feas_manifest("reject_nonsymmetric_feasibility_block", sys,
                       {"X": [[1, 1], [0, 1]]}),
         "reject", ["symmetry", "feasibility_block"],
         "feasibility_primal block [[1,1],[0,1]] is not symmetric.")

    # ------------------------------------------------------------------
    # 7. Non-PSD slack matrices S_b
    # ------------------------------------------------------------------
    def farkas_for_slack(name, S, **kw):
        sys = sys_obj([("X", len(S), [mat_neg(S)])], [1])
        return farkas_manifest(name, sys, [-1], **kw)

    emit("reject_slack_negative_diagonal",
         farkas_for_slack("reject_slack_negative_diagonal", [[-1, 0], [0, -1]]),
         "reject", ["psd", "negative_diagonal"],
         "y=-1 on C=I gives S=-I: negative diagonal, not PSD.")
    emit("reject_slack_negative_diagonal_scalar",
         farkas_manifest("reject_slack_negative_diagonal_scalar",
                         sys_obj([("x", 1, [[[1]]])], [1]), [1]),
         "reject", ["farkas", "positive_margin_not_psd"],
         "C=+1,rhs=1,y=+1: S=1 PSD but y.rhs=+1>0; sign of the Farkas "
         "inequality is wrong.")
    emit("reject_slack_indefinite_negative_pivot_3x3",
         farkas_for_slack("reject_slack_indefinite_negative_pivot_3x3", M_IND3_PIVOT),
         "reject", ["psd", "indefinite", "negative_pivot"],
         "S=[[1,2,0],[2,1,0],[0,0,1]] has positive diagonal but Schur pivot "
         "1-4=-3<0; indefinite.")
    emit("reject_slack_zero_diagonal_nonzero_offdiag_2x2",
         farkas_for_slack("reject_slack_zero_diagonal_nonzero_offdiag_2x2",
                          [[0, 1], [1, 0]]),
         "reject", ["psd", "zero_pivot_indefinite"],
         "S=[[0,1],[1,0]] has zero diagonal and nonzero off-diagonal; "
         "eigenvalues +1,-1, not PSD.")
    emit("reject_slack_zero_diagonal_nonzero_offdiag_3x3",
         farkas_for_slack("reject_slack_zero_diagonal_nonzero_offdiag_3x3",
                          [[0, 1, 0], [1, 0, 0], [0, 0, 1]]),
         "reject", ["psd", "zero_pivot_indefinite"],
         "Block [[0,1],[1,0]] inside a 3x3 matrix is indefinite.")
    tiny = Fraction(1, TEN30)
    emit("reject_slack_tiny_negative_eigenvalue_2x2",
         farkas_for_slack("reject_slack_tiny_negative_eigenvalue_2x2",
                          [[1, 0], [0, -tiny]]),
         "reject", ["psd", "tiny_negative", "exactness"],
         "S=diag(1,-10^-30): negative eigenvalue far below float tolerance; "
         "exact arithmetic must reject.")
    emit("reject_slack_tiny_negative_eigenvalue_3x3",
         farkas_for_slack("reject_slack_tiny_negative_eigenvalue_3x3",
                          [[1, 0, 0], [0, 1, 0], [0, 0, -tiny]]),
         "reject", ["psd", "tiny_negative", "exactness"],
         "S=diag(1,1,-10^-30): tiny negative eigenvalue, must reject exactly.")
    emit("reject_slack_negative_with_zero_diag_block",
         farkas_for_slack("reject_slack_negative_with_zero_diag_block",
                          [[1, 0, 0], [0, 0, 1], [0, 1, 0]]),
         "reject", ["psd", "zero_pivot_indefinite"],
         "S=diag(1,[[0,1],[1,0]]): hidden zero-diagonal indefinite block.")
    emit("reject_farkas_multiblock_one_indefinite",
         farkas_manifest("reject_farkas_multiblock_one_indefinite",
                         sys_obj([("X", 2, [mat_neg([[3, -2], [-2, 3]])]),
                                  ("q", 1, [[[2]]])], [1]), [-1]),
         "reject", ["psd", "multi_block"],
         "y=-1 gives S_X=[[3,-2],[-2,3]] PSD but S_q=-2 negative: one bad "
         "block among two must reject the whole certificate.")
    emit("reject_farkas_multiblock_tiny_negative_second",
         farkas_manifest("reject_farkas_multiblock_tiny_negative_second",
                         sys_obj([("X", 1, [[[-1]]]),
                                  ("q", 1, [[[tiny]]])], [1]), [-1]),
         "reject", ["psd", "multi_block", "tiny_negative"],
         "y=-1 gives S_X=1 PSD and S_q=-10^-30 non-PSD; exact multi-block PSD "
         "check must reject.")
    emit("reject_slack_hidden_indefinite_3x3",
         farkas_for_slack("reject_slack_hidden_indefinite_3x3", M_IND3),
         "reject", ["psd", "hidden_indefinite", "regression_v101_psd_fix"],
         "tampered Farkas certificate: S=[[2,-1,2],[-1,2,0],[2,0,2]] has "
         "diag (2,2,2) but det=-2<0 (indefinite). A tampered certificate must "
         "be rejected; v1.0.0 symmetric_psd_evidence erroneously returns PSD.",
         known_anomaly=None)
    emit("reject_slack_hidden_indefinite_4x4",
         farkas_for_slack("reject_slack_hidden_indefinite_4x4", M_IND4),
         "reject", ["psd", "hidden_indefinite", "regression_v101_psd_fix"],
         "tampered Farkas certificate: S=[[1,1,1,1],[1,2,1,0],[1,1,1,0],"
         "[1,0,0,2]] has principal minor -1 on indices (0,2,3) hence is "
         "indefinite; v1.0.0 erroneously accepts.",
         known_anomaly=None)
    # S with negative D factor (also indefinite): both elimination and factor reject.
    emit("reject_slack_negative_D_factor",
         farkas_manifest("reject_slack_negative_D_factor",
                         sys_obj([("X", 2, [[mat_neg([[1, 0], [0, -1]])]])], [1]), [-1],
                         cert_extra={"psd_factors": {"X": {
                             "L": [[1, 0], [0, 1]], "D": ["1", "-1"]}}}),
         "reject", ["psd_factor", "negative_D"],
         "S=diag(1,-1) with an explicit 'factorization' D=(1,-1): negative D "
         "entry proves non-PSD.")

    # ------------------------------------------------------------------
    # 8. Wrong / malformed PSD factorizations
    # ------------------------------------------------------------------
    def m_with_factor(name, y, psd_factors, claim_id=None):
        return farkas_manifest(claim_id or name, copy.deepcopy(S2), y,
                               cert_extra={"psd_factors": psd_factors})

    emit("reject_factor_weights_wrong_vectors",
         m_with_factor("reject_factor_weights_wrong_vectors", [2, -2],
                       {"X": {"weights": ["2"], "vectors": [["1", "0"]]}}),
         "reject", ["psd_factor", "mismatch"],
         "S=2(I-sigma_x)=[[2,-2],[-2,2]], but claimed factor "
         "2*[1,0]^T[1,0]=diag(2,0) != S (Farkas/factor identity mismatch).")
    emit("reject_factor_weights_matches_other_psd",
         m_with_factor("reject_factor_weights_matches_other_psd", [3, -2],
                       {"X": {"weights": ["1"], "vectors": [["1", "0"]]}}),
         "reject", ["psd_factor", "identity_mismatch"],
         "Claimed factor diag(1,0) is PSD but is not the computed slack "
         "S=[[3,-2],[-2,3]]; the factor must equal S_b exactly.")
    emit("reject_factor_negative_weight",
         m_with_factor("reject_factor_negative_weight", [2, -2],
                       {"X": {"weights": ["-2"], "vectors": [["1", "-1"]]}}),
         "reject", ["psd_factor", "negative_weight"],
         "Explicit factorization has weight -2 < 0; scale must be nonnegative.")
    emit("reject_factor_zero_weight_mismatch",
         m_with_factor("reject_factor_zero_weight_mismatch", [2, -2],
                       {"X": {"weights": ["0"], "vectors": [["1", "-1"]]}}),
         "reject", ["psd_factor", "mismatch"],
         "Zero weight reconstructs 0 != S=[[2,-2],[-2,2]].")
    emit("reject_factor_weights_vectors_length_mismatch",
         m_with_factor("reject_factor_weights_vectors_length_mismatch", [2, -2],
                       {"X": {"weights": ["2", "1"], "vectors": [["1", "-1"]]}}),
         "reject", ["psd_factor", "shape"],
         "weights has 2 entries, vectors has 1.")
    emit("reject_factor_vector_dim_mismatch",
         m_with_factor("reject_factor_vector_dim_mismatch", [2, -2],
                       {"X": {"weights": ["2"], "vectors": [["1", "-1", "0"]]}}),
         "reject", ["psd_factor", "shape"],
         "Vector length 3 for a size-2 block.")
    emit("reject_factor_ldl_wrong_D",
         m_with_factor("reject_factor_ldl_wrong_D", [3, -2],
                       {"X": {"L": [[1, 0], ["-2/3", 1]], "D": ["3", "2"]}}),
         "reject", ["psd_factor", "mismatch"],
         "L diag(3,2) L^T has (1,1) entry 4/3+2=10/3 != 3 = S[1][1].")
    emit("reject_factor_ldl_wrong_L_sign",
         m_with_factor("reject_factor_ldl_wrong_L_sign", [3, -2],
                       {"X": {"L": [[1, 0], ["2/3", 1]], "D": ["3", "5/3"]}}),
         "reject", ["psd_factor", "mismatch"],
         "L=[[1,0],[2/3,1]] gives off-diagonal +2 != -2 in S.")
    emit("reject_factor_ldl_D_length_mismatch",
         m_with_factor("reject_factor_ldl_D_length_mismatch", [3, -2],
                       {"X": {"L": [[1, 0], ["-2/3", 1]], "D": ["3", "5/3", "0"]}}),
         "reject", ["psd_factor", "shape"],
         "D has length 3 for a size-2 block.")
    emit("reject_factor_ldl_L_shape_mismatch",
         m_with_factor("reject_factor_ldl_L_shape_mismatch", [3, -2],
                       {"X": {"L": [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                              "D": ["3", "5/3", "0"]}}),
         "reject", ["psd_factor", "shape"],
         "L is 3x3 for a size-2 block.")
    emit("reject_factor_ldl_L_flat",
         m_with_factor("reject_factor_ldl_L_flat", [3, -2],
                       {"X": {"L": [1, 0, "-2/3", 1], "D": ["3", "5/3"]}}),
         "reject", ["psd_factor", "shape"],
         "L supplied as a flat list.")
    emit("reject_factor_unknown_shape",
         m_with_factor("reject_factor_unknown_shape", [3, -2],
                       {"X": {"eigenvalues": ["1", "2"]}}),
         "reject", ["psd_factor", "unknown_method"],
         "Unrecognised factorization object (neither weights+vectors nor L+D).")
    emit("reject_factor_missing_vectors_key",
         m_with_factor("reject_factor_missing_vectors_key", [2, -2],
                       {"X": {"weights": ["2"]}}),
         "reject", ["psd_factor", "unknown_method"],
         "weights present without vectors: unrecognised factorization shape.")
    emit("reject_factor_incomplete_multi_block",
         farkas_manifest("reject_factor_incomplete_multi_block",
                         copy.deepcopy(sys_two), [2, -2],
                         cert_extra={"psd_factors": {
                             "X1": {"weights": ["2"], "vectors": [["1", "-1"]]}}}),
         "reject", ["psd_factor", "incomplete"],
         "psd_factors supplied for only X1; missing X2 must be rejected "
         "(a partial factorization cannot stand in for the full proof).")
    emit("reject_factor_extra_block_key",
         farkas_manifest("reject_factor_extra_block_key",
                         copy.deepcopy(sys_two), [2, -2],
                         cert_extra={"psd_factors": {
                             "X1": {"weights": ["2"], "vectors": [["1", "-1"]]},
                             "X2": {"weights": ["2"], "vectors": [["1", "-1"]]},
                             "Y": {"weights": ["1"], "vectors": [["1", "0"]]}}}),
         "reject", ["psd_factor", "extra_key"],
         "psd_factors contains an unknown block name 'Y'.")
    m = fresh(); m["certificate"]["psd_factors"] = []
    emit("reject_factor_not_object", m, "reject", ["psd_factor", "shape"],
         "psd_factors is a list, not an object keyed by block name.")

    # ------------------------------------------------------------------
    # 9. Farkas sign / margin / claimed values / y agreement
    # ------------------------------------------------------------------
    emit("reject_margin_zero_multiplier",
         farkas_manifest("reject_margin_zero_multiplier",
                         sys_obj([("x", 1, [[[-1]]])], [1]), [0]),
         "reject", ["farkas", "zero_margin"],
         "y=0 gives S=0 PSD but y.rhs=0 is not strictly negative: zero margin.")
    emit("reject_margin_zero_objective_nonzero_y",
         farkas_manifest("reject_margin_zero_objective_nonzero_y",
                         sys_obj([("x", 1, [[[1]], [[1]]])], [1, -1]), [1, 1]),
         "reject", ["farkas", "zero_margin"],
         "y=(1,1) gives S=2 PSD but y.rhs=1*1+1*(-1)=0: zero margin with "
         "nonzero multiplier.")
    emit("reject_margin_negative_objective_psd",
         farkas_manifest("reject_margin_negative_objective_psd",
                         sys_obj([("x", 1, [[[1]]])], [1]), [1]),
         "reject", ["farkas", "negative_margin"],
         "y=+1 on x=1: S=1 PSD but y.rhs=+1>0 (margin -1): wrong Farkas sign.")
    emit("reject_margin_tiny_positive_objective",
         farkas_manifest("reject_margin_tiny_positive_objective",
                         sys_obj([("x", 1, [[[1]]])], [tiny]), [1]),
         "reject", ["farkas", "tiny_margin", "exactness"],
         "y=1 gives S=1 PSD and y.rhs=+10^-30>0: strictly positive (tiny) "
         "objective must be rejected exactly.")
    m = fresh(); m["certificate"]["claimed_dual_objective"] = "-2"
    emit("reject_claimed_dual_objective_mismatch", m, "reject",
         ["farkas", "claimed_value_mismatch"],
         "Exact dual objective is -1, certificate claims -2.")
    m = fresh(); m["certificate"]["claimed_dual_objective"] = enc(Fraction(-1) - tiny)
    emit("reject_claimed_dual_objective_tiny_mismatch", m, "reject",
         ["farkas", "claimed_value_mismatch", "tiny"],
         "claimed_dual_objective differs from exact -1 by 10^-30; exact "
         "comparison must reject.")
    m = fresh(); m["certificate"]["claimed_margin"] = "2"
    emit("reject_claimed_margin_mismatch", m, "reject",
         ["farkas", "claimed_value_mismatch"],
         "Exact margin is 1, certificate claims 2.")
    m = fresh(); m["certificate"]["claimed_margin"] = enc(Fraction(1) + tiny)
    emit("reject_claimed_margin_tiny_mismatch", m, "reject",
         ["farkas", "claimed_value_mismatch", "tiny"],
         "claimed_margin differs from exact 1 by 10^-30.")
    m = fresh(); m["certificate"]["claimed_margin"] = "-1"
    emit("reject_claimed_margin_negative", m, "reject",
         ["farkas", "claimed_value_mismatch"],
         "claimed_margin -1 contradicts actual positive margin 1 and the "
         "claimed_margin > 0 requirement.")
    m = fresh(); m["certificate"]["y"] = [3, -1]
    emit("reject_explicit_y_mismatch", m, "reject",
         ["farkas", "identity_mismatch"],
         "Explicit certificate.y=(3,-1) != map@reduced_y=(3,-2); stale or "
         "non-matching multiplier vector.")
    m = fresh(); m["certificate"]["y"] = [3]
    emit("reject_explicit_y_length_mismatch", m, "reject",
         ["farkas", "dimension"],
         "certificate.y has length 1 while L=2.")
    sys_fv3 = sys_obj([("x", 1, [[[-1]], [[0]]])], [1, 0], free_vars=[("z", [1, 1])])
    emit("reject_free_variable_not_stationary",
         farkas_manifest("reject_free_variable_not_stationary", sys_fv3, [-1, 0]),
         "reject", ["farkas", "free_variable"],
         "y=(-1,0) gives S=1 PSD and obj=-1<0, but free-variable coefficient "
         "sum y_k F_{z,k}=-1 != 0: stationarity fails.")

    # ------------------------------------------------------------------
    # 10. Reconstruction map / hashes
    # ------------------------------------------------------------------
    def rec_mut(name, fn, category, rationale, *, resign=False, extra_top=None):
        m = fresh()
        fn(m)
        if resign:
            m["reconstruction"].update(system_hashes(m["system"]))
        if extra_top:
            m.update(extra_top)
        emit(name, m, "reject", category, rationale)

    rec_mut("reject_reconstruction_missing_system_sha256",
            lambda m: m["reconstruction"].pop("system_sha256"),
            ["reconstruction", "missing_hash"],
            "reconstruction.system_sha256 missing.")
    rec_mut("reject_reconstruction_missing_blocks_sha256",
            lambda m: m["reconstruction"].pop("blocks_sha256"),
            ["reconstruction", "missing_hash"],
            "reconstruction.blocks_sha256 missing.")
    rec_mut("reject_reconstruction_missing_equations_sha256",
            lambda m: m["reconstruction"].pop("equations_sha256"),
            ["reconstruction", "missing_hash"],
            "reconstruction.equations_sha256 missing.")
    rec_mut("reject_reconstruction_missing_map",
            lambda m: m["reconstruction"].pop("map"),
            ["reconstruction", "missing_map"],
            "reconstruction.map missing.")
    rec_mut("reject_reconstruction_missing_reduced_y",
            lambda m: m["reconstruction"].pop("reduced_y"),
            ["reconstruction", "missing_map"],
            "reconstruction.reduced_y missing.")
    rec_mut("reject_reconstruction_map_empty",
            lambda m: m["reconstruction"].__setitem__("map", []),
            ["reconstruction", "dimension"],
            "reconstruction.map is empty although L=2.")
    rec_mut("reject_reconstruction_map_row_count",
            lambda m: m["reconstruction"].__setitem__("map", [[1, 0], [0, 1], [0, 0]]),
            ["reconstruction", "dimension"],
            "reconstruction.map has 3 rows but L=2.")
    rec_mut("reject_reconstruction_map_ragged_row",
            lambda m: m["reconstruction"].__setitem__("map", [[1, 0], [1]]),
            ["reconstruction", "dimension"],
            "reconstruction.map second row length 1 != R=2.")
    rec_mut("reject_reconstruction_map_wrong_column_count",
            lambda m: m["reconstruction"].__setitem__("map", [[1], [-2]]),
            ["reconstruction", "dimension"],
            "map rows have 1 column but reduced_y length R=2.")
    rec_mut("reject_reconstruction_reduced_y_length_vs_map",
            lambda m: m["reconstruction"].__setitem__("reduced_y", [3, -2, 0]),
            ["reconstruction", "dimension"],
            "reduced_y length 3 but map rows have length 2.")
    rec_mut("reject_reconstruction_reduced_y_not_list",
            lambda m: m["reconstruction"].__setitem__("reduced_y", 3),
            ["reconstruction", "structure"],
            "reduced_y is a scalar, not a list.")
    rec_mut("reject_reconstruction_map_bad_rational",
            lambda m: m["reconstruction"]["map"][0].__setitem__(0, "1/0"),
            ["reconstruction", "rational_encoding"],
            "reconstruction.map entry '1/0' has zero denominator.")
    rec_mut("reject_reconstruction_reduced_y_bad_rational",
            lambda m: m["reconstruction"]["reduced_y"].__setitem__(0, "0.5"),
            ["reconstruction", "rational_encoding"],
            "reconstruction.reduced_y entry '0.5' is a decimal float string.")

    # Hash tampering: mutate the declared hash fields (hash-consistency broken
    # on purpose); all algebra remains valid in the base certificate.
    def hex64(hexchar):
        return hexchar * 64

    for hname, hshort in (("system_sha256", "system"),
                          ("blocks_sha256", "blocks"),
                          ("equations_sha256", "equations")):
        rec_mut(f"reject_reconstruction_{hshort}_hash_mismatch",
                (lambda hn: lambda m: m["reconstruction"].__setitem__(hn, "0" * 64))(hname),
                ["reconstruction", "hash_mismatch"],
                f"reconstruction.{hname} set to 64 zeros; does not match canonical data.")
    rec_mut("reject_reconstruction_hash_short",
            lambda m: m["reconstruction"].__setitem__("blocks_sha256", "deadbeef"),
            ["reconstruction", "hash_format"],
            "reconstruction.blocks_sha256 is 'deadbeef', not lowercase hex64.")
    rec_mut("reject_reconstruction_hash_uppercase",
            lambda m: m["reconstruction"].__setitem__(
                "blocks_sha256", m["reconstruction"]["blocks_sha256"].upper()),
            ["reconstruction", "hash_format"],
            "reconstruction.blocks_sha256 is uppercase hex; format requires lowercase.")
    rec_mut("reject_reconstruction_hash_nonhex",
            lambda m: m["reconstruction"].__setitem__("equations_sha256", "z" * 64),
            ["reconstruction", "hash_format"],
            "reconstruction.equations_sha256 contains a non-hex character.")

    # Stale hash after an algebra-preserving system tamper (no re-signing).
    m = fresh(); m["system"]["rhs"][1] = "3"
    emit("reject_stale_hash_after_valid_rhs_edit", m, "reject",
         ["reconstruction", "hash_mismatch", "stale_hash"],
         "rhs edited from [1,2] to [1,3] without updating reconstruction hashes. "
         "The algebra still passes (S unchanged, obj=3*1-2*3=-3<0), so this "
         "isolates the hash/reconstruction binding requirement.")
    m = fresh(); m["system"]["psd_blocks"][0]["constraint_coeffs"][0][0][0] = "5"
    emit("reject_stale_hash_after_valid_coeff_edit", m, "reject",
         ["reconstruction", "hash_mismatch", "stale_hash"],
         "C[0][0][0]=I[0][0] edited 1->5 without re-hashing. The algebra still "
         "passes (S=[[15,-2],[-2,3]] PSD, obj=-1<0), so a verifier that skips "
         "hash checks would wrongly accept.")
    # External reference tamper.
    m = fresh()
    payload = SUPPORT / "system_ref_payload.json"
    m["system"] = {"path": "support/system_ref_payload.json",
                   "sha256": hashlib.sha256(payload.read_bytes()).hexdigest()}
    m_bad = copy.deepcopy(m); m_bad["system"]["sha256"] = "0" * 64
    emit("reject_external_system_ref_bad_sha", m_bad, "reject",
         ["reconstruction", "external_hash"],
         "Referenced system file exists but declared sha256 is wrong.")
    m_bad = copy.deepcopy(m); m_bad["system"]["path"] = "support/does_not_exist.json"
    emit("reject_external_system_ref_missing_file", m_bad, "reject",
         ["reconstruction", "external_system"],
         "Referenced system file does not exist.")
    m_bad = copy.deepcopy(m); m_bad["system"]["sha256"] = "not-a-hex-digest"
    emit("reject_external_system_ref_nonhex_sha", m_bad, "reject",
         ["reconstruction", "external_hash"],
         "Referenced system sha256 is not lowercase hex64.")
    (SUPPORT / "tampered_payload.json").write_text(
        pretty(sys_obj([("X", 2, [I2, SX])], [1, 3])), encoding="utf-8")
    m_bad = copy.deepcopy(m)
    m_bad["system"] = {"path": "support/tampered_payload.json",
                       "sha256": m["system"]["sha256"]}
    emit("reject_external_system_ref_tampered_payload", m_bad, "reject",
         ["reconstruction", "external_hash", "tampered_system"],
         "Payload file swapped for a different valid system; raw-file sha256 "
         "no longer matches declared value.")

    # reduced_system hash binding.
    reduced_sys = sys_obj([("X", 2, [[[3, -2], [-2, 3]]])], [-1])
    m = farkas_manifest("reject_reduced_system_missing_sha", copy.deepcopy(S2),
                        [3, -2], map_rows=[[3], [-2]], reduced_y=[1])
    m["reduced_system"] = reduced_sys
    emit("reject_reduced_system_missing_sha", m, "reject",
         ["reconstruction", "missing_hash"],
         "reduced_system supplied without reconstruction.reduced_system_sha256.")
    m = copy.deepcopy(m)
    m["reconstruction"]["reduced_system_sha256"] = "0" * 64
    emit("reject_reduced_system_wrong_sha", m, "reject",
         ["reconstruction", "hash_mismatch"],
         "reconstruction.reduced_system_sha256 does not match canonical hash "
         "of the supplied reduced_system.")
    bad_red = {"psd_blocks": [], "rhs": ["-1"], "free_variables": []}
    m = farkas_manifest("reject_reduced_system_malformed", copy.deepcopy(S2),
                        [3, -2], map_rows=[[3], [-2]], reduced_y=[1])
    m["reduced_system"] = bad_red
    m["reconstruction"]["reduced_system_sha256"] = system_hashes(bad_red)["system_sha256"]
    emit("reject_reduced_system_malformed", m, "reject",
         ["reconstruction", "reduced_system"],
         "reduced_system hash matches but its system structure is invalid "
         "(empty psd_blocks).")

    # ------------------------------------------------------------------
    # 11. Feasibility-primal rejects
    # ------------------------------------------------------------------
    sys_toy = sys_obj([("X", 2, [[[1, 0], [0, -1]]])], [1])
    m = feas_manifest("x", copy.deepcopy(sys_toy), {"X": [[1, 0], [0, 0]]})
    del m["certificate"]["blocks"]
    emit("reject_primal_blocks_missing", m, "reject",
         ["feasibility", "missing_field"], "certificate.blocks missing.")
    m = feas_manifest("x", copy.deepcopy(sys_toy), {"X": [[1, 0], [0, 0]]})
    m["certificate"]["blocks"]["Y"] = [[0]]
    emit("reject_primal_blocks_extra_key", m, "reject",
         ["feasibility", "block_keys"],
         "certificate.blocks contains unknown block 'Y'.")
    sys_two1 = sys_obj([("x", 1, [[[1]]]), ("s", 1, [[[1]]])], [3])
    emit("reject_primal_blocks_missing_key",
         feas_manifest("reject_primal_blocks_missing_key", sys_two1, {"x": [[3]]}),
         "reject", ["feasibility", "block_keys"],
         "Two-block system but certificate.blocks supplies only 'x'.")
    sys_one = sys_obj([("X", 2, [I2])], [1])
    emit("reject_primal_nonsymmetric_block",
         feas_manifest("reject_primal_nonsymmetric_block", sys_one,
                       {"X": [[1, 1], [0, 1]]}),
         "reject", ["feasibility", "symmetry"],
         "Primal block [[1,1],[0,1]] is not symmetric.")
    emit("reject_primal_block_shape_mismatch",
         feas_manifest("reject_primal_block_shape_mismatch", sys_one,
                       {"X": [[1, 0, 0], [0, 0, 0], [0, 0, 0]]}),
         "reject", ["feasibility", "dimension"],
         "Primal block is 3x3 for a size-2 block.")
    emit("reject_primal_block_float_string",
         feas_manifest("reject_primal_block_float_string", sys_one,
                       {"X": [["1.0", "0"], ["0", "0"]]}),
         "reject", ["feasibility", "rational_encoding"],
         "Primal block entry '1.0' is a float string.")
    emit("reject_primal_block_json_float",
         feas_manifest("reject_primal_block_json_float", sys_one,
                       {"X": [[1.0, 0], [0, 0]]}),
         "reject", ["feasibility", "rational_encoding"],
         "Primal block entry is JSON float 1.0.")
    # Negative diagonal, equation satisfied: PSD check must reject.
    sys_neg = sys_obj([("X", 1, [[[1]]])], [-1])
    emit("reject_primal_negative_diagonal",
         feas_manifest("reject_primal_negative_diagonal", sys_neg, {"X": [[-1]]}),
         "reject", ["feasibility", "psd", "negative_diagonal"],
         "Equation <1,X>=-1 is satisfied by X=-1 but X is not PSD.")
    sys_id3 = sys_obj([("X", 3, [mat_identity(3)])], [3])
    emit("reject_primal_indefinite_negative_pivot_3x3",
         feas_manifest("reject_primal_indefinite_negative_pivot_3x3", sys_id3,
                       {"X": M_IND3_PIVOT}),
         "reject", ["feasibility", "psd", "indefinite"],
         "Primal block [[1,2,0],[2,1,0],[0,0,1]] has negative Schur pivot -3; "
         "trace 3 satisfies the equation but non-PSD.")
    # Hidden indefinite blocks that v1.0.0 erroneously accepts as PSD.
    sys_t3 = sys_obj([("X", 3, [mat_identity(3)])], [6])
    emit("reject_primal_hidden_indefinite_3x3",
         feas_manifest("reject_primal_hidden_indefinite_3x3", sys_t3,
                       {"X": M_IND3}),
         "reject", ["feasibility", "psd", "hidden_indefinite", "regression_v101_psd_fix"],
         "tampered feasibility certificate: X=[[2,-1,2],[-1,2,0],[2,0,2]] "
         "satisfies tr(X)=6 but has det=-2<0 (indefinite). Must reject; "
         "v1.0.0 symmetric_psd_evidence wrongly returns PSD and accepts.",
         known_anomaly=None)
    sys_t4 = sys_obj([("X", 4, [mat_identity(4)])], [6])
    emit("reject_primal_hidden_indefinite_4x4",
         feas_manifest("reject_primal_hidden_indefinite_4x4", sys_t4,
                       {"X": M_IND4}),
         "reject", ["feasibility", "psd", "hidden_indefinite", "regression_v101_psd_fix"],
         "tampered feasibility certificate: X=[[1,1,1,1],[1,2,1,0],[1,1,1,0],"
         "[1,0,0,2]] has trace 6 but principal minor -1 on indices (0,2,3). "
         "Must reject; v1.0.0 wrongly accepts.",
         known_anomaly=None)
    sys_two1b = sys_obj([("x", 1, [[[1]]]), ("s", 1, [[[1]]])], [3])
    emit("reject_primal_equation_mismatch",
         feas_manifest("reject_primal_equation_mismatch", sys_two1b,
                       {"x": [[4]], "s": [[0]]}),
         "reject", ["feasibility", "equation_mismatch"],
         "x+s=4 != 3 although both blocks PSD.")
    emit("reject_primal_equation_tiny_mismatch",
         feas_manifest("reject_primal_equation_tiny_mismatch", sys_two1b,
                       {"x": [[Fraction(3) + tiny]], "s": [[0]]}),
         "reject", ["feasibility", "equation_mismatch", "tiny"],
         "Equation residual 10^-30: exact arithmetic must reject any nonzero "
         "residual.")
    sys_fv2 = sys_obj([("x", 1, [[[-1]]])], [1], free_vars=[("z", [1])])
    emit("reject_primal_free_values_missing",
         feas_manifest("reject_primal_free_values_missing", sys_fv2, {"x": [[0]]}),
         "reject", ["feasibility", "free_variable"],
         "System has one free variable z but certificate omits free_values "
         "(defaults to length 0).")
    emit("reject_primal_free_values_wrong",
         feas_manifest("reject_primal_free_values_wrong", sys_fv2,
                       {"x": [[0]]}, free_values=[2]),
         "reject", ["feasibility", "free_variable", "equation_mismatch"],
         "free_values z=2 gives -0+2=2 != 1.")
    emit("reject_primal_free_values_extra",
         feas_manifest("reject_primal_free_values_extra",
                       sys_obj([("X", 2, [[[1, 0], [0, -1]]])], [1]),
                       {"X": [[1, 0], [0, 0]]}, free_values=[0]),
         "reject", ["feasibility", "free_variable"],
         "System has no free variables but free_values=[0] is supplied.")
    emit("reject_primal_free_values_float_string",
         feas_manifest("reject_primal_free_values_float_string", sys_fv2,
                       {"x": [[0]]}, free_values=["1.0"]),
         "reject", ["feasibility", "rational_encoding"],
         "free_values entry '1.0' is a float string.")
    emit("reject_primal_extra_block_name_alias",
         feas_manifest("reject_primal_extra_block_name_alias", sys_two1b,
                       {"x": [[3]], "s": [[0]], "t": [[0]]}),
         "reject", ["feasibility", "block_keys"],
         "Extra block 't' not present in system.")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    if FIX.exists():
        # Only remove files inside our own fixtures directory (verified path).
        assert FIX.resolve() == (ROOT / "fixtures").resolve()
        shutil.rmtree(FIX)
    FIX.mkdir(parents=True)
    SUPPORT.mkdir(parents=True)

    emit_accepts()
    emit_rejects()

    # Cross-check every expectation against the independent exact reference.
    from rf_fixture_lib import verify_manifest_file_exact
    problems = []
    for entry in CATALOG:
        path = ROOT / entry["file"]
        res = verify_manifest_file_exact(path)
        entry["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
        if res["accepted"] != entry["expected_accepted"]:
            problems.append((entry["id"], entry["expected"], res))
    if problems:
        for p in problems:
            print("EXPECTATION MISMATCH:", p, file=sys.stderr)
        raise SystemExit(1)

    n_accept = sum(1 for e in CATALOG if e["expected"] == "accept")
    n_reject = sum(1 for e in CATALOG if e["expected"] == "reject")
    out = {
        "schema": "qd-p6-w09.rational_farkas_fixture_expectations.v1",
        "target_verifier": "checks/verify_rational_farkas.py v1.0.1",
        "field": "Round-1 independent adversarial fixture suite for the exact rational Farkas verifier",
        "expectations_are": "mathematical ground truth (not recorded verifier behaviour)",
        "counts": {"total": len(CATALOG), "accept": n_accept, "reject": n_reject},
        "known_verifier_anomalies": [e["id"] for e in CATALOG if e.get("known_verifier_anomaly")],
        "fixtures": CATALOG,
    }
    (ROOT / "expected_results.json").write_text(
        json.dumps(out, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False) + "\n",
        encoding="utf-8")
    print(f"wrote {len(CATALOG)} fixtures ({n_accept} accept, {n_reject} reject); "
          f"{len(out['known_verifier_anomalies'])} expected verifier anomalies")
    # Also write a short manifest of fixture names for convenience.
    with (ROOT / "fixtures" / "INDEX.txt").open("w", encoding="utf-8") as fh:
        for e in CATALOG:
            fh.write(f"{e['expected']:6s} {e['id']}\n")


if __name__ == "__main__":
    main()
