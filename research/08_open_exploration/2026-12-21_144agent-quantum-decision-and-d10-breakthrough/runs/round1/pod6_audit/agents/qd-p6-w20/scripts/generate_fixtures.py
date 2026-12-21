#!/usr/bin/env python3
"""Deterministic generator for exact rational toy SDP certificates.

These fixtures exercise the Pod-6-owned ``checks/verify_rational_farkas.py``
(v1.0.0) manifest schema:

  manifest_kind = "rational_farkas"
  system = {psd_blocks: [{name, size, constraint_coeffs: [C_0..C_{L-1}]}],
            rhs: [b_0..b_{L-1}],
            free_variables: [{name, coeffs: [F_0..F_{L-1}]}]}
  equations: sum_b <C_{b,k}, X_b> + sum_v F_{v,k} z_v = rhs_k
  certificate.kind = "infeasibility_farkas"  (exclusion_certificate)
                   | "feasibility_primal"    (feasibility_certificate)
  reconstruction = {map: L x R rational, reduced_y: length R,
                    system_sha256, blocks_sha256, equations_sha256,
                    [reduced_system_sha256]}
  optional reduced_system.

Every fixture is a TOY SELF-TEST, not a claim about Theta(C7) or alpha*.

The output is fully deterministic: stdlib only, no randomness, no timestamps.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/generate_fixtures.py
"""
from __future__ import annotations

import copy
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORKDIR = HERE.parent
FIXTURES_DIR = WORKDIR / "fixtures"
EXPECTED_DIR = WORKDIR / "expected"

SOURCE = {
    "pod": "pod6_audit",
    "agent": "qd-p6-w20",
    "method": "deterministic_exact_rational_toy_fixture_generator",
}


# ---------------------------------------------------------------------------
# Exact rational helpers (Fractions internally, canonical strings on disk)
# ---------------------------------------------------------------------------

def F(x, y=None) -> Fraction:
    if y is not None:
        return Fraction(x, y)
    return x if isinstance(x, Fraction) else Fraction(x)


def rat(x) -> str:
    x = F(x)
    if x.denominator == 1:
        return str(x.numerator)
    return f"{x.numerator}/{x.denominator}"


def rmat(M) -> list:
    return [[rat(v) for v in row] for row in M]


def rvec(v) -> list:
    return [rat(x) for x in v]


def zeros(n: int) -> list:
    return [[F(0) for _ in range(n)] for _ in range(n)]


def eye(n: int) -> list:
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def e(n: int, i: int, j: int) -> list:
    """Symmetric normalized entry functional: <e(i,j), X> = X[i][j]."""
    M = zeros(n)
    if i == j:
        M[i][i] = F(1)
    else:
        M[i][j] = F(1, 2)
        M[j][i] = F(1, 2)
    return M


def coeff_list(size: int, L: int) -> list:
    return [zeros(size) for _ in range(L)]


def fv(name: str, L: int, terms: dict) -> dict:
    v = [F(0)] * L
    for k, val in terms.items():
        v[k] = F(val)
    return {"name": name, "coeffs": v}


# ---------------------------------------------------------------------------
# Canonical hashing exactly as checks/verify_rational_farkas.py
# ---------------------------------------------------------------------------

def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False)


def canonical_sha256(obj) -> str:
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def system_hashes(system: dict) -> dict:
    return {
        "system_sha256": canonical_sha256(system),
        "blocks_sha256": canonical_sha256(system["psd_blocks"]),
        "equations_sha256": canonical_sha256({
            "rhs": system["rhs"],
            "free_variables": system["free_variables"],
        }),
    }


# ---------------------------------------------------------------------------
# System / manifest builders (internal Fractions -> JSON-ready strings)
# ---------------------------------------------------------------------------

def make_system(blocks: list, rhs: list, free: list) -> dict:
    """blocks: [{name, size, coeffs: [Fraction matrix]*L}] (internal)."""
    L = len(rhs)
    for blk in blocks:
        assert len(blk["coeffs"]) == L, blk["name"]
    for v in free:
        assert len(v["coeffs"]) == L, v["name"]
    return {
        "psd_blocks": [
            {"name": blk["name"], "size": blk["size"],
             "constraint_coeffs": [rmat(C) for C in blk["coeffs"]]}
            for blk in blocks
        ],
        "rhs": rvec(rhs),
        "free_variables": [
            {"name": v["name"], "coeffs": rvec(v["coeffs"])} for v in free
        ],
    }


def make_manifest(fixture_id: str, claim_type: str, system: dict,
                  certificate: dict, map_rows, reduced_y,
                  reduced_system: dict | None = None,
                  description: str = "", annotation: dict | None = None) -> dict:
    hs = system_hashes(system)
    rec = {
        "map": rmat(map_rows),
        "reduced_y": rvec(reduced_y),
        "system_sha256": hs["system_sha256"],
        "blocks_sha256": hs["blocks_sha256"],
        "equations_sha256": hs["equations_sha256"],
    }
    manifest = {
        "manifest_kind": "rational_farkas",
        "spec_version": "rational-farkas-v1.0.0-draft-fixtures",
        "fixture_id": fixture_id,
        "claim_id": fixture_id,
        "claim_type": claim_type,
        "scope": "toy_selftest_fixture_not_a_C7_claim",
        "description": description,
        "source": SOURCE,
        "system": system,
        "certificate": certificate,
        "reconstruction": rec,
    }
    if reduced_system is not None:
        manifest["reduced_system"] = reduced_system
        rec["reduced_system_sha256"] = system_hashes(reduced_system)["system_sha256"]
    if annotation is not None:
        manifest["annotation"] = annotation
    return manifest


def rehash(m: dict) -> dict:
    """Recompute the canonical reconstruction hashes after a deliberate edit."""
    hs = system_hashes(m["system"])
    m["reconstruction"]["system_sha256"] = hs["system_sha256"]
    m["reconstruction"]["blocks_sha256"] = hs["blocks_sha256"]
    m["reconstruction"]["equations_sha256"] = hs["equations_sha256"]
    if m.get("reduced_system") is not None:
        m["reconstruction"]["reduced_system_sha256"] = system_hashes(
            m["reduced_system"])["system_sha256"]
    return m


# ---------------------------------------------------------------------------
# Small exact helpers used to double-check our own Fixture algebra
# ---------------------------------------------------------------------------

def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A))] for i in range(len(A))]


def mscale(A, c):
    c = F(c)
    return [[c * A[i][j] for j in range(len(A))] for i in range(len(A))]


def inner(A, B):
    return sum(A[i][j] * B[i][j] for i in range(len(A)) for j in range(len(A)))


def ldl_unpivoted(A):
    n = len(A)
    L = eye(n)
    D = [F(0)] * n
    for k in range(n):
        d = A[k][k] - sum(L[k][j] * L[k][j] * D[j] for j in range(k))
        D[k] = d
        if d != 0:
            for i in range(k + 1, n):
                s = A[i][k] - sum(L[i][j] * L[k][j] * D[j] for j in range(k))
                L[i][k] = s / d
        else:
            for i in range(k + 1, n):
                s = A[i][k] - sum(L[i][j] * L[k][j] * D[j] for j in range(k))
                assert s == 0, "zero pivot with nonzero residual"
    # verify reconstruction
    R = zeros(n)
    for a in range(n):
        for b in range(n):
            R[a][b] = sum(L[a][k] * D[k] * L[b][k] for k in range(n))
    assert R == A, "LDL reconstruction failed"
    return L, D


def affine_value(block_internal: dict, z: list):
    n = block_internal["size"]
    V = zeros(n)
    for k, val in enumerate(z):
        if val != 0:
            C = block_internal["coeffs"][k]
            for i in range(n):
                for j in range(n):
                    V[i][j] += val * C[i][j]
    return V


# ---------------------------------------------------------------------------
# Base fixture builders
# ---------------------------------------------------------------------------

def build_minimal_dual():
    """Smallest infeasible moment SDP: M(x)=[[1,x],[x,x]] >= 0 forced with x=-1/3.

    Dual Y=diag(0,1), objective y.rhs = -1/3, margin 1/3.
    """
    L = 4
    mc = coeff_list(2, L)
    mc[0] = e(2, 0, 0)
    mc[1] = e(2, 0, 1)
    mc[2] = e(2, 1, 1)
    blocks = [{"name": "moment", "size": 2, "coeffs": mc}]
    free = [fv("x", L, {1: -1, 2: -1, 3: 1})]
    rhs = [F(1), F(0), F(0), F(-1, 3)]
    system = make_system(blocks, rhs, free)

    y = [F(0), F(0), F(1), F(1)]
    # S_moment = 0*e00 + 0*e01 + 1*e11 = diag(0,1); stationarity x: -0 - 1 + 1 = 0
    # obj = 1 * (-1/3) = -1/3
    cert = {
        "kind": "infeasibility_farkas",
        "y": rvec(y),
        "claimed_dual_objective": rat(F(-1, 3)),
        "claimed_margin": rat(F(1, 3)),
        "psd_factors": {
            "moment": {"L": rmat(eye(2)), "D": rvec([F(0), F(1)])},
        },
    }
    m = make_manifest(
        "accept_dual_minimal_2x2", "exclusion_certificate", system, cert,
        eye(4), y,
        description=("Infeasible 2x2 moment SDP M(x)=[[1,x],[x,x]] with x=-1/3; "
                     "exact rational Farkas dual Y=diag(0,1), obj=-1/3, margin=1/3."),
        annotation={"note": "Y_M = L diag(D) L^T with L=I2, D=(0,1)."},
    )
    return m


def toy_3x3_2x2_system(infeasible: bool):
    """3x3 moment + 2x2 localizer layout.

    M(x) = [[1, x1, x2], [x1, x1, x3], [x2, x3, x2]]
    L(x) = [[x2, x3], [x3, x1]]
    infeasible: x1 = 1/2, x2 + 2 x3 = -6  (Farkas margin 1)
    feasible:   x1 = 1/2, x2 = 1/2, x3 = 1/4
    """
    if infeasible:
        L = 11
    else:
        L = 12
    mc = coeff_list(3, L)
    lc = coeff_list(2, L)
    mc[0] = e(3, 0, 0)
    mc[1] = e(3, 0, 1)
    mc[2] = e(3, 0, 2)
    mc[3] = e(3, 1, 1)
    mc[4] = e(3, 1, 2)
    mc[5] = e(3, 2, 2)
    lc[6] = e(2, 0, 0)
    lc[7] = e(2, 0, 1)
    lc[8] = e(2, 1, 1)
    blocks = [
        {"name": "moment", "size": 3, "coeffs": mc},
        {"name": "localizer", "size": 2, "coeffs": lc},
    ]
    rhs = [F(0)] * L
    rhs[0] = F(1)
    terms_x1 = {1: -1, 3: -1, 8: -1}
    terms_x2 = {2: -1, 5: -1, 6: -1}
    terms_x3 = {4: -1, 7: -1}
    if infeasible:
        # ties k0..k8 as above; k9: x1 = 1/2 ; k10: x2 + 2 x3 = -6
        terms_x1[9] = 1
        terms_x2[10] = 1
        terms_x3[10] = 2
        rhs[9] = F(1, 2)
        rhs[10] = F(-6)
    else:
        # k9: x1 = 1/2 ; k10: x2 = 1/2 ; k11: x3 = 1/4
        terms_x1[9] = 1
        terms_x2[10] = 1
        terms_x3[11] = 1
        rhs[9] = F(1, 2)
        rhs[10] = F(1, 2)
        rhs[11] = F(1, 4)
    free = [fv("x1", L, terms_x1), fv("x2", L, terms_x2), fv("x3", L, terms_x3)]
    return make_system(blocks, rhs, free)


def build_moment_localizer_dual():
    system = toy_3x3_2x2_system(infeasible=True)
    y = [F(2), F(2), F(0), F(2), F(2), F(1), F(0), F(0), F(2), F(6), F(1)]
    # Y_M = [[2,1,0],[1,2,1],[0,1,1]] with LDL^T:
    L_M = [[F(1), F(0), F(0)],
           [F(1, 2), F(1), F(0)],
           [F(0), F(2, 3), F(1)]]
    D_M = [F(2), F(3, 2), F(1, 3)]
    cert = {
        "kind": "infeasibility_farkas",
        "y": rvec(y),
        "claimed_dual_objective": rat(F(-1)),
        "claimed_margin": rat(F(1)),
        "psd_factors": {
            "moment": {"L": rmat(L_M), "D": rvec(D_M)},
            "localizer": {"weights": rvec([F(2)]), "vectors": [rvec([F(0), F(1)])]},
        },
    }
    m = make_manifest(
        "accept_dual_moment_localizer_3x3_2x2", "exclusion_certificate",
        system, cert, eye(11), y,
        description=("Infeasible moment/localizer toy SDP: 3x3 moment block + 2x2 "
                     "localizer, 3 free moment variables, constraints x1=1/2 and "
                     "x2+2x3=-6. Dual Y_M PD (LDL^T), Y_L=diag(0,2) (weighted rank-one), "
                     "exact Farkas identity, obj=-1, margin=1."),
        annotation={"note": "Y_M = L diag(D) L^T and Y_L = 2*[0,1]^T[0,1]."},
    )
    return m


def build_moment_localizer_primal():
    system = toy_3x3_2x2_system(infeasible=False)
    x = [F(1, 2), F(1, 2), F(1, 4)]
    M = [[F(1), F(1, 2), F(1, 2)],
         [F(1, 2), F(1, 2), F(1, 4)],
         [F(1, 2), F(1, 4), F(1, 2)]]
    Lm = [[F(1, 2), F(1, 4)],
          [F(1, 4), F(1, 2)]]
    L_M, D_M = ldl_unpivoted(M)
    L_L, D_L = ldl_unpivoted(Lm)
    assert all(d > 0 for d in D_M) and all(d > 0 for d in D_L)
    cert = {
        "kind": "feasibility_primal",
        "blocks": {"moment": rmat(M), "localizer": rmat(Lm)},
        "free_values": rvec(x),
    }
    m = make_manifest(
        "accept_primal_moment_localizer_3x3_2x2", "feasibility_certificate",
        system, cert, eye(12), [F(0)] * 12,
        description=("Feasible moment/localizer toy SDP: 3x3 moment block + 2x2 "
                     "localizer with rational x=(1/2,1/2,1/4); both blocks PD."),
        annotation={
            "note": "Informational exact LDL^T factors of the primal blocks "
                    "(checked independently by the independent oracle).",
            "moment": {"L": rmat(L_M), "D": rvec(D_M)},
            "localizer": {"L": rmat(L_L), "D": rvec(D_L)},
        },
    )
    return m


def reduced_4x4_system(kind: str):
    """16-equation reduced layout with a 4x4 moment block and a 2x2 localizer.

    kind == "feas": symmetric Boolean-moment equalities s=t, u=v, w=u.
    kind == "inf":  s=1/2, t-s=0, u+v+w=-7 (contradicts the 4x4/2x2 PSD blocks).
    Returns internal representation {blocks, rhs, free}.
    """
    R = 16
    mc = coeff_list(4, R)
    lc = coeff_list(2, R)
    mc[0] = e(4, 0, 0)
    mc[1] = e(4, 0, 1)
    mc[2] = e(4, 0, 2)
    mc[3] = e(4, 0, 3)
    mc[4] = e(4, 1, 1)
    mc[5] = e(4, 1, 2)
    mc[6] = e(4, 1, 3)
    mc[7] = e(4, 2, 2)
    mc[8] = e(4, 2, 3)
    mc[9] = e(4, 3, 3)
    lc[10] = e(2, 0, 0)
    lc[11] = e(2, 0, 1)
    lc[12] = e(2, 1, 1)
    # free-variable tie coefficients (minus signs on ties)
    fs = {1: -1, 2: -1, 10: -1}
    ft = {4: -1, 7: -1}
    fu = {3: -1, 5: -1, 11: -1}
    fvv = {6: -1, 8: -1, 12: -1}
    fw = {9: -1}
    rhs = [F(0)] * R
    rhs[0] = F(1)
    if kind == "feas":
        # k13: s - t = 0
        fs[13] = fs.get(13, 0) + 1
        ft[13] = ft.get(13, 0) - 1
        # k14: u - v = 0
        fu[14] = fu.get(14, 0) + 1
        fvv[14] = fvv.get(14, 0) - 1
        # k15: w - u = 0
        fw[15] = fw.get(15, 0) + 1
        fu[15] = fu.get(15, 0) - 1
    elif kind == "inf":
        # k13: s = 1/2
        fs[13] = fs.get(13, 0) + 1
        rhs[13] = F(1, 2)
        # k14: t - s = 0
        ft[14] = ft.get(14, 0) + 1
        fs[14] = fs.get(14, 0) - 1
        # k15: u + v + w = -7
        fu[15] = fu.get(15, 0) + 1
        fvv[15] = fvv.get(15, 0) + 1
        fw[15] = fw.get(15, 0) + 1
        rhs[15] = F(-7)
    else:
        raise ValueError(kind)
    blocks = [
        {"name": "moment", "size": 4, "coeffs": mc},
        {"name": "localizer", "size": 2, "coeffs": lc},
    ]
    free = [
        fv("s", R, fs), fv("t", R, ft), fv("u", R, fu),
        fv("v", R, fvv), fv("w", R, fw),
    ]
    return {"blocks": blocks, "rhs": rhs, "free": free}


def double_reduced(red: dict) -> dict:
    """Symmetrized doubling: moment block shared, localizer_x / localizer_y copies.

    x-copy equations k=0..R-1 use localizer_x and free variables v_x.
    y-copy equations k=R..2R-1 use localizer_y and free variables v_y.
    The moment constraint coefficients C_M appear identically in both copies.
    """
    R = len(red["rhs"])
    L = 2 * R
    mb, lb = red["blocks"][0], red["blocks"][1]
    assert mb["name"] == "moment" and lb["name"] == "localizer"
    blocks = [
        {"name": "moment", "size": mb["size"],
         "coeffs": mb["coeffs"] + mb["coeffs"]},
        {"name": "localizer_x", "size": lb["size"],
         "coeffs": lb["coeffs"] + [zeros(lb["size"]) for _ in range(R)]},
        {"name": "localizer_y", "size": lb["size"],
         "coeffs": [zeros(lb["size"]) for _ in range(R)] + lb["coeffs"]},
    ]
    free = []
    for v in red["free"]:
        free.append({"name": v["name"] + "_x",
                     "coeffs": v["coeffs"] + [F(0)] * R})
    for v in red["free"]:
        free.append({"name": v["name"] + "_y",
                     "coeffs": [F(0)] * R + v["coeffs"]})
    rhs = red["rhs"] + red["rhs"]
    return {"blocks": blocks, "rhs": rhs, "free": free}


def doubling_map(R: int):
    """L=2R x R lift: each reduced multiplier is split as (y_r/2, y_r/2)."""
    M = [[F(0) for _ in range(R)] for _ in range(2 * R)]
    for r in range(R):
        M[r][r] = F(1, 2)
        M[R + r][r] = F(1, 2)
    return M


def build_dual_block_doubled():
    red = reduced_4x4_system("inf")
    red_json = make_system(red["blocks"], red["rhs"], red["free"])
    red_y = [F(2), F(0), F(0), F(1), F(2), F(0), F(0), F(2), F(0), F(1),
             F(1), F(0), F(1), F(5), F(4), F(1)]
    full = double_reduced(red)
    system = make_system(full["blocks"], full["rhs"], full["free"])
    y_full = []
    for r in range(16):
        y_full.append(red_y[r] / 2)
    for r in range(16):
        y_full.append(red_y[r] / 2)
    # exact dual objective: -5/2; margin 5/2
    obj = sum(y_full[k] * full["rhs"][k] for k in range(32))
    assert obj == F(-5, 2), obj
    # exact slacks
    S_M = zeros(4)
    S_Lx = zeros(2)
    S_Ly = zeros(2)
    for bi, S in ((0, S_M), (1, S_Lx), (2, S_Ly)):
        for k in range(32):
            S[:] = madd(S, mscale(full["blocks"][bi]["coeffs"][k], y_full[k]))
    Y_M = [[F(2), F(0), F(0), F(1, 2)],
           [F(0), F(2), F(0), F(0)],
           [F(0), F(0), F(2), F(0)],
           [F(1, 2), F(0), F(0), F(1)]]
    assert S_M == Y_M
    assert S_Lx == [[F(1, 2), F(0)], [F(0), F(1, 2)]]
    assert S_Ly == S_Lx
    # free-variable stationarity
    for v in full["free"]:
        assert sum(y_full[k] * v["coeffs"][k] for k in range(32)) == 0, v["name"]
    L_M = [[F(1), F(0), F(0), F(0)],
           [F(0), F(1), F(0), F(0)],
           [F(0), F(0), F(1), F(0)],
           [F(1, 4), F(0), F(0), F(1)]]
    D_M = [F(2), F(2), F(2), F(7, 8)]
    # verify LDL product against Y_M
    prod = zeros(4)
    for a in range(4):
        for b in range(4):
            prod[a][b] = sum(L_M[a][k] * D_M[k] * L_M[b][k] for k in range(4))
    assert prod == Y_M
    cert = {
        "kind": "infeasibility_farkas",
        "y": rvec(y_full),
        "claimed_dual_objective": rat(obj),
        "claimed_margin": rat(-obj),
        "psd_factors": {
            "moment": {"L": rmat(L_M), "D": rvec(D_M)},
            "localizer_x": {"L": rmat(eye(2)), "D": rvec([F(1, 2), F(1, 2)])},
            "localizer_y": {"weights": rvec([F(1, 2), F(1, 2)]),
                            "vectors": [rvec([F(1), F(0)]), rvec([F(0), F(1)])]},
        },
    }
    m = make_manifest(
        "accept_dual_doubled_block_reduced_map", "exclusion_certificate",
        system, cert, doubling_map(16), red_y, reduced_system=red_json,
        description=("Larger block-structured infeasible toy: 4x4 moment block + "
                     "two 2x2 localizer orbit blocks (x and y copies), 32 equations, "
                     "10 free variables. Non-identity 32x16 symmetry lift "
                     "(map=1/2 on paired copies), reduced_system recorded and hashed, "
                     "exact dual Y_M PD (LDL^T), S_Lx=S_Ly=I/2 (both factor shapes), "
                     "obj=-5/2, margin=5/2."),
        annotation={"note": "Reduced system has 16 equations, 2 PSD blocks, 5 free "
                            "variables; y_full = map @ reduced_y = (y_red/2, y_red/2)."},
    )
    return m


def build_primal_block_doubled():
    red = reduced_4x4_system("feas")
    red_json = make_system(red["blocks"], red["rhs"], red["free"])
    full = double_reduced(red)
    system = make_system(full["blocks"], full["rhs"], full["free"])
    z_red = [F(1, 2), F(1, 2), F(1, 4), F(1, 4), F(1, 4)]
    # moment matrix at z_red = (s,t,u,v,w)
    M = [[F(1), F(1, 2), F(1, 2), F(1, 4)],
         [F(1, 2), F(1, 2), F(1, 4), F(1, 4)],
         [F(1, 2), F(1, 4), F(1, 2), F(1, 4)],
         [F(1, 4), F(1, 4), F(1, 4), F(1, 4)]]
    Lm = [[F(1, 2), F(1, 4)],
          [F(1, 4), F(1, 4)]]
    L_M, D_M = ldl_unpivoted(M)
    L_L, D_L = ldl_unpivoted(Lm)
    assert all(d > 0 for d in D_M) and all(d > 0 for d in D_L)
    cert = {
        "kind": "feasibility_primal",
        "blocks": {
            "moment": rmat(M),
            "localizer_x": rmat(Lm),
            "localizer_y": rmat(Lm),
        },
        "free_values": rvec(z_red + z_red),
    }
    m = make_manifest(
        "accept_primal_doubled_block_reduced_map", "feasibility_certificate",
        system, cert, doubling_map(16), [F(0)] * 16, reduced_system=red_json,
        description=("Larger block-structured feasible toy: 4x4 moment block + "
                     "localizer_x/localizer_y 2x2 blocks, 32 equations, 10 free "
                     "variables, symmetry-lift reconstruction map 32x16 with "
                     "reduced_system recorded and hashed. Rational primal "
                     "z_red=(1/2,1/2,1/4,1/4,1/4) duplicated on x/y copies."),
        annotation={
            "note": "Informational exact LDL^T factors of the primal blocks.",
            "moment": {"L": rmat(L_M), "D": rvec(D_M)},
            "localizer": {"L": rmat(L_L), "D": rvec(D_L)},
        },
    )
    return m


# ---------------------------------------------------------------------------
# Expected-result bookkeeping
# ---------------------------------------------------------------------------

EXPECTED = []


def add_fixture(out: list, fixture_id: str, manifest: dict, category: str,
                expected_ok: bool, expected_accepted: bool,
                description: str, expected_failed_check_contains=None,
                expected_verdict: str | None = None):
    if expected_verdict is None:
        expected_verdict = "accept" if expected_accepted else "reject"
    fixture = copy.deepcopy(manifest)
    fixture["fixture_id"] = fixture_id
    fixture["claim_id"] = fixture_id
    # make sure description is carried both on disk and in expected summary
    if description:
        fixture["description"] = description
    out.append({
        "fixture_id": fixture_id,
        "manifest": fixture,
        "category": category,
        "expected_ok": bool(expected_ok),
        "expected_accepted": bool(expected_accepted),
        "expected_verdict": expected_verdict,
        "expected_failed_check_contains": list(expected_failed_check_contains or []),
        "description": description,
    })


def build_all():
    fixtures = []
    base_min_dual = build_minimal_dual()
    base_toy_dual = build_moment_localizer_dual()
    base_toy_primal = build_moment_localizer_primal()
    base_big_dual = build_dual_block_doubled()
    base_big_primal = build_primal_block_doubled()

    # ---------------- accepted certificates ----------------
    add_fixture(fixtures, "accept_dual_minimal_2x2", base_min_dual,
                "dual_infeasible", True, True,
                "Accepted: 2x2 moment block, Farkas dual diag(0,1), margin 1/3.")
    add_fixture(fixtures, "accept_dual_moment_localizer_3x3_2x2", base_toy_dual,
                "dual_infeasible", True, True,
                "Accepted: 3x3 moment + 2x2 localizer, Farkas dual, margin 1.")
    add_fixture(fixtures, "accept_primal_moment_localizer_3x3_2x2", base_toy_primal,
                "primal_feasible", True, True,
                "Accepted: feasible primal x=(1/2,1/2,1/4), 3x3 moment + 2x2 localizer.")
    add_fixture(fixtures, "accept_dual_doubled_block_reduced_map", base_big_dual,
                "dual_infeasible_block_reconstruction", True, True,
                "Accepted: larger 4x4+2x2+2x2 doubled block system, non-identity "
                "reconstruction map, reduced_system, hashes, margin 5/2.")
    add_fixture(fixtures, "accept_primal_doubled_block_reduced_map", base_big_primal,
                "primal_feasible_block_reconstruction", True, True,
                "Accepted: larger 4x4+2x2+2x2 feasible primal with doubled block "
                "layout, non-identity reconstruction map, reduced_system, hashes.")

    # diagnostic: valid algebra -> ok true, accepted false
    diag = copy.deepcopy(base_min_dual)
    diag["claim_type"] = "diagnostic"
    add_fixture(fixtures, "diagnostic_minimal_algebra_valid_not_accepted", diag,
                "diagnostic", True, False,
                "Valid infeasibility algebra labelled diagnostic: ok=true, "
                "accepted=false (never accepted as a certificate).",
                expected_verdict="reject_as_certificate")

    # ---------------- rejected: dual breakages (small) ----------------
    m = copy.deepcopy(base_min_dual)
    m["certificate"]["claimed_margin"] = "2/3"
    add_fixture(fixtures, "reject_dual_claimed_margin_wrong", m,
                "dual_reject", False, False,
                "claimed_margin 2/3 != exact 1/3.", ["farkas.claimed_margin"])

    m = copy.deepcopy(base_min_dual)
    m["certificate"]["claimed_dual_objective"] = "1/3"
    add_fixture(fixtures, "reject_dual_claimed_objective_wrong", m,
                "dual_reject", False, False,
                "claimed_dual_objective +1/3 != exact -1/3.",
                ["farkas.claimed_dual_objective"])

    m = copy.deepcopy(base_min_dual)
    y_bad = [F(0), F(0), F(-1), F(-1)]
    m["reconstruction"]["reduced_y"] = rvec(y_bad)
    m["certificate"]["y"] = rvec(y_bad)
    m["certificate"]["claimed_dual_objective"] = "1/3"
    m["certificate"].pop("claimed_margin", None)
    m["certificate"].pop("psd_factors", None)  # isolate the PSD/objective failures
    add_fixture(fixtures, "reject_dual_y_sign_flipped", m,
                "dual_reject", False, False,
                "Negated multiplier y=(0,0,-1,-1): slack -diag(0,1) is not PSD "
                "and dual objective +1/3 is not negative.",
                ["psd.block:moment", "farkas.dual_objective_negative"])

    m = copy.deepcopy(base_toy_dual)
    m["certificate"]["y"][0] = "3"      # map @ reduced_y gives y[0]=2
    add_fixture(fixtures, "reject_dual_explicit_y_mismatch", m,
                "dual_reject", False, False,
                "certificate.y[0]=3 differs from map @ reduced_y (2).",
                ["certificate.y_equals_map_reduced_y"])

    # zero-margin / feasible system: x = 0 instead of x = -1/3
    L = 4
    mc = coeff_list(2, L)
    mc[0] = e(2, 0, 0)
    mc[1] = e(2, 0, 1)
    mc[2] = e(2, 1, 1)
    sys_zero = make_system(
        [{"name": "moment", "size": 2, "coeffs": mc}],
        [F(1), F(0), F(0), F(0)],
        [fv("x", L, {1: -1, 2: -1, 3: 1})],
    )
    y = [F(0), F(0), F(1), F(1)]
    cert_zero = {
        "kind": "infeasibility_farkas",
        "y": rvec(y),
        "claimed_dual_objective": "0",
        "claimed_margin": "0",
        "psd_factors": {"moment": {"L": rmat(eye(2)), "D": rvec([F(0), F(1)])}},
    }
    m = make_manifest(
        "reject_dual_zero_objective_feasible", "exclusion_certificate",
        sys_zero, cert_zero, eye(4), y,
        description="Zero-margin edge case: x=0 is feasible; PSD slack ok and "
                    "stationarity holds but y.rhs = 0 is not strictly negative.")
    add_fixture(fixtures, "reject_dual_zero_objective_feasible", m,
                "dual_reject", False, False,
                "Zero-margin edge case: feasible system x=0; y.rhs=0 not < 0.",
                ["farkas.dual_objective_negative", "farkas.claimed_margin"])

    m = copy.deepcopy(base_min_dual)
    y_bad = [F(0), F(2), F(-1), F(1)]
    m["reconstruction"]["reduced_y"] = rvec(y_bad)
    m["certificate"]["y"] = rvec(y_bad)
    m["certificate"]["claimed_dual_objective"] = rat(F(-1, 3))
    m["certificate"]["claimed_margin"] = rat(F(1, 3))
    m["certificate"].pop("psd_factors", None)  # isolate the non-PSD slack check
    add_fixture(fixtures, "reject_dual_nonpsd_slack", m,
                "dual_reject", False, False,
                "Stationarity holds and obj=-1/3<0, but slack S=[[0,1],[1,-1]] "
                "is not PSD (exact elimination finds negative pivot).",
                ["psd.block:moment"])

    m = copy.deepcopy(base_min_dual)
    m["certificate"]["psd_factors"]["moment"] = {
        "weights": ["-1", "1"],
        "vectors": [["1", "0"], ["0", "1"]],
    }
    add_fixture(fixtures, "reject_dual_negative_weight_factor", m,
                "dual_reject", False, False,
                "PSD slack is valid diag(0,1), but supplied factor has a negative "
                "weight (-1).", ["psd.factor:moment"])

    m = copy.deepcopy(base_min_dual)
    m["certificate"]["psd_factors"]["moment"] = {
        "L": [["1", "0"], ["0", "1"]], "D": ["0", "2"],
    }
    add_fixture(fixtures, "reject_dual_wrong_psd_factor", m,
                "dual_reject", False, False,
                "Slack diag(0,1) valid, but L D L^T = diag(0,2) != slack.",
                ["psd.factor:moment"])

    m = copy.deepcopy(base_toy_dual)
    del m["certificate"]["psd_factors"]["localizer"]
    add_fixture(fixtures, "reject_dual_incomplete_psd_factors", m,
                "dual_reject", False, False,
                "psd_factors omits the localizer block while slack is valid.",
                ["psd_factors.complete"])

    m = copy.deepcopy(base_min_dual)
    # asymmetric constraint coefficient: replace normalized e01 by [[0,1],[0,0]]
    m["system"]["psd_blocks"][0]["constraint_coeffs"][1] = [["0", "1"], ["0", "0"]]
    rehash(m)
    add_fixture(fixtures, "reject_dual_nonsymmetric_coeff", m,
                "dual_reject", False, False,
                "System coefficient matrix for equation 1 is not symmetric "
                "(hashes recomputed to isolate the structure failure).",
                ["system.structure"])

    m = copy.deepcopy(base_min_dual)
    m["system"]["rhs"][3] = 0.5   # JSON float, forbidden rational encoding
    rehash(m)
    add_fixture(fixtures, "reject_dual_float_in_system", m,
                "dual_reject", False, False,
                "rhs entry is a JSON float 0.5 (no floats allowed); hashes recomputed.",
                ["system.structure"])

    m = copy.deepcopy(base_min_dual)
    m["reconstruction"]["system_sha256"] = "0" * 64
    add_fixture(fixtures, "reject_dual_stale_system_hash", m,
                "dual_reject", False, False,
                "reconstruction.system_sha256 replaced by 64 zeros.",
                ["reconstruction.system_sha256"])

    m = copy.deepcopy(base_min_dual)
    m["reconstruction"]["blocks_sha256"] = "0" * 64
    add_fixture(fixtures, "reject_dual_stale_blocks_hash", m,
                "dual_reject", False, False,
                "reconstruction.blocks_sha256 replaced by 64 zeros.",
                ["reconstruction.blocks_sha256"])

    m = copy.deepcopy(base_min_dual)
    m["reconstruction"]["equations_sha256"] = "0" * 64
    add_fixture(fixtures, "reject_dual_stale_equations_hash", m,
                "dual_reject", False, False,
                "reconstruction.equations_sha256 replaced by 64 zeros.",
                ["reconstruction.equations_sha256"])

    m = copy.deepcopy(base_min_dual)
    m["system"]["rhs"][3] = "0"   # tampered data, stale hashes
    add_fixture(fixtures, "reject_dual_tampered_rhs_stale_hash", m,
                "dual_reject", False, False,
                "rhs tampered to 0 without recomputing hashes; system and "
                "equations hashes are stale.",
                ["reconstruction.system_sha256", "reconstruction.equations_sha256"])

    m = copy.deepcopy(base_min_dual)
    del m["reconstruction"]
    add_fixture(fixtures, "reject_dual_missing_reconstruction", m,
                "dual_reject", False, False,
                "reconstruction section removed entirely.",
                ["reconstruction.present"])

    m = copy.deepcopy(base_min_dual)
    m["reconstruction"]["map"] = m["reconstruction"]["map"][:3]
    add_fixture(fixtures, "reject_dual_map_row_mismatch", m,
                "dual_reject", False, False,
                "reconstruction.map has 3 rows but system has L=4 equations.",
                ["reconstruction.map"])

    m = copy.deepcopy(base_min_dual)
    y_bad = [F(1, 2), F(0), F(1), F(2)]
    m["reconstruction"]["reduced_y"] = rvec(y_bad)
    m["certificate"]["y"] = rvec(y_bad)
    m["certificate"]["claimed_dual_objective"] = rat(F(-1, 6))
    m["certificate"]["claimed_margin"] = rat(F(1, 6))
    m["certificate"].pop("psd_factors", None)  # isolate the stationarity failure
    add_fixture(fixtures, "reject_dual_free_variable_nonstationary", m,
                "dual_reject", False, False,
                "Slack diag(1/2,1) PSD and obj=-1/6<0, but free-variable "
                "stationarity sum = 1 != 0 (y=(1/2,0,1,2)).",
                ["farkas.free_variable_zero:x"])

    m = copy.deepcopy(base_min_dual)
    m["claim_type"] = "feasibility_certificate"
    add_fixture(fixtures, "reject_dual_claim_type_mismatch", m,
                "dual_reject", False, False,
                "Exclusion Farkas certificate labelled feasibility_certificate.",
                ["claim_type_matches_certificate"])

    m = copy.deepcopy(base_min_dual)
    m["system"]["rhs"][3] = "1/-3"   # negative denominator string
    rehash(m)
    add_fixture(fixtures, "reject_dual_negative_denominator", m,
                "dual_reject", False, False,
                "rhs entry '1/-3' has a negative denominator (invalid rational "
                "encoding); hashes recomputed.",
                ["system.structure"])

    m = copy.deepcopy(base_min_dual)
    m["system"]["psd_blocks"].append(copy.deepcopy(m["system"]["psd_blocks"][0]))
    rehash(m)
    add_fixture(fixtures, "reject_dual_duplicate_block_name", m,
                "dual_reject", False, False,
                "Duplicate block name 'moment' in system.psd_blocks; hashes recomputed.",
                ["system.structure"])

    m = copy.deepcopy(base_min_dual)
    del m["system"]["rhs"]
    add_fixture(fixtures, "reject_dual_missing_system_field", m,
                "dual_reject", False, False,
                "system.rhs key removed (required for hashable system).",
                ["system.hashable"])

    # ---------------- rejected: dual breakages (larger doubled) ----------------
    m = copy.deepcopy(base_big_dual)
    m["certificate"]["psd_factors"]["localizer_x"]["D"] = ["1/2", "-1/2"]
    add_fixture(fixtures, "reject_dual_doubled_negative_D_factor", m,
                "dual_reject", False, False,
                "Larger doubled example: localizer_x factor has negative D entry.",
                ["psd.factor:localizer_x"])

    m = copy.deepcopy(base_big_dual)
    del m["certificate"]["psd_factors"]["localizer_y"]
    add_fixture(fixtures, "reject_dual_doubled_missing_factor_block", m,
                "dual_reject", False, False,
                "Larger doubled example: psd_factors omits localizer_y.",
                ["psd_factors.complete"])

    m = copy.deepcopy(base_big_dual)
    m["reconstruction"]["reduced_system_sha256"] = "0" * 64
    add_fixture(fixtures, "reject_dual_doubled_reduced_system_hash", m,
                "dual_reject", False, False,
                "Larger doubled example: reduced_system_sha256 stale/mismatched.",
                ["reconstruction.reduced_system_sha256"])

    # ---------------- rejected: primal breakages (small) ----------------
    m = copy.deepcopy(base_toy_primal)
    # make x=(1/2,1/2,2) satisfy the constraints by changing rhs[11] to 2,
    # then replace the blocks by B(x) which are indefinite (equations still hold).
    m["system"]["rhs"][11] = "2"
    rehash(m)
    x_bad = [F(1, 2), F(1, 2), F(2)]
    M_bad = [[F(1), F(1, 2), F(1, 2)],
             [F(1, 2), F(1, 2), F(2)],
             [F(1, 2), F(2), F(1, 2)]]
    L_bad = [[F(1, 2), F(2)],
             [F(2), F(1, 2)]]
    m["certificate"]["blocks"] = {
        "moment": rmat(M_bad), "localizer": rmat(L_bad),
    }
    m["certificate"]["free_values"] = rvec(x_bad)
    add_fixture(fixtures, "reject_primal_nonpsd_blocks", m,
                "primal_reject", False, False,
                "All equations hold for x=(1/2,1/2,2) (rhs updated and rehashed) "
                "but both PSD blocks become indefinite.",
                ["primal.psd:moment", "primal.psd:localizer"])

    m = copy.deepcopy(base_toy_primal)
    m["certificate"]["free_values"] = ["3/5", "1/2", "1/4"]  # blocks stay PSD
    add_fixture(fixtures, "reject_primal_equation_mismatch", m,
                "primal_reject", False, False,
                "Blocks remain PSD but free value x1=3/5 violates ties and x1=1/2.",
                ["primal.equation:1", "primal.equation:3",
                 "primal.equation:8", "primal.equation:9"])

    m = copy.deepcopy(base_toy_primal)
    del m["certificate"]["blocks"]["localizer"]
    add_fixture(fixtures, "reject_primal_missing_block", m,
                "primal_reject", False, False,
                "Feasibility certificate omits required localizer block.",
                ["primal.block_keys"])

    m = copy.deepcopy(base_toy_primal)
    m["certificate"]["blocks"]["moment"][0][1] = 0.5
    m["certificate"]["blocks"]["moment"][1][0] = 0.5
    add_fixture(fixtures, "reject_primal_float_entry", m,
                "primal_reject", False, False,
                "Certificate block entry is a JSON float 0.5.",
                ["primal.psd:moment"])

    m = copy.deepcopy(base_toy_primal)
    m["certificate"]["blocks"]["localizer"] = [["1/2", "1/3"], ["1/4", "1/2"]]
    add_fixture(fixtures, "reject_primal_asymmetric_block", m,
                "primal_reject", False, False,
                "Localizer certificate block is not symmetric (1/3 != 1/4).",
                ["primal.psd:localizer"])

    m = copy.deepcopy(base_toy_primal)
    m["claim_type"] = "exclusion_certificate"
    add_fixture(fixtures, "reject_primal_claim_type_mismatch", m,
                "primal_reject", False, False,
                "Feasibility primal certificate labelled exclusion_certificate.",
                ["claim_type_matches_certificate"])

    m = copy.deepcopy(base_toy_primal)
    m["reconstruction"]["system_sha256"] = "0" * 64
    add_fixture(fixtures, "reject_primal_stale_system_hash", m,
                "primal_reject", False, False,
                "Feasible primal manifest with stale reconstruction.system_sha256.",
                ["reconstruction.system_sha256"])

    # ---------------- rejected: primal breakages (larger doubled) ----------------
    m = copy.deepcopy(base_big_primal)
    m["reconstruction"]["blocks_sha256"] = "0" * 64
    add_fixture(fixtures, "reject_primal_doubled_stale_blocks_hash", m,
                "primal_reject", False, False,
                "Larger doubled feasible primal: stale blocks_sha256.",
                ["reconstruction.blocks_sha256"])

    m = copy.deepcopy(base_big_primal)
    m["reconstruction"]["map"] = m["reconstruction"]["map"][:31]
    add_fixture(fixtures, "reject_primal_doubled_map_row_mismatch", m,
                "primal_reject", False, False,
                "Larger doubled feasible primal: map has 31 rows, system has L=32.",
                ["reconstruction.map"])

    m = copy.deepcopy(base_big_primal)
    del m["certificate"]["blocks"]["localizer_y"]
    add_fixture(fixtures, "reject_primal_doubled_missing_block", m,
                "primal_reject", False, False,
                "Larger doubled feasible primal: certificate omits localizer_y.",
                ["primal.block_keys"])

    m = copy.deepcopy(base_big_primal)
    m["certificate"]["free_values"][0] = 0.5  # JSON float
    add_fixture(fixtures, "reject_primal_doubled_float_free_value", m,
                "primal_reject", False, False,
                "Larger doubled feasible primal: free_values[0] is float 0.5.",
                ["primal.free_values"])

    m = copy.deepcopy(base_big_primal)
    m["certificate"]["blocks"]["localizer_y"] = [["-1/2", "0"], ["0", "1/4"]]
    add_fixture(fixtures, "reject_primal_doubled_nonpsd_block", m,
                "primal_reject", False, False,
                "Larger doubled feasible primal: localizer_y block has negative "
                "diagonal entry -1/2 (non-PSD).",
                ["primal.psd:localizer_y"])

    return fixtures, {
        "accept_dual_minimal_2x2": base_min_dual,
        "accept_dual_moment_localizer_3x3_2x2": base_toy_dual,
        "accept_primal_moment_localizer_3x3_2x2": base_toy_primal,
        "accept_dual_doubled_block_reduced_map": base_big_dual,
        "accept_primal_doubled_block_reduced_map": base_big_primal,
    }


def main() -> int:
    FIXTURES_DIR.mkdir(parents=True, exist_ok=True)
    EXPECTED_DIR.mkdir(parents=True, exist_ok=True)
    # clean stale JSON fixtures so the directory matches the generator exactly
    for old in sorted(FIXTURES_DIR.glob("*.json")):
        old.unlink()
    fixtures, _bases = build_all()
    seen = set()
    expected_entries = []
    for item in fixtures:
        fid = item["fixture_id"]
        assert fid not in seen, f"duplicate fixture_id {fid}"
        seen.add(fid)
        path = FIXTURES_DIR / (fid + ".json")
        text = json.dumps(item["manifest"], sort_keys=True, indent=2,
                          ensure_ascii=True, allow_nan=False) + "\n"
        path.write_text(text, encoding="utf-8")
        raw = path.read_bytes()
        expected_entries.append({
            "fixture_id": fid,
            "file": "fixtures/" + fid + ".json",
            "category": item["category"],
            "description": item["description"],
            "expected_ok": item["expected_ok"],
            "expected_accepted": item["expected_accepted"],
            "expected_verdict": item["expected_verdict"],
            "expected_failed_check_contains": item["expected_failed_check_contains"],
            "fixture_sha256": hashlib.sha256(raw).hexdigest(),
        })
    counts = {
        "total": len(expected_entries),
        "accept": sum(1 for e in expected_entries if e["expected_verdict"] == "accept"),
        "reject": sum(1 for e in expected_entries if e["expected_verdict"] == "reject"),
        "reject_as_certificate": sum(1 for e in expected_entries
                                     if e["expected_verdict"] == "reject_as_certificate"),
        "expected_ok_true": sum(1 for e in expected_entries if e["expected_ok"]),
        "expected_accepted_true": sum(1 for e in expected_entries
                                      if e["expected_accepted"]),
    }
    expected_doc = {
        "tool": "qd-p6-w20 rational_farkas fixture suite",
        "generated_by": "scripts/generate_fixtures.py",
        "target_verifier": "checks/verify_rational_farkas.py",
        "target_verifier_version": "1.0.0",
        "spec_source": "checks/verify_rational_farkas.py --schema (v1.0.0)",
        "counts": counts,
        "fixtures": expected_entries,
    }
    (EXPECTED_DIR / "expected_results.json").write_text(
        json.dumps(expected_doc, sort_keys=True, indent=2, ensure_ascii=True,
                   allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"ok": True, "counts": counts,
                      "fixtures_dir": str(FIXTURES_DIR),
                      "expected": str(EXPECTED_DIR / "expected_results.json")},
                     sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
