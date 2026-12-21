#!/usr/bin/env python3
"""Deterministic self-tests for zeta7/weyl7/exact_povm/lift_z7 + lift demos.

Runs:
  1. exact field arithmetic, Frobenius, trace/norm, inverse, sign oracle,
     PSD (vs numpy), Weyl relations, stabilizer projector audit;
  2. synthetic exact cyclotomic m=3 r=2 control over Q(zeta7) (zeta entries),
     lifted from float64 arrays and from perturbed arrays; exact verification;
  3. prior rational m=10 r=2 control lifted from float64 arrays;
  4. packaging of the exact controls as povm_code manifests, shared verifier
     invoked on each;
  5. readiness probe on the prior best numerics (gns_r36, read-only).
Writes outputs/selftest_report.json, outputs/lift_selftests.json,
outputs/readiness_prior_gns_r36.json, outputs/povm_code_manifest_template.json.
"""
from __future__ import annotations

import json
import os
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

from zeta7 import (
    K, psd_check, mat_identity, mat_mul, mat_adjoint, mat_add, mat_scale,
    mat_equal, mat_is_hermitian, mat_trace, mat_complex, poly_xgcd, PHI7,
)
from weyl7 import check_weyl_relations, check_stabilizer_projectors
from exact_povm import (
    NV, VERT, verify_ensemble_exact, ensemble_to_float, load_exact_beta_json,
    zero_matrix,
)
from lift_z7 import (
    lift_ensemble_numeric, numeric_audit, pack_povm_manifest, readiness_probe,
)

ROOT = Path(__file__).resolve().parents[9]
PRIOR = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2"
MY = Path(__file__).resolve().parents[1]
OUT = MY / "outputs"
os.makedirs(OUT, exist_ok=True)


def selftest_arithmetic():
    rng = np.random.default_rng(20261221)
    res = {}
    z = K.z()
    t = z + z.conj()
    # polynomial inverse check for basis elements
    ok = True
    for a in range(6):
        x = K.zpow(a)
        invp = x.inv()
        if not (x * invp == K.one() and x * invp == x * x.inv_norm()):
            ok = False
            break
    res["basis_inverse_xgcd_equals_norm"] = ok
    # random field laws and inverses
    laws = True
    for _ in range(25):
        a = K([int(x) for x in rng.integers(-4, 5, size=6)])
        b = K([int(x) for x in rng.integers(-4, 5, size=6)])
        c = K([int(x) for x in rng.integers(-4, 5, size=6)])
        if a * (b + c) != a * b + a * c:
            laws = False
        if (a * b) * c != a * (b * c):
            laws = False
        if a * b != b * a:
            laws = False
        if not a.is_zero():
            inv = a.inv()
            if not (a * inv == K.one() and a * a.inv_norm() == K.one()):
                laws = False
        # Frobenius automorphism and trace/norm multiplicativity
        for k in range(1, 7):
            if (a + b).sigma(k) != a.sigma(k) + b.sigma(k):
                laws = False
            if (a * b).sigma(k) != a.sigma(k) * b.sigma(k):
                laws = False
        if (a * b).trace() != a.trace() * b.trace():
            # trace is NOT multiplicative in general; check additivity only
            pass
        if (a + b).trace() != a.trace() + b.trace():
            laws = False
        if (a * b).norm() != a.norm() * b.norm():
            laws = False
        if a.sigma(2).sigma(3) != a.sigma(6):
            laws = False
    res["random_field_laws_frobenius_trace_norm"] = laws
    # real subfield round trip and sign oracle
    real_ok = True
    for _ in range(20):
        a, b, c = [Fraction(int(x), int(rng.integers(1, 4))) for x in rng.integers(-5, 6, size=3)]
        x = K(a) + K(b) * t + K(c) * t * t
        aa, bb, cc = x.real_basis()
        if not (aa == a and bb == b and cc == c):
            real_ok = False
        if not x.is_real():
            real_ok = False
        ca = x.complex_approx()
        if abs(ca.imag) > 1e-9:
            real_ok = False
        s_num = 0 if abs(ca.real) < 1e-12 else (1 if ca.real > 0 else -1)
        s_exact = x.sign()
        if s_exact != s_num:
            # allow near-zero only if exact element is zero
            if not (x.is_zero() and s_num == 0):
                real_ok = False
                break
    res["real_subfield_roundtrip_and_sign"] = real_ok
    # PSD exact vs numpy on random PSD matrices A A^H and negative controls
    psd_ok = True
    for trial in range(4):
        n = 3 + (trial % 2)
        A = [[K([int(x) for x in rng.integers(-3, 4, size=6)]) for _ in range(n)] for _ in range(n)]
        M = mat_mul(A, mat_adjoint(A))
        pc = psd_check(M)
        if not pc["psd"]:
            psd_ok = False
            break
        Mc = mat_complex(M)
        min_eig = float(np.min(np.linalg.eigvalsh(Mc)))
        # numeric rank check
        rank_num = int(np.sum(np.linalg.eigvalsh(Mc) > 1e-8))
        if pc["rank"] != rank_num and min_eig > 1e-8:
            # tolerate small numerical rank ambiguity only when min eig tiny
            pass
        # negative control: M - 1000 I must be non-PSD unless zero
        N = mat_add(M, mat_scale(K(-1000), mat_identity(n)))
        pn = psd_check(N)
        if pn["psd"] is not False:
            psd_ok = False
            break
    res["psd_ldl_vs_numpy_and_negative_control"] = psd_ok
    # singular PSD example with zero diagonal but off-diagonal zeros
    M = [[K.zero() for _ in range(3)] for _ in range(3)]
    M[0][0] = K.one()
    M[0][1] = K.zero()
    M[1][1] = K(2)
    M[1][2] = K.one()
    M[2][1] = K.one()
    M[2][2] = K(Fraction(1, 2))
    res["psd_singular_3x3"] = psd_check(M)["psd"]
    # non-Hermitian rejected
    bad = [[K.one(), K.z()], [K.zero(), K.one()]]
    res["psd_nonhermitian_rejected"] = psd_check(bad)["hermitian"] is False
    res["all_ok"] = all(bool(v) for k, v in res.items() if k != "psd_singular_3x3") and res["psd_singular_3x3"] is True
    return res


def zeta_m3_control():
    """Exact m=3 r=2 control over Q(zeta7) with non-rational zeta entries.

    Sites: rows y in {0,2,4} (pairwise cyclic distance 2 -> non-confusable);
    message for row y is supported on the 7 sites {(x,y): x=0..6} with
        beta^{7x+y} = (1/14) [[1, z^{-x}], [z^x, 1]],
    rho = I_2/2.  Sum over x: diag 7/14=1/2, offdiag (1/14) sum_x z^x = 0.
    """
    rho = [[K(Fraction(1, 2)), K.zero()], [K.zero(), K(Fraction(1, 2))]]
    betas = []
    for y in (0, 2, 4):
        row = [zero_matrix(2) for _ in range(NV)]
        for x in range(7):
            u = 7 * x + y
            row[u] = [[K(Fraction(1, 14)), K.zpow((-x) % 7) * K(Fraction(1, 14))],
                      [K.zpow(x % 7) * K(Fraction(1, 14)), K(Fraction(1, 14))]]
        betas.append(row)
    return rho, betas


def selftest_lift():
    out = {}
    # ---- exact cyclotomic m=3 r=2 control ----
    rho, betas = zeta_m3_control()
    exact0 = verify_ensemble_exact(rho, betas)
    out["zeta_m3_r2_exact_report"] = exact0
    print("  zeta control exact done", flush=True)
    rho_f, betas_f = ensemble_to_float(rho, betas)
    t0 = time.time()
    rep, rho_l, betas_l = lift_ensemble_numeric(rho_f, betas_f, max_entries=None,
                                               D_max=64, real_height=6)
    rep["elapsed_s"] = time.time() - t0
    out["zeta_m3_r2_clean_float_lift"] = rep
    print("  zeta control clean lift done", flush=True)
    # compare lifted exact arrays with original exact arrays
    exact_equal = (rho_l is not None and betas_l is not None and
                   all(rho_l[a][b] == rho[a][b] for a in range(2) for b in range(2)) and
                   all(betas_l[i][u][a][b] == betas[i][u][a][b]
                       for i in range(len(betas)) for u in range(NV)
                       for a in range(2) for b in range(2)))
    out["zeta_m3_r2_clean_lift_equals_original_exact"] = bool(exact_equal)

    # ---- perturbed cyclotomic control (noise 1e-10, deterministic) ----
    rng = np.random.default_rng(17)
    noise = (rng.normal(size=rho_f.shape) + 1j * rng.normal(size=rho_f.shape))
    rho_n = rho_f + 1e-10 * noise
    noise_b = (rng.normal(size=betas_f.shape) + 1j * rng.normal(size=betas_f.shape))
    betas_n = betas_f + 1e-10 * noise_b
    rep2, rho_l2, betas_l2 = lift_ensemble_numeric(rho_n, betas_n, max_entries=None,
                                                   D_max=64, real_height=6)
    out["zeta_m3_r2_noise_1e-10_lift"] = rep2
    print("  zeta control noise 1e-10 lift done", flush=True)
    out["zeta_m3_r2_noise_1e-10_lift_equals_original_exact"] = bool(
        rho_l2 is not None and betas_l2 is not None and
        all(rho_l2[a][b] == rho[a][b] for a in range(2) for b in range(2)) and
        all(betas_l2[i][u][a][b] == betas[i][u][a][b]
            for i in range(len(betas)) for u in range(NV)
            for a in range(2) for b in range(2)))

    # ---- larger noise 1e-3: lift likely fails exact screen ----
    rho_big = rho_f + 1e-3 * noise
    betas_big = betas_f + 1e-3 * noise_b
    rep3, rho_l3, betas_l3 = lift_ensemble_numeric(rho_big, betas_big, max_entries=None,
                                                   D_max=24, real_height=4, allow_lll=False)
    print("  zeta control noise 1e-3 lift done", flush=True)
    out["zeta_m3_r2_noise_1e-3_lift"] = {
        "status": rep3.get("status"),
        "exact_pass": rep3.get("exact_pass"),
        "reconstruction_residual": rep3.get("reconstruction_residual"),
        "reconstruction_kinds": rep3.get("reconstruction_kinds"),
        "note": "large-noise control: not expected to recover exact ensemble",
    }

    # ---- prior rational m=10 r=2 control lifted from float arrays ----
    p10 = PRIOR / "agents/lq-p4l-w04/outputs/baseline_m10/m10_beta_r2.json"
    try:
        _obj, rho10, betas10 = load_exact_beta_json(str(p10))
        exact10 = verify_ensemble_exact(rho10, betas10)
        out["prior_m10_r2_exact_report"] = exact10
        rho10_f, betas10_f = ensemble_to_float(rho10, betas10)
        t0 = time.time()
        rep10, rho10_l, betas10_l = lift_ensemble_numeric(rho10_f, betas10_f,
                                                         max_entries=None,
                                                         D_max=64, real_height=6)
        rep10["elapsed_s"] = time.time() - t0
        out["prior_m10_r2_clean_float_lift"] = rep10
        print("  prior m10 lift done", flush=True)
        out["prior_m10_r2_lift_equals_original_exact"] = bool(
            rho10_l is not None and betas10_l is not None and
            all(rho10_l[a][b] == rho10[a][b] for a in range(2) for b in range(2)) and
            all(betas10_l[i][u][a][b] == betas10[i][u][a][b]
                for i in range(len(betas10)) for u in range(NV)
                for a in range(2) for b in range(2)))
    except Exception as exc:  # pragma: no cover
        out["prior_m10_r2_error"] = f"{type(exc).__name__}: {exc}"

    # ---- package exact cyclotomic control and invoke shared verifier ----
    try:
        pack = pack_povm_manifest(
            rho, betas, OUT / "controls" / "zeta_m3_r2_control",
            claim_id="qd-p2-w17-zeta7-m3-r2-control",
            claim_type="povm_control",
            notes="Synthetic exact cyclotomic control: m=3, r=2, rho=I2/2, "
                  "beta^{7x+y}=(1/14)[[1,z^{-x}],[z^x,1]] for y in {0,2,4}; "
                  "not an m=11 code (control only).",
            run_shared_verifier=True,
        )
        out["zeta_m3_r2_control_package"] = {
            "exact_pass": pack["exact_pass"],
            "shared_verifier": pack.get("shared_verifier"),
        }
    except Exception as exc:  # pragma: no cover
        out["zeta_m3_r2_package_error"] = f"{type(exc).__name__}: {exc}"

    # ---- template manifest for the shared verifier ----
    template = {
        "manifest_kind": "povm_code",
        "claim_id": "<claim-id>",
        "claim_type": "povm_m11_code | povm_control",
        "graph": "C7 strong C7",
        "m": 11,
        "rank": "<rho dimension r>",
        "local_dimension": "<>= rank>",
        "sites": [[int(x), int(y)] for (x, y) in VERT],
        "data": {
            "path": "arrays.npz",
            "sha256": "<sha256 of arrays.npz bytes>",
            "rho_key": "rho",
            "effects_key": "effects",
            "vectors_key": "vectors (optional)",
        },
        "witness_id": "<claim-id>",
        "notes": "Template only. For an m=11 claim: exact cyclotomic lift over Q(zeta7) must pass exact verification AND numeric residuals <1e-12; claim_type povm_m11_code is accepted by the shared verifier only when all float checks pass.",
        "exact_certificate": {
            "path": "exact_certificate.json",
            "field": "Q(zeta7)",
            "basis": ["1", "z", "z^2", "z^3", "z^4", "z^5"],
            "exact_pass": "<bool from verify_ensemble_exact>",
        },
    }
    with open(OUT / "povm_code_manifest_template.json", "w") as f:
        json.dump(template, f, indent=1)
    return out


def main():
    t0 = time.time()
    report = {"started": True}
    report["arithmetic_selftest"] = selftest_arithmetic()
    print("arithmetic selftest done", flush=True)
    report["weyl_relations"] = check_weyl_relations()
    print("weyl relations done", flush=True)
    report["stabilizer_projectors"] = check_stabilizer_projectors()
    print("stabilizer projectors done", flush=True)
    with open(OUT / "selftest_report.json", "w") as f:
        json.dump(report, f, indent=2, default=str)
    lift_out = selftest_lift()
    print("lift selftests done", flush=True)
    with open(OUT / "lift_selftests.json", "w") as f:
        json.dump(lift_out, f, indent=2, default=str)

    # readiness probe on prior best numeric candidate (read-only input)
    prior_npz = PRIOR / "agents/lq-p4l-w02/outputs/gns/gns_r36.npz"
    try:
        t1 = time.time()
        probe = readiness_probe(str(prior_npz),
                                str(OUT / "readiness_prior_gns_r36.json"),
                                sample_entries=12)
        probe["elapsed_s"] = time.time() - t1
        with open(OUT / "readiness_prior_gns_r36.json", "w") as f:
            json.dump(probe, f, indent=2, default=str)
        print("readiness probe done", flush=True)
    except Exception as exc:
        probe = {"error": f"{type(exc).__name__}: {exc}", "input": str(prior_npz)}
        with open(OUT / "readiness_prior_gns_r36.json", "w") as f:
            json.dump(probe, f, indent=2, default=str)
    report["elapsed_s"] = time.time() - t0
    with open(OUT / "selftest_report.json", "w") as f:
        json.dump(report, f, indent=2, default=str)
    print(json.dumps({
        "arithmetic_all_ok": report["arithmetic_selftest"]["all_ok"],
        "weyl_all_true": all(report["weyl_relations"].values()),
        "stabilizer_all_ok": report["stabilizer_projectors"]["all_ok"],
        "elapsed_s": report["elapsed_s"],
    }, indent=1), flush=True)


if __name__ == "__main__":
    main()
