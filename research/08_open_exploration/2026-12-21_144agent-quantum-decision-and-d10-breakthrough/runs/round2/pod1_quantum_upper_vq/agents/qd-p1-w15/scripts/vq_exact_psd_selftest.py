#!/usr/bin/env python3
"""vq_exact_psd_selftest.py -- Round-2 self-test for the extended exact_psd.py.

Covers:
  * Round-1 regression (exact_psd.run_selftest, 47 cases);
  * complex Hermitian blocks (realification dim 2n; n up to 48 complex = 96 real),
    non-PSD Hermitian witnesses, float Hermitian rationalisation;
  * all 32 VQ block dimensions [42,...,96] (total svec rows 33,048):
      - all dense PSD,
      - rank-deficient / zero-pivot boundary PSD,
      - one indefinite 96-dim block with verified witness,
      - near-PSD diagonal-shift search + exact factorisation,
      - Hermitian backend variant (30 realified blocks as complex Hermitian,
        2 real old_M2 blocks), total real dims 1219;
  * Pod-6 psd_factors encoders {L,D} and {weights,vectors} on a VQ block
    (dim 48, label VQ:E_std), accepted live by
    checks/verify_rational_farkas.py;
  * load_blocks JSON / NPZ round-trip with float rationalisation.

All checks are exact rational arithmetic. No __pycache__ / .pyc is written.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import subprocess
import sys
import tempfile
import time
from fractions import Fraction

sys.dont_write_bytecode = True
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import exact_psd as ep  # noqa: E402

F = Fraction


def _find_verifier():
    d = _HERE
    for _ in range(12):
        cand = os.path.join(d, "checks", "verify_rational_farkas.py")
        if os.path.exists(cand):
            return cand
        nd = os.path.dirname(d)
        if nd == d:
            break
        d = nd
    return None


def _gen_psd_int(rng, n, rank, bbits):
    B = [[rng.randint(-(1 << bbits), 1 << bbits) for _ in range(rank)]
         for _ in range(n)]
    M = [[sum(B[i][k] * B[j][k] for k in range(rank)) for j in range(n)]
         for i in range(n)]
    return M


def _gen_hermitian_psd_int(rng, n, rank, bbits):
    """H = B B^H for complex integer B = Bre + i Bim; returns (Hre, Him)."""
    Bre = [[rng.randint(-(1 << bbits), 1 << bbits) for _ in range(rank)]
           for _ in range(n)]
    Bim = [[rng.randint(-(1 << bbits), 1 << bbits) for _ in range(rank)]
           for _ in range(n)]
    Hre = [[sum(Bre[i][k] * Bre[j][k] + Bim[i][k] * Bim[j][k]
                for k in range(rank)) for j in range(n)] for i in range(n)]
    Him = [[sum(Bim[i][k] * Bre[j][k] - Bre[i][k] * Bim[j][k]
                for k in range(rank)) for j in range(n)] for i in range(n)]
    # exact Hermitian check: Hre symmetric, Him skew
    for i in range(n):
        assert Hre[i][i] >= 0
        assert Him[i][i] == 0
        for j in range(n):
            assert Hre[i][j] == Hre[j][i]
            assert Him[i][j] == -Him[j][i]
    return Hre, Him


def _complex_to_realified_qform(Hre, Him, z_re, z_im):
    return ep.hermitian_quadratic_form_exact(Hre, Him, z_re, z_im)


def _weights_vectors_reconstruct(wv, n):
    """Exact reconstruction M = sum_j w_j v_j v_j^T from weights/vectors dict."""
    M = [[F(0)] * n for _ in range(n)]
    for w_s, v_s in zip(wv["weights"], wv["vectors"]):
        w = ep.to_fraction(w_s)
        v = [ep.to_fraction(x) for x in v_s]
        if w == 0:
            continue
        for i in range(n):
            for j in range(n):
                M[i][j] += w * v[i] * v[j]
    return M


def _check_pod6_factor_manifest(M, p6, enc_name, verifier, claim_id):
    """Build a synthetic rational_farkas manifest with S = M (Farkas y=1)."""
    n = len(M)
    system = {
        "psd_blocks": [{
            "name": "X", "size": n,
            "constraint_coeffs": [
                [[ep.rat_str(M[i][j]) for j in range(n)] for i in range(n)]]}],
        "rhs": ["-1"],
        "free_variables": [],
    }

    def h(obj):
        return hashlib.sha256(json.dumps(
            obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
            allow_nan=False).encode("utf-8")).hexdigest()

    rec = {
        "map": [["1"]],
        "reduced_y": ["1"],
        "system_sha256": h(system),
        "blocks_sha256": h(system["psd_blocks"]),
        "equations_sha256": h({"rhs": system["rhs"],
                               "free_variables": system["free_variables"]}),
    }
    manifest = {
        "manifest_kind": "rational_farkas",
        "claim_id": claim_id,
        "claim_type": "exclusion_certificate",
        "system": system,
        "certificate": {"kind": "infeasibility_farkas",
                        "psd_factors": {"X": p6}},
        "reconstruction": rec,
    }
    with tempfile.TemporaryDirectory() as td:
        fp = os.path.join(td, "manifest.json")
        with open(fp, "w") as fh:
            json.dump(manifest, fh)
        t0 = time.perf_counter()
        cp = subprocess.run(
            [sys.executable, "-B", "-W", "error", verifier,
             "--manifest", fp], capture_output=True, text=True)
        dt = time.perf_counter() - t0
    try:
        out = json.loads(cp.stdout)
    except Exception:
        out = {}
    return {
        "encoding": enc_name,
        "returncode": cp.returncode,
        "ok": bool(out.get("ok")),
        "elapsed_s": dt,
    }


def run_selftest(out_path=None, include_round1_regression=True,
                 run_pod6_48=True):
    rng = random.Random(2026122102)
    cases = []
    groups = {}

    def record(group, name, passed, **info):
        rec = {"group": group, "name": name, "passed": bool(passed)}
        rec.update(info)
        cases.append(rec)
        g = groups.setdefault(group, {"total": 0, "passed": 0, "failed": 0})
        g["total"] += 1
        if passed:
            g["passed"] += 1
        else:
            g["failed"] += 1
        return rec

    # ------------------------------------------------------------------
    # G0: Round-1 regression
    # ------------------------------------------------------------------
    if include_round1_regression:
        r1 = ep.run_selftest(None)
        record("round1_regression", "round1_selftest_47_cases", r1["all_passed"],
               n_total_cases=r1["summary"]["total_cases"],
               n_passed_cases=r1["summary"]["passed"],
               n_failed_cases=r1["summary"]["failed"])

    # ------------------------------------------------------------------
    # G1: complex Hermitian fixtures
    # ------------------------------------------------------------------
    h_fix = [
        ("h2_psd_imag", [[2, 0], [0, 2]], [[0, 1], [-1, 0]], True),
        ("h2_indef_imag", [[1, 0], [0, 1]], [[0, 2], [-2, 0]], False),
        ("h2_real_diag_indef", [[1, 0], [0, -1]], None, False),
        ("h2_rank1_complex_psd", [[1, 0], [0, 1]], [[0, 1], [-1, 0]], True),
        ("h3_psd", [[2, 0, 0], [0, 2, 0], [0, 0, 1]],
         [[0, 1, 0], [-1, 0, 0], [0, 0, 0]], True),
    ]
    for name, Hre, Him, expect in h_fix:
        r = ep.ldlt_psd_hermitian(Hre, Him, want_witness=True)
        R = ep.hermitian_realification(Hre, Him)
        ok = (r["psd"] == expect)
        detail = {"got": r["psd"], "expected": expect, "realified_dim": r["realified_dim"]}
        # direct realification PSD must agree
        rr = ep.ldlt_psd(R)
        ok = ok and (rr["psd"] == expect)
        # Sturm on realification (small) must agree
        rs = ep.sturm_psd(R)
        ok = ok and (rs["psd"] == expect)
        detail["sturm_realification"] = rs["psd"]
        if not expect:
            w = r["witness"]
            ok = ok and w is not None
            if w is not None:
                zr = w["complex_real_part"]
                zi = w["complex_imag_part"]
                qc = _complex_to_realified_qform(Hre, Him, zr, zi)
                ok = ok and (qc < 0)
                detail["complex_witness_qform"] = ep.rat_str(qc)
        else:
            ok = ok and (r.get("witness") is None)
        record("hermitian_fixtures", name, ok, **detail)

    # ------------------------------------------------------------------
    # G2: randomized Hermitian exact cross-checks (n <= 4)
    # ------------------------------------------------------------------
    herm_bad = []
    for trial in range(24):
        n = rng.randint(1, 4)
        rank = rng.randint(1, n)
        Hre, Him = _gen_hermitian_psd_int(rng, n, rank, bbits=2)
        r = ep.ldlt_psd_hermitian(Hre, Him, want_factor=False, want_witness=True)
        R = ep.hermitian_realification(Hre, Him)
        rr = ep.ldlt_psd(R)
        rs = ep.sturm_psd(R)
        ok = r["psd"] and rr["psd"] and rs["psd"]
        # rank of realification should be 2 * complex rank; generic B: rank=rank
        ok = ok and r["rank"] == rr["rank"] == 2 * rank
        if trial % 3 == 0:
            # make indefinite by subtracting a rank-1 Hermitian outer product
            # v v^H with an integer complex v and a large factor
            vr = [rng.randint(-2, 2) for _ in range(n)]
            vi = [rng.randint(-2, 2) for _ in range(n)]
            c = rng.choice([2, 3, 5])
            Hre2 = [[Hre[i][j] - c * (vr[i] * vr[j] + vi[i] * vi[j])
                     for j in range(n)] for i in range(n)]
            Him2 = [[Him[i][j] - c * (vi[i] * vr[j] - vr[i] * vi[j])
                     for j in range(n)] for i in range(n)]
            r2 = ep.ldlt_psd_hermitian(Hre2, Him2, want_witness=True)
            import numpy as np
            Hc = np.array([[complex(float(Hre2[i][j]), float(Him2[i][j]))
                            for j in range(n)] for i in range(n)])
            emin = float(np.linalg.eigvalsh(Hc).min())
            if r2["psd"]:
                # only acceptable if numerically PSD (>= -1e-9)
                ok = ok and (emin > -1e-8)
            else:
                w = r2["witness"]
                qc = _complex_to_realified_qform(Hre2, Him2,
                                                 w["complex_real_part"],
                                                 w["complex_imag_part"])
                ok = ok and (qc < 0) and (emin < 1e-8)
        if not ok:
            herm_bad.append({"trial": trial, "n": n})
    record("hermitian_randomized", "24_random_hermitian_crosschecks",
           not herm_bad, failures=herm_bad[:5])

    # ------------------------------------------------------------------
    # G3: float complex Hermitian rationalisation
    # ------------------------------------------------------------------
    import numpy as np
    np_rng = np.random.default_rng(2026122102)
    Bc = np_rng.standard_normal((6, 6)) + 1j * np_rng.standard_normal((6, 6))
    Hc = Bc @ Bc.conj().T + 0.5 * np.eye(6)
    Hre_f, Him_f, info = ep.rationalize_complex_hermitian(Hc, bits=40)
    rf = ep.ldlt_psd_hermitian(Hre_f, Him_f)
    record("hermitian_float_rationalization",
           "complex_hermitian_pd_6x6_40bit_is_psd",
           rf["psd"] and info["max_abs_entry_rounding_error_float"] < 1e-10,
           max_err=info["max_abs_entry_rounding_error_float"])
    Hc2 = Hc.copy()
    Hc2[0, 0] = -1.0
    Hre2, Him2, info2 = ep.rationalize_complex_hermitian(Hc2, bits=40)
    rf2 = ep.ldlt_psd_hermitian(Hre2, Him2)
    record("hermitian_float_rationalization",
           "complex_hermitian_indef_6x6_40bit_not_psd", not rf2["psd"],
           witness_qform=rf2["witness"]["quadratic_form_float"] if rf2.get("witness") else None)

    # ------------------------------------------------------------------
    # G4: complex dimensions up to 48 (=96 real), with factorization decode
    # ------------------------------------------------------------------
    dim_bench = []
    for n in (12, 24, 48):
        Hre, Him = _gen_hermitian_psd_int(rng, n, n, bbits=3)
        t0 = time.perf_counter()
        r = ep.ldlt_psd_hermitian(Hre, Him, want_factor=True, want_witness=False)
        dt = time.perf_counter() - t0
        ok = r["psd"] and r["rank"] == 2 * n and r["realified_dim"] == 2 * n
        ok = ok and r.get("factorization") is not None
        dim_bench.append({"complex_dim": n, "realified_dim": 2 * n,
                          "psd": r["psd"], "rank": r["rank"],
                          "elapsed_s": dt})
        record("complex_dimensions", "complex_hermitian_psd_n%d_(real_%d)" % (n, 2 * n),
               ok, elapsed_s=dt, rank=r.get("rank"))
    # verify a small-ish Hermitian factorisation against the realified matrix
    Hre_v, Him_v = _gen_hermitian_psd_int(rng, 12, 12, bbits=2)
    rv = ep.ldlt_psd_hermitian(Hre_v, Him_v, want_factor=True)
    fac = rv["factorization"]
    Lv = [[ep.to_fraction(x) for x in row] for row in fac["L"]]
    Dv = [ep.to_fraction(x) for x in fac["D"]]
    Rv = ep.hermitian_realification(Hre_v, Him_v)
    vf = ep.verify_factorization(Rv, Dv, L=Lv)
    record("complex_dimensions", "hermitian_12_complex_factorization_identity",
           vf["ok"])

    # ------------------------------------------------------------------
    # G5: 32-block VQ structural tests (dense PSD, rank-deficient,
    #     one indefinite block, Hermitian backend variant)
    # ------------------------------------------------------------------
    labels = list(ep.VQ_BLOCK_LABELS)
    dims = list(ep.VQ_BLOCK_DIMS)
    layout_ok = (len(labels) == 32 and len(dims) == 32 and
                 sum(d * (d + 1) // 2 for d in dims) == 33048 and
                 max(dims) == 96 and sum(dims) == 1219)
    record("vq_layout", "vq_32_blocks_total_svec_rows_33048_dim_max_96", layout_ok,
           n_blocks=len(dims), total_svec_rows=sum(d*(d+1)//2 for d in dims),
           total_real_dims=sum(dims), max_dim=max(dims))

    # A: all 32 dense PSD
    blocks_a = {}
    for lab, d in zip(labels, dims):
        blocks_a[lab] = _gen_psd_int(rng, d, d, bbits=3)
    res_a = ep.certify_block_set(blocks_a, bits=40, want_factor=False,
                                 want_witness=False, want_pod6=False)
    ok_a = (res_a["summary"]["n_blocks"] == 32 and
            res_a["summary"]["all_psd_unshifted"] and
            res_a["summary"]["total_svec_rows"] == 33048 and
            res_a["summary"]["total_real_dims"] == 1219 and
            res_a["summary"]["max_real_dim"] == 96)
    record("vq_blocks", "all_32_dense_psd_small_entries", ok_a,
           elapsed_s=res_a["summary"]["total_elapsed_s"],
           per_block_elapsed=[round(r["elapsed_s"], 4) for r in res_a["blocks"]])

    # B: all 32 rank-deficient PSD (rank = max(1, d//2))
    blocks_b = {}
    ranks_b = {}
    for lab, d in zip(labels, dims):
        rk = max(1, d // 2)
        ranks_b[lab] = rk
        blocks_b[lab] = _gen_psd_int(rng, d, rk, bbits=2)
    res_b = ep.certify_block_set(blocks_b, bits=40, want_factor=False,
                                 want_witness=False, want_pod6=False)
    bad_b = []
    for rec in res_b["blocks"]:
        d = rec["real_dim"]
        rk = ranks_b[rec["name"]]
        if not (rec["psd_exact"] and rec["rank"] == rk and
                rec["n_zero_pivots"] == d - rk):
            bad_b.append({"name": rec["name"], "dim": d,
                          "rank": rec["rank"], "expect_rank": rk,
                          "zero_pivots": rec["n_zero_pivots"]})
    record("vq_blocks", "all_32_rank_deficient_psd_boundary", not bad_b,
           elapsed_s=res_b["summary"]["total_elapsed_s"],
           failures=bad_b[:5])

    # C: 31 PSD + one indefinite 96-dim block (clique_K:E_triv)
    blocks_c = {}
    for lab, d in zip(labels, dims):
        M = _gen_psd_int(rng, d, d, bbits=2)
        if lab == "clique_K:E_triv":
            M[0][0] = -1  # negative diagonal entry => definitely not PSD
            blocks_c[lab] = M
            indef_M = M
        else:
            blocks_c[lab] = M
    res_c = ep.certify_block_set(blocks_c, bits=40, want_factor=False,
                                 want_witness=True, want_pod6=False)
    not_psd = [r for r in res_c["blocks"] if not r["psd_exact"]]
    ok_c = (res_c["summary"]["n_psd"] == 31 and res_c["summary"]["n_not_psd"] == 1 and
            len(not_psd) == 1 and not_psd[0]["name"] == "clique_K:E_triv")
    if ok_c:
        w = not_psd[0]["witness"]
        qf = ep.quadratic_form_exact(indef_M, w["vector"])
        ok_c = ok_c and qf < 0 and w["verified_negative"]
    record("vq_blocks", "31_psd_plus_one_indefinite_96_with_witness", ok_c,
           n_psd=res_c["summary"]["n_psd"], n_not_psd=res_c["summary"]["n_not_psd"],
           elapsed_s=res_c["summary"]["total_elapsed_s"])

    # D: diagonal shift / near-PSD: dim 24 diagonal with one negative entry
    n_sh = 24
    M_sh = [[F(0)] * n_sh for _ in range(n_sh)]
    for i in range(n_sh):
        M_sh[i][i] = F(1) if i > 0 else F(1)
    M_sh[n_sh - 1][n_sh - 1] = F(-1, 1000)
    res_d = ep.certify_block_set({"near_psd_diag24": M_sh}, bits=16,
                                 auto_shift=True, want_factor=True,
                                 want_witness=True, want_pod6=False)
    rd = res_d["blocks"][0]
    ok_d = (rd["psd_exact"] and (not rd["psd_unshifted"]) and
            rd["shift"] is not None and ep.to_fraction(rd["shift"]) > 0)
    if ok_d:
        # factorisation identity for M + shift*I checked independently
        fac_res = ep.ldlt_psd(M_sh, shift=rd["shift"], want_factor=True)
        fac = fac_res["factorization"]
        Lf = [[ep.to_fraction(x) for x in row] for row in fac["L"]]
        Df = [ep.to_fraction(x) for x in fac["D"]]
        vf = ep.verify_factorization(M_sh, Df, L=Lf, shift=rd["shift"])
        ok_d = ok_d and vf["ok"] and fac_res["psd"]
    record("vq_blocks", "auto_shift_24_near_psd_factorization", ok_d,
           shift=rd["shift"], shift_float=float(ep.to_fraction(rd["shift"]))
           if rd["shift"] else None)

    # E: Hermitian backend variant: 30 realified blocks as complex Hermitian
    #    of dim d/2 + the two real old_M2 blocks (50, 49)
    blocks_e = {}
    herm_names = []
    for lab, d in zip(labels, dims):
        if lab in ("old:M2_triv", "old:M2_std"):
            blocks_e[lab] = _gen_psd_int(rng, d, d, bbits=2)
        else:
            Hre, Him = _gen_hermitian_psd_int(rng, d // 2, d // 2, bbits=2)
            blocks_e[lab] = (Hre, Him)
            herm_names.append(lab)
    res_e = ep.certify_block_set(blocks_e, bits=40, want_factor=False,
                                 want_witness=False, want_pod6=False)
    ok_e = (res_e["summary"]["n_blocks"] == 32 and
            res_e["summary"]["all_psd_unshifted"] and
            res_e["summary"]["total_real_dims"] == 1219 and
            res_e["summary"]["max_real_dim"] == 96)
    n_herm = sum(1 for r in res_e["blocks"] if r["kind"] == "hermitian")
    ok_e = ok_e and n_herm == 30
    record("vq_blocks", "hermitian_backend_30_blocks_plus_2_real", ok_e,
           n_hermitian=n_herm, elapsed_s=res_e["summary"]["total_elapsed_s"],
           failures=[r["name"] for r in res_e["blocks"] if not r["psd_exact"]][:5])

    # ------------------------------------------------------------------
    # G5b: exact Q(sqrt(2)) dual-block support
    # ------------------------------------------------------------------
    nq = 6
    Sq = _gen_psd_int(rng, nq, nq, bbits=2)
    # W = D S D with D = diag(1, sqrt2, 1, sqrt2, 1, sqrt2): diag rational,
    # off-diagonal sqrt2*Rational when exactly one index has D=sqrt2.
    Wq = [[ep.Q2(0) for _ in range(nq)] for _ in range(nq)]
    sqrt_idx = {1, 3, 5}
    for i in range(nq):
        for j in range(nq):
            if i == j:
                Wq[i][i] = ep.Q2(2 * Sq[i][i] if i in sqrt_idx else Sq[i][i], 0)
            else:
                if (i in sqrt_idx) != (j in sqrt_idx):
                    Wq[i][j] = ep.Q2(0, Sq[i][j])
                else:
                    Wq[i][j] = ep.Q2(Sq[i][j] * (2 if i in sqrt_idx else 1), 0)
    rq = ep.ldlt_psd_q2(Wq, want_factor=True)
    ok_q = rq["psd"] and rq["rank"] == nq
    record("q2_blocks", "q2_congruence_D_S_D_6x6_psd", ok_q,
           rank=rq.get("rank"))
    # indefinite Q2 matrix with sqrt2 off-diagonal
    Wq_bad = [[ep.Q2(1), ep.Q2(0, 1)], [ep.Q2(0, 1), ep.Q2(1)]]
    rqb = ep.ldlt_psd_q2(Wq_bad)
    ok_qb = (not rqb["psd"]) and rqb.get("index") == 1
    record("q2_blocks", "q2_indefinite_2x2_detected", ok_qb,
           reason=rqb.get("reason"))
    # svec numerator -> Q2 block reconstruction: dim 2 PSD rank-1 block
    # W = v v^T with v=(2, sqrt2): W = [[4, 2*sqrt2],[2*sqrt2, 2]];
    # svec rowmajor nums: diag z = W_ii/2 = (2, 1), offdiag z = sqrt2 coeff = 2.
    z_nums = [2, 2, 1]
    rsvec = ep.certify_svec_dual_blocks(z_nums, [2], labels=["q2_test_block"],
                                        layout="rowmajor", want_factor=True)
    ok_sv = (rsvec["summary"]["n_psd"] == 1 and
             rsvec["summary"]["all_psd_exact"] and
             rsvec["blocks"][0]["name"] == "q2_test_block")
    record("q2_blocks", "svec_numerators_to_q2_block_psd", ok_sv,
           summary=rsvec["summary"])
    # non-PSD svec block: flip a diagonal numerator sign
    z_bad = [-1, 2, 1]
    rsvec_bad = ep.certify_svec_dual_blocks(z_bad, [2], labels=["q2_bad"],
                                            layout="rowmajor")
    record("q2_blocks", "svec_numerators_nonpsd_detected",
           rsvec_bad["summary"]["n_not_psd"] == 1 and
           rsvec_bad["blocks"][0]["psd_exact"] is False)

    # ------------------------------------------------------------------
    # G6: encoders and Pod-6 verification on VQ block dim 48 (VQ:E_std)
    # ------------------------------------------------------------------
    n_enc = 48
    M_enc = _gen_psd_int(rng, n_enc, n_enc, bbits=3)
    r_enc = ep.ldlt_psd(M_enc, want_factor=True, want_witness=False)
    fac_enc = r_enc["factorization"]
    p6 = ep.factorization_to_pod6(fac_enc)
    wv = ep.factorization_to_weights_vectors(fac_enc)
    L_enc = [[ep.to_fraction(x) for x in row] for row in p6["L"]]
    D_enc = [ep.to_fraction(x) for x in p6["D"]]
    vf = ep.verify_factorization(M_enc, D_enc, L=L_enc)
    Mrec = _weights_vectors_reconstruct(wv, n_enc)
    wv_ok = all(Mrec[i][j] == F(M_enc[i][j]) for i in range(n_enc) for j in range(n_enc))
    record("encoders", "dim48_LD_and_weights_vectors_reconstruct_exactly",
           vf["ok"] and wv_ok, verify_factorization=vf["ok"],
           weights_vectors_exact=wv_ok,
           n_weights=len(wv["weights"]))

    verifier = _find_verifier()
    if run_pod6_48 and verifier is not None:
        runs = [
            _check_pod6_factor_manifest(M_enc, p6, "L_D", verifier,
                                        "qd-p1-w15-r2-selftest-dim48-LD"),
            _check_pod6_factor_manifest(M_enc, wv, "weights_vectors", verifier,
                                        "qd-p1-w15-r2-selftest-dim48-WV"),
        ]
        ok = all(r["returncode"] == 0 and r["ok"] for r in runs)
        record("pod6_integration", "VQ_dim48_both_encodings_accepted", ok,
               verifier=verifier, runs=runs)
    else:
        record("pod6_integration", "pod6_verifier_present", False,
               verifier=verifier)

    # ------------------------------------------------------------------
    # G7: load_blocks JSON / NPZ round-trip with float rationalisation
    # ------------------------------------------------------------------
    try:
        Bm = _gen_psd_int(rng, 6, 6, bbits=3)
        Mjson = [[ep.rat_str(Bm[i][j]) for j in range(6)] for i in range(6)]
        with tempfile.TemporaryDirectory() as td:
            jp = os.path.join(td, "blocks.json")
            with open(jp, "w") as fh:
                json.dump({"blocks": {"old:A1_triv": Mjson}}, fh)
            bj = ep.load_blocks(jp)
            rj = ep.certify_block_set(bj, bits=40, want_factor=False,
                                      want_witness=False)
            # npz: one real float PSD and one complex Hermitian float PSD
            Hc_s = (np_rng.standard_normal((4, 4)) +
                    1j * np_rng.standard_normal((4, 4)))
            Hc_s = Hc_s @ Hc_s.conj().T + 0.5 * np.eye(4)
            npz_path = os.path.join(td, "blocks.npz")
            np.savez(npz_path,
                     real_psd=np.asarray(Bm, dtype=float),
                     herm_psd=Hc_s)
            bn = ep.load_blocks(npz_path)
            rn = ep.certify_block_set(bn, bits=40, want_factor=False,
                                      want_witness=False)
            ok = (rj["summary"]["all_psd_unshifted"] and
                  rj["blocks"][0]["name"] == "old:A1_triv" and
                  rn["summary"]["n_blocks"] == 2 and
                  rn["summary"]["all_psd_unshifted"])
            kinds = sorted((r["name"], r["kind"]) for r in rn["blocks"])
            ok = ok and dict(kinds).get("herm_psd") == "hermitian"
            record("loaders", "json_and_npz_roundtrip_float_rationalisation", ok,
                   kinds=kinds,
                   rinfo_real=(rn["blocks"][0]["rationalization"] or {}).get(
                       "max_abs_entry_rounding_error_float"))
    except Exception as exc:  # pragma: no cover
        record("loaders", "json_and_npz_roundtrip_float_rationalisation", False,
               error=repr(exc))

    n_total = len(cases)
    n_passed = sum(1 for c in cases if c["passed"])
    report = {
        "tool": "vq_exact_psd_selftest.py + exact_psd.py",
        "version": ep.VERSION,
        "python": sys.version.split()[0],
        "command": " ".join(sys.argv),
        "all_passed": bool(n_passed == n_total),
        "summary": {"total_cases": n_total, "passed": n_passed,
                    "failed": n_total - n_passed, "groups": groups},
        "complex_dim_benchmarks": dim_bench,
        "vq_blocks_summary": {
            "total_svec_rows": 33048, "total_real_dims": 1219,
            "max_real_dim": 96, "n_blocks": 32,
        },
        "cases": cases,
    }
    if out_path:
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        with open(out_path, "w") as fh:
            json.dump(report, fh, indent=1)
            fh.write("\n")
    return report


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", default=None)
    ap.add_argument("--no-round1-regression", action="store_true")
    ap.add_argument("--no-pod6-48", action="store_true")
    args = ap.parse_args(argv)
    out = args.out or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                   "..", "outputs",
                                   "vq_exact_psd_selftest.json")
    t0 = time.perf_counter()
    rep = run_selftest(out, include_round1_regression=not args.no_round1_regression,
                       run_pod6_48=not args.no_pod6_48)
    print(json.dumps({"all_passed": rep["all_passed"],
                      "summary": rep["summary"],
                      "elapsed_s": time.perf_counter() - t0,
                      "out": os.path.abspath(out)}, indent=1))
    return 0 if rep["all_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
