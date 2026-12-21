#!/usr/bin/env python3
"""Numerical-to-algebraic lifting / readiness pipeline for Q(zeta7).

Given float64 (or higher precision) candidate arrays rho, effects (betas):
  1. independent numerical residual audit (hermiticity, PSD min eig, trace,
     completeness, zero products over all 441 ordered confusable pairs);
  2. entry reconstruction over K = Q(zeta7) using
       a. Fraction.limit_denominator (rational entries),
       b. exhaustive common-denominator search over the real subfield
          Q(t), t = z+z^{-1}, with t-basis (1,t,t^2) and exact least-squares
          rounding of the constant coefficient,
       c. a pure-Python LLL integer-relation lift for general K entries:
          find small (n_0..n_5, q) with sum_j n_j z^j - q w ~ 0;
  3. exact verification of the reconstructed ensemble over K via
     exact_povm.verify_ensemble_exact (Fraction arithmetic + exact LDL^H PSD);
  4. a readiness report and a shared-schema `povm_code` manifest packager
     (arrays.npz + manifest.json + exact_certificate.json), with the shared
     verifier invoked as a subprocess.

No float-only result is ever called a certificate.  exact_pass is True only
if the exact Fraction verification of the lifted ensemble passes.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

from zeta7 import K
from exact_povm import (
    NV, VERT, CONF_PAIRS, verify_ensemble_exact, ensemble_to_float,
)


# ---------------------------------------------------------------------------
# Independent numerical residual audit
# ---------------------------------------------------------------------------
def numeric_audit(rho, betas, tol=1e-12):
    rho = np.asarray(rho, dtype=np.complex128)
    betas = np.asarray(betas, dtype=np.complex128)
    if rho.ndim != 2 or rho.shape[0] != rho.shape[1]:
        raise ValueError("rho must be square")
    if betas.ndim != 4 or betas.shape[1] != NV or betas.shape[2] != betas.shape[3]:
        raise ValueError("effects/betas must have shape (m, 49, r, r)")
    m, _, r, _ = betas.shape
    if rho.shape != (r, r):
        raise ValueError("rho/effects dimension mismatch")
    out = {"m": int(m), "r": int(r), "dim": int(NV)}
    out["hermiticity_rho"] = float(np.max(np.abs(rho - rho.conj().T)))
    herm_beta = 0.0
    min_eig_beta = float("inf")
    for i in range(m):
        for u in range(NV):
            B = betas[i, u]
            herm_beta = max(herm_beta, float(np.max(np.abs(B - B.conj().T))))
            h = 0.5 * (B + B.conj().T)
            min_eig_beta = min(min_eig_beta, float(np.min(np.linalg.eigvalsh(h))))
    out["hermiticity_beta_max"] = herm_beta
    hrho = 0.5 * (rho + rho.conj().T)
    out["min_eig_rho"] = float(np.min(np.linalg.eigvalsh(hrho)))
    out["min_eig_beta"] = float(min_eig_beta)
    tr = complex(np.trace(rho))
    out["trace_rho"] = [tr.real, tr.imag]
    out["trace_error"] = float(abs(tr - 1.0))
    rho_norm = float(np.linalg.norm(rho))
    out["rho_fro"] = rho_norm
    sums = betas.sum(axis=1)
    out["sum_residual"] = float(max(np.max(np.abs(sums[i] - rho)) for i in range(m)))
    out["sum_residual_rel"] = out["sum_residual"] / max(rho_norm, 1e-300)
    worst_prod = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in CONF_PAIRS:
                nrm = float(np.linalg.norm(betas[i, u] @ betas[j, v]))
                if nrm > worst_prod:
                    worst_prod = nrm
    out["cross_product_fro_max"] = float(worst_prod)
    out["cross_product_fro_rel"] = worst_prod / max(rho_norm ** 2, 1e-300)
    out["residual_metric"] = max(out["sum_residual"], out["cross_product_fro_max"])
    out["feasible_numeric_1e-12"] = bool(
        out["hermiticity_rho"] <= tol and out["hermiticity_beta_max"] <= tol
        and out["min_eig_rho"] >= -tol and out["min_eig_beta"] >= -tol
        and out["trace_error"] <= tol and out["sum_residual"] <= tol
        and out["residual_metric"] <= tol)
    return out


# ---------------------------------------------------------------------------
# Pure-Python LLL (exact integer arithmetic via Fraction Gram-Schmidt)
# ---------------------------------------------------------------------------
def _dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def _gso(B):
    n = len(B)
    dim = len(B[0])
    Bstar = []
    mu = [[Fraction(0)] * n for _ in range(n)]
    norm = []
    for i in range(n):
        vi = [Fraction(x) for x in B[i]]
        for j in range(i):
            if norm[j] == 0:
                continue
            coef = sum(Fraction(B[i][k]) * Bstar[j][k] for k in range(dim)) / norm[j]
            mu[i][j] = coef
            if coef:
                vi = [vi[k] - coef * Bstar[j][k] for k in range(dim)]
        Bstar.append(vi)
        norm.append(sum(x * x for x in vi))
    return Bstar, mu, norm


def _round_frac(x: Fraction) -> int:
    # nearest integer (ties away from zero is fine)
    if x >= 0:
        return (2 * x.numerator + x.denominator) // (2 * x.denominator)
    return -_round_frac(-x)


def lll_reduce(basis, delta=Fraction(3, 4), max_loops=500):
    """LLL-reduce an integer row basis; returns a new list of integer rows."""
    B = [[int(x) for x in row] for row in basis]
    n = len(B)
    if n <= 1:
        return B
    dim = len(B[0])
    k = 1
    loops = 0
    while k < n:
        loops += 1
        if loops > max_loops:
            break
        for j in range(k - 1, -1, -1):
            Bstar, mu, norm = _gso(B)
            if abs(mu[k][j]) > Fraction(1, 2):
                q = _round_frac(mu[k][j])
                if q != 0:
                    B[k] = [B[k][t] - q * B[j][t] for t in range(dim)]
        Bstar, mu, norm = _gso(B)
        if norm[k] >= (delta - mu[k][k - 1] ** 2) * norm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return B


# ---------------------------------------------------------------------------
# Entry reconstruction
# ---------------------------------------------------------------------------
def _z7_basis_complex():
    return [K.zpow(j).complex_approx() for j in range(6)]


_Z7_BASIS_FLOAT = _z7_basis_complex()
_T0_FLOAT = 2.0 * np.cos(2.0 * np.pi / 7.0)
_T0SQ_FLOAT = _T0_FLOAT * _T0_FLOAT


def reconstruct_rational(w: complex, D_max=64):
    """Best rational approximation to a (nearly) real number."""
    if abs(w.imag) > 1e-8 * max(1.0, abs(w.real)):
        return None
    q = Fraction(float(w.real)).limit_denominator(D_max)
    err = abs(float(q) - w.real)
    return {"kind": "rational", "D": q.denominator, "coeffs": [str(q.numerator), str(q.denominator)],
            "residual": float(err), "value": K(q)}


def reconstruct_real_subfield(w: complex, D_max=64, height=6):
    """Exhaustive common-denominator search in Q(t), t = z+z^{-1}.

    Find integers a,b,c,D with 1<=D<=D_max, |a|,|b|,|c|<=height such that
        (a + b t + c t^2)/D ~= Re(w)  (and Im(w) is negligible).
    For each (D,b,c) the optimal a is obtained by exact least-squares rounding.
    """
    if abs(w.imag) > 1e-8 * max(1.0, abs(w.real)):
        return None
    x = float(w.real)
    best = None
    for D in range(1, D_max + 1):
        Dx = D * x
        for b in range(-height, height + 1):
            partial = Dx - b * _T0_FLOAT
            for c in range(-height, height + 1):
                a = int(round(partial - c * _T0SQ_FLOAT))
                if abs(a) > height * D:  # allow coefficient bound proportional to D
                    continue
                val = (a + b * _T0_FLOAT + c * _T0SQ_FLOAT) / D
                err = abs(val - x)
                if best is None or err < best["residual"]:
                    best = {"kind": "real_subfield", "D": D, "a": a, "b": b, "c": c,
                            "residual": float(err),
                            "value": (K(a) + K(b) * (K.z() + K.z().conj())
                                      + K(c) * (K.z() + K.z().conj()) ** 2) / K(D)}
    return best


def _t2K(a: Fraction, b: Fraction, c: Fraction):
    """a + b*t + c*t^2 as K element."""
    t = K.z() + K.z().conj()
    return K(a) + K(b) * t + K(c) * t * t


def reconstruct_k_lll(w: complex, M_values=(10 ** 8, 10 ** 11), D_max=128,
                     height=64, tol_accept=1e-9):
    """Pure-Python LLL integer-relation lift to K = Q(zeta7).

    Builds the 7-row lattice in Z^9:
        row_j = (e_j, 0, round(M Re z^j), round(M Im z^j))  j=0..5
        row_w = (0,   1, round(M Re w),    round(M Im w))
    A short vector v yields q=-v[6], n_j=v[j] and sum_j n_j z^j - q w ~ 0,
    i.e. w ~ (1/q) sum_j n_j z^j with small denominator q and small height.
    """
    best = None
    re_w, im_w = float(w.real), float(w.imag)
    for M in M_values:
        basis = []
        for j in range(6):
            row = [0] * 9
            row[j] = 1
            zj = _Z7_BASIS_FLOAT[j]
            row[7] = int(round(M * zj.real))
            row[8] = int(round(M * zj.imag))
            basis.append(row)
        row_w = [0] * 9
        row_w[6] = 1
        row_w[7] = int(round(M * re_w))
        row_w[8] = int(round(M * im_w))
        basis.append(row_w)
        try:
            red = lll_reduce(basis)
        except Exception:
            continue
        # inspect rows and small combinations
        candidates = list(red)
        for i in range(len(red)):
            for j in range(i + 1, len(red)):
                candidates.append([red[i][t] + red[j][t] for t in range(9)])
                candidates.append([red[i][t] - red[j][t] for t in range(9)])
        for v in candidates:
            q = -v[6]
            if q == 0:
                continue
            ns = [int(x) for x in v[:6]]
            if q < 0:
                q = -q
                ns = [-x for x in ns]
            # reduce by gcd
            g = q
            for x in ns:
                g = _gcd(g, abs(x))
            if g > 1:
                q //= g
                ns = [x // g for x in ns]
            if q > D_max:
                continue
            if max(abs(x) for x in ns) > height * max(1, q):
                continue
            val = K([Fraction(x, q) for x in ns])
            err = abs(val.complex_approx() - w)
            if best is None or err < best["residual"]:
                best = {"kind": "lll_K", "D": q, "coeffs": ns,
                        "residual": float(err), "value": val, "M": M}
            if best is not None and best["residual"] <= 1e-14:
                return best
    return best


def _gcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def reconstruct_entry(w: complex, D_max=64, real_height=6, lll_M=(10 ** 8, 10 ** 11),
                     zero_tol=1e-13, allow_lll=True):
    """Reconstruct one complex entry as an element of K.

    Tries rational -> real-subfield exhaustive -> general K LLL, keeping the
    candidate with the smallest residual.  Returns a dict with 'value' (K),
    'residual', 'kind', and other metadata; or None if nothing meets 'tol'.
    """
    w = complex(w)
    if abs(w) <= zero_tol:
        return {"kind": "zero", "residual": float(abs(w)), "value": K.zero(), "D": 1}
    cands = []
    r = reconstruct_rational(w, D_max=min(D_max, 64))
    if r is not None:
        cands.append(r)
    r = reconstruct_real_subfield(w, D_max=min(D_max, 32), height=real_height)
    if r is not None:
        cands.append(r)
    if allow_lll:
        r = reconstruct_k_lll(w, M_values=lll_M, D_max=D_max,
                             height=max(16, real_height * 8))
        if r is not None:
            cands.append(r)
    if not cands:
        return None
    best = min(cands, key=lambda c: c["residual"])
    return best


# ---------------------------------------------------------------------------
# Ensemble lifting and readiness report
# ---------------------------------------------------------------------------
def _entry_stats(residuals):
    if not residuals:
        return {"n": 0, "max": 0.0, "mean": 0.0}
    arr = np.asarray(residuals, dtype=float)
    return {"n": int(arr.size), "max": float(arr.max()),
            "median": float(np.median(arr)), "mean": float(arr.mean())}


def lift_ensemble_numeric(rho_f, betas_f, max_entries=None, D_max=64,
                          real_height=6, allow_lll=True, verbose=False):
    """Reconstruct rho, effects over K and verify exactly (or screen).

    If max_entries is given, only the largest-magnitude entries are
    reconstructed (readiness screen for large candidates) and full exact
    verification is not attempted; status is then 'screened'.
    """
    rho_f = np.asarray(rho_f, dtype=np.complex128)
    betas_f = np.asarray(betas_f, dtype=np.complex128)
    m, _, r, _ = betas_f.shape
    # Build a list of all entries with their location and magnitude
    entries = []
    for a in range(r):
        for b in range(r):
            w = complex(rho_f[a, b])
            entries.append(("rho", a, b, w, abs(w)))
    for i in range(m):
        for u in range(NV):
            B = betas_f[i, u]
            for a in range(r):
                for b in range(r):
                    w = complex(B[a, b])
                    entries.append(("beta", i, u, a, b, w, abs(w)))
    # sort by magnitude descending if screening
    if max_entries is not None and len(entries) > max_entries:
        entries_sorted = sorted(entries, key=lambda e: -e[-1])[:max_entries]
        screened = True
    else:
        entries_sorted = entries
        screened = False
    cache = {}
    residuals = []
    kinds = {}
    recon = {}
    failures = 0
    n_done = 0
    for ent in entries_sorted:
        if ent[0] == "rho":
            _, a, b, w, _mag = ent
            key = "rho:%d:%d" % (a, b)
        else:
            _, i, u, a, b, w, _mag = ent
            key = ("beta", i, u, a, b)
        # group nearly-equal entries (noise <=1e-10) to avoid redundant LLL lifts; the
        # exact verification is always performed on the reconstructed ensemble.
        ckey = (round(w.real, 7), round(w.imag, 7))
        if ckey in cache:
            rec = cache[ckey]
        else:
            rec = reconstruct_entry(w, D_max=D_max, real_height=real_height,
                                    allow_lll=allow_lll)
            cache[ckey] = rec
        if rec is None:
            residuals.append(float(abs(w)))
            failures += 1
            continue
        residuals.append(rec["residual"])
        kinds[rec["kind"]] = kinds.get(rec["kind"], 0) + 1
        recon[key] = rec
        n_done += 1
        if verbose and n_done % 200 == 0:
            print(f"  reconstructed {n_done}/{len(entries_sorted)}", flush=True)
    report = {
        "n_entries_total": len(entries),
        "n_entries_attempted": len(entries_sorted),
        "screened": bool(screened),
        "reconstruction_residual": _entry_stats(residuals),
        "reconstruction_kinds": kinds,
        "n_failed_entries": failures,
        "exact_verification_attempted": False,
        "exact_pass": False,
    }
    if screened:
        report["status"] = "SCREENED_NOT_READY"
        return report, None, None
    # assemble exact K arrays; unreconstructed entries -> zero with recorded error
    rho = [[K.zero() for _ in range(r)] for _ in range(r)]
    for a in range(r):
        for b in range(r):
            rec = recon.get("rho:%d:%d" % (a, b))
            rho[a][b] = rec["value"] if rec is not None else K.zero()
    betas = []
    for i in range(m):
        row = []
        for u in range(NV):
            M = [[K.zero() for _ in range(r)] for _ in range(r)]
            for a in range(r):
                for b in range(r):
                    rec = recon.get(("beta", i, u, a, b))
                    if rec is not None:
                        M[a][b] = rec["value"]
            row.append(M)
        betas.append(row)
    exact = verify_ensemble_exact(rho, betas)
    report["exact_verification_attempted"] = True
    report["exact_report"] = exact
    report["exact_pass"] = bool(exact["exact_pass"])
    report["status"] = ("EXACT_VERIFIED" if exact["exact_pass"]
                        else "LIFT_RECONSTRUCTED_EXACT_SCREEN_FAILED")
    return report, rho, betas


# ---------------------------------------------------------------------------
# povm_code manifest packaging + shared verifier invocation
# ---------------------------------------------------------------------------
def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def campaign_root():
    # scripts -> agent -> agents -> pod2_quantum_lower -> round1 -> runs -> campaign
    return Path(__file__).resolve().parents[6]


def exact_certificate_dict(rho, betas, extra=None):
    return {
        "field": "Q(zeta7)=Q[z]/(z^6+z^5+z^4+z^3+z^2+z+1)",
        "basis": ["1", "z", "z^2", "z^3", "z^4", "z^5"],
        "coefficient_encoding": "lists of 6 rational strings (Fraction)",
        "rho": [[x.to_json() for x in row] for row in rho],
        "effects": [[[[x.to_json() for x in row] for row in betas[i][u]]
                     for u in range(NV)] for i in range(len(betas))],
        "extra": extra or {},
    }


def pack_povm_manifest(rho, betas, outdir, claim_id, claim_type="povm_control",
                       notes="", run_shared_verifier=True):
    """Write arrays.npz, manifest.json, exact_certificate.json and run verifier."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rho_f, betas_f = ensemble_to_float(rho, betas)
    npz_path = outdir / "arrays.npz"
    np.savez(npz_path, rho=rho_f, effects=betas_f)
    sha = _sha256_file(npz_path)
    r = rho_f.shape[0]
    m = betas_f.shape[0]
    exact = verify_ensemble_exact(rho, betas)
    cert = exact_certificate_dict(rho, betas, extra={
        "exact_verification": exact,
        "note": "exact algebraic certificate; float arrays are a lossy projection",
    })
    cert_path = outdir / "exact_certificate.json"
    with open(cert_path, "w") as f:
        json.dump(cert, f, indent=1)
    manifest = {
        "manifest_kind": "povm_code",
        "claim_id": claim_id,
        "claim_type": claim_type,
        "graph": "C7 strong C7",
        "m": int(m),
        "rank": int(r),
        "local_dimension": int(r),
        "sites": [[int(x), int(y)] for (x, y) in VERT],
        "data": {
            "path": "arrays.npz",
            "sha256": sha,
            "rho_key": "rho",
            "effects_key": "effects",
        },
        "witness_id": claim_id,
        "generator": "qd-p2-w17 lift_z7.py pack_povm_manifest",
        "notes": notes,
        "exact_certificate": {
            "path": "exact_certificate.json",
            "field": "Q(zeta7)",
            "basis": ["1", "z", "z^2", "z^3", "z^4", "z^5"],
            "exact_pass": bool(exact["exact_pass"]),
            "note": "exact algebraic verification is the authoritative check; "
                    "the shared verifier checks the float64 projection only",
        },
    }
    manifest_path = outdir / "manifest.json"
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=1)
    result = {
        "outdir": str(outdir),
        "arrays_npz": str(npz_path),
        "arrays_sha256": sha,
        "manifest": str(manifest_path),
        "exact_certificate": str(cert_path),
        "m": m, "rank": r, "claim_type": claim_type,
        "exact_pass": bool(exact["exact_pass"]),
        "exact_verification": exact,
    }
    if run_shared_verifier:
        verifier = campaign_root() / "checks" / "verify_lower_and_quantum.py"
        jout = outdir / "shared_verify.json"
        cmd = [sys.executable, "-B", "-W", "error", str(verifier),
               "--manifest", str(manifest_path), "--json-out", str(jout)]
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
        result["shared_verifier"] = {
            "command": cmd, "exit_code": proc.returncode,
            "stdout_tail": proc.stdout[-2000:], "stderr_tail": proc.stderr[-2000:],
            "json_out": str(jout), "json_out_exists": jout.is_file(),
        }
        if jout.is_file():
            with open(jout) as f:
                j = json.load(f)
            res0 = (j.get("results") or [{}])[0]
            result["shared_verifier"]["ok"] = j.get("ok")
            result["shared_verifier"]["status"] = res0.get("status")
            result["shared_verifier"]["accepted"] = res0.get("accepted")
    with open(outdir / "package_report.json", "w") as f:
        json.dump(result, f, indent=1)
    return result


# ---------------------------------------------------------------------------
# CLI: readiness probe on an .npz candidate
# ---------------------------------------------------------------------------
def load_npz_candidate(path):
    z = np.load(path, allow_pickle=False)
    rho = np.asarray(z["rho"], dtype=np.complex128)
    if "effects" in z.files:
        betas = np.asarray(z["effects"], dtype=np.complex128)
    elif "betas" in z.files:
        betas = np.asarray(z["betas"], dtype=np.complex128)
    else:
        raise ValueError("npz lacks effects/betas")
    return rho, betas


def readiness_probe(npz_path, out_json=None, sample_entries=12):
    rho_f, betas_f = load_npz_candidate(npz_path)
    audit = numeric_audit(rho_f, betas_f)
    m = betas_f.shape[0]
    r = rho_f.shape[0]
    probe = {
        "input": str(npz_path),
        "numeric_audit": audit,
        "gate_1e-12": bool(audit["feasible_numeric_1e-12"]),
    }
    # always sample-reconstruct the largest entries with bounded height
    rep, _, _ = lift_ensemble_numeric(rho_f, betas_f, max_entries=sample_entries,
                                      D_max=64, real_height=6, allow_lll=True)
    probe["sample_reconstruction"] = rep
    probe["sample_reconstruction_kinds"] = rep["reconstruction_kinds"]
    # also bound-denominator rational/flat approximation error diagnostic
    flat_errs = []
    for w in list(np.abs(rho_f.ravel())) + list(np.abs(betas_f[0].ravel())):
        if w <= 1e-12:
            continue
        q = Fraction(float(w)).limit_denominator(60)
        flat_errs.append(abs(float(q) - float(w)))
    probe["real_entry_limit_denominator_60_max_error"] = (
        float(max(flat_errs)) if flat_errs else 0.0)
    if audit["feasible_numeric_1e-12"] and m >= 1:
        # full lift attempt only if numerically plausible (<1e-12 gate)
        full, rho_e, betas_e = lift_ensemble_numeric(rho_f, betas_f, max_entries=None,
                                                    D_max=128, real_height=8)
        probe["full_lift"] = full
        probe["ready_for_m11_claim"] = bool(
            m == 11 and full.get("exact_pass") is True
            and rho_e is not None and betas_e is not None)
    else:
        probe["ready_for_m11_claim"] = False
        probe["note"] = ("numeric residual >= 1e-12: NOT a numerical survivor; "
                         "exact full lift not attempted (sample screen only)")
    if out_json:
        with open(out_json, "w") as f:
            json.dump(probe, f, indent=2, default=str)
    return probe


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz", required=True)
    ap.add_argument("--out-json", default=None)
    ap.add_argument("--sample-entries", type=int, default=12)
    args = ap.parse_args()
    pr = readiness_probe(args.npz, args.out_json, args.sample_entries)
    print(json.dumps(pr, indent=2, default=str))
