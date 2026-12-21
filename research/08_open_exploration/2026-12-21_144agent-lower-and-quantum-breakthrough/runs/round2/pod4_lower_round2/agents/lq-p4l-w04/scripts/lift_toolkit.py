#!/usr/bin/env python3
"""lift_toolkit.py -- exact algebraic/rational lift toolkit for numerical
entanglement-assisted POVM candidates on C7⊠².

Given a numerical candidate (small residual, close to zero-error feasibility),
attempt to replace it by an EXACT algebraic witness and decide exact validity.

Tools
-----
(a) rational_lift(model, denominators): round every matrix entry to a rational
    via Fraction.limit_denominator(D) for a sweep of D, rebuild the exact
    JSON witness (real Q or Gaussian Q(i) fields) and run the exact verifier.
(b) algebraic_detect_scalar(z, D, tol) / algebraic_lift(model, ...): detect
    entries in Q, Q(i), Q(sqrt(2)), Q(rho) (rho=2cos(pi/7)) and Q(zeta_7);
    fit rational coefficients in the corresponding power basis, rebuild the
    exact number-field witness and run the exact verifier.
(c) value_cluster_lift / symmetry_lift: if the candidate is near-structured,
    cluster entries / average over detected symmetries of C7⊠² and message
    permutations, then rational-reconstruct orbit representatives and verify.

Everything here is independent of common/c7sq.py: it uses only
verify_povm_witness.py (which itself has no campaign imports) and numpy.

Exactness philosophy: a numerical residual is NEVER accepted as a proof.
Candidate rationals/algebraic numbers are only *proposals*; the exact verifier
(hermitian / sum / zero-product exact equalities, exact PSD via rational or
number-field LDL^T) decides.  Float-only claims are rejected because rounding
destroys exact equalities: a generic perturbation of an exact witness violates
the exact zero-product equations at O(1) after rational rounding, even when
the float residual is ~1e-14.
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import verify_povm_witness as V  # noqa: E402

N7 = 7
NV = 49
ZETA7 = complex(math.cos(2 * math.pi / 7), math.sin(2 * math.pi / 7))
RHO7 = 2 * math.cos(math.pi / 7)

FIELD_BASES = {
    "Q": ([complex(1.0, 0.0)], 0),
    "Q(i)": ([complex(1.0, 0.0), complex(0.0, 1.0)], 1),
    "Q(sqrt(2))": ([complex(1.0, 0.0), complex(math.sqrt(2.0), 0.0)], 2),
    "Q(rho)": ([complex(1.0, 0.0), complex(RHO7, 0.0), complex(RHO7 * RHO7, 0.0)], 3),
    "Q(zeta7)": ([complex(ZETA7 ** k) for k in range(6)], 6),
}
FIELD_PRESET_NAMES = {
    "Q": None,
    "Q(i)": "Q(i)",
    "Q(sqrt(2))": "Q(sqrt(2))",
    "Q(rho)": "Q(rho)",
    "Q(zeta7)": "Q(zeta7)",
}


# ---------------------------------------------------------------------------
# canonical numeric conversion
# ---------------------------------------------------------------------------
def canonical_numeric(model):
    """Return (rho, betas) float complex arrays from a loaded V model."""
    rep = model["representation"]
    rho = np.asarray(model["rho"], dtype=np.complex128)
    r = rho.shape[0]
    if rep == "betas":
        return rho, np.asarray(model["betas"], dtype=np.complex128)
    if rep == "A":
        R, _ = V._herm_sqrt(rho, inverse=False)
        A = np.asarray(model["A"], dtype=np.complex128)
        beta = np.einsum("ab,iubc,cd->iuad", R, A, R)
        return rho, beta
    W = np.asarray(model["W"], dtype=np.complex128)
    beta = np.einsum("iua,iub->iuab", W, W.conj())
    rho = beta[0].sum(axis=0)
    return rho, beta


def load_numeric_model(path):
    low = path.lower()
    if low.endswith(".npz"):
        return V.load_npz_witness(path)
    return V.load_witness(path)


# ---------------------------------------------------------------------------
# build exact JSON data from numeric model by a rounding map
# ---------------------------------------------------------------------------
def _round_scalar_map(model):
    """Yield (kind, indices, value) for every scalar entry of rho and the
    representation array; used to count/round entries generically."""
    rho = np.asarray(model["rho"], dtype=np.complex128)
    r = rho.shape[0]
    for a in range(r):
        for b in range(r):
            yield ("rho", (a, b), complex(rho[a, b]))
    rep = model["representation"]
    m = int(model["m"])
    if rep == "betas":
        arr = np.asarray(model["betas"], dtype=np.complex128)
        for i in range(m):
            for u in range(NV):
                for a in range(r):
                    for b in range(r):
                        yield ("arr", (i, u, a, b), complex(arr[i, u, a, b]))
    elif rep == "A":
        arr = np.asarray(model["A"], dtype=np.complex128)
        for i in range(m):
            for u in range(NV):
                for a in range(r):
                    for b in range(r):
                        yield ("arr", (i, u, a, b), complex(arr[i, u, a, b]))
    else:
        arr = np.asarray(model["W"], dtype=np.complex128)
        for i in range(m):
            for u in range(NV):
                for a in range(r):
                    yield ("arr", (i, u, a), complex(arr[i, u, a]))


def _allocate(shape):
    if len(shape) == 0:
        return None
    return [_allocate(shape[1:]) for _ in range(shape[0])]


def _set_nested(root, idx, value):
    cur = root
    for k in idx[:-1]:
        cur = cur[k]
    cur[idx[-1]] = value


def build_exact_data_from_entries(model, scalar_to_json):
    """scalar_to_json maps a complex scalar -> JSON exact scalar (str or list).

    We rebuild rho and the representation array by applying it to the
    numeric model entries.  For the rational/Q(i) lift the map also returns
    the rounded float value so the entry error can be measured; use
    build_exact_data_with_map for that.
    """
    data, _err, _maxden = build_exact_data_with_map(model, scalar_to_json)
    return data


def build_exact_data_with_map(model, scalar_to_json):
    """scalar_to_json(complex) -> (json_entry, rounded_complex, denominator).

    Returns (data, max_entry_error, max_denominator)."""
    r = int(model["r"])
    m = int(model["m"])
    rep = model["representation"]
    rho_json = _allocate((r, r))
    if rep == "frames":
        arr_json = _allocate((m, NV, r))
    else:
        arr_json = _allocate((m, NV, r, r))
    max_err = 0.0
    max_den = 0
    for kind, idx, val in _round_scalar_map(model):
        je, rounded, den = scalar_to_json(val)
        max_err = max(max_err, abs(val - rounded))
        max_den = max(max_den, int(den))
        if kind == "rho":
            _set_nested(rho_json, idx, je)
        else:
            _set_nested(arr_json, idx, je)
    data = {
        "witness_id": "w04-lift-candidate",
        "kind": "povm_zero_error_code_c7sq2",
        "exact": True,
        "representation": rep,
        "m": m,
        "r": r,
        "NV": NV,
        "rho": rho_json,
    }
    if rep == "betas":
        data["betas"] = arr_json
    elif rep == "A":
        data["A"] = arr_json
    else:
        data["frames"] = arr_json
    return data, max_err, max_den


def _rational_scalar_fn(D, gaussian):
    def fn(z):
        re = Fraction(float(z.real)).limit_denominator(D)
        im = Fraction(float(z.imag)).limit_denominator(D)
        if not gaussian and im == 0:
            return str(re), complex(float(re), 0.0), max(re.denominator, 1)
        return ([str(re), str(im)], complex(float(re), float(im)),
                max(re.denominator, im.denominator, 1))
    return fn


def has_complex_entries(model):
    for _k, _i, v in _round_scalar_map(model):
        if abs(v.imag) > 0.0:
            return True
    return False


def rational_lift(model, denominators=(4, 8, 12, 24, 60, 120, 500, 2000, 10000),
                  gaussian=None):
    """Sweep Fraction.limit_denominator(D); return attempts with exact verdicts."""
    if gaussian is None:
        gaussian = has_complex_entries(model)
    attempts = []
    for D in denominators:
        data, entry_err, max_den = build_exact_data_with_map(
            model, _rational_scalar_fn(D, gaussian))
        if gaussian:
            data["exact_field"] = "Q(i)"
        try:
            ex_model = V.load_witness(None, data=data)
            res = V.verify_exact(ex_model)
            verdict = res["verdict"]
            failed = [k for k, v in res["checks"].items() if not v]
            res_summary = {"checks": res["checks"],
                           "cross_violations": res.get("details", {}).get(
                               "cross_message_zero_product", {}).get("n_violations")}
        except Exception as exc:
            verdict = "ERROR"
            failed = ["exception"]
            res_summary = {"error": "%s: %s" % (type(exc).__name__, exc)}
        attempts.append({
            "D": int(D),
            "entry_error_inf": float(entry_err),
            "max_actual_denominator": int(max_den),
            "exact_verdict": verdict,
            "failed_checks": failed,
            "summary": res_summary,
            "data": data,
        })
    return attempts


# ---------------------------------------------------------------------------
# algebraic number detection
# ---------------------------------------------------------------------------
def _dot_int(u, v):
    return sum(a * b for a, b in zip(u, v))


def _lll_reduce(basis, delta=Fraction(3, 4)):
    """LLL-reduce an integer row basis (classic LLL, exact Fraction Gram-
    Schmidt).  Dimension <= 9, used only for algebraic number detection."""
    B = [[int(x) for x in row] for row in basis]
    n = len(B)
    if n <= 1:
        return B

    def gram():
        Bstar = []
        mu = [[Fraction(0)] * n for _ in range(n)]
        norms = []
        for i in range(n):
            vi = [Fraction(x) for x in B[i]]
            for j in range(i):
                den = sum(x * x for x in Bstar[j])
                if den == 0:
                    mu[i][j] = Fraction(0)
                    continue
                num = sum(Fraction(B[i][k]) * Bstar[j][k] for k in range(len(vi)))
                mu[i][j] = num / den
                vi = [vi[k] - mu[i][j] * Bstar[j][k] for k in range(len(vi))]
            Bstar.append(vi)
            norms.append(sum(x * x for x in vi))
        return Bstar, mu, norms

    k = 1
    guard = 0
    while k < n:
        guard += 1
        if guard > 20000:
            break
        Bstar, mu, norms = gram()
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Fraction(1, 2):
                q = int((mu[k][j] + Fraction(1, 2)).__floor__())
                if q != 0:
                    B[k] = [B[k][i] - q * B[j][i] for i in range(len(B[k]))]
                    Bstar, mu, norms = gram()
        if norms[k] >= (delta - mu[k][k - 1] ** 2) * norms[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return B


def _lll_relation_fit(z, basis, D, S=10 ** 14):
    """Find small integers c with sum_i c_i alpha_i ~ 0 for the real numbers
    alpha = [Re/Im of basis..., z] via LLL on rows (e_i, round(S*Re alpha_i),
    round(S*Im alpha_i)).  Returns (residual, coefficients as Fractions) or
    (inf, None).  The last number z is solved from the relation; the
    denominator of every coefficient must be <= D."""
    nums = [complex(b) for b in basis] + [complex(z)]
    n = len(nums)
    rows = []
    for i in range(n):
        row = [0] * (n + 2)
        row[i] = 1
        row[n] = int(round(S * nums[i].real))
        row[n + 1] = int(round(S * nums[i].imag))
        rows.append(row)
    red = _lll_reduce(rows)
    best_res = float("inf")
    best_coeffs = None
    # test reduced rows and a few pairwise sums/differences
    trials = list(red)
    for i in range(min(4, len(red))):
        for j in range(i + 1, min(5, len(red))):
            trials.append([red[i][k] + red[j][k] for k in range(n + 2)])
            trials.append([red[i][k] - red[j][k] for k in range(n + 2)])
    for row in trials:
        c = row[:n]
        if c[-1] == 0:
            continue
        g = 0
        for x in c:
            g = math.gcd(g, abs(x))
        if g > 1:
            c = [x // g for x in c]
        coeffs = [Fraction(-c[k], c[-1]) for k in range(n - 1)]
        if any(abs(cf.numerator) > 10 ** 9 or cf.denominator > D for cf in coeffs):
            continue
        zhat = sum(complex(float(cf)) * complex(b) for cf, b in zip(coeffs, basis))
        res = abs(complex(z) - zhat)
        if res < best_res:
            best_res = res
            best_coeffs = coeffs
    return best_res, best_coeffs


def _fit_real_basis(z, basis, D):
    """Fit z ~ sum_k c_k basis[k], c_k rational with denominator <= D.
    Returns (coeffs as Fractions or None, residual)."""
    z = complex(z)
    # rational / Gaussian rational: direct limit_denominator on components
    if len(basis) == 1 and abs(basis[0] - 1.0) < 1e-15:
        re = Fraction(float(z.real)).limit_denominator(D)
        return [re], abs(z - complex(float(re), 0.0))
    if len(basis) == 2 and abs(basis[1] - 1j) < 1e-15:
        re = Fraction(float(z.real)).limit_denominator(D)
        im = Fraction(float(z.imag)).limit_denominator(D)
        return [re, im], abs(z - complex(float(re), float(im)))
    res, coeffs = _lll_relation_fit(z, basis, D)
    if coeffs is None:
        return None, float("inf")
    return coeffs, res


def algebraic_detect_scalar(z, D=24, tol=1e-9, fields=None):
    """Return dict field -> {coeffs:[str], residual, accepted} for z."""
    z = complex(z)
    if fields is None:
        fields = ["Q", "Q(i)", "Q(sqrt(2))", "Q(rho)", "Q(zeta7)"]
    out = {}
    scale = max(1.0, abs(z))
    for name in fields:
        basis, deg = FIELD_BASES[name]
        coeffs, residual = _fit_real_basis(z, basis, D)
        out[name] = {
            "coefficients": ([str(c) for c in coeffs] if coeffs is not None else None),
            "residual": (float(residual) if math.isfinite(residual) else None),
            "residual_scaled": (float(residual / scale) if math.isfinite(residual) else None),
            "accepted": bool(math.isfinite(residual) and residual <= tol * scale),
            "degree": deg,
        }
    return out


def _algebraic_scalar_fn(field_name, D):
    basis, deg = FIELD_BASES[field_name]
    if field_name == "Q":
        fn = _rational_scalar_fn(D, gaussian=False)
        return fn, deg
    if field_name == "Q(i)":
        fn = _rational_scalar_fn(D, gaussian=True)
        return fn, deg

    def fn(z):
        coeffs, residual = _fit_real_basis(complex(z), basis, D)
        if coeffs is None:
            coeffs = [Fraction(0)] * (len(basis) - 1) + [
                Fraction(float(complex(z).real)).limit_denominator(D)]
            zh = sum(float(c) * b for c, b in zip(coeffs, basis))
            return ([str(c) for c in coeffs], complex(zh), max(c.denominator for c in coeffs))
        zh = sum(float(c) * b for c, b in zip(coeffs, basis))
        return ([str(c) for c in coeffs], complex(zh), max(c.denominator for c in coeffs))
    return fn, deg


def algebraic_lift(model, D=24, tol=1e-9,
                   fields=("Q", "Q(i)", "Q(sqrt(2))", "Q(rho)", "Q(zeta7)")):
    """Try to fit ALL entries in one of the named fields; rebuild exact data
    and verify.  Returns per-field attempts."""
    attempts = []
    for field_name in fields:
        fn0, deg = _algebraic_scalar_fn(field_name, D)
        memo = {}

        def fn(z, _fn=fn0, _memo=memo):
            key = (z.real, z.imag)
            if key not in _memo:
                _memo[key] = _fn(z)
            return _memo[key]

        data, entry_err, max_den = build_exact_data_with_map(model, fn)
        if FIELD_PRESET_NAMES[field_name] is not None:
            data["exact_field"] = FIELD_PRESET_NAMES[field_name]
        try:
            ex_model = V.load_witness(None, data=data)
            res = V.verify_exact(ex_model)
            verdict = res["verdict"]
            failed = [k for k, v in res["checks"].items() if not v]
            cross_n = res.get("details", {}).get(
                "cross_message_zero_product", {}).get("n_violations")
            sum_n = res.get("details", {}).get(
                "sum_u_beta_equals_rho", {}).get("n_violations")
        except Exception as exc:
            verdict = "ERROR"
            failed = ["exception"]
            cross_n = sum_n = None
            res = {"error": "%s: %s" % (type(exc).__name__, exc)}
        attempts.append({
            "field": field_name,
            "basis_degree": deg,
            "entry_error_inf": float(entry_err),
            "max_actual_denominator": int(max_den),
            "exact_verdict": verdict,
            "failed_checks": failed,
            "cross_violations": cross_n,
            "sum_violations": sum_n,
            "data": data,
        })
    return attempts


# ---------------------------------------------------------------------------
# value clustering (near-structured / symmetry-enforced rational ansatz)
# ---------------------------------------------------------------------------
def cluster_values(model, cluster_tol=1e-4):
    """Greedy deterministic clustering of all scalar entries.  Returns
    (centroids, assignment, max_intra_deviation, max_centroid_norm)."""
    vals = [(kind, idx, v) for kind, idx, v in _round_scalar_map(model)]
    centroids = []
    counts = []
    for _kind, _idx, v in vals:
        best = None
        for k, c in enumerate(centroids):
            if abs(v - c) <= cluster_tol:
                best = k
                break
        if best is None:
            centroids.append(v)
            counts.append(1)
        else:
            counts[best] += 1
            centroids[best] = centroids[best] + (v - centroids[best]) / counts[best]
    assign = {}
    max_dev = 0.0
    for kind, idx, v in vals:
        best = min(range(len(centroids)), key=lambda k: abs(v - centroids[k]))
        assign[(kind, idx)] = best
        max_dev = max(max_dev, abs(v - centroids[best]))
    return centroids, assign, float(max_dev), vals


def value_cluster_rational_lift(model, cluster_tol=1e-4, D=24, gaussian=None):
    """Cluster entries, rational-reconstruct cluster centroids, rebuild exact
    matrices from the cluster assignment, verify exactly."""
    if gaussian is None:
        gaussian = has_complex_entries(model)
    centroids, assign, max_dev, vals = cluster_values(model, cluster_tol)
    rounded = []
    den = 1
    for c in centroids:
        re = Fraction(float(c.real)).limit_denominator(D)
        im = Fraction(float(c.imag)).limit_denominator(D)
        rounded.append(complex(float(re), float(im)))
        den = max(den, re.denominator, im.denominator)
    round_err = max(abs(c - r) for c, r in zip(centroids, rounded))
    # Build the data using the cluster assignment directly
    r = int(model["r"])
    m = int(model["m"])
    rep = model["representation"]
    rho_json = _allocate((r, r))
    arr_json = _allocate((m, NV, r) if rep == "frames" else (m, NV, r, r))
    for kind, idx, v in vals:
        k = assign[(kind, idx)]
        z = rounded[k]
        re = Fraction(float(z.real)).limit_denominator(D)
        im = Fraction(float(z.imag)).limit_denominator(D)
        je = [str(re), str(im)] if gaussian else str(re)
        if kind == "rho":
            _set_nested(rho_json, idx, je)
        else:
            _set_nested(arr_json, idx, je)
    data = {
        "witness_id": "w04-cluster-lift",
        "kind": "povm_zero_error_code_c7sq2",
        "exact": True, "representation": rep, "m": m, "r": r, "NV": NV,
        "rho": rho_json,
    }
    if rep == "betas":
        data["betas"] = arr_json
    elif rep == "A":
        data["A"] = arr_json
    else:
        data["frames"] = arr_json
    if gaussian:
        data["exact_field"] = "Q(i)"
    try:
        ex_model = V.load_witness(None, data=data)
        res = V.verify_exact(ex_model)
        verdict = res["verdict"]
        failed = [k for k, v in res["checks"].items() if not v]
    except Exception as exc:
        verdict = "ERROR"
        failed = ["exception"]
        res = {"error": "%s: %s" % (type(exc).__name__, exc)}
    return {
        "n_clusters": len(centroids),
        "cluster_tol": float(cluster_tol),
        "max_intra_cluster_deviation": float(max_dev),
        "centroids_rounded": [str(z) for z in rounded],
        "rounding_error_inf": float(round_err),
        "max_actual_denominator": int(den),
        "exact_verdict": verdict,
        "failed_checks": failed,
        "data": data,
        "exact_result": res,
    }


# ---------------------------------------------------------------------------
# symmetry detection and averaging (C7⊠² automorphisms + message perms)
# ---------------------------------------------------------------------------
def c7sq_automorphisms():
    """392 automorphisms (x,y) -> (s1*coord + a, s2*coord + b), optional swap."""
    autos = []
    for swap in (0, 1):
        for s1 in (1, -1):
            for s2 in (1, -1):
                for a in range(N7):
                    for b in range(N7):
                        perm = []
                        for (x, y) in V.VERT:
                            xx, yy = (y, x) if swap else (x, y)
                            nx = (s1 * xx + a) % N7
                            ny = (s2 * yy + b) % N7
                            perm.append(V.VIDX[(nx, ny)])
                        autos.append({"swap": swap, "s1": s1, "s2": s2,
                                      "a": a, "b": b, "perm": perm})
    return autos


def _is_automorphism(perm):
    return all(
        V._confusable(V.VERT[perm[u]], V.VERT[perm[v]]) ==
        V._confusable(V.VERT[u], V.VERT[v])
        for u in range(NV) for v in range(u + 1, NV))


def detect_c7sq_stabilizer(beta, tol):
    """Return list of vertex automorphisms h with beta[i,h(u)] == beta[i,u]."""
    m = beta.shape[0]
    stab = []
    for aut in c7sq_automorphisms():
        perm = aut["perm"]
        dev = 0.0
        for i in range(m):
            shifted = beta[i][perm]
            dev = max(dev, float(np.max(np.abs(shifted - beta[i]))))
        if dev <= tol:
            stab.append(aut)
    return stab


def _message_perm_candidates(m):
    """Identity, all cyclic shifts and all reversals composed with shifts."""
    cands = []
    seen = set()

    def add(pi):
        t = tuple(pi)
        if t not in seen:
            seen.add(t)
            cands.append([int(x) for x in pi])

    for k in range(m):
        add([(i + k) % m for i in range(m)])
        add([(-i + k) % m for i in range(m)])
    return cands


def detect_combined_symmetries(beta, tol):
    """Find all pairs (message perm pi, vertex automorphism h) with
    beta[pi(i)][h(u)] == beta[i][u] for all i,u, where pi ranges over the
    dihedral candidates (shifts + reversals) and h over all 392
    automorphisms of C7 strong C7."""
    m = beta.shape[0]
    pairs = []
    for aut in c7sq_automorphisms():
        perm = np.array(aut["perm"], dtype=int)
        # shifted[i,u] = beta[i, perm[u]]
        for pi in _message_perm_candidates(m):
            left = beta[pi][:, perm]
            dev = float(np.max(np.abs(left - beta)))
            if dev <= tol:
                pairs.append({"message_perm": pi, "automorphism": aut,
                              "deviation": dev})
    return pairs


def detect_message_symmetry(beta, stab, tol):
    """Backward-compatible wrapper: combined (message, vertex) symmetries."""
    return detect_combined_symmetries(beta, tol)


def symmetry_average(beta, pairs):
    """Average beta over the detected (message permutation, vertex
    automorphism) invariance group.  Invariance is
    beta[i,u] == beta[pi[i], perm[u]], so the group average is the orbit
    average over beta[pi][:, perm]."""
    out = np.zeros_like(beta)
    for pr in pairs:
        pi = np.array(pr["message_perm"], dtype=int)
        perm = np.array(pr["automorphism"]["perm"], dtype=int)
        out += beta[pi][:, perm]
    out /= float(len(pairs))
    return out


def symmetry_lift(model, tol=1e-4, D=24, cluster_tol=None):
    """Detect combined symmetries, average, then rational-reconstruct and
    verify exactly."""
    rho, beta = canonical_numeric(model)
    m = int(beta.shape[0])
    pairs = detect_combined_symmetries(beta, tol)
    identity_pi = list(range(m))
    vertex_only = [pr for pr in pairs if pr["message_perm"] == identity_pi]
    if pairs:
        beta_avg = np.zeros_like(beta)
        for pr in pairs:
            pi = np.array(pr["message_perm"], dtype=int)
            perm = np.array(pr["automorphism"]["perm"], dtype=int)
            beta_avg += beta[pi][:, perm]
        beta_avg /= float(len(pairs))
        rho_avg = beta_avg.sum(axis=1)
        rho_used = (rho_avg[0] if np.max(np.abs(rho_avg - rho_avg[0])) <= tol
                    else rho)
    else:
        beta_avg = beta
        rho_used = rho
    avg_model = {"exact": False, "representation": "betas",
                 "r": int(rho.shape[0]), "m": m, "rho": rho_used,
                 "betas": beta_avg}
    if cluster_tol is None:
        cluster_tol = max(tol, 1e-9)
    cl = value_cluster_rational_lift(avg_model, cluster_tol=cluster_tol, D=D)
    return {
        "n_vertex_stabilizer": len(vertex_only),
        "n_combined_pairs": len(pairs),
        "combined_pairs_sample": [
            {"message_perm": pr["message_perm"],
             "automorphism": {k: pr["automorphism"][k] for k in
                              ("swap", "s1", "s2", "a", "b")},
             "deviation": pr.get("deviation")}
            for pr in pairs[:16]],
        "cluster_lift": {k: cl[k] for k in cl
                         if k not in ("exact_result", "data")},
        "exact_result": cl.get("exact_result"),
    }
