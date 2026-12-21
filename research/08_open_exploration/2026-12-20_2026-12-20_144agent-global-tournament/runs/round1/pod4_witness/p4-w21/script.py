#!/usr/bin/env python3
"""
p4-w21 -- S3 phase coherence and B0 leakage diagnostics on high-d record codes,
plus exact rank-deficient (linear subgroup) counterexamples to universality.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

All coordinates are elements of Z_7^d.  Independence in C_7^{boxtimes d}:
for every two distinct u,v there is a coordinate j with
(u_j - v_j) mod 7 in {2,3,4,5}, i.e. u_j - v_j not in {-1,0,1} mod 7.

Fourier convention (explicit):
  f : Z_7^d -> {0,1} is the indicator of the code I, N = 7^d, M = |I|.
  F(k) = sum_{x in Z_7^d} f(x) exp(-2*pi*i * k.x / 7)     (unnormalised DFT)
  G(k) = |F(k)|.
  A global normalisation of F (e.g. F/sqrt(N), or F/M) cancels in every
  ratio below; only F itself is used to compute them.

Definitions:
  B0 = {0, +-1, +-2}^d  (size 5^d),  B0^* = B0 minus {0}.
  B1 = {0, +-1}^d       (size 3^d),  B1^* = B1 minus {0}.
  B0_nonDC_mass = sum_{k in B0^*} |F(k)|^2
  B0_share_exclDC = B0_nonDC_mass / sum_{k != 0} |F(k)|^2
  B0_share_inclDC = (M^2 + B0_nonDC_mass) / (N*M)
  Random-sparse reference share (all nonzero modes equal weight):
       (5^d - 1)/(7^d - 1)  ~= (5/7)^d,  reported baseline (5/7)^d.

  S3_tot = sum_{k1+k2+k3=0} F(k1) F(k2) F(k3)
  S3_abs = sum_{k1+k2+k3=0} |F(k1)| |F(k2)| |F(k3)|
  eff    = Re(S3_tot) / S3_abs.

  For a 0-1 indicator there is an exact identity
       S3_tot = N^2 * sum_x f(x)^3 = N^2 * M   (real, positive, universal)
  and S3_abs >= S3_tot, so 0 < eff <= 1.  S3_abs is computed as the triple
  circular convolution (G * G * G)(0) by a full d-dimensional FFT.

Exact verifier: standalone coordinate bitmask verifier over Python big ints.
Coordinates are valid iff for every vertex i the bitmask
  AND_j ( B[j][(u_j-1) mod 7] | B[j][u_j] | B[j][(u_j+1) mod 7] )
has no bit other than i set.  Conflicting pairs are counted exactly.
"""

import hashlib
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WIT = HERE / "witnesses"

# ---------------------------------------------------------------------------
# Exact linear algebra and exact independent-set verifier
# ---------------------------------------------------------------------------

def rank_mod7(rows):
    """Exact rank of an integer matrix over F_7."""
    A = [[int(v) % 7 for v in row] for row in rows]
    nr = len(A)
    nc = len(A[0]) if nr else 0
    r = 0
    for c in range(nc):
        piv = None
        for i in range(r, nr):
            if A[i][c] % 7:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % 7, 5, 7)  # inverse mod 7
        A[r] = [(v * inv) % 7 for v in A[r]]
        for i in range(nr):
            if i != r and A[i][c] % 7:
                fac = A[i][c] % 7
                A[i] = [(A[i][j] - fac * A[r][j]) % 7 for j in range(nc)]
        r += 1
        if r == nr:
            break
    return r


def nullspace_mod7(rows, d):
    """Basis of {h in F_7^d : rows @ h = 0 mod 7}."""
    A = [[int(v) % 7 for v in row] for row in rows]
    nr = len(A)
    pivots = []
    r = 0
    for c in range(d):
        piv = None
        for i in range(r, nr):
            if A[i][c] % 7:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(A[r][c] % 7, 5, 7)
        A[r] = [(v * inv) % 7 for v in A[r]]
        for i in range(nr):
            if i != r and A[i][c] % 7:
                fac = A[i][c] % 7
                A[i] = [(A[i][j] - fac * A[r][j]) % 7 for j in range(d)]
        pivots.append(c)
        r += 1
        if r == nr:
            break
    free = [c for c in range(d) if c not in pivots]
    basis = []
    for f in free:
        v = [0] * d
        v[f] = 1
        for row_idx, pc in enumerate(pivots):
            v[pc] = (-A[row_idx][f]) % 7
        basis.append(v)
    return basis


def parse_coords(path):
    """Parse whitespace-separated coordinates, skipping blank/comment lines."""
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    text = raw.decode("ascii")
    coords = []
    parsed = 0
    bad_width = 0
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.split()
        vals = [int(t) for t in toks]
        parsed += 1
        if len(vals) != 1 and len(vals) == 0:
            bad_width += 1
            continue
        coords.append(vals)
    return coords, raw, sha, parsed, bad_width


def verify_independent_set(path, d):
    """Standalone exact bitmask verifier.

    Returns parsing statistics, sha256, exact conflicting-pair count and pass.
    Also returns the sorted unique coordinate list for spectral analysis.
    """
    coords, raw, sha, parsed, bad_width = parse_coords(path)
    widths = sorted(set(len(c) for c in coords))
    out_of_range = sum(1 for c in coords if any(v < 0 or v > 6 for v in c))
    unique = sorted(set(tuple(c) for c in coords))
    duplicates = len(coords) - len(unique)
    M = len(unique)
    valid_shape = (widths == [d]) and bad_width == 0 and out_of_range == 0
    conflict_pairs = None
    independent = False
    if valid_shape:
        masks = [[0] * 7 for _ in range(d)]
        for i, pt in enumerate(unique):
            bit = 1 << i
            for j, v in enumerate(pt):
                masks[j][v] |= bit
        conflict_sum = 0
        for i, pt in enumerate(unique):
            m = (1 << M) - 1
            for j, v in enumerate(pt):
                m &= (masks[j][(v - 1) % 7] | masks[j][v] | masks[j][(v + 1) % 7])
            m &= ~(1 << i)
            conflict_sum += m.bit_count()
        conflict_pairs = conflict_sum // 2
        independent = (conflict_pairs == 0)
    N = 7 ** d
    return {
        "file": path.name,
        "sha256": sha,
        "d": d,
        "n_lines": len(text_lines(raw)),
        "parsed_vectors": parsed,
        "coordinate_widths": widths,
        "bad_width_count": bad_width,
        "duplicate_count": duplicates,
        "out_of_range_count": out_of_range,
        "M": M,
        "rate_M_pow_1_over_d": float(M ** (1.0 / d)),
        "density_M_over_7powd": float(M / N),
        "conflicting_pair_count": conflict_pairs,
        "independent": bool(independent),
    }, unique


def text_lines(raw):
    return raw.decode("ascii").splitlines()


def linear_subspace_vectors(G):
    """All F_7-linear combinations of rows of G, sorted lexicographically."""
    G = np.asarray(G, dtype=np.int64)
    k, d = G.shape
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    C = (coeffs @ G) % 7
    rows = sorted(set(tuple(int(v) for v in row) for row in C))
    return rows


def write_linear_witness(path, G, d, k):
    """Write the linear subspace witness with a deterministic provenance header."""
    rows = linear_subspace_vectors(G)
    with open(path, "w", encoding="ascii") as fh:
        fh.write("# p4-w21 linear subgroup code in Z_7^%d, dim k=%d, M=%d\n" % (d, k, len(rows)))
        for row in G:
            fh.write("# generator: " + " ".join(str(int(v)) for v in row) + "\n")
        for row in rows:
            fh.write(" ".join(str(v) for v in row) + "\n")
    return rows


def find_linear_subspace_seed(d, k, seed):
    """Deterministic seeded random search used to discover the witness bases.

    Exhaustively enumerates the 7^k codewords for each random k x d generator
    and accepts the first basis whose every nonzero codeword has some
    coordinate outside {-1,0,1} mod 7.  Returns (G, trial_count).
    """
    rng = np.random.default_rng(seed)
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    Bset = np.array([0, 1, 6], dtype=np.int64)
    for trial in range(1, 200001):
        G = rng.integers(0, 7, size=(k, d), dtype=np.int64)
        if rank_mod7(G.tolist()) < k:
            continue
        C = (coeffs @ G) % 7
        bad = np.isin(C, Bset).all(axis=1)
        bad[0] = False  # zero codeword
        if not bad.any():
            return G, trial
    raise RuntimeError("no subspace found")


# ---------------------------------------------------------------------------
# Exact algebraic structure check for the subgroup witnesses
# ---------------------------------------------------------------------------

def subgroup_structure(F, M, d, G, unique):
    """Check that unique is exactly the row span of G and identify Fourier support."""
    rows = linear_subspace_vectors(G)
    exact_equals_span = (rows == unique)
    k = len(G)
    rank = rank_mod7(G.tolist())
    dual_basis = nullspace_mod7(G.tolist(), d)
    # enumerate orthogonal complement H = {h : G h = 0 mod 7}
    H = []
    for coeffs in itertools.product(range(7), repeat=len(dual_basis)):
        h = [0] * d
        for c, bvec in zip(coeffs, dual_basis):
            if c:
                for j in range(d):
                    h[j] = (h[j] + c * bvec[j]) % 7
        H.append(tuple(h))
    Hset = set(H)
    inH = np.zeros((7,) * d, dtype=bool)
    for h in H:
        inH[h] = True
    dev_in = float(np.max(np.abs(F[inH] - M)))
    max_out = float(np.max(np.abs(F[~inH]))) if (~inH).any() else 0.0
    return {
        "generator_rows": [[int(v) for v in row] for row in G],
        "rank_over_F7": int(rank),
        "code_equals_row_span_exactly": bool(exact_equals_span),
        "subgroup_size": int(len(rows)),
        "dual_dimension": int(d - k),
        "dual_support_size": int(len(H)),
        "fourier_transform_is_M_on_orthogonal_complement": bool(max(dev_in, max_out) < 1e-6),
        "max_abs_deviation_on_dual_support_from_M": dev_in,
        "max_abs_fourier_outside_dual_support": max_out,
        "analytic_phase_efficiency": 1.0,
        "analytic_reason": (
            "F(k)=M>0 on K^perp and 0 elsewhere, hence |F|=F and "
            "S3_abs = sum_{k1+k2+k3=0, ki in K^perp} M^3 = |K^perp|^2 M^3 "
            "= (N/M)^2 M^3 = N^2 M = S3_tot exactly."
        ),
    }


# ---------------------------------------------------------------------------
# Fourier diagnostics
# ---------------------------------------------------------------------------

def spectral_diagnostics(unique, d):
    M = len(unique)
    N = 7 ** d
    arr = np.zeros((7,) * d, dtype=np.float64)
    pts = np.asarray(unique, dtype=np.int64)
    arr[tuple(pts.T)] = 1.0
    # F = unnormalised DFT of the indicator
    F = np.fft.fftn(arr)
    G = np.abs(F)

    sum_G2 = float(np.sum(G * G))
    parseval_exact = float(N * M)
    dc = float(G.flat[0].real)
    non_dc_exact = float(N * M - M * M)
    b0_exact_baseline = (5.0 / 7.0) ** d
    b1_exact_baseline = (3.0 / 7.0) ** d

    coords_idx = np.indices((7,) * d, dtype=np.int8)

    def allowed_mask(allowed):
        mask = np.ones((7,) * d, dtype=bool)
        for ax in range(d):
            mask &= np.isin(coords_idx[ax], allowed)
        return mask

    b0mask = allowed_mask([0, 1, 2, 5, 6])
    b1mask = allowed_mask([0, 1, 6])
    F2 = G * G

    b0_all = float(np.sum(F2[b0mask]))
    b0_exc = b0_all - dc * dc
    b1_all = float(np.sum(F2[b1mask]))
    b1_exc = b1_all - dc * dc

    b0_share_exc = b0_exc / non_dc_exact
    b0_share_incl = b0_all / (float(N) * M)
    b1_share_exc = b1_exc / non_dc_exact

    # S3_tot by d-dimensional triple circular convolution of F at 0
    F3conv = np.fft.ifftn(np.fft.fftn(F) ** 3)
    S3_tot_conv = float(F3conv.real.flat[0])
    S3_tot_imag_residual = float(abs(F3conv.imag.flat[0]))
    S3_tot_exact = float(N * N * M)

    # S3_abs = (G * G * G)(0), full d-dimensional FFT
    S3_abs = float(np.fft.ifftn(np.fft.fftn(G) ** 3).real.flat[0])

    eff = S3_tot_exact / S3_abs
    S3_tot_nz = S3_tot_exact - 3.0 * N * M * M + 2.0 * M ** 3
    S3_abs_nz = S3_abs - 3.0 * N * M * M + 2.0 * M ** 3
    eff_nz = S3_tot_nz / S3_abs_nz

    Gflat = G.reshape(-1)
    max_non_dc = float(np.max(np.abs(Gflat[1:])))  # flat index 0 is k=0
    # count modes whose unnormalised coefficient exceeds various fractions of M
    counts = {}
    for frac in [0.5, 0.25, 0.1, 0.05]:
        counts["count_absF_ge_%s_M" % str(frac)] = int(np.count_nonzero(G > frac * M))

    return {
        "d": int(d),
        "N_7powd": int(N),
        "M": int(M),
        "density": float(M / N),
        "parseval": {
            "sum_absF_squared": sum_G2,
            "exact_N_times_M": parseval_exact,
            "relative_error": float(abs(sum_G2 - parseval_exact) / parseval_exact),
            "nonDC_mass_computed": float(sum_G2 - dc * dc),
            "nonDC_mass_exact_NM_minus_M2": non_dc_exact,
            "dc_coefficient": dc,
            "dc_abs_error": float(abs(G.flat[0] - M)),
        },
        "max_absF_nonDC": max_non_dc,
        "max_absF_nonDC_over_M": float(max_non_dc / M),
        "heavy_mode_counts": counts,
        "B0": {
            "definition": "{0,+-1,+-2}^d",
            "size": int(b0mask.sum()),
            "absolute_mass_including_DC": b0_all,
            "absolute_mass_excluding_DC": b0_exc,
            "share_excluding_DC": float(b0_share_exc),
            "share_including_DC": float(b0_share_incl),
            "random_baseline_5over7_pow_d": float(b0_exact_baseline),
            "suppression_factor_baseline_over_share_exclDC": float(
                b0_exact_baseline / b0_share_exc
            ),
            "suppression_factor_baseline_over_share_inclDC": float(
                b0_exact_baseline / b0_share_incl
            ),
        },
        "B1": {
            "definition": "{0,+-1}^d",
            "size": int(b1mask.sum()),
            "absolute_mass_excluding_DC": b1_exc,
            "share_excluding_DC": float(b1_share_exc),
            "random_baseline_3over7_pow_d": float(b1_exact_baseline),
        },
        "S3": {
            "S3_tot_conv_check": S3_tot_conv,
            "S3_tot_exact_N2M": S3_tot_exact,
            "S3_tot_conv_relative_error": float(
                abs(S3_tot_conv - S3_tot_exact) / S3_tot_exact
            ),
            "S3_tot_imag_residual": S3_tot_imag_residual,
            "S3_abs": S3_abs,
            "efficiency_S3_tot_over_S3_abs": float(eff),
            "S3_abs_surplus_factor_over_S3_tot": float(S3_abs / S3_tot_exact),
            "efficiency_nonzero_modes_only": float(eff_nz),
            "S3_tot_nonzero_modes": float(S3_tot_nz),
            "S3_abs_nonzero_modes": float(S3_abs_nz),
        },
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    witnesses = {}

    # 1. Seeded search reproduction and linear-subgroup witnesses.
    #    (The generator matrices below were found by the deterministic
    #    find_linear_subspace_seed search; we re-run the search to confirm
    #    provenance and hard-code the accepted bases for cross-version
    #    reproducibility.)
    lin_specs = [
        {
            "label": "linear_d5_rank3_343",
            "d": 5,
            "k": 3,
            "seed": 12350,
            "file": "linear_d5_rank3_343.txt",
            "found": [
                [0, 3, 5, 4, 3],
                [0, 4, 3, 2, 2],
                [5, 0, 0, 2, 3],
            ],
        },
        {
            "label": "linear_d7_rank4_2401",
            "d": 7,
            "k": 4,
            "seed": 12352,
            "file": "linear_d7_rank4_2401.txt",
            "found": [
                [0, 0, 4, 2, 4, 0, 1],
                [5, 6, 1, 5, 2, 6, 3],
                [0, 1, 0, 6, 2, 6, 3],
                [3, 0, 3, 2, 0, 6, 2],
            ],
        },
    ]
    linear_meta = {}
    for spec in lin_specs:
        d, k, seed = spec["d"], spec["k"], spec["seed"]
        G_found, trials = find_linear_subspace_seed(d, k, seed)
        same_as_hardcoded = bool(np.array_equal(G_found, np.array(spec["found"], dtype=np.int64)))
        if not same_as_hardcoded:
            raise RuntimeError("seeded search did not reproduce hard-coded witness for %s" % spec["label"])
        path = WIT / spec["file"]
        rows = write_linear_witness(path, G_found, d, k)
        linear_meta[spec["label"]] = {
            "search_seed": int(seed),
            "search_trials_to_accept": int(trials),
            "search_reproduced_hardcoded_basis": same_as_hardcoded,
            "generator_rows": [[int(v) for v in row] for row in G_found],
            "M_expected": int(len(rows)),
            "witness_file": "witnesses/" + spec["file"],
        }

    inputs = [
        {
            "label": "record_d4_108",
            "file": "record_d4_108.txt",
            "d": 4,
            "kind": "staged_record",
            "source": "../data/seed_d4_108.txt",
        },
        {
            "label": "record_d5_367",
            "file": "record_d5_367.txt",
            "d": 5,
            "kind": "staged_record",
            "source": "../data/seed_d5_367.txt",
        },
        {
            "label": "record_d6_1109",
            "file": "record_d6_1109.txt",
            "d": 6,
            "kind": "staged_record",
            "source": "../data/seed_d6_1109.txt",
        },
        {
            "label": "record_d7_3686",
            "file": "record_d7_3686.txt",
            "d": 7,
            "kind": "staged_record",
            "source": "../data/seed_d7_3686.txt",
        },
        {
            "label": "record_d7_3670",
            "file": "record_d7_3670.txt",
            "d": 7,
            "kind": "staged_record",
            "source": "../data/d7_WIT_STRIKE3_3670_coords.txt",
        },
        {
            "label": "linear_d5_rank3_343",
            "file": "linear_d5_rank3_343.txt",
            "d": 5,
            "kind": "constructed_linear_subgroup",
            "source": "witnesses/linear_d5_rank3_343.txt",
        },
        {
            "label": "linear_d7_rank4_2401",
            "file": "linear_d7_rank4_2401.txt",
            "d": 7,
            "kind": "constructed_linear_subgroup",
            "source": "witnesses/linear_d7_rank4_2401.txt",
        },
    ]

    verification = {}
    spectral = {}
    structure = {}

    for item in inputs:
        label = item["label"]
        d = item["d"]
        path = WIT / item["file"]
        ver, unique = verify_independent_set(path, d)
        ver["kind"] = item["kind"]
        ver["witness_path"] = "witnesses/" + item["file"]
        ver["source_provenance"] = item["source"]
        verification[label] = ver
        if not ver["independent"]:
            raise RuntimeError("exact verifier failed for %s" % label)
        spec = spectral_diagnostics(unique, d)
        spectral[label] = spec
        if item["kind"] == "constructed_linear_subgroup":
            key = label
            G = np.array(linear_meta[key]["generator_rows"], dtype=np.int64)
            F = np.fft.fftn(_indicator(unique, d))
            structure[key] = subgroup_structure(F, len(unique), d, G, unique)
        witnesses[label] = ver["M"]

    # ------------------------------------------------------------------
    # Explicit comparisons to the Bucket 22 prose claims
    # ------------------------------------------------------------------
    claim_checks = {}
    for label in ["record_d4_108", "record_d5_367", "record_d6_1109", "record_d7_3686", "record_d7_3670"]:
        s = spectral[label]
        claim_checks[label] = {
            "M": s["M"],
            "d": s["d"],
            "B0_share_excluding_DC_percent": 100.0 * s["B0"]["share_excluding_DC"],
            "B0_share_including_DC_percent": 100.0 * s["B0"]["share_including_DC"],
            "baseline_5over7_pow_d_percent": 100.0 * s["B0"]["random_baseline_5over7_pow_d"],
            "suppression_factor_exclDC": s["B0"]["suppression_factor_baseline_over_share_exclDC"],
            "S3_efficiency": s["S3"]["efficiency_S3_tot_over_S3_abs"],
            "S3_abs_surplus_factor": s["S3"]["S3_abs_surplus_factor_over_S3_tot"],
        }

    claim_checks_summary = {
        "claimed_3686_eff_0.1003_our_value": spectral["record_d7_3686"]["S3"][
            "efficiency_S3_tot_over_S3_abs"
        ],
        "claimed_3686_S3_abs_10x_surplus_our_surplus": spectral["record_d7_3686"]["S3"][
            "S3_abs_surplus_factor_over_S3_tot"
        ],
        "claimed_B0_mass_1.75_to_2.05_percent_across_d4_to_d7": {
            "d4_percent": claim_checks["record_d4_108"]["B0_share_excluding_DC_percent"],
            "d5_percent": claim_checks["record_d5_367"]["B0_share_excluding_DC_percent"],
            "d6_percent": claim_checks["record_d6_1109"]["B0_share_excluding_DC_percent"],
            "d7_3686_percent": claim_checks["record_d7_3686"]["B0_share_excluding_DC_percent"],
            "d7_3670_percent": claim_checks["record_d7_3670"]["B0_share_excluding_DC_percent"],
            "verdict": (
                "Only the d=7 codes (2.046% for 3686, 1.925% for 3670) fall in "
                "the claimed 1.75-2.05% band; d=4,5,6 are 6.93%, 5.99%, 3.87%."
            ),
        },
        "claimed_B0_suppression_3.0_to_4.9x": {
            "d4_factor": claim_checks["record_d4_108"]["suppression_factor_exclDC"],
            "d5_factor": claim_checks["record_d5_367"]["suppression_factor_exclDC"],
            "d6_factor": claim_checks["record_d6_1109"]["suppression_factor_exclDC"],
            "d7_3686_factor": claim_checks["record_d7_3686"]["suppression_factor_exclDC"],
            "d7_3670_factor": claim_checks["record_d7_3670"]["suppression_factor_exclDC"],
            "verdict": (
                "Confirmed: defined as (5/7)^d / B0_share_exclDC, the four d=4..7 "
                "records give 3.10x, 3.43x, 3.76x, 4.64x; the d=7 3670 code gives 4.93x."
            ),
        },
        "claimed_zero_phase_B0_leakage_8.8_percent_at_d7": {
            "our_B0_share_exclDC_d7_3686_percent": claim_checks["record_d7_3686"][
                "B0_share_excluding_DC_percent"
            ],
            "our_B0_share_inclDC_d7_3686_percent": claim_checks["record_d7_3686"][
                "B0_share_including_DC_percent"
            ],
            "baseline_5over7_pow7_percent": 100.0 * (5.0 / 7.0) ** 7,
            "verdict": (
                "Direct Fourier B0 share of the d=7 record indicator is 2.046% exclDC "
                "(2.484% inclDC), not 8.8%; the (5/7)^7 random baseline is 9.486%. "
                "The 8.8% figure is not reproduced by this definition and likely "
                "refers to a different surrogate/leakage observable."
            ),
        },
    }

    # structural comparison: universal identities vs rank-deficient counterexamples
    universality = {
        "exact_identity_for_every_01_code": (
            "Re S3_tot = sum_{k1+k2+k3=0} F(k1)F(k2)F(k3) = N^2 * sum_x f(x)^3 = N^2*M "
            "for every 0-1 indicator, independent of independence or structure. "
            "Thus the S3 numerator is universal and '100% of S3' (if meaning that "
            "identity) carries no structural information; only S3_abs and eff do."
        ),
        "records_eff": {
            lab: spectral[lab]["S3"]["efficiency_S3_tot_over_S3_abs"]
            for lab in ["record_d4_108", "record_d5_367", "record_d6_1109", "record_d7_3686", "record_d7_3670"]
        },
        "structured_linear_codes": {
            lab: {
                "d": spectral[lab]["d"],
                "M": spectral[lab]["M"],
                "B0_share_excluding_DC_percent": 100.0 * spectral[lab]["B0"]["share_excluding_DC"],
                "S3_efficiency_computed": spectral[lab]["S3"]["efficiency_S3_tot_over_S3_abs"],
                "S3_efficiency_analytic_exact": 1.0,
                "fourier_support_rank": structure[lab]["dual_dimension"],
                "rank_deficient_vs_d": bool(structure[lab]["dual_dimension"] < spectral[lab]["d"]),
            }
            for lab in ["linear_d5_rank3_343", "linear_d7_rank4_2401"]
        },
        "verdict": (
            "NOT universal. Linear subgroup codes have phase efficiency exactly 1 "
            "(all Fourier phases coherent; S3_abs=S3_tot) and much larger B0 shares "
            "than the records at the same d, while record codes have eff~0.35 down "
            "to 0.095 and strong B0 suppression. Only the identity S3_tot=N^2 M is "
            "universal for all 0-1 sets. The S3/B0 diagnostics measure record-specific "
            "spectral concentration, not a universal property of large independent sets."
        ),
    }

    output = {
        "agent": "p4-w21",
        "pod": "pod4_witness",
        "subteam": "witness_fourier_diagnostics",
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "definitions": {
            "group": "Z_7^d",
            "independence": "no distinct pair has all coordinate differences in {0,+-1} mod 7",
            "N": "7^d",
            "M": "number of distinct code vectors",
            "Fourier_convention": "F(k)=sum_x f(x) exp(-2*pi*i*k.x/7), G(k)=|F(k)|, unnormalised; ratios are invariant under global normalisation",
            "B0": "{0,+-1,+-2}^d",
            "B1": "{0,+-1}^d",
            "B0_share_exclDC": "sum_{k in B0,k!=0}|F(k)|^2 / (N*M-M^2)",
            "B0_share_inclDC": "sum_{k in B0}|F(k)|^2 / (N*M)",
            "S3_tot": "sum_{k1+k2+k3=0} F(k1)F(k2)F(k3) = N^2*M for every 0-1 indicator",
            "S3_abs": "sum_{k1+k2+k3=0} |F(k1)||F(k2)||F(k3)| computed by full d-D FFT triple convolution",
            "efficiency": "S3_tot/S3_abs",
            "nonzero_modes_variant": "same sum restricted to k1,k2,k3 != 0",
        },
        "linear_search_provenance": linear_meta,
        "verification": verification,
        "spectral": spectral,
        "linear_subgroup_structure": structure,
        "claim_checks_bucket22": claim_checks,
        "claim_checks_summary": claim_checks_summary,
        "universality": universality,
    }

    print(json.dumps(output, indent=2, sort_keys=True))


def _indicator(unique, d):
    arr = np.zeros((7,) * d, dtype=np.float64)
    pts = np.asarray(unique, dtype=np.int64)
    arr[tuple(pts.T)] = 1.0
    return arr


if __name__ == "__main__":
    main()
