#!/usr/bin/env python3
"""
p4-w10: exact linear-subgroup independent codes over F_7 in C_7^{boxtimes d},
d = 4,5,6,7,8.

A subspace H <= F_7^d is an independent set in C_7^{boxtimes d} iff
    H intersect {-1,0,1}^d = {0}     (mod 7: {-1,0,1} = {6,0,1}).
Then every coset of H is independent and |H| = 7^k for k = dim H.

The script deterministically re-discovers one subspace for each target
(4,2), (5,3), (6,3), (7,4), (8,4), derives the (7,3) witness as a subspace of
the (7,4) witness, writes explicit coordinate lists to witnesses/, and runs
an independent exact bitmask zero-conflict verifier on the written files.
It also computes the annihilator H^perp and verifies the flat Fourier
transform of 1_H by a full separable FFT plus direct character sums.

Only Python stdlib + numpy are used.  Exact arithmetic except the deliberately
numerical FFT / character-sum residual checks (tolerance recorded).
"""

import hashlib
import itertools
import json
import math
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WITNESS_DIR = HERE / "witnesses"
WITNESS_DIR.mkdir(exist_ok=True)

P = 7
BOX_VALUES = (0, 1, 6)  # {-1,0,1} mod 7
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# Staged lower-record sizes documented in POD_WORKER_GUIDE.md / ../data/.
RECORD_SIZES = {4: 108, 5: 367, 6: 1109, 7: 3686, 8: 12143}


# ----------------------------------------------------------------------------
# exact F_7 linear algebra
# ----------------------------------------------------------------------------
def rref_mod7(rows):
    """Return (RREF over F_7, pivot columns).  Input rows may be tuples/lists."""
    A = [[int(x) % P for x in row] for row in rows]
    if not A:
        return [], []
    nr, nc = len(A), len(A[0])
    piv = []
    r = 0
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if A[i][c] % P:
                pr = i
                break
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        inv = pow(A[r][c], -1, P)
        A[r] = [(x * inv) % P for x in A[r]]
        for i in range(nr):
            if i != r and A[i][c] % P:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % P for j in range(nc)]
        piv.append(c)
        r += 1
        if r == nr:
            break
    return A, piv


def rank_mod7(rows):
    return len(rref_mod7(rows)[1])


def nullspace_basis(G):
    """Basis of {a in F_7^d : a . g = 0 for every row g of G}.

    Returned in the standard free-variable form built from RREF(G).
    """
    R, piv = rref_mod7(G)
    d = len(G[0])
    free = [c for c in range(d) if c not in piv]
    basis = []
    for f in free:
        v = [0] * d
        v[f] = 1
        for i, p in enumerate(piv):
            v[p] = (-R[i][f]) % P
        basis.append(v)
    return basis, R, piv


# ----------------------------------------------------------------------------
# deterministic random search
# ----------------------------------------------------------------------------
def all_coeffs(k):
    return np.array(list(itertools.product(range(P), repeat=k)), dtype=np.int64)


def find_subspace(d, k, seed, max_trials=20000):
    """Deterministic RNG search for a full-rank k x d generator matrix over F7
    with no nonzero codeword in {0,1,6}^d.  Returns (raw G, trial, seed)."""
    rng = np.random.default_rng(seed)
    coeffs = all_coeffs(k)[1:]  # skip zero coefficient vector
    for trial in range(1, max_trials + 1):
        G = rng.integers(0, P, size=(k, d), dtype=np.int64)
        C = (coeffs @ G) % P
        bad = ((C == 0) | (C == 1) | (C == 6)).all(axis=1)
        if not bool(bad.any()):
            if rank_mod7(G.tolist()) == k:
                return G.tolist(), trial, seed
    return None, max_trials, seed


def random_search_attempt(d, k, seed, trials):
    """Bounded deterministic random search (used only for target sizes already
    killed exactly by the Lovasz theta bound / hyperplane theorem)."""
    rng = np.random.default_rng(seed)
    coeffs = all_coeffs(k)[1:]
    hits = 0
    first_hit = None
    for _ in range(trials):
        G = rng.integers(0, P, size=(k, d), dtype=np.int64)
        C = (coeffs @ G) % P
        bad = ((C == 0) | (C == 1) | (C == 6)).all(axis=1)
        if not bool(bad.any()) and rank_mod7(G.tolist()) == k:
            hits += 1
            if first_hit is None:
                first_hit = G.tolist()
            break
    return {
        "seed": seed,
        "trials_attempted": trials,
        "hits_found": hits,
        "first_hit": first_hit,
    }


def enumerate_span(rows):
    k = len(rows)
    d = len(rows[0])
    G = np.array(rows, dtype=np.int64) % P
    C = (all_coeffs(k) @ G) % P
    return sorted(tuple(int(x) for x in row) for row in C.tolist())


def forbidden_nonzero_count(rows):
    """Count nonzero codewords of row-span(rows) lying in {0,1,6}^d."""
    k = len(rows)
    G = np.array(rows, dtype=np.int64) % P
    C = (all_coeffs(k) @ G) % P
    nz = np.any(C != 0, axis=1)
    bad = ((C == 0) | (C == 1) | (C == 6)).all(axis=1) & nz
    return int(bad.sum()), [tuple(int(x) for x in row) for row in C[bad][:4].tolist()]


# ----------------------------------------------------------------------------
# standalone exact verifier for coordinate files
# ----------------------------------------------------------------------------
def read_coordinate_file(path, d):
    coords = []
    comments = []
    malformed = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                comments.append(s)
                continue
            parts = s.split()
            if len(parts) != d:
                malformed += 1
                continue
            try:
                coords.append(tuple(int(x) for x in parts))
            except ValueError:
                malformed += 1
    return coords, comments, malformed


def bitmask_independence_verify(coords, d):
    """Exact pair-conflict count using Python-integer coordinate bitmasks.

    Two distinct vertices conflict iff in every coordinate their difference is
    in {0, +-1} mod 7.  For each u the mask AND_j (B[j][u_j-1]|B[j][u_j]|
    B[j][u_j+1]) collects exactly all vertices conflicting with u (including u
    itself); remove u and divide the ordered count by 2.
    """
    M = len(coords)
    unique = len(set(coords))
    out_of_range = sum(1 for v in coords if any((a < 0 or a >= P) for a in v))
    B = [[0] * P for _ in range(d)]
    valid = (out_of_range == 0)
    if valid:
        for i, v in enumerate(coords):
            bit = 1 << i
            for j, a in enumerate(v):
                B[j][a] |= bit
        full = (1 << M) - 1
        ordered_conflicts = 0
        conflicting_vertices = 0
        for i, v in enumerate(coords):
            mask = full
            for j, a in enumerate(v):
                mask &= B[j][(a - 1) % P] | B[j][a] | B[j][(a + 1) % P]
            mask &= ~(1 << i)
            if mask:
                conflicting_vertices += 1
                ordered_conflicts += mask.bit_count()
        conflict_pairs = ordered_conflicts // 2
    else:
        conflict_pairs = None
        conflicting_vertices = None
    return {
        "M": M,
        "unique_count": unique,
        "duplicate_count": M - unique,
        "out_of_range_count": out_of_range,
        "conflicting_vertices": conflicting_vertices,
        "conflicting_pairs": conflict_pairs,
        "pass": bool(
            valid
            and unique == M
            and M > 0
            and conflict_pairs == 0
        ),
    }


def naive_all_pairs_verify(coords, d):
    """Second, logically independent exact pair check by direct differencing."""
    if not coords:
        return {"conflicting_pairs": None, "bad_rows": None, "pass": False}
    A = np.array(coords, dtype=np.int64) % P
    M = len(A)
    conflicting = 0
    bad_rows = 0
    for i in range(M):
        diff = (A - A[i]) % P
        conflict = ((diff == 0) | (diff == 1) | (diff == 6)).all(axis=1)
        c = int(conflict.sum()) - 1  # exclude self
        if c > 0:
            bad_rows += 1
            conflicting += c
    return {
        "method": "all-pairs row-by-row direct difference check (exact integers)",
        "conflicting_pairs": int(conflicting // 2),
        "bad_rows": int(bad_rows),
        "pass": bool(conflicting == 0 and bad_rows == 0),
    }


def write_witness(path, G_rref, d, k):
    coords = enumerate_span(G_rref)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"# p4-w10 linear subgroup independent code in C7^{d} over F7\n")
        fh.write(f"# k={k} dim H, |H|={P ** k}\n")
        fh.write("# generator matrix G_rref (k x d over F7), rows:\n")
        for row in G_rref:
            fh.write("# G " + " ".join(str(int(x)) for x in row) + "\n")
        for v in coords:
            fh.write(" ".join(str(int(x)) for x in v) + "\n")
    return coords


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------
# Fourier / annihilator analysis
# ----------------------------------------------------------------------------
def weight_histogram(vectors):
    hist = {}
    for v in vectors:
        w = sum(1 for x in v if int(x) % P != 0)
        hist[str(w)] = hist.get(str(w), 0) + 1
    return dict(sorted(hist.items(), key=lambda kv: int(kv[0])))


def direct_dft_checks(d, coords, ann_basis, ann_set, Hsize, tol):
    """Direct character sums sum_{h in H} exp(2*pi*i*(a.h mod 7)/7)."""
    coords_arr = np.array(coords, dtype=np.int64)
    freqs = []
    freqs.append(("zero", (0,) * d))
    for i, b in enumerate(ann_basis):
        freqs.append((f"annihilator_basis_{i}", tuple(int(x) for x in b)))
    # standard unit vectors outside the annihilator, plus deterministic random
    for j in range(d):
        e = [0] * d
        e[j] = 1
        e = tuple(e)
        if e not in ann_set:
            freqs.append((f"unit_e{j}_outside", e))
            break
    rng = np.random.default_rng(900000 + 100 * d + Hsize)
    outside_added = 0
    while outside_added < 6:
        a = tuple(int(x) for x in rng.integers(0, P, size=d))
        if a not in ann_set:
            freqs.append((f"random_outside_{outside_added}", a))
            outside_added += 1
    # add one random element inside the annihilator beyond the basis rows
    for _ in range(100):
        a = tuple(int(x) for x in rng.integers(0, P, size=d))
        if a in ann_set and all(a != tuple(int(y) for y in b) for b in ann_basis) and a != (0,) * d:
            freqs.append(("random_inside", a))
            break

    out = []
    worst = 0.0
    for label, a in freqs:
        a_arr = np.array(a, dtype=np.int64)
        dots = (coords_arr @ a_arr) % P
        val = complex(np.exp(2j * np.pi * dots / 7.0).sum())
        in_ann = a in ann_set
        expected = float(Hsize) if in_ann else 0.0
        residual = abs(val - expected)
        worst = max(worst, residual)
        out.append({
            "label": label,
            "frequency": list(a),
            "in_annihilator": bool(in_ann),
            "direct_sum_real": float(val.real),
            "direct_sum_imag": float(val.imag),
            "expected_magnitude_unnormalized": expected,
            "abs_residual": float(residual),
        })
    return out, float(worst), bool(worst <= tol)


def fourier_analysis(d, k, G_rref, ann_basis, coords, ann_coords):
    N = P ** d
    Hsize = P ** k
    ann_size = P ** (d - k)
    assert len(coords) == Hsize
    assert len(ann_coords) == ann_size

    # ---- full separable FFT of the indicator of H ----
    arr = np.zeros(N, dtype=np.float64)
    coord_np = np.array(coords, dtype=np.intp)
    idx = np.ravel_multi_index(coord_np.T, (P,) * d)
    arr[idx] = 1.0
    F = np.fft.fftn(arr.reshape((P,) * d))
    mag = np.abs(F).ravel()

    ann_np = np.array(ann_coords, dtype=np.intp)
    ann_idx = np.ravel_multi_index(ann_np.T, (P,) * d)
    mask = np.zeros(N, dtype=bool)
    mask[ann_idx] = True

    tol = 1e-6 * Hsize
    err_on = float(np.max(np.abs(mag[ann_idx] - Hsize)))
    err_off = float(np.max(mag[~mask]))
    max_err = max(err_on, err_off)
    near_zero = int((mag < tol).sum())
    near_H = int((np.abs(mag - Hsize) < tol).sum())
    other = int(N - near_zero - near_H)

    # ---- direct character-sum checks (independent of FFT implementation) ----
    ann_set = set(ann_coords)
    direct, direct_worst, direct_pass = direct_dft_checks(
        d, coords, ann_basis, ann_set, Hsize, tol
    )

    return {
        "theorem_unnormalized": (
            "For H <= F7^d, hat{1_H}(a)=sum_{h in H} exp(2*pi*i*(a.h mod7)/7) "
            "equals |H| if a in H^perp and 0 otherwise.  This is a proof from "
            "linear algebra (geometric sum over the subgroup H)."
        ),
        "support": "H^perp = annihilator = row-span(annihilator_basis_F7)",
        "support_size": int(ann_size),
        "support_fraction": float(ann_size) / float(N),
        "support_f7_rank": int(d - k),
        "support_dimension": int(d - k),
        "nonzero_unnormalized_magnitude": float(Hsize),
        "normalized_nonzero_magnitude": float(Hsize) / float(N),
        "normalized_nonzero_magnitude_exact_form": f"7^{k-d} = {P}^{k-d}",
        "parseval_check_identity": (
            "|H^perp| * (|H|/7^d)^2 = 7^(d-k)*7^(2k-2d) = 7^(-k) = |H|/7^d "
            "(matches sum_x 1_H(x)^2 / 7^d)."
        ),
        "magnitude_histogram": {
            "total_frequencies": int(N),
            "near_zero_count": near_zero,
            "near_abs_H_count": near_H,
            "other_count": other,
            "tolerance_abs": float(tol),
            "expected_near_zero_count": int(N - ann_size),
            "expected_near_abs_H_count": int(ann_size),
        },
        "fft_residual_check": {
            "max_abs_error_on_support": err_on,
            "max_abs_error_off_support": err_off,
            "max_abs_error_overall": float(max_err),
            "max_abs_error_overall_normalized_by_7^d": float(max_err) / float(N),
            "pass": bool(err_on <= tol and err_off <= tol and other == 0),
        },
        "direct_dft_checks": direct,
        "direct_dft_max_abs_residual": direct_worst,
        "direct_dft_pass": direct_pass,
        "annihilator_weight_histogram": weight_histogram(ann_coords),
        "annihilator_basis_hamming_weights": [
            int(sum(1 for x in b if int(x) % P != 0)) for b in ann_basis
        ],
    }


# ----------------------------------------------------------------------------
# exact exhaustive hyperplane check (k=d-1)
# ----------------------------------------------------------------------------
def exhaustive_hyperplane_check(d):
    box = np.array(list(itertools.product(BOX_VALUES, repeat=d)), dtype=np.int64)
    box_nz = box[np.any(box != 0, axis=1)]  # (3^d - 1) x d
    cs = np.array(list(itertools.product(range(P), repeat=d)), dtype=np.int64)
    cs = cs[np.any(cs != 0, axis=1)]  # 7^d - 1 nonzero functionals
    # count zero dot products with nonzero box vectors
    Z = (cs @ box_nz.T) % P
    counts = (Z == 0).sum(axis=1)
    has = counts > 0
    return {
        "d": int(d),
        "nonzero_linear_functionals_checked": int(len(cs)),
        "distinct_hyperplanes": int((P ** d - 1) // (P - 1)),
        "nonzero_box_vectors": int(len(box_nz)),
        "min_forbidden_nonzero_in_a_hyperplane": int(counts.min()),
        "max_forbidden_nonzero_in_a_hyperplane": int(counts.max()),
        "hyperplanes_avoiding_box": int((~has).sum()),
        "all_hyperplanes_contain_a_nonzero_box_vector": bool(has.all()),
        "conclusion": (
            "Every codimension-1 subspace of F_7^d contains a nonzero vector "
            "in {-1,0,1}^d, so no (d, d-1) linear subgroup independent code exists."
        ),
    }


# ----------------------------------------------------------------------------
# prior-art verification (read-only facts recorded from the repository)
# ----------------------------------------------------------------------------
def verify_prior_art():
    out = {}

    # [5,3]_7 code H_5, parity check matrix from REPORT_ANALYTIC_THEORY.md:117
    P5 = [[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]]
    basis5, R5, piv5 = nullspace_basis(P5)
    basis5_rref, _ = rref_mod7(basis5)
    f5, ex5 = forbidden_nonzero_count(basis5)
    coords5 = enumerate_span(basis5)
    ver5 = bitmask_independence_verify(coords5, 5)
    out["repo_H5_parity_check"] = {
        "source": (
            "research/04_specialized_attacks/boolean_3wave_attack/analytic_theory/"
            "REPORT_ANALYTIC_THEORY.md line 117"
        ),
        "parity_check_matrix_F7": P5,
        "kernel_basis_F7": basis5,
        "kernel_basis_rref_F7": basis5_rref,
        "k": 3,
        "d": 5,
        "size": P ** 3,
        "forbidden_nonzero_codewords": f5,
        "forbidden_examples": ex5,
        "bitmask_independent_verify": ver5,
        "pass": bool(f5 == 0 and ver5["pass"]),
    }

    # Clean-room 343-point d=5 linear subgroup code, README line 23
    Gcr = [[1, 0, 0, 2, 1], [0, 1, 0, 1, 3], [0, 0, 1, 3, 6]]
    fcr, excr = forbidden_nonzero_count(Gcr)
    coordscr = enumerate_span(Gcr)
    vercr = bitmask_independence_verify(coordscr, 5)
    out["repo_clean_room_d5_G"] = {
        "source": (
            "research/08_open_exploration/2026-12-19_clean-room-ub-obstructions/"
            "README.md line 23"
        ),
        "generator_F7": Gcr,
        "k": 3,
        "d": 5,
        "size": P ** 3,
        "forbidden_nonzero_codewords": fcr,
        "forbidden_examples": excr,
        "bitmask_independent_verify": vercr,
        "pass": bool(fcr == 0 and vercr["pass"]),
    }

    # H_4 = (1,2,3,1)^perp (Galois hyperplane): size 343 at d=4 but NOT independent.
    v4 = [[1, 2, 3, 1]]
    H4_basis, _, _ = nullspace_basis(v4)
    f4, ex4 = forbidden_nonzero_count(H4_basis)
    coords4 = enumerate_span(H4_basis)
    ver4 = bitmask_independence_verify(coords4, 4)
    out["repo_H4_galois_hyperplane"] = {
        "source": (
            "research/04_specialized_attacks/boolean_3wave_attack/coupled_3wave/"
            "REPORT_COUPLED_3WAVE.md line 79 (adversarial test hyperplane, not an "
            "independent set); research/04_specialized_attacks/boolean_3wave_attack/"
            "audit/AUDIT_REPORT.md line 20"
        ),
        "defining_equation": "x . (1,2,3,1) = 0 mod 7",
        "kernel_basis_F7": H4_basis,
        "k": 3,
        "d": 4,
        "size": P ** 3,
        "forbidden_nonzero_codewords": f4,
        "forbidden_examples": ex4,
        "contains_explicit_forbidden_vector": [1, 1, 1, 1],
        "dot_with_defining_vector_mod7": int((1 + 2 + 3 + 1) % P),
        "bitmask_independent_verify": ver4,
        "independent": bool(ver4["pass"]),
        "note": (
            "This prior 343-point d=4 hyperplane is NOT an independent set: "
            "it contains 10 nonzero codewords in {0,+-1}^4, including (1,1,1,1). "
            "It therefore does not contradict the Lovasz-theta kill of (d=4,k=3)."
        ),
    }
    return out


# ----------------------------------------------------------------------------
# main computation
# ----------------------------------------------------------------------------
def main():
    # target (d,k), deterministic seeds
    targets = [
        (4, 2, 10),
        (5, 3, 20),
        (6, 3, 30),
        (7, 4, 40),
        (8, 4, 50),
    ]
    found = {}
    search_log = {}
    for d, k, seed in targets:
        rawG, trial, seed = find_subspace(d, k, seed, max_trials=20000)
        if rawG is None:
            raise RuntimeError(f"no witness found for d={d},k={k}")
        G_rref, piv = rref_mod7(rawG)
        assert len(piv) == k
        found[(d, k)] = (G_rref, rawG, trial, seed)
        search_log[f"d{d}_k{k}"] = {
            "d": d, "k": k, "seed": seed, "trial": trial,
            "raw_generator_F7": rawG,
            "rref_generator_F7": G_rref,
            "pivot_columns": piv,
        }

    # derive (7,3) as a subspace of the (7,4) witness
    G74 = found[(7, 4)][0]
    sub_rows = G74[:3]
    G73, piv73 = rref_mod7(sub_rows)
    assert len(piv73) == 3
    found[(7, 3)] = (G73, sub_rows, None, None)
    search_log["d7_k3"] = {
        "d": 7, "k": 3,
        "construction": "subspace of d7_k4 witness from its first 3 RREF rows, then RREF",
        "generator_F7": G73,
        "pivot_columns": piv73,
    }

    order = [(4, 2), (5, 3), (6, 3), (7, 3), (7, 4), (8, 4)]
    results = []
    generator_export = {}

    for d, k in order:
        G_rref, rawG, trial, seed = found[(d, k)]
        size = P ** k
        rate = size ** (1.0 / d)
        record = RECORD_SIZES[d]
        record_rate = record ** (1.0 / d)

        # annihilator = nullspace of G (rows a with G a^T = 0)
        ann_basis, R_sol, piv_sol = nullspace_basis(G_rref)
        ann_basis_rref, ann_piv = rref_mod7(ann_basis)
        assert len(ann_basis) == d - k and rank_mod7(ann_basis) == d - k
        # check G * a^T = 0 exactly
        G_arr = np.array(G_rref, dtype=np.int64) % P
        A_arr = np.array(ann_basis, dtype=np.int64) % P
        orth = (G_arr @ A_arr.T) % P
        assert not bool(orth.any())

        ann_coords = enumerate_span(ann_basis)

        wpath = WITNESS_DIR / f"d{d}_k{k}_{size}.txt"
        written_coords = write_witness(wpath, G_rref, d, k)
        # re-read written file and verify independently
        coords, comments, malformed = read_coordinate_file(wpath, d)
        ver = bitmask_independence_verify(coords, d)
        naive_ver = naive_all_pairs_verify(coords, d)
        ver["parsed_count"] = len(coords)
        ver["malformed_lines"] = malformed
        ver["sha256"] = sha256_file(wpath)
        ver["rate_M_pow_1_over_d"] = rate
        f_nz, f_ex = forbidden_nonzero_count(G_rref)
        ver["forbidden_nonzero_codewords_in_span"] = f_nz
        ver["forbidden_examples"] = f_ex
        ver["coordinates_match_span_enumeration"] = bool(
            sorted(coords) == sorted(written_coords)
        )
        ver["naive_all_pairs_verifier"] = naive_ver
        ver["pass"] = bool(
            ver["pass"]
            and naive_ver["pass"]
            and malformed == 0
            and ver["coordinates_match_span_enumeration"]
            and f_nz == 0
            and ver["unique_count"] == size
        )

        fourier = fourier_analysis(
            d, k, G_rref, ann_basis_rref if rank_mod7(ann_basis_rref) == d - k else ann_basis,
            written_coords, ann_coords
        )

        entry = {
            "d": d,
            "k": k,
            "size_H": size,
            "size_H_formula": f"7^{k}",
            "annihilator_size": P ** (d - k),
            "annihilator_dim": d - k,
            "rank_of_H": k,
            "support_f7_rank": d - k,
            "support_fraction": float(P ** (d - k)) / float(P ** d),
            "support_fraction_formula": f"7^-{k}",
            "rate": rate,
            "rate_log7": float(k) / float(d),
            "generator_F7": G_rref,
            "generator_search": search_log[f"d{d}_k{k}"],
            "annihilator_basis_F7": ann_basis,
            "annihilator_basis_rref_F7": ann_basis_rref,
            "annihilator_rref_pivots": ann_piv,
            "annihilator_derivation": (
                "RREF of G gives pivot/free columns; for each free column f the "
                "vector a with a_f=1, other free coords 0 and a_p=-R[row,f] mod 7 "
                "satisfies G a^T=0.  These d-k vectors form a basis of H^perp."
            ),
            "orthogonality_G_A_transpose_mod7_is_zero": True,
            "record_size": record,
            "size_ratio_to_record": float(size) / float(record),
            "record_rate": record_rate,
            "rate_ratio_to_record": float(rate) / float(record_rate),
            "witness_file": f"witnesses/{wpath.name}",
            "witness_sha256": ver["sha256"],
            "exact_verifier": ver,
            "zero_conflict_pass": bool(ver["pass"]),
            "fourier": fourier,
        }
        results.append(entry)
        generator_export[f"d{d}_k{k}"] = {
            "d": d,
            "k": k,
            "size_H": size,
            "generator_F7": G_rref,
            "annihilator_basis_F7": ann_basis,
            "witness_file": f"witnesses/{wpath.name}",
            "sha256": ver["sha256"],
        }

    with open(WITNESS_DIR / "generators.json", "w", encoding="utf-8") as fh:
        json.dump(generator_export, fh, indent=2, sort_keys=True)
        fh.write("\n")

    # ---------------- killed higher-k targets ----------------
    hyper_d4 = exhaustive_hyperplane_check(4)
    hyper_d5 = exhaustive_hyperplane_check(5)
    killed_specs = [
        (4, 3, 11, 200, hyper_d4),
        (5, 4, 21, 200, hyper_d5),
        (6, 4, 31, 200, None),
        (7, 5, 41, 100, None),
        (8, 5, 51, 100, None),
    ]
    killed = []
    for d, k, seed, trials, hyper in killed_specs:
        size = P ** k
        th_d = THETA_C7 ** d
        attempt = random_search_attempt(d, k, seed, trials)
        entry = {
            "d": d,
            "k": k,
            "would_be_size": size,
            "found": False,
            "exact_obstruction": {
                "lovasz_theta_C7": THETA_C7,
                "theta_C7_pow_d": th_d,
                "size_over_theta_pow_d": float(size) / float(th_d),
                "size_exceeds_theta_bound": bool(size > th_d),
                "reason": (
                    "Any independent set I in C7^{boxtimes d} satisfies "
                    "|I| <= theta(C7)^d (Lovasz theta / Hoffman bound). Since "
                    "7^k > theta(C7)^d here, no such linear subgroup code exists."
                ),
            },
            "exhaustive_hyperplane": hyper,
            "random_search_attempt": attempt,
        }
        killed.append(entry)

    # sanity: killed bounds strictly exceed
    assert all(e["exact_obstruction"]["size_exceeds_theta_bound"] for e in killed)
    assert all(e["exhaustive_hyperplane"]["all_hyperplanes_contain_a_nonzero_box_vector"]
               for e in killed if e["exhaustive_hyperplane"] is not None)

    prior = verify_prior_art()

    # ---------------- final JSON ----------------
    output = {
        "agent": "p4-w10",
        "pod": "pod4_witness",
        "subteam": "linear_subgroup_codes_F7",
        "status": "computer-assisted (exact arithmetic)",
        "claim": (
            "Explicit linear subspaces H <= F_7^d with H intersect {-1,0,1}^d = {0} "
            "give independent codes in C_7^{boxtimes d} of sizes 7^k: "
            "d=4 k=2 (49); d=5 k=3 (343); d=6 k=3 (343); d=7 k=3 (343); "
            "d=7 k=4 (2401); d=8 k=4 (2401). Each was exactly verified to have "
            "0 conflicting pairs. Fourier transform of 1_H is flat on the annihilator "
            "H^perp of size 7^{d-k} (F_7-rank d-k < d) and zero elsewhere."
        ),
        "field": "F_7",
        "box": "{-1,0,1}^d mod 7 = {0,1,6}^d",
        "definition": (
            "H is independent in C_7^{boxtimes d} iff H intersect {-1,0,1}^d={0}; "
            "then all cosets are independent because for distinct x,y in a coset, "
            "x-y is a nonzero vector of H."
        ),
        "lovasz_theta_C7": THETA_C7,
        "certified_results": results,
        "killed_higher_k_targets": killed,
        "exhaustive_hyperplane_checks": {"d4_k3": hyper_d4, "d5_k4": hyper_d5},
        "prior_art_verification": prior,
        "refutation_statement": (
            "Exact counterexamples to universal full-support / full-rank Bohr claims: "
            "the indicator Fourier transform of each linear-subgroup code is supported "
            "exactly on the proper F_7-subspace H^perp of rank d-k<d, with all 7^{d-k} "
            "nonzero coefficients equal in magnitude |H|/7^d. At d=5 the 343-point code "
            "attains 343/367=93.46% of the staged record size 367 yet has Fourier "
            "support rank 2<5; at d=7 the 2401-point code is 2401/3686=65.14% of the "
            "record 3686 and has support rank 3<7; at d=8 the 2401-point code is "
            "2401/12143=19.77% of the record 12143 and has support rank 4<8. "
            "These are finite-d lower-bound witnesses only, not asymptotic bounds."
        ),
        "record_size_source": (
            "Staged lower-record sizes documented in POD_WORKER_GUIDE.md and "
            "../data/: d=4 108, d=5 367, d=6 1109, d=7 3686, d=8 12143."
        ),
        "run_notes": {
            "verification_type": (
                "exact arithmetic for all subspace/box/pair checks; floating FFT and "
                "direct complex character sums only as numerical confirmation of the "
                "proved linear-algebra Fourier-support theorem (residuals recorded)."
            ),
            "closed_bucket_check": {
                "closest_buckets": [18, 17, 22],
                "why_not_closed": (
                    "This is not an upper-bound candidate; it is an exact witness/falsifier "
                    "construction against a universal full-support/full-rank heavy-mode claim "
                    "(Bucket 18 multi-mode Bohr dichotomy discussion). No closed spectral engine "
                    "is re-proposed."
                ),
            },
        },
    }

    print(json.dumps(output, indent=2, sort_keys=False))


if __name__ == "__main__":
    main()
