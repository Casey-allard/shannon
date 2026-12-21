#!/usr/bin/env python3
"""p4-w08: nesting / overlap / symmetry diagnostics among d=6,7,8 record codes.

Standalone deterministic script (stdlib + numpy + scipy only).

It reads the seven staged witness files copied verbatim into ./witnesses/,
re-verifies every record with an exact integer bit-mask zero-conflict verifier,
and computes:
  (a) exact same-dimension pairwise intersections, Jaccard indices, containment;
  (b) alignment by translations and coordinate cyclic shifts/reversals
      (plus coordinate negations), with exact full-correlation overlap maxima
      and exhaustive containment tests;
  (c) exact cross-conflict counts for every same-dimension union (bit masks);
  (d) exact translation stabilizers and coordinate-permutation stabilizers.

All reported maximal overlaps are re-checked by direct integer membership tests.
The FFT used to enumerate all 7^d translations is double precision; every
inverse FFT array is rounded only after verifying max |value - round(value)| <
1e-4 and the exact integer sum rule sum_t corr(t) = |A||B|.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
import scipy.fft as sfft

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE / "witnesses"

RECORD_FILES = [
    ("d6_1109", "seed_d6_1109.txt", 6,
     "staged verbatim copy of pod4 data/seed_d6_1109.txt"),
    ("d7_3686", "seed_d7_3686.txt", 7,
     "staged verbatim copy of pod4 data/seed_d7_3686.txt"),
    ("d7_3670", "d7_WIT_STRIKE3_3670_coords.txt", 7,
     "staged copy of pod4 data/d7_WIT_STRIKE3_3670_coords.txt "
     "(decoded big-endian base-7 from d7_WIT_STRIKE3_3670.txt)"),
    ("d8_12143", "d8_stage21_12143.txt", 8,
     "staged copy of pod4 data/d8_stage21_12143.txt "
     "(materialized by pod lead from Stage21C1 catalyst lift)"),
    ("d8_12119", "d8_venn_12119.txt", 8,
     "staged copy of pod4 data/d8_venn_12119.txt "
     "(extracted from stage25 d8_venn_v2x4_12119.json)"),
    ("d8_12111", "d8_WIT_STRIKE3_12111_coords.txt", 8,
     "staged copy of pod4 data/d8_WIT_STRIKE3_12111_coords.txt "
     "(decoded big-endian base-7 from d8_WIT_STRIKE3_12111.txt)"),
    ("d8_10633", "d8_quotient_10633.txt", 8,
     "staged verbatim copy of pod4 data/d8_quotient_10633.txt"),
]

_T0 = time.time()


def progress(msg: str) -> None:
    print(f"[p4-w08 +{time.time() - _T0:7.2f}s] {msg}", file=sys.stderr, flush=True)


# ----------------------------------------------------------------------------
# basic helpers
# ----------------------------------------------------------------------------

def base_weights(d: int) -> np.ndarray:
    """weights w_j such that sum_j x_j w_j is the C-order flat index of x."""
    return np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)


def encode_coords(X: np.ndarray, weights: np.ndarray) -> np.ndarray:
    X = np.asarray(X)
    return X.astype(np.int64) @ weights


def parse_record(path: Path, d: int) -> dict:
    raw = path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    text = raw.decode("utf-8")
    n_comment = 0
    n_blank = 0
    n_coord_lines = 0
    bad_arity = 0
    non_integer = 0
    out_of_range = 0
    duplicates = 0
    seen = set()
    unique = []
    for rawline in text.splitlines():
        s = rawline.strip()
        if not s:
            n_blank += 1
            continue
        if s.startswith("#"):
            n_comment += 1
            continue
        parts = s.split()
        n_coord_lines += 1
        if len(parts) != d:
            bad_arity += 1
            continue
        try:
            v = tuple(int(x) for x in parts)
        except ValueError:
            non_integer += 1
            continue
        if any(x < 0 or x >= 7 for x in v):
            out_of_range += 1
            continue
        if v in seen:
            duplicates += 1
            continue
        seen.add(v)
        unique.append(v)
    return {
        "path": path,
        "file": path.name,
        "d": d,
        "sha256": sha,
        "n_comment_lines": n_comment,
        "n_blank_lines": n_blank,
        "n_coordinate_lines": n_coord_lines,
        "bad_arity_count": bad_arity,
        "non_integer_count": non_integer,
        "out_of_range_count": out_of_range,
        "duplicate_count": duplicates,
        "unique_coords": unique,
    }


def exact_zero_conflict_verify(coords: list, d: int, max_examples: int = 5) -> dict:
    """Exact integer bit-mask verifier.

    B[j][a] is a Python-int bit mask over the M vertices.  For vertex u the
    mask  AND_j (B[j][u_j-1] | B[j][u_j] | B[j][u_j+1])  is exactly the set of
    vertices equal or adjacent to u in every coordinate.  Excluding u itself,
    any remaining bit is a conflicting pair.
    """
    M = len(coords)
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(coords):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    total_ordered = 0
    max_degree = 0
    deg_hist: dict[int, int] = {}
    examples = []
    for i, u in enumerate(coords):
        mask = full
        for j in range(d):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        total_ordered += c
        if c > max_degree:
            max_degree = c
        if c:
            deg_hist[c] = deg_hist.get(c, 0) + 1
        if c and len(examples) < max_examples:
            k = (mask & -mask).bit_length() - 1
            examples.append({
                "u": list(u),
                "v": list(coords[k]),
                "diff_mod7": [(coords[k][t] - u[t]) % 7 for t in range(d)],
                "degree_in_conflict_graph": c,
            })
    assert total_ordered % 2 == 0
    return {
        "conflicting_ordered_pairs": total_ordered,
        "conflicting_pairs": total_ordered // 2,
        "max_conflict_degree": max_degree,
        "conflict_degree_histogram": {str(k): v for k, v in sorted(deg_hist.items())},
        "first_conflicts": examples,
    }


# ----------------------------------------------------------------------------
# (c) cross conflicts between two records
# ----------------------------------------------------------------------------

def _cross_degrees(src: list, dst: list, d: int) -> dict:
    """For every u in src count v in dst, v != u, conflicting with u."""
    MD = len(dst)
    masks = [[0] * 7 for _ in range(d)]
    pos = {}
    for idx, v in enumerate(dst):
        pos[v] = idx
        bit = 1 << idx
        for j, a in enumerate(v):
            masks[j][a] |= bit
    full = (1 << MD) - 1
    total = 0
    conflicted_vertices = 0
    max_deg = 0
    deg_hist: dict[int, int] = {}
    for u in src:
        mask = full
        for j in range(d):
            x = u[j]
            mask &= masks[j][(x - 1) % 7] | masks[j][x] | masks[j][(x + 1) % 7]
        self_bit = pos.get(u)
        if self_bit is not None:
            mask &= ~(1 << self_bit)
        c = mask.bit_count()
        total += c
        if c:
            conflicted_vertices += 1
            deg_hist[c] = deg_hist.get(c, 0) + 1
            if c > max_deg:
                max_deg = c
    return {
        "ordered_cross_conflicts": total,
        "vertices_with_at_least_one_cross_conflict": conflicted_vertices,
        "max_cross_conflict_degree": max_deg,
        "cross_conflict_degree_histogram": {str(k): v for k, v in sorted(deg_hist.items())},
    }


def cross_conflict_stats(IA: list, IB: list, d: int) -> dict:
    A = _cross_degrees(IA, IB, d)
    B = _cross_degrees(IB, IA, d)
    assert A["ordered_cross_conflicts"] == B["ordered_cross_conflicts"]
    total = A["ordered_cross_conflicts"]
    # Each conflicting unordered cross pair {u,v} with u in IA, v in IB is
    # counted once in A (u->v) and once in B (v->u).  Pairs with both endpoints
    # in IA cap IB cannot exist because IA and IB are internally independent.
    return {
        "cross_conflict_pairs": total,
        "from_A_to_B": A,
        "from_B_to_A": B,
    }


# ----------------------------------------------------------------------------
# (d) stabilizers
# ----------------------------------------------------------------------------

def f7_rank_basis(vectors: list, d: int):
    """Gaussian elimination over F_7. Returns rank, normalized echelon basis,
    and independent original vectors."""
    basis = []
    pivots = []
    originals = []
    for v in vectors:
        w = [int(x) % 7 for x in v]
        for b, p in zip(basis, pivots):
            if w[p]:
                f = w[p]  # pivot of b is normalized to 1
                w = [(w[i] - f * b[i]) % 7 for i in range(d)]
        nz = next((i for i, x in enumerate(w) if x), None)
        if nz is not None:
            inv = pow(w[nz], 5, 7)  # F_7^*: x^6 = 1, so x^{-1} = x^5
            w = [(x * inv) % 7 for x in w]
            basis.append(w)
            pivots.append(nz)
            originals.append([int(x) for x in v])
    return len(basis), basis, originals


def dihedral_perms(d: int) -> list:
    perms = []
    for r in range(d):
        perms.append({"kind": "rotation", "r": r,
                      "perm": list((j + r) % d for j in range(d))})
    for r in range(d):
        perms.append({"kind": "reflection", "r": r,
                      "perm": list((r - j) % d for j in range(d))})
    return perms


def apply_transform(coords: np.ndarray, perm: list, signs) -> np.ndarray:
    """g(x)_j = signs[j] * x[perm[j]] mod 7."""
    Xp = coords[:, perm]
    s = np.asarray(signs, dtype=np.int16)
    if np.any(s < 0):
        return (Xp * s) % 7
    return Xp


def translation_stabilizer(coords: np.ndarray, mem: np.ndarray, d: int,
                           weights: np.ndarray) -> dict:
    """Exact |{t in Z_7^d : I+t = I}|.

    Any stabilizer t maps the fixed vertex i0 = I[0] to some j in I, hence
    t = j - i0 for j in I.  All |I| distinct candidates are tested (with
    scalar probe pre-rejection and exact full membership confirmation).
    """
    M = len(coords)
    i0 = coords[0]
    # coords is duplicate-free, so coords - i0 is a bijection: M distinct candidates
    cands = ((coords - i0) % 7).astype(np.int16)
    probe_idx = [1, M // 2, M - 1, M // 3, 2 * M // 3, M // 4, 3 * M // 4]
    probes = []
    for pi in probe_idx:
        if 0 < pi < M and pi not in probes:
            probes.append(pi)
    accepted = []
    probes_passed = 0
    for t in cands:
        ok = True
        for pi in probes:
            y = (coords[pi] + t) % 7
            if int(mem[int(encode_coords(y.reshape(1, -1), weights)[0])]) == 0:
                ok = False
                break
        if not ok:
            continue
        probes_passed += 1
        Y = (coords + t) % 7
        idx = encode_coords(Y, weights)
        if bool(mem[idx].all()):
            accepted.append(tuple(int(v) for v in t))
    rank, norm_basis, independent_originals = f7_rank_basis(accepted, d)
    assert 7 ** rank == len(accepted), (
        f"translation stabilizer size {len(accepted)} is not 7^rank (rank={rank})"
    )
    return {
        "size": len(accepted),
        "log7_size": rank,
        "f7_rank": rank,
        "ambient_translation_group_order": 7 ** d,
        "candidate_translations_tested": int(len(cands)),
        "probes_used": [int(p) for p in probes],
        "candidates_passing_all_probes_before_full_check": probes_passed,
        "f7_normalized_basis": norm_basis,
        "independent_generator_translations": independent_originals,
        "all_elements": [list(t) for t in accepted] if len(accepted) <= 100 else None,
        "all_elements_listed": len(accepted) <= 100,
        "exhaustive": True,
    }


def stabilizer_in_position_group(coords: np.ndarray, mem: np.ndarray, d: int,
                                 weights: np.ndarray, perms: list,
                                 sign_arrays: list) -> list:
    found = []
    for pdesc in perms:
        perm = pdesc["perm"]
        Xp = coords[:, perm]
        for signs in sign_arrays:
            Y = (Xp * signs) % 7 if np.any(signs < 0) else Xp
            idx = encode_coords(Y, weights)
            if bool(mem[idx].all()):
                found.append({
                    "position_kind": pdesc["kind"],
                    "position_r": pdesc["r"],
                    "perm": list(perm),
                    "signs": [int(x) for x in signs],
                })
    return found


def compute_symmetries(records: dict) -> dict:
    out = {}
    for key, rec in records.items():
        d = rec["d"]
        coords = rec["coords"]
        mem = rec["mem"]
        weights = rec["weights"]
        progress(f"symmetry {key}: translation stabilizer")
        tstab = translation_stabilizer(coords, mem, d, weights)

        perms = dihedral_perms(d)
        plus = np.ones(d, dtype=np.int16)
        minus = -np.ones(d, dtype=np.int16)
        progress(f"symmetry {key}: dihedral / global-negation stabilizers")
        found_dih = stabilizer_in_position_group(coords, mem, d, weights, perms, [plus])
        found_global = stabilizer_in_position_group(coords, mem, d, weights, perms,
                                                    [plus, minus])
        progress(f"symmetry {key}: signed dihedral stabilizer (order {len(perms) * 2 ** d})")
        sign_arrays = [np.array(sv, dtype=np.int16)
                       for sv in product((1, -1), repeat=d)]
        found_signed = stabilizer_in_position_group(coords, mem, d, weights, perms,
                                                    sign_arrays)
        # group-order sanity checks
        g_order_dih = 2 * d
        g_order_glob = 4 * d
        g_order_signed = 2 * d * (2 ** d)
        assert g_order_dih % len(found_dih) == 0
        assert g_order_glob % len(found_global) == 0
        assert g_order_signed % len(found_signed) == 0

        by_hamming = {}
        by_pos = {"rotation": 0, "reflection": 0}
        all_plus = 0
        all_minus = 0
        for e in found_signed:
            h = sum(1 for s in e["signs"] if s < 0)
            by_hamming[str(h)] = by_hamming.get(str(h), 0) + 1
            by_pos[e["position_kind"]] += 1
            if h == 0:
                all_plus += 1
            if h == d:
                all_minus += 1
        assert all_plus == len(found_dih)
        assert all_minus == sum(1 for e in found_global if e["signs"][0] < 0)

        out[key] = {
            "dimension": d,
            "M": len(coords),
            "translation_stabilizer": tstab,
            "dihedral_position_stabilizer": {
                "group": "D_d generated by coordinate cyclic shifts and reversals",
                "group_order": g_order_dih,
                "size": len(found_dih),
                "elements": found_dih,
                "exhaustive": True,
            },
            "dihedral_x_global_negation_stabilizer": {
                "group": "D_d x <x -> -x> (global value negation in every coordinate)",
                "group_order": g_order_glob,
                "size": len(found_global),
                "elements": found_global,
                "exhaustive": True,
            },
            "signed_dihedral_position_stabilizer": {
                "group": "(Z_2)^d semidirect D_d: x_j -> s_j x_{perm[j]}, s_j in {+1,-1}",
                "group_order": g_order_signed,
                "size": len(found_signed),
                "by_position_kind": by_pos,
                "by_sign_hamming_weight": by_hamming,
                "elements": found_signed if len(found_signed) <= 256 else None,
                "elements_listed": len(found_signed) <= 256,
                "exhaustive": True,
            },
            "affine_stabilizer_sizes_by_group": {
                "translations_only": tstab["size"],
                "T_semidirect_D_d": tstab["size"] * len(found_dih),
                "T_semidirect_(D_d_x_global_negation)": tstab["size"] * len(found_global),
                "T_semidirect_signed_dihedral": tstab["size"] * len(found_signed),
            },
        }
    return out


# ----------------------------------------------------------------------------
# (b) FFT correlations over all translations, coordinate symmetries
# ----------------------------------------------------------------------------

def exact_overlap(gA: np.ndarray, shift, memB: np.ndarray,
                  weights: np.ndarray) -> int:
    Y = (gA + np.asarray(shift, dtype=np.int16)) % 7
    idx = encode_coords(Y, weights)
    return int(memB[idx].sum())


def fft_selftest() -> None:
    """Validate the symmetry-index formula for FFT correlations on d=3."""
    rng = np.random.default_rng(20261220)
    d = 3
    N = 7 ** d
    weights = base_weights(d)
    A = rng.choice(N, size=30, replace=False)
    B = rng.choice(N, size=25, replace=False)
    a = np.zeros((7,) * d, dtype=np.float64)
    b = np.zeros((7,) * d, dtype=np.float64)
    Ac = np.zeros((len(A), d), dtype=np.int16)
    Bc = np.zeros((len(B), d), dtype=np.int16)
    for i, x in enumerate(A):
        for j in range(d - 1, -1, -1):
            Ac[i, j] = x % 7
            x //= 7
        a[tuple(Ac[i])] = 1.0
    for i, x in enumerate(B):
        for j in range(d - 1, -1, -1):
            Bc[i, j] = x % 7
            x //= 7
        b[tuple(Bc[i])] = 1.0
    FA = sfft.fftn(a, workers=-1)
    FB = sfft.fftn(b, workers=-1)
    K = np.indices((7,) * d, dtype=np.int16)
    Kpos = K.copy()
    Kneg = ((-K.copy()) % 7).astype(np.int16)
    perms = dihedral_perms(d)
    setB = set(map(tuple, Bc.tolist()))
    checks = 0
    for _ in range(8):
        pdesc = perms[int(rng.integers(len(perms)))]
        perm = pdesc["perm"]
        signs = [int(x) for x in rng.choice([-1, 1], size=d)]
        inv = [0] * d
        for j, p in enumerate(perm):
            inv[p] = j
        idx = [Kpos[inv[i]] if signs[inv[i]] == 1 else Kneg[inv[i]]
               for i in range(d)]
        Fg = FA[tuple(idx)]
        corr = sfft.ifftn(FB * np.conj(Fg), workers=-1)
        ci = np.rint(corr.real).astype(np.int64)
        assert float(np.max(np.abs(corr - ci))) < 1e-4
        assert int(ci.sum()) == len(A) * len(B)
        gA = apply_transform(Ac, perm, signs)
        for _t in range(4):
            sh = tuple(int(x) for x in rng.integers(0, 7, size=d))
            direct = sum(tuple(x) in setB for x in ((gA + np.array(sh)) % 7).tolist())
            assert direct == int(ci[sh]), (direct, ci[sh], perm, signs, sh)
            checks += 1
        sh = tuple(int(x) for x in np.unravel_index(int(np.argmax(ci)), ci.shape))
        direct = sum(tuple(x) in setB for x in ((gA + np.array(sh)) % 7).tolist())
        assert direct == int(ci[sh]) == int(ci.max())
        checks += 1
    progress(f"FFT symmetry-correlation self-test passed ({checks} brute-force overlaps)")


def corr_one_transform(FA, FB, Kpos, Kneg, perm, signs, Ac, Bc,
                       memA, memB, d, weights):
    inv = [0] * d
    for j, p in enumerate(perm):
        inv[p] = j
    idx = [Kpos[inv[i]] if signs[inv[i]] == 1 else Kneg[inv[i]]
           for i in range(d)]
    Fg = FA[tuple(idx)]
    x = sfft.ifftn(FB * np.conj(Fg), workers=-1)
    imag_err = float(np.max(np.abs(x.imag)))
    real = x.real
    ci = np.rint(real).astype(np.int64)
    round_err = float(np.max(np.abs(real - ci)))
    assert imag_err < 1e-4 and round_err < 1e-4, (imag_err, round_err)
    MA = len(Ac)
    MB = len(Bc)
    assert int(ci.sum()) == MA * MB
    mx = int(ci.max())
    num_argmax = int(np.count_nonzero(ci == mx))
    flat = int(np.argmax(ci))
    shift = tuple(int(v) for v in np.unravel_index(flat, ci.shape))
    t0 = int(ci[(0,) * d])
    gA = apply_transform(Ac, perm, signs)
    assert exact_overlap(gA, shift, memB, weights) == mx
    assert exact_overlap(gA, (0,) * d, memB, weights) == t0
    out = {
        "max_overlap": mx,
        "num_argmax_shifts": num_argmax,
        "example_argmax_shift": list(shift),
        "raw_shift0_overlap": t0,
        "fft_round_max_abs_err": round_err,
        "fft_imag_max_abs": imag_err,
        "sum_check_exact": MA * MB,
        "direct_max_verified": True,
        "direct_shift0_verified": True,
    }
    return out, ci, gA


def identity_translation_stats(ci, Ac, Bc, memB, d, weights) -> dict:
    MA, MB = len(Ac), len(Bc)
    N = 7 ** d
    mx = int(ci.max())
    num_argmax = int(np.count_nonzero(ci == mx))
    ex = []
    for f in np.flatnonzero(ci.ravel() == mx)[:5]:
        ex.append([int(v) for v in np.unravel_index(int(f), ci.shape)])
    vals, counts = np.unique(ci, return_counts=True)
    top_by_count = sorted(
        [{"overlap": int(v), "num_shifts": int(c)} for v, c in zip(vals, counts)],
        key=lambda z: (-z["num_shifts"], -z["overlap"]))[:10]
    top_by_value = sorted(
        [{"overlap": int(v), "num_shifts": int(c)} for v, c in zip(vals, counts)],
        key=lambda z: -z["overlap"])[:10]
    # anchored candidate translations: t = j - A[0] for all j in B
    # Bc is duplicate-free, so Bc - Ac[0] gives |B| distinct candidates
    anchorA = ((Bc - Ac[0]) % 7).astype(np.int16)
    fa = encode_coords(anchorA, weights)
    va = ci.ravel()[fa]
    mxA = int(va.max())
    exA = []
    for s in np.flatnonzero(va == mxA)[:3]:
        exA.append([int(x) for x in anchorA[int(s)]])
    # reverse direction: s = a - B[0] for a in A; overlap |(B+s) cap A| = ci[-s]
    anchorB = ((Ac - Bc[0]) % 7).astype(np.int16)
    Tneg = ((-anchorB) % 7).astype(np.int16)
    fb = encode_coords(Tneg, weights)
    vb = ci.ravel()[fb]
    mxB = int(vb.max())
    exB = []
    for s in np.flatnonzero(vb == mxB)[:3]:
        exB.append([int(x) for x in anchorB[int(s)]])
    mean = (MA * MB) / N
    return {
        "all_7d_translations_tested": True,
        "num_translations": N,
        "max_overlap": mx,
        "num_argmax_shifts": num_argmax,
        "example_argmax_shifts": ex,
        "raw_t0_overlap": int(ci[(0,) * d]),
        "mean_overlap_random_reference": mean,
        "max_overlap_over_expected_random": mx / mean if mean else None,
        "nonzero_overlap_shift_count": int(np.count_nonzero(ci)),
        "top_overlap_values_by_value": top_by_value,
        "most_frequent_overlap_values": top_by_count,
        "anchored_A0_to_B": {
            "description": "t = j - A[0] for all j in B; exhaustive for A+t subset B",
            "num_candidate_translations": int(len(anchorA)),
            "max_overlap": mxA,
            "num_candidates_attaining_max": int(np.count_nonzero(va == mxA)),
            "example_shifts": exA,
            "A_translate_contained_in_B": bool(mxA == MA and MA <= MB),
        },
        "anchored_B0_to_A": {
            "description": "s = a - B[0] for all a in A (overlap value = ci[-s]); "
                           "exhaustive for B+s subset A",
            "num_candidate_translations": int(len(anchorB)),
            "max_overlap": mxB,
            "num_candidates_attaining_max": int(np.count_nonzero(vb == mxB)),
            "example_shifts_s": exB,
            "B_translate_contained_in_A": bool(mxB == MB and MB <= MA),
        },
    }


def anchored_contains(src: np.ndarray, dst: np.ndarray, dst_mem: np.ndarray,
                      d: int, weights: np.ndarray):
    """Exact vectorized test whether some translation t has src+t subset dst.

    Candidate translations are exactly t = j - src[0] for all j in dst
    (|dst| distinct candidates); every containment must map src[0] into dst.
    """
    # dst is duplicate-free, so dst - src[0] gives |dst| distinct candidates
    T = ((dst - src[0]) % 7).astype(np.int16)
    n_src = len(src)
    alive = np.ones(len(T), dtype=bool)
    order = []
    seen = set()
    for k in [1, n_src // 2, n_src - 1, n_src // 3, 2 * n_src // 3]:
        if 1 <= k < n_src and k not in seen:
            seen.add(k)
            order.append(k)
        if len(order) >= 5:
            break

    def anchor_indices():
        yield from order
        for k in range(1, n_src):
            if k not in seen:
                yield k

    for k in anchor_indices():
        sel = np.flatnonzero(alive)
        if len(sel) == 0:
            return False, None, int(len(T))
        cand = (T[sel] + src[k]) % 7
        idx = encode_coords(cand, weights)
        good = dst_mem[idx].astype(bool)
        alive[sel[~good]] = False
    sel = np.flatnonzero(alive)
    if len(sel) == 0:
        return False, None, int(len(T))
    t = tuple(int(v) for v in T[sel[0]])
    Y = (src + np.asarray(t, dtype=np.int16)) % 7
    idx = encode_coords(Y, weights)
    assert bool(dst_mem[idx].all()), "anchored_contains internal exact check failed"
    return True, t, int(len(T))


def compute_scope_A(records: dict, out_pairs: dict) -> dict:
    """Full-translation correlation maxima for every same-d pair and every
    extended-dihedral coordinate transform g in D_d x {+1,-1} (order 4d)."""
    summary = {"group": "D_d x {global value +1, global value -1}",
               "note": "for every g all 7^d translations t are evaluated via "
                       "FFT correlation; max/argmax verified by exact integer lookup"}
    for d in (7, 8):
        keys = [k for k in records if records[k]["d"] == d]
        if len(keys) < 2:
            continue
        N = 7 ** d
        progress(f"scope A d={d}: building indicator FFTs for {keys}")
        Fs = {}
        for k in keys:
            a = np.zeros((7,) * d, dtype=np.float64)
            a[tuple(records[k]["coords"].T)] = 1.0
            Fs[k] = sfft.fftn(a, workers=-1)
        progress(f"scope A d={d}: building frequency index grids")
        K = np.indices((7,) * d, dtype=np.int16)
        Kpos = K.copy()
        Kneg = ((-K.copy()) % 7).astype(np.int16)
        del K
        perms = dihedral_perms(d)
        g_list = []
        for gs, gs_label in ((1, "dihedral"), (-1, "dihedral_x_global_negation")):
            for pdesc in perms:
                g_list.append({
                    "position_kind": pdesc["kind"],
                    "position_r": pdesc["r"],
                    "perm": pdesc["perm"],
                    "global_sign": gs,
                    "signs": [gs] * d,
                    "group_class": gs_label,
                })
        assert len(g_list) == 4 * d
        for a, b in combinations(keys, 2):
            recA, recB = records[a], records[b]
            Ac, Bc = recA["coords"], recB["coords"]
            MA, MB = len(Ac), len(Bc)
            memA, memB = recA["mem"], recB["mem"]
            weights = recA["weights"]
            progress(f"scope A d={d}: pair {a} vs {b} ({len(g_list)} transforms x {N} shifts)")
            entries = []
            best = -1
            best_entries = []
            containments = []
            id_stats = None
            for gi, gdesc in enumerate(g_list):
                res, ci, _gA = corr_one_transform(
                    Fs[a], Fs[b], Kpos, Kneg, gdesc["perm"], gdesc["signs"],
                    Ac, Bc, memA, memB, d, weights)
                if gi == 0:
                    id_stats = identity_translation_stats(ci, Ac, Bc, memB, d, weights)
                    id_stats["fft_round_max_abs_err"] = res["fft_round_max_abs_err"]
                    id_stats["fft_imag_max_abs"] = res["fft_imag_max_abs"]
                mx = res["max_overlap"]
                cont_dir = None
                if mx == min(MA, MB):
                    if MA == MB:
                        cont_dir = "equal_size_bijection_A_to_B"
                    elif MA < MB:
                        cont_dir = "transform_of_A_contained_in_B"
                    else:
                        cont_dir = "B_contained_in_transform_of_A"
                    containments.append({
                        "g_index": gi,
                        "position_kind": gdesc["position_kind"],
                        "position_r": gdesc["position_r"],
                        "perm": gdesc["perm"],
                        "global_sign": gdesc["global_sign"],
                        "shift_t": res["example_argmax_shift"],
                        "max_overlap": mx,
                    })
                entry = {
                    "g_index": gi,
                    "group_class": gdesc["group_class"],
                    "position_kind": gdesc["position_kind"],
                    "position_r": gdesc["position_r"],
                    "perm": gdesc["perm"],
                    "global_sign": gdesc["global_sign"],
                    "max_overlap": mx,
                    "num_argmax_shifts": res["num_argmax_shifts"],
                    "example_argmax_shift": res["example_argmax_shift"],
                    "raw_shift0_overlap": res["raw_shift0_overlap"],
                    "containment": cont_dir is not None,
                    "containment_direction": cont_dir,
                    "fft_round_max_abs_err": res["fft_round_max_abs_err"],
                    "direct_max_verified": True,
                }
                entries.append(entry)
                if mx > best:
                    best = mx
                    best_entries = [entry]
                elif mx == best and len(best_entries) < 12:
                    best_entries.append(entry)
                if gi == 0:
                    progress(f"    identity translations: max overlap {mx} at shift "
                             f"{res['example_argmax_shift']} "
                             f"({res['num_argmax_shifts']} shifts attain it)")
            dih_only = [e for e in entries if e["group_class"] == "dihedral"]
            neg_only = [e for e in entries if e["group_class"] == "dihedral_x_global_negation"]
            max_dih = max(e["max_overlap"] for e in dih_only)
            max_neg = max(e["max_overlap"] for e in neg_only)
            raw_max = max(e["raw_shift0_overlap"] for e in entries)
            raw_best = [e for e in entries if e["raw_shift0_overlap"] == raw_max]
            out_pairs[f"{a}__vs__{b}"] = {
                "dimension": d,
                "pair": [a, b],
                "sizes": {"A": MA, "B": MB},
                "identity_translation": id_stats,
                "by_g": entries,
                "full_correlation_scope_A": {
                    "group": "D_d x {+1,-1} (4d elements)",
                    "group_order": len(g_list),
                    "translations_per_transform": N,
                    "total_g_t_pairs_examined": len(g_list) * N,
                    "max_overlap_over_group_and_all_translations": best,
                    "num_g_entries_attaining_global_max": len(best_entries),
                    "best_entries": best_entries,
                    "containment_found": len(containments) > 0,
                    "containments": containments,
                    "coordinate_dihedral_only_max_overlap": max_dih,
                    "global_negated_dihedral_max_overlap": max_neg,
                    "raw_shift0_max_overlap_over_g": raw_max,
                    "raw_shift0_best_entries": raw_best,
                    "all_direct_max_verifications_passed": True,
                },
            }
            del entries, best_entries, containments, id_stats
        del Kpos, Kneg, Fs
        progress(f"scope A d={d} done")
    summary["pairs"] = out_pairs
    return summary


def compute_scope_B(records: dict) -> dict:
    """Exhaustive anchored containment tests for the full signed dihedral group
    ((Z_2)^d semidirect D_d, order 2^d * 2d) and all translations, separately
    per ordered (smaller-into-larger) direction."""
    res = {}
    for d in (7, 8):
        keys = [k for k in records if records[k]["d"] == d]
        if len(keys) < 2:
            continue
        perms = dihedral_perms(d)
        sign_arrays = [np.array(sv, dtype=np.int16)
                       for sv in product((1, -1), repeat=d)]
        group_order = len(perms) * len(sign_arrays)
        for a, b in combinations(keys, 2):
            recA, recB = records[a], records[b]
            if len(recA["coords"]) <= len(recB["coords"]):
                small_key, large_key = a, b
            else:
                small_key, large_key = b, a
            recS, recL = records[small_key], records[large_key]
            Sc, Lc = recS["coords"], recL["coords"]
            weights = recS["weights"]
            Ms, Ml = len(Sc), len(Lc)
            assert Ms <= Ml
            progress(f"scope B d={d}: signed-dihedral anchored containment "
                     f"{small_key} -> {large_key} (order {group_order})")
            found = False
            witness = None
            transforms_tested = 0
            for pdesc in perms:
                Xp = Sc[:, pdesc["perm"]]
                for signs in sign_arrays:
                    Y = (Xp * signs) % 7 if np.any(signs < 0) else Xp
                    transforms_tested += 1
                    ok, t, ncand = anchored_contains(Y, Lc, recL["mem"], d, weights)
                    if ok:
                        found = True
                        witness = {
                            "g_position_kind": pdesc["kind"],
                            "g_position_r": pdesc["r"],
                            "g_perm": list(pdesc["perm"]),
                            "g_signs": [int(x) for x in signs],
                            "shift_t": list(t),
                            "num_anchored_candidates": ncand,
                        }
                        break
                if found:
                    break
            res[f"{a}__vs__{b}"] = {
                "dimension": d,
                "tested_direction": f"transform_of_smaller_{small_key}_contained_in_larger_{large_key}",
                "small": small_key,
                "large": large_key,
                "group": "(Z_2)^d semidirect D_d (coordinate shifts, reversals, arbitrary "
                         "per-coordinate value negations)",
                "group_order": group_order,
                "transforms_tested_before_stop": transforms_tested,
                "exhaustive_over_group": transforms_tested == group_order,
                "candidates_per_transform": Ml,
                "description": "for each g, all t = j - g(S)[0] for j in L are "
                               "enumerated (|L| distinct candidates), vectorized exact "
                               "membership test",
                "containment_found": found,
                "witness": witness,
            }
            progress(f"    containment_found={found} after {transforms_tested} transforms")
    return res


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------

def main() -> None:
    progress("parse + exact zero-conflict verification")
    records = {}
    verification = {}
    for key, fname, d, provenance in RECORD_FILES:
        path = DATA_DIR / fname
        parsed = parse_record(path, d)
        coords_list = parsed["unique_coords"]
        v = exact_zero_conflict_verify(coords_list, d)
        M = len(coords_list)
        N = 7 ** d
        passed = (parsed["bad_arity_count"] == 0 and parsed["non_integer_count"] == 0
                  and parsed["out_of_range_count"] == 0
                  and parsed["duplicate_count"] == 0
                  and v["conflicting_pairs"] == 0 and M > 0)
        rec = {
            "key": key,
            "d": d,
            "provenance": provenance,
            "coords": np.array(coords_list, dtype=np.int16),
            "weights": base_weights(d),
            "set": set(coords_list),
        }
        rec["mem"] = np.zeros(N, dtype=np.uint8)
        rec["mem"][encode_coords(rec["coords"], rec["weights"])] = 1
        assert int(rec["mem"].sum()) == M
        records[key] = rec
        verification[key] = {
            "file": f"witnesses/{fname}",
            "sha256": parsed["sha256"],
            "d": d,
            "space_size_7^d": N,
            "provenance": provenance,
            "n_coordinate_lines": parsed["n_coordinate_lines"],
            "n_comment_lines": parsed["n_comment_lines"],
            "n_blank_lines": parsed["n_blank_lines"],
            "bad_arity_count": parsed["bad_arity_count"],
            "non_integer_count": parsed["non_integer_count"],
            "out_of_range_count": parsed["out_of_range_count"],
            "duplicate_count": parsed["duplicate_count"],
            "parsed_coordinate_count": parsed["n_coordinate_lines"],
            "unique_coordinate_count": M,
            "M": M,
            "conflicting_pair_count": v["conflicting_pairs"],
            "conflicting_ordered_pair_count": v["conflicting_ordered_pairs"],
            "max_conflict_degree": v["max_conflict_degree"],
            "conflict_degree_histogram": v["conflict_degree_histogram"],
            "first_conflicts": v["first_conflicts"],
            "rate_M_pow_1_over_d": M ** (1.0 / d),
            "log2_rate": math.log2(M) / d,
            "pass_zero_conflict": bool(passed),
        }
        progress(f"  {key}: M={M} sha256={parsed['sha256'][:16]}... "
                 f"conflicting_pairs={v['conflicting_pairs']} pass={passed}")

    # ---------------- (a) intersections + (c) unions/cross conflicts ----------------
    progress("same-dimension intersections and exact cross-conflict counts")
    same_d = []
    unions = []
    new_witnesses = []
    for d in (6, 7, 8):
        keys = [k for k in records if records[k]["d"] == d]
        N = 7 ** d
        for a, b in combinations(keys, 2):
            A, B = records[a], records[b]
            sa, sb = A["set"], B["set"]
            inter = sa & sb
            uni = sa | sb
            MA, MB = len(sa), len(sb)
            exp_random = MA * MB / N
            same_d.append({
                "dimension": d,
                "pair": [a, b],
                "size_A": MA,
                "size_B": MB,
                "intersection_size": len(inter),
                "union_size": len(uni),
                "jaccard_intersection_over_union": len(inter) / len(uni),
                "containment_A_subset_B": sa <= sb,
                "containment_B_subset_A": sb <= sa,
                "fraction_of_A_in_B": len(inter) / MA,
                "fraction_of_B_in_A": len(inter) / MB,
                "symmetric_difference_size": len(sa ^ sb),
                "expected_random_intersection_MA_MB_over_7d": exp_random,
                "observed_over_expected_random": len(inter) / exp_random,
                "common_vertices_sample_first_10_lex": [list(x) for x in sorted(inter)[:10]],
            })
            progress(f"  intersection {a} & {b}: {len(inter)}; union {len(uni)}")
            cc = cross_conflict_stats(sorted(sa), sorted(sb), d)
            union_independent = (cc["cross_conflict_pairs"] == 0)
            new_record = False
            new_file = None
            new_verif = None
            if union_independent:
                max_existing = max(len(records[k]["set"]) for k in keys)
                if len(uni) > max_existing:
                    new_record = True
                    new_file = HERE / f"new_witness_d{d}_M{len(uni)}.txt"
                    lines = [f"# p4-w08 verified new record d={d} M={len(uni)} "
                             f"= union of {a} and {b}; zero cross-conflicts"]
                    lines += [" ".join(str(int(x)) for x in v) for v in sorted(uni)]
                    new_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
                    p2 = parse_record(new_file, d)
                    v2 = exact_zero_conflict_verify(p2["unique_coords"], d)
                    new_verif = {
                        "file": new_file.name,
                        "M": len(p2["unique_coords"]),
                        "conflicting_pair_count": v2["conflicting_pairs"],
                        "pass_zero_conflict": (len(p2["unique_coords"]) == len(uni)
                                               and v2["conflicting_pairs"] == 0),
                    }
                    assert new_verif["pass_zero_conflict"]
                    new_witnesses.append(new_verif)
            unions.append({
                "dimension": d,
                "pair": [a, b],
                "size_A": MA,
                "size_B": MB,
                "intersection_size": len(inter),
                "union_size": len(uni),
                "union_independent": bool(union_independent),
                "union_is_larger_than_every_input_record": bool(union_independent and new_record),
                "new_record_saved": new_file.name if new_file else None,
                "new_record_verification": new_verif,
                "cross_conflict_pairs": cc["cross_conflict_pairs"],
                "from_A_to_B": cc["from_A_to_B"],
                "from_B_to_A": cc["from_B_to_A"],
                "note": "union is independent iff cross_conflict_pairs == 0 "
                        "(internal conflicts of A and B are zero, verified above)",
            })
            progress(f"  union {a} | {b}: cross_conflict_pairs={cc['cross_conflict_pairs']} "
                     f"independent={union_independent}")

    # ---------------- (d) symmetries ----------------
    progress("computing exact stabilizers for all records")
    symmetry = compute_symmetries(records)

    # ---------------- (b) alignment ----------------
    progress("alignment: FFT self-test")
    fft_selftest()
    align_pairs = {}
    scope_A = compute_scope_A(records, align_pairs)
    scope_B = compute_scope_B(records)

    # ---------------- conclusions ----------------
    key_pairs = {}
    for e in same_d:
        a, b = e["pair"]
        key_pairs[f"{a}__vs__{b}"] = {
            "raw_intersection": e["intersection_size"],
            "raw_union": e["union_size"],
            "raw_jaccard": e["jaccard_intersection_over_union"],
            "containment_raw": e["containment_A_subset_B"] or e["containment_B_subset_A"],
        }
    for pk, pe in align_pairs.items():
        key_pairs[pk]["full_correlation_max_overlap"] = pe["full_correlation_scope_A"][
            "max_overlap_over_group_and_all_translations"]
        key_pairs[pk]["containment_under_scope_A"] = pe["full_correlation_scope_A"][
            "containment_found"]
        key_pairs[pk]["identity_translation_max_overlap"] = pe["identity_translation"][
            "max_overlap"]
    for pk, be in scope_B.items():
        key_pairs[pk]["containment_under_full_signed_dihedral_anchored"] = be[
            "containment_found"]

    result = {
        "agent": "p4-w08",
        "pod": "pod4_witness",
        "subteam": "nesting_overlap_symmetry",
        "status": "computer-assisted (exact arithmetic)",
        "schema": "p4-w08-output-v1",
        "definitions": {
            "independence": "u,v in I distinct are non-conflicting iff some coordinate "
                            "has (u_j - v_j) mod 7 in {2,3,4,5}; equivalently NOT all "
                            "coordinate differences lie in {6,0,1}.",
            "jaccard": "|A cap B| / |A cup B|",
            "containment": "set containment of raw coordinate sets; transform containment "
                           "is reported separately under alignment.",
            "cross_conflict_pairs": "number of unordered pairs {u,v}, u in A, v in B, "
                                    "u != v, all coordinate differences in {6,0,1}; "
                                    "equal to the ordered count A->B (and B->A).",
            "scope_A_group": "D_d (coordinate cyclic shifts and reversals, order 2d) "
                             "x global value negation x -> -x (order 2); total 4d. "
                             "Combined with all translations t in Z_7^d.",
            "scope_B_group": "(Z_2)^d semidirect D_d: x_j -> s_j x_{perm[j]} mod 7 "
                             "with s_j in {+1,-1}; order 2^d * 2d. Combined with all "
                             "translations. Scope B tested containment only (anchored "
                             "exhaustive search), not full overlap tables.",
            "translation_stabilizer": "|{t in Z_7^d : I + t = I}|",
            "dihedral_position_stabilizer": "|{g in D_d : g(I)=I}| (coordinate rotations "
                                            "and reversals, no value sign change)",
            "signed_dihedral_stabilizer": "|{g in (Z_2)^d semidirect D_d : g(I)=I}|",
        },
        "verification": verification,
        "same_d_intersections": same_d,
        "union_independence": unions,
        "alignment": {
            "scope_A_full_translation_correlations": scope_A,
            "scope_B_signed_dihedral_anchored_containment": scope_B,
        },
        "symmetry": symmetry,
        "pairwise_summary": key_pairs,
        "new_witnesses": new_witnesses,
        "status_notes": [
            "All set sizes, intersections, Jaccard numerators/denominators, cross-conflict "
            "counts, stabilizer sizes and containment verdicts are exact integer results.",
            "Full 7^d translation overlap maxima use scipy.fft double-precision inverse "
            "transforms; every inverse array was verified to be within 1e-4 of an integer "
            "array with exact integer sum |A||B|, and every reported maximum was re-checked "
            "by direct integer membership lookup.",
            "No sampling was used in scope A or scope B; scope B containment enumeration is "
            "exhaustive over all transformations and their anchored candidate translations.",
        ],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
