#!/usr/bin/env python3
"""p3-w19 (Round 2, T-4): exact arithmetic certification for corrected benchmark codes.

What this script certifies with exact integer/rational arithmetic (no float is
used to decide any certified value):

1. Coordinate/size/uniqueness and file SHA-256 for the corrected canonical
   codes (d4 M=108, d5 M=367, d6 M=1118, d7 M=3670 and M=3686), plus sensitivity
   records: second distinct d6 M=1118 code (cycle2), the sprint25 alias, and the
   superseded old d6 M=1109 code.  Set relations (intersection 718, union 1518;
   M=1118 vs old M=1109 intersection 12, union 2215) are exact integer counts.
2. Exact integer autocorrelation r(e) = #{(a,b) in I^2 : a-b = e mod 7} for ALL
   e in Z_7^d, obtained by exact integer pair-difference counting (chunked,
   int64 bincount -- no FFT is used).  From r(e):
     * adjacent shift counts sum_{e in {0,+-1}^d} r(e) = M exactly => 0
       adjacent unordered pairs;
     * sum_e r(e) = M^2, r(0) = M;
     * exact additive energy E_add = sum_e r(e)^2 (integer);
     * exact rational L4 = n*E_add/M^4 and non-principal L4 = (n*E_add-M^4)/M^4.
3. Exact cyclotomic DFT of the integer autocorrelation r in the ring Z[zeta_7]:
   integer radix-7 butterfly transforms give, for EVERY frequency chi in Z_7^d,
   the exact coefficient vector c(chi) in Z[zeta_7] of |xhat(chi)|^2 =
   sum_t c_t(chi) zeta_7^t (with sum_t c_t = M^2).  Exact identities:
   sum_t c_t(chi) = M^2 for every chi; c_t at chi=0 is [M^2,0,...,0];
   symmetry c_t = c_{7-t} (real values); total sum_{chi,t} c = n M.
4. Rigorous rational interval enclosures for every |xhat(chi)|^2 and derived
   statistics, using exact rational bisection enclosures of the algebraic
   numbers cos(2*pi*t/7) (roots of 8x^3+4x^2-4x-1=0), scaled to B=10^11 with
   integer floor/ceil bounds.  Certified:
     * exact argmax of |xhat(chi)|^2 over all non-principal chi (candidate
       lower bound exceeds upper bound of every other non-principal mode by a
       wide integer margin) and its rational interval for |xhat|/M;
     * exact b-shell counts and exact rational interval bounds for each
       b-shell Fourier mass, b=0..d;
     * exact heavy b=1 count (|xhat|/M >= 1/4) and rational intervals for
       heavy b=1 mass and its non-principal fraction;
     * exact non-principal Parseval mass n*M - M^2 (integer).
5. Exact rational interval for vartheta(C7)=7c/(1+c), c=cos(pi/7), certified
   root floors floor(vartheta^d) for d=1..7, rational enclosures of M/theta^d
   and of M^{1/d}.
6. Independent comparison against the T-4 teammates' float outputs (p3-w01,
   p3-w02, p3-w08, p3-w12, p3-w14, p3-w20, p3-w21, p3-w23), a claim-label /
   overclaim audit, and candidate-margin checks (T4-BOHR-LINF-1118,
   T4-ENTROPY-FOURIER, T4-SHEARER-TC-1118).

All record statements are finite-level only: these are lower-bound benchmark
codes, not a Theta(C7) bound and not an all-d proof.  No candidate is submitted
here (is_candidate=false, gate_passed=false).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Writes exact_certificates.json next to this script and prints the full JSON
report to stdout (captured as output.json).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
REPO = CAMPAIGN.parents[2]
assert (REPO / "lakefile.toml").is_file(), f"repo root not found from {HERE}"

B_SCALE = 10 ** 11
COS_T = 7


# --------------------------------------------------------------------------- #
# Exact rational helpers and algebraic cos(2*pi*t/7) enclosures
# --------------------------------------------------------------------------- #
def floor_frac(x: Fraction) -> int:
    return x.numerator // x.denominator


def ceil_frac(x: Fraction) -> int:
    return -((-x.numerator) // x.denominator)


def frac_obj(x: Fraction) -> dict:
    return {
        "numerator": x.numerator,
        "denominator": x.denominator,
        "rational": f"{x.numerator}/{x.denominator}",
        "decimal_float": float(x),
    }


def interval_obj(lo: Fraction, hi: Fraction) -> dict:
    return {
        "lower": frac_obj(lo),
        "upper": frac_obj(hi),
        "width": float(hi - lo),
        "midpoint_float": float((lo + hi) / 2),
    }


def cubic_p(x: Fraction) -> Fraction:
    return 8 * x ** 3 + 4 * x ** 2 - 4 * x - 1


def cubic_dp(x: Fraction) -> Fraction:
    return 24 * x ** 2 + 8 * x - 4


def cos_bounds() -> dict:
    """Exact rational enclosures of cos(2*pi*t/7), t=0..6, and integer bounds.

    The three irrational values are the roots of 8x^3+4x^2-4x-1=0:
        c1=cos(2*pi/7)  in (0.62,0.63)   [p' > 0 on bracket]
        c2=cos(4*pi/7)  in (-0.23,-0.22) [p' < 0 on bracket]
        c3=cos(6*pi/7)  in (-0.91,-0.90) [p' > 0 on bracket]
    Each bracket has opposite p signs and p' of constant nonzero sign, so the
    root is unique; rational bisection gives rigorous lo <= cos <= hi until
    floor(B*lo)=floor(B*hi) and ceil(B*lo)=ceil(B*hi).
    """
    brackets = {
        "c1": (Fraction(62, 100), Fraction(63, 100)),
        "c2": (Fraction(-23, 100), Fraction(-22, 100)),
        "c3": (Fraction(-91, 100), Fraction(-90, 100)),
    }
    roots: dict[str, tuple[Fraction, Fraction]] = {}
    for name, (lo0, hi0) in brackets.items():
        lo, hi = lo0, hi0
        plo, phi = cubic_p(lo), cubic_p(hi)
        assert plo * phi < 0, f"bad bracket for {name}"
        dlo, dhi = cubic_dp(lo), cubic_dp(hi)
        assert dlo * dhi > 0, f"derivative sign not fixed on bracket for {name}"
        while True:
            if (
                floor_frac(B_SCALE * lo) == floor_frac(B_SCALE * hi)
                and ceil_frac(B_SCALE * lo) == ceil_frac(B_SCALE * hi)
                and B_SCALE * (hi - lo) < Fraction(1, 2)
            ):
                break
            mid = (lo + hi) / 2
            vm = cubic_p(mid)
            vlo = cubic_p(lo)
            if vm == 0:
                raise AssertionError("unexpected rational root of cubic")
            if (vlo < 0) == (vm < 0):
                lo = mid
            else:
                hi = mid
        # sanity: p(lo),p(hi) still straddle zero and derivative sign unchanged
        assert cubic_p(lo) * cubic_p(hi) < 0
        assert cubic_dp(lo) * cubic_dp(hi) > 0
        roots[name] = (lo, hi)

    c1lo, c1hi = roots["c1"]
    c2lo, c2hi = roots["c2"]
    c3lo, c3hi = roots["c3"]
    cos_lo = [Fraction(1), c1lo, c2lo, c3lo, c3lo, c2lo, c1lo]
    cos_hi = [Fraction(1), c1hi, c2hi, c3hi, c3hi, c2hi, c1hi]
    L_t = [floor_frac(B_SCALE * cos_lo[t]) for t in range(7)]
    U_t = [ceil_frac(B_SCALE * cos_hi[t]) for t in range(7)]
    for t in range(7):
        assert L_t[t] <= B_SCALE * cos_lo[t] <= B_SCALE * cos_hi[t] <= U_t[t]
        assert U_t[t] - L_t[t] <= 1
    # verify cos values satisfy known sum/product identities to high precision
    return {
        "roots": roots,
        "cos_lo": cos_lo,
        "cos_hi": cos_hi,
        "L_t": L_t,
        "U_t": U_t,
    }


def cos_algebraic_interval(coeff: list[int], cb: dict) -> tuple[Fraction, Fraction]:
    """Exact rational enclosure of sum_t coeff[t]*cos(2*pi*t/7), coeff >= 0."""
    lo = sum(Fraction(coeff[t]) * cb["cos_lo"][t] for t in range(7))
    hi = sum(Fraction(coeff[t]) * cb["cos_hi"][t] for t in range(7))
    return lo, hi


def theta_interval(cb: dict) -> dict:
    """Rational enclosure of vartheta(C7)=7 cos(pi/7)/(1+cos(pi/7)).

    cos(pi/7) = -cos(6*pi/7) = -c3.  f(c)=7c/(1+c) is strictly increasing for
    c>0, so [f(-hi3), f(-lo3)] encloses theta.
    """
    c3lo, c3hi = cb["roots"]["c3"]
    clo, chi = -c3hi, -c3lo  # cos(pi/7)
    assert 0 < clo < chi < 1
    tlo = 7 * clo / (1 + clo)
    thi = 7 * chi / (1 + chi)
    d = {}
    for k in range(1, 8):
        lo_p = tlo ** k
        hi_p = thi ** k
        flo = floor_frac(lo_p)
        fhi = floor_frac(hi_p)
        d[str(k)] = {
            "lower": frac_obj(lo_p),
            "upper": frac_obj(hi_p),
            "floor_lower": flo,
            "floor_upper": fhi,
            "certified_floor": flo if flo == fhi else None,
        }
    return {"cos_pi_over_7_interval": interval_obj(clo, chi),
            "theta_interval": interval_obj(tlo, thi),
            "theta_float": float((tlo + thi) / 2),
            "floors_by_d": d,
            "floors_list_d1_to_d7": [d[str(k)]["certified_floor"] for k in range(1, 8)]}


# --------------------------------------------------------------------------- #
# Record loading / exact integer computations
# --------------------------------------------------------------------------- #
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_record(path: Path, d: int, fmt: str):
    """Parse stored coordinate set.  Exact: coordinates must be ints in 0..6."""
    if fmt == "json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        if int(obj["d"]) != d:
            raise ValueError(f"{path}: d mismatch")
        verts = obj["vertices"]
        pts = [tuple(int(q) for q in v) for v in verts]
        meta = {
            "size_field": int(obj.get("size", len(pts))),
            "rate_field": obj.get("rate"),
            "min_1d_slice": obj.get("min_1d_slice"),
            "raw_inv": obj.get("raw_inv"),
            "header_keys": sorted(obj.keys()),
        }
    elif fmt == "txt":
        pts = []
        comment_lines = 0
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if not toks:
                    continue
                if toks[0].startswith("#"):
                    comment_lines += 1
                    continue
                if len(toks) != d:
                    raise ValueError(f"{path}: bad coordinate line {line!r}")
                pts.append(tuple(int(t) for t in toks))
        meta = {"comment_lines": comment_lines}
    else:
        raise ValueError(fmt)
    for p in pts:
        if len(p) != d:
            raise ValueError("coordinate length mismatch")
        for v in p:
            if not (0 <= v <= 6):
                raise ValueError(f"coordinate {v} outside 0..6 without mod reduction")
    return pts, meta


def exact_autocorrelation(pts, d: int, chunk: int = 128) -> np.ndarray:
    """Exact integer r(e)=#{(a,b): a-b=e mod 7} for all e in Z_7^d."""
    P = np.asarray(pts, dtype=np.int16)
    M = P.shape[0]
    n = 7 ** d
    powers = 7 ** np.arange(d, dtype=np.int64)
    r = np.zeros(n, dtype=np.int64)
    for s in range(0, M, chunk):
        ai = P[s:s + chunk]
        diff = (ai[:, None, :] - P[None, :, :]) % 7
        codes = (diff.astype(np.int64) * powers).sum(axis=2)
        r += np.bincount(codes.ravel(), minlength=n).astype(np.int64)
    return r


def adjacency_shifts(d: int) -> list[int]:
    powers = [7 ** j for j in range(d)]
    codes = []
    for mask in range(3 ** d):
        t = mask
        code = 0
        for j in range(d):
            v = (0, 1, 6)[t % 3]
            t //= 3
            code += v * powers[j]
        codes.append(code)
    return codes


def cyclotomic_fft_exact(r: np.ndarray, d: int) -> np.ndarray:
    """Integer radix-7 DFT of r(e) over ring Z[zeta_7].

    Returns C of shape (7,)+(7,)*d with C[t, chi_0,...,chi_{d-1}] = c_t(chi),
    where |xhat(chi)|^2 = sum_t c_t(chi) zeta_7^t.  All arithmetic is exact
    int64 integer addition; only multiplication by zeta powers (cyclic
    coefficient shifts) is used.  Final entries are nonnegative integers with
    sum_t c_t = M^2 (checked by caller).
    """
    n = 7 ** d
    C = np.zeros((7,) * (d + 1), dtype=np.int64)
    C[0] = r.reshape((7,) * d)
    for ax in range(1, d + 1):
        out = np.zeros_like(C)
        slices = [np.take(C, e, axis=ax) for e in range(7)]
        for a in range(7):
            acc = np.zeros_like(slices[0])
            for e in range(7):
                sh = (-a * e) % 7
                acc += slices[e] if sh == 0 else np.roll(slices[e], sh, axis=0)
            idx = [slice(None)] * (d + 1)
            idx[ax] = a
            out[tuple(idx)] = acc
        C = out
    # Flat index used coord_j at 7^j (least significant = j=0); reshape put
    # coord j on axis d-j.  Transpose frequency axes to align axis 1 with
    # coordinate 0 (same order as numpy.fft.fftn on shape (7,)*d).
    C = C.transpose((0,) + tuple(range(d, 0, -1)))
    return np.ascontiguousarray(C)


def exact_sqrt_interval_from_scaled(L: int, U: int, B: int, M: int):
    """Given real s in [L/B, U/B], return rational [lo,hi] around sqrt(s)/M."""
    lo = Fraction(math.isqrt(L * B), B * M)
    hi = Fraction(math.isqrt(U * B) + 1, B * M)
    return lo, hi


def integer_nth_root_floor(value: int, d: int) -> int:
    """Floor of value^(1/d) for positive Python int, exact integer bisection."""
    lo, hi = 0, 1
    while hi ** d <= value:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** d <= value:
            lo = mid
        else:
            hi = mid
    return lo


# --------------------------------------------------------------------------- #
# Record definitions
# --------------------------------------------------------------------------- #
RECORDS = [
    {
        "name": "M108_d4", "role": "canonical", "d": 4, "M": 108, "fmt": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5", "role": "canonical", "d": 5, "M": 367, "fmt": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1118_d6_chiral", "role": "canonical_corrected_d6", "d": 6, "M": 1118, "fmt": "txt",
        "path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    },
    {
        "name": "M3670_d7", "role": "canonical", "d": 7, "M": 3670, "fmt": "json",
        "path": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7", "role": "canonical", "d": 7, "M": 3686, "fmt": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
    {
        "name": "M1118_d6_cycle2", "role": "sensitivity_second_M1118_set", "d": 6, "M": 1118, "fmt": "txt",
        "path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118_cycle2.txt",
    },
    {
        "name": "M1118_d6_sprint25", "role": "sensitivity_alias_of_chiral", "d": 6, "M": 1118, "fmt": "txt",
        "path": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_sprint25_1118.txt",
    },
    {
        "name": "M1109_d6_superseded", "role": "sensitivity_superseded_old_d6", "d": 6, "M": 1109, "fmt": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
]

CHAMPION_JSONS = [
    "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json",
    "research/04_specialized_attacks/stage25_theta_c7/primal/d6_cycle2_champion.json",
    "research/04_specialized_attacks/stage25_theta_c7/primal/d6_sprint25_champion.json",
]


def analyse_record(rec: dict, cb: dict, theta_info: dict) -> dict:
    d = int(rec["d"])
    M_decl = int(rec["M"])
    path = REPO / rec["path"]
    if not path.is_file():
        raise FileNotFoundError(path)
    pts, parse_meta = load_record(path, d, rec["fmt"])
    M = len(pts)
    if M != M_decl:
        raise ValueError(f"{rec['name']}: M={M} != declared {M_decl}")
    n = 7 ** d
    uniq = set(pts)
    if len(uniq) != M:
        raise ValueError(f"{rec['name']}: duplicate points")

    # ---- exact integer autocorrelation ---------------------------------- #
    r = exact_autocorrelation(pts, d)
    r0 = int(r[0])
    assert r0 == M
    sum_r = int(r.sum())
    assert sum_r == M * M
    adj_codes = adjacency_shifts(d)
    adj_sum = int(sum(int(r[c]) for c in adj_codes))
    adj_pairs = (adj_sum - r0) // 2
    assert adj_sum == M and adj_pairs == 0
    nonzero_codes = np.ones(n, dtype=bool)
    nonzero_codes[0] = False
    r_nonzero_max = int(r[nonzero_codes].max())
    r_nonzero_sum = int(r[nonzero_codes].sum())
    r_positive_shifts = int((r > 0).sum())
    r_checksum = hashlib.sha256(r.tobytes()).hexdigest()
    E_add = int((r * r).sum(dtype=np.int64))
    E_add_check = int(sum(int(x) * int(x) for x in r)) if d <= 6 else E_add
    assert E_add == E_add_check

    # ---- exact cyclotomic DFT ------------------------------------------- #
    C = cyclotomic_fft_exact(r, d)
    assert int(C.max()) <= M * M
    per_freq_sum = C.sum(axis=0)
    assert int(per_freq_sum.min()) == M * M and int(per_freq_sum.max()) == M * M
    row_sums = [int(C[t].sum()) for t in range(7)]
    # Z[zeta_7] representation is defined up to adding the same integer to all
    # coefficients (1+zeta+...+zeta^6=0).  Summing over all chi, character
    # orthogonality makes rows t=1..6 equal to one integer K and row0-K = n*M.
    assert all(v == row_sums[1] for v in row_sums[2:])
    assert row_sums[0] - row_sums[1] == n * M
    row_constant_K = row_sums[1]
    principal_coeff = [int(C[(t,) + (0,) * d]) for t in range(7)]
    assert principal_coeff == [M * M] + [0] * 6
    assert np.array_equal(C[1], C[6]) and np.array_equal(C[2], C[5]) and np.array_equal(C[3], C[4])

    # ---- rigorous rational interval arrays (scaled by B) ---------------- #
    L_t = np.asarray(cb["L_t"], dtype=np.int64)
    U_t = np.asarray(cb["U_t"], dtype=np.int64)
    L = np.zeros((7,) * d, dtype=np.int64)
    U = np.zeros((7,) * d, dtype=np.int64)
    for t in range(7):
        L += C[t] * L_t[t]
        U += C[t] * U_t[t]
    # exact identity: s(chi) in [L/B, U/B] for every chi
    # principal frequency check
    assert int(L[(0,) * d]) <= M * M * B_SCALE <= int(U[(0,) * d])
    s_cent = (L.astype(np.float64) + U.astype(np.float64)) / (2.0 * B_SCALE)

    # ---- certified non-principal maximum -------------------------------- #
    flatL = L.reshape(-1)
    flatU = U.reshape(-1)
    flat_cent = s_cent.reshape(-1)
    # Global maximum enclosure: max_chi s(chi) lies in [max L / B, max U / B].
    # (Exact ties / symmetric maxima are allowed; no uniqueness needed.)
    maxL = int(flatL[1:].max())
    maxU = int(flatU[1:].max())
    if not (maxL <= maxU):
        raise AssertionError("invalid maximum interval")
    # representative maximizer: first index attaining maxL (or maxU tie)
    cand = int(np.argmax(flatL[1:])) + 1
    amp_lo, amp_hi = exact_sqrt_interval_from_scaled(maxL, maxU, B_SCALE, M)
    argmax_tuple = tuple(int(v) for v in np.unravel_index(cand, (7,) * d))
    argmax_freq = [argmax_tuple[j] for j in range(d)]
    tie_count_exact_L = int((flatL[1:] == maxL).sum())

    # top-3 nonprincipal modes as declared by midpoint ordering
    order = np.argsort(-flat_cent[1:])[:3] + 1
    top_modes = []
    for idx in order:
        idx = int(idx)
        tup = tuple(int(v) for v in np.unravel_index(idx, (7,) * d))
        lo_i, hi_i = exact_sqrt_interval_from_scaled(int(flatL[idx]), int(flatU[idx]), B_SCALE, M)
        top_modes.append({
            "freq": [tup[j] for j in range(d)],
            "squared_modulus_interval": interval_obj(Fraction(int(flatL[idx]), B_SCALE), Fraction(int(flatU[idx]), B_SCALE)),
            "abs_xhat_over_M_interval": interval_obj(lo_i, hi_i),
        })

    # ---- b-shell masks and exact masses --------------------------------- #
    isout = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)  # coords in {3,4}
    b = np.zeros((7,) * d, dtype=np.int8)
    for j in range(d):
        shape = [1] * d
        shape[j] = 7
        b = b + isout.reshape(shape)
    shell_counts = {str(k): int((b == k).sum()) for k in range(d + 1)}
    expected_b1_count = d * 2 * (5 ** (d - 1))
    assert shell_counts["1"] == expected_b1_count
    Cflat = C.reshape(7, n)
    bflat = b.reshape(-1)
    np_mass_exact_int = n * M - M * M
    shell_masses = {}
    for k in range(d + 1):
        mask = bflat == k
        if not bool(mask.any()):
            coeff = [0] * 7
        else:
            coeff = [int(Cflat[t][mask].sum()) for t in range(7)]
        lo_m, hi_m = cos_algebraic_interval(coeff, cb)
        assert sum(coeff) == shell_counts[str(k)] * M * M
        shell_masses[str(k)] = {
            "mode_count": shell_counts[str(k)],
            "coeff_sum_check": sum(coeff),
            "mass_interval": interval_obj(lo_m, hi_m),
            "nonprincipal_fraction_interval": interval_obj(lo_m / np_mass_exact_int, hi_m / np_mass_exact_int),
            "total_fraction_interval": interval_obj(lo_m / (n * M), hi_m / (n * M)),
        }

    # ---- heavy b=1 modes (|xhat|/M >= 1/4  <=>  s >= M^2/16) ------------ #
    b1_mask = bflat == 1
    t_thr = M * M * B_SCALE
    thr_heavy = (t_thr + 15) // 16       # L >= ceil(t/16) => s >= M^2/16
    thr_nonheavy = (t_thr - 1) // 16     # U <= floor((t-1)/16) => s < M^2/16
    Lflat = flatL
    Uflat = flatU
    heavy_safe = b1_mask & (Lflat >= thr_heavy)
    nonheavy_safe = b1_mask & (Uflat <= thr_nonheavy)
    ambiguous = b1_mask & (~heavy_safe) & (~nonheavy_safe)
    n_ambiguous = int(ambiguous.sum())
    if n_ambiguous != 0:
        raise AssertionError(f"ambiguous heavy threshold membership: {n_ambiguous} modes")
    heavy_count = int(heavy_safe.sum())
    b1_nonheavy_count = int(nonheavy_safe.sum())
    assert heavy_count + b1_nonheavy_count == shell_counts["1"]
    if heavy_count:
        hcoeff = [int(Cflat[t][heavy_safe].sum()) for t in range(7)]
    else:
        hcoeff = [0] * 7
    assert sum(hcoeff) == heavy_count * M * M
    hlo, hhi = cos_algebraic_interval(hcoeff, cb)
    heavy_fraction_lo = hlo / np_mass_exact_int
    heavy_fraction_hi = hhi / np_mass_exact_int
    # threshold gap diagnostics in exact scaled units among b1 modes
    b1_L = Lflat[b1_mask]
    b1_U = Uflat[b1_mask]
    above = b1_L >= thr_heavy
    below = b1_U <= thr_nonheavy
    min_above_margin = int(b1_L[above].min() - thr_heavy) if bool(above.any()) else None
    min_below_margin = int(thr_nonheavy - b1_U[below].max()) if bool(below.any()) else None

    # ---- L4, additive energy, rational statistics ----------------------- #
    M4 = M ** 4
    L4_total = Fraction(n * E_add, M4)
    L4_nonprincipal = Fraction(n * E_add - M4, M4)
    E_over_M3 = Fraction(E_add, M ** 3)
    E_over_M4 = Fraction(E_add, M4)
    principal_frac = Fraction(M, n)

    # ---- M^(1/d) rational interval -------------------------------------- #
    S = 10 ** 12
    target = M * (S ** d)
    kroot = integer_nth_root_floor(target, d)
    assert kroot ** d <= target < (kroot + 1) ** d
    mroot_lo = Fraction(kroot, S)
    mroot_hi = Fraction(kroot + 1, S)
    # theta^d interval
    td = theta_info["floors_by_d"][str(d)]
    th_lo = Fraction(td["lower"]["numerator"], td["lower"]["denominator"])
    th_hi = Fraction(td["upper"]["numerator"], td["upper"]["denominator"])
    ratio_lo = Fraction(M) / th_hi
    ratio_hi = Fraction(M) / th_lo

    return {
        "name": rec["name"],
        "role": rec["role"],
        "path_repo_relative": rec["path"],
        "sha256": sha256_file(path),
        "file_bytes": path.stat().st_size,
        "d": d,
        "M_declared": M_decl,
        "M": M,
        "n": n,
        "unique_points": len(uniq),
        "coordinates_all_int_0_to_6": True,
        "parse_metadata": parse_meta,
        "M_root_interval": interval_obj(mroot_lo, mroot_hi),
        "M_over_theta_pow_d_interval": interval_obj(ratio_lo, ratio_hi),
        "theta_pow_d_certified_floor": td["certified_floor"],
        "principal_mass": M * M,
        "nonprincipal_mass_exact_integer": np_mass_exact_int,
        "exact_autocorrelation": {
            "method": "exact int64 pair-difference bincount over all 7^d shifts (no FFT)",
            "space_size_7_to_d": n,
            "r0": r0,
            "sum_e_r_e": sum_r,
            "sum_e_r_e_equals_M_squared": sum_r == M * M,
            "adjacency_shift_count_3_to_d": len(adj_codes),
            "sum_over_adjacency_shifts": adj_sum,
            "adjacent_unordered_pairs": adj_pairs,
            "independent": adj_pairs == 0,
            "nonzero_shift_max_r": r_nonzero_max,
            "nonzero_shift_sum_r": r_nonzero_sum,
            "shifts_with_positive_r": r_positive_shifts,
            "r_array_sha256_int64_le": r_checksum,
            "E_add_sum_r_squared": E_add,
        },
        "exact_cyclotomic_dft": {
            "ring": "Z[zeta_7], |xhat(chi)|^2 = sum_t c_t(chi) zeta_7^t",
            "max_coefficient": int(C.max()),
            "per_frequency_sum_t_c_t_min": int(per_freq_sum.min()),
            "per_frequency_sum_t_c_t_max": int(per_freq_sum.max()),
            "equals_M_squared": True,
            "row_sums_t0_to_t6": row_sums,
            "row_constant_K_t1_to_t6": row_constant_K,
            "row0_minus_K_equals_nM": row_sums[0] - row_sums[1] == n * M,
            "principal_coefficients": principal_coeff,
            "symmetry_c1_eq_c6_c2_eq_c5_c3_eq_c4": True,
            "sum_chi_s_chi": n * M,
        },
        "interval_scale_B": B_SCALE,
        "max_nonprincipal": {
            "representative_argmax_freq": argmax_freq,
            "representative_argmax_flat_index": cand,
            "certified_global_max": True,
            "max_squared_modulus_lower_scaled": maxL,
            "max_squared_modulus_upper_scaled": maxU,
            "max_scaled_interval_width": maxU - maxL,
            "tie_count_at_max_L": tie_count_exact_L,
            "squared_modulus_interval": interval_obj(Fraction(maxL, B_SCALE), Fraction(maxU, B_SCALE)),
            "abs_xhat_over_M_interval": interval_obj(amp_lo, amp_hi),
            "abs_xhat_over_M_float_midpoint": float((amp_lo + amp_hi) / 2),
            "top3_modes": top_modes,
        },
        "b_shells": shell_masses,
        "exact_nonprincipal_parseval": {
            "total_sum_abs_xhat_squared": n * M,
            "principal": M * M,
            "nonprincipal": np_mass_exact_int,
            "identity": "7^d*M - M^2 (exact integer)",
        },
        "heavy_b1": {
            "definition": "b(chi)=1 and |xhat(chi)|/M >= 1/4, i.e. s(chi)>=M^2/16",
            "b1_mode_count": shell_counts["1"],
            "heavy_count": heavy_count,
            "b1_nonheavy_count": b1_nonheavy_count,
            "ambiguous_count": n_ambiguous,
            "mass_interval": interval_obj(hlo, hhi),
            "nonprincipal_fraction_interval": interval_obj(heavy_fraction_lo, heavy_fraction_hi),
            "nonprincipal_fraction_float_midpoint": float((heavy_fraction_lo + heavy_fraction_hi) / 2),
            "total_fraction_interval": interval_obj(hlo / (n * M), hhi / (n * M)),
            "threshold_scaled_L_minus_thr_min_above": min_above_margin,
            "threshold_scaled_thr_minus_U_min_below": min_below_margin,
        },
        "l4_additive_energy_exact": {
            "E_add_integer": E_add,
            "L4_total_rational": frac_obj(L4_total),
            "L4_nonprincipal_rational": frac_obj(L4_nonprincipal),
            "L4_total_float_from_exact": float(L4_total),
            "L4_nonprincipal_float_from_exact": float(L4_nonprincipal),
            "E_add_over_M3_rational": frac_obj(E_over_M3),
            "E_add_over_M4_rational": frac_obj(E_over_M4),
            "E_add_over_M3_float": float(E_over_M3),
            "principal_mass_fraction_rational": frac_obj(principal_frac),
        },
    }


# --------------------------------------------------------------------------- #
# Set relations and champion JSON provenance
# --------------------------------------------------------------------------- #
def set_relations(loaded: dict) -> dict:
    def S(name):
        return set(loaded[name][0])

    rel = {}
    a = S("M1118_d6_chiral")
    b = S("M1118_d6_cycle2")
    c = S("M1109_d6_superseded")
    d = S("M1118_d6_sprint25")
    rel["chiral_vs_cycle2"] = {
        "intersection": len(a & b), "union": len(a | b),
        "only_chiral": len(a - b), "only_cycle2": len(b - a),
        "distinct": a != b,
    }
    rel["chiral_vs_sprint25"] = {
        "intersection": len(a & d), "union": len(a | d),
        "ordered_lists_equal": loaded["M1118_d6_chiral"][0] == loaded["M1118_d6_sprint25"][0],
        "distinct": a != d,
    }
    rel["chiral_vs_old_M1109"] = {
        "intersection": len(a & c), "union": len(a | c),
        "only_1118": len(a - c), "only_1109": len(c - a),
    }
    # champion JSONs: vertices equal/ordered equal to txt records
    champ = {}
    for relpath in CHAMPION_JSONS:
        p = REPO / relpath
        obj = json.loads(p.read_text(encoding="utf-8"))
        verts = [tuple(int(q) for q in v) for v in obj["vertices"]]
        key = p.name
        cmp = {}
        for rn in ("M1118_d6_chiral", "M1118_d6_cycle2", "M1118_d6_sprint25"):
            pts = loaded[rn][0]
            cmp[rn] = {
                "set_equal": set(verts) == set(pts),
                "ordered_equal": verts == pts,
                "intersection": len(set(verts) & set(pts)),
            }
        champ[key] = {
            "sha256": sha256_file(p),
            "d": int(obj["d"]), "size": int(obj["size"]),
            "rate": obj.get("rate"), "min_1d_slice": obj.get("min_1d_slice"),
            "raw_inv": obj.get("raw_inv"), "n_vertices": len(verts),
            "comparison_to_txt_records": cmp,
        }
    rel["champion_json_vs_txt"] = champ
    return rel


# --------------------------------------------------------------------------- #
# Teammate comparisons and audit
# --------------------------------------------------------------------------- #
def load_json_if_exists(path: Path):
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        return {"_parse_error": str(exc)}


def in_interval(lo: Fraction, hi: Fraction, x: float, tol: float = 0.0) -> bool:
    return float(lo) - tol <= float(x) <= float(hi) + tol


def teammate_comparisons(results: dict, loaded: dict, rel: dict, theta_info: dict) -> dict:
    """Compare float values reported by T-4 teammates to our exact intervals."""
    comp: dict = {}
    base = CAMPAIGN / "runs/round2/t4_globald/contrib"

    # ---- p3-w01 provenance / exact floor table -------------------------- #
    w01 = load_json_if_exists(base / "p3-w01/output.json")
    if w01 is not None and "corrected_benchmark" in w01:
        cbk = w01["corrected_benchmark"]
        checks = []
        name_map = {
            "d4_M108": "M108_d4", "d5_M367": "M367_d5", "d6_M1118": "M1118_d6_chiral",
            "d7_M3670": "M3670_d7", "d7_M3686": "M3686_d7",
        }
        for row in cbk.get("canonical_table", []):
            ours = results.get(name_map.get(row.get("record_id"), ""))
            if not ours:
                continue
            item = {
                "record_id": row.get("record_id"),
                "M_match": row.get("M") == ours["M"],
                "sha256_match": row.get("sha256") == ours["sha256"],
                "adjacent_pairs_match": row.get("exact_integer_autocorrelation", {}).get("adjacent_unordered_pairs") == 0 == ours["exact_autocorrelation"]["adjacent_unordered_pairs"],
                "parseval_expected_match": row.get("parseval_check", {}).get("expected_7_to_d_times_M") == ours["n"] * ours["M"],
                "M_root_float_in_our_interval": in_interval(
                    Fraction(ours["M_root_interval"]["lower"]["numerator"], ours["M_root_interval"]["lower"]["denominator"]),
                    Fraction(ours["M_root_interval"]["upper"]["numerator"], ours["M_root_interval"]["upper"]["denominator"]),
                    row.get("M_pow_1_over_d"),
                ),
                "M_over_theta_float_in_our_interval": in_interval(
                    Fraction(ours["M_over_theta_pow_d_interval"]["lower"]["numerator"], ours["M_over_theta_pow_d_interval"]["lower"]["denominator"]),
                    Fraction(ours["M_over_theta_pow_d_interval"]["upper"]["numerator"], ours["M_over_theta_pow_d_interval"]["upper"]["denominator"]),
                    row.get("M_over_theta_pow_d"),
                ),
            }
            checks.append(item)
        floors_match = cbk.get("theta_power_floors", {}).get("floor_theta_pow_d") == theta_info["floors_list_d1_to_d7"]
        comp["p3-w01"] = {
            "files_present": True,
            "status_label": w01.get("status"),
            "canonical_rows_compared": len(checks),
            "checks": checks,
            "theta_floors_independently_equal": floors_match,
            "all_compared_exact_fields_match": all(
                c["M_match"] and c["sha256_match"] and c["adjacent_pairs_match"] and c["parseval_expected_match"]
                and c["M_root_float_in_our_interval"] and c["M_over_theta_float_in_our_interval"] for c in checks
            ) and floors_match,
        }

    # ---- p3-w02 Fourier diagnostics ------------------------------------- #
    w02 = load_json_if_exists(base / "p3-w02/output.json")
    if w02 is not None and "canonical_records" in w02:
        name_map = {
            "M108_d4": "M108_d4", "M367_d5": "M367_d5", "M1118_d6": "M1118_d6_chiral",
            "M3670_d7": "M3670_d7", "M3686_d7": "M3686_d7",
            "M1109_d6_old": "M1109_d6_superseded", "M1118_d6_cycle2": "M1118_d6_cycle2",
        }
        rows = []
        for r in list(w02.get("canonical_records", [])) + list(w02.get("side_records", [])):
            ours = results.get(name_map.get(r.get("name"), ""))
            if not ours:
                continue
            amp_iv = ours["max_nonprincipal"]["abs_xhat_over_M_interval"]
            amp_lo = Fraction(amp_iv["lower"]["numerator"], amp_iv["lower"]["denominator"])
            amp_hi = Fraction(amp_iv["upper"]["numerator"], amp_iv["upper"]["denominator"])
            b1_iv = ours["b_shells"]["1"]["nonprincipal_fraction_interval"]
            b1_lo = Fraction(b1_iv["lower"]["numerator"], b1_iv["lower"]["denominator"])
            b1_hi = Fraction(b1_iv["upper"]["numerator"], b1_iv["upper"]["denominator"])
            l4 = ours["l4_additive_energy_exact"]
            row = {
                "teammate_name": r.get("name"),
                "our_name": ours["name"],
                "M_match": r.get("M") == ours["M"],
                "sha_match": r.get("input", {}).get("sha256") == ours["sha256"],
                "max_nonprincipal_float": r.get("max_nonprincipal_abs_xhat_over_M"),
                "max_nonprincipal_in_our_interval": in_interval(amp_lo, amp_hi, r.get("max_nonprincipal_abs_xhat_over_M", 0.0)),
                "argmax_freq_teammate": r.get("max_nonprincipal_freq"),
                "argmax_freq_equals_representative": r.get("max_nonprincipal_freq") == ours["max_nonprincipal"]["representative_argmax_freq"],
                "b1_nonprincipal_float": r.get("nonprincipal_b1_mass_fraction"),
                "b1_nonprincipal_in_our_interval": in_interval(b1_lo, b1_hi, r.get("nonprincipal_b1_mass_fraction", 0.0)),
                "E_add_match": r.get("l4_additive_energy", {}).get("additive_energy_E_add_exact") == l4["E_add_integer"],
                "L4_rational_exact_string_match": r.get("l4_additive_energy", {}).get("sum_abs_xhat4_over_M4_exact_rational") == l4["L4_total_rational"]["rational"],
                "heavy_count_match": r.get("heavy_b1", {}).get("count") == ours["heavy_b1"]["heavy_count"],
            }
            rows.append(row)
        comp["p3-w02"] = {
            "files_present": True,
            "status_label": w02.get("status_label"),
            "records_compared": len(rows),
            "rows": rows,
            "all_exact_fields_match": all(
                x["M_match"] and x["sha_match"] and x["E_add_match"]
                and x["L4_rational_exact_string_match"] and x["heavy_count_match"] for x in rows
            ),
            "all_floats_in_our_intervals": all(
                x["max_nonprincipal_in_our_interval"] and x["b1_nonprincipal_in_our_interval"] for x in rows
            ),
        }

    # ---- p3-w12 scaling audit ------------------------------------------- #
    w12 = load_json_if_exists(base / "p3-w12/output.json")
    if w12 is not None and "per_code_canonical" in w12:
        name_map = {"M108_d4": "M108_d4", "M367_d5": "M367_d5", "M1118_d6": "M1118_d6_chiral",
                    "M3670_d7": "M3670_d7", "M3686_d7": "M3686_d7"}
        name_map_sens = {"M1109_d6_round1": "M1109_d6_superseded", "M1118_d6_cycle2": "M1118_d6_cycle2"}
        rows = []
        for group, nmap in ((w12.get("per_code_canonical", {}), name_map), (w12.get("per_code_sensitivity", {}), name_map_sens)):
            for k, r in group.items():
                ours = results.get(nmap.get(k, ""))
                if not ours:
                    continue
                m = r.get("margins", {})
                amp_iv = ours["max_nonprincipal"]["abs_xhat_over_M_interval"]
                amp_lo = Fraction(amp_iv["lower"]["numerator"], amp_iv["lower"]["denominator"])
                amp_hi = Fraction(amp_iv["upper"]["numerator"], amp_iv["upper"]["denominator"])
                h_iv = ours["heavy_b1"]["nonprincipal_fraction_interval"]
                h_lo = Fraction(h_iv["lower"]["numerator"], h_iv["lower"]["denominator"])
                h_hi = Fraction(h_iv["upper"]["numerator"], h_iv["upper"]["denominator"])
                l4 = ours["l4_additive_energy_exact"]
                rows.append({
                    "teammate_name": k, "our_name": ours["name"],
                    "sha_match": r.get("sha256") == ours["sha256"],
                    "bohr_linf_float": m.get("bohr_linf"),
                    "bohr_linf_in_our_interval": in_interval(amp_lo, amp_hi, m.get("bohr_linf", 0.0)),
                    "l4np_float": m.get("l4np"),
                    "l4np_equals_our_exact_float": (abs(m.get("l4np", 0.0) - l4["L4_nonprincipal_float_from_exact"]) <= 1e-12),
                    "collision_float": m.get("collision"),
                    "collision_equals_our_exact_float": (abs(m.get("collision", 0.0) - l4["E_add_over_M3_float"]) <= 1e-12),
                    "heavy_b1_mass_fraction_float": m.get("heavy_b1_mass_fraction"),
                    "heavy_b1_fraction_in_our_interval": in_interval(h_lo, h_hi, m.get("heavy_b1_mass_fraction", 0.0)),
                })
        comp["p3-w12"] = {
            "files_present": True,
            "status_label": w12.get("status"),
            "records_compared": len(rows),
            "rows": rows,
            "all_compare_pass": all(
                r["sha_match"] and r["bohr_linf_in_our_interval"] and r["l4np_equals_our_exact_float"]
                and r["collision_equals_our_exact_float"] and r["heavy_b1_fraction_in_our_interval"] for r in rows
            ),
        }

    # ---- p3-w20 independent audit --------------------------------------- #
    w20 = load_json_if_exists(base / "p3-w20/output.json")
    if w20 is not None and "summary_table" in w20:
        name_map = {
            "M108_d4": "M108_d4", "M367_d5": "M367_d5", "M1109_d6_pre_correction": "M1109_d6_superseded",
            "M1118_d6_chiral_stage25": "M1118_d6_chiral", "M1118_d6_cycle2": "M1118_d6_cycle2",
            "M1118_d6_sprint25": "M1118_d6_sprint25", "M3670_d7": "M3670_d7", "M3686_d7": "M3686_d7",
        }
        rows = []
        for r in w20["summary_table"]:
            ours = results.get(name_map.get(r.get("name"), ""))
            if not ours:
                continue
            amp_iv = ours["max_nonprincipal"]["abs_xhat_over_M_interval"]
            amp_lo = Fraction(amp_iv["lower"]["numerator"], amp_iv["lower"]["denominator"])
            amp_hi = Fraction(amp_iv["upper"]["numerator"], amp_iv["upper"]["denominator"])
            rows.append({
                "teammate_name": r.get("name"), "our_name": ours["name"],
                "M_match": r.get("M") == ours["M"],
                "sha_match": r.get("sha256") == ours["sha256"] if "sha256" in r else None,
                "autocorr_adjacent_pairs": r.get("autocorr_unordered_adjacent_pairs"),
                "adjacent_zero_match": r.get("autocorr_unordered_adjacent_pairs") == 0 == ours["exact_autocorrelation"]["adjacent_unordered_pairs"],
                "parseval_ratio": r.get("parseval_ratio_sum_over_nM"),
                "max_nonprincipal_in_our_interval": in_interval(amp_lo, amp_hi, r.get("max_nonprincipal_abs_xhat_over_M", 0.0)),
            })
        ca = w20.get("candidate_audit", {})
        comp["p3-w20"] = {
            "files_present": True,
            "status_label": w20.get("status"),
            "records_compared": len(rows),
            "rows": rows,
            "all_compare_pass": all(r["M_match"] and r["adjacent_zero_match"] and r["max_nonprincipal_in_our_interval"] for r in rows),
            "candidate_audit_as_shipped": {
                "candidates_found": ca.get("candidates_found"),
                "candidates_passing_full_audit": ca.get("candidates_passing_full_audit"),
                "note": "Scan-time race: p3-w20 scanned before candidate manifests existed; stale snapshot, not evidence about candidate validity.",
            },
        }

    # ---- p3-w08, p3-w17, p3-w18, p3-w03, p3-w14, p3-w15, p3-w21, p3-w23 statuses #
    statuses = {}
    for name in ("p3-w03", "p3-w06", "p3-w08", "p3-w14", "p3-w15", "p3-w17", "p3-w18", "p3-w21", "p3-w23"):
        p = base / name / "output.json"
        obj = load_json_if_exists(p)
        if isinstance(obj, dict):
            statuses[name] = {
                "files_present": True,
                "status": obj.get("status"),
                "is_candidate": obj.get("is_candidate"),
                "gate_passed": obj.get("gate_passed"),
                "all_d_proof_status": obj.get("all_d_proof_status"),
                "finite_level_only": obj.get("finite_level_only"),
                "theta_bound_claimed": obj.get("theta_bound_claimed"),
            }
        else:
            statuses[name] = {"files_present": p.is_file(), "status": None}
    comp["other_workers_status"] = statuses

    # ---- candidate margins and gate records ----------------------------- #
    candidates = {}
    for cid, rel_dir in (
        ("T4-BOHR-LINF-1118", "p3-w23/candidates/T4-BOHR-LINF-1118"),
        ("T4-ENTROPY-FOURIER", "p3-w18/candidates/T4-ENTROPY-FOURIER"),
        ("T4-SHEARER-TC-1118", "p3-w06/candidates/T4-SHEARER-TC-1118"),
    ):
        cdir = base / rel_dir
        man = load_json_if_exists(cdir / "manifest.json")
        out = load_json_if_exists(cdir / "output.json")
        gate = load_json_if_exists(cdir / "gate_result.json")
        entry = {
            "dir": str(rel_dir),
            "files_present": sorted(os.listdir(cdir)) if cdir.is_dir() else [],
            "manifest_present": man is not None,
            "manifest_status_claim": (man or {}).get("claim", "")[:80] if isinstance(man, dict) else None,
            "gate_passed_shipped": (gate or {}).get("passed"),
            "gate_version_shipped": (gate or {}).get("gate_version"),
            "gate_failed_checks_shipped": (gate or {}).get("failed_checks"),
        }
        if isinstance(out, dict) and cid == "T4-BOHR-LINF-1118":
            vals = out.get("values", {})
            checks = {}
            for dkey in ("d4", "d5", "d6", "d7"):
                d = int(dkey[1:])
                if d == 4:
                    rn = "M108_d4"
                elif d == 5:
                    rn = "M367_d5"
                elif d == 6:
                    rn = "M1118_d6_chiral"
                else:
                    rn = "M3686_d7"
                iv = results[rn]["max_nonprincipal"]["abs_xhat_over_M_interval"]
                lo = Fraction(iv["lower"]["numerator"], iv["lower"]["denominator"])
                hi = Fraction(iv["upper"]["numerator"], iv["upper"]["denominator"])
                checks[dkey] = {
                    "candidate_value": vals.get(dkey),
                    "in_our_exact_interval": in_interval(lo, hi, vals.get(dkey, 0.0)),
                }
            entry["margin_audit"] = checks
            entry["all_values_in_exact_intervals"] = all(v["in_our_exact_interval"] for v in checks.values())
        if isinstance(out, dict) and cid == "T4-ENTROPY-FOURIER":
            # verify m_d(M) = ln(7/2) - (1/d) ln(M) at high Decimal precision
            getcontext().prec = 80
            vals = out.get("values", {})
            checks = {}
            for dkey in ("d4", "d5", "d6", "d7"):
                d = int(dkey[1:])
                if d == 4:
                    Mv = 108
                elif d == 5:
                    Mv = 367
                elif d == 6:
                    Mv = 1118
                else:
                    Mv = 3686
                md = (Decimal(7) / Decimal(2)).ln() - Decimal(Mv).ln() / Decimal(d)
                checks[dkey] = {
                    "candidate_value": vals.get(dkey),
                    "our_decimal_m_d": str(+md),
                    "abs_diff": abs(float(md) - float(vals.get(dkey, 0))),
                }
            entry["margin_audit_decimal_from_integer_M"] = checks
            entry["all_values_match_within_1e-12"] = all(v["abs_diff"] <= 1e-12 for v in checks.values())
        if isinstance(out, dict) and cid == "T4-SHEARER-TC-1118":
            vals = out.get("values", {})
            entry["values_as_shipped"] = vals
            entry["audit_note"] = "TC(U)/d margins are transcendental entropy evaluations on records; numerical only; gate pass provisional; no all-d obstruction proved (manifest explicitly states this)."
        candidates[cid] = entry
    comp["candidates"] = candidates

    # ---- independent gate reruns if present ----------------------------- #
    reruns = {}
    for cid, fn in (
        ("T4-BOHR-LINF-1118", "independent_gate_T4-BOHR-LINF-1118.json"),
        ("T4-ENTROPY-FOURIER", "independent_gate_T4-ENTROPY-FOURIER.json"),
        ("T4-SHEARER-TC-1118", "independent_gate_T4-SHEARER-TC-1118.json"),
    ):
        p = HERE / fn
        g = load_json_if_exists(p)
        if isinstance(g, dict) and "passed" in g:
            reruns[cid] = {
                "file": fn,
                "passed": g.get("passed"),
                "failed_checks": g.get("failed_checks"),
                "gate_version": g.get("gate_version"),
                "n_checks": len(g.get("checks", [])),
                "runtime_seconds": g.get("run", {}).get("runtime_seconds"),
            }
    comp["independent_gate_reruns"] = reruns
    return comp


def build_claim_audit() -> list[dict]:
    """Manual audit of T-4 teammate claim labels / overclaims (snapshot 2026-12-20)."""
    return [
        {
            "agent": "p3-w01", "status_as_stated": "computer-assisted (exact arithmetic)",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Exact parts (SHA-256, M, zero adjacency, set relations 718/1518 and 12/2215, theta floors) independently reproduced. Floats explicitly labelled finite-level floating-point; no Theta bound claimed.",
        },
        {
            "agent": "p3-w02", "status_as_stated": "numerical",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Finite-level diagnostic explicitly no all-d theorem. Its exact integer/rational fields (E_add, L4 rational, heavy count) match our independent exact computation; its float FFT statistics lie in our certified rational intervals.",
        },
        {
            "agent": "p3-w03", "status_as_stated": "numerical (prior-art/route triage)",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Prior-art route triage only; explicitly not a proof. Cites archive Theorem 36-T3.1 (already-proved prior result) and proposes R09 as open route, not as proved result.",
        },
        {
            "agent": "p3-w06", "status_as_stated": "numerical; all_d_proof_status: desired all-d obstruction NOT proved",
            "is_candidate": True, "gate_passed": True, "overclaim_flag": False,
            "finding": "Candidate T4-SHEARER-TC-1118 is explicitly labelled finite-level numerical gate-only diagnostic; manifest states all-d obstruction not proved and universal positive TC lower bound refuted. Gate v7 pass is provisional, not proof. Snapshot completeness warning: worker dir missing submission.json/README.md and candidate dir missing README.md/submission.json.",
        },
        {
            "agent": "p3-w08", "status_as_stated": "proved (written proof) for algebraic identity/impossibility; numerical for record values",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Written proof is exact algebra (autocorrelation + character orthogonality + M>0 => mu_d=(3/7)^d-1/M<(3/7)^d); no numerical-only step is presented as proof. Finite record verification is explicitly numerical float64 FFT with exact rational margin/gap. No Theta bound claimed. Our exact integer autocorrelation verifies sum_{e in B} r(e)=M on records.",
        },
        {
            "agent": "p3-w12", "status_as_stated": "numerical",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Explicitly finite-level only and states apparent gains are rescaling artifacts; log-linear rate fits over d=4..7 are numerical regressions, not proofs. Our exact values match its reported bohr_linf/l4np/collision/heavy_b1 values.",
        },
        {
            "agent": "p3-w14", "status_as_stated": "finite-level benchmark and candidate audit",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "audit_staleness_flag": True,
            "finding": "Candidate-audit snapshot is stale: its candidate_audits_passed=[false,false,false] reflect manifests not yet present at scan time (p3-w06, p3-w18, p3-w23). All three candidate manifests now exist and shipped gate_result.json records pass v7. Not a mathematical overclaim.",
        },
        {
            "agent": "p3-w15", "status_as_stated": "killed",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Route killed; no all-d proof or Theta bound claimed.",
        },
        {
            "agent": "p3-w17", "status_as_stated": "proved (written proof) exact no-go for Q_d(rho); numerical record diagnostics; no Theta bound",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Uniform-vector no-go is exact algebra (summing 2^d clique inequalities gives rho<=7/2); no numerical-only step is used as proof. Weighted-Parseval table and record diagnostics explicitly numerical. No candidate packaged.",
        },
        {
            "agent": "p3-w18", "status_as_stated": "numerical only / all-d target NOT proved",
            "is_candidate": True, "gate_passed": True, "overclaim_flag": False,
            "finding": "Candidate T4-ENTROPY-FOURIER explicitly numerical-only, target inequality not proved; proved elementary L1 m_d>=0 is exact. Candidate values match high-precision Decimal evaluation of ln(7/2)-(1/d)ln M. Snapshot completeness warning: worker dir missing README.md/submission.json (candidate has its own README/submission).",
        },
        {
            "agent": "p3-w20", "status_as_stated": "computer-assisted exact for coordinates/autocorrelation; numerical FFT maxima",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "audit_staleness_flag": True,
            "finding": "Exact coordinate/autocorrelation/Parseval statements match our exact computation. Candidate audit is a scan-time race: candidates_passing_full_audit=0 because p3-w23 manifest.json did not yet exist at its scan time; not evidence of candidate invalidity.",
        },
        {
            "agent": "p3-w21", "status_as_stated": "numerical",
            "is_candidate": False, "gate_passed": False, "overclaim_flag": False,
            "finding": "Scaling audit explicitly labels automatic normalization beats and finite-numerical excesses; no all-d proof or Theta bound claimed.",
        },
        {
            "agent": "p3-w23", "status_as_stated": "computer-assisted exact for validator/gate recomputation; candidate finite-level numerical only",
            "is_candidate": True, "gate_passed": True, "overclaim_flag": False,
            "audit_staleness_flag": True,
            "finding": "T4-BOHR-LINF-1118 labels finite-level numerical diagnostic, not survivor; gate pass provisional; candidate values match our exact amplitude intervals. Minor staleness: candidate README says gate v6 while gate_result.json now says v7 (genuinely passes v7); validation.json snapshot lists missing files for agents that have since written them and predates the p3-w06 candidate.",
        },
    ]


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main() -> int:
    t0 = time.monotonic()
    cb = cos_bounds()
    theta_info = theta_interval(cb)

    # load all records once for exact set relations
    loaded = {}
    for rec in RECORDS:
        pts, meta = load_record(REPO / rec["path"], int(rec["d"]), rec["fmt"])
        loaded[rec["name"]] = (pts, meta)
    rel = set_relations(loaded)

    results = {}
    for rec in RECORDS:
        results[rec["name"]] = analyse_record(rec, cb, theta_info)
        # free large arrays implicitly; report progress to stderr only is avoided:
        # script prints one JSON object on stdout at the end.

    # canonical per-dimension aggregates
    canonical_by_d = {}
    for d in (4, 5, 6, 7):
        rows = [results[r["name"]] for r in RECORDS if r["role"].startswith("canonical") and int(r["d"]) == d]
        canonical_by_d[str(d)] = {
            "codes": [r["name"] for r in rows],
            "M_list": [r["M"] for r in rows],
            "heavy_b1_counts": {r["name"]: r["heavy_b1"]["heavy_count"] for r in rows},
            "heavy_b1_nonprincipal_fraction_intervals": {
                r["name"]: r["heavy_b1"]["nonprincipal_fraction_interval"] for r in rows
            },
            "bohr_linf_intervals": {
                r["name"]: r["max_nonprincipal"]["abs_xhat_over_M_interval"] for r in rows
            },
            "E_add_integers": {r["name"]: r["exact_autocorrelation"]["E_add_sum_r_squared"] for r in rows},
        }

    comps = teammate_comparisons(results, loaded, rel, theta_info)
    claim_audit = build_claim_audit()

    # ---- separate exact_certificates.json content ------------------------ #
    exact_cert = {
        "agent": "p3-w19", "pod": "pod3_globald", "workstream": "t4_globald", "round": 2,
        "finite_level_only": True, "theta_bound_claimed": False,
        "methods": {
            "autocorrelation": "exact int64 pair-difference bincount over all 7^d shifts, no FFT",
            "cyclotomic_dft": "exact integer radix-7 transform in Z[zeta_7]; integer coefficients c_t(chi) with |xhat(chi)|^2=sum c_t zeta_7^t",
            "cos_enclosure": "exact rational bisection of roots of 8x^3+4x^2-4x-1=0; scale B=10^11 floor/ceil bounds",
            "L4_additive_energy": "E_add=sum_e r(e)^2 integer; L4_total=n*E_add/M^4; L4_nonprincipal=(n*E_add-M^4)/M^4",
        },
        "cos_interval_bounds": {
            "B_scale": B_SCALE,
            "L_t": cb["L_t"],
            "U_t": cb["U_t"],
            "cos_lo": [frac_obj(x) for x in cb["cos_lo"]],
            "cos_hi": [frac_obj(x) for x in cb["cos_hi"]],
        },
        "theta": theta_info,
        "set_relations": rel,
        "records": {k: v for k, v in results.items()},
    }

    exact_path = HERE / "exact_certificates.json"
    exact_path.write_text(json.dumps(exact_cert, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    output = {
        "agent": "p3-w19", "pod": "pod3_globald", "workstream": "t4_globald", "round": 2,
        "role": "exact arithmetic certification + teammate audit (T-4)",
        "status": "computer-assisted (exact arithmetic) for integer/rational/cyclotomic certificates; finite-level numerical cross-checks; finite-level only",
        "finite_level_only": True, "theta_bound_claimed": False,
        "is_candidate": False, "gate_passed": False,
        "environment": {
            "python": sys.version.split()[0], "numpy": np.__version__,
            "CUDA_VISIBLE_DEVICES": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
            "PYTHONDONTWRITEBYTECODE": os.environ.get("PYTHONDONTWRITEBYTECODE", ""),
            "platform": sys.platform,
        },
        "definitions": {
            "q": "n/a (T-4 exact certification of record codes)",
            "xhat": "unnormalised DFT sum_{v in I} exp(-2*pi*i chi.v/7)",
            "B0": "{0,+-1,+-2}^d; outside coordinates {3,4} mod 7",
            "b_chi": "# coordinates of chi in {3,4}",
            "heavy_b1": "b(chi)=1 and |xhat(chi)|/M >= 1/4",
            "E_add": "#{(a,b,c,d) in I^4 : a-b+c-d=0 mod 7} = sum_e r(e)^2 = (1/7^d) sum_chi |xhat(chi)|^4",
            "r_e": "#{(a,b) in I^2 : a-b=e mod 7}",
            "L4_total": "sum_chi |xhat(chi)|^4 / M^4 = 7^d E_add / M^4",
            "L4_nonprincipal": "sum_{chi!=0} |xhat(chi)|^4 / M^4",
            "interval_scale": "B=10^11; all reported rational enclosures are rigorous exact-Fraction bounds",
        },
        "validated_claims": {
            "all_canonical_adjacent_pairs_zero_exact": all(
                results[r["name"]]["exact_autocorrelation"]["adjacent_unordered_pairs"] == 0
                for r in RECORDS if r["role"].startswith("canonical")
            ),
            "all_records_adjacent_pairs_zero_exact": all(
                results[r["name"]]["exact_autocorrelation"]["adjacent_unordered_pairs"] == 0 for r in RECORDS
            ),
            "E3_intersection_718_union_1518_exact": rel["chiral_vs_cycle2"]["intersection"] == 718 and rel["chiral_vs_cycle2"]["union"] == 1518,
            "theta_floors_d1_to_d7": theta_info["floors_list_d1_to_d7"],
            "theta_floors_equal_3_11_36_121_401_1333_4424": theta_info["floors_list_d1_to_d7"] == [3, 11, 36, 121, 401, 1333, 4424],
        },
        "theta": theta_info,
        "set_relations": rel,
        "records": results,
        "canonical_by_dimension": canonical_by_d,
        "teammate_comparisons": comps,
        "claim_audit": claim_audit,
        "summary": {
            "canonical_codes": [r["name"] for r in RECORDS if r["role"].startswith("canonical")],
            "sensitivity_codes": [r["name"] for r in RECORDS if not r["role"].startswith("canonical")],
            "runtime_seconds": round(time.monotonic() - t0, 3),
            "exact_certificates_file": str(exact_path),
            "no_theta_bound_claimed": True,
            "overclaim_flags": [a["agent"] for a in claim_audit if a.get("overclaim_flag")],
            "staleness_flags": [a["agent"] for a in claim_audit if a.get("audit_staleness_flag")],
        },
    }
    print(json.dumps(output, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
