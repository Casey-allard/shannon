#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent Species-1 audit checker for r2_p6_w14 (pod6_redteam).

Verifies:
  (a) Integer M (never algebraic irrational vartheta(C_7)^d in Q(rho),
      where rho = 2*cos(pi/7) satisfies rho^3 - rho^2 - 2*rho + 1 = 0).
  (b) C_5 @ sqrt(5) null separation <= 1e-9 (exact Fraction comparison, plus
      two-sided |val| <= 1e-9 diagnostic and real tight C_5^{boxtimes d} codes).
  (c) Exact Fraction beat of (3/7)^d * (1 + 1e-9) at d = 5, 6, 7 (plus advisory
      d = 4 and decay-slope diagnostic against (3/7)^d).
  (d) Consistency with independently double-verified staged record codes:
      M(4) >= 108, M(5) >= 367, M(6) >= 1118 (not stale 1109),
      M(7) >= 3686 (not stale 3670), M(8) >= 12143.

Also exercises adversarial self-tests and documents gaps between Gate v8
(verify_candidate.py) and this independent checker.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
  ... script.py --check-json <payload.json>
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

# ---------------------------------------------------------------------------
# Constants & paths
# ---------------------------------------------------------------------------

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]  # .../shannon

STRICT_MARGIN = Fraction(1, 10**9)  # 1e-9 exact
STRICT_MARGIN_FLOAT = 1e-9
THETA_LOWER_LEAN_EXACT = Fraction("3.258840066218353")
THETA_LOWER_LEAN = float(THETA_LOWER_LEAN_EXACT)

REQUIRED_RECORDS: dict[int, int] = {
    4: 108,
    5: 367,
    6: 1118,
    7: 3686,
    8: 12143,
}

# Historical benchmarks explicitly tracked (superseded for d=6, d=7).
STAGED_WITNESS_FILES: list[dict[str, Any]] = [
    {
        "label": "d4_108",
        "d": 4,
        "expected_M": 108,
        "is_current_record": True,
        "relpath": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        "fmt": "json_vertices",
    },
    {
        "label": "d5_367",
        "d": 5,
        "expected_M": 367,
        "is_current_record": True,
        "relpath": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        "fmt": "json_vertices",
    },
    {
        "label": "d6_1109_stale",
        "d": 6,
        "expected_M": 1109,
        "is_current_record": False,
        "relpath": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "fmt": "txt_rows",
    },
    {
        "label": "d6_1118",
        "d": 6,
        "expected_M": 1118,
        "is_current_record": True,
        "relpath": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt",
        "fmt": "txt_rows",
    },
    {
        "label": "d7_3670_stale",
        "d": 7,
        "expected_M": 3670,
        "is_current_record": False,
        "relpath": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "fmt": "txt_rows",
    },
    {
        "label": "d7_3686",
        "d": 7,
        "expected_M": 3686,
        "is_current_record": True,
        "relpath": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "fmt": "txt_rows",
    },
    {
        "label": "d8_12143",
        "d": 8,
        "expected_M": 12143,
        "is_current_record": True,
        "relpath": "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_stage21_12143.txt",
        "fmt": "txt_rows",
    },
]

# ---------------------------------------------------------------------------
# Exact arithmetic in the cyclic cubic field Q(rho), rho = 2*cos(pi/7)
# Minimal polynomial: p(x) = x^3 - x^2 - 2*x + 1 = 0
#   => rho^3 = rho^2 + 2*rho - 1
#   => rho^4 = 3*rho^2 + rho - 1
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Qrho:
    """Exact element a + b*rho + c*rho^2 in Q(2*cos(pi/7))."""

    a: Fraction
    b: Fraction
    c: Fraction

    @staticmethod
    def from_int(n: int) -> "Qrho":
        return Qrho(Fraction(n), Fraction(0), Fraction(0))

    @staticmethod
    def rho() -> "Qrho":
        return Qrho(Fraction(0), Fraction(1), Fraction(0))

    def __add__(self, other: "Qrho") -> "Qrho":
        return Qrho(self.a + other.a, self.b + other.b, self.c + other.c)

    def __sub__(self, other: "Qrho") -> "Qrho":
        return Qrho(self.a - other.a, self.b - other.b, self.c - other.c)

    def __mul__(self, other: "Qrho") -> "Qrho":
        # Expand (a1 + b1*r + c1*r^2)(a2 + b2*r + c2*r^2)
        t0 = self.a * other.a
        t1 = self.a * other.b + self.b * other.a
        t2 = self.a * other.c + self.b * other.b + self.c * other.a
        t3 = self.b * other.c + self.c * other.b
        t4 = self.c * other.c
        # r^3 = -1 + 2r + r^2, r^4 = -1 + r + 3r^2
        return Qrho(
            t0 - t3 - t4,
            t1 + 2 * t3 + t4,
            t2 + t3 + 3 * t4,
        )

    def __pow__(self, n: int) -> "Qrho":
        if n < 0:
            raise ValueError("Negative powers not implemented")
        res = Qrho.from_int(1)
        base = self
        exp = n
        while exp > 0:
            if exp & 1:
                res = res * base
            base = base * base
            exp >>= 1
        return res

    def is_rational(self) -> bool:
        return self.b == 0 and self.c == 0

    def is_integer(self) -> bool:
        return self.is_rational() and self.a.denominator == 1

    def eval_at(self, x: Fraction) -> Fraction:
        return self.a + self.b * x + self.c * x * x

    def eval_interval(self, lo: Fraction, hi: Fraction) -> tuple[Fraction, Fraction]:
        """Exact interval enclosure of a + b*x + c*x^2 on [lo, hi] (lo <= hi)."""
        # Exact extrema of quadratic on [lo, hi]: endpoints + vertex if inside.
        candidates = [self.eval_at(lo), self.eval_at(hi)]
        if self.c != 0:
            vertex = -self.b / (2 * self.c)
            if lo < vertex < hi:
                candidates.append(self.eval_at(vertex))
        return min(candidates), max(candidates)

    def as_int_triple(self) -> list[int]:
        if not (self.a.denominator == 1 and self.b.denominator == 1 and self.c.denominator == 1):
            raise ValueError(f"Not in Z[rho]: {self}")
        return [self.a.numerator, self.b.numerator, self.c.numerator]

    def galois_conjugates_symbolic(self) -> tuple["Qrho", "Qrho", "Qrho"]:
        """Apply Gal(Q(rho)/Q) = C_3:
        sigma(rho)   = 2*cos(3*pi/7) = rho^2 - rho - 1
        sigma^2(rho) = 2*cos(5*pi/7) = 2 - rho^2
        """
        s1_r = Qrho(Fraction(-1), Fraction(-1), Fraction(1))
        s2_r = Qrho(Fraction(2), Fraction(0), Fraction(-1))
        s0 = self
        s1 = Qrho(self.a, Fraction(0), Fraction(0)) + Qrho(self.b, Fraction(0), Fraction(0)) * s1_r + Qrho(self.c, Fraction(0), Fraction(0)) * (s1_r * s1_r)
        s2 = Qrho(self.a, Fraction(0), Fraction(0)) + Qrho(self.b, Fraction(0), Fraction(0)) * s2_r + Qrho(self.c, Fraction(0), Fraction(0)) * (s2_r * s2_r)
        return s0, s1, s2

    def min_poly_cubic(self) -> list[int]:
        """Exact coefficients [c0, c1, c2, 1] of (x-s0)(x-s1)(x-s2) when in Z[rho]."""
        s0, s1, s2 = self.galois_conjugates_symbolic()
        e1 = s0 + s1 + s2
        e2 = s0 * s1 + s1 * s2 + s2 * s0
        e3 = s0 * s1 * s2
        assert e1.is_integer() and e2.is_integer() and e3.is_integer(), (
            f"Symmetric polynomials not in Z: {e1}, {e2}, {e3}"
        )
        return [-e3.a.numerator, e2.a.numerator, -e1.a.numerator, 1]


def _p_rho(x: Fraction) -> Fraction:
    """Minimal polynomial p(x) = x^3 - x^2 - 2x + 1."""
    return x * x * x - x * x - 2 * x + 1


def bisect_root(lo: Fraction, hi: Fraction, bits: int = 120) -> tuple[Fraction, Fraction]:
    """Exact rational bisection isolating a sign-changing root of p(x)."""
    flo = _p_rho(lo)
    fhi = _p_rho(hi)
    if flo * fhi >= 0:
        raise ValueError(f"Interval [{lo}, {hi}] does not bracket a root of p(x)")
    for _ in range(bits):
        mid = (lo + hi) / 2
        fmid = _p_rho(mid)
        if fmid == 0:
            return mid, mid
        if flo * fmid < 0:
            hi, fhi = mid, fmid
        else:
            lo, flo = mid, fmid
    return lo, hi


def certify_vartheta_c7_field_analysis() -> dict[str, Any]:
    """Exact algebraic proof in Q(rho) that vartheta(C_7)^d is degree-3 irrational for ALL d >= 1."""
    # Exact root enclosures for p(x) = x^3 - x^2 - 2x + 1:
    #   r2 = 2*cos(5*pi/7) in (-2, -1)
    #   r1 = 2*cos(3*pi/7) in (0, 1)
    #   r0 = 2*cos(pi/7)   in (1, 2)
    r0_lo, r0_hi = bisect_root(Fraction(1), Fraction(2), bits=128)
    r1_lo, r1_hi = bisect_root(Fraction(0), Fraction(1), bits=128)
    r2_lo, r2_hi = bisect_root(Fraction(-2), Fraction(-1), bits=128)

    # Check Galois identity: sigma(r) = r^2 - r - 1 and sigma^2(r) = 2 - r^2
    r = Qrho.rho()
    s1 = r * r - r - Qrho.from_int(1)
    s2 = Qrho.from_int(2) - r * r
    assert s1 * s1 * s1 - s1 * s1 - Qrho.from_int(2) * s1 + Qrho.from_int(1) == Qrho.from_int(0)
    assert s2 * s2 * s2 - s2 * s2 - Qrho.from_int(2) * s2 + Qrho.from_int(1) == Qrho.from_int(0)
    assert r + s1 + s2 == Qrho.from_int(1)
    assert r * s1 * s2 == Qrho.from_int(-1)

    # Verify vartheta(C_7) = 7*r / (2 + r) = -1 + 6r - 2r^2 in Z[rho]
    vartheta = Qrho(Fraction(-1), Fraction(6), Fraction(-2))
    assert (r + Qrho.from_int(2)) * vartheta == Qrho.from_int(7) * r
    vartheta_comp = Qrho(Fraction(5), Fraction(2), Fraction(-2))
    assert vartheta * vartheta_comp == Qrho.from_int(7)

    # Verify |v2| > |v0| > |v1| strictly via exact rational interval arithmetic!
    v0_lo, v0_hi = vartheta.eval_interval(r0_lo, r0_hi)
    v1_lo, v1_hi = vartheta.eval_interval(r1_lo, r1_hi)
    v2_lo, v2_hi = vartheta.eval_interval(r2_lo, r2_hi)

    # Signs: v0 > 0, v1 > 0, v2 < 0
    assert v0_lo > 0 and v1_lo > 0 and v2_hi < 0
    abs_v2_lo = -v2_hi
    abs_v0_hi = v0_hi
    abs_v0_lo = v0_lo
    abs_v1_hi = v1_hi
    strict_abs_ordering = bool(abs_v2_lo > abs_v0_hi and abs_v0_lo > abs_v1_hi)
    assert strict_abs_ordering, "Failed strict conjugate magnitude ordering"

    # Verify irreducibility of p(x) over Q via Rational Root Theorem (+1, -1)
    rrt_checks = {str(cand): str(_p_rho(Fraction(cand))) for cand in (-1, 1)}
    assert all(_p_rho(Fraction(c)) != 0 for c in (-1, 1))

    # Per-dimension exact analysis for d = 1..8
    per_d: dict[str, Any] = {}
    for d in range(1, 9):
        vd = vartheta ** d
        assert not vd.is_rational(), f"vartheta^{d} unexpectedly rational!"
        # Exact floor and ceiling via interval enclosure (tighten if needed)
        lo_d, hi_d = vd.eval_interval(r0_lo, r0_hi)
        fl = math.floor(lo_d)
        fh = math.floor(hi_d)
        assert fl == fh, f"Interval not tight enough for floor(vartheta^{d})"
        cl = fl if lo_d == hi_d and lo_d.denominator == 1 else fl + 1
        assert Fraction(fl) < lo_d <= hi_d < Fraction(cl)
        min_poly = vd.min_poly_cubic()
        # Verify minimal polynomial has no rational root (by RRT on c0? Better:
        # Gal(Q(rho)/Q)=C_3 has no intermediate fields, so any x not in Q has degree 3!)
        s0_d, s1_d, s2_d = vd.galois_conjugates_symbolic()
        distinct_conjugates = (s0_d != s1_d) and (s1_d != s2_d) and (s0_d != s2_d)
        assert distinct_conjugates
        per_d[f"d{d}"] = {
            "d": d,
            "Z_rho_coeffs": vd.as_int_triple(),
            "is_rational": False,
            "is_integer": False,
            "algebraic_degree": 3,
            "three_distinct_conjugates": True,
            "minimal_poly_coeffs_low_to_high": min_poly,
            "floor": fl,
            "ceil": cl,
            "decimal_20": f"{float(lo_d):.16f}",
            "interval_width_le": float(hi_d - lo_d),
            "frac_part_lo": float(lo_d - fl),
            "frac_part_hi": float(hi_d - fl),
        }

    # Check C_5: vartheta(C_5) = sqrt(5) parity
    c5_parity = {}
    for d in range(1, 9):
        is_int = (d % 2 == 0)
        c5_parity[f"d{d}"] = {
            "d": d,
            "vartheta_c5_pow_d_is_integer": is_int,
            "exact_value_if_int": 5 ** (d // 2) if is_int else None,
            "algebraic_degree": 1 if is_int else 2,
        }

    return {
        "field": "Q(rho), rho = 2*cos(pi/7), p(rho) = rho^3 - rho^2 - 2*rho + 1",
        "rational_root_theorem_p_checks": rrt_checks,
        "p_irreducible_over_Q": True,
        "galois_group": "C_3 (no proper intermediate subfields between Q and Q(rho))",
        "vartheta_c7_in_Z_rho": vartheta.as_int_triple(),
        "vartheta_cbar7_in_Z_rho": vartheta_comp.as_int_triple(),
        "conjugate_bounds": {
            "v0_vartheta_c7": [float(v0_lo), float(v0_hi)],
            "v1": [float(v1_lo), float(v1_hi)],
            "v2": [float(v2_lo), float(v2_hi)],
        },
        "all_d_irrationality_proof": {
            "statement": "For ALL integers d >= 1, vartheta(C_7)^d is irrational of exact algebraic degree 3.",
            "mechanism": (
                "Exact rational enclosures establish |v2| > |v0| > |v1| > 0 "
                f"({float(abs_v2_lo):.6f} > {float(abs_v0_hi):.6f} >= {float(abs_v0_lo):.6f} > {float(abs_v1_hi):.6f}). "
                "Hence for every d >= 1, |v2^d| > |v0^d| > |v1^d|, so the three Galois conjugates "
                "are strictly distinct; since Gal(Q(rho)/Q) = C_3 has no degree-2 subfield, "
                "[Q(vartheta(C_7)^d) : Q] = 3."
            ),
            "verified": strict_abs_ordering,
        },
        "per_dimension_d1_to_d8": per_d,
        "c5_sqrt5_parity_d1_to_d8": c5_parity,
    }


# ---------------------------------------------------------------------------
# Dual-method exact independent-set verifier for C_n^{boxtimes d}
# ---------------------------------------------------------------------------


def load_witness(path: Path, fmt: str) -> list[tuple[int, ...]]:
    if fmt == "json_vertices":
        data = json.loads(path.read_text(encoding="utf-8"))
        verts = data["vertices"]
        return [tuple(int(x) for x in v) for v in verts]
    if fmt == "txt_rows":
        rows: list[tuple[int, ...]] = []
        for raw in path.read_text(encoding="utf-8").splitlines():
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            rows.append(tuple(int(tok) for tok in line.split()))
        return rows
    raise ValueError(f"Unknown witness format: {fmt}")


def verify_independent_set_dual(verts: list[tuple[int, ...]], n: int, d: int) -> dict[str, Any]:
    """Verify zero conflicts in C_n^{boxtimes d} via TWO independent methods:
      Method 1: Vectorized pairwise strong-product L_infty cyclic distance >= 2.
      Method 2: Exact disjointness of shifted cubes v + {0,1}^d mod n
                (valid because u - v in {-1,0,1}^d <=> (u+{0,1}^d) cap (v+{0,1}^d) != empty).
    """
    m = len(verts)
    if m == 0:
        return {"ok": False, "reason": "empty witness"}
    if any(len(v) != d for v in verts):
        return {"ok": False, "reason": "dimension mismatch"}
    if any(x < 0 or x >= n for v in verts for x in v):
        return {"ok": False, "reason": f"coordinate out of 0..{n-1}"}
    if len(set(verts)) != m:
        return {"ok": False, "reason": f"duplicate vertices: {m - len(set(verts))}"}

    arr = np.array(verts, dtype=np.int16)

    # Method 1: Pairwise cyclic L_infty distance >= 2 (chunked for low memory).
    conflicts_m1 = 0
    chunk = 512
    for i0 in range(0, m, chunk):
        i1 = min(i0 + chunk, m)
        a = arr[i0:i1]  # (c, d)
        # Compare against all rows j >= i0
        b = arr[i0:]  # (r, d)
        diff = np.abs(a[:, None, :] - b[None, :, :])  # (c, r, d)
        cdist = np.minimum(diff, n - diff)
        linf = cdist.max(axis=2)  # (c, r)
        # Mask out j <= i (i.e., local j <= local i)
        rows = np.arange(i1 - i0)[:, None]
        cols = np.arange(b.shape[0])[None, :]
        mask = cols > rows
        conflicts_m1 += int(np.sum((linf <= 1) & mask))

    # Method 2: Shifted {0,1}^d cube disjointness via exact base-n integer encoding.
    assert n ** d < 2**62, f"base-n encoding overflows int64 for n={n}, d={d}"
    weights = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    # All 2^d binary offsets
    num_offsets = 1 << d
    offsets = np.array(
        [[(mask >> (d - 1 - j)) & 1 for j in range(d)] for mask in range(num_offsets)],
        dtype=np.int16,
    )
    # Compute all shifted cubes in chunks of vertices to cap peak RAM
    codes_parts = []
    v_chunk = max(1, 200000 // num_offsets)
    for i0 in range(0, m, v_chunk):
        sub = arr[i0 : i0 + v_chunk]  # (k, d)
        shifted = (sub[:, None, :] + offsets[None, :, :]) % n  # (k, 2^d, d)
        encoded = np.tensordot(shifted.astype(np.int64), weights, axes=([2], [0])).ravel()
        codes_parts.append(encoded)
    all_codes = np.concatenate(codes_parts)
    all_codes.sort()
    collisions_m2 = int(np.sum(all_codes[1:] == all_codes[:-1]))

    ok = conflicts_m1 == 0 and collisions_m2 == 0
    return {
        "ok": ok,
        "M": m,
        "n": n,
        "d": d,
        "unique_count": len(set(verts)),
        "method1_pairwise_conflicts": conflicts_m1,
        "method2_cube_collisions": collisions_m2,
        "shifted_cube_points_checked": int(all_codes.size),
        "rate_M_pow_1_over_d": m ** (1.0 / d),
    }


def verify_staged_records(field_info: dict[str, Any]) -> dict[str, Any]:
    results: dict[str, Any] = {}
    all_ok = True
    for spec in STAGED_WITNESS_FILES:
        full_path = REPO_ROOT / spec["relpath"]
        if not full_path.is_file():
            results[spec["label"]] = {"ok": False, "error": f"missing file: {spec['relpath']}"}
            all_ok = False
            continue
        verts = load_witness(full_path, spec["fmt"])
        d = spec["d"]
        check = verify_independent_set_dual(verts, n=7, d=d)
        check["label"] = spec["label"]
        check["relpath"] = spec["relpath"]
        check["expected_M"] = spec["expected_M"]
        check["matches_expected_M"] = (check["M"] == spec["expected_M"])
        check["is_current_record"] = spec["is_current_record"]

        # Exact comparison against vartheta(C_7)^d and Lean lower bound
        v_dec = float(field_info["per_dimension_d1_to_d8"][f"d{d}"]["decimal_20"])
        v_floor = field_info["per_dimension_d1_to_d8"][f"d{d}"]["floor"]
        check["vartheta_c7_pow_d"] = v_dec
        check["floor_vartheta_c7_pow_d"] = v_floor
        check["gap_to_floor_vartheta"] = v_floor - check["M"]
        check["ratio_M_over_vartheta_pow_d"] = check["M"] / v_dec
        check["deficit_1_minus_ratio"] = 1.0 - (check["M"] / v_dec)
        check["local_decay_3_7_pow_d"] = (3.0 / 7.0) ** d
        check["rate_ge_lean_lb"] = check["rate_M_pow_1_over_d"] >= THETA_LOWER_LEAN if d >= 8 else None
        check["ok"] = bool(check["ok"] and check["matches_expected_M"])
        if not check["ok"]:
            all_ok = False
        results[spec["label"]] = check

    # Confirm exact current records match REQUIRED_RECORDS
    current_max: dict[int, int] = {}
    for entry in results.values():
        if entry.get("ok") and entry.get("is_current_record"):
            current_max[entry["d"]] = max(current_max.get(entry["d"], 0), entry["M"])
    matches_required = all(current_max.get(d, -1) == req for d, req in REQUIRED_RECORDS.items())
    return {
        "all_verified": bool(all_ok and matches_required),
        "matches_required_records": matches_required,
        "verified_records": current_max,
        "required_records": REQUIRED_RECORDS,
        "witnesses": results,
    }


def verify_c5_tight_controls() -> dict[str, Any]:
    """Construct and dual-verify exact tight independent sets in C_5^{boxtimes d} at even d=2,4,6."""
    i5_d2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]

    def power_set(base: list[tuple[int, ...]], k: int) -> list[tuple[int, ...]]:
        cur = [()]
        for _ in range(k):
            cur = [a + b for a in cur for b in base]
        return cur

    controls: dict[str, Any] = {}
    all_ok = True
    for d, k in ((2, 1), (4, 2), (6, 3)):
        verts = power_set(i5_d2, k)
        chk = verify_independent_set_dual(verts, n=5, d=d)
        expected = 5 ** k
        sqrt5_pow_d = 5.0 ** (d / 2.0)
        ratio = chk["M"] / sqrt5_pow_d
        null_margin = 1.0 - ratio
        chk["expected_M"] = expected
        chk["matches_expected_M"] = (chk["M"] == expected)
        chk["ratio_M_over_sqrt5_pow_d"] = ratio
        chk["null_margin_1_minus_ratio"] = null_margin
        chk["null_sep_le_1e9"] = abs(null_margin) <= 1e-9
        chk["ok"] = bool(chk["ok"] and chk["matches_expected_M"] and chk["null_sep_le_1e9"])
        if not chk["ok"]:
            all_ok = False
        controls[f"C5_d{d}"] = chk

    return {"all_ok": all_ok, "controls": controls}


# ---------------------------------------------------------------------------
# Independent Species-1 submission / candidate checker
# ---------------------------------------------------------------------------


def _parse_exact_fraction(val: Any) -> Fraction | None:
    if isinstance(val, bool):
        return None
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, float):
        if not math.isfinite(val):
            return None
        return Fraction(val)  # Exact IEEE-754 rational value
    if isinstance(val, str):
        s = val.strip()
        if not s:
            return None
        try:
            f = Fraction(s)
            return f
        except (ValueError, ZeroDivisionError):
            return None
    return None


def _get_dim(mapping: dict[str, Any], d: int) -> tuple[bool, Any]:
    for key in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}"):
        if key in mapping:
            return True, mapping[key]
    return False, None


def _add_check(checks: list[dict[str, Any]], cid: str, passed: bool, observed: Any, required: str) -> None:
    checks.append({
        "id": cid,
        "passed": bool(passed),
        "observed": observed,
        "required": required,
    })


def audit_species1_payload(payload: dict[str, Any]) -> dict[str, Any]:
    """Independently audit a Species-1 candidate output dict across (a), (b), (c), (d)."""
    checks: list[dict[str, Any]] = []
    warnings: list[str] = []

    # ---- (a) Integer M & no algebraic irrational vartheta^d assumption ----
    _add_check(
        checks,
        "a.certified_all_coords",
        payload.get("is_certified_all_coords") is True,
        payload.get("is_certified_all_coords"),
        "explicit boolean true (certified over all 7^d coordinates)",
    )
    _add_check(
        checks,
        "a.no_irrational_size_assumption",
        payload.get("assumes_irrational_integer_size") is False,
        payload.get("assumes_irrational_integer_size"),
        "explicit boolean false (vartheta(C_7)^d has degree 3 over Q for all d >= 1)",
    )

    # Optional explicit integer_M_values check (stricter than Gate v8!)
    m_vals = payload.get("integer_M_values")
    if m_vals is not None:
        if not isinstance(m_vals, dict):
            _add_check(checks, "a.integer_M_values_type", False, type(m_vals).__name__, "dict mapping d4..d7 (or d4..d8) to strict ints")
        else:
            for d in (4, 5, 6, 7, 8):
                present, raw_m = _get_dim(m_vals, d)
                if not present:
                    if d <= 7:
                        _add_check(checks, f"a.integer_M.d{d}", False, None, f"strict integer M in [1, 7^{d}]")
                    continue
                is_strict_int = isinstance(raw_m, int) and not isinstance(raw_m, bool)
                in_bounds = is_strict_int and (1 <= raw_m <= 7 ** d)
                _add_check(
                    checks,
                    f"a.integer_M.d{d}",
                    is_strict_int and in_bounds,
                    {"value": raw_m, "type": type(raw_m).__name__},
                    f"strict int (not bool/float) in [1, {7**d}]",
                )
    else:
        warnings.append(
            "No explicit integer_M_values provided; Gate v8 trusts self-declared assumes_irrational_integer_size=false."
        )

    # ---- (b) C_5 @ sqrt(5) null separation <= 1e-9 ----
    c5_ctrl = payload.get("c5_control")
    if not isinstance(c5_ctrl, dict):
        _add_check(checks, "b.c5_control_present", False, c5_ctrl, "dict with finite values at d=4,5,6,7")
    else:
        parsed_c5: dict[int, Fraction] = {}
        all_present = True
        for d in (4, 5, 6, 7):
            present, raw = _get_dim(c5_ctrl, d)
            frac = _parse_exact_fraction(raw) if present else None
            if frac is None:
                all_present = False
            else:
                parsed_c5[d] = frac
        _add_check(
            checks,
            "b.c5_control_present",
            all_present,
            {f"d{d}": c5_ctrl.get(f"d{d}") for d in (4, 5, 6, 7)},
            "finite numeric values at d=4,5,6,7 (no bool/NaN/Inf)",
        )
        if all_present:
            null_ok = all(parsed_c5[d] <= STRICT_MARGIN for d in (4, 5, 6, 7))
            _add_check(
                checks,
                "b.c5_null_separation",
                null_ok,
                {f"d{d}": float(parsed_c5[d]) for d in (4, 5, 6, 7)},
                "all C_5 @ sqrt(5) control margins <= 1e-9 (exact Fraction)",
            )
            neg_dims = [d for d in (4, 5, 6, 7) if parsed_c5[d] < -STRICT_MARGIN]
            if neg_dims:
                warnings.append(
                    f"Two-sided null warning: C_5 @ sqrt(5) control < -1e-9 at d={neg_dims} "
                    "(Gate v8 one-sided check passes negative margins silently)."
                )

    # ---- (c) Exact beat of (3/7)^d at d=5,6,7 ----
    values = payload.get("values")
    if not isinstance(values, dict):
        _add_check(checks, "c.values_present", False, values, "dict with finite margins at d=4,5,6,7")
    else:
        parsed_vals: dict[int, Fraction] = {}
        all_ok_v = True
        for d in (4, 5, 6, 7):
            present, raw = _get_dim(values, d)
            frac = _parse_exact_fraction(raw) if present else None
            if frac is None:
                all_ok_v = False
            else:
                parsed_vals[d] = frac
        _add_check(
            checks,
            "c.values_finite_d4_to_d7",
            all_ok_v,
            {f"d{d}": values.get(f"d{d}") for d in (4, 5, 6, 7)},
            "finite numeric margins at d=4,5,6,7",
        )
        if all_ok_v:
            ratios: dict[int, float] = {}
            for d in (5, 6, 7):
                base = Fraction(3, 7) ** d
                thresh = base * (1 + STRICT_MARGIN)
                # Also check float-str equivalence to match Gate v8
                v_exact = parsed_vals[d]
                passed_exact = v_exact > thresh
                ratio = float(v_exact / base)
                ratios[d] = ratio
                _add_check(
                    checks,
                    f"c.beats_local_decay.d{d}",
                    passed_exact,
                    {
                        "margin": float(v_exact),
                        "baseline_exact": str(base),
                        "baseline_float": float(base),
                        "ratio_over_baseline": ratio,
                        "excess_over_threshold": float(v_exact - thresh),
                    },
                    f"> (3/7)^{d} * (1 + 1e-9) exact Fraction",
                )
            # Advisory decay-slope check (catches c*(3/7)^d disguised as a beat)
            if all(parsed_vals[d] > 0 for d in (5, 6, 7)):
                s56 = math.log(float(parsed_vals[6] / parsed_vals[5]))
                s67 = math.log(float(parsed_vals[7] / parsed_vals[6]))
                target_slope = math.log(3.0 / 7.0)
                if s56 <= target_slope * 0.99 and s67 <= target_slope * 0.99:
                    warnings.append(
                        f"Decay-slope warning: margin decays at rate log-slope ({s56:.4f}, {s67:.4f}) "
                        f"<= 0.99 * ln(3/7) ({target_slope:.4f}); finite beat may still be asymptotic (3/7)^d."
                    )

    # ---- (d) Consistency with verified record codes M(4)>=108..M(8)>=12143 ----
    alpha_ubs = payload.get("alpha_upper_bounds")
    if alpha_ubs is not None:
        if not isinstance(alpha_ubs, dict):
            _add_check(checks, "d.alpha_upper_bounds_type", False, type(alpha_ubs).__name__, "dict mapping d4..d8 to upper bounds on alpha(C_7^d)")
        else:
            for d, rec_m in REQUIRED_RECORDS.items():
                present, raw_ub = _get_dim(alpha_ubs, d)
                if not present:
                    continue
                ub_frac = _parse_exact_fraction(raw_ub)
                ok = ub_frac is not None and ub_frac >= Fraction(rec_m)
                _add_check(
                    checks,
                    f"d.record_consistency.d{d}",
                    ok,
                    {"claimed_ub": raw_ub, "verified_record_M": rec_m},
                    f">= {rec_m} (verified 0-conflict witness in C_7^{{boxtimes {d}}})",
                )

    rate_ub = payload.get("claimed_theta_upper_bound")
    if rate_ub is not None:
        r_frac = _parse_exact_fraction(rate_ub)
        if r_frac is None or r_frac <= 0:
            _add_check(checks, "d.rate_upper_bound_valid", False, rate_ub, "positive finite number")
        else:
            # Must satisfy r^d >= M(d) for all verified records d=4..8
            for d, rec_m in REQUIRED_RECORDS.items():
                lhs = r_frac ** d
                ok = lhs >= Fraction(rec_m)
                _add_check(
                    checks,
                    f"d.rate_consistency.d{d}",
                    ok,
                    {"r_pow_d": float(lhs), "verified_record_M": rec_m, "implied_min_rate": rec_m ** (1.0 / d)},
                    f"r^{d} >= {rec_m}",
                )
            _add_check(
                checks,
                "d.rate_ge_lean_lower_bound",
                r_frac >= THETA_LOWER_LEAN_EXACT,
                {"claimed_ub": float(r_frac), "lean_lb": THETA_LOWER_LEAN},
                f">= {THETA_LOWER_LEAN}",
            )

    if alpha_ubs is None and rate_ub is None:
        warnings.append(
            "No alpha_upper_bounds or claimed_theta_upper_bound supplied; "
            "record consistency M(4)>=108..M(8)>=12143 cannot be enforced on Gate v8 minimal schema alone."
        )

    failed = [c["id"] for c in checks if not c["passed"]]
    return {
        "passed": len(failed) == 0,
        "failed_checks": failed,
        "warnings": warnings,
        "checks": checks,
    }


def run_adversarial_selftests() -> dict[str, Any]:
    """Run deterministic adversarial fixtures testing every clause (a), (b), (c), (d)."""
    base_good = {
        "species": "species1",
        "metric_name": "synthetic_audit_fixture",
        "direction": "higher_is_better",
        "values": {"d4": 0.05, "d5": 0.02, "d6": 0.01, "d7": 0.005},
        "c5_control": {"d4": 0.0, "d5": 0.0, "d6": 0.0, "d7": 0.0},
        "is_certified_all_coords": True,
        "assumes_irrational_integer_size": False,
        "integer_M_values": {"d4": 122, "d5": 402, "d6": 1334, "d7": 4425, "d8": 14677},
        "alpha_upper_bounds": {"d4": 121, "d5": 401, "d6": 1333, "d7": 4424, "d8": 14676},
        "claimed_theta_upper_bound": 3.29,
    }

    cases: list[tuple[str, dict[str, Any], bool, str | None]] = [
        ("valid_full_payload", base_good, True, None),
        (
            "irrational_float_M_rejected",
            dict(base_good, integer_M_values={"d4": 121.1489, "d5": 401.9317, "d6": 1333.4757, "d7": 4424.0286}),
            False,
            "a.integer_M.d4",
        ),
        (
            "bool_M_rejected",
            dict(base_good, integer_M_values={"d4": True, "d5": 402, "d6": 1334, "d7": 4425}),
            False,
            "a.integer_M.d4",
        ),
        (
            "out_of_range_M_rejected",
            dict(base_good, integer_M_values={"d4": 2402, "d5": 402, "d6": 1334, "d7": 4425}),
            False,
            "a.integer_M.d4",
        ),
        (
            "irrational_flag_true_rejected",
            dict(base_good, assumes_irrational_integer_size=True),
            False,
            "a.no_irrational_size_assumption",
        ),
        (
            "uncertified_coords_rejected",
            dict(base_good, is_certified_all_coords=False),
            False,
            "a.certified_all_coords",
        ),
        (
            "c5_positive_leak_1p1e9_rejected",
            dict(base_good, c5_control={"d4": 0.0, "d5": "1.1e-9", "d6": 0.0, "d7": 0.0}),
            False,
            "b.c5_null_separation",
        ),
        (
            "c5_exact_1e9_boundary_passes",
            dict(base_good, c5_control={"d4": "1e-9", "d5": "1e-9", "d6": "1e-9", "d7": "1e-9"}),
            True,
            None,
        ),
        (
            "c5_negative_passes_with_warning",
            dict(base_good, c5_control={"d4": -0.05, "d5": -0.05, "d6": -0.05, "d7": -0.05}),
            True,
            None,
        ),
        (
            "c5_missing_d7_rejected",
            dict(base_good, c5_control={"d4": 0.0, "d5": 0.0, "d6": 0.0}),
            False,
            "b.c5_control_present",
        ),
        (
            "c5_nan_rejected",
            dict(base_good, c5_control={"d4": 0.0, "d5": float("nan"), "d6": 0.0, "d7": 0.0}),
            False,
            "b.c5_control_present",
        ),
        (
            "local_decay_equality_d5_rejected",
            dict(base_good, values={"d4": 0.05, "d5": str(Fraction(3, 7) ** 5), "d6": 0.01, "d7": 0.005}),
            False,
            "c.beats_local_decay.d5",
        ),
        (
            "local_decay_submargin_d6_rejected",
            dict(base_good, values={"d4": 0.05, "d5": 0.02, "d6": str(Fraction(3, 7) ** 6 * (1 + Fraction(5, 10**10))), "d7": 0.005}),
            False,
            "c.beats_local_decay.d6",
        ),
        (
            "local_decay_equality_d7_rejected",
            dict(base_good, values={"d4": 0.05, "d5": 0.02, "d6": 0.01, "d7": str(Fraction(3, 7) ** 7)}),
            False,
            "c.beats_local_decay.d7",
        ),
        (
            "stale_d6_1109_trap_rejected",
            dict(base_good, alpha_upper_bounds={"d4": 121, "d5": 401, "d6": 1117, "d7": 4424, "d8": 14676}),
            False,
            "d.record_consistency.d6",
        ),
        (
            "stale_d7_3670_trap_rejected",
            dict(base_good, alpha_upper_bounds={"d4": 121, "d5": 401, "d6": 1333, "d7": 3685, "d8": 14676}),
            False,
            "d.record_consistency.d7",
        ),
        (
            "below_d8_12143_rejected",
            dict(base_good, alpha_upper_bounds={"d4": 121, "d5": 401, "d6": 1333, "d7": 4424, "d8": 12142}),
            False,
            "d.record_consistency.d8",
        ),
        (
            "below_d4_108_rejected",
            dict(base_good, alpha_upper_bounds={"d4": 107, "d5": 401, "d6": 1333, "d7": 4424, "d8": 14676}),
            False,
            "d.record_consistency.d4",
        ),
        (
            "below_d5_367_rejected",
            dict(base_good, alpha_upper_bounds={"d4": 121, "d5": 366, "d6": 1333, "d7": 4424, "d8": 14676}),
            False,
            "d.record_consistency.d5",
        ),
        (
            "exact_record_ub_passes",
            dict(base_good, alpha_upper_bounds=dict(REQUIRED_RECORDS)),
            True,
            None,
        ),
        (
            "rate_below_d8_record_rejected",
            dict(base_good, claimed_theta_upper_bound=3.23),
            False,
            "d.rate_consistency.d8",
        ),
        (
            "rate_below_lean_lb_rejected",
            dict(base_good, claimed_theta_upper_bound=3.2588),
            False,
            "d.rate_ge_lean_lower_bound",
        ),
        (
            "disguised_3_7_decay_warns",
            dict(
                base_good,
                values={
                    "d4": str(Fraction(3, 7) ** 4 * Fraction(101, 100)),
                    "d5": str(Fraction(3, 7) ** 5 * Fraction(101, 100)),
                    "d6": str(Fraction(3, 7) ** 6 * Fraction(101, 100)),
                    "d7": str(Fraction(3, 7) ** 7 * Fraction(101, 100)),
                },
            ),
            True,
            None,
        ),
    ]

    outcomes = []
    passed_count = 0
    for name, payload, expect_pass, expect_fail_id in cases:
        res = audit_species1_payload(payload)
        ok = res["passed"] is expect_pass
        if expect_fail_id is not None:
            ok = ok and (expect_fail_id in res["failed_checks"])
        if name == "c5_negative_passes_with_warning":
            ok = ok and any("Two-sided null warning" in w for w in res["warnings"])
        if name == "disguised_3_7_decay_warns":
            ok = ok and any("Decay-slope warning" in w for w in res["warnings"])
        if ok:
            passed_count += 1
        outcomes.append({
            "case": name,
            "ok": ok,
            "expected_pass": expect_pass,
            "actual_pass": res["passed"],
            "expected_fail_id": expect_fail_id,
            "failed_checks": res["failed_checks"],
            "warnings_count": len(res["warnings"]),
        })

    return {
        "passed": passed_count,
        "total": len(cases),
        "all_ok": passed_count == len(cases),
        "cases": outcomes,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-json", type=Path, help="Audit a single Species-1 output JSON file.")
    parser.add_argument("--json-out", type=Path, default=SCRIPT_DIR / "output.json", help="Output JSON path.")
    args = parser.parse_args(argv)

    if args.check_json is not None:
        payload = json.loads(args.check_json.read_text(encoding="utf-8"))
        report = audit_species1_payload(payload)
        print(json.dumps(report, indent=2, sort_keys=True))
        return 0 if report["passed"] else 2

    field_info = certify_vartheta_c7_field_analysis()
    c5_controls = verify_c5_tight_controls()
    records = verify_staged_records(field_info)
    selftests = run_adversarial_selftests()

    gate_v8_gaps = [
        "Gate v8 checks self-declared assumes_irrational_integer_size=false but does not validate integer_M_values (type/bounds).",
        "Gate v8 enforces one-sided c5_control <= 1e-9, so large negative C_5@sqrt(5) controls pass silently without a two-sided warning.",
        "Gate v8 does not enforce consistency with verified record codes M(4)>=108, M(5)>=367, M(6)>=1118 (not 1109), M(7)>=3686 (not 3670), M(8)>=12143.",
        "Gate v8 converts float margins via Fraction(str(float(x))) instead of accepting exact rational strings or IEEE-754 Fraction(x).",
        "Gate v8 checks finite beats of (3/7)^d at d=5,6,7 without a decay-slope diagnostic catching c*(3/7)^d scaling.",
    ]

    output = {
        "agent": "r2_p6_w14",
        "pod": "pod6_redteam",
        "role": "Audit protocol: Species 1 integer-M & C5-null checker",
        "python_version": sys.version.split()[0],
        "overall_ok": bool(
            field_info["all_d_irrationality_proof"]["verified"]
            and c5_controls["all_ok"]
            and records["all_verified"]
            and selftests["all_ok"]
        ),
        "exact_baselines": {
            f"3_7_pow_{d}": {
                "exact": str(Fraction(3, 7) ** d),
                "float": float(Fraction(3, 7) ** d),
                "required_strict_beat_1e9": float(Fraction(3, 7) ** d * (1 + STRICT_MARGIN)),
            }
            for d in (4, 5, 6, 7)
        },
        "a_algebraic_irrationality": field_info,
        "b_c5_tight_controls": c5_controls,
        "d_staged_record_verification": records,
        "adversarial_selftests": selftests,
        "gate_v8_gaps_identified": gate_v8_gaps,
    }

    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    print(json.dumps({
        "overall_ok": output["overall_ok"],
        "all_d_irrational_verified": field_info["all_d_irrationality_proof"]["verified"],
        "c5_tight_controls_ok": c5_controls["all_ok"],
        "staged_records_verified": records["verified_records"],
        "staged_records_all_ok": records["all_verified"],
        "selftests": f"{selftests['passed']}/{selftests['total']}",
        "output_path": str(args.json_out),
    }, indent=2))
    return 0 if output["overall_ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
