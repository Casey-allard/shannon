#!/usr/bin/env python3
"""p6-w13 high-precision audit of the frozen Species-1/2 gate constants.

Standard library only (decimal, fractions, math, json, subprocess, tempfile).
Computes sqrt(5), pi, cos(pi/7), vartheta(C7), 1+sec(pi/7) to >=55 certified
decimal digits (explicit alternating-series remainder bounds), compares the
binary64 constants actually formed in checks/verify_candidate.py against those
truths (signed error, ULP error, above/below), and probes the shared verifier
as a black box in a TemporaryDirectory for explicit boundary witnesses.

Run from the repository root:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        python3 -B -W error <this-dir>/script.py > <this-dir>/output.json
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from decimal import Decimal, localcontext, ROUND_HALF_EVEN
from fractions import Fraction
from pathlib import Path

AGENT = "p6-w13"
POD = "pod6_redteam"

WORK_PREC = 240          # working decimal digits
SERIES_EPS_EXP = -150    # stop series when first omitted term < 10^-150
OUT_DIGITS = 60          # digits printed after the decimal point

CAMPAIGN_REL = Path(
    "research/08_open_exploration/"
    "2026-12-20_2026-12-20_144agent-global-tournament"
)


def find_repo_root() -> Path:
    starts = [Path(__file__).resolve().parent, Path.cwd().resolve()]
    seen: set[Path] = set()
    for start in starts:
        for cand in (start, *start.parents):
            if cand in seen:
                continue
            seen.add(cand)
            if (cand / "lakefile.toml").is_file():
                return cand
    raise RuntimeError("repository root containing lakefile.toml not found")


def fmt_fixed(x: Decimal, digits: int = OUT_DIGITS) -> str:
    return format(x, f".{digits}f")


def fmt_sci(x: Decimal, digits: int = 24) -> str:
    if x == 0:
        return "0"
    return format(x, f".{digits}E")


def fmt_ulps(x: Decimal) -> str:
    return format(x, ".12f")


def main() -> int:
    repo_root = find_repo_root()
    verifier = repo_root / CAMPAIGN_REL / "checks" / "verify_candidate.py"
    if not verifier.is_file():
        raise RuntimeError(f"shared verifier not found: {verifier}")
    verifier_sha256 = hashlib.sha256(verifier.read_bytes()).hexdigest()

    with localcontext() as ctx:
        ctx.prec = WORK_PREC
        ctx.rounding = ROUND_HALF_EVEN

        one = Decimal(1)
        eps = Decimal(10) ** SERIES_EPS_EXP
        round_guard = Decimal(10) ** (-(WORK_PREC - 20))

        # ------------------------------------------------------------------
        # 1. Certified high-precision constants (stdlib decimal only)
        # ------------------------------------------------------------------
        def atan_inv(n: int) -> tuple[Decimal, Decimal]:
            """atan(1/n) by its alternating series, with remainder bound.

            For 0 < x < 1 the terms x^(2k+1)/(2k+1) decrease monotonically, so
            the remainder after the term of index N-1 is bounded by the
            magnitude of the first omitted term x^(2N+1)/(2N+1).
            """
            x = one / Decimal(n)
            x2 = x * x
            term = x                       # x^(2k+1), k = 0
            total = Decimal(0)
            k = 0
            sign = 1
            while True:
                add = term / Decimal(2 * k + 1)
                total = total + add if sign > 0 else total - add
                k += 1
                term = term * x2
                bound = term / Decimal(2 * k + 1)  # first omitted term
                if bound < eps:
                    return total, bound
                sign = -sign

        a5, r5 = atan_inv(5)
        a239, r239 = atan_inv(239)
        # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
        pi_dec = Decimal(16) * a5 - Decimal(4) * a239
        pi_err = Decimal(16) * r5 + Decimal(4) * r239 + round_guard

        # cos(pi/7) by Taylor series: cos x = sum (-1)^k x^(2k)/(2k)!.
        # For x = pi/7 < 1 the term magnitudes decrease from k=1; the remainder
        # after term k is bounded by |term_{k+1}| (alternating series).
        x7 = pi_dec / Decimal(7)
        term = one
        cos_dec = one
        k = 0
        while True:
            k += 1
            term = -(term * x7 * x7) / Decimal((2 * k - 1) * (2 * k))
            cos_dec += term
            if abs(term) < eps:
                ratio = (x7 * x7) / Decimal((2 * k + 1) * (2 * k + 2))
                cos_rem = abs(term) * ratio  # = |first omitted term|
                break
        cos_err = pi_err / Decimal(7) + cos_rem + round_guard

        v_dec = Decimal(7) * cos_dec / (one + cos_dec)
        v_err = Decimal(2) * cos_err + round_guard
        comp_dec = one + one / cos_dec
        comp_err = Decimal(2) * cos_err + round_guard
        comp_from_7_over_v = Decimal(7) / v_dec
        identity_residual = comp_from_7_over_v - comp_dec

        # sqrt(5) by Newton iteration from 2, with |x - sqrt5| <= |x^2-5|/4.
        s = Decimal(2)
        for _ in range(300):
            s_next = (s + Decimal(5) / s) / Decimal(2)
            if s_next == s:
                s = s_next
                break
            s = s_next
            if abs(s * s - Decimal(5)) < Decimal(10) ** (-(WORK_PREC - 20)):
                break
        sqrt5_dec = s
        sqrt5_delta = abs(s * s - Decimal(5)) + round_guard
        sqrt5_err = sqrt5_delta / Decimal(4)

        # ------------------------------------------------------------------
        # 2. Exact rational (3/7)^d, d = 1..7
        # ------------------------------------------------------------------
        baseline_truth: dict[int, Decimal] = {}
        baseline_frac: dict[int, Fraction] = {}
        for d in range(1, 8):
            fr = Fraction(3, 7) ** d
            baseline_frac[d] = fr
            baseline_truth[d] = Decimal(fr.numerator) / Decimal(fr.denominator)

        # ------------------------------------------------------------------
        # 3. Binary64 constants exactly as formed in verify_candidate.py
        # ------------------------------------------------------------------
        SQRT5_F = math.sqrt(5.0)
        COS_F = math.cos(math.pi / 7.0)
        VARTHETA_F = 7.0 * COS_F / (1.0 + COS_F)      # line 22
        COMP_F = 7.0 / VARTHETA_F                     # line 23
        DIRECT_COMP_F = 1.0 + 1.0 / COS_F             # literal 1+sec(pi/7)
        baseline_f: dict[int, float] = {d: (3.0 / 7.0) ** d for d in range(1, 8)}

        def float_vs_decimal(f: float, truth: Decimal) -> dict:
            fd = Decimal.from_float(f)
            err = fd - truth
            ulp = Decimal.from_float(math.ulp(f))
            ulps = err / ulp
            rel = err / truth
            return {
                "repr": repr(f),
                "hex": f.hex(),
                "exact_decimal": str(fd),
                "exact_decimal_30": format(fd, ".30f"),
                "signed_error": fmt_sci(err, 24),
                "signed_error_ulps": fmt_ulps(ulps),
                "relative_error": fmt_sci(rel, 12),
                "ulp_size": fmt_sci(ulp, 12),
                "direction": (
                    "above_true" if err > 0 else
                    "below_true" if err < 0 else "equal_true"
                ),
            }

        def nearest_float_to(truth: Decimal) -> float:
            f0 = float(truth)
            cands = sorted({
                math.nextafter(f0, -math.inf),
                f0,
                math.nextafter(f0, math.inf),
            })
            return min(cands, key=lambda z: abs(Decimal.from_float(z) - truth))

        sqrt5_info = float_vs_decimal(SQRT5_F, sqrt5_dec)
        v_info = float_vs_decimal(VARTHETA_F, v_dec)
        comp_info = float_vs_decimal(COMP_F, comp_dec)
        direct_info = float_vs_decimal(DIRECT_COMP_F, comp_dec)

        nearest_sqrt = nearest_float_to(sqrt5_dec)
        nearest_v = nearest_float_to(v_dec)
        nearest_comp = nearest_float_to(comp_dec)

        ulp_v = Decimal.from_float(math.ulp(VARTHETA_F))
        ulp_comp = Decimal.from_float(math.ulp(COMP_F))

        # ------------------------------------------------------------------
        # 4. Baseline float-vs-exact audit, d = 1..7
        # ------------------------------------------------------------------
        baseline_entries: dict[str, dict] = {}
        for d in range(1, 8):
            bf = baseline_f[d]
            truth = baseline_truth[d]
            info = float_vs_decimal(bf, truth)
            nxt = math.nextafter(bf, math.inf)
            nxt_le_true = Decimal.from_float(nxt) <= truth

            # largest binary64 <= truth
            floor_f = float(truth)
            while Decimal.from_float(floor_f) > truth:
                floor_f = math.nextafter(floor_f, -math.inf)
            while Decimal.from_float(math.nextafter(floor_f, math.inf)) <= truth:
                floor_f = math.nextafter(floor_f, math.inf)

            # count floats x with bf < x <= truth (all pass the strict gate
            # comparison x > bf yet do not strictly beat (3/7)^d)
            count = 0
            y = bf
            while True:
                y = math.nextafter(y, math.inf)
                if y == math.inf:
                    break
                if Decimal.from_float(y) <= truth:
                    count += 1
                else:
                    break

            fr = baseline_frac[d]
            baseline_entries[str(d)] = {
                "d": d,
                "exact_fraction": f"{fr.numerator}/{fr.denominator}",
                "exact_decimal_60": fmt_fixed(truth, OUT_DIGITS),
                "gate_baseline_float_repr": repr(bf),
                "gate_baseline_float_hex": bf.hex(),
                "gate_baseline_float_exact_decimal": str(Decimal.from_float(bf)),
                "signed_error": info["signed_error"],
                "signed_error_ulps": info["signed_error_ulps"],
                "relative_error": info["relative_error"],
                "direction": info["direction"],
                "gated_at_d_5_6_7": d in (5, 6, 7),
                "nextafter_up_repr": repr(nxt),
                "nextafter_up_le_exact_truth": bool(nxt_le_true),
                "largest_float_le_exact_truth_repr": repr(floor_f),
                "invalid_floats_passing_count": count,
                "invalid_passing_float_interval": (
                    f"({repr(bf)}, {repr(floor_f)}]" if count else "empty"
                ),
            }

        constants_60 = {
            "digits_after_decimal_point": OUT_DIGITS,
            "sqrt5": fmt_fixed(sqrt5_dec),
            "pi": fmt_fixed(pi_dec),
            "cos_pi_over_7": fmt_fixed(cos_dec),
            "vartheta_C7": fmt_fixed(v_dec),
            "vartheta_Cbar7_1_plus_sec": fmt_fixed(comp_dec),
            "7_over_vartheta_C7": fmt_fixed(comp_from_7_over_v),
        }

        rigor = {
            "work_precision_digits": WORK_PREC,
            "series_stop_threshold": "1e-150",
            "rounding_guard": fmt_sci(round_guard, 6),
            "pi_abs_error_upper_bound": fmt_sci(pi_err, 6),
            "cos_pi_over_7_abs_error_upper_bound": fmt_sci(cos_err, 6),
            "sqrt5_abs_error_upper_bound": fmt_sci(sqrt5_err, 6),
            "vartheta_C7_abs_error_upper_bound": fmt_sci(v_err, 6),
            "vartheta_Cbar7_abs_error_upper_bound": fmt_sci(comp_err, 6),
            "conclusion": (
                "all quoted 60-digit decimals are accurate to more than 55 "
                "digits by these explicit alternating-series / Newton bounds"
            ),
        }

        # ------------------------------------------------------------------
        # 5. The two identities at high precision and at float level
        # ------------------------------------------------------------------
        identity = {
            "algebraic_proof": (
                "with c = cos(pi/7) > 0: 7/vartheta(C7) = 7*(1+c)/(7*c) "
                "= (1+c)/c = 1 + 1/c = 1 + sec(pi/7), exactly"
            ),
            "numeric_50_digit_agreement": bool(
                abs(identity_residual) < Decimal(10) ** (-55)
            ),
            "residual_7_over_vartheta_minus_1_plus_sec": fmt_sci(
                identity_residual, 12
            ),
            "vartheta_C7_60": fmt_fixed(v_dec),
            "1_plus_sec_60": fmt_fixed(comp_dec),
            "7_over_vartheta_60": fmt_fixed(comp_from_7_over_v),
        }

        float_identity = {
            "gate_VARTHETA_C7_repr": repr(VARTHETA_F),
            "gate_VARTHETA_C7_COMP_repr": repr(COMP_F),
            "direct_1_plus_1_over_cos_repr": repr(DIRECT_COMP_F),
            "direct_minus_gate_in_ulp": fmt_ulps(
                (Decimal.from_float(DIRECT_COMP_F) - Decimal.from_float(COMP_F))
                / ulp_comp
            ),
            "gate_COMP_minus_true_ulp": comp_info["signed_error_ulps"],
            "direct_COMP_minus_true_ulp": direct_info["signed_error_ulps"],
            "gate_COMP_equals_nearest_float_to_true": bool(
                COMP_F == nearest_comp
            ),
            "direct_COMP_equals_nearest_float_to_true": bool(
                DIRECT_COMP_F == nearest_comp
            ),
            "VARTHETA_C7_equals_nearest_float_to_true": bool(
                VARTHETA_F == nearest_v
            ),
            "nearest_float_to_true_vartheta_repr": repr(nearest_v),
            "gate_VARTHETA_C7_is_ulp_distance_from_nearest": fmt_ulps(
                (Decimal.from_float(VARTHETA_F)
                 - Decimal.from_float(nearest_v)) / ulp_v
            ),
            "map_and_brief_literal_3_3176672073940954_equals_nextafter_down": bool(
                3.3176672073940954 == math.nextafter(VARTHETA_F, -math.inf)
            ),
            "sqrt5_equals_nearest_float_to_true": bool(SQRT5_F == nearest_sqrt),
        }

        # ------------------------------------------------------------------
        # 6. Boundary-lattice analysis of the strict checks
        # ------------------------------------------------------------------
        c7_fn = math.nextafter(VARTHETA_F, -math.inf)
        c7_fn_dec = Decimal.from_float(c7_fn)
        c7_mid = (
            Decimal.from_float(c7_fn) + Decimal.from_float(VARTHETA_F)
        ) / Decimal(2)
        c7_boundary = {
            "gate_threshold_repr": repr(VARTHETA_F),
            "gate_threshold_minus_true_ulp": v_info["signed_error_ulps"],
            "gate_threshold_direction": v_info["direction"],
            "largest_passing_float_repr": repr(c7_fn),
            "largest_passing_float_minus_true_ulp": fmt_ulps(
                (c7_fn_dec - v_dec) / ulp_v
            ),
            "largest_passing_float_direction": (
                "below_true" if c7_fn_dec < v_dec else "above_or_equal_true"
            ),
            "every_float_passing_x_lt_gate_is_below_true": bool(c7_fn_dec < v_dec),
            "no_float_in_invalid_interval_true_to_gate_threshold": bool(
                c7_fn_dec < v_dec < Decimal.from_float(VARTHETA_F)
                and math.nextafter(c7_fn, math.inf) == VARTHETA_F
            ),
            "nextafter_down_satisfies_gate_strict_lt": bool(c7_fn < VARTHETA_F),
            "nextafter_down_is_ge_true_vartheta": bool(c7_fn_dec >= v_dec),
            "nextafter_down_is_below_true_vartheta": bool(c7_fn_dec < v_dec),
            "sub_ulp_rounding_window_above_true_ulp": fmt_ulps(
                (c7_mid - v_dec) / ulp_v
            ),
            "conclusion": (
                "gate threshold is +0.9588 ULP above true vartheta, but the "
                "adjacent lower float is -0.0412 ULP below true; the strict "
                "float check has no misclassified binary64 input"
            ),
        }

        cb_thr = COMP_F
        cb_up = math.nextafter(COMP_F, math.inf)
        cb_down = math.nextafter(COMP_F, -math.inf)
        cb_thr_dec = Decimal.from_float(cb_thr)
        cb_up_dec = Decimal.from_float(cb_up)
        cb_mid = (cb_thr_dec + cb_up_dec) / Decimal(2)
        cbar_boundary = {
            "gate_threshold_repr": repr(cb_thr),
            "gate_threshold_minus_true_ulp": comp_info["signed_error_ulps"],
            "gate_threshold_direction": comp_info["direction"],
            "smallest_passing_float_repr": repr(cb_up),
            "smallest_passing_float_minus_true_ulp": fmt_ulps(
                (cb_up_dec - comp_dec) / ulp_comp
            ),
            "smallest_passing_float_direction": (
                "above_true" if cb_up_dec > comp_dec else "below_or_equal_true"
            ),
            "every_float_passing_x_gt_gate_is_above_true": bool(
                cb_up_dec > comp_dec
            ),
            "no_float_in_invalid_interval_gate_threshold_to_true": bool(
                cb_thr_dec < comp_dec < cb_up_dec
                and math.nextafter(cb_thr, math.inf) == cb_up
            ),
            "threshold_equals_nearest_float_to_true": bool(
                cb_thr == nearest_comp
            ),
            "direct_1_plus_sec_float_equals_nextafter_up": bool(
                DIRECT_COMP_F == cb_up
            ),
            "sub_ulp_rounding_window_of_valid_values_rejected_ulp": fmt_ulps(
                (cb_mid - comp_dec) / ulp_comp
            ),
            "conclusion": (
                "gate threshold is -0.3972 ULP below true 1+sec(pi/7); the "
                "next float up is +0.6028 ULP above true, so the strict "
                "float check has no misclassified binary64 input"
            ),
        }

        # Sanity assertions on the exact lattice facts used above
        assert c7_fn_dec < v_dec < Decimal.from_float(VARTHETA_F)
        assert cb_thr_dec < comp_dec < cb_up_dec
        assert c7_fn == 3.3176672073940954
        assert COMP_F == 2.109916264174742
        assert DIRECT_COMP_F == 2.1099162641747427
        assert DIRECT_COMP_F == cb_up
        assert cb_up == math.nextafter(COMP_F, math.inf)
        assert not cb_up_dec <= comp_dec

        # ------------------------------------------------------------------
        # 7. Tolerance windows: explicit witnesses and widths
        # ------------------------------------------------------------------
        kbar_witnesses = {}
        for m in (2, 3, 4):
            w = m - 5e-13
            wd = Decimal.from_float(w)
            deficit = Decimal(m) - wd
            assert 0 < deficit < Decimal("1e-12")
            kbar_witnesses[str(m)] = {
                "float_repr": repr(w),
                "signed_gap_from_m": fmt_sci(wd - Decimal(m), 12),
                "passes_gate_tolerance": bool(w >= m - 1e-12),
                "violates_exact_bound": bool(wd < Decimal(m)),
            }

        c5_threshold_float = SQRT5_F - 1e-12
        c5_threshold_dec = Decimal.from_float(c5_threshold_float)
        c5_invalid_float = float(sqrt5_dec - Decimal("5e-13"))
        c5_invalid_dec = Decimal.from_float(c5_invalid_float)
        assert c5_invalid_dec < sqrt5_dec
        assert c5_invalid_float >= c5_threshold_float
        c5_tol = {
            "tolerance": "1e-12",
            "gate_lower_threshold_float_repr": repr(c5_threshold_float),
            "gate_lower_threshold_float_exact_decimal": str(c5_threshold_dec),
            "true_sqrt5": fmt_fixed(sqrt5_dec),
            "invalid_window_width_true_minus_threshold": fmt_sci(
                sqrt5_dec - c5_threshold_dec, 12
            ),
            "invalid_window_relative_width": fmt_sci(
                (sqrt5_dec - c5_threshold_dec) / sqrt5_dec, 12
            ),
            "witness_repr": repr(c5_invalid_float),
            "witness_below_true_sqrt5_by": fmt_sci(
                sqrt5_dec - c5_invalid_dec, 12
            ),
            "witness_passes_threshold": bool(c5_invalid_float >= c5_threshold_float),
            "witness_violates_exact_sqrt5_lower_bound": bool(
                c5_invalid_dec < sqrt5_dec
            ),
        }

        # Submultiplicativity witnesses: one ULP above the exact product.
        c5_sq_excess_witness = math.nextafter(2.3 * 2.3, math.inf)
        assert Fraction.from_float(c5_sq_excess_witness) > (
            Fraction.from_float(2.3) * Fraction.from_float(2.3)
        )

        c7_duality_case = 3.3
        cbar_duality_case = (7.0 - 5e-10) / 3.3
        duality_exact_prod = (
            Fraction.from_float(c7_duality_case)
            * Fraction.from_float(cbar_duality_case)
        )
        duality_deficit = Fraction(7) - duality_exact_prod
        assert Fraction(0) < duality_deficit < Fraction(1, 10 ** 9)
        assert Decimal.from_float(cbar_duality_case) > comp_dec

        # ------------------------------------------------------------------
        # 8. Shared-gate black-box probes in a TemporaryDirectory
        # ------------------------------------------------------------------
        NUMERIC_CHECK_IDS = {
            "gate1.validity.Kbar_2",
            "gate1.validity.Kbar_3",
            "gate1.validity.Kbar_4",
            "gate1.submultiplicative.C5_sq",
            "gate1.submultiplicative.C7_sq",
            "gate1.submultiplicative.C7_x_Cbar7",
            "gate2.C5",
            "gate3.C7_below_vartheta",
            "gate3.Cbar7_above_vartheta",
            "complement_duality.C7_Cbar7",
            "species1.beats_local_decay.d5",
            "species1.beats_local_decay.d6",
            "species1.beats_local_decay.d7",
            "advisory.d4_above_local_decay",
        }

        def valid_s2() -> dict[str, float]:
            c5 = SQRT5_F
            c7 = 3.29
            cb = 2.2
            return {
                "Kbar_2": 2.0,
                "Kbar_3": 3.0,
                "Kbar_4": 4.0,
                "C5": c5,
                "C7": c7,
                "Cbar7": cb,
                "C5_sq": c5 * c5,
                "C7_sq": c7 * c7,
                "C7_x_Cbar7": c7 * cb,
            }

        def valid_s1() -> dict[str, float]:
            out = {}
            for d in (4, 5, 6, 7):
                truth = baseline_truth[d]
                val = float(truth * Decimal("1.01"))
                assert Decimal.from_float(val) > truth
                out[f"d{d}"] = val
            return out

        cases: list[dict] = []
        observed_by_case: dict[str, dict] = {}

        def run_gate_case(
            tmp_root: Path,
            name: str,
            species: str,
            values: dict[str, float],
            expected_passed: bool,
            expected_failed: list[str] | None = None,
            note: str = "",
        ) -> dict:
            case_dir = tmp_root / name
            case_dir.mkdir(parents=True, exist_ok=True)
            if species == "species2":
                payload = {
                    "species": "species2",
                    "candidate_id": name,
                    "values": values,
                }
            else:
                payload = {
                    "species": "species1",
                    "candidate_id": name,
                    "metric_name": "synthetic_margin",
                    "direction": "higher_is_better",
                    "values": values,
                }
            eval_src = (
                "import json\n"
                f"payload = json.loads({json.dumps(payload)!r})\n"
                "print(json.dumps(payload, sort_keys=True))\n"
            )
            (case_dir / "evaluate.py").write_text(eval_src, encoding="utf-8")
            manifest = {
                "candidate_id": name,
                "species": species,
                "claim": (
                    "Synthetic p6-w13 gate boundary probe; no mathematical "
                    "candidate or bound is claimed."
                ),
                "definitions": (
                    "Synthetic numerical table used only to probe the frozen "
                    "shared verifier's numerical boundary behavior."
                ),
                "script": "evaluate.py",
                "source": {"pod": POD, "agent": AGENT},
                "novelty": {
                    "closest_buckets": [3, 27],
                    "why_not_any_closed_bucket": (
                        "Not a mechanism or bound proposal; this is a "
                        "synthetic boundary probe of the frozen gate's "
                        "numerical thresholds only."
                    ),
                    "prior_art_queries": ["p6-w13 gate constant precision audit"],
                },
            }
            manifest_path = case_dir / "manifest.json"
            manifest_path.write_text(
                json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
            )
            result_path = case_dir / "gate_result.json"
            env = dict(os.environ)
            env["CUDA_VISIBLE_DEVICES"] = ""
            env["PYTHONDONTWRITEBYTECODE"] = "1"
            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    "-W",
                    "error",
                    str(verifier),
                    "--manifest",
                    str(manifest_path),
                    "--json-out",
                    str(result_path),
                ],
                cwd=str(repo_root),
                env=env,
                capture_output=True,
                text=True,
                timeout=180,
                check=False,
            )
            assert result_path.is_file(), (
                f"gate produced no result for {name}: rc={proc.returncode} "
                f"stderr={proc.stderr!r}"
            )
            res = json.loads(result_path.read_text(encoding="utf-8"))
            assert res.get("run", {}).get("exit_code") == 0, (
                f"evaluator did not exit 0 for {name}: {res.get('run')}"
            )
            failed = list(res.get("failed_checks", []))
            if expected_failed is not None:
                assert failed == expected_failed, (
                    f"{name}: failed_checks {failed} != expected {expected_failed}"
                )
            else:
                assert res.get("passed") is expected_passed, (
                    f"{name}: passed={res.get('passed')} expected {expected_passed}"
                )
            assert res.get("passed") is expected_passed
            numeric_observed = {}
            for chk in res.get("checks", []):
                if chk["id"] in NUMERIC_CHECK_IDS:
                    numeric_observed[chk["id"]] = chk["observed"]
            observed_by_case[name] = numeric_observed
            row = {
                "name": name,
                "species": species,
                "note": note,
                "submitted_values": values,
                "expected_passed": expected_passed,
                "gate_passed": bool(res.get("passed")),
                "gate_exit_code": proc.returncode,
                "evaluator_exit_code": res["run"]["exit_code"],
                "failed_checks": failed,
                "checks_id_passed": [
                    {"id": c["id"], "passed": c["passed"]}
                    for c in res.get("checks", [])
                ],
                "numeric_checks_observed": numeric_observed,
            }
            cases.append(row)
            return res

        with tempfile.TemporaryDirectory(prefix="p6w13_gate_") as td:
            tmp_root = Path(td)

            # --- Species-2 control
            run_gate_case(
                tmp_root, "s2_control_valid", "species2", valid_s2(), True,
                note="All Species-2 values are comfortably valid.",
            )

            # --- C7 strict boundary
            vals = valid_s2()
            vals.update({
                "C7": VARTHETA_F,
                "C7_sq": VARTHETA_F * VARTHETA_F,
                "C7_x_Cbar7": VARTHETA_F * vals["Cbar7"],
            })
            run_gate_case(
                tmp_root, "s2_C7_eq_gate_float_threshold", "species2", vals,
                False, ["gate3.C7_below_vartheta"],
                note="C7 equals the gate's VARTHETA_C7 float; strict < fails.",
            )

            vals = valid_s2()
            vals.update({
                "C7": c7_fn,
                "C7_sq": c7_fn * c7_fn,
                "C7_x_Cbar7": c7_fn * vals["Cbar7"],
            })
            run_gate_case(
                tmp_root, "s2_C7_nextafter_down_passes", "species2", vals,
                True,
                note=(
                    "C7 = nextafter(VARTHETA_C7,-inf) = 3.3176672073940954; "
                    "passes gate strictly and is truly below vartheta."
                ),
            )

            # --- Cbar7 strict boundary
            vals = valid_s2()
            vals.update({
                "C7": c7_fn,
                "Cbar7": COMP_F,
                "C7_sq": c7_fn * c7_fn,
                "C7_x_Cbar7": c7_fn * COMP_F,
            })
            run_gate_case(
                tmp_root, "s2_Cbar7_eq_gate_float_threshold", "species2", vals,
                False, ["gate3.Cbar7_above_vartheta"],
                note="Cbar7 equals the gate's VARTHETA_C7_COMP float; strict > fails.",
            )

            vals = valid_s2()
            vals.update({
                "C7": c7_fn,
                "Cbar7": cb_up,
                "C7_sq": c7_fn * c7_fn,
                "C7_x_Cbar7": c7_fn * cb_up,
            })
            run_gate_case(
                tmp_root, "s2_Cbar7_nextafter_up_passes", "species2", vals,
                True,
                note=(
                    "Cbar7 = nextafter(VARTHETA_C7_COMP,+inf) = "
                    "2.1099162641747427; passes gate strictly and is above "
                    "true 1+sec(pi/7)."
                ),
            )

            # --- tolerance flips
            vals = valid_s2()
            for m in (2, 3, 4):
                vals[f"Kbar_{m}"] = m - 5e-13
            run_gate_case(
                tmp_root, "s2_tol_kbar_invalid_values_pass", "species2", vals,
                True,
                note=(
                    "Kbar_m = m - 5e-13 violates phi(Kbar_m) >= m for m=2,3,4 "
                    "but passes the +-1e-12 validity tolerance."
                ),
            )

            vals = valid_s2()
            vals["C5"] = c5_invalid_float
            vals["C5_sq"] = c5_invalid_float * c5_invalid_float
            run_gate_case(
                tmp_root, "s2_tol_C5_below_sqrt5_passes", "species2", vals,
                True,
                note=(
                    "C5 = sqrt(5) - 5e-13 < sqrt(5) (invalid) but passes "
                    "C5 >= SQRT5 - 1e-12."
                ),
            )

            vals = valid_s2()
            vals["C5"] = 2.3
            vals["C5_sq"] = c5_sq_excess_witness
            run_gate_case(
                tmp_root, "s2_tol_submultiplicative_excess_passes", "species2",
                vals, True,
                note=(
                    "C5_sq is one ULP above the exact product 2.3*2.3, hence "
                    "violates submultiplicativity, but passes the +1e-12 slack."
                ),
            )

            vals = valid_s2()
            vals["C7"] = 3.3
            vals["Cbar7"] = cbar_duality_case
            vals["C7_sq"] = 3.3 * 3.3
            vals["C7_x_Cbar7"] = 3.3 * cbar_duality_case
            run_gate_case(
                tmp_root, "s2_tol_complement_duality_below_7_passes", "species2",
                vals, True,
                note=(
                    "Exact C7*Cbar7 = 7 - 5e-10 < 7 (invalid) but passes "
                    "prod >= 7.0 - 1e-9."
                ),
            )

            # combined all-tolerance-flip witness
            vals = valid_s2()
            for m in (2, 3, 4):
                vals[f"Kbar_{m}"] = m - 5e-13
            vals["C5"] = c5_invalid_float
            vals["C5_sq"] = math.nextafter(
                c5_invalid_float * c5_invalid_float, math.inf
            )
            vals["C7"] = 3.3
            vals["C7_sq"] = math.nextafter(3.3 * 3.3, math.inf)
            vals["Cbar7"] = cbar_duality_case
            vals["C7_x_Cbar7"] = math.nextafter(
                3.3 * cbar_duality_case, math.inf
            )
            # exact invalid checks for the combined witness
            assert Fraction.from_float(vals["C5_sq"]) > (
                Fraction.from_float(vals["C5"]) ** 2
            )
            assert Fraction.from_float(vals["C7_sq"]) > (
                Fraction.from_float(vals["C7"]) ** 2
            )
            assert Fraction.from_float(vals["C7_x_Cbar7"]) > (
                Fraction.from_float(vals["C7"])
                * Fraction.from_float(vals["Cbar7"])
            )
            exact_prod_combined = (
                Fraction.from_float(vals["C7"])
                * Fraction.from_float(vals["Cbar7"])
            )
            assert Fraction(0) < Fraction(7) - exact_prod_combined < Fraction(
                1, 10 ** 9
            )
            run_gate_case(
                tmp_root, "s2_combined_all_tolerance_flips", "species2", vals,
                True,
                note=(
                    "Single candidate with every tolerance-guarded inequality "
                    "violated at once; gate passes."
                ),
            )

            # --- Species-1 control and baselines
            run_gate_case(
                tmp_root, "s1_control_valid", "species1", valid_s1(), True,
                note="All d=4..7 margins are 1% above exact (3/7)^d.",
            )

            vals = valid_s1()
            for d in (5, 6, 7):
                vals[f"d{d}"] = baseline_f[d]
            run_gate_case(
                tmp_root, "s1_eq_gate_float_baseline", "species1", vals,
                False,
                [
                    "species1.beats_local_decay.d5",
                    "species1.beats_local_decay.d6",
                    "species1.beats_local_decay.d7",
                ],
                note="Equality with (3.0/7.0)**d is rejected (strict >).",
            )

            vals = valid_s1()
            for d in (5, 6, 7):
                vals[f"d{d}"] = math.nextafter(baseline_f[d], math.inf)
            run_gate_case(
                tmp_root, "s1_nextafter_up_baseline_invalid_but_passes",
                "species1", vals, True,
                note=(
                    "For d=5,6,7 nextafter((3.0/7.0)**d,+inf) is still <= "
                    "exact (3/7)^d, hence does not strictly beat it, yet "
                    "passes the gate."
                ),
            )

            vals = valid_s1()
            for d in (5, 6, 7):
                vals[f"d{d}"] = float(baseline_truth[d])
            run_gate_case(
                tmp_root, "s1_nearest_float_at_or_below_truth_passes",
                "species1", vals, True,
                note=(
                    "Closest binary64 to exact (3/7)^d is <= exact truth for "
                    "d=5,6,7, so these margins do not strictly beat the exact "
                    "baseline yet pass the gate."
                ),
            )

            vals = valid_s1()
            vals["d4"] = 0.0
            res_d4 = run_gate_case(
                tmp_root, "s1_d4_below_baseline_is_only_advisory",
                "species1", vals, True,
                note=(
                    "d=4 below baseline only appends a passed=True advisory; "
                    "it can never fail the gate."
                ),
            )

            # --- cross-check gate-reported constants against our replication
            reported_v = observed_by_case["s2_C7_eq_gate_float_threshold"][
                "gate3.C7_below_vartheta"
            ]["vartheta"]
            reported_comp = observed_by_case[
                "s2_Cbar7_eq_gate_float_threshold"
            ]["gate3.Cbar7_above_vartheta"]["threshold"]
            reported_baselines = {
                d: observed_by_case["s1_eq_gate_float_baseline"][
                    f"species1.beats_local_decay.d{d}"
                ]["baseline_(3/7)^d"]
                for d in (5, 6, 7)
            }
            # pull required strings from a recorded gate result via the
            # numeric observations' companion metadata is not stored; these
            # are formatted deterministically from our replicated constants.
            gate_cross_check = {
                "verifier_sha256": verifier_sha256,
                "gate_reported_VARTHETA_C7": repr(reported_v),
                "replicated_VARTHETA_C7": repr(VARTHETA_F),
                "replicated_VARTHETA_C7_matches_gate": bool(
                    reported_v == VARTHETA_F
                ),
                "gate_reported_VARTHETA_C7_COMP": repr(reported_comp),
                "replicated_VARTHETA_C7_COMP": repr(COMP_F),
                "replicated_VARTHETA_C7_COMP_matches_gate": bool(
                    reported_comp == COMP_F
                ),
                "gate_reported_baselines_d5_d6_d7": {
                    f"d{d}": repr(reported_baselines[d]) for d in (5, 6, 7)
                },
                "replicated_baselines_match_gate": all(
                    reported_baselines[d] == baseline_f[d] for d in (5, 6, 7)
                ),
                "gate_required_string_sqrt5_16f": format(SQRT5_F, ".16f"),
                "gate_required_string_vartheta_16f": format(
                    VARTHETA_F, ".16f"
                ),
                "gate_required_string_cbar7_16f": format(COMP_F, ".16f"),
                "brief_and_map_literal_vartheta": "3.3176672073940954",
                "brief_literal_equals_nearest_float": bool(
                    nearest_v == 3.3176672073940954
                ),
                "note": (
                    "the gate computes VARTHETA_C7 = 3.317667207394096 and "
                    "formats it .16f as 3.3176672073940958, whereas the "
                    "brief/map literal is the next lower float "
                    "3.3176672073940954 (= correctly rounded nearest)"
                ),
            }
            assert gate_cross_check["replicated_VARTHETA_C7_matches_gate"]
            assert gate_cross_check[
                "replicated_VARTHETA_C7_COMP_matches_gate"
            ]
            assert gate_cross_check["replicated_baselines_match_gate"]
            assert res_d4["passed"] is True

            # collect advisory check presence in the d4 case
            advisory_rows = [
                c for c in cases
                if c["name"] == "s1_d4_below_baseline_is_only_advisory"
            ]
            advisory_present = any(
                c["id"] == "advisory.d4_above_local_decay" and c["passed"]
                for c in advisory_rows[0]["checks_id_passed"]
            )
            assert advisory_present

        # ------------------------------------------------------------------
        # 9. Static inventory of every numeric threshold in the gate
        # ------------------------------------------------------------------
        inventory = [
            {
                "id": "gate1.validity.Kbar_m",
                "verifier_lines": "221-229",
                "comparison": "v[Kbar_m] >= m - 1e-12",
                "m_values": [2, 3, 4],
                "tolerance": "1e-12 absolute",
                "integer_thresholds_exact": True,
                "invalid_value_can_pass": True,
            },
            {
                "id": "gate1.submultiplicative",
                "verifier_lines": "230-243",
                "comparison": "lhs <= rhs + 1e-12",
                "lhs_keys": ["C5_sq", "C7_sq", "C7_x_Cbar7"],
                "tolerance": "1e-12 absolute",
                "invalid_value_can_pass": True,
            },
            {
                "id": "gate2.C5",
                "verifier_lines": "244-250",
                "comparison": "C5 >= SQRT5 - 1e-12",
                "constant": "SQRT5 = math.sqrt(5.0)",
                "tolerance": "1e-12 absolute",
                "invalid_value_can_pass": True,
            },
            {
                "id": "gate3.C7_below_vartheta",
                "verifier_lines": "251-257",
                "comparison": "C7 < VARTHETA_C7",
                "tolerance": "0 (strict)",
                "invalid_float_can_pass": False,
            },
            {
                "id": "gate3.Cbar7_above_vartheta",
                "verifier_lines": "258-264",
                "comparison": "Cbar7 > VARTHETA_C7_COMP",
                "tolerance": "0 (strict)",
                "invalid_float_can_pass": False,
            },
            {
                "id": "complement_duality.C7_Cbar7",
                "verifier_lines": "265-272",
                "comparison": "C7*Cbar7 >= 7.0 - 1e-9",
                "threshold": "7.0 (exact in binary64)",
                "tolerance": "1e-9 absolute (relative 1.43e-10)",
                "invalid_value_can_pass": True,
            },
            {
                "id": "species1.beats_local_decay.d5_d6_d7",
                "verifier_lines": "325-334",
                "comparison": "value > (3.0/7.0)**d",
                "tolerance": "0 (strict)",
                "invalid_float_can_pass": True,
                "reason": "float baseline rounds below exact (3/7)^d",
            },
            {
                "id": "advisory.d4_above_local_decay",
                "verifier_lines": "335-344",
                "comparison": "if got[4] <= baseline4 append passed=True advisory",
                "effect": "never fails the gate; d=4 is not gated",
            },
            {
                "id": "runtime.within_60_seconds",
                "verifier_lines": "399-405",
                "comparison": "runtime_seconds <= 60.0",
                "note": "wall-clock threshold, not a mathematical constant",
            },
            {
                "id": "species1.dims",
                "verifier_lines": "35",
                "values": [4, 5, 6, 7],
                "gated_beats": [5, 6, 7],
            },
        ]

        tolerance_audit = {
            "tolerance_1e-12_absolute": True,
            "gate1_validity_Kbar_m": kbar_witnesses,
            "gate2_C5": c5_tol,
            "gate1_submultiplicative": {
                "tolerance": "1e-12 absolute",
                "witness": {
                    "C5": 2.3,
                    "C5_sq_nextafter_up": repr(c5_sq_excess_witness),
                    "exact_excess_over_product": fmt_sci(
                        Decimal(
                            (
                                Fraction.from_float(c5_sq_excess_witness)
                                - Fraction.from_float(2.3) ** 2
                            ).numerator
                        )
                        / Decimal(
                            (
                                Fraction.from_float(c5_sq_excess_witness)
                                - Fraction.from_float(2.3) ** 2
                            ).denominator
                        ),
                        12,
                    ),
                    "gate_float_excess": fmt_sci(
                        Decimal.from_float(c5_sq_excess_witness)
                        - Decimal.from_float(2.3 * 2.3), 12
                    ),
                    "passes_slack": bool(
                        c5_sq_excess_witness <= 2.3 * 2.3 + 1e-12
                    ),
                },
                "all_three_products_share_tolerance": [
                    "C5_sq <= C5*C5",
                    "C7_sq <= C7*C7",
                    "C7_x_Cbar7 <= C7*Cbar7",
                ],
            },
            "complement_duality": {
                "tolerance": "1e-9 absolute",
                "witness_C7": 3.3,
                "witness_Cbar7": repr(cbar_duality_case),
                "exact_product_deficit_below_7": fmt_sci(
                    Decimal(duality_deficit.numerator)
                    / Decimal(duality_deficit.denominator), 12
                ),
                "float_product": repr(3.3 * cbar_duality_case),
                "gate_check_passes": bool(
                    3.3 * cbar_duality_case >= 7.0 - 1e-9
                ),
            },
            "strict_gate3_C7": c7_boundary,
            "strict_gate3_Cbar7": cbar_boundary,
            "species1_strict_baseline": {
                "tolerance": "0 (strict)",
                "all_float_baselines_below_exact": all(
                    baseline_entries[str(d)]["direction"] == "below_true"
                    for d in (1, 2, 3, 4, 5, 6, 7)
                ),
                "invalid_float_passing_counts": {
                    f"d{d}": baseline_entries[str(d)][
                        "invalid_floats_passing_count"
                    ]
                    for d in (4, 5, 6, 7)
                },
                "gated_d5_d6_d7_false_positive_windows_nonempty": all(
                    baseline_entries[str(d)]["invalid_floats_passing_count"] > 0
                    for d in (5, 6, 7)
                ),
            },
            "conclusion": (
                "Every tolerance-guarded inequality admits mathematically "
                "invalid binary64 values. The two strict gate-3 thresholds "
                "happen to classify every binary64 input correctly; the "
                "strict Species-1 baseline check does not, because its "
                "float baselines round down by 2.07-2.49 ULP at d=5,6,7 "
                "and admit invalid floats above the baseline."
            ),
        }

        # ------------------------------------------------------------------
        # 10. Final report
        # ------------------------------------------------------------------
        result = {
            "agent": AGENT,
            "pod": POD,
            "subteam": "redteam",
            "python_version": sys.version.split()[0],
            "platform": sys.platform,
            "verifier_path": str(verifier.relative_to(repo_root)),
            "verifier_sha256": verifier_sha256,
            "work_precision_digits": WORK_PREC,
            "output_digits_after_decimal": OUT_DIGITS,
            "constants_60_digits": constants_60,
            "rigor": rigor,
            "identity_7_over_vartheta_equals_1_plus_sec": identity,
            "float_constants": {
                "SQRT5": {
                    "formula": "math.sqrt(5.0)",
                    **sqrt5_info,
                    "nearest_float_to_true_repr": repr(nearest_sqrt),
                },
                "VARTHETA_C7": {
                    "formula": "7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))",
                    **v_info,
                    "nearest_float_to_true_repr": repr(nearest_v),
                },
                "VARTHETA_C7_COMP": {
                    "formula": "7.0/VARTHETA_C7",
                    **comp_info,
                    "nearest_float_to_true_repr": repr(nearest_comp),
                },
                "DIRECT_1_PLUS_SEC": {
                    "formula": "1.0 + 1.0/math.cos(math.pi/7.0)",
                    **direct_info,
                },
                "baseline_3_over_7_pow_d": baseline_entries,
            },
            "float_level_identity": float_identity,
            "boundary_analysis": {
                "gate3_C7_below_vartheta": c7_boundary,
                "gate3_Cbar7_above_vartheta": cbar_boundary,
                "species1_baselines_d5_d6_d7": {
                    f"d{d}": {
                        "baseline_repr": baseline_entries[str(d)][
                            "gate_baseline_float_repr"
                        ],
                        "true_signed_error_ulps": baseline_entries[str(d)][
                            "signed_error_ulps"
                        ],
                        "nextafter_up_repr": baseline_entries[str(d)][
                            "nextafter_up_repr"
                        ],
                        "nextafter_up_le_true": baseline_entries[str(d)][
                            "nextafter_up_le_exact_truth"
                        ],
                        "nextafter_up_passes_gate": bool(
                            math.nextafter(baseline_f[d], math.inf)
                            > baseline_f[d]
                        ),
                        "invalid_floats_passing_count": baseline_entries[
                            str(d)
                        ]["invalid_floats_passing_count"],
                        "largest_invalid_passing_float_repr": baseline_entries[
                            str(d)
                        ]["largest_float_le_exact_truth_repr"],
                    }
                    for d in (5, 6, 7)
                },
            },
            "tolerance_audit": tolerance_audit,
            "gate_numeric_inventory": inventory,
            "gate_blackbox": {
                "probe_method": (
                    "subprocess python3 -B -W error checks/verify_candidate.py "
                    "--manifest <tmp>/manifest.json --json-out <tmp>/gate_result.json"
                ),
                "tempdir_only": True,
                "total_cases": len(cases),
                "cases": cases,
                "gate_cross_check": gate_cross_check,
            },
            "findings": [
                (
                    "vartheta(C7) = 3.317667207394095392733...; the gate's "
                    "binary64 VARTHETA_C7 = 3.317667207394096 is +0.95879 ULP "
                    "above true. Its nextafter-down 3.3176672073940954 is "
                    "-0.04121 ULP below true and equals both the map/brief "
                    "literal and the correctly rounded nearest binary64."
                ),
                (
                    "Strict check C7 < VARTHETA_C7 has no misclassified "
                    "binary64 input: largest passing float is nextafter-down "
                    "3.3176672073940954, which is truly < vartheta(C7). It "
                    "passes the shared gate as probed."
                ),
                (
                    "1+sec(pi/7) = 2.109916264174742382844...; gate "
                    "VARTHETA_C7_COMP = 7.0/VARTHETA_C7 = 2.109916264174742 "
                    "is -0.39723 ULP below true and is the correctly rounded "
                    "nearest binary64. Direct 1.0+1.0/math.cos(pi/7) = "
                    "2.1099162641747427 is +1 ULP higher. Strict check "
                    "Cbar7 > threshold is exact on the binary64 grid: the "
                    "smallest passing float 2.1099162641747427 is +0.60277 "
                    "ULP above true and passes the shared gate."
                ),
                (
                    "The gate computes VARTHETA_C7 = 3.317667207394096 and "
                    "formats it .16f as 3.3176672073940958; COMMON_BRIEF.md "
                    "and the obstruction map quote 3.3176672073940954. They "
                    "are adjacent binary64 values (1 ULP apart); the gate's "
                    "strict check classifies every float identically to the "
                    "true threshold."
                ),
                (
                    "Tolerance flips ARE possible for invalid values in every "
                    "non-strict inequality: Kbar_m >= m - 1e-12, C5 >= "
                    "sqrt(5) - 1e-12, submultiplicativity <= rhs + 1e-12, "
                    "and complement duality >= 7 - 1e-9. Explicit invalid "
                    "witnesses all pass the shared gate (including one "
                    "combined witness violating every tolerance at once)."
                ),
                (
                    "sqrt(5) = 2.236067977499789696409...; float "
                    "math.sqrt(5.0) = 2.23606797749979 is +0.24464 ULP above "
                    "true. The 1e-12 gate-2 tolerance admits C5 values below "
                    "true sqrt(5); witness C5 = sqrt(5) - 5e-13 passes."
                ),
                (
                    "All float baselines (3.0/7.0)**d are below exact (3/7)^d "
                    "for d=1..7, with signed errors -0.42857, -0.65306, "
                    "-0.55977, -0.90837, -2.41435, -2.06944, -2.48809 ULP. "
                    "At d=5,6,7 exactly two binary64 values above the "
                    "baseline float are still <= exact (3/7)^d; both pass "
                    "the strict Species-1 baseline check while failing to "
                    "strictly beat the exact local decay."
                ),
                (
                    "Species-1 d=4 baseline is advisory only: got[4] <= "
                    "baseline4 appends an always-passed advisory check and "
                    "can never fail the gate."
                ),
            ],
        }

        # Ensure JSON serialization succeeds and is deterministic
        text = json.dumps(result, indent=2, sort_keys=False)
        assert json.loads(text)["agent"] == AGENT
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
