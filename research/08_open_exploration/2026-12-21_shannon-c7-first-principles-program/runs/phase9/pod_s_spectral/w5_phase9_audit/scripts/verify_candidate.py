#!/usr/bin/env python3
"""Independent calibration / admissibility filter for candidate upper-bound functionals.

Given a table of values of a candidate functional F on
  C5, C5^2, C5^3, C5^4, G27, C7, C7bar, C7^2, C7^3, C7^4,
  C5 x C7, C5 x C7bar, C7 x C7bar, C7bar^2  (and optionally g(r)=F(Kbar_r))
this script checks the *necessary* calibration conditions:

  (i)   no over-kill of C5:            F(C5) >= sqrt5   (Theta(C5)=sqrt5)
  (ii)  G27 positive control:          6 <= F(G27) <= 7 (<=7 quality gate)
  (iii) monotonicity / submultiplicativity / multiplicativity consistency on the
        finite-level checked values (alpha(C5^n), alpha(C7^n), alpha(G27), ...)
  (iv)  W32.3 complement-sacrifice window and G1-tight sign-triple constraints.

Passing is NECESSARY, not sufficient: the script tests a finite table of
consequences only.  It never proves that a table comes from a spectral point.

Usage:
  python -B -W error scripts/verify_candidate.py candidate.json --json-out out.json
  python -B -W error scripts/verify_candidate.py --selftest

JSON input: either a flat object mapping graph names to numbers, or
  {"name": "...", "claim": "spectral_point" | "submultiplicative" | "general",
   "values": {...}, "monotonicity_pairs": [["C5","C7"], ...]}
Values may be numbers or strings such as "sqrt5", "7/3", "theta", "7/theta".
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))

# ---------------------------------------------------------------------------
# Certified constants (independent re-derivation where rational brackets matter)
# ---------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7BAR = 7.0 / THETA_C7
THETA_LO_CERT = 3.2588407547461085   # audited C23 checkpoint lower bound on Theta(C7)
G27_ALPHA = 6
G27_HAEMERS = 7
G27_THETA = 9


def _theta_rational_bracket():
    """Rigorous rational bracket for theta(C7), unique root of t^3+7t^2-49t+49 on [3,4]."""
    def p(t):
        return t ** 3 + 7 * t ** 2 - 49 * t + 49
    a, b = Fraction(3), Fraction(4)
    assert p(a) < 0 < p(b)
    target = Fraction(1, 10 ** 40)
    while b - a > target:
        m = (a + b) / 2
        if p(m) == 0:
            a = b = m
            break
        if p(m) < 0:
            a = m
        else:
            b = m
    return float(a), float(b)


THETA_BRACKET = _theta_rational_bracket()


# ---------------------------------------------------------------------------
# canonical keys
# ---------------------------------------------------------------------------
def norm_key(k: str) -> str:
    s = k.strip().lower()
    for ch in (" ", "_", "{", "}", "\\boxtimes", "⊠", "×", "*"):
        s = s.replace(ch, "")
    s = s.replace("\\bar", "bar").replace("\\overline", "bar").replace("\\vartheta", "theta")
    return s


ALIASES = {
    "c5": "C5",
    "c5^2": "C5^2", "c5sq": "C5^2", "c5xc5": "C5^2", "c5^2": "C5^2", "c5boxtimes2": "C5^2",
    "c5^3": "C5^3", "c5cube": "C5^3", "c5xc5xc5": "C5^3",
    "c5^4": "C5^4", "c5^2^2": "C5^4", "c5sqsq": "C5^4",
    "g27": "G27", "haemersg27": "G27", "g_27": "G27",
    "c7": "C7",
    "c7bar": "C7bar", "c7^c": "C7bar", "cbar7": "C7bar", "c7bar": "C7bar",
    "c7bar": "C7bar", "bar{c7}": "C7bar", "c7c": "C7bar", "c7comp": "C7bar",
    "c7^2": "C7^2", "c7sq": "C7^2", "c7xc7": "C7^2",
    "c7^3": "C7^3", "c7cube": "C7^3",
    "c7^4": "C7^4", "c7sqsq": "C7^4",
    "c7xc7bar": "C7xC7bar", "c7xc7^c": "C7xC7bar", "c7xcbar7": "C7xC7bar", "c7barxc7": "C7xC7bar",
    "c5xc7": "C5xC7", "c7xc5": "C5xC7",
    "c5xc7bar": "C5xC7bar", "c5xcbar7": "C5xC7bar", "c7barxc5": "C5xC7bar",
    "c7bar^2": "C7bar^2", "c7barsq": "C7bar^2", "c7barxc7bar": "C7bar^2",
    "kbar_3": "g3", "kbar3": "g3", "g(3)": "g3", "g3": "g3",
    "kbar_7/3": "g7_3", "g(7/3)": "g7_3", "g7/3": "g7_3", "g73": "g7_3",
    "kbar_12/5": "g12_5", "g(12/5)": "g12_5", "g12/5": "g12_5", "g125": "g12_5",
    "kbar_5/2": "g5_2", "g(5/2)": "g5_2", "g5/2": "g5_2", "g52": "g5_2",
    "kbar_7/2": "g7_2", "g(7/2)": "g7_2", "g7/2": "g7_2", "g72": "g7_2",
}

# exact known alpha / certified lower values (soundness lower bounds)
ALPHA_LOWER = {
    "C5": 2, "C5^2": 5, "C5^3": 10, "C5^4": 25,
    "G27": 6,
    "C7": 3, "C7^2": 10, "C7^3": 33, "C7^4": 108,
    "C5xC7": 7, "C5xC7bar": 4,
    "C7bar": 2, "C7bar^2": 4, "C7xC7bar": 7,
}
# for C7^4 the certified lower is 108 (Lean); finite-level record lower 108, upper 114
ALPHA_LOWER_IS_RECORD = {"C7^4": "108 = Lean-certified lower bound (alpha(C7^4) in [108,114]); not an exact value"}


def parse_value(x):
    if x is None:
        return None
    if isinstance(x, bool):
        raise TypeError("boolean is not a value")
    if isinstance(x, (int, float)):
        return float(x)
    if isinstance(x, str):
        s = x.strip().lower().replace(" ", "")
        exact = {"sqrt5": SQRT5, "sqrt(5)": SQRT5, "theta": THETA_C7, "vartheta": THETA_C7,
                 "theta7": THETA_C7, "7/theta": THETA_C7BAR, "theta_bar": THETA_C7BAR,
                 "sqrt(7)": math.sqrt(7), "7/2": 3.5, "5/2": 2.5, "7/3": 7.0 / 3.0}
        if s in exact:
            return float(exact[s])
        try:
            return float(Fraction(s))
        except Exception:
            pass
        return float(s)
    if isinstance(x, dict) and "value" in x:
        return parse_value(x["value"])
    raise TypeError(f"cannot parse candidate value {x!r}")


def canonicalize_table(values: dict):
    out, extra = {}, {}
    for k, val in values.items():
        nk = norm_key(k)
        key = ALIASES.get(nk)
        if key is None:
            # try original-style aliases after removing ^ etc.
            key = ALIASES.get(nk.replace("^", ""))
        if key is None:
            extra[k] = val
        else:
            out[key] = parse_value(val)
    return out, extra


# ---------------------------------------------------------------------------
# checker
# ---------------------------------------------------------------------------
def check_candidate(values: dict, claim: str = "spectral_point", tol: float = 1e-9,
                    monotonicity_pairs=None, name: str = "candidate"):
    """Run all necessary-condition checks.  Returns a JSON-serialisable report."""
    v, extra = canonicalize_table(values)
    claim = claim.lower().strip()
    multiplicative_claim = claim in ("spectral_point", "spectral", "multiplicative")
    checks = []

    def rec(cid, group, status, detail, **data):
        checks.append({"id": cid, "group": group, "status": status, "detail": detail, **data})

    def ge(a, b):
        return a >= b - tol * max(1.0, abs(b))

    def le(a, b):
        return a <= b + tol * max(1.0, abs(b))

    def eq(a, b):
        return abs(a - b) <= tol * max(1.0, abs(a), abs(b))

    # ---------------- group 1: validity / normalization ----------------
    if "C5" in v:
        c = v["C5"]
        rec("VALID_C5_ALPHA", "validity", "pass" if ge(c, 2.0) else "fail",
            f"F(C5)={c:.12g} >= alpha(C5)=2")
        rec("G1_NO_OVERKILL_C5", "G1", "pass" if ge(c, SQRT5) else "fail",
            f"F(C5)={c:.12g} >= sqrt5={SQRT5:.12g} (must not over-kill C5; Theta(C5)=sqrt5)", value=c)
        if multiplicative_claim:
            rec("SPECTRAL_C5_UPPER", "G1", "pass" if le(c, 2.5) else "fail",
                f"spectral point must satisfy F(C5) <= chi_bar_f(C5)=5/2; got {c:.12g}")
    if "C7" in v:
        x = v["C7"]
        rec("VALID_C7_ALPHA", "validity", "pass" if ge(x, 3.0) else "fail",
            f"F(C7)={x:.12g} >= alpha(C7)=3")
        rec("VALID_C7_CORRIDOR", "validity", "pass" if ge(x, THETA_LO_CERT) else "fail",
            f"F(C7)={x:.12g} >= audited Theta(C7) lower bound {THETA_LO_CERT:.16g}",
            gap_vs_theta=THETA_C7 - x)
    for key in ("C5^2", "C5^3", "C5^4", "C7^2", "C7^3", "C7^4", "C5xC7", "C5xC7bar",
                "C7bar", "C7bar^2", "C7xC7bar", "G27"):
        if key in v:
            low = ALPHA_LOWER[key]
            note = ALPHA_LOWER_IS_RECORD.get(key, f"alpha({key}) >= {low}")
            rec(f"VALID_{key.replace('^','_').replace('x','X')}", "validity",
                "pass" if ge(v[key], float(low)) else "fail",
                f"F({key})={v[key]:.12g} >= {low}  [{note}]")

    # ---------------- group 2: G27 positive control ----------------
    if "G27" in v:
        g = v["G27"]
        rec("G27_LOWER", "G27", "pass" if ge(g, float(G27_ALPHA)) else "fail",
            f"F(G27)={g:.12g} >= alpha(G27)={G27_ALPHA} (soundness)")
        rec("G27_GATE_LE_7", "G27", "pass" if le(g, 7.0) else "fail",
            f"F(G27)={g:.12g} <= 7 (fractional-Haemers positive control; vartheta(G27)=9) "
            + ("" if le(g, 7.0) else "; value >7 is dominated on this control"), value=g)

    # ---------------- group 3: monotonicity ----------------
    # known co-homomorphism / homomorphism facts:
    #   hom C7 -> C5       gives F(C5) <= F(C7)
    #   C7bar <= C5        gives F(C7bar) <= F(C5)
    if "C5" in v and "C7" in v:
        rec("MONO_C5_LE_C7", "monotonicity", "pass" if le(v["C5"], v["C7"]) else "fail",
            f"F(C5)={v['C5']:.12g} <= F(C7)={v['C7']:.12g} (hom C7->C5)")
    if "C7bar" in v and "C5" in v:
        rec("MONO_C7bar_LE_C5", "monotonicity", "pass" if le(v["C7bar"], v["C5"]) else "fail",
            f"F(C7bar)={v['C7bar']:.12g} <= F(C5)={v['C5']:.12g} (C7bar <= C5)")
    if monotonicity_pairs:
        for pair in monotonicity_pairs:
            a, b = pair[0], pair[1]
            if a in v and b in v:
                rec(f"MONO_{a}_LE_{b}", "monotonicity", "pass" if le(v[a], v[b]) else "fail",
                    f"user pair: F({a})={v[a]:.12g} <= F({b})={v[b]:.12g}")

    # ---------------- group 4: strong-product consistency ----------------
    # lower bounds on products (alpha) and submultiplicativity / multiplicativity
    def product_check(pkey, factor_keys, lower=None, label=None):
        if pkey not in v:
            return
        pv = v[pkey]
        if lower is not None:
            rec(f"PROD_{pkey}_ALPHA", "products", "pass" if ge(pv, float(lower)) else "fail",
                f"F({pkey})={pv:.12g} >= alpha({pkey})={lower}")
        if all(k in v for k in factor_keys):
            rhs = 1.0
            for k in factor_keys:
                rhs *= v[k]
            rec(f"SUBMULT_{pkey}", "products", "pass" if le(pv, rhs) else "fail",
                f"F({pkey})={pv:.12g} <= product {rhs:.12g} (strong-product submultiplicativity)")
            if multiplicative_claim:
                rec(f"MULT_{pkey}", "products", "pass" if eq(pv, rhs) else "fail",
                    f"spectral point must be multiplicative: F({pkey})={pv:.12g} should equal {rhs:.12g}")

    product_check("C5^2", ["C5", "C5"], lower=5.0)
    product_check("C5^3", ["C5", "C5^2"], lower=10.0)
    product_check("C5^4", ["C5^2", "C5^2"], lower=25.0)
    product_check("C7^2", ["C7", "C7"], lower=10.0)
    product_check("C7^3", ["C7", "C7^2"], lower=33.0)
    product_check("C7^4", ["C7^2", "C7^2"], lower=108.0)
    product_check("C5xC7", ["C5", "C7"], lower=7.0)
    product_check("C5xC7bar", ["C5", "C7bar"], lower=4.0)
    product_check("C7xC7bar", ["C7", "C7bar"], lower=7.0)
    # if products are absent but factors present, check implied powers against records
    if "C7" in v:
        x = v["C7"]
        for n, low in ((2, 10), (3, 33)):
            rec(f"POWER_IMPLIED_C7_{n}", "products", "pass" if ge(x ** n, float(low)) else "fail",
                f"F(C7)^{n}={x**n:.12g} >= alpha(C7^{n})={low} (necessary; even without explicit product key)")
        if "C7^2" not in v:
            rec("C7_IMPLIED_SUBMULT", "products", "info",
                f"F(C7^2) not supplied; submultiplicativity only testable as F(C7)^2 >= alpha(C7^2)={x**2:.6g} >= 10")
    if "C5" in v:
        c = v["C5"]
        rec("POWER_IMPLIED_C5_2", "products", "pass" if ge(c ** 2, 5.0) else "fail",
            f"F(C5)^2={c**2:.12g} >= alpha(C5^2)=5")

    # ---------------- group 5: W32.3 ----------------
    x = v.get("C7")
    y = v.get("C7bar")
    c5 = v.get("C5")
    if x is not None and y is not None:
        prod = x * y
        rec("W32_PRODUCT_GE_7", "W32.3", "pass" if ge(prod, 7.0) else "fail",
            f"F(C7)*F(C7bar)={prod:.12g} >= alpha(C7 x C7bar)=7", product=prod)
        if c5 is not None:
            rec("W32_Y_LE_C5", "W32.3", "pass" if le(y, c5) else "fail",
                f"F(C7bar)={y:.12g} <= F(C5)={c5:.12g} (C7bar <= C5)")
        rec("W32_Y_LE_7_3", "W32.3", "pass" if le(y, 7.0 / 3.0) else "fail",
            f"F(C7bar)={y:.12g} <= 7/3={7.0/3.0:.12g} (spectral point <= chi_bar_f(C7bar))")
        if x < THETA_C7 - tol:
            # strict window
            rec("W32_X_BELOW_THETA", "W32.3", "pass",
                f"F(C7)={x:.12g} < vartheta(C7)={THETA_C7:.12g}; strict improvement candidate")
            ylower = 7.0 / x
            rec("W32_WINDOW_LOWER_STRICT", "W32.3",
                "pass" if y > ylower + tol * max(1.0, abs(ylower)) else "fail",
                f"window: F(C7bar)={y:.12g} must be > 7/F(C7)={ylower:.12g} (strict complement surplus)")
            upper = min(c5, 7.0 / 3.0) if c5 is not None else 7.0 / 3.0
            rec("W32_WINDOW_UPPER", "W32.3", "pass" if le(y, upper) else "fail",
                f"window upper: F(C7bar)={y:.12g} <= min(F(C5),7/3)={upper:.12g}")
            rec("W32_GAP_TO_THETA_BAR", "W32.3", "info",
                f"F(C7bar)-vartheta(C7bar)={y - THETA_C7BAR:.12g} (must be >0 in window)",
                value=y - THETA_C7BAR)
            if c5 is not None and abs(c5 - SQRT5) <= tol * max(1.0, SQRT5):
                # G1-tight: c = sqrt5; expected y <= sqrt5 and sign triple
                rec("G1_TIGHT_C5", "W32.3", "pass", "F(C5)=sqrt5 (G1-tight)")
                rec("W32_G1TIGHT_UPPER_SQRT5", "W32.3", "pass" if le(y, SQRT5) else "fail",
                    f"G1-tight window: F(C7bar)={y:.12g} <= sqrt5={SQRT5:.12g}")
                rec("W32_SIGN_DELTA_7_3", "W32.3", "pass" if y > THETA_C7BAR else "fail",
                    f"Delta(7/3)=F(C7bar)-7/theta={y - THETA_C7BAR:.12g} must be >0")
                rec("W32_SIGN_DELTA_5_2", "W32.3", "pass" if abs(c5 - SQRT5) <= tol * max(1.0, SQRT5) else "fail",
                    "Delta(5/2)=F(C5)-sqrt5=0")
                rec("W32_SIGN_DELTA_3", "W32.3", "pass" if "g3" not in v or abs(v["g3"] - 3.0) <= tol * 3.0 else "fail",
                    "Delta(3)=g(3)-3=0 (g_phi(3)=3 for every spectral point)")
                rec("W32_SIGN_DELTA_7_2", "W32.3", "pass" if x < THETA_C7 else "fail",
                    f"Delta(7/2)=F(C7)-theta={x - THETA_C7:.12g} must be <0")
                if x < 3.265544:
                    implied = 7.0 / x
                    rec("W32_12_5_BOUND", "W32.3", "pass" if implied > 2.143594 else "info",
                        f"x<3.265544 => g(12/5)>=F(C7bar)>7/x={implied:.12g}; "
                        f"strictly >2.143594 requires x<7/2.143594=3.265543755... (rounding caveat)")
            if "g12_5" in v:
                g125 = v["g12_5"]
                rec("W32_G12_5_MONOTONE", "W32.3", "pass" if g125 >= y - tol * max(1.0, abs(y)) else "fail",
                    f"g(12/5)={g125:.12g} >= F(C7bar)={y:.12g} (7/3 < 12/5)")
                rec("W32_G12_5_GE_7_OVER_X", "W32.3",
                    "pass" if g125 > 7.0 / x + tol * max(1.0, 7.0 / x) else "fail",
                    f"g(12/5)={g125:.12g} > 7/F(C7)={7.0/x:.12g}")
            if "g7_3" in v:
                rec("W32_G7_3_EQ_Y", "W32.3", "pass" if eq(v["g7_3"], y) else "fail",
                    f"g(7/3) must equal F(C7bar): {v['g7_3']:.12g} vs {y:.12g}")
            if "g5_2" in v:
                rec("W32_G5_2_EQ_C5", "W32.3", "pass" if eq(v["g5_2"], c5) else "fail",
                    f"g(5/2) must equal F(C5): {v['g5_2']:.12g} vs {c5:.12g}")
            if "g7_2" in v:
                rec("W32_G7_2_EQ_C7", "W32.3", "pass" if eq(v["g7_2"], x) else "fail",
                    f"g(7/2) must equal F(C7): {v['g7_2']:.12g} vs {x:.12g}")
        else:
            rec("W32_NOT_BELOW_THETA", "W32.3", "info",
                f"F(C7)={x:.12g} >= vartheta(C7)={THETA_C7:.12g}: no strict-gain window is forced "
                f"(value is not a strict-improvement candidate; window applies only if x<theta)")
        # rational monotonicity of g at benchmark points, when supplied
        if "g7_3" in v and "g5_2" in v and "g3" in v and "g7_2" in v:
            order = [("g7_3", v["g7_3"]), ("g12_5", v.get("g12_5")), ("g5_2", v["g5_2"]),
                     ("g3", v["g3"]), ("g7_2", v["g7_2"])]
            order = [(k, val) for k, val in order if val is not None]
            ok = all(order[i][1] <= order[i + 1][1] + tol * max(1.0, abs(order[i + 1][1]))
                     for i in range(len(order) - 1))
            rec("W32_G_MONOTONE_BENCHMARKS", "W32.3", "pass" if ok else "fail",
                "g nondecreasing at rationals 7/3 < 12/5 < 5/2 < 3 < 7/2: " +
                ", ".join(f"{k}={val:.9g}" for k, val in order))

    # ---------------- summary ----------------
    hard_fail = [ck for ck in checks if ck["status"] == "fail"]
    info_fail_gate = [ck for ck in checks if ck["group"] in ("G1", "G27") and ck["status"] == "fail"]
    hard_validity_fail = [ck for ck in checks if ck["group"] in ("validity",) and ck["status"] == "fail"]
    groups = {}
    for ck in checks:
        groups.setdefault(ck["group"], {"pass": 0, "fail": 0, "info": 0, "skip": 0})
        groups[ck["group"]][ck["status"]] = groups[ck["group"]].get(ck["status"], 0) + 1
    summary = {
        "all_checks_pass": len(hard_fail) == 0,
        "n_checks": len(checks),
        "n_fail": len(hard_fail),
        "hard_validity_failures": [ck["id"] for ck in hard_validity_fail],
        "calibration_gate_failures": [ck["id"] for ck in info_fail_gate],
        "failing_checks": [ck["id"] for ck in hard_fail],
        "group_counts": groups,
        "strict_window_candidate": ("C7" in v and v["C7"] < THETA_C7 - tol),
        "admissible_as_spectral_point_necessary_conditions": (
            len(hard_validity_fail) == 0 and not any(
                ck["status"] == "fail" for ck in checks if ck["group"] in ("G1", "G27", "W32.3", "monotonicity", "products")
            )
        ),
        "claim_mode": claim,
        "note": "Passing these necessary conditions is NOT a proof that the table comes from a monotone "
                "multiplicative spectral point; it is only a finite calibration filter.",
    }
    return {"name": name, "claim": claim, "tol": tol, "values": v,
            "unrecognised_keys": extra, "checks": checks, "summary": summary}


# ---------------------------------------------------------------------------
# self-test examples
# ---------------------------------------------------------------------------
def selftest():
    outputs = {}
    # 1. Lovasz theta point: valid, G1 exact, W32 boundary, but G27=9>7 and no strict gain
    lovasz = {"C5": SQRT5, "G27": 9.0, "C7": THETA_C7, "C7bar": THETA_C7BAR,
              "C5^2": 5.0, "C7^2": THETA_C7 ** 2, "C5xC7": SQRT5 * THETA_C7,
              "C7xC7bar": 7.0}
    r1 = check_candidate(lovasz, claim="spectral_point", name="selftest_lovasz")
    assert r1["summary"]["hard_validity_failures"] == []
    assert "G27_GATE_LE_7" in r1["summary"]["calibration_gate_failures"]
    assert not r1["summary"]["strict_window_candidate"]
    outputs["lovasz"] = r1

    # 2. fractional-Haemers point: valid multiplicative, G27=7, x=3.5>theta
    fh = {"C5": 2.5, "G27": 7.0, "C7": 3.5, "C7bar": 7.0 / 3.0,
          "C5^2": 6.25, "C5^3": 15.625, "C5^4": 39.0625,
          "C7^2": 12.25, "C7^3": 42.875, "C7^4": 150.0625,
          "C5xC7": 8.75, "C5xC7bar": 2.5 * 7.0 / 3.0, "C7xC7bar": 3.5 * 7.0 / 3.0,
          "g7_3": 7.0 / 3.0, "g5_2": 2.5, "g3": 3.0, "g7_2": 3.5}
    r2 = check_candidate(fh, claim="spectral_point", name="selftest_fractional_haemers")
    assert r2["summary"]["all_checks_pass"], r2["summary"]
    outputs["fractional_haemers"] = r2

    # 3. over-kill of C5: F(C5)=2.0 < sqrt5 -> G1 fail
    over = {"C5": 2.0, "G27": 7.0, "C7": 3.5, "C7bar": 7.0 / 3.0,
            "C5^2": 4.0, "C5^3": 8.0, "C5^4": 16.0,
            "C7^2": 12.25, "C7^3": 42.875, "C7^4": 150.0625,
            "C5xC7": 7.0, "C5xC7bar": 2.0 * 7.0 / 3.0, "C7xC7bar": 3.5 * 7.0 / 3.0,
            "g7_3": 7.0 / 3.0, "g5_2": 2.0, "g3": 3.0, "g7_2": 3.5}
    r3 = check_candidate(over, claim="spectral_point", name="selftest_overkill_C5")
    assert any(c["id"] == "G1_NO_OVERKILL_C5" and c["status"] == "fail" for c in r3["checks"])
    outputs["overkill_C5"] = r3

    # 4. G27 > 7 (vallid but dominated): use fh with G27=9
    g27bad = dict(fh); g27bad["G27"] = 9.0
    r4 = check_candidate(g27bad, claim="spectral_point", name="selftest_G27_9")
    assert "G27_GATE_LE_7" in r4["summary"]["calibration_gate_failures"]
    outputs["G27_9"] = r4

    # 5. submultiplicativity violation: F(C7^2)=12 > F(C7)^2=10.89
    subbad = dict(fh)
    subbad.update({"C7": 3.3, "C7^2": 12.0, "C7^3": 3.3 * 12.0, "C7^4": 12.0 * 12.0,
                   "C5xC7": 2.5 * 3.3, "C7xC7bar": 3.3 * 7.0 / 3.0, "g7_2": 3.3})
    r5 = check_candidate(subbad, claim="submultiplicative", name="selftest_submult_violation")
    assert any(c["id"] == "SUBMULT_C7^2" and c["status"] == "fail" for c in r5["checks"])
    outputs["submult_violation"] = r5

    # 6. W32 window violation: x=3.30<theta, y=2.12 <7/3.30=2.121212...
    winbad = {"C7": 3.30, "C7bar": 2.12, "C5": SQRT5, "G27": 7.0,
              "C5^2": 5.0, "C5^3": SQRT5 ** 3, "C5^4": 25.0,
              "C7^2": 10.89, "C7^3": 3.30 ** 3, "C7^4": 3.30 ** 4,
              "C5xC7": SQRT5 * 3.30, "C7xC7bar": 3.30 * 2.12,
              "C5xC7bar": SQRT5 * 2.12,
              "g7_3": 2.12, "g5_2": SQRT5, "g3": 3.0, "g7_2": 3.30}
    r6 = check_candidate(winbad, claim="general", name="selftest_window_violation")
    assert any(c["id"] == "W32_WINDOW_LOWER_STRICT" and c["status"] == "fail" for c in r6["checks"])
    outputs["window_violation"] = r6

    # 7. a G1-tight in-window table satisfying all necessary finite checks
    good = {"C5": SQRT5, "G27": 7.0, "C7": 3.30, "C7bar": 2.13,
            "C5^2": 5.0, "C7^2": 10.89, "C5xC7": SQRT5 * 3.30,
            "C7xC7bar": 7.029, "C5xC7bar": SQRT5 * 2.13,
            "g7_3": 2.13, "g5_2": SQRT5, "g3": 3.0, "g7_2": 3.30}
    r7 = check_candidate(good, claim="general", name="selftest_window_table")
    assert r7["summary"]["all_checks_pass"], r7["summary"]
    assert r7["summary"]["strict_window_candidate"]
    outputs["window_table"] = r7

    return outputs


def main():
    ap = argparse.ArgumentParser(description="w5 independent candidate calibration filter")
    ap.add_argument("table", nargs="?", help="JSON table file")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--claim", default=None, help="spectral_point (default), submultiplicative, general")
    args = ap.parse_args()

    if args.selftest:
        res = selftest()
        if args.json_out:
            os.makedirs(os.path.dirname(os.path.abspath(args.json_out)), exist_ok=True)
            with open(args.json_out, "w") as fh:
                json.dump(res, fh, indent=2)
        for name, rep in res.items():
            s = rep["summary"]
            print(f"[selftest:{name}] checks={s['n_checks']} fail={s['n_fail']} "
                  f"strict_window={s['strict_window_candidate']} gates_fail={s['calibration_gate_failures']}")
            for ck in rep["checks"]:
                if ck["status"] == "fail":
                    print("   FAIL", ck["id"], ck["detail"])
        print("w5 verify_candidate selftest PASS")
        return 0

    if not args.table:
        ap.error("provide a JSON table or --selftest")
    with open(args.table) as fh:
        raw = json.load(fh)
    if isinstance(raw, dict) and "values" in raw:
        values = raw["values"]
        claim = args.claim or raw.get("claim", "spectral_point")
        mono = raw.get("monotonicity_pairs")
        name = raw.get("name", os.path.basename(args.table))
    else:
        values = raw
        claim = args.claim or "spectral_point"
        mono = None
        name = os.path.basename(args.table)
    report = check_candidate(values, claim=claim, tol=args.tol, monotonicity_pairs=mono, name=name)
    if args.json_out:
        os.makedirs(os.path.dirname(os.path.abspath(args.json_out)), exist_ok=True)
        with open(args.json_out, "w") as fh:
            json.dump(report, fh, indent=2)
    s = report["summary"]
    print(json.dumps({"name": report["name"], "summary": s}, indent=2))
    for ck in report["checks"]:
        print(f"[{ck['status']:4s}] {ck['id']}: {ck['detail']}")
    return 0 if s["all_checks_pass"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
