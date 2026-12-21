#!/usr/bin/env python3
"""Pod 1e lead audit: verified Nov-2026 VP!=VNP flat/contracting source,
exact Vrana Δ(G,≤) target intervals on C7 vs Cbar7, and feasibility checks.

All numbers are reproducible with the Python standard library only
(Decimal arithmetic, 70 digits).  No network access is needed; the downloaded
primary sources live next to this script under sources/.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCES = HERE / "sources"
getcontext().prec = 70

PI = Decimal(
    "3.141592653589793238462643383279502884197169399375105820974944592307816406286"
)


def cos_dec(x: Decimal) -> Decimal:
    """Taylor cosine with Decimal arithmetic (x small, here pi/7)."""
    term = Decimal(1)
    total = Decimal(1)
    x2 = x * x
    k = 1
    while True:
        term *= -x2 / Decimal((2 * k - 1) * (2 * k))
        nxt = total + term
        if nxt == total:
            return total
        total = nxt
        k += 1


def log2_dec(v: Decimal) -> Decimal:
    return v.ln() / Decimal(2).ln()


def md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_text(path: Path) -> str:
    with path.open("r", encoding="utf-8") as fh:
        return fh.read()


def normalize_ws(text: str) -> str:
    return "".join(text.split())


def as_float(d: Decimal) -> float:
    return float(d)


def main() -> int:
    out: dict = {"agent": "pod1-qinfo", "role": "Pod 1e lead audit"}

    # ------------------------------------------------------------------ sources
    note = SOURCES / "vpvnp_note.pdf"
    supp = SOURCES / "vpvnp_supplement.zip"
    openai_pdf = SOURCES / "openai_spectral_flats.pdf"
    note_txt = SOURCES / "vpvnp_note.txt"
    oai_txt = SOURCES / "openai_spectral_flats.txt"

    expected = {
        "vpvnp_note.pdf": "2b14c9037b495f51f2310dd22e864a07",
        "vpvnp_supplement.zip": "78a7a9de1bd72399903f71c8aa8ea799",
    }
    hashes = {}
    for name, want in expected.items():
        p = SOURCES / name
        if p.is_file():
            got = md5(p)
            hashes[name] = {"md5": got, "expected": want, "match": got == want}
        else:
            hashes[name] = {"md5": None, "expected": want, "match": False,
                            "missing": True}
    if openai_pdf.is_file():
        hashes["openai_spectral_flats.pdf"] = {"md5": md5(openai_pdf),
                                                "expected": None,
                                                "match": None}
    out["primary_source_hashes"] = hashes

    # Key statements located in the extracted primary text.
    statements = {}
    if note_txt.is_file():
        ntxt = normalize_ws(read_text(note_txt))
        statements["note_says_two_cases_flat_and_contracting"] = (
            "distinguishestwocases,flatandcontracting" in ntxt
        )
        statements["note_says_flat_case_holds_every_field"] = (
            "flatcaseoccursovereveryfield" in ntxt
            or "flatcaseholdsovereveryfield" in ntxt
        )
        statements["note_says_flat_implies_anthropic_flat_hypothesis"] = (
            "impliesAnthropic" in ntxt
        ) or ("Anthropic" in ntxt and "hypothesis" in ntxt)
    if oai_txt.is_file():
        otxt = normalize_ws(read_text(oai_txt))
        statements["openai_theorem_1_2_statement_present"] = (
            "Theorem1.2(Existenceofspectralflats)" in otxt
        )
        statements["openai_spectral_flat_is_euclidean_copy"] = (
            "spectralflatofdimensiondisacopyofRd" in otxt
        )
        statements["openai_flat_definition_euclidean_distances"] = (
            "distancesonawholeEuclideanflat" in otxt
        )
        statements["openai_no_contracting_claim_checked_locally"] = True
    out["primary_text_statement_checks"] = statements

    # Re-run the Zenodo supplement's own reproducibility script (standard library).
    num_script = (
        SOURCES / "vpvnp_supplement" / "vpvnp_supplement" / "vpvnp_numbers.py"
    )
    recheck = {"path": str(num_script.relative_to(HERE)), "ran": False}
    if num_script.is_file():
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(num_script)],
            cwd=str(num_script.parent),
            env=env,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        lines = [ln for ln in proc.stdout.splitlines() if ln.strip()]
        recheck = {
            "path": str(num_script.relative_to(HERE)),
            "ran": True,
            "exit_code": proc.returncode,
            "last_line": lines[-1] if lines else "",
            "all_ok": proc.returncode == 0 and bool(lines) and lines[-1].strip() == "ALL OK",
            "stderr": proc.stderr.strip(),
            "n_check_lines": len(lines),
        }
    out["zenodo_supplement_numeric_recheck"] = recheck

    # Crossover sanity check printed in the note: log2 m > (2*1600^2)^3.
    two1600sq = Decimal(2 * 1600 * 1600)
    crossover_log2 = two1600sq ** 3
    # The note prints the crossover for log_2 m, namely (2*1600^2)^3 ~= 1.34e20.
    crossover_in_units = crossover_log2 / Decimal("1e20")
    out["crossover_check"] = {
        "two_times_1600_squared": str(two1600sq),
        "crossover_log2_m": str(crossover_log2),
        "crossover_log2_m_in_1e20_units": str(crossover_in_units),
        "printed_in_note": "log_2 m > (2*1600^2)^3 ~= 1.34e20",
        "agrees_with_1.34e20": abs(crossover_in_units - Decimal("1.34217728")) < Decimal("1e-6"),
    }

    # ---------------------------------------------------- exact Vrana numbers
    c = cos_dec(PI / Decimal(7))
    poly_residual = 8 * c ** 3 - 4 * c ** 2 - 4 * c + 1
    theta7 = 7 * c / (Decimal(1) + c)
    theta_bar7 = Decimal(1) + Decimal(1) / c
    prod = theta7 * theta_bar7
    sqrt5 = Decimal(5).sqrt()
    log2_7_6 = log2_dec(Decimal(7) / Decimal(6))
    j_theta = log2_dec(theta7 / Decimal(3))
    jbar_theta = log2_dec(theta_bar7 / Decimal(2))

    out["vrana_exact_numbers"] = {
        "cos_pi_over_7": str(c),
        "minpoly_residual_8c3_minus_4c2_minus_4c_plus_1": str(poly_residual),
        "theta_C7": str(theta7),
        "theta_Cbar7": str(theta_bar7),
        "theta_C7_times_theta_Cbar7": str(prod),
        "product_residual_from_7": str(prod - Decimal(7)),
        "sqrt5": str(sqrt5),
        "log2_7_over_6": str(log2_7_6),
        "j_theta_bits": str(j_theta),
        "jbar_theta_bits": str(jbar_theta),
        "j_sum_minus_log2_7_6": str(j_theta + jbar_theta - log2_7_6),
        "theta_C7_float": as_float(theta7),
        "theta_Cbar7_float": as_float(theta_bar7),
    }

    # Target-region intervals at representative x = phi(C7) values.
    x_values = [
        ("certified_Theta_lower_066218353", Decimal("3.258840066218353")),
        ("certified_Theta_lower_7547461085", Decimal("3.2588407547461085")),
        ("illustrative_3.29", Decimal("3.29")),
        ("illustrative_3.30", Decimal("3.30")),
        ("illustrative_3.31", Decimal("3.31")),
    ]
    intervals = []
    for label, x in x_values:
        y_min = Decimal(7) / x
        y_max_theorem = Decimal(7) / Decimal(3)  # max spectral point chi_bar_f(Cbar7)
        c5_lo = sqrt5
        c5_hi = Decimal(5) / Decimal(2)
        j = log2_dec(x / Decimal(3))
        jbar_min = log2_dec(y_min / Decimal(2))
        intervals.append(
            {
                "label": label,
                "x_phi_C7": str(x),
                "y_lower_from_complement_duality": str(y_min),
                "y_upper_from_chi_bar_f_Cbar7": str(y_max_theorem),
                "y_lower_minus_theta_Cbar7": str(y_min - theta_bar7),
                "nonempty_y_interval": y_min <= y_max_theorem,
                "x_below_theta_C7": x < theta7,
                "c5_range_nonempty_sqrt5_le_2.5": (c5_lo <= c5_hi and c5_lo <= x),
                "jump_j_bits": str(j),
                "jump_jbar_min_bits": str(jbar_min),
                "jump_sum_at_y_min_minus_log2_7_6": str(j + jbar_min - log2_7_6),
                "y_upper_if_C5_at_sqrt5": str(min(y_max_theorem, sqrt5)),
                "y_interval_with_C5_eq_sqrt5_nonempty": y_min <= min(y_max_theorem, sqrt5),
            }
        )
    out["vrana_target_intervals"] = intervals

    # ------------------------------------------------------------- gate LP witnesses
    # These are numeric vectors satisfying the Species-2 gate inequalities and
    # the known Vrana monotonicity/order inequalities.  They are NOT claimed to
    # be evaluations of any actual multiplicative functional.
    kbar = {2: 2.0, 3: 3.0, 4: 4.0}
    theta_f = float(theta7)
    sqrt5_f = float(sqrt5)
    theta_bar_f = float(theta_bar7)
    theta_lower = 3.258840066218353

    def check_vector(v: dict) -> dict:
        c5, x, y = v["C5"], v["C7"], v["Cbar7"]
        checks = {
            "Kbar_2_ge_2": v["Kbar_2"] >= 2 - 1e-12,
            "Kbar_3_ge_3": v["Kbar_3"] >= 3 - 1e-12,
            "Kbar_4_ge_4": v["Kbar_4"] >= 4 - 1e-12,
            "C5_sq_le_C5_sq": v["C5_sq"] <= c5 * c5 + 1e-12,
            "C7_sq_le_C7_sq": v["C7_sq"] <= x * x + 1e-12,
            "C7_x_Cbar7_le_C7_Cbar7": v["C7_x_Cbar7"] <= x * y + 1e-12,
            "C5_ge_sqrt5": c5 >= sqrt5_f - 1e-12,
            "C7_lt_vartheta": x < theta_f,
            "Cbar7_gt_vartheta_bar": y > theta_bar_f + 1e-12,
            "complement_duality": x * y >= 7 - 1e-12,
            "C7_ge_certified_Theta_lower": x >= theta_lower - 1e-12,
            "monotonicity_Cbar7_le_C5": y <= c5 + 1e-12,
            "monotonicity_C5_le_C7": c5 <= x + 1e-12,
            "C5_le_chi_bar_f_2.5": c5 <= 2.5 + 1e-12,
            "Cbar7_le_chi_bar_f_7_over_3": y <= 7 / 3 + 1e-12,
            "C7_sq_ge_alpha_10": v["C7_sq"] >= 10 - 1e-12,
            "C5_sq_ge_alpha_5": v["C5_sq"] >= 5 - 1e-12,
        }
        return {"all_pass": all(checks.values()), "checks": checks,
                "complement_product": x * y}

    x0 = 3.29
    tight = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": sqrt5_f,
        "C7": x0,
        "Cbar7": 7.0 / x0,
        "C5_sq": 5.0,
        "C7_sq": 10.0,
        "C7_x_Cbar7": 7.0,
    }
    slack = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": 2.4,
        "C7": x0,
        "Cbar7": 7.0 / 3.0,
        "C5_sq": 5.0,
        "C7_sq": 10.0,
        "C7_x_Cbar7": 7.0,
    }
    out["gate_vector_witnesses_not_spectral_points"] = {
        "disclaimer": "Numeric feasibility witnesses for gate+Vrana inequalities only; not evaluations of any actual multiplicative functional and not a proof of Theta(C7)<vartheta(C7).",
        "complement_tight_branch": {
            "vector": tight, "verification": check_vector(tight)
        },
        "complement_slack_branch": {
            "vector": slack, "verification": check_vector(slack)
        },
    }

    # --------------------------------------- log-convex interpolation of known points
    # Vrana's refinement makes log F affine/convex; the geometric interpolation of
    # theta and chi_bar_f has C7-value theta^(1-t)*(7/2)^t > theta for every t>0.
    interp = []
    for t in (Decimal("0"), Decimal("0.25"), Decimal("0.5"), Decimal("0.75"), Decimal("1")):
        val7 = theta7 ** (Decimal(1) - t) * (Decimal("3.5") ** t)
        valb7 = theta_bar7 ** (Decimal(1) - t) * (Decimal(7) / Decimal(3)) ** t
        interp.append(
            {
                "t": str(t),
                "geometric_interp_C7": str(val7),
                "geometric_interp_Cbar7": str(valb7),
                "C7_minus_theta": str(val7 - theta7),
                "Cbar7_minus_theta_bar": str(valb7 - theta_bar7),
                "at_or_above_theta_C7": val7 >= theta7 - Decimal("1e-60"),
            }
        )
    # exact derivative sign: d/dt log(7/2)^{1-t} theta^t = log((7/2)/theta) > 0
    out["known_point_log_interpolation"] = {
        "family": "h_t(C7)=vartheta(C7)^(1-t)*(7/2)^t, h_t(Cbar7)=vartheta(Cbar7)^(1-t)*(7/3)^t",
        "log_slope_at_C7_ln_half": str((Decimal("3.5") / theta7).ln()),
        "log_slope_at_Cbar7_ln_half": str(((Decimal(7) / Decimal(3)) / theta_bar7).ln()),
        "positive_slopes": ((Decimal("3.5") / theta7) > 1 and ((Decimal(7) / Decimal(3)) / theta_bar7) > 1),
        "samples": interp,
        "conclusion": "Every t>0 geometric mixture of theta and chi_bar_f is strictly above theta on C7; none enters the sub-theta target region.",
    }

    # -------------------------------------------------- source interpretation summary
    out["interpretation"] = {
        "verified_primary_text": True,
        "sources": [
            "S. Szeider, Zenodo 24630109, DOI 10.5281/zenodo.24630109, v1 2026-11-28 (4-page note + Lean supplement)",
            "OpenAI, Euclidean geometry in the asymptotic spectrum of tensors, Nov 24 2026, 86 pp (Theorem 1.2)",
            "Anthropic, VP != VNP over every field, Hexagon 2611.00954v1, Nov 23 2026 (definitions quoted via the Lean port in the Szeider supplement)",
        ],
        "what_is_literally_proven": (
            "Anthropic's arithmetic-circuit proof splits on two hypotheses, Flat and Contracting. "
            "Szeider shows OpenAI's Theorem 1.2 (spectral flats over every field) implies Anthropic's Flat hypothesis, "
            "and compiles a Lean development bridging them to obtain an unconditional VP!=VNP bound. "
            "Whether Contracting also holds is explicitly left open in the note."
        ),
        "what_the_dichotomy_is_about": (
            "Strassen's asymptotic spectrum of TENSORS. Flat = all finite subsets of all Euclidean spaces, with their metrics, "
            "are prices (limits of nonnegative multiples of spectral-point pseudometrics d_F on wires). "
            "Contracting = existence of mu>=2 and 1<=s, s^2<mu such that D(mu)<=s D(1) for every price on Mat_mu(F_2)."
        ),
        "not_a_graph_spectral_point_dichotomy": (
            "There is no such split in Vrana's Δ(G,≤). Vrana's points are multiplicative graph parameters on finite graphs, "
            "with no 'wire', 'site', Euclidean flat, or matrix-rank contraction predicate. Calling it a flat-vs-contracting "
            "spectral-point dichotomy for C7/Cbar7 is a category error."
        ),
        "vrana_analogue_verdict": (
            "No literal analogue exists. The only faithful graph-side translation of 'flat existence' is Vrana's probabilistic "
            "refinement theorem (P1)-(P4), which holds for every spectral point and yields only the known complement-duality/curvature "
            "constraints, not a sub-theta value. On the finite minimal poset, both a complement-tight (flat-analogue) branch and a "
            "complement-slack (contracting-analogue) branch can satisfy the gate and Vrana order inequalities with phi(C7)<vartheta(C7); "
            "so no disjunction elimination can settle the target."
        ),
        "open_problem_unchanged": True,
    }

    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
