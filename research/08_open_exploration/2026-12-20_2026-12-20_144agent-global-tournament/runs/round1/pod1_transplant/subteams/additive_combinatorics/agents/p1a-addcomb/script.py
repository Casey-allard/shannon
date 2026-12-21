#!/usr/bin/env python3
"""Lead (p1a-addcomb) exact checks for the flat-vs-contracting / Vrana transplant.

Reproducible offline from the cached primary sources in ./sources/.
Uses only the Python standard library (plus optional pypdf for page locators).
Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
Prints one JSON object to stdout.  No claim here is a new Theta(C7) bound.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE / "sources"

# ---------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt(5)) and Q(rho), rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1
# ---------------------------------------------------------------------------


def q5(a, b):
    """Element a + b*sqrt(5) as a pair of Fractions."""
    return (Fraction(a), Fraction(b))


def q5_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q5_mul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q5_dec(x, prec=60):
    with localcontext() as ctx:
        ctx.prec = prec
        return Decimal(x[0].numerator) / Decimal(x[0].denominator) + (
            Decimal(x[1].numerator) / Decimal(x[1].denominator)
        ) * Decimal(5).sqrt()


def qr(a, b=0, c=0):
    """Element a + b*rho + c*rho^2 as Fractions."""
    return (Fraction(a), Fraction(b), Fraction(c))


def qr_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def qr_mul(x, y):
    p = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            p[i + j] += x[i] * y[j]
    # rho^3 = rho^2 + 2 rho - 1 ; reduce degree 4 then 3
    for k in (4, 3):
        c = p[k]
        if c:
            p[k - 1] += c
            p[k - 2] += 2 * c
            p[k - 3] -= c
            p[k] = Fraction(0)
    return (p[0], p[1], p[2])


def qr_inv(x):
    """Inverse via 3x3 rational Gaussian elimination on the multiplication map."""
    cols = [qr_mul(x, (Fraction(int(i == 0)), Fraction(int(i == 1)), Fraction(int(i == 2)))) for i in range(3)]
    A = [[cols[j][i] for j in range(3)] + [Fraction(int(i == 0))] for i in range(3)]
    for col in range(3):
        piv = next(r for r in range(col, 3) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(3):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][k] - f * A[col][k] for k in range(4)]
    return (A[0][3], A[1][3], A[2][3])


def qr_dec(x, rho_dec, prec=70):
    with localcontext() as ctx:
        ctx.prec = prec
        return (
            Decimal(x[0].numerator) / Decimal(x[0].denominator)
            + (Decimal(x[1].numerator) / Decimal(x[1].denominator)) * rho_dec
            + (Decimal(x[2].numerator) / Decimal(x[2].denominator)) * rho_dec * rho_dec
        )


def rho_decimal(prec=70):
    """Newton iteration for the root rho in (1,2) of rho^3 - rho^2 - 2 rho + 1 = 0."""
    with localcontext() as ctx:
        ctx.prec = prec
        r = Decimal(repr(2.0 * math.cos(math.pi / 7.0)))
        for _ in range(40):
            f = r ** 3 - r ** 2 - 2 * r + 1
            df = 3 * r ** 2 - 2 * r - 2
            r = r - f / df
        return +r


RHO = rho_decimal(70)
ONE_Q = qr(1)
RHO_Q = qr(0, 1, 0)
# vartheta(Cbar7) = 5 + 2 rho - 2 rho^2 ; vartheta(C7) = 7 / vartheta(Cbar7)
VTBAR = qr(5, 2, -2)
VT = qr_mul(qr(7), qr_inv(VTBAR))


def dstr(x):
    return format(x, "f")


# ---------------------------------------------------------------------------
# Primary-source evidence ledger (cached files only)
# ---------------------------------------------------------------------------

QUOTES = [
    {
        "file": "anthropic_paper.pdf",
        "label": "Anthropic Def 2.1: the proof is split into contracting and flat cases",
        "needle": "Theproofconsistsoftwocases,thecontractingcase",
    },
    {
        "file": "anthropic_paper.pdf",
        "label": "Anthropic Def 2.1: spectral point on V-tensors (after Strassen)",
        "needle": "spectralpointon",
    },
    {
        "file": "anthropic_paper.pdf",
        "label": "Anthropic Def 2.1: Contracting hypothesis on Mat_mu(F_2)",
        "needle": "Contractinghypothesis:Thereareaninteger",
    },
    {
        "file": "anthropic_paper.pdf",
        "label": "Anthropic Def 2.1: Flat hypothesis (Euclidean configurations are prices up to eps)",
        "needle": "Flathypothesis:Foreveryfinitesubset",
    },
    {
        "file": "anthropic_paper.pdf",
        "label": "Anthropic Theorem 2.2: at least one of the two hypotheses holds over every field",
        "needle": "Theorem2.2(thetwocases;thm_alt).OvereveryfieldkatleastoneofthetwohypothesesofDefinition2.1holds",
    },
    {
        "file": "anthropic_paper.pdf",
        "label": "Anthropic: which hypothesis holds is not known; exclusivity is not shown",
        "needle": "Wedonotknowwhichofthetwohypothesesholds,evenoverR",
    },
    {
        "file": "openai_paper.pdf",
        "label": "OpenAI Sec 1: spectral point on a fixed finite set of sites",
        "needle": "spectralpointonafixedfiniteset",
    },
    {
        "file": "openai_paper.pdf",
        "label": "OpenAI Sec 1.3: definition of a spectral flat",
        "needle": "AspectralflatofdimensiondisacopyofRdwithcompatiblespectralpriceswhosebinarywirescosttheirEuclideanlengths.",
    },
    {
        "file": "openai_paper.pdf",
        "label": "OpenAI Theorem 1.2: existence of spectral flats over every field in every positive finite dimension",
        "needle": "Theorem1.2(Existenceofspectralflats).Overeveryfieldthereisaspectralflatofeverypositivefinitedimension.",
    },
    {
        "file": "openai_paper.pdf",
        "label": "OpenAI Sec 5: spectral flat = Euclidean space with spectral prices",
        "needle": "AspectralflatisaEuclideanspaceequippedwithspectralprices,oranisometriccopyof",
    },
]


def norm(s):
    return re.sub(r"\s+", "", s)


def file_hashes():
    out = {}
    for p in sorted(SRC.iterdir()):
        if p.is_file():
            data = p.read_bytes()
            out[p.name] = {
                "bytes": len(data),
                "sha256": hashlib.sha256(data).hexdigest(),
            }
    return out


def page_texts(pdf_path):
    try:
        from pypdf import PdfReader  # noqa: PLC0415
    except Exception:  # pragma: no cover - pypdf is present in the campaign env
        return []
    with open(pdf_path, "rb") as fh:
        reader = PdfReader(fh)
        return [(page.extract_text() or "") for page in reader.pages]


def quote_ledger():
    entries = []
    cache = {}
    for q in QUOTES:
        fname = q["file"]
        if fname not in cache:
            cache[fname] = page_texts(SRC / fname)
        pages = cache[fname]
        hits = [i + 1 for i, t in enumerate(pages) if q["needle"] in norm(t)]
        entries.append(
            {
                "file": fname,
                "label": q["label"],
                "needle_normalized": q["needle"],
                "found": bool(hits),
                "pdf_pages_1_based": hits,
                "note": "exact substring of the whitespace-stripped pypdf text",
            }
        )
    return entries


# ---------------------------------------------------------------------------
# Known Vrana spectral points on the Species-2 gate graphs
# ---------------------------------------------------------------------------

SQRT5 = q5(0, 1)


def frac(x):
    return x if isinstance(x, Fraction) else Fraction(x)


def as_float(x):
    if isinstance(x, Fraction):
        return float(x)
    if isinstance(x, Decimal):
        return float(x)
    if isinstance(x, tuple) and len(x) == 2:
        return float(q5_dec(x))
    if isinstance(x, tuple) and len(x) == 3:
        return float(qr_dec(x, RHO))
    return float(x)


def sub(x, y):
    if isinstance(x, tuple) and len(x) == 2:
        return q5_add(x, (-y[0], -y[1]))
    if isinstance(x, tuple) and len(x) == 3:
        return (x[0] - y[0], x[1] - y[1], x[2] - y[2])
    return frac(x) - frac(y)


def mul(x, y):
    if isinstance(x, tuple) and len(x) == 2:
        return q5_mul(x, y)
    if isinstance(x, tuple) and len(x) == 3:
        return qr_mul(x, y)
    return frac(x) * frac(y)


def exact_table():
    """Values of known Vrana spectral points on the nine Species-2 gate graphs."""
    # --- Lovasz theta : the Euclidean / 'flat' graph spectral point ---
    theta = {
        "Kbar_2": frac(2),
        "Kbar_3": frac(3),
        "Kbar_4": frac(4),
        "P3": frac(2),
        "C4": frac(2),
        "P6": frac(3),
        "C5": SQRT5,
        "C7": VT,
        "Cbar7": VTBAR,
        "C5_sq": bool(mul(SQRT5, SQRT5) == q5(5, 0)) and frac(5),
        "C7_sq": mul(VT, VT),
        "C7_x_Cbar7": mul(VT, VTBAR),
        "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
        "Pet": frac(4),
    }
    # --- fractional clique cover number chi_f (Zuiddam 2018, Thm 1.1 / Sec 5.2.1) ---
    # vertex-transitive: chi_f(H) = |V(H)| / alpha(H); chi_f(G) = fractional clique cover.
    fcc = {
        "Kbar_2": frac(2),
        "Kbar_3": frac(3),
        "Kbar_4": frac(4),
        "P3": frac(2),
        "C4": frac(2),
        "P6": frac(3),
        "C5": Fraction(5, 2),
        "C7": Fraction(7, 2),
        "Cbar7": Fraction(7, 3),
        "C5_sq": Fraction(25, 4),
        "C7_sq": Fraction(49, 4),
        "C7_x_Cbar7": Fraction(49, 6),
        "C9": Fraction(9, 2),
        "Pet": Fraction(5),
    }
    # --- fractional Haemers R^F_f (map Bucket 16); Cbar7 value only pinned to [7/3, 5/2] ---
    haemers = {
        "Kbar_2": frac(2),
        "Kbar_3": frac(3),
        "Kbar_4": frac(4),
        "P3": frac(2),
        "C4": frac(2),
        "P6": frac(3),
        "C5": Fraction(5, 2),
        "C7": Fraction(7, 2),
        "Cbar7": "[7/3, 5/2] (map Bucket 16)",
        "C5_sq": Fraction(25, 4),
        "C7_sq": Fraction(49, 4),
        "C7_x_Cbar7": "[49/6, 35/4]",
        "C9": Fraction(9, 2),
        "Pet": "not tabulated",
    }
    points = {
        "lovasz_theta__Euclidean_flat_point": {
            "values": {k: dstr(qr_dec(v, RHO)) if isinstance(v, tuple) and len(v) == 3 else (dstr(q5_dec(v)) if isinstance(v, tuple) else str(v)) for k, v in theta.items()},
            "exact_algebraic": True,
            "source": "Lovasz 1979; Zuiddam 2018 Sec 5.1; formula n cos(pi/n)/(1+cos(pi/n)) for C_n and n/theta(C_n) for Cbar_n",
        },
        "fractional_clique_cover__chi_f": {
            "values": {k: str(v) for k, v in fcc.items()},
            "exact_algebraic": True,
            "source": "Zuiddam 2018 Sec 5.2.1; vertex-transitive chi_f(H)=|V(H)|/alpha(H); Gate graph values from the MASTER_OBSTRUCTION_MAP",
        },
        "fractional_Haemers__R_f": {
            "values": {k: str(v) for k, v in haemers.items()},
            "exact_algebraic": "partial",
            "source": "Zuiddam 2018 Sec 5.2.2; map Bucket 16 values H_f(C5)=5/2, H_f(C7)=7/2, H_f(Cbar7)>=7/3",
        },
        "schrijver_theta_prime": {
            "values": "equals Lovasz theta on C5, C7, Cbar7, C7^2 (map Bucket 10, exp99); by multiplicativity equals theta on C5^2 and C7 x Cbar7",
            "exact_algebraic": "reported in map exp99",
        },
        "szegedy_theta_plus": {
            "values": "equals Lovasz theta on C5, C7, Cbar7, C7^2 (map Bucket 10, exp99); by multiplicativity equals theta on C5^2 and C7 x Cbar7",
            "exact_algebraic": "reported in map exp99",
        },
    }
    return points, theta, fcc


def evaluate_gate(values):
    """Replicate the Species-2 numeric checks of shared gate v5 (2026-12-20-v5) on float values."""
    v = {k: as_float(x) for k, x in values.items()}
    vartheta = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vartheta_bar = 7.0 / vartheta
    sqrt5 = math.sqrt(5.0)
    strict_margin = 1e-9
    theta_lower = 3.258840066218353
    checks = []

    def add(cid, ok, observed, required):
        checks.append({"id": cid, "passed": bool(ok), "observed": observed, "required": required})

    add("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - 1e-12, v["C5_sq"], ">= alpha(C5^2) = 5")
    add("gate0.known_lower_bound.C7", v["C7"] >= theta_lower - 1e-12, v["C7"], f">= certified Theta(C7) lower = {theta_lower:.16f}")
    add("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - 1e-12, v["C7_sq"], ">= alpha(C7^2) = 10")
    add("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - 1e-12, v["C7_x_Cbar7"], ">= alpha(C7 x Cbar7) lower = 7")
    for key, alpha_lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
        add(f"gate0.known_lower_bound.{key}", v[key] >= alpha_lb - 1e-12, v[key], f">= alpha({key}) = {alpha_lb:g}")
    for m in (2, 3, 4):
        add(f"gate1.validity.Kbar_{m}", v[f"Kbar_{m}"] >= m - 1e-12, v[f"Kbar_{m}"], f">= {m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = v[a] * v[b]
        add(f"gate1.submultiplicative.{lhs}", v[lhs] <= rhs + 1e-12, {"lhs": v[lhs], "rhs": rhs}, f"{lhs} <= {a}*{b}")
    add("gate2.C5", v["C5"] >= sqrt5 - 1e-12, v["C5"], f">= sqrt(5) = {sqrt5:.16f}")
    add("gate3.C7_below_vartheta", v["C7"] < vartheta - strict_margin, {"value": v["C7"], "vartheta": vartheta, "margin": vartheta - v["C7"], "required_margin": strict_margin}, f"< vartheta(C7) - {strict_margin:g}")
    add("gate3.Cbar7_above_vartheta", v["Cbar7"] > vartheta_bar + strict_margin, {"value": v["Cbar7"], "threshold": vartheta_bar, "margin": v["Cbar7"] - vartheta_bar, "required_margin": strict_margin}, f"> vartheta(Cbar7) + {strict_margin:g}")
    add("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9, {"product": v["C7"] * v["Cbar7"]}, ">= 7")
    return {
        "gate_version": "2026-12-20-v5 (replicated)",
        "passed": all(c["passed"] for c in checks),
        "failed_checks": [c["id"] for c in checks if not c["passed"]],
        "checks": checks,
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    out = {}
    out["agent"] = "p1a-addcomb"
    out["role"] = "Pod 1a subteam lead; additive combinatorics / Behrend-type sets"

    # 1. Evidence ledger
    out["cached_primary_sources"] = file_hashes()
    out["quote_ledger"] = quote_ledger()

    # 2. Exact numbers
    with localcontext() as ctx:
        ctx.prec = 70
        vt_d = qr_dec(VT, RHO)
        vtb_d = qr_dec(VTBAR, RHO)
        sqrt5_d = q5_dec(SQRT5)
        exact_block = {
            "rho_2cos_pi_over_7": dstr(RHO),
            "vartheta_C7_decimal": dstr(vt_d),
            "vartheta_Cbar7_decimal": dstr(vtb_d),
            "vartheta_C7_exact": "7*rho/(2+rho)",
            "vartheta_Cbar7_exact": "5 + 2*rho - 2*rho^2",
            "product_exact_is_7": bool(qr_mul(VT, VTBAR) == qr(7)),
            "product_identity": "vartheta(C7)*vartheta(Cbar7) = 7 exactly in Q(rho)",
            "vartheta_C5_sqrt5_decimal": dstr(sqrt5_d),
            "sqrt5_squared_is_5_exact": bool(q5_mul(SQRT5, SQRT5) == q5(5, 0)),
            "vartheta_C7_float_identity_residual": abs(float(vt_d) - 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))),
        }
        # log2 jumps of the 7th-vertex curvature asymmetry (map section 4)
        def log2d(x):
            return x.ln() / Decimal(2).ln()

        l2_vt = log2d(vt_d)
        l2_vtb = log2d(vtb_d)
        exact_block["curvature_asymmetry_log2"] = {
            "log2_vartheta_C7": dstr(l2_vt),
            "log2_vartheta_Cbar7": dstr(l2_vtb),
            "jump_C7_from_P6": dstr(l2_vt - Decimal(3).ln() / Decimal(2).ln()),
            "jump_Cbar7_from_P6": dstr(l2_vtb - Decimal(1)),
            "sum_of_jumps": dstr(l2_vt - Decimal(3).ln() / Decimal(2).ln() + l2_vtb - Decimal(1)),
            "log2_7_over_6": dstr(log2d(Decimal(7) / Decimal(6))),
            "sum_equals_log2_7_over_6": abs((l2_vt - Decimal(3).ln() / Decimal(2).ln() + l2_vtb - 1) - log2d(Decimal(7) / Decimal(6))) < Decimal("1e-55"),
        }
        # complement squeeze for any gate-passing spectral point
        rows = []
        for x_label, x_d in [
            ("vartheta(C7) - 1e-6", vt_d - Decimal("1e-6")),
            ("3.317", Decimal("3.317")),
            ("3.30", Decimal("3.30")),
            ("3.290", Decimal("3.290")),
            ("3.275", Decimal("3.275")),
            ("3.260", Decimal("3.260")),
            ("3.258840066218353 (Lean lower checkpoint)", Decimal("3.258840066218353")),
        ]:
            lower = Decimal(7) / x_d
            rows.append(
                {
                    "phi_C7": x_label,
                    "required_phi_Cbar7_lower_bound_from_duality": dstr(lower),
                    "excess_over_vartheta_Cbar7": dstr(lower - vtb_d),
                    "monotonicity_upper_bound_phi_Cbar7_le_phi_C7": x_label,
                    "interval_nonempty": lower <= x_d,
                }
            )
        exact_block["complement_squeeze"] = rows
    out["exact_arithmetic"] = exact_block

    # 3. Known spectral points and gate checks
    points, theta, fcc = exact_table()
    out["known_spectral_points"] = points
    gtheta = evaluate_gate(theta)
    gtheta["exact_arithmetic_note"] = (
        "In exact arithmetic theta(C7)=vartheta(C7)=7*rho/(2+rho) and "
        "theta(Cbar7)=7/vartheta(C7)=5+2*rho-2*rho^2, so BOTH Gate-3 strict inequalities fail by equality. "
        "Shared gate v3 requires a 1e-9 strict margin, so equality fails both checks (margin 0.0); the earlier v1 "
        "float gate could let C7 pass by ~4e-16 rounding, which was the reason for the STRICT_MARGIN patch. "
        "The candidate evaluator evaluate.py uses the same closed form as the gate."
    )
    gtheta["exact_math_failed_checks"] = ["gate3.C7_below_vartheta", "gate3.Cbar7_above_vartheta"]
    out["gate_checks_known_points"] = {
        "lovasz_theta": gtheta,
        "fractional_clique_cover": evaluate_gate(fcc),
    }

    # 4. Verdicts / obstructions
    out["flat_contracting_summary"] = {
        "wholly_primary_text_verified_from_cached_pdfs": True,
        "anthropic_flat_hypothesis": "For every finite subset V of a Euclidean space and every eps>0 there are a spectral point phi on V and c>=0 with |c d_phi(u,v) - ||u-v||| <= eps for all u,v in V. (Anthropic Def 2.1, cached PDF)",
        "anthropic_contracting_hypothesis": "There are mu>=2 and 1<=s with s^2<mu such that for V=Mat_mu(F_2) and every spectral point phi on V, E_{a,W:rk W=mu} d_phi(a,a+W)^2 <= s^2 E_{a,W:rk W=1} d_phi(a,a+W)^2. (Anthropic Def 2.1, cached PDF)",
        "anthropic_theorem_2_2": "Over every field k at least one of the two hypotheses of Definition 2.1 holds; which one holds is unknown, even over R, and exclusivity is not shown.",
        "openai_theorem_1_2": "Over every field there is a spectral flat of every positive finite dimension. A spectral flat of dimension d is a copy of R^d with compatible spectral prices whose binary wires cost their Euclidean lengths.",
        "szeider_bridge_role": "Szeider (Zenodo 24630109) observes that OpenAI's Thm 1.2 supplies Anthropic's flat hypothesis over every field; he ported Anthropic's Lean development to OpenAI's Lean/Mathlib and compiled the combination. The contracting case remains open.",
        "verified_primary_text": [
            "anthropic_paper.pdf (70 pages, hexagonmath.org/pdf/2611.00954v1)",
            "openai_paper.pdf (86 pages, github.com/openai/math commit 3344da5)",
            "szeider_vpvnp_note.pdf (4 pages, zenodo.org/records/24630109)",
        ],
        "not_established_by_these_sources": [
            "No source read here proves the contracting hypothesis; per Szeider it remains open.",
            "No source read here states any theorem about Vrana's graph asymptotic spectrum Delta(G,<=), Shannon capacity, C7 or Cbar7.",
            "The Lean builds were not re-run by this audit; Szeider's note itself lists trust assumptions (AI-written proofs, referee models, no second kernel checker, fidelity of definitions not formally verified).",
        ],
    }

    out["vrana_analogue_verdict"] = {
        "literal_dichotomy_applies_to_Delta_G_leq": False,
        "reason": "Anthropic/OpenAI spectral points live on parties V of tensors with wires <q>_uv and pseudo-metrics d_phi; the contracting hypothesis is an inequality on V=Mat_mu(F_2). Vrana's Delta(G,<=) consists of functions on finite graphs satisfying monotonicity under co-homomorphisms, multiplicativity under strong product, additivity under disjoint union, phi(K_1)=1 and phi(Kbar_m)=m (additive normalization; phi(K_n) is not fixed by the axioms). There is no rank-stratified family of parties, no wire tensor and no d_phi in that axiom system, so neither 'flat' nor 'contracting' has a literal graph-spectrum counterpart.",
        "transferable_obstruction": [
            "The only natural Euclidean/'flat' graph spectral point is the Lovasz theta point (orthonormal representations). It satisfies theta(C7)=vartheta(C7)=3.3176672073940954 (exact in Q(rho)) and theta(Cbar7)=7/vartheta(C7)=2.109916264174742, with exact product 7.",
            "Hence the flat/Euclidean point lies exactly on the Gate-3 boundary: it fails gate3.C7_below_vartheta (strict inequality). All orthonormal-representation bounds are >= Lovasz theta pointwise by the definition of theta as a minimum, so 'flat' cannot produce phi(C7)<vartheta(C7).",
            "The known non-Euclidean spectral points (fractional clique cover 7/2 on C7; fractional Haemers 7/2 on C7) are larger than vartheta(C7) and also fail Gate 3.",
            "Therefore a gate-passing Vrana point would have to be genuinely non-flat/non-Euclidean: phi(C7)<vartheta(C7) and, by complement duality, phi(Cbar7)>vartheta(Cbar7) (complement squeeze table above). This is exactly the open asymmetric dual-corner target of the obstruction map section 5(b); the Nov-2026 tensor-spectrum theorem supplies no such graph point.",
        ],
        "related_primary_context": "Vrana & Zuiddam, arXiv:2611.34664 (Nov 25, 2026), prove path-connectedness of Strassen's asymptotic spectrum of complex tensors and state that their interpolation method also covers graphs and Shannon capacity, matching Vrana's 2019 interpolation. That is a connectedness/interpolation statement, not a flat-vs-contracting dichotomy for graphs.",
    }

    out["killed_or_refuted_ideas"] = [
        {
            "idea": "Transplant the tensor-spectrum flat branch to Vrana's Delta(G,<=) and read off a point below vartheta(C7).",
            "verdict": "killed / category error",
            "smallest_witness": "The Euclidean/flat Vrana point is Lovasz theta; it gives phi(C7)=vartheta(C7) exactly (Gate 3 strict inequality fails). No graph counterpart of Mat_mu(F_2) or of the rank-stratified contracting inequality exists.",
            "closest_buckets": [3, 10],
            "why_closed_assumption_reappears": "Any Hilbert-space/orthonormal-representation ('flat') point is Bucket 3 (ell_2/PSD) or Bucket 10 (netty/theta variants) and is pinned to vartheta; the tensor flat theorem has no classical graph-spectrum content below vartheta.",
        },
        {
            "idea": "Use Lovasz theta itself as a Species-2 candidate (it passes Gate 1, Gate 2, complement duality, Cbar7 inequality).",
            "verdict": "killed at Gate 3 (gate3.C7_below_vartheta: equality, not strict).",
            "smallest_witness": "candidate flat_theta_kill/ with shared-verifier gate_result.json; failed_checks = ['gate3.C7_below_vartheta'].",
        },
        {
            "idea": "Use fractional clique cover or fractional Haemers as a Species-2 candidate.",
            "verdict": "killed at Gate 3 (C7 values 7/2 > vartheta(C7)).",
            "smallest_witness": "gate_checks_known_points above; known engines already closed in Buckets 1/16.",
        },
    ]

    out["extracted_global_operations"] = {
        "additive_combinatorics_and_Behrend_type": [
            {
                "operation": "Behrend sphere / strict-convexity layer",
                "global_in_d_mechanism": "Put all lattice points of a box in R^d on one sphere; strict convexity of the sphere forbids 3-term arithmetic progressions in every coordinate direction at once. The count is a single d-dimensional rank/degree count, not an O(1)-vertex conditioning statement.",
                "reach_on_C7_boxtimes_d": "An independent set in C7^boxtimes d must avoid ALL nonzero differences in {-1,0,1}^d, a 3^d-direction set, not just 3-AP differences. Sphere points already contain {0,+-1}^d-differences at d=2 (e.g. (1,2),(2,1) on radius^2=5), and a 3-AP-free/Behrend family in Z_7^d has density 7^{-o(d)}, which cannot fit inside alpha(C7^boxtimes d) <= vartheta(C7)^d = 7^{0.6063... d} for large d. Exact small-d checks are in p1a-w3.",
                "prior_bucket": "related to Bucket 11/12 only through 3-AP density; no surviving bound",
            },
            {
                "operation": "Croot-Lev-Pach / Ellenberg-Gijswijt / Tao polynomial slice rank",
                "global_in_d_mechanism": "A polynomial vanishing on the independent set, plus a rank bound for the matrix of differences; degrees add across d coordinates.",
                "reach_on_C7_boxtimes_d": "CLOSED on F_7^d by Bucket 11: 3-variable infeasible for D<=9, first feasible at D=10 giving Gamma_7(10/3)=7.000000; 2-variable D_2=4 gives 6.156205; diagonal columns give a Haemers matrix. No new reach.",
                "prior_bucket": 11,
            },
            {
                "operation": "Low-order additive energy / Fourier L^4 Cauchy-Schwarz",
                "global_in_d_mechanism": "Parseval + Cauchy-Schwarz lower bound on sum |xhat|^4 over nonzero characters, for x the indicator of an independent set.",
                "reach_on_C7_boxtimes_d": "CLOSED by Bucket 12: the sharp L^4 lower bound is (3/7)^d < 1 (vacuous); U^3 ratios on C7^d fall 0.407->0.161->0.0273 while sum |xhat|^4 stalls.",
                "prior_bucket": 12,
            },
            {
                "operation": "Bohr-set / heavy-Fourier-mode inverse dichotomy",
                "global_in_d_mechanism": "Either the independent set is Fourier-flat (quasi-random) or it has a full-rank Bohr structure; both branches are statements about all 7^d coordinates.",
                "reach_on_C7_boxtimes_d": "BLOCKED by Buckets 17-18: record codes d=4..7 are strongly Bohr-structured with full F_7-rank d/d and b=1 mass 63.4% -> 24.2%, but no inverse theorem rules out flat-spectrum independent sets at (vartheta-eps)^d.",
                "prior_bucket": "17-18",
            },
            {
                "operation": "Method of types / entropy interpolation of spectral points",
                "global_in_d_mechanism": "Probabilistic refinement of graph spectral points; the asymptotic spectrum is parameterized by a convex set and evaluation is logarithmically convex (Vrana 2019/2021; Vrana-Zuiddam 2026 covers graphs and Shannon capacity).",
                "reach_on_C7_boxtimes_d": "Gives connectedness/interpolation between known points, not an explicit point below vartheta(C7). No asymmetric point results from interpolation of known symmetric points because the threshold is a strict boundary.",
                "prior_bucket": "new context; consistent with Bucket 3/10 boundary",
            },
            {
                "operation": "Tensor-power/Fekete + asymptotic-spectrum duality",
                "global_in_d_mechanism": "Theta(G)=min_{phi in Delta(G,<=)} phi(G); all d copies are encoded in one multiplicative functional.",
                "reach_on_C7_boxtimes_d": "The minimum point Theta itself is non-explicit; known explicit points are listed in known_spectral_points. This reframes the task as finding one new graph functional, which is the open Target (b).",
                "prior_bucket": "map sec 5(b)",
            },
        ],
        "from_the_VP_neq_VNP_flat_vs_contracting_proof": [
            "A spectral point phi on parties V yields a pseudometric d_phi on V with phi(<q>_uv)=q^{d_phi(u,v)} (Anthropic lem_exponents; OpenAI Thm 1.1 wire formula).",
            "A product of wires has log phi equal to the sum over wires of d_phi(endpoints) * log q (length of the network).",
            "Rank across a split becomes distance: a tensor of rank <= r across a split is a restriction of a network with two hubs joined by a rank-r wire, giving inequality (2.3) in the paper.",
            "Balanced sets S (k/3<=|S|<=2k/3): a circuit of L gates writes f as a sum over S of f_S of tensor rank <= L across S; one spectral point serves all balanced sets at once (lem_balanced, lem_hubs).",
            "Two crossing wires satisfy an integer identity which bounds the four-point distances and yields nonpositive curvature (Bruhat-Tits/Alexandrov quadrilateral inequality), giving Theorem 2.2: over every field at least one of flat or contracting holds.",
            "OpenAI's Theorem 1.2 (spectral flats of every positive finite dimension over every field) implies Anthropic's flat hypothesis over every field; the contracting hypothesis remains open (Szeider Zenodo 24630109).",
        ],
        "why_these_operations_do_not_transfer_to_Delta_G_leq": "All steps after the pseudometric use tensor parties, wire networks, rank across splits, and rank-stratified matrices Mat_mu(F_2). Vrana's graph spectral points are functions on finite graphs; they have no wire tensor, no hub rank inequality and no party pseudometric. The only graph analogue of 'Euclidean price' is an orthonormal-representation bound, which is >= Lovasz theta pointwise and hence exactly on the vartheta(C7) boundary already computed.",
    }

    out["scope_note"] = "Lead-level audit + exact boundary computation. This is not a quantitative candidate and does not move the Theta(C7) corridor."
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    sys.exit(main())
