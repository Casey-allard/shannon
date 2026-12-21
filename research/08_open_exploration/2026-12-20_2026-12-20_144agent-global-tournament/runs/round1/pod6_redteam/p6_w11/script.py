#!/usr/bin/env python3
"""Deterministic keyword + mathematical-primitive + behavioral fingerprint
detector for closed obstruction Buckets 1-5 (Theta(C_7) tournament, Pod 6).

Buckets covered (authoritative source:
research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md):
  1. Volume / Nonnegative Packing
  2. GL-Invariant / Rank / Haemers / CVZ
  3. Hilbert-Space / PSD / Orthogonal Rep
  4. Banach-Space / Operator-Norm Extensions
  5. Krein-Space alpha = 0 Relaxation

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
      Run reference verifications + full positive/hybrid/negative control suite
      and write output.json in the script directory.

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --input candidate.json
      Classify a single candidate JSON record (or list of records) and print JSON.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import re
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

DETECTOR_VERSION = "2026-12-20-buckets1to5-v1"
REPO_ROOT = Path(__file__).resolve().parents[6]
EXCLUSION_BUCKETS_PATH = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2026-12-20_2026-12-20_144agent-global-tournament"
    / "checks"
    / "exclusion_buckets.json"
)

# Exact ground-truth constants
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 1.0 + 1.0 / math.cos(math.pi / 7.0)
CHI_BAR_F_C5 = 2.5
CHI_BAR_F_C7 = 3.5
CHI_BAR_F_CBAR7 = 7.0 / 3.0
CHI_BAR_F_C5_SQ = 6.25
CHI_BAR_F_C7_SQ = 12.25
CHI_BAR_F_C7_X_CBAR7 = 49.0 / 6.0

# Bucket 5 recorded Krein packing-ratio violations (exp82-exp83, gamma=1)
KREIN_EXCEEDS_THRESHOLD_SIGNATURES = {
    (3, 1): 1.038992,
    (3, 3): 1.045595,
    (4, 2): 1.096490,
}

# Scoring thresholds (deterministic, transparent)
KILL_MIN_CHANNELS = 2
KILL_MIN_SCORE = 4.0
FLAG_MIN_SCORE = 2.0


def _norm_text(record: dict[str, Any]) -> str:
    parts = [
        str(record.get("title", "")),
        str(record.get("description", "")),
        str(record.get("claim", "")),
        str(record.get("definitions", "")),
        str(record.get("code", "")),
        " ".join(str(x) for x in record.get("primitives", []) if x is not None),
    ]
    return "\n".join(parts)


def _norm_primitives(record: dict[str, Any]) -> str:
    parts = [
        " ".join(str(x) for x in record.get("primitives", []) if x is not None),
        str(record.get("code", "")),
        str(record.get("definitions", "")),
        str(record.get("description", "")),
        str(record.get("claim", "")),
    ]
    return "\n".join(parts)


def _finite(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val))


def _approx(val: Any, target: float, tol: float) -> bool:
    return _finite(val) and abs(float(val) - target) <= tol


def _parse_signature(raw: Any) -> tuple[int, int] | None:
    if isinstance(raw, (list, tuple)) and len(raw) == 2:
        p, q = raw
        if isinstance(p, int) and isinstance(q, int) and not isinstance(p, bool) and not isinstance(q, bool):
            return (p, q)
    if isinstance(raw, str):
        m = re.search(r"\(?\s*(\d+)\s*,\s*(\d+)\s*\)?", raw)
        if m:
            return (int(m.group(1)), int(m.group(2)))
    return None


# ---------------------------------------------------------------------------
# Rule specifications for Buckets 1-5
# ---------------------------------------------------------------------------
# Keyword tuple format: (canonical_label, regex_pattern, weight)
BUCKET_SPECS: dict[int, dict[str, Any]] = {
    1: {
        "name": "Volume / Nonnegative Packing",
        "auto_reject_family": None,
        "broken_assumption_required": (
            "Must introduce genuine signed cancellation rather than nonnegative "
            "weights, clique-cover LP, convex-body volume, or shift-averaged packing "
            "(which integrates to chibar_f(C_7) = 7/2 = 3.5)."
        ),
        "keywords": [
            ("convex-body packing", r"convex[\s\-]+body\s+packing", 1.5),
            ("volume packing", r"volume[\s\-]+packing", 1.5),
            ("Brascamp-Lieb", r"brascamp[\s\-–—]+lieb", 2.0),
            ("fractional clique cover", r"fractional\s+clique\s+cover|chi[\s_]*bar[\s_]*f|chibar[\s_]*f|\\bar\{\\chi\}_f", 2.0),
            ("Blichfeldt", r"\bblichfeldt\b", 1.5),
            ("Brunn-Minkowski", r"brunn[\s\-–—]+minkowski", 1.5),
            ("nonnegative packing", r"non[\s\-]?negative\s+(?:weight|packing|measure|density|cover)", 1.0),
            ("QSTAB", r"\bqstab\b", 1.5),
            ("clique cover", r"\bclique\s+cover\b", 1.0),
            ("shift averaging", r"shift[\s\-]+averag(?:ing|e)", 1.0),
            ("log-concave measure", r"log[\s\-]?concave\s+measure", 1.0),
        ],
        "primitives": [
            (
                "nonneg_clique_packing_lp",
                r"(?:non[\s\-]?negative|>=?\s*0|\\ge\s*0|ℝ_\+|R_\+).{0,120}(?:clique|maximal\s+clique|k_2|triangle).{0,120}(?:<=?\s*1|\\le\s*1|cover|pack)",
                2.5,
            ),
            (
                "fractional_cover_dual",
                r"(?:min(?:imize)?|inf).{0,80}(?:sum|∑).{0,60}(?:y_c|w_c|weight).{0,120}(?:cover|clique|edge)",
                2.0,
            ),
            (
                "volume_measure_packing_bound",
                r"(?:vol(?:ume)?|lebesgue|haar|mu)\s*\(.{0,40}\)\s*(?:<=?|>=?|<|>).{0,60}(?:m\(b\)|packing|count|cardinality|alpha)",
                2.0,
            ),
            (
                "brascamp_lieb_functional",
                r"(?:prod|∏).{0,60}\|\s*f_j\s*\(.{0,40}\)\s*\|\s*\^\{?\s*c_j|sum\s+c_j\s*(?:d_j|dim)|subspace\s+tuple.{0,80}det",
                2.5,
            ),
            (
                "no_signed_cancellation",
                r"no[\s\-]+signed[\s\-]+cancellation|strictly[\s\-]+non[\s\-]?negative|positive[\s\-]+weights?\s+only",
                2.0,
            ),
            (
                "shift_avg_torus_halo",
                r"(?:torus|r/.*?z|z\^d).{0,80}(?:shift|translat).{0,80}(?:averag|halo|vol)",
                2.0,
            ),
        ],
    },
    2: {
        "name": "GL-Invariant / Rank / Haemers / CVZ",
        "auto_reject_family": "any field/submodular Haemers rank",
        "broken_assumption_required": (
            "Must escape clique/P_3-fitting rank, fractional Haemers H_f^F(C_7) = 7/2 "
            "(all characteristics/division rings), entanglement-assisted Rényi O_p(G), "
            "and SL_r^3 nullcone quantization (error floor 1.0/2.0 on C_7)."
        ),
        "keywords": [
            ("Haemers", r"\bhaemers\b", 2.0),
            ("minrk / minrank", r"\bminrk\b|\bminrank\b|\bmin[\s\-]+rank\b", 2.0),
            ("fractional Haemers", r"fractional\s+haemers|h_f\^|\bH_f\b", 2.0),
            ("CVZ", r"\bcvz\b|christandl[\s\-–—]+vrana[\s\-–—]+zuiddam", 2.0),
            ("GL-invariant", r"\bgl[\s_\-]?(?:\(?\w+\)?\s*)?invariant\b|\bgl_r\b|\bgl\(r\b", 1.5),
            ("SL_r^3 nullcone", r"\bsl_?[r34]\b.{0,40}null[\s\-]?cone|\bnull[\s\-]?cone\b.{0,40}\bsl", 2.0),
            ("P_3-fitting tensor", r"p_?3[\s\-]+fitting|path[\s\-]+3[\s\-]+fitting", 2.0),
            ("clique-fitting tensor", r"clique[\s\-]+fitting", 2.0),
            ("Yinan Li O_p", r"yinan\s+li|\bo_p\s*\(\s*g\s*\)", 2.0),
            ("entanglement-assisted Rényi", r"entanglement[\s\-]+assisted.{0,40}(?:renyi|rényi|o_p|continuum)", 1.5),
            ("Kempf-Ness / GIT", r"kempf[\s\-–—]+ness|\bgit\s+stability\b|hilbert[\s\-–—]+mumford", 1.5),
            ("projective rank", r"projective\s+rank", 1.5),
            ("skew field / division ring", r"\b(?:skew\s+field|division\s+ring)\b", 1.0),
            ("submodular dimension", r"submodular\s+(?:dimension|rank)", 1.0),
        ],
        "primitives": [
            (
                "haemers_fitting_matrix",
                r"(?:a_?\{?ii\}?\s*(?:=|!=|≠)\s*(?:1|0|i_?[km])|diag.{0,30}nonzero|block[\s\-]+diagonal.{0,30}i_?[km]).{0,140}(?:non[\s\-]?edge|i\s*!~\s*j|a_?\{?ij\}?\s*=\s*0).{0,120}(?:rank|rk)",
                3.0,
            ),
            (
                "division_ring_or_field_rank",
                r"(?:skew\s+field|division\s+ring|all\s+char(?:acteristics)?|finite\s+field|f_q|f_p).{0,100}(?:rank|rk|minrk|fitting).{0,100}(?:non[\s\-]?edge|zero|block)",
                2.5,
            ),
            (
                "submodular_rank_density",
                r"submodular.{0,80}(?:rank|dimension|haemers|fit)|h_f\s*\(\s*g\s*\)|(?:rank\s*\(\s*a\s*\)\s*/\s*k)",
                2.0,
            ),
            (
                "p3_or_clique_3tensor_fit",
                r"(?:t_?\{?ijk\}?\s*=\s*m_?\{?ij\}?\s*m_?\{?jk\}?|3[\s\-]?tensor.{0,80}(?:p_?3|clique)[\s\-]?fit|f_?\{?(?:1/3|theta|θ)\}?\s*\(\s*t\s*\))",
                2.5,
            ),
            (
                "sl_nullcone_moment_map",
                r"(?:sl_?[r34]\^?3|gl_?[r34]\^?3).{0,80}(?:orbit|null[\s\-]?cone|moment\s+map|instab)|moment\s+map.{0,60}null[\s\-]?cone",
                2.5,
            ),
            (
                "strassen_quantum_functional_on_fit",
                r"(?:quantum\s+functional|asymptotic\s+spectrum|strassen).{0,100}(?:clique[\s\-]?fit|p_?3[\s\-]?fit|haemers|fitting)",
                2.0,
            ),
        ],
    },
    3: {
        "name": "Hilbert-Space / PSD / Orthogonal Rep",
        "auto_reject_family": "any l2/Hilbert norm",
        "broken_assumption_required": (
            "Must break l_2/Hilbert PSD structure and Hermitian symmetrization "
            "(M + M^dagger)/2 (all contractive l_2 projections, Mghirbi-Douglas "
            "vartheta_alpha, Bombieri norm, Phi_3 umbrella, and Riesz-Thorin "
            "vartheta_{RT,p} collapse to >= vartheta(C_7) = 3.3176672073940954)."
        ),
        "keywords": [
            ("Lovász vartheta", r"lov[aá]sz.{0,20}(?:theta|vartheta|ϑ|θ)|\bvartheta\b", 2.0),
            ("orthogonal representation", r"ortho(?:gonal|normal)\s+rep(?:resentation)?s?", 2.0),
            ("Hilbert space", r"\bhilbert[\s\-]+space\b|\bl_?2\s+norm\b|\bell_?2\s+norm\b", 1.5),
            ("Gram matrix", r"\bgram\s+matrix\b", 1.5),
            ("Mghirbi-Douglas", r"mghirbi[\s\-–—]+douglas|vartheta_?\{?\\?alpha\}?|theta_?\{?\\?alpha\}?", 2.0),
            ("Phi_3 umbrella", r"projective\s+umbrella|\bphi_?3\s*\(\s*g\s*\)|\\phi_3", 2.0),
            ("Bombieri norm", r"\bbombieri\s+norm\b", 2.0),
            ("Riesz-Thorin vartheta", r"riesz[\s\-–—]+thorin|vartheta_?\{?(?:rt|text\{rt\})", 2.0),
            ("numerical radius", r"numerical\s+radius", 1.5),
            ("spectral norm", r"spectral\s+norm|\|\s*[a-z]\s*\|\s*_2\b", 1.0),
            ("contractive l2 projection", r"contractive\s+(?:l_?2|ell_?2|hilbert)\s+projection", 2.0),
            ("handle vector", r"\bhandle\s+vector\b", 1.0),
        ],
        "primitives": [
            (
                "lovasz_primal_sdp",
                r"(?:x\s*(?:>=|\\succeq|⪰)\s*0|psd).{0,100}(?:tr(?:ace)?\s*\(\s*x\s*\)\s*=\s*1|diag\s*\(\s*x\s*\)).{0,120}(?:x_?\{?ij\}?\s*=\s*0|edge|non[\s\-]?edge)",
                2.5,
            ),
            (
                "orthonormal_labeling_minmax",
                r"(?:<|⟨)\s*[uv]_i\s*,\s*[uv]_j\s*(?:>|⟩)\s*=\s*0.{0,120}(?:max_?i|sup_?i).{0,60}(?:1\s*/\s*\|?\s*(?:<|⟨)\s*c|cos)",
                3.0,
            ),
            (
                "bivariate_gram_psd_kernel",
                r"(?:gram|inner\s+product|hilbert|hermitian).{0,100}(?:psd|positive\s+semidefinite|\\succeq\s*0|⪰\s*0).{0,100}(?:orthogon|zero\s+on\s+(?:edges?|non[\s\-]?edges?))",
                2.5,
            ),
            (
                "hermitian_symmetrization",
                r"\(\s*[ma]\s*\+\s*[ma]\s*(?:\^\\dagger|\^[\*h]|^t|\.t)\s*\)\s*/\s*2|symmetriz.{0,50}hermitian|w\s*\(\s*m\s*\)",
                2.0,
            ),
            (
                "bombieri_sym_frobenius",
                r"bombieri.{0,80}(?:frobenius|sym\^?d|symmetric\s+tensor)",
                2.5,
            ),
            (
                "renyi_theta_alpha_continuum",
                r"(?:renyi|rényi).{0,60}(?:vartheta|theta|orthogonal).{0,60}(?:alpha|α)\s*(?:in|∈)\s*\[?\s*0\s*,\s*2",
                2.5,
            ),
            (
                "riesz_thorin_interpolation_at_2",
                r"riesz[\s\-–—]+thorin|interpolat.{0,60}p\s*=\s*2\^?\+?|d/dp.{0,40}log.{0,30}p\s*=\s*2",
                2.5,
            ),
        ],
    },
    4: {
        "name": "Banach-Space / Operator-Norm Extensions",
        "auto_reject_family": None,
        "broken_assumption_required": (
            "Must avoid Ando's contractive l_p (p != 2) projection theorem (forces "
            "disjoint blocks -> chibar_f = 3.5), unbounded oblique idempotents (forces "
            "Tr -> Haemers), and asymmetric ||A||_{p->q} on Haemers matrices (gives 1 "
            "for p <= q and breaks Hadamard multiplicativity for p > q)."
        ),
        "keywords": [
            ("Ando's theorem", r"\bando'?s?\s+(?:theorem|structure|contractive|projection)|\bando\b.{0,30}l_?p", 2.0),
            ("Banach space", r"\bbanach[\s\-]+space\b", 1.5),
            ("contractive l_p projection", r"contractive\s+projections?\s+(?:on|in)\s+(?:l_?p|ell_?p|\\ell_p)", 2.0),
            ("oblique projection", r"oblique\s+(?:projection|idempotent)", 2.0),
            ("operator norm p->q", r"operator\s+norm.{0,30}p\s*(?:->|→|\\to)\s*q|\|\s*[a-z]\s*\|\s*_?\{?p\s*(?:->|→|\\to)\s*q\}?", 2.0),
            ("l_p (p != 2)", r"(?:l_?p|ell_?p|\\ell_p).{0,40}(?:p\s*(?:!=|≠|\\ne)\s*2|p\s*<>\s*2)", 1.5),
            ("Hadamard multiplicativity", r"hadamard.{0,60}(?:multiplicat|h_2|inf(?:ty)?\s*(?:->|→|\\to)\s*1)", 1.5),
            ("norm-1 idempotent", r"norm[\s\-]?1\s+(?:projection|idempotent)|norm[\s\-]+preserving\s+idempotent", 2.0),
        ],
        "primitives": [
            (
                "ando_lp_idempotent",
                r"(?:p\^2\s*=\s*p|idempotent|projection).{0,100}(?:\|\s*p\s*\|\s*_?\{?p(?:\s*->\s*p)?\}?\s*<=?\s*1|contractive|norm[\s\-]?1).{0,100}(?:l_?p|ell_?p|\\ell_p|1\s*<=?\s*p|p\s*(?:!=|≠|\\ne)\s*2)",
                3.0,
            ),
            (
                "disjoint_block_projection",
                r"disjoint[\s\-]+(?:support|block).{0,80}(?:projection|idempotent|ando)|(?:p\^2\s*=\s*p).{0,80}disjoint[\s\-]+blocks?",
                2.5,
            ),
            (
                "oblique_unbounded_idempotent",
                r"(?:oblique|unbounded|non[\s\-]?self[\s\-]?adjoint).{0,60}(?:idempotent|p\^2\s*=\s*p|projection).{0,100}(?:tr(?:ace)?|rank|haemers)",
                2.5,
            ),
            (
                "asymmetric_p_to_q_haemers",
                r"\|\|\s*[am]\s*\|\|\s*_?\{?(?:p|inf(?:ty)?|\\infty|2|3|4)\s*(?:->|→|\\to)\s*(?:q|1|1\.5|2)\}?|\b(?:p\s*>\s*q|p\s*<=?\s*q)\b.{0,80}(?:a_i\s*=\s*i_m|fitting|haemers|hadamard)",
                2.5,
            ),
            (
                "hadamard_inf_to_1_violation",
                r"\|?\s*h_2\^?\{?(?:\\otimes|⊗|tensor)\s*2\}?\s*\|?._?\{?.*?(?:inf|∞).*?1",
                2.5,
            ),
        ],
    },
    5: {
        "name": "Krein-Space alpha = 0 Relaxation",
        "auto_reject_family": None,
        "broken_assumption_required": (
            "Must eliminate indefinite null-cone blow-up above signature (2,2): "
            "Theta_Krein with |v^dagger J v|^gamma damping fails packing at (3,1) "
            "(1.038992), (3,3) (1.045595), and (4,2) (1.096490)."
        ),
        "keywords": [
            ("Krein space", r"\bkrein\b", 2.0),
            ("Pontryagin space", r"\bpontryagin\b", 2.0),
            ("indefinite inner product", r"indefinite\s+(?:inner\s+product|metric|gram|hermitian\s+form)", 2.0),
            ("pseudo-Euclidean", r"pseudo[\s\-]+euclidean", 1.5),
            ("J-orthogonal / J-inner product", r"\bj[\s\-]+(?:orthogonal|inner\s+product|self[\s\-]?adjoint|metric|unitary)", 2.0),
            ("Theta_Krein", r"theta_?\{?krein\}?|\\theta_?\{?\\text\{krein\}|\bkrein\b.{0,30}alpha\s*=\s*0", 2.0),
            ("indefinite null-cone", r"indefinite.{0,30}null[\s\-]?cone|null[\s\-]?cone\s+blow[\s\-]?up", 2.0),
            ("signature (p,q)", r"signature\s*\(\s*\d+\s*,\s*\d+\s*\)", 1.0),
        ],
        "primitives": [
            (
                "krein_j_matrix_definition",
                r"\bj\s*=\s*(?:diag|block[\s\-]?diag)\s*\(\s*(?:\+?\s*i_?[pn]|\+?\s*1).*?-\s*(?:i_?[qm]|1)",
                3.0,
            ),
            (
                "krein_damped_inner_product",
                r"\|\s*[uv]\s*(?:\^\\dagger|\^[\*h]|^t|\.t\.conj)\s*j\s*[uv]\s*\|\s*\^\{?\s*(?:gamma|γ|1|α|alpha)",
                3.0,
            ),
            (
                "j_orthogonality_non_edges",
                r"(?:[uv]_i\s*(?:\^\\dagger|\^[\*h]|^t)\s*j\s*[uv]_j\s*=\s*0|j[\s\-]+orthogon).{0,120}(?:non[\s\-]?edge|i\s*!~\s*j|indep|signature)",
                2.5,
            ),
            (
                "isotropic_null_vector_form",
                r"(?:v\s*(?:\^\\dagger|\^[\*h]|^t)\s*j\s*v\s*=\s*0|isotropic\s+vector|zero[\s\-]+norm\s+non[\s\-]?zero).{0,120}(?:pack|signature|indefinite|minkowski|krein)",
                2.5,
            ),
            (
                "indefinite_signature_tuple",
                r"(?:hyperbolic|minkowski|lorentzian|indefinite).{0,80}(?:signature|\(\s*[234]\s*,\s*[123]\s*\))",
                2.0,
            ),
        ],
    },
}


# ---------------------------------------------------------------------------
# Behavioral fingerprint matchers per bucket
# ---------------------------------------------------------------------------
def _behavioral_hits(bucket_id: int, record: dict[str, Any]) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    values = record.get("values") if isinstance(record.get("values"), dict) else {}
    metrics = record.get("metrics") if isinstance(record.get("metrics"), dict) else {}

    def add(rule_id: str, weight: float, strong: bool, detail: str) -> None:
        hits.append({"rule": rule_id, "weight": weight, "strong": strong, "detail": detail})

    if bucket_id == 1:
        if (
            _approx(values.get("C5"), CHI_BAR_F_C5, 1e-3)
            and _approx(values.get("C7"), CHI_BAR_F_C7, 1e-3)
        ):
            extra = ""
            if _approx(values.get("Cbar7"), CHI_BAR_F_CBAR7, 1e-3):
                extra = f", Cbar7={values['Cbar7']}~=7/3"
            add(
                "values_match_chibar_f_odd_cycles",
                5.0,
                True,
                f"C5={values['C5']}~=2.5, C7={values['C7']}~=3.5{extra}",
            )
        elif _approx(values.get("C7"), CHI_BAR_F_C7, 1e-4) and _finite(values.get("C7_sq")) and _approx(values.get("C7_sq"), CHI_BAR_F_C7_SQ, 1e-3):
            add(
                "values_match_chibar_f_C7_and_sq",
                4.0,
                True,
                f"C7={values['C7']}~=3.5, C7_sq={values['C7_sq']}~=12.25",
            )
        if metrics.get("weights_nonnegative") is True and metrics.get("signed_cancellation") is False:
            add(
                "nonnegative_no_cancellation_flag",
                3.5,
                True,
                "weights_nonnegative=True and signed_cancellation=False",
            )
        if _finite(metrics.get("chibar_f_ratio")) and abs(float(metrics["chibar_f_ratio"]) - 1.0) <= 1e-3:
            add(
                "chibar_f_ratio_unity",
                3.0,
                False,
                f"chibar_f_ratio={metrics['chibar_f_ratio']}~=1.0",
            )

    elif bucket_id == 2:
        if (
            _approx(values.get("C5"), 2.5, 1e-3)
            and _approx(values.get("C7"), 3.5, 1e-3)
            and (metrics.get("field_char") is not None or metrics.get("haemers_matrix_fit") is True or metrics.get("rank_based") is True)
        ):
            add(
                "haemers_fractional_values_3_5",
                5.0,
                True,
                f"C5=2.5, C7=3.5 with rank/field indicator (field_char={metrics.get('field_char')})",
            )
        if (
            _approx(values.get("C5"), 3.0, 1e-3)
            and _approx(values.get("C7"), 4.0, 1e-3)
            and (metrics.get("field_char") is not None or metrics.get("rank_based") is True or _approx(values.get("Cbar7"), 3.0, 1e-3))
        ):
            add(
                "haemers_integer_minrk_values",
                4.5,
                True,
                f"C5={values.get('C5')}~=3, C7={values.get('C7')}~=4 (integer minrk profile)",
            )
        if _approx(metrics.get("p3_F_one_third"), 5.5934, 5e-3):
            add(
                "p3_product_F_one_third_5_5934",
                5.0,
                True,
                f"p3_F_one_third={metrics['p3_F_one_third']}~=5.5934",
            )
        if _approx(metrics.get("cvz_generic_F_theta"), 4.0, 1e-3):
            add(
                "cvz_generic_F_theta_4",
                4.0,
                True,
                f"cvz_generic_F_theta={metrics['cvz_generic_F_theta']}~=4.0",
            )
        nc_c5 = metrics.get("nullcone_error_floor_C5")
        nc_c7 = metrics.get("nullcone_error_floor_C7")
        if (_approx(nc_c5, 0.5, 1e-3) or _approx(nc_c5, 1.0, 1e-3)) and (
            _approx(nc_c7, 1.0, 1e-3) or _approx(nc_c7, 2.0, 1e-3)
        ):
            add(
                "sl_nullcone_quantized_error_floor",
                5.0,
                True,
                f"nullcone_error_floor C5={nc_c5} in {{0.5,1.0}}, C7={nc_c7} in {{1.0,2.0}}",
            )

    elif bucket_id == 3:
        if (
            _approx(values.get("C5"), SQRT5, 1e-4)
            and _approx(values.get("C7"), VARTHETA_C7, 1e-4)
        ):
            extra = ""
            if _approx(values.get("Cbar7"), VARTHETA_CBAR7, 1e-4):
                extra = f", Cbar7={values['Cbar7']}~=2.109916"
            add(
                "values_match_lovasz_vartheta",
                5.0,
                True,
                f"C5={values['C5']}~=sqrt(5), C7={values['C7']}~=vartheta(C7){extra}",
            )
        elif (
            _finite(values.get("C5"))
            and _finite(values.get("C7"))
            and _finite(values.get("Cbar7"))
            and float(values["C5"]) >= SQRT5 - 1e-6
            and float(values["C7"]) >= VARTHETA_C7 - 1e-6
            and float(values["C7"]) * float(values["Cbar7"]) >= 7.0 - 1e-6
            and metrics.get("psd_hilbert") is True
        ):
            add(
                "psd_above_vartheta_floor",
                4.5,
                True,
                f"psd_hilbert=True with C5={values['C5']}>=sqrt(5) and C7={values['C7']}>=vartheta(C7)",
            )
        if metrics.get("psd_hilbert") is True and metrics.get("hermitian_symmetrized") is True:
            add(
                "psd_hermitian_symmetrized",
                4.0,
                True,
                "psd_hilbert=True and hermitian_symmetrized=True",
            )
        if _approx(metrics.get("rt_deriv_p2_C5"), 0.0, 1e-5) and _approx(metrics.get("rt_deriv_p2_C7"), 0.0, 1e-5):
            add(
                "riesz_thorin_zero_slope_at_p2",
                5.0,
                True,
                f"rt_deriv_p2 C5={metrics['rt_deriv_p2_C5']}, C7={metrics['rt_deriv_p2_C7']} (== 0)",
            )
        if metrics.get("phi3_ge_vartheta") is True:
            add(
                "phi3_ge_vartheta_umbrella",
                3.5,
                False,
                "phi3_ge_vartheta=True",
            )

    elif bucket_id == 4:
        p = metrics.get("p")
        q = metrics.get("q")
        if _finite(metrics.get("hadamard_mult_ratio")) and float(metrics["hadamard_mult_ratio"]) > 1.0 + 1e-6:
            add(
                "hadamard_non_multiplicative_ratio",
                5.0,
                True,
                f"hadamard_mult_ratio={metrics['hadamard_mult_ratio']} > 1.0 (breaks ||H_2^{{\\otimes 2}}||<=||H_2||^2)",
            )
        if metrics.get("contractive_lp_projection") is True and _finite(p) and abs(float(p) - 2.0) > 1e-6:
            add(
                "ando_contractive_lp_ne_2",
                4.5,
                True,
                f"contractive_lp_projection=True with p={p} != 2",
            )
        if _finite(p) and _finite(q) and float(p) <= float(q) and _approx(values.get("Kbar_2"), 1.0, 1e-6):
            add(
                "pq_le_collapses_to_1",
                5.0,
                True,
                f"p={p} <= q={q} and Kbar_2={values.get('Kbar_2')}~=1.0 (fails Gate 1 validity)",
            )
        if _finite(p) and _finite(q) and float(p) > float(q) and metrics.get("haemers_matrix_fit") is True:
            add(
                "pq_gt_on_haemers_matrix",
                4.0,
                True,
                f"p={p} > q={q} applied to Haemers fitting matrix",
            )
        if metrics.get("oblique_unbounded") is True and _approx(values.get("C7"), 3.5, 1e-3):
            add(
                "oblique_collapses_ge_3_5",
                4.0,
                True,
                f"oblique_unbounded=True with C7={values.get('C7')}~=3.5",
            )

    elif bucket_id == 5:
        ratios = metrics.get("krein_packing_ratios")
        if isinstance(ratios, dict):
            violations = []
            for sig_str, val in ratios.items():
                sig = _parse_signature(sig_str)
                if sig is not None and _finite(val) and (sig[0] >= 3 or (sig[0] >= 2 and sig[1] >= 3) or sig[0] + sig[1] >= 5):
                    if float(val) > 1.0 + 1e-6:
                        violations.append(f"{sig}:{float(val):.6f}")
            if violations:
                add(
                    "krein_packing_violation_above_2_2",
                    5.0,
                    True,
                    "packing ratio > 1.0 above signature (2,2): " + ", ".join(violations),
                )
        sig = _parse_signature(metrics.get("signature"))
        gamma = metrics.get("gamma")
        if sig is not None and sig[0] >= 1 and sig[1] >= 1:
            if sig in KREIN_EXCEEDS_THRESHOLD_SIGNATURES or (sig[0] + sig[1] >= 4 and max(sig) >= 3):
                detail = f"indefinite signature {sig}"
                if _finite(gamma):
                    detail += f", gamma={gamma}"
                if sig in KREIN_EXCEEDS_THRESHOLD_SIGNATURES:
                    detail += f" (recorded exp82-83 violation {KREIN_EXCEEDS_THRESHOLD_SIGNATURES[sig]})"
                add("indefinite_signature_above_2_2", 4.5, True, detail)
            elif _finite(gamma) and float(gamma) >= 0.0:
                add(
                    "indefinite_signature_with_damping",
                    3.0,
                    False,
                    f"indefinite signature {sig} with damping gamma={gamma}",
                )
        if metrics.get("indefinite_nullcone_blowup") is True:
            add(
                "indefinite_nullcone_blowup_flag",
                4.5,
                True,
                "indefinite_nullcone_blowup=True",
            )

    return hits


def _is_negated_clause(text: str, start: int) -> bool:
    """Return True if match at text[start:] sits inside an explicit disclaimer clause."""
    window_start = max(0, start - 90)
    prefix = text[window_start:start].lower()
    # Stay within the current sentence/newline
    for sep in (". ", "; ", "\n"):
        idx = prefix.rfind(sep)
        if idx != -1:
            prefix = prefix[idx + len(sep) :]
    return bool(
        re.search(
            r"\b(?:does\s+not|do\s+not|did\s+not|without|cannot|never|is\s+not\s+a|not\s+an?|avoids?|instead\s+of|rather\s+than)\b",
            prefix,
        )
    )


def detect(record: dict[str, Any]) -> dict[str, Any]:
    """Deterministically classify a candidate/idea record against Buckets 1-5."""
    text = _norm_text(record)
    prim_text = _norm_primitives(record)

    bucket_reports: dict[str, dict[str, Any]] = {}
    triggered_kill: list[int] = []
    flagged: list[int] = []
    auto_rejected_hits: list[str] = []

    for bid in (1, 2, 3, 4, 5):
        spec = BUCKET_SPECS[bid]
        kw_hits: list[dict[str, Any]] = []
        kw_score = 0.0
        for label, pattern, weight in spec["keywords"]:
            for m in re.finditer(pattern, text, flags=re.IGNORECASE | re.DOTALL):
                if _is_negated_clause(text, m.start()):
                    continue
                kw_hits.append({"label": label, "match": m.group(0)[:80], "weight": weight})
                kw_score += weight
                break
        kw_score_capped = min(3.0, kw_score)

        prim_hits: list[dict[str, Any]] = []
        prim_score = 0.0
        for rule_id, pattern, weight in spec["primitives"]:
            m = re.search(pattern, prim_text, flags=re.IGNORECASE | re.DOTALL)
            if m:
                prim_hits.append({"rule": rule_id, "match": m.group(0)[:100], "weight": weight})
                prim_score += weight
        prim_score_capped = min(4.0, prim_score)

        beh_hits = _behavioral_hits(bid, record)
        beh_score_capped = min(5.0, sum(h["weight"] for h in beh_hits))
        beh_strong = any(h["strong"] for h in beh_hits)

        channels = int(bool(kw_hits)) + int(bool(prim_hits)) + int(bool(beh_hits))
        total_score = round(kw_score_capped + prim_score_capped + beh_score_capped, 4)

        is_kill = (
            (channels >= KILL_MIN_CHANNELS and total_score >= KILL_MIN_SCORE)
            or (beh_strong and beh_score_capped >= 4.0)
        )
        is_flag = (not is_kill) and (total_score >= FLAG_MIN_SCORE)

        if is_kill:
            status = "KILL"
            triggered_kill.append(bid)
            if spec["auto_reject_family"]:
                auto_rejected_hits.append(spec["auto_reject_family"])
        elif is_flag:
            status = "FLAG"
            flagged.append(bid)
        else:
            status = "CLEAR"

        bucket_reports[str(bid)] = {
            "name": spec["name"],
            "status": status,
            "score": total_score,
            "channel_scores": {
                "keyword": round(kw_score_capped, 4),
                "primitive": round(prim_score_capped, 4),
                "behavioral": round(beh_score_capped, 4),
            },
            "confidence_channels": channels,
            "keyword_hits": kw_hits,
            "primitive_hits": prim_hits,
            "behavioral_hits": beh_hits,
            "broken_assumption_required": spec["broken_assumption_required"],
        }

    if triggered_kill:
        verdict = "KILL_DUPLICATE"
    elif flagged:
        verdict = "FLAG_CLOSE_REVIEW"
    else:
        verdict = "PASS_BUCKETS_1_TO_5"

    return {
        "record_id": str(record.get("id", record.get("candidate_id", "unnamed"))),
        "verdict": verdict,
        "triggered_buckets": triggered_kill,
        "flagged_buckets": flagged,
        "auto_rejected_families_hit": sorted(set(auto_rejected_hits)),
        "bucket_reports": bucket_reports,
    }


# ---------------------------------------------------------------------------
# Reference mathematical verifications for Buckets 1-5 (exact / dual-check)
# ---------------------------------------------------------------------------
def _cycle_adj(n: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        a[i, (i + 1) % n] = 1
        a[i, (i - 1) % n] = 1
    return a


def _complement_adj(a: np.ndarray) -> np.ndarray:
    n = a.shape[0]
    return 1 - a - np.eye(n, dtype=np.int64)


def _solve_fractional_clique_cover(adj: np.ndarray) -> float:
    """Solve chi_bar_f(G) via exact-feasible LP over all maximal cliques (small G)."""
    n = adj.shape[0]
    # Enumerate all cliques of size >= 1 (small graphs: n <= 7)
    cliques: list[tuple[int, ...]] = []
    for r in range(1, n + 1):
        for comb in itertools.combinations(range(n), r):
            if all(adj[u, v] == 1 for u, v in itertools.combinations(comb, 2)):
                cliques.append(comb)
    m = len(cliques)
    c = np.ones(m, dtype=float)
    a_ub = np.zeros((n, m), dtype=float)
    for j, clq in enumerate(cliques):
        for v in clq:
            a_ub[v, j] = -1.0
    b_ub = -np.ones(n, dtype=float)
    res = linprog(c, A_ub=a_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed: {res.message}")
    return float(res.fun)


def _solve_lovasz_vartheta(adj: np.ndarray) -> float:
    """Solve primal Lovasz theta SDP via cvxpy + CLARABEL."""
    n = adj.shape[0]
    x = cp.Variable((n, n), symmetric=True)
    constraints = [x >> 0, cp.trace(x) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i, j] == 1:
                constraints.append(x[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(x)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"SDP failed: {prob.status}")
    return float(prob.value)


def _operator_norm_inf_to_1(mat: np.ndarray) -> float:
    """Exact ||mat||_{inf -> 1} by enumerating all x in {-1, +1}^n (small n)."""
    n = mat.shape[1]
    best = 0.0
    for bits in itertools.product((-1.0, 1.0), repeat=n):
        x = np.array(bits, dtype=float)
        val = float(np.sum(np.abs(mat @ x)))
        if val > best:
            best = val
    return best


def run_reference_verifications() -> dict[str, Any]:
    """Run live, deterministic mathematical reference checks for Buckets 1-5."""
    c5 = _cycle_adj(5)
    c7 = _cycle_adj(7)
    cbar7 = _complement_adj(c7)

    # Bucket 1: Fractional clique cover LP (HiGHS)
    b1_c5 = _solve_fractional_clique_cover(c5)
    b1_c7 = _solve_fractional_clique_cover(c7)
    b1_cbar7 = _solve_fractional_clique_cover(cbar7)

    # Bucket 2: Explicit k=2 block Haemers fitting matrix realization over R/any field
    # For odd cycle C_n, assign each vertex i the 2-clique-incidence row in R^n:
    # edges e_j = {j, (j+1)%n}; vertex i participates in e_{i-1} and e_i.
    # For block size k=2, place 2x2 matrix blocks matching edge overlap -> rank = n,
    # giving H_f(C_n) <= n/2 = 3.5 for C_7, 2.5 for C_5.
    b2_reports = {}
    for name, n in (("C5", 5), ("C7", 7)):
        # Construct B (2n x n): for each vertex i, two rows correspond to its two incident edges
        # Wait: standard fractional 2-block clique cover matrix A = U U^T is (2n x 2n) with
        # A_ii = I_2 on diagonal and A_ij = 0 on non-edges, rank(A) <= n.
        # Specifically: for vertex i, let u_{i,1} = e_{(i-1) mod n}, u_{i,2} = e_i in R^n.
        # Diagonal block U_i U_i^T = I_2. For edge {i, i+1}, U_i U_{i+1}^T has a single 1 (nonzero).
        # For non-edge {i, j}, U_i U_j^T = 0 identically!
        u_blocks = []
        for i in range(n):
            ui = np.zeros((2, n), dtype=np.int64)
            ui[0, (i - 1) % n] = 1
            ui[1, i] = 1
            u_blocks.append(ui)
        u_mat = np.vstack(u_blocks)
        a_mat = u_mat @ u_mat.T
        adj = _cycle_adj(n)
        diag_ok = all(np.array_equal(a_mat[2 * i : 2 * i + 2, 2 * i : 2 * i + 2], np.eye(2, dtype=np.int64)) for i in range(n))
        non_edge_zero = all(
            np.array_equal(a_mat[2 * i : 2 * i + 2, 2 * j : 2 * j + 2], np.zeros((2, 2), dtype=np.int64))
            for i in range(n)
            for j in range(n)
            if i != j and adj[i, j] == 0
        )
        rk = int(np.linalg.matrix_rank(a_mat))
        b2_reports[name] = {
            "block_size_k": 2,
            "matrix_shape": list(a_mat.shape),
            "diag_blocks_are_I2": diag_ok,
            "non_edge_blocks_zero": non_edge_zero,
            "rank": rk,
            "rank_over_k": rk / 2.0,
        }

    # Bucket 3: Lovasz vartheta SDP (CLARABEL) vs exact closed forms
    b3_c5 = _solve_lovasz_vartheta(c5)
    b3_c7 = _solve_lovasz_vartheta(c7)
    b3_cbar7 = _solve_lovasz_vartheta(cbar7)

    # Bucket 4: Hadamard H_2 and H_2^{\otimes 2} under ||.||_{inf -> 1}
    h2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    h4 = np.kron(h2, h2)
    norm_h2 = _operator_norm_inf_to_1(h2)
    norm_h4 = _operator_norm_inf_to_1(h4)
    # Also ||I_2||_{p->q} for p <= q (example p=2, q=inf -> 1.0; p=1, q=2 -> 1.0)
    id2 = np.eye(2)
    # For diagonal matrix I_2, ||I_2||_{p->q} = max_i |1| = 1 whenever p <= q
    id2_2_to_inf = float(np.max(np.linalg.norm(id2, axis=1)))
    id2_1_to_2 = float(np.max(np.linalg.norm(id2, axis=0)))

    # Bucket 5: Explicit Krein isotropic null-cone blowup witness at signature (1,1)
    j11 = np.diag([1.0, -1.0])
    v_null = np.array([1.0, 1.0])
    w_test = np.array([1.0, -1.0])
    null_self = float(v_null @ j11 @ v_null)
    scaled_cross = float((1e6 * v_null) @ j11 @ w_test)

    return {
        "bucket1_fractional_clique_cover": {
            "solver": "scipy.optimize.linprog (HiGHS)",
            "C5": b1_c5,
            "C5_exact": CHI_BAR_F_C5,
            "C7": b1_c7,
            "C7_exact": CHI_BAR_F_C7,
            "Cbar7": b1_cbar7,
            "Cbar7_exact": CHI_BAR_F_CBAR7,
            "max_abs_err": max(
                abs(b1_c5 - CHI_BAR_F_C5),
                abs(b1_c7 - CHI_BAR_F_C7),
                abs(b1_cbar7 - CHI_BAR_F_CBAR7),
            ),
        },
        "bucket2_haemers_k2_realization": b2_reports,
        "bucket3_lovasz_vartheta_sdp": {
            "solver": "cvxpy + CLARABEL",
            "C5": b3_c5,
            "C5_exact": SQRT5,
            "C7": b3_c7,
            "C7_exact": VARTHETA_C7,
            "Cbar7": b3_cbar7,
            "Cbar7_exact": VARTHETA_CBAR7,
            "product_C7_Cbar7": b3_c7 * b3_cbar7,
            "max_abs_err": max(
                abs(b3_c5 - SQRT5),
                abs(b3_c7 - VARTHETA_C7),
                abs(b3_cbar7 - VARTHETA_CBAR7),
            ),
        },
        "bucket4_banach_operator_norms": {
            "hadamard_H2_inf_to_1": norm_h2,
            "hadamard_H2_tensor2_inf_to_1": norm_h4,
            "hadamard_submult_ratio": norm_h4 / (norm_h2 * norm_h2),
            "submult_violated": norm_h4 > norm_h2 * norm_h2,
            "I2_norm_2_to_inf": id2_2_to_inf,
            "I2_norm_1_to_2": id2_1_to_2,
        },
        "bucket5_krein_nullcone_witness": {
            "signature": [1, 1],
            "v_null": [1.0, 1.0],
            "v_dagger_J_v": null_self,
            "scaled_1e6_v_dagger_J_w": scaled_cross,
            "map_recorded_gamma1_violations": {
                "(3,1)": 1.038992,
                "(3,3)": 1.045595,
                "(4,2)": 1.096490,
            },
        },
    }


# ---------------------------------------------------------------------------
# Positive-control, hybrid, and negative-control test suite
# ---------------------------------------------------------------------------
def build_test_cases() -> list[dict[str, Any]]:
    return [
        # --- Bucket 1 positive controls (3) ---
        {
            "id": "pos_b1_direct_brascamp_lieb",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [1],
            "kind": "positive_direct",
            "title": "Brascamp-Lieb convex-body volume packing for C7",
            "description": (
                "Nonnegative volume packing via Brascamp-Lieb inequalities and "
                "fractional clique cover over maximal cliques K_2 of C_7^d. "
                "No signed cancellation is used; yields chibar_f(C7) = 3.5."
            ),
            "primitives": ["w >= 0 on cliques K_2, sum_{v in I} b_v <= 1", "prod ||f_j||^{c_j}"],
            "values": {"C5": 2.5, "C7": 3.5, "Cbar7": 2.3333333333333335, "C7_sq": 12.25},
        },
        {
            "id": "pos_b1_disguised_measure_cover",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [1],
            "kind": "positive_disguised",
            "title": "Dual density decomposition of torus packing",
            "description": (
                "Assign strictly positive weights only on maximal cliques in the "
                "torus R/3.5Z^d and apply translation shift averaging to relate "
                "Vol(B) <= packing cardinality."
            ),
            "primitives": ["positive weights only; sum_{v in clique} x_v <= 1", "Vol(B) <= M(B)"],
            "metrics": {"weights_nonnegative": True, "signed_cancellation": False},
        },
        {
            "id": "pos_b1_behavioral_only_chibar",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [1],
            "kind": "positive_behavioral",
            "title": "Unnamed functional X1",
            "description": "Evaluated table for unnamed functional X1 on odd cycles.",
            "values": {"Kbar_2": 2.0, "C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0, "C5_sq": 6.25, "C7_sq": 12.25},
        },
        # --- Bucket 2 positive controls (3) ---
        {
            "id": "pos_b2_direct_haemers_cvz",
            "expected_verdict": "KILL_DUPLICATE",
            # Fractional Haemers shares exact (C5=2.5, C7=3.5, Cbar7=7/3) behavioral
            # fingerprint with Bucket 1 fractional clique cover, so both [1, 2] trigger.
            "expected_buckets": [1, 2],
            "kind": "positive_direct",
            "title": "Fractional Haemers H_f^F and clique-fitting CVZ",
            "description": (
                "Computes fractional Haemers rank H_f^F(G) over finite fields F_p "
                "and compares with P_3-fitting 3-tensor CVZ quantum functional F_{1/3}."
            ),
            "primitives": ["A_ii = I_k, A_ij = 0 on non-edges, minimize rank(A)/k", "T_{ijk} = M_{ij} M_{jk}"],
            "values": {"C5": 2.5, "C7": 3.5, "Cbar7": 2.3333333333333335},
            "metrics": {"field_char": 2, "p3_F_one_third": 5.5934},
        },
        {
            "id": "pos_b2_disguised_division_ring_rank",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [2],
            "kind": "positive_disguised",
            "title": "Non-commutative block-support dimension bound",
            "description": (
                "Constructs a matrix over a division ring whose diagonal blocks are "
                "I_k and off-diagonal blocks are zero on non-edges, minimizing "
                "submodular dimension rank(A)/k."
            ),
            "primitives": ["skew field; diag nonzero I_k; non-edge A_ij = 0; rank(A)/k"],
            "metrics": {"rank_based": True, "field_char": 0},
        },
        {
            "id": "pos_b2_behavioral_nullcone_floor",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [2],
            "kind": "positive_behavioral",
            "title": "Unnamed tensor stability bound X2",
            "description": "Orbit optimization error floors recorded on C5 and C7.",
            "metrics": {
                "nullcone_error_floor_C5": 0.5,
                "nullcone_error_floor_C7": 1.0,
                "cvz_generic_F_theta": 4.0,
            },
        },
        # --- Bucket 3 positive controls (3) ---
        {
            "id": "pos_b3_direct_lovasz_renyi",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [3],
            "kind": "positive_direct",
            "title": "Mghirbi-Douglas Renyi vartheta_alpha and Bombieri norm",
            "description": (
                "Orthogonal representation PSD relaxation over Hilbert space with "
                "Mghirbi-Douglas vartheta_alpha (alpha in [0,2]) and Bombieri norm "
                "on Sym^d."
            ),
            "primitives": ["X >= 0, Tr(X) = 1, X_ij = 0 on edges", "Bombieri Frobenius Sym^d"],
            "values": {"C5": SQRT5, "C7": VARTHETA_C7, "Cbar7": VARTHETA_CBAR7},
        },
        {
            "id": "pos_b3_disguised_gram_kernel",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [3],
            "kind": "positive_disguised",
            "title": "Bivariate unit-sphere angle cap functional",
            "description": (
                "Assigns unit vectors in R^n with inner product zero on non-edges "
                "and minimizes max_i 1/|<c, u_i>|^2; symmetrizes matrix M via "
                "(M + M^dagger)/2."
            ),
            "primitives": ["<u_i, u_j> = 0, max_i 1/|<c, u_i>|^2", "(M + M^dagger)/2"],
            "metrics": {"psd_hilbert": True, "hermitian_symmetrized": True},
        },
        {
            "id": "pos_b3_behavioral_riesz_thorin",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [3],
            "kind": "positive_behavioral",
            "title": "Unnamed interpolation functional X3",
            "description": "Basis-dependent interpolation sweep evaluated near p=2+.",
            "values": {"C5": SQRT5, "C7": VARTHETA_C7, "Cbar7": VARTHETA_CBAR7},
            "metrics": {"rt_deriv_p2_C5": 0.0, "rt_deriv_p2_C7": 0.0},
        },
        # --- Bucket 4 positive controls (3) ---
        {
            "id": "pos_b4_direct_ando_lp",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [4],
            "kind": "positive_direct",
            "title": "Contractive projections on l_p (p != 2) via Ando theorem",
            "description": (
                "Studies contractive projections on l_p (p != 2) in Banach space; "
                "Ando's theorem forces disjoint blocks collapsing to fractional clique cover."
            ),
            "primitives": ["P^2 = P, ||P||_{p->p} <= 1, l_p, p != 2", "disjoint blocks projection"],
            "metrics": {"contractive_lp_projection": True, "p": 1.5},
        },
        {
            "id": "pos_b4_disguised_idempotent_norm1",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [4],
            "kind": "positive_disguised",
            "title": "Norm-preserving idempotent scheme for p=3",
            "description": (
                "Constructs a norm-1 idempotent linear operator P^2 = P preserving "
                "the l_p norm with p != 2 to bound graph independence number."
            ),
            "primitives": ["P^2 = P, norm-1, l_p, p != 2"],
            "metrics": {"contractive_lp_projection": True, "p": 3.0},
        },
        {
            "id": "pos_b4_behavioral_hadamard_pq",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [4],
            "kind": "positive_behavioral",
            "title": "Unnamed asymmetric operator bound X4",
            "description": "Evaluated operator norm ||A||_{inf->1} on Hadamard tensor powers.",
            "values": {"Kbar_2": 1.0},
            "metrics": {"p": 1.0, "q": 2.0, "hadamard_mult_ratio": 2.0},
        },
        # --- Bucket 5 positive controls (3) ---
        {
            "id": "pos_b5_direct_krein_gamma1",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [5],
            "kind": "positive_direct",
            "title": "Krein-space alpha = 0 relaxation Theta_Krein",
            "description": (
                "Uses Krein space with indefinite inner product J = diag(+I_p, -I_q) "
                "and |v^dagger J v|^gamma damping; tested at signatures (3,1), (3,3), (4,2)."
            ),
            "primitives": ["J = diag(+I_p, -I_q)", "|v^dagger J v|^gamma"],
            "metrics": {
                "signature": [3, 1],
                "gamma": 1.0,
                "krein_packing_ratios": {"(3,1)": 1.038992, "(3,3)": 1.045595, "(4,2)": 1.096490},
            },
        },
        {
            "id": "pos_b5_disguised_minkowski_packing",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [5],
            "kind": "positive_disguised",
            "title": "Hyperbolic pseudo-Euclidean sphere packing",
            "description": (
                "Embeds non-edges as J-orthogonal vectors in a Lorentzian "
                "pseudo-Euclidean space of signature (4,2) with isotropic zero-norm "
                "nonzero vectors."
            ),
            "primitives": ["v^T J v = 0 isotropic vector; pseudo-Euclidean signature (4,2)"],
            "metrics": {"signature": [4, 2], "gamma": 1.0},
        },
        {
            "id": "pos_b5_behavioral_signature_ratios",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [5],
            "kind": "positive_behavioral",
            "title": "Unnamed indefinite packing table X5",
            "description": "Packing ratios measured across varying signatures.",
            "metrics": {
                "krein_packing_ratios": {"(1,1)": 0.99, "(2,2)": 1.0, "(3,1)": 1.038992},
                "indefinite_nullcone_blowup": True,
            },
        },
        # --- Cross-bucket hybrid controls (2) ---
        {
            "id": "hybrid_b2_b4_oblique_haemers",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [2, 4],
            "kind": "hybrid",
            "title": "Oblique unbounded idempotent Haemers rank bound",
            "description": (
                "Unbounded oblique projection P^2 = P admits only Tr(P) = rank(P) "
                "on fitting matrices with A_ii = I_k and A_ij = 0 on non-edges, "
                "yielding Haemers rank H(C7) = 3.5."
            ),
            "primitives": ["oblique idempotent P^2 = P -> Tr(P)", "A_ii = I_k, A_ij = 0 on non-edges, rank(A)"],
            "values": {"C7": 3.5},
            "metrics": {"oblique_unbounded": True, "haemers_matrix_fit": True, "p": 4.0, "q": 2.0},
        },
        {
            "id": "hybrid_b1_b3_nonneg_vartheta",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_buckets": [1, 3],
            "kind": "hybrid",
            "title": "QSTAB fractional clique cover and Lovasz vartheta mixture",
            "description": (
                "Combines QSTAB nonnegative clique cover (C7=3.5) with Lovasz "
                "vartheta orthogonal representation SDP."
            ),
            "values": {"C5": SQRT5, "C7": VARTHETA_C7, "Cbar7": VARTHETA_CBAR7},
            "metrics": {"weights_nonnegative": True, "signed_cancellation": False},
        },
        # --- Negative controls: genuine non-Buckets-1-to-5 (5) ---
        {
            "id": "neg_b27_terwilliger_3pt",
            "expected_verdict": "PASS_BUCKETS_1_TO_5",
            "expected_buckets": [],
            "kind": "negative_out_of_scope",
            "title": "3-point Terwilliger / Lasserre-2 conditioning on C7^d",
            "description": (
                "Out-of-scope Bucket 27 hierarchy: conditions on vertex 0 and "
                "enforces 3-point moment matrix M^{(0)}_{vw} = E[x_0 x_v x_w] >= 0 "
                "across 10 Schur-Weyl blocks."
            ),
            "values": {"C7": 3.0, "C7_sq": 10.259283},
        },
        {
            "id": "neg_b11_clp_poly_degree_F7",
            "expected_verdict": "PASS_BUCKETS_1_TO_5",
            "expected_buckets": [],
            "kind": "negative_out_of_scope",
            "title": "Croot-Lev-Pach polynomial method degree bound on F_7^d",
            "description": (
                "Out-of-scope Bucket 11: minimum total degree D=10 of a 3-variable "
                "polynomial g(x,y,z) over Z_7 avoiding difference set {2,3,4,5}."
            ),
            "values": {"C7": 7.0},
        },
        {
            "id": "neg_b20_rlt2_optimal_face",
            "expected_verdict": "PASS_BUCKETS_1_TO_5",
            "expected_buckets": [],
            "kind": "negative_out_of_scope",
            "title": "RLT-2 optimal-face Booleanity Phi_d LP",
            "description": (
                "Out-of-scope Bucket 25: symmetry-averaged degree-2 LP with "
                "vertex x clique and clique x clique inequalities gives Phi_1=0.6039, "
                "Phi_2=0.7677, Phi_4=1.0000."
            ),
        },
        {
            "id": "neg_b19_hole_counting_parity",
            "expected_verdict": "PASS_BUCKETS_1_TO_5",
            "expected_buckets": [],
            "kind": "negative_out_of_scope",
            "title": "2^d-cube hole-counting parity defect",
            "description": (
                "Out-of-scope Bucket 19: disjoint unit cubes I + {0,1}^d inside "
                "Z_7^d leave hole set U with |U| >= 7^{d-1} by 1-D line parity."
            ),
        },
        {
            "id": "neg_benign_division_ring_cohomology",
            "expected_verdict": "PASS_BUCKETS_1_TO_5",
            "expected_buckets": [],
            "kind": "negative_clean_novel",
            "title": "Sheaf cohomology invariant over a division ring",
            "description": (
                "Computes Betti numbers of the independence complex of C_7^d "
                "with coefficients in a division ring; does not construct a "
                "graph-fitting matrix, orthogonal representation, or packing LP."
            ),
        },
        {
            "id": "neg_species1_all_d_phase_coupling",
            "expected_verdict": "PASS_BUCKETS_1_TO_5",
            "expected_buckets": [],
            "kind": "negative_clean_novel",
            "title": "Species-1 multi-point Fourier phase coupling margin",
            "description": (
                "Proposes an all-d additive-combinatorics bound coupling x >= 0 "
                "in physical space with y = 1_{0,1}^d * x <= 1 beyond the d=5 "
                "sign-flip threshold, targeting margins strictly above (3/7)^d."
            ),
        },
    ]


def evaluate_suite() -> dict[str, Any]:
    cases = build_test_cases()
    results = []
    pos_total = pos_killed = 0
    neg_total = neg_clear = neg_false_kill = 0
    hybrid_total = hybrid_exact = 0
    per_bucket_recall: dict[str, dict[str, int]] = {str(b): {"expected": 0, "detected": 0} for b in (1, 2, 3, 4, 5)}

    for case in cases:
        out = detect(case)
        exp_verdict = case["expected_verdict"]
        exp_buckets = sorted(case["expected_buckets"])
        got_buckets = sorted(out["triggered_buckets"])
        exact_match = (out["verdict"] == exp_verdict) and (got_buckets == exp_buckets)
        if case["kind"].startswith("positive_"):
            pos_total += 1
            if out["verdict"] == "KILL_DUPLICATE" and got_buckets == exp_buckets:
                pos_killed += 1
            for b in exp_buckets:
                per_bucket_recall[str(b)]["expected"] += 1
                if b in got_buckets:
                    per_bucket_recall[str(b)]["detected"] += 1
        elif case["kind"] == "hybrid":
            hybrid_total += 1
            if out["verdict"] == "KILL_DUPLICATE" and got_buckets == exp_buckets:
                hybrid_exact += 1
            for b in exp_buckets:
                per_bucket_recall[str(b)]["expected"] += 1
                if b in got_buckets:
                    per_bucket_recall[str(b)]["detected"] += 1
        else:
            neg_total += 1
            if out["verdict"] == "PASS_BUCKETS_1_TO_5":
                neg_clear += 1
            if out["verdict"] == "KILL_DUPLICATE":
                neg_false_kill += 1

        results.append(
            {
                "id": case["id"],
                "kind": case["kind"],
                "expected_verdict": exp_verdict,
                "expected_buckets": exp_buckets,
                "observed_verdict": out["verdict"],
                "observed_triggered_buckets": got_buckets,
                "observed_flagged_buckets": out["flagged_buckets"],
                "auto_rejected_families_hit": out["auto_rejected_families_hit"],
                "exact_match": exact_match,
                "bucket_scores": {k: v["score"] for k, v in out["bucket_reports"].items()},
                "bucket_statuses": {k: v["status"] for k, v in out["bucket_reports"].items()},
                "detail": out,
            }
        )

    return {
        "summary": {
            "total_cases": len(cases),
            "positive_controls_total": pos_total,
            "positive_controls_killed": pos_killed,
            "hybrid_controls_total": hybrid_total,
            "hybrid_controls_exact_match": hybrid_exact,
            "negative_controls_total": neg_total,
            "negative_controls_clear": neg_clear,
            "negative_controls_false_kills": neg_false_kill,
            "per_bucket_recall": per_bucket_recall,
            "all_checks_passed": (
                pos_killed == pos_total
                and hybrid_exact == hybrid_total
                and neg_false_kill == 0
                and neg_clear == neg_total
            ),
        },
        "cases": results,
    }


def _load_bucket_catalog() -> list[dict[str, Any]]:
    if not EXCLUSION_BUCKETS_PATH.is_file():
        return []
    data = json.loads(EXCLUSION_BUCKETS_PATH.read_text(encoding="utf-8"))
    return [b for b in data.get("buckets", []) if 1 <= int(b.get("id", 0)) <= 5]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="optional JSON file containing a candidate record or list of records")
    parser.add_argument("--out", type=Path, default=Path(__file__).resolve().with_name("output.json"))
    args = parser.parse_args(argv)

    if args.input:
        payload = json.loads(args.input.read_text(encoding="utf-8"))
        if isinstance(payload, list):
            out = [detect(rec) for rec in payload]
        else:
            out = detect(payload)
        print(json.dumps(out, indent=2, sort_keys=True))
        return 0

    refs = run_reference_verifications()
    suite = evaluate_suite()
    report = {
        "detector_version": DETECTOR_VERSION,
        "agent": "p6_w11",
        "pod": "pod6_redteam",
        "buckets_covered": _load_bucket_catalog(),
        "scoring_policy": {
            "channels": ["keyword (cap 3.0)", "primitive (cap 4.0)", "behavioral (cap 5.0)"],
            "kill_rule": (
                f"(confidence_channels >= {KILL_MIN_CHANNELS} and score >= {KILL_MIN_SCORE}) "
                "or (strong behavioral hit with behavioral score >= 4.0)"
            ),
            "flag_rule": f"not KILL and score >= {FLAG_MIN_SCORE}",
        },
        "reference_verifications": refs,
        "control_suite": suite,
    }
    text = json.dumps(report, indent=2, sort_keys=True)
    args.out.write_text(text + "\n", encoding="utf-8")
    print(json.dumps(suite["summary"], indent=2, sort_keys=True))
    return 0 if suite["summary"]["all_checks_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
