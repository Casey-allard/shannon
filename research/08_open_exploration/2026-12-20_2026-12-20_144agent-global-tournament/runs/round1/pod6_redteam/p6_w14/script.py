#!/usr/bin/env python3
"""Deterministic duplicate/kill detector for Buckets 16-20 (Pod 6, p6_w14).

Buckets covered:
  16: Fractional / Non-Commutative Haemers H_f^F
  17: Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias
  18: Multi-Mode Bohr-Set Dichotomy
  19: 2^d-Cube Hole-Counting / Parity Defect
  20: l_infinity (max x_0) & Degree-2 / Shor Optimal-Face Booleanity

This script provides:
  1. A deterministic lexical + structural + anti-disguise classifier for
     submission.json / manifest.json / claim dicts (no ML, no randomness).
  2. Independent exact-arithmetic and dual-solver mathematical closure
     verifiers for all five buckets (16-20), plus quantitative claim killers.
  3. A positive-control, negative-control, anti-disguise, and determinism
     test suite verifying both recall (catching direct & disguised duplicates
     and false quantitative claims) and precision (not falsely killing claims
     outside Buckets 16-20 or genuinely breaking a closed assumption).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --scan-json <file>
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --check-claim <json-file>
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import re
import sys
import time
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]

# Exact algebraic constant s = 2*cos(pi/7), root of s^3 - s^2 - 2s + 1 = 0
S_COS = 2.0 * math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * S_COS / (2.0 + S_COS)
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
THETA_LOWER_LEAN = 3.258840066218353

STAGED_WITNESSES: list[dict[str, Any]] = [
    {
        "label": "d4_M108",
        "d": 4,
        "expected_M": 108,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json",
        "kind": "json",
    },
    {
        "label": "d5_M367",
        "d": 5,
        "expected_M": 367,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json",
        "kind": "json",
    },
    {
        "label": "d6_M1109",
        "d": 6,
        "expected_M": 1109,
        "path": "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
        "kind": "txt",
    },
    {
        "label": "d7_M3670",
        "d": 7,
        "expected_M": 3670,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "kind": "txt",
    },
    {
        "label": "d7_M3686",
        "d": 7,
        "expected_M": 3686,
        "path": "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "kind": "txt",
    },
]


# ---------------------------------------------------------------------------
# Part 1: Deterministic Lexical / Structural Duplicate & Kill Rules
# ---------------------------------------------------------------------------

def _normalize_text(text: str) -> str:
    """Deterministic Unicode/LaTeX/punctuation normalization for matching."""
    s = text.lower()
    replacements = {
        "ϑ": "vartheta",
        "θ": "theta",
        "φ": "phi",
        "χ": "chi",
        "γ": "gamma",
        "ε": "epsilon",
        "ρ": "rho",
        "ℓ": "l",
        "∞": "inf",
        "⊠": " boxtimes ",
        "⊗": " otimes ",
        "≤": "<=",
        "≥": ">=",
        "≠": "!=",
        "−": "-",
        "–": "-",
        "—": "-",
        "₀": "0",
        "₁": "1",
        "₂": "2",
        "₃": "3",
        "₄": "4",
        "₅": "5",
        "₆": "6",
        "₇": "7",
        "⁰": "^0",
        "¹": "^1",
        "²": "^2",
        "³": "^3",
        "⁴": "^4",
        "⁵": "^5",
        "⁶": "^6",
        "⁷": "^7",
        "overline": "bar",
        "\\mathcal{h}": "h",
        "\\mathrm{ii}_1": "ii1",
        "\\mathbb{f}": "f",
        "\\operatorname{minrk}": "minrk",
        "\\operatorname{tr}": "tr",
        "\\ell": "l",
        "\\infty": "inf",
        "\\vartheta": "vartheta",
        "\\theta": "theta",
        "\\gamma": "gamma",
        "\\chi": "chi",
        "\\phi": "phi",
        "\\rho": "rho",
        "\\begin": " ",
        "\\end": " ",
        "_": " ",
        "-": " ",
        "/": " ",
        "^": " ",
        "{": " ",
        "}": " ",
        "$": " ",
        "\\": " ",
    }
    for k, v in replacements.items():
        s = s.replace(k, v)
    s = re.sub(r"\s+", " ", s).strip()
    return s


@dataclass(frozen=True)
class BucketRule:
    bucket_id: int
    name: str
    auto_rejected_family: bool
    closed_assumption: str
    break_indicators: tuple[str, ...]
    # Groups of regex patterns: direct_patterns trigger high-confidence hit alone;
    # primitive_patterns require at least 2 distinct pattern hits (or 1 primitive +
    # context) to avoid false positives on unrelated mentions.
    direct_patterns: tuple[tuple[str, str], ...]
    primitive_patterns: tuple[tuple[str, str], ...]
    # Patterns that explicitly denote a genuinely *distinct* mechanism (used only
    # when paired with a concrete broken assumption statement, never as bypass).
    escape_note_patterns: tuple[str, ...]


BUCKET_RULES: tuple[BucketRule, ...] = (
    BucketRule(
        bucket_id=16,
        name="Fractional / Non-Commutative Haemers H_f^F",
        auto_rejected_family=True,
        closed_assumption=(
            "Submodular dimension function r with r(I)=|I| on independent sets, "
            "r(W_v)=R-1, and U_u <= W_v on non-edges (holds over every field, "
            "skew field / division ring, and II_1 von Neumann factor), locking "
            "H_f(C_7) >= 7/2 = 3.5 > vartheta(C_7)."
        ),
        break_indicators=(
            "non submodular",
            "breaks submodularity",
            "violates submodularity",
            "not submodular",
            "without submodularity",
            "non additive dimension",
            "not a haemer",
            "not haemers",
            "outside haemers",
            "beyond haemers",
        ),
        direct_patterns=(
            ("B16_DIRECT_HF", r"\bfractional\s+(?:nc\s+|non\s*commutative\s+)?haemers?\b"),
            ("B16_DIRECT_NC_HAEMERS", r"\bnon\s*commutative\s+haemers?\b"),
            ("B16_DIRECT_HFF", r"\bh\s*f\s*(?:f|fp|f2|f3|f7|r|c|q)\b"),
            ("B16_DIRECT_KBLOCK_HAEMERS", r"\bk\s*block\s+(?:haemers?|minrk|fitting)\b"),
            ("B16_DIRECT_MINRK_BLOWUP", r"\bminrk\b.*\bkbar\b|\bblowup\b.*\bminrk\b"),
            ("B16_DIRECT_SUBMOD_HAEMERS", r"\bsubmodular\s+(?:polymatroid|haemers?|dimension\s+rank)\b"),
            ("B16_DIRECT_II1_HAEMERS", r"\b(?:ii1|von\s+neumann\s+factor|murray\s+von\s+neumann)\b.*\b(?:haemers?|minrk|fitting\s+matrix|orthogonal\s+subspace|non\s+edge\s+zero)\b"),
            ("B16_DIRECT_DIVRING_FIT", r"\b(?:division\s+ring|skew\s+field|quaternion)\b.*\b(?:minrk|haemers?|fitting|zero\s+on\s+non\s*edges?)\b"),
            ("B16_DIRECT_BLOCK_FIT", r"\bblock\s+fitting\s+(?:matrix|rank)\b"),
            ("B16_DIRECT_A21", r"\ba21\.?1\b|\bcycle21\s+a21\b"),
        ),
        primitive_patterns=(
            ("B16_PRIM_SUBSPACE_FIT", r"\bsubspace\b.*\b(?:non\s*edge|orthogon|zero\s+block|fitting)\b"),
            ("B16_PRIM_POLYMATROID", r"\bpolymatroid\b"),
            ("B16_PRIM_SUBMODULAR", r"\bsubmodular\b"),
            ("B16_PRIM_MODULAR_ID", r"\bmodular\s+(?:identity|lattice|inequality)\b"),
            ("B16_PRIM_MINRK", r"\bminrk\b|\bmin\s*rank\b"),
            ("B16_PRIM_DIVISION_RING", r"\bdivision\s+ring\b|\bskew\s+field\b|\bnon\s*commutative\s+(?:field|ring|rank|dimension)\b"),
            ("B16_PRIM_II1", r"\bii1\b|\bvon\s+neumann\s+factor\b|\bmurray\s+von\s+neumann\b"),
            ("B16_PRIM_IDENTITY_BLOCK", r"\ba\s*i\s*=\s*i\b|\bi\s*k\b|\bdiagonal\s+blocks?\s+identity\b"),
        ),
        escape_note_patterns=(
            r"\bnon\s+haemers?\b",
            r"\bbreaks?\s+submodular",
            r"\bnot\s+submodular",
            r"\bwithout\s+submodular",
        ),
    ),
    BucketRule(
        bucket_id=17,
        name="Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias",
        auto_rejected_family=False,
        closed_assumption=(
            "Single-kernel K(e)=(I+eA_{C7})^{otimes d} L^{2q} Holder bound is "
            "blind to flat B_{>=1} spectra (<= flat-random baseline for all q in [1,inf]); "
            "codim-1 Bohr / single-hyperplane restriction loses at most a constant "
            "factor (>= 1/7 by pigeonhole, 1/vartheta for 1-coset, 2/vartheta for 3-coset), "
            "never exponential in d."
        ),
        break_indicators=(
            "multi kernel",
            "multiple kernels",
            "non factorized kernel",
            "codimension r",
            "codim r",
            "full rank bohr",
            "many modes simultaneously",
            "jointly across all",
            "flat spectrum inverse",
            "not single kernel",
            "beyond codim 1",
        ),
        direct_patterns=(
            ("B17_DIRECT_L2Q_HOLDER", r"\bsingle\s+kernel\b.*\b(?:holder|l\s*2q|lp|l\s*inf)\b"),
            ("B17_DIRECT_KE_HOLDER", r"\bk\s*\(\s*e\s*\)\b.*\bholder\b|\b(?:i\s*\+\s*e\s*a)\b.*\bholder\b"),
            ("B17_DIRECT_CODIM1_BOHR", r"\bcodim\s*(?:ension)?\s*1\b.*\b(?:bohr|vartheta|theta|hyperplane|coset)\b"),
            ("B17_DIRECT_SINGLE_HYPERPLANE", r"\bsingle\s+(?:hyperplane|character|mode|coset|coordinate)\b.*\b(?:bohr|vartheta|theta\s+bias|restriction|pigeonhole)\b"),
            ("B17_DIRECT_THETA_BIAS_1", r"\b(?:vartheta|theta)\s*bias\b.*\b(?:chi|single|codim\s*1|gamma)\b"),
            ("B17_DIRECT_EXP109_110", r"\bexp\s*(?:109|110)\b"),
        ),
        primitive_patterns=(
            ("B17_PRIM_HOLDER", r"\bholder\b"),
            ("B17_PRIM_L2Q", r"\bl\s*2q\b|\b2q\s+norm\b|\bl\s*p\b.*\bdual\s+exponent\b"),
            ("B17_PRIM_SINGLE_KERNEL", r"\bsingle\s+kernel\b|\bi\s*\+\s*e\s*a\b|\bmotzkin\s+straus\s+kernel\b"),
            ("B17_PRIM_HYPERPLANE", r"\bhyperplane\b|\bcodim\s*(?:ension)?\s*1\b|\b7\s+cosets?\b"),
            ("B17_PRIM_ONE_MODE", r"\bsingle\s+mode\b|\bsingle\s+character\b|\bone\s+coordinate\b|\bone\s+character\b"),
            ("B17_PRIM_BOHR_BIAS", r"\bbohr\b|\bvartheta\s+bias\b|\btheta\s+bias\b"),
        ),
        escape_note_patterns=(
            r"\bmulti\s+(?:mode|kernel|coordinate)\b",
            r"\bflat\s+spectrum\s+inverse\b",
            r"\bbeyond\s+codim\s*1\b",
        ),
    ),
    BucketRule(
        bucket_id=18,
        name="Multi-Mode Bohr-Set Dichotomy",
        auto_rejected_family=False,
        closed_assumption=(
            "Requires an explicit Inverse Theorem / quasi-random upper bound "
            "ruling out flat-spectrum independent sets of size (vartheta - epsilon)^d "
            "with small max_{chi!=0} |xhat(chi)|/M; also heavy b=1 mass decays "
            "with d (63.7% -> 24.2%) and universal full rank d/d is false (d=5 M=343 rank 2/5)."
        ),
        break_indicators=(
            "inverse theorem proved",
            "explicit inverse theorem",
            "quasi random upper bound",
            "rules out flat spectrum",
            "ruling out flat spectrum",
            "flat spectrum obstruction",
            "upper bound on flat",
            "no flat spectrum",
            "excludes flat",
            "kills flat spectrum",
        ),
        direct_patterns=(
            ("B18_DIRECT_BOHR_DICHOTOMY", r"\bbohr\s*(?:set)?\s*dichotomy\b"),
            ("B18_DIRECT_MULTIMODE_BOHR", r"\bmulti\s*mode\s+bohr\b|\bfull\s+rank\s+bohr\b|\br\s*=\s*2\s+bohr\b"),
            ("B18_DIRECT_HEAVY_MODE_DICHO", r"\bheavy\s+mode\b.*\bdichotomy\b|\bstructured\s+(?:vs|versus)\s+(?:flat|quasi\s*random)\b.*\bbohr\b"),
            ("B18_DIRECT_B1_CONC", r"\bb\s*=\s*1\b.*\b(?:dominat|heavy\s+mode|full\s+rank|concentrat)\b"),
            ("B18_DIRECT_EXP111_113", r"\bexp\s*(?:111|112|113)\b"),
        ),
        primitive_patterns=(
            ("B18_PRIM_BOHR", r"\bbohr\b"),
            ("B18_PRIM_DICHOTOMY", r"\bdichotomy\b|\bstructure\s+vs\s+randomness\b|\bstructured\s+versus\s+pseudorandom\b"),
            ("B18_PRIM_FLAT", r"\bflat\s+spectrum\b|\bquasi\s*random\b|\bmax\s*\|?\s*x\s*hat\s*\|?\b"),
            ("B18_PRIM_HEAVY_MODE", r"\bheavy\s+modes?\b|\blarge\s+fourier\s+coeff"),
            ("B18_PRIM_FULL_RANK", r"\bfull\s+rank\b|\brank\s+d\s*d\b"),
            ("B18_PRIM_B1_SHELL", r"\bb\s*=\s*1\b|\bhamming\s+shell\b"),
        ),
        escape_note_patterns=(
            r"\binverse\s+theorem\s+(?:proved|established|certified|new)\b",
            r"\bquasi\s*random\s+upper\s+bound\b",
            r"\brul(?:es|ing)\s+out\s+flat\s+spectrum\b",
        ),
    ),
    BucketRule(
        bucket_id=19,
        name="2^d-Cube Hole-Counting / Parity Defect",
        auto_rejected_family=False,
        closed_assumption=(
            "Disjoint 2^d-cube packing I + {0,1}^d leaves hole set U with "
            "|U| = 7^d - 2^d |I|. Covered fraction (2*vartheta/7)^d = (0.947905)^d -> 0, "
            "and 1-D line-parity defect |U| >= c*7^{d-1} (or any o(7^d) defect) "
            "yields only asymptotic rate 7/2 = 3.5 > vartheta(C_7)."
        ),
        break_indicators=(
            "omega 7 d",
            "positive fraction of holes",
            "constant fraction hole",
            "c 7 d holes",
            "exponentially larger defect",
            "beyond 2 d cube",
            "not cube packing",
            "beats 3 5",
            "strictly smaller than 3 317",
        ),
        direct_patterns=(
            ("B19_DIRECT_CUBE_HOLE", r"\b2\s*\^?\s*d\s*(?:cube|box|orthant)\b.*\b(?:hole|defect|uncovered|parity|packing)\b"),
            ("B19_DIRECT_DYADIC_HOLE", r"\b(?:dyadic|binary|unit)\s+(?:cube|box|orthant)\b.*\b(?:hole|defect|uncovered|packing)\b"),
            ("B19_DIRECT_LINE_PARITY", r"\b1\s*d\s+line\s+parity\b|\bline\s+parity\s+defect\b"),
            ("B19_DIRECT_HOLE_COUNT", r"\bhole\s+counting\b|\bparity\s+defect\b|\bmergen\s+gap\b.*\bclassical\b"),
            ("B19_DIRECT_7D_MINUS_2D", r"\b7\s*\^?\s*d\s*-\s*2\s*\^?\s*d\b"),
            ("B19_DIRECT_EXP116", r"\bexp\s*116\b"),
        ),
        primitive_patterns=(
            ("B19_PRIM_CUBE_SHIFT", r"\bi\s*\+\s*0\s*1\s*\^?\s*d\b|\b2\s*\^?\s*d\s*(?:cube|box|orthant|packing|tile|tiling)\b"),
            ("B19_PRIM_HOLES", r"\bholes?\b|\buncovered\b|\bdefect\b"),
            ("B19_PRIM_PARITY", r"\bparity\b|\bline\s+length\s+7\b|\b7\s*d\s*-\s*1\b"),
            ("B19_PRIM_DISJOINT", r"\bdisjoint\s+(?:cubes?|boxes?|orthants?|translates?)\b"),
        ),
        escape_note_patterns=(
            r"\b(?:positive|constant)\s+fraction\s+of\s+(?:the\s+)?(?:space|holes|7\s*\^?\s*d)\b",
            r"\bomega\s*\(\s*7\s*\^?\s*d\s*\)\b",
        ),
    ),
    BucketRule(
        bucket_id=20,
        name="l_infinity (max x_0) & Degree-2 / Shor Optimal-Face Booleanity",
        auto_rejected_family=True,
        closed_assumption=(
            "l_inf (max x_0) on P_d(vartheta) hits 0.6039 (d=1) -> 0.7888 (d=2) -> "
            "1.0000 (d=3); TH(C7^2) max x_0 hits 1.0000 at rho=3.26; degree-2 Shor "
            "lifting maps sum x_v^2 -> Tr(Y) = sum x_v (ratio identically 1.000), "
            "and no diag U E PSD kernel can certify Phi_d < 1. Requires >= degree-4 "
            "(Lasserre-2 / 3-point) or a genuinely non-degree-2 / non-SDP bound."
        ),
        break_indicators=(
            "degree 4",
            "deg 4",
            "degree 3",
            "deg 3",
            "3 point",
            "three point",
            "lasserre 2",
            "non sdp",
            "non degree 2",
            "breaks degree 2",
            "not shor",
            "not l inf",
            "beyond shor",
        ),
        direct_patterns=(
            ("B20_DIRECT_LINF_PD", r"\bl\s*inf(?:inity)?\b.*\b(?:p\s*d|max\s*x\s*0|booleanity|optimal\s+face|phi\s*d)\b"),
            ("B20_DIRECT_MAX_X0", r"\bmax\s*x\s*0\b.*\b(?:p\s*d|booleanity|theta|vartheta|th|c7)\b"),
            ("B20_DIRECT_SHOR_BOOL", r"\bshor\b.*\b(?:booleanity|phi\s*d|optimal\s+face|lifting|trace|tr\s*\(?\s*y\s*\)?)\b"),
            ("B20_DIRECT_DEG2_BOOL", r"\b(?:deg|degree)\s*2\b.*\b(?:booleanity|phi\s*d|optimal\s+face|psd\s+kernel|diag\s*u\s*e)\b"),
            ("B20_DIRECT_DIAG_U_E", r"\bdiag\s*(?:u|cup|union)\s*e\b.*\bpsd\b"),
            ("B20_DIRECT_EXP117", r"\bexp\s*117\b"),
        ),
        primitive_patterns=(
            ("B20_PRIM_LINF", r"\bl\s*inf(?:inity)?\b|\bpointwise\s+bound\b|\bmax\s*x\s*0\b|\bmax\s+entry\b"),
            ("B20_PRIM_SHOR", r"\bshor\b|\bdegree\s*2\s+(?:sdp|lift|moment|relaxation)\b|\bdeg\s*2\s+(?:sdp|lift|moment)\b"),
            ("B20_PRIM_TR_Y", r"\btr\s*\(?\s*y\s*\)?\s*=\s*sum\s*x\b|\by\s*ii\s*=\s*x\s*i\b|\bx\s*t\s*a\s*x\s*<=\s*sum\s*x\b"),
            ("B20_PRIM_BOOL", r"\bbooleanity\b|\boptimal\s+face\b|\bphi\s*d\b"),
            ("B20_PRIM_PD", r"\bp\s*d\s*\(?\s*(?:theta|vartheta|rho)\s*\)?\b"),
        ),
        escape_note_patterns=(
            r"\b(?:deg|degree)\s*(?:3|4|>=?\s*3|>=?\s*4)\b",
            r"\b3\s+point\b|\bthree\s+point\b",
            r"\bnon\s+sdp\b|\bnon\s+degree\s*2\b",
        ),
    ),
)

# Guardrail: phrases that indicate another auto-rejected family outside 16-20
# (just reported as advisory context; primary scope is Buckets 16-20).
OUT_OF_SCOPE_BUCKET_HINTS: dict[int, str] = {
    25: r"\brlt\s*2\b|\bcomplete\s+degree\s*2\s+rlt\b",
    27: r"\bterwilliger\b|\bfixed\s+level\s+lasserre\b",
}


def _extract_payload_text(payload: dict[str, Any]) -> tuple[str, str, list[int], str]:
    """Extract (full_text, claim_text, declared_buckets, declared_break_reason)."""
    claim_parts = [
        str(payload.get("claim", "")),
        str(payload.get("definitions", "")),
        str(payload.get("metric_name", "")),
        str(payload.get("title", "")),
        str(payload.get("method", "")),
        str(payload.get("mechanism", "")),
        str(payload.get("falsifier", "")),
        str(payload.get("notes", "")),
    ]
    claim_text = " ".join(p for p in claim_parts if p)

    # Read closed_bucket_check (submission schema) or novelty (manifest schema)
    cbc = payload.get("closed_bucket_check")
    nov = payload.get("novelty")
    declared_buckets: list[int] = []
    declared_reason = ""
    if isinstance(cbc, dict):
        raw_b = cbc.get("closest_buckets", [])
        if isinstance(raw_b, list):
            for x in raw_b:
                if isinstance(x, int) and not isinstance(x, bool):
                    declared_buckets.append(x)
        declared_reason = str(cbc.get("why_not_closed", ""))
    elif isinstance(nov, dict):
        raw_b = nov.get("closest_buckets", [])
        if isinstance(raw_b, list):
            for x in raw_b:
                if isinstance(x, int) and not isinstance(x, bool):
                    declared_buckets.append(x)
        declared_reason = str(nov.get("why_not_any_closed_bucket", ""))

    # Also include prior_art_queries if present
    queries = ""
    if isinstance(nov, dict) and isinstance(nov.get("prior_art_queries"), list):
        queries = " ".join(str(q) for q in nov["prior_art_queries"])

    full_text = f"{claim_text} {queries}"
    return _normalize_text(full_text), _normalize_text(claim_text), sorted(set(declared_buckets)), _normalize_text(declared_reason)


def classify_submission(payload: dict[str, Any]) -> dict[str, Any]:
    """Deterministically classify a submission/manifest against Buckets 16-20."""
    full_norm, _claim_norm, declared_buckets, declared_reason = _extract_payload_text(payload)
    matched_buckets: list[dict[str, Any]] = []
    auto_kill_ids: list[int] = []
    blocked_ids: list[int] = []
    audit_ids: list[int] = []

    for rule in BUCKET_RULES:
        direct_hits = [rid for rid, pat in rule.direct_patterns if re.search(pat, full_norm)]
        prim_hits = [rid for rid, pat in rule.primitive_patterns if re.search(pat, full_norm)]
        triggered = bool(direct_hits) or (len(prim_hits) >= 2)
        if not triggered:
            continue

        # Check explicit acknowledgment & broken-assumption claim
        declared_match = rule.bucket_id in declared_buckets
        has_break_phrase = any(bp in declared_reason for bp in rule.break_indicators)
        has_escape_in_claim = any(re.search(pat, declared_reason) for pat in rule.escape_note_patterns)
        claims_exact_kill = ("killed as duplicate" in declared_reason) or ("duplicate of bucket" in declared_reason)
        substantive_reason = len(declared_reason) >= 25 and not claims_exact_kill

        # Special rule for Bucket 18: mentioning "inverse theorem" in the *claim*
        # only passes to audit if the claim itself asserts a proved/explicit inverse
        # theorem rather than merely "assuming" or "missing" one.
        b18_inverse_missing = (
            rule.bucket_id == 18
            and (
                "without an inverse theorem" in full_norm
                or "no inverse theorem" in full_norm
                or "missing inverse theorem" in full_norm
                or "no quasi random upper bound" in full_norm
            )
        )

        # Determine bucket-specific verdict
        if claims_exact_kill:
            verdict = "auto_kill_duplicate"
            reason = f"Submission explicitly confirmed duplicate of Bucket {rule.bucket_id}."
            auto_kill_ids.append(rule.bucket_id)
        elif b18_inverse_missing:
            verdict = "auto_kill_duplicate"
            reason = "Bucket 18 kill: explicitly lacks inverse theorem ruling out flat-spectrum independent sets."
            auto_kill_ids.append(rule.bucket_id)
        elif not declared_match or not substantive_reason:
            verdict = "blocked_missing_assumption_break"
            missing = []
            if not declared_match:
                missing.append(f"closest_buckets omits {rule.bucket_id}")
            if not substantive_reason:
                missing.append("why_not_closed lacks concrete broken assumption (>=25 chars)")
            reason = f"Matches Bucket {rule.bucket_id} without valid assumption-break declaration ({'; '.join(missing)})."
            blocked_ids.append(rule.bucket_id)
        elif (has_break_phrase or has_escape_in_claim) and not (
            rule.bucket_id == 16 and "haemers" in full_norm and "submodular" in full_norm and "non submodular" not in declared_reason and "breaks submodular" not in declared_reason
        ):
            verdict = "requires_mathematical_audit"
            reason = (
                f"Names Bucket {rule.bucket_id} and states a concrete broken assumption; "
                "must still pass independent proof/verifier audit."
            )
            audit_ids.append(rule.bucket_id)
        else:
            verdict = "auto_kill_duplicate"
            reason = (
                f"Matches closed Bucket {rule.bucket_id} ({rule.name}) without breaking "
                f"the closed assumption: {rule.closed_assumption}"
            )
            auto_kill_ids.append(rule.bucket_id)

        matched_buckets.append(
            {
                "bucket_id": rule.bucket_id,
                "bucket_name": rule.name,
                "auto_rejected_family": rule.auto_rejected_family,
                "verdict": verdict,
                "direct_hits": direct_hits,
                "primitive_hits": prim_hits,
                "declared_in_closest_buckets": declared_match,
                "has_break_indicator": has_break_phrase or has_escape_in_claim,
                "reason": reason,
            }
        )

    out_of_scope_hints = [
        bid for bid, pat in OUT_OF_SCOPE_BUCKET_HINTS.items() if re.search(pat, full_norm)
    ]

    if auto_kill_ids:
        overall = "auto_kill_duplicate"
    elif blocked_ids:
        overall = "blocked_missing_assumption_break"
    elif audit_ids:
        overall = "requires_mathematical_audit"
    else:
        overall = "clear_of_buckets_16_20"

    return {
        "overall_verdict": overall,
        "matched_bucket_ids": [m["bucket_id"] for m in matched_buckets],
        "auto_kill_bucket_ids": auto_kill_ids,
        "blocked_bucket_ids": blocked_ids,
        "audit_bucket_ids": audit_ids,
        "out_of_scope_bucket_hints": out_of_scope_hints,
        "declared_closest_buckets": declared_buckets,
        "matches": matched_buckets,
    }


# ---------------------------------------------------------------------------
# Part 2: Exact Mathematical Closure Verifiers (Buckets 16-20)
# ---------------------------------------------------------------------------

def _rank_mod_p(mat: list[list[int]], p: int) -> int:
    """Exact Gaussian elimination rank over F_p (pure Python integer arithmetic)."""
    m = len(mat)
    n = len(mat[0]) if m else 0
    a = [[x % p for x in row] for row in mat]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        inv = pow(a[r][c], p - 2, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(m):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [(a[i][j] - f * a[r][j]) % p for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def _rank_fraction(mat: list[list[int]]) -> int:
    """Exact Gaussian elimination rank over Q using fractions.Fraction."""
    m = len(mat)
    n = len(mat[0]) if m else 0
    a = [[Fraction(x) for x in row] for row in mat]
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if a[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        pv = a[r][c]
        a[r] = [x / pv for x in a[r]]
        for i in range(m):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [a[i][j] - f * a[r][j] for j in range(n)]
        r += 1
        if r == m:
            break
    return r


def _submodular_haemers_lp(n: int, edges: list[tuple[int, int]]) -> dict[str, Any]:
    """Exact 2*2^n+1 variable submodular polymatroid LP for H_f(G)."""
    N = 1 << n
    nvars = 2 * N + 1
    c = np.zeros(nvars)
    c[2 * N] = 1.0

    rows_ub: list[np.ndarray] = []
    b_ub: list[float] = []
    rows_eq: list[np.ndarray] = []
    b_eq: list[float] = []

    def add_eq(d: dict[int, float], rhs: float) -> None:
        row = np.zeros(nvars)
        for k, v in d.items():
            row[k] += v
        rows_eq.append(row)
        b_eq.append(rhs)

    def add_le(d: dict[int, float], rhs: float) -> None:
        row = np.zeros(nvars)
        for k, v in d.items():
            row[k] += v
        rows_ub.append(row)
        b_ub.append(rhs)

    add_eq({0: 1.0}, 0.0)
    add_eq({N: 1.0}, 0.0)
    for v in range(n):
        add_eq({1 << v: 1.0}, 1.0)
        add_eq({N + (1 << v): 1.0, 2 * N: -1.0}, -1.0)
    add_le({N - 1: 1.0, 2 * N: -1.0}, 0.0)
    add_le({N + N - 1: 1.0, 2 * N: -1.0}, 0.0)

    for offset in (0, N):
        for S in range(N):
            for i in range(n):
                if (S >> i) & 1:
                    continue
                Si = S | (1 << i)
                add_le({offset + S: 1.0, offset + Si: -1.0}, 0.0)
                for j in range(i + 1, n):
                    if (S >> j) & 1:
                        continue
                    Sj = S | (1 << j)
                    Sij = Si | (1 << j)
                    add_le(
                        {
                            offset + Sij: 1.0,
                            offset + S: 1.0,
                            offset + Si: -1.0,
                            offset + Sj: -1.0,
                        },
                        0.0,
                    )

    adj = [[False] * n for _ in range(n)]
    for u, v in edges:
        adj[u][v] = adj[v][u] = True

    def is_indep(mask: int) -> bool:
        vs = [i for i in range(n) if (mask >> i) & 1]
        for i in range(len(vs)):
            for j in range(i + 1, len(vs)):
                if adj[vs[i]][vs[j]]:
                    return False
        return True

    for S in range(1, N):
        if is_indep(S):
            add_eq({S: 1.0}, float(S.bit_count()))

    non_nb = [0] * n
    for v in range(n):
        m = 0
        for u in range(n):
            if u != v and not adj[u][v]:
                m |= 1 << u
        non_nb[v] = m

    for T in range(1, N):
        union_nn = 0
        for v in range(n):
            if (T >> v) & 1:
                union_nn |= non_nb[v]
        if union_nn:
            add_le({union_nn: 1.0, N + T: -1.0}, 0.0)
    for a in range(n):
        for b in range(a + 1, n):
            cap_nn = non_nb[a] & non_nb[b]
            if cap_nn:
                add_le({cap_nn: 1.0, N + ((1 << a) | (1 << b)): 1.0, 2 * N: -2.0}, -2.0)

    res = linprog(
        c,
        A_ub=np.array(rows_ub),
        b_ub=np.array(b_ub),
        A_eq=np.array(rows_eq),
        b_eq=np.array(b_eq),
        bounds=(0.0, float(n)),
        method="highs",
    )
    if not res.success:
        raise RuntimeError(f"Submodular LP failed: {res.message}")
    return {
        "optimum": float(res.fun),
        "n_vars": nvars,
        "n_eq": len(rows_eq),
        "n_ub": len(rows_ub),
    }


def verify_bucket16() -> dict[str, Any]:
    """Exact verification of Fractional / Non-Commutative Haemers H_f^F."""
    # 1. Exact 4-line modular-identity lower bound proof for C_{2m+1}, m=2,3,4
    proof_checks: dict[str, Any] = {}
    for m in (2, 3, 4):
        n = 2 * m + 1
        a, b = 2 * m - 1, 2 * m
        J = list(range(1, 2 * m - 2, 2))  # {1, 3, ..., 2m-3}
        I = list(range(0, 2 * m - 1, 2))  # {0, 2, ..., 2m-2}

        def is_edge(u: int, v: int) -> bool:
            return u != v and min((u - v) % n, (v - u) % n) == 1

        j_indep = all(not is_edge(x, y) for x in J for y in J if x < y)
        j_nonadj_ab = all(x not in (a, b) and not is_edge(x, a) and not is_edge(x, b) for x in J)
        i_indep = all(not is_edge(x, y) for x in I for y in I if x < y)
        i_nonadj_one = all(
            (y != a and not is_edge(y, a)) or (y != b and not is_edge(y, b)) for y in I
        )
        lb = Fraction(len(J) + len(I) + 2, 2)
        assert j_indep and j_nonadj_ab and i_indep and i_nonadj_one
        assert lb == Fraction(n, 2)

        # 2. Exact k=2 block-fitting realization M = B B^T over Q and F_2
        # Cliques: {(v, 0), ((v+1)%n, 1)} for v=0..n-1
        B = [[0] * n for _ in range(2 * n)]
        for v in range(n):
            B[2 * v + 0][v] = 1
            B[2 * ((v + 1) % n) + 1][v] = 1
        M = [[sum(B[r][t] * B[c][t] for t in range(n)) for c in range(2 * n)] for r in range(2 * n)]
        diag_ok = all(
            M[2 * v + p][2 * v + q] == (1 if p == q else 0)
            for v in range(n)
            for p in (0, 1)
            for q in (0, 1)
        )
        nonedge_ok = all(
            M[2 * u + p][2 * v + q] == 0
            for u in range(n)
            for v in range(n)
            if u != v and not is_edge(u, v)
            for p in (0, 1)
            for q in (0, 1)
        )
        assert diag_ok and nonedge_ok
        rk_q = _rank_fraction(M)
        rk_f2 = _rank_mod_p(M, 2)
        assert rk_q == n and rk_f2 == n

        proof_checks[f"C{n}"] = {
            "J": J,
            "I": I,
            "submodular_lb_exact": str(lb),
            "submodular_lb_float": float(lb),
            "k2_diag_identity": diag_ok,
            "k2_nonedge_zero": nonedge_ok,
            "k2_rank_Q": rk_q,
            "k2_rank_F2": rk_f2,
            "k2_ub_exact": str(Fraction(rk_q, 2)),
        }

    # 3. Exact 2*2^n+1 submodular polymatroid LP for C5, C7, Cbar7
    c5_e = [(i, (i + 1) % 5) for i in range(5)]
    c7_e = [(i, (i + 1) % 7) for i in range(7)]
    c7bar_e = [(i, j) for i in range(7) for j in range(i + 1, 7) if min(j - i, 7 - (j - i)) > 1]
    lp_c5 = _submodular_haemers_lp(5, c5_e)
    lp_c7 = _submodular_haemers_lp(7, c7_e)
    lp_c7bar = _submodular_haemers_lp(7, c7bar_e)

    # 4. Verify C7_sq >= 10.5 via Theorem A21.2 (explicit independent sets)
    def to_coord(idx: int) -> tuple[int, int]:
        return (idx // 7, idx % 7)

    def adj_c7sq(u: int, v: int) -> bool:
        if u == v:
            return False
        au, bu = to_coord(u)
        av, bv = to_coord(v)
        return min((au - av) % 7, (av - au) % 7) <= 1 and min((bu - bv) % 7, (bv - bu) % 7) <= 1

    s_cap = [3, 12, 14, 16, 25, 29, 34, 38, 47]
    s_cup = [2, 6, 11, 14, 16, 26, 29, 31, 41, 46]
    assert all(not adj_c7sq(x, y) for x in s_cap for y in s_cap if x < y)
    assert all(not adj_c7sq(x, 0) and not adj_c7sq(x, 1) and x not in (0, 1) for x in s_cap)
    assert all(not adj_c7sq(x, y) for x in s_cup for y in s_cup if x < y)
    assert all(x not in (0, 1) and (not adj_c7sq(x, 0) or not adj_c7sq(x, 1)) for x in s_cup)
    c7sq_lb = Fraction(2 + len(s_cap) + len(s_cup), 2)
    assert c7sq_lb == Fraction(21, 2)

    return {
        "status": "proved (written proof) + computer-assisted (exact arithmetic)",
        "exact_4line_and_k2_realizations": proof_checks,
        "submodular_polymatroid_lp": {
            "C5": lp_c5,
            "C7": lp_c7,
            "Cbar7": lp_c7bar,
        },
        "C7_sq_thm_A21_2_lb_exact": str(c7sq_lb),
        "C7_sq_thm_A21_2_lb_float": float(c7sq_lb),
        "kills_below_vartheta_C7": lp_c7["optimum"] >= 3.5 - 1e-12 and 3.5 > VARTHETA_C7,
        "margin_above_vartheta_C7": 3.5 - VARTHETA_C7,
    }


def _bohr_theta_bias_sdp(d: int, gamma: float, mode: str) -> dict[str, float]:
    n = 7 ** d
    verts = list(itertools.product(range(7), repeat=d))
    X = cp.Variable((n, n), symmetric=True)
    x = cp.diag(X)
    M = cp.bmat(
        [
            [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
            [cp.reshape(x, (n, 1), order="C"), X],
        ]
    )
    cons: list[Any] = [M >> 0]
    for i in range(n):
        for j in range(i + 1, n):
            if all(min((verts[i][k] - verts[j][k]) % 7, (verts[j][k] - verts[i][k]) % 7) <= 1 for k in range(d)):
                cons.append(X[i, j] == 0)
    if mode == "1coset":
        vec = np.array([1.0 if v[0] == 0 else 0.0 for v in verts])
    elif mode == "3coset":
        vec = np.array([1.0 if v[0] in (0, 1, 2) else 0.0 for v in verts])
    elif mode == "fourier_e1":
        vec = np.array([math.cos(2.0 * math.pi * v[0] / 7.0) for v in verts])
    else:
        raise ValueError(f"Unknown mode: {mode}")
    cons.append(vec @ x >= gamma * cp.sum(x))
    prob = cp.Problem(cp.Maximize(cp.sum(x)), cons)
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"SDP failed ({mode}, d={d}, gamma={gamma}): {prob.status}")
    val = float(prob.value)
    return {"value": val, "ratio_to_vartheta_d": val / (VARTHETA_C7 ** d)}


def verify_bucket17() -> dict[str, Any]:
    """Exact verification of Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias."""
    holder_results: dict[str, Any] = {}
    all_le_flat = True
    for d in (1, 2, 3):
        lam_1d = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
        lam = lam_1d.copy()
        for _ in range(d - 1):
            lam = np.multiply.outer(lam, lam_1d).ravel()
        N = 7 ** d
        M = VARTHETA_C7 ** d
        neg_req = lam[0] * (M ** 2) / N - M
        w_neg = -lam[lam < -1e-15]
        n_neg = int(w_neg.size)
        flat_var = M * (1.0 - M / N)
        per_q: dict[str, Any] = {}
        for q in (1.0, 2.0, 4.0, float("inf")):
            if math.isinf(q):
                lb = float(neg_req / w_neg.max())
                flat = float(n_neg * flat_var)
                q_key = "inf"
            elif q == 1.0:
                lb = float(neg_req / w_neg.sum())
                flat = float(flat_var)
                q_key = "1"
            else:
                qp = q / (q - 1.0)
                wq = float(np.sum(w_neg ** q) ** (1.0 / q))
                lb = float(neg_req / wq)
                flat = float((n_neg ** (1.0 / qp)) * flat_var)
                q_key = str(int(q))
            ratio = lb / flat
            if ratio > 1.0 + 1e-9:
                all_le_flat = False
            per_q[q_key] = {"holder_lb": lb, "flat_baseline": flat, "ratio": ratio}
        holder_results[f"d={d}"] = {"n_neg_modes": n_neg, "neg_req": float(neg_req), "q_values": per_q}

    bohr_sdp: dict[str, Any] = {}
    for mode, gammas in (
        ("1coset", (0.68, 1.00)),
        ("3coset", (0.68, 1.00)),
        ("fourier_e1", (0.50, 0.68)),
    ):
        bohr_sdp[mode] = {}
        for gamma in gammas:
            r1 = _bohr_theta_bias_sdp(1, gamma, mode)
            r2 = _bohr_theta_bias_sdp(2, gamma, mode)
            drift = abs(r2["ratio_to_vartheta_d"] - r1["ratio_to_vartheta_d"])
            assert drift < 1e-6, f"Unexpected d-dependence for {mode} gamma={gamma}: {drift}"
            bohr_sdp[mode][f"gamma={gamma:.2f}"] = {
                "d=1": r1,
                "d=2": r2,
                "abs_ratio_drift_d1_to_d2": drift,
            }

    return {
        "status": "proved (written proof for pigeonhole >=1/7 and d-invariant product) + numerical (CLARABEL SDP)",
        "single_kernel_e1_holder": holder_results,
        "all_holder_ratios_le_flat_baseline": all_le_flat,
        "codim1_pigeonhole_constant_lb": str(Fraction(1, 7)),
        "codim1_1coset_exact_factor_all_d": 1.0 / VARTHETA_C7,
        "codim1_3coset_exact_factor_all_d": 2.0 / VARTHETA_C7,
        "bohr_bias_sdp_d1_d2": bohr_sdp,
    }


def _load_witness(spec: dict[str, Any]) -> tuple[np.ndarray, str]:
    path = REPO_ROOT / spec["path"]
    raw_bytes = path.read_bytes()
    sha = hashlib.sha256(raw_bytes).hexdigest()
    if spec["kind"] == "json":
        obj = json.loads(raw_bytes.decode("utf-8"))
        verts = np.array(obj["vertices"], dtype=np.int64)
    else:
        rows = []
        for line in raw_bytes.decode("utf-8").splitlines():
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append([int(x) for x in line.split()])
        verts = np.array(rows, dtype=np.int64)
    assert verts.shape == (spec["expected_M"], spec["d"]), (
        f"{spec['label']}: expected {(spec['expected_M'], spec['d'])}, got {verts.shape}"
    )
    return verts, sha


def _count_conflicts_exact(verts: np.ndarray) -> int:
    """Exact integer zero-conflict check on C_7^{boxtimes d}."""
    M, d = verts.shape
    grid = np.zeros((7,) * d, dtype=np.uint8)
    idx = tuple(verts[:, j] for j in range(d))
    grid[idx] = 1
    assert int(grid.sum()) == M, "Duplicate vertices detected"
    offsets = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    # Remove the zero offset
    offsets = offsets[np.any(offsets != 0, axis=1)]
    # Check in modest batches to keep memory tiny
    conflicts = 0
    batch = 256
    for start in range(0, M, batch):
        sub = verts[start : start + batch]  # (B, d)
        nb = (sub[:, None, :] + offsets[None, :, :]) % 7  # (B, 3^d-1, d)
        nb_idx = tuple(nb[:, :, j] for j in range(d))
        conflicts += int(grid[nb_idx].sum())
    return conflicts // 2


def _f7_rank(rows: np.ndarray) -> int:
    """Exact rank over F_7."""
    if rows.size == 0:
        return 0
    return _rank_mod_p(rows.tolist(), 7)


def verify_bucket18() -> dict[str, Any]:
    """Verify staged record-code FFT structure + explicit d=5 M=343 rank-2/5 subspace."""
    records: list[dict[str, Any]] = []
    for spec in STAGED_WITNESSES:
        verts, sha = _load_witness(spec)
        d = spec["d"]
        M = int(verts.shape[0])
        conflicts = _count_conflicts_exact(verts)
        assert conflicts == 0, f"{spec['label']} has {conflicts} conflicts"

        arr = np.zeros((7,) * d, dtype=np.float64)
        arr[tuple(verts[:, j] for j in range(d))] = 1.0
        F = np.fft.fftn(arr)
        P = np.abs(F) ** 2
        P_nondc = P.copy()
        P_nondc[(0,) * d] = 0.0
        non_dc_mass = float(P_nondc.sum())
        max_mag_ratio = float(np.sqrt(P_nondc.max()) / M)

        coords = np.indices((7,) * d, dtype=np.int8)
        b_wt = np.sum((coords == 3) | (coords == 4), axis=0)
        b1_share = float(P_nondc[b_wt == 1].sum() / non_dc_mass)
        b123_share = float(P_nondc[(b_wt >= 1) & (b_wt <= 3)].sum() / non_dc_mass)

        best_slab = 0.0
        for c_idx in range(d):
            axes = tuple(j for j in range(d) if j != c_idx)
            cp_arr = P_nondc.sum(axis=axes)
            for a in range(7):
                s = float((cp_arr[a] + cp_arr[(a + 1) % 7] + cp_arr[(a + 2) % 7]) / non_dc_mass)
                if s > best_slab:
                    best_slab = s

        # Heavy b=1 modes: |xhat(chi)| / M >= 0.25 (canonical threshold check)
        heavy_mask = (b_wt == 1) & (np.abs(F) / M >= 0.25)
        heavy_coords = np.argwhere(heavy_mask)
        heavy_rank = _f7_rank(heavy_coords)

        records.append(
            {
                "label": spec["label"],
                "d": d,
                "M": M,
                "sha256_prefix": sha[:16],
                "exact_conflicts": conflicts,
                "b1_non_dc_share": b1_share,
                "b1_to_3_non_dc_share": b123_share,
                "max_single_coord_3coset_slab_share": best_slab,
                "max_non_dc_xhat_over_M": max_mag_ratio,
                "heavy_b1_count_thr_0.25": int(heavy_coords.shape[0]),
                "heavy_b1_f7_rank": heavy_rank,
            }
        )

    # Self-contained explicit d=5, k=3 (M=343) linear-subspace counterexample
    G = np.array(
        [
            [1, 0, 0, 1, 2],
            [0, 1, 0, 1, 4],
            [0, 0, 1, 3, 1],
        ],
        dtype=np.int64,
    )
    coeffs = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    sub_verts = (coeffs @ G) % 7
    sub_conflicts = _count_conflicts_exact(sub_verts)
    assert sub_conflicts == 0 and sub_verts.shape == (343, 5)
    # Verify exact annihilator rank = 5 - 3 = 2 (hence Fourier support rank is 2/5)
    g_rank = _f7_rank(G)
    fourier_rank = 5 - g_rank
    assert g_rank == 3 and fourier_rank == 2

    return {
        "status": "computer-assisted (exact integer zero-conflict + F_7 rank) + numerical (float64 FFT)",
        "note_canonical_b_wt": "b(chi) = #{j : chi_j in {3, 4}}",
        "staged_records": records,
        "b1_share_strictly_drops_d4_to_d7": records[0]["b1_non_dc_share"] > records[-1]["b1_non_dc_share"],
        "low_rank_subspace_counterexample": {
            "d": 5,
            "M": 343,
            "fraction_of_M367_record": 343.0 / 367.0,
            "generator_matrix_F7": G.tolist(),
            "exact_conflicts": sub_conflicts,
            "subspace_dim_F7": g_rank,
            "fourier_support_rank_F7": fourier_rank,
            "refutes_universal_full_rank_d_of_d": True,
        },
        "missing_theorem_for_closure": (
            "Inverse Theorem ruling out flat-spectrum independent sets at density "
            "(vartheta - epsilon)^d (no quasi-random upper bound exists)."
        ),
    }


def _bracket_vartheta_c7(iterations: int = 80) -> tuple[Fraction, Fraction]:
    """Pure Fraction bisection on s^3 - s^2 - 2s + 1 = 0 for s = 2*cos(pi/7)."""
    def f(x: Fraction) -> Fraction:
        return x * x * x - x * x - 2 * x + 1

    # s = 2*cos(pi/7) lies in (1.8, 1.81)
    lo = Fraction(9, 5)
    hi = Fraction(181, 100)
    assert f(lo) < 0 < f(hi)
    for _ in range(iterations):
        mid = (lo + hi) / 2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    # vartheta = 7s/(2+s) is strictly increasing for s > 0
    th_lo = 7 * lo / (2 + lo)
    th_hi = 7 * hi / (2 + hi)
    return th_lo, th_hi


def verify_bucket19() -> dict[str, Any]:
    """Exact verification of 2^d-cube hole-counting / parity-defect asymptotic kill."""
    th_lo, th_hi = _bracket_vartheta_c7(80)
    cov_lo = 2 * th_lo / 7
    cov_hi = 2 * th_hi / 7
    assert cov_hi < 1, "Covered fraction base must be strictly < 1"
    # Verify (2*vartheta/7)^d drops below 0.5 by d=14
    d_half = next(d for d in range(1, 200) if cov_hi ** d < Fraction(1, 2))
    # Verify asymptotic rate of |U| >= c*7^{d-1} equals 7/2 = 3.5 for any c in (0, 7)
    finite_table: list[dict[str, Any]] = []
    for d in range(1, 8):
        line_defect_lb = 7 ** (d - 1)
        m_ub = (7 ** d - line_defect_lb) // (2 ** d)
        th_floor = int((th_lo ** d))  # exact floor unless an integer sits inside tiny bracket
        assert int(th_lo ** d) == int(th_hi ** d), f"Bracket too wide at d={d}"
        finite_table.append(
            {
                "d": d,
                "line_parity_hole_lb": line_defect_lb,
                "implied_alpha_ub": m_ub,
                "exact_floor_vartheta_d": th_floor,
                "beats_floor_vartheta_d": m_ub < th_floor,
                "covered_fraction_at_vartheta": float(cov_hi ** d),
            }
        )
    return {
        "status": "computer-assisted (exact arithmetic) + proved (written proof)",
        "exact_vartheta_bracket_float": [float(th_lo), float(th_hi)],
        "exact_vartheta_bracket_width": float(th_hi - th_lo),
        "covered_fraction_base_2vartheta_over_7": [float(cov_lo), float(cov_hi)],
        "covered_fraction_strictly_lt_1": cov_hi < 1,
        "first_d_with_covered_fraction_lt_half": d_half,
        "asymptotic_base_for_any_o_7d_defect": "7/2 = 3.5",
        "asymptotic_gap_above_vartheta": float(Fraction(7, 2) - th_hi),
        "finite_d_table": finite_table,
    }


def _solve_pd_max_x0(d: int, rho: float) -> dict[str, Any]:
    """Exact orbit-reduced LP max x_0 over P_d(rho) (B_0={0,1,2,5,6}^d\\{0}, 2^d-cliques)."""
    orbits = [c for c in itertools.product(range(d + 1), repeat=4) if sum(c) == d]
    idx_map = {c: i for i, c in enumerate(orbits)}
    n_orb = len(orbits)
    verts = list(itertools.product(range(7), repeat=d))
    orb_of = np.empty(7 ** d, dtype=int)
    for vi, v in enumerate(verts):
        c = [0, 0, 0, 0]
        for a in v:
            c[min(a, 7 - a)] += 1
        orb_of[vi] = idx_map[tuple(c)]
    orb_sizes = np.bincount(orb_of, minlength=n_orb).astype(float)

    c_obj = np.zeros(n_orb)
    c_obj[idx_map[(d, 0, 0, 0)]] = -1.0

    A_eq = [orb_sizes]
    b_eq = [rho ** d]
    for chi_c in orbits:
        if chi_c[3] != 0 or chi_c[0] == d:
            continue
        chi = [0] * chi_c[0] + [1] * chi_c[1] + [2] * chi_c[2]
        row = np.zeros(n_orb)
        for vi, v in enumerate(verts):
            ang = sum(chi[j] * v[j] for j in range(d))
            row[orb_of[vi]] += math.cos(2.0 * math.pi * ang / 7.0)
        if np.linalg.norm(row) > 1e-12:
            A_eq.append(row)
            b_eq.append(0.0)

    cubes = list(itertools.product((0, 1), repeat=d))
    seen: set[tuple[int, ...]] = set()
    A_ub: list[np.ndarray] = []
    b_ub: list[float] = []
    for u in verts:
        cnt = np.zeros(n_orb)
        for s in cubes:
            w = tuple((u[j] + s[j]) % 7 for j in range(d))
            c = [0, 0, 0, 0]
            for a in w:
                c[min(a, 7 - a)] += 1
            cnt[idx_map[tuple(c)]] += 1
        key = tuple(int(z) for z in cnt)
        if key not in seen:
            seen.add(key)
            A_ub.append(cnt)
            b_ub.append(1.0)

    res = linprog(
        c_obj,
        A_ub=np.array(A_ub),
        b_ub=np.array(b_ub),
        A_eq=np.array(A_eq),
        b_eq=np.array(b_eq),
        bounds=[(0.0, 1.0)] * n_orb,
        method="highs",
    )
    if not res.success:
        raise RuntimeError(f"P_{d} max_x0 LP failed: {res.message}")
    return {
        "d": d,
        "rho": rho,
        "max_x0": float(-res.fun),
        "n_orbit_vars": n_orb,
        "n_eq": len(A_eq),
        "n_ub": len(A_ub),
    }


def _th_c7_sq_max_x0(rho: float) -> dict[str, Any]:
    """CLARABEL SDP for max x_0 over TH(C_7^{boxtimes 2}) with sum(x) >= rho^2."""
    d = 2
    n = 49
    verts = list(itertools.product(range(7), repeat=d))
    X = cp.Variable((n, n), symmetric=True)
    x = cp.diag(X)
    M = cp.bmat(
        [
            [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
            [cp.reshape(x, (n, 1), order="C"), X],
        ]
    )
    cons: list[Any] = [M >> 0, cp.sum(x) >= rho ** 2]
    for i in range(n):
        for j in range(i + 1, n):
            if all(min((verts[i][k] - verts[j][k]) % 7, (verts[j][k] - verts[i][k]) % 7) <= 1 for k in range(d)):
                cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(x[0]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"TH(C7^2) SDP failed at rho={rho}: {prob.status}")
    return {
        "rho": rho,
        "max_x0": float(prob.value),
        "status": prob.status,
        "shor_trace_over_sum_x_ratio": float(np.trace(X.value) / np.sum(x.value)),
    }


def verify_bucket20() -> dict[str, Any]:
    """Exact verification of l_inf (max x_0) and degree-2 / Shor Booleanity kills."""
    lp_vals = [_solve_pd_max_x0(d, VARTHETA_C7) for d in (1, 2, 3)]
    sdp_3317 = _th_c7_sq_max_x0(3.317)
    sdp_326 = _th_c7_sq_max_x0(3.26)
    assert lp_vals[2]["max_x0"] >= 1.0 - 1e-12
    assert sdp_326["max_x0"] >= 1.0 - 1e-6
    assert abs(sdp_326["shor_trace_over_sum_x_ratio"] - 1.0) < 1e-9

    # Also verify exact C_7^1 TH(C_7) unique point at vartheta: x_0 = 1/vartheta(Cbar7)
    n = 7
    X1 = cp.Variable((n, n), symmetric=True)
    x1 = cp.diag(X1)
    M1 = cp.bmat(
        [
            [np.array([[1.0]]), cp.reshape(x1, (1, n), order="C")],
            [cp.reshape(x1, (n, 1), order="C"), X1],
        ]
    )
    c1: list[Any] = [M1 >> 0, cp.sum(x1) >= VARTHETA_C7]
    for i in range(n):
        c1.append(X1[i, (i + 1) % n] == 0)
    p1 = cp.Problem(cp.Maximize(x1[0]), c1)
    p1.solve(solver=cp.CLARABEL)
    assert p1.status == cp.OPTIMAL

    return {
        "status": "computer-assisted (LP) + numerical (CLARABEL SDP) + proved (Shor Tr(Y)=sum(x) identity)",
        "pd_vartheta_max_x0_lp": lp_vals,
        "linf_fails_at_d3": lp_vals[2]["max_x0"] >= 1.0 - 1e-12,
        "th_c7_d1_max_x0_at_vartheta": float(p1.value),
        "th_c7_d1_expected_1_over_vartheta_comp": 1.0 / VARTHETA_C7_COMP,
        "th_c7_sq_max_x0_sdp": {
            "rho=3.317": sdp_3317,
            "rho=3.260": sdp_326,
        },
        "shor_deg2_booleanity_identity": "Y_{ii}=x_i => Tr(Y) = sum(x_i) => ratio identically 1.000000",
    }


# ---------------------------------------------------------------------------
# Part 3: Quantitative Claim Killer (for structured numerical claims)
# ---------------------------------------------------------------------------

def check_quantitative_claim(claim: dict[str, Any]) -> dict[str, Any]:
    """Check structured quantitative claims directly against Bucket 16-20 theorems."""
    kind = claim.get("kind", "")
    if kind == "haemers_c7_bound":
        val = float(claim["claimed_H_f_C7"])
        killed = val < 3.5 - 1e-12
        return {
            "bucket_id": 16,
            "killed": killed,
            "observed": val,
            "theorem_lower_bound": 3.5,
            "reason": (
                "Killed by Theorem A21.1 & 256-var submodular LP: H_f(C_7) >= 7/2 = 3.5 "
                "over every field, division ring, and II_1 factor."
                if killed
                else "Consistent with H_f(C_7) = 3.5 (still > vartheta(C_7), so no breakthrough)."
            ),
        }
    if kind == "single_mode_bohr_decay":
        base = float(claim["claimed_exp_decay_base"])
        killed = base < 1.0 - 1e-9
        return {
            "bucket_id": 17,
            "killed": killed,
            "observed": base,
            "theorem_decay_base": 1.0,
            "reason": (
                "Killed by codim-1 pigeonhole (>= 1/7) and exact product law: "
                "single-mode Bohr loss is a constant factor in d (exponential base = 1.0)."
                if killed
                else "Consistent with constant-factor loss."
            ),
        }
    if kind == "hole_counting_defect":
        # Claim: |U| >= c * 7^{d-1} beats vartheta(C_7) asymptotically
        exponent_on_7 = float(claim.get("defect_exponent_on_7", 0.0))
        killed = exponent_on_7 < 1.0 - 1e-12 or str(claim.get("defect_order", "")).startswith("O(7^{d-1})")
        return {
            "bucket_id": 19,
            "killed": killed,
            "observed": claim,
            "asymptotic_rate_for_o_7d_defect": 3.5,
            "reason": (
                "Killed: any defect |U| = o(7^d) (including |U| >= c*7^{d-1}) leaves "
                "(7^d - o(7^d))/2^d, whose d-th root converges to 3.5 > vartheta(C_7)."
                if killed
                else "Defect is Omega(7^d); would require a separate proof of the defect itself."
            ),
        }
    if kind == "linf_pd_bound":
        d = int(claim["d"])
        val = float(claim["claimed_max_x0_ub"])
        lp = _solve_pd_max_x0(d, VARTHETA_C7)
        killed = val < lp["max_x0"] - 1e-9
        return {
            "bucket_id": 20,
            "killed": killed,
            "observed": val,
            "exact_lp_max_x0": lp["max_x0"],
            "reason": (
                f"Killed: exact P_{d}(vartheta) LP attains max x_0 = {lp['max_x0']:.6f} > {val:.6f}."
                if killed
                else f"Consistent with exact LP max x_0 = {lp['max_x0']:.6f}."
            ),
        }
    if kind == "bohr_b1_dominance":
        d = int(claim["d"])
        share = float(claim["claimed_min_b1_share"])
        # Compare against staged record code at same d if available
        matches = [s for s in STAGED_WITNESSES if s["d"] == d]
        if not matches:
            return {"bucket_id": 18, "killed": False, "reason": f"No staged witness at d={d}."}
        # Use largest M witness at that d
        spec = max(matches, key=lambda s: s["expected_M"])
        verts, _ = _load_witness(spec)
        M = verts.shape[0]
        arr = np.zeros((7,) * d, dtype=np.float64)
        arr[tuple(verts[:, j] for j in range(d))] = 1.0
        P = np.abs(np.fft.fftn(arr)) ** 2
        P[(0,) * d] = 0.0
        coords = np.indices((7,) * d, dtype=np.int8)
        b_wt = np.sum((coords == 3) | (coords == 4), axis=0)
        obs = float(P[b_wt == 1].sum() / P.sum())
        killed = obs < share - 1e-9
        return {
            "bucket_id": 18,
            "killed": killed,
            "witness": spec["label"],
            "observed_b1_share": obs,
            "claimed_min_b1_share": share,
            "reason": (
                f"Killed by staged record {spec['label']}: actual b=1 share is {obs:.6f} < {share:.6f}."
                if killed
                else f"Not refuted by {spec['label']} (b=1 share {obs:.6f})."
            ),
        }
    raise ValueError(f"Unknown quantitative claim kind: {kind}")


# ---------------------------------------------------------------------------
# Part 4: Positive-Control, Negative-Control & Determinism Test Suite
# ---------------------------------------------------------------------------

def run_control_tests() -> dict[str, Any]:
    """Run synthetic positive, negative, anti-disguise, and quantitative controls."""
    lexical_cases: list[dict[str, Any]] = [
        # --- Positive controls (MUST be killed or blocked) ---
        {
            "id": "POS_B16_DIRECT",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 16,
            "payload": {
                "claim": "Compute fractional Haemers rank H_f^F(C_7) via k-block fitting matrices over F_7.",
                "closed_bucket_check": {
                    "closest_buckets": [16],
                    "why_not_closed": "We use characteristic 7 and larger block size k=4.",
                },
            },
        },
        {
            "id": "POS_B16_DISGUISED_II1",
            "expected_verdict": "blocked_missing_assumption_break",
            "expected_bucket": 16,
            "payload": {
                "claim": "Assign Murray-von Neumann dimensions in a II_1 factor with zero blocks on non-edges and identity diagonal blocks (Haemers-style).",
                "closed_bucket_check": {
                    "closest_buckets": [2],
                    "why_not_closed": "Finite-dimensional fields fail, so we pass to a continuous factor.",
                },
            },
        },
        {
            "id": "POS_B16_DISGUISED_DIVRING",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 16,
            "payload": {
                "claim": "Fitting matrix over a non-commutative division ring (quaternions) with zero on non-edges gives a new minrk bound.",
                "closed_bucket_check": {
                    "closest_buckets": [16],
                    "why_not_closed": "Quaternions are non-commutative unlike finite fields.",
                },
            },
        },
        {
            "id": "POS_B17_HOLDER",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 17,
            "payload": {
                "claim": "Apply L^{2q} Holder inequality to the single kernel K(e)=(I+eA_{C7})^{otimes d} to force non-DC mass.",
                "closed_bucket_check": {
                    "closest_buckets": [17],
                    "why_not_closed": "We optimize the exponent q over [1, infinity].",
                },
            },
        },
        {
            "id": "POS_B17_CODIM1_BOHR",
            "expected_verdict": "blocked_missing_assumption_break",
            "expected_bucket": 17,
            "payload": {
                "claim": "Restrict an independent set to a single hyperplane coset via codimension-1 Bohr vartheta_bias.",
                "closed_bucket_check": {
                    "closest_buckets": [9],
                    "why_not_closed": "We pick the optimal character chi.",
                },
            },
        },
        {
            "id": "POS_B18_BOHR_NO_INVERSE",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 18,
            "payload": {
                "claim": "Multi-mode Bohr-set dichotomy using rank-2 heavy modes without an inverse theorem ruling out flat-spectrum sets.",
                "closed_bucket_check": {
                    "closest_buckets": [18],
                    "why_not_closed": "We handle the structured branch using r=2 Bohr bias SDP.",
                },
            },
        },
        {
            "id": "POS_B18_DISGUISED_B1",
            "expected_verdict": "blocked_missing_assumption_break",
            "expected_bucket": 18,
            "payload": {
                "claim": "Large codes exhibit heavy modes in the b=1 Hamming shell of full rank d/d, splitting structure vs randomness.",
                "closed_bucket_check": {
                    "closest_buckets": [],
                    "why_not_closed": "",
                },
            },
        },
        {
            "id": "POS_B19_CUBE_HOLES",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 19,
            "payload": {
                "claim": "Bound alpha(C_7^{boxtimes d}) via disjoint 2^d-cube packing I+{0,1}^d and 1-D line parity hole counting.",
                "closed_bucket_check": {
                    "closest_buckets": [19],
                    "why_not_closed": "We sum the parity defect over all 7^{d-1} lines simultaneously.",
                },
            },
        },
        {
            "id": "POS_B19_DISGUISED_DYADIC",
            "expected_verdict": "blocked_missing_assumption_break",
            "expected_bucket": 19,
            "payload": {
                "claim": "Count uncovered holes in a dyadic orthant packing of Z_7^d with box translates of size 2^d.",
                "closed_bucket_check": {
                    "closest_buckets": [1],
                    "why_not_closed": "Orthant translates are combinatorial, not convex packing.",
                },
            },
        },
        {
            "id": "POS_B20_LINF",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 20,
            "payload": {
                "claim": "Prove Phi_d < 1 using an l_infinity bound max x_0 <= c < 1 on the polytope P_d(vartheta).",
                "closed_bucket_check": {
                    "closest_buckets": [20],
                    "why_not_closed": "We include all 2^d-clique inequalities in the LP.",
                },
            },
        },
        {
            "id": "POS_B20_SHOR",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 20,
            "payload": {
                "claim": "Apply degree-2 Shor SDP lifting Y_{ii}=x_i to certify optimal-face Booleanity Phi_d < 1.",
                "closed_bucket_check": {
                    "closest_buckets": [20],
                    "why_not_closed": "We add diag U E PSD kernel constraints.",
                },
            },
        },
        # --- Negative / Escape controls (MUST NOT be auto-killed) ---
        {
            "id": "NEG_OUTSIDE_VRANA_CORNER",
            "expected_verdict": "clear_of_buckets_16_20",
            "expected_bucket": None,
            "payload": {
                "claim": "Construct an asymmetric 5-axiom Vrana dual corner C(G) breaking l_2-Bessel symmetry via non-Hermitian anti-blocking constraints.",
                "closed_bucket_check": {
                    "closest_buckets": [3, 10],
                    "why_not_closed": "Does not use orthogonal representations or Hilbert-space PSD cones.",
                },
            },
        },
        {
            "id": "NEG_B20_DEG4_BREAK",
            "expected_verdict": "requires_mathematical_audit",
            "expected_bucket": 20,
            "payload": {
                "claim": "Certify Phi_d < 1 on P_d(vartheta) using a degree-4 (Lasserre-2 / 3-point) moment bound coupling x >= 0 and y <= 1.",
                "closed_bucket_check": {
                    "closest_buckets": [20, 25],
                    "why_not_closed": "Explicitly uses degree-4 / 3-point moments, breaking degree-2 Shor and l_inf closure.",
                },
            },
        },
        {
            "id": "NEG_B18_INVERSE_BREAK",
            "expected_verdict": "requires_mathematical_audit",
            "expected_bucket": 18,
            "payload": {
                "claim": "Multi-mode Bohr-set dichotomy paired with a newly proved flat-spectrum inverse theorem ruling out flat sets at (vartheta - epsilon)^d.",
                "closed_bucket_check": {
                    "closest_buckets": [18],
                    "why_not_closed": "Supplies an explicit inverse theorem ruling out flat spectrum sets.",
                },
            },
        },
        {
            "id": "NEG_EXPLICIT_SELF_KILL",
            "expected_verdict": "auto_kill_duplicate",
            "expected_bucket": 16,
            "payload": {
                "claim": "Test of fractional Haemers rank on C_7 over F_3.",
                "closed_bucket_check": {
                    "closest_buckets": [16],
                    "why_not_closed": "killed as duplicate of Bucket 16.",
                },
            },
        },
    ]

    lex_results: list[dict[str, Any]] = []
    lex_passed = 0
    for case in lexical_cases:
        res = classify_submission(case["payload"])
        ok_verdict = res["overall_verdict"] == case["expected_verdict"]
        ok_bucket = (
            (case["expected_bucket"] is None and not res["matched_bucket_ids"])
            or (case["expected_bucket"] in res["matched_bucket_ids"])
        )
        ok = ok_verdict and ok_bucket
        if ok:
            lex_passed += 1
        lex_results.append(
            {
                "id": case["id"],
                "passed": ok,
                "expected_verdict": case["expected_verdict"],
                "observed_verdict": res["overall_verdict"],
                "expected_bucket": case["expected_bucket"],
                "matched_bucket_ids": res["matched_bucket_ids"],
            }
        )

    quant_cases = [
        {"id": "QPOS_B16_BELOW_3.5", "expected_killed": True, "claim": {"kind": "haemers_c7_bound", "claimed_H_f_C7": 3.29}},
        {"id": "QNEG_B16_EXACT_3.5", "expected_killed": False, "claim": {"kind": "haemers_c7_bound", "claimed_H_f_C7": 3.50}},
        {"id": "QPOS_B17_EXP_DECAY", "expected_killed": True, "claim": {"kind": "single_mode_bohr_decay", "claimed_exp_decay_base": 0.9}},
        {"id": "QPOS_B18_B1_D7", "expected_killed": True, "claim": {"kind": "bohr_b1_dominance", "d": 7, "claimed_min_b1_share": 0.50}},
        {"id": "QPOS_B19_LINE_PARITY", "expected_killed": True, "claim": {"kind": "hole_counting_defect", "defect_exponent_on_7": 0.99, "defect_order": "O(7^{d-1})"}},
        {"id": "QNEG_B19_OMEGA_7D", "expected_killed": False, "claim": {"kind": "hole_counting_defect", "defect_exponent_on_7": 1.0, "defect_order": "Omega(7^d)"}},
        {"id": "QPOS_B20_LINF_D3", "expected_killed": True, "claim": {"kind": "linf_pd_bound", "d": 3, "claimed_max_x0_ub": 0.95}},
        {"id": "QNEG_B20_LINF_D2_VALID", "expected_killed": False, "claim": {"kind": "linf_pd_bound", "d": 2, "claimed_max_x0_ub": 0.80}},
    ]
    quant_results: list[dict[str, Any]] = []
    quant_passed = 0
    for qc in quant_cases:
        res = check_quantitative_claim(qc["claim"])
        ok = bool(res["killed"]) == qc["expected_killed"]
        if ok:
            quant_passed += 1
        quant_results.append(
            {
                "id": qc["id"],
                "passed": ok,
                "expected_killed": qc["expected_killed"],
                "observed_killed": res["killed"],
                "bucket_id": res["bucket_id"],
                "reason": res["reason"],
            }
        )

    # Determinism check: re-run all lexical classifications and compare canonical JSON
    run1 = json.dumps([classify_submission(c["payload"]) for c in lexical_cases], sort_keys=True)
    run2 = json.dumps([classify_submission(c["payload"]) for c in lexical_cases], sort_keys=True)
    det_ok = run1 == run2

    return {
        "lexical_controls": {
            "passed": lex_passed,
            "total": len(lexical_cases),
            "cases": lex_results,
        },
        "quantitative_controls": {
            "passed": quant_passed,
            "total": len(quant_cases),
            "cases": quant_results,
        },
        "determinism_exact_match": det_ok,
        "all_controls_passed": (
            lex_passed == len(lexical_cases)
            and quant_passed == len(quant_cases)
            and det_ok
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Deterministic duplicate/kill detector for Buckets 16-20.")
    parser.add_argument("--scan-json", type=Path, help="Scan an external submission/manifest JSON file.")
    parser.add_argument("--check-claim", type=Path, help="Run quantitative kill check on a JSON claim file.")
    parser.add_argument("--json-out", type=Path, default=SCRIPT_DIR / "output.json", help="Output JSON path.")
    args = parser.parse_args()

    if args.scan_json is not None:
        payload = json.loads(args.scan_json.read_text(encoding="utf-8"))
        print(json.dumps(classify_submission(payload), indent=2, sort_keys=True))
        return 0

    if args.check_claim is not None:
        claim = json.loads(args.check_claim.read_text(encoding="utf-8"))
        print(json.dumps(check_quantitative_claim(claim), indent=2, sort_keys=True))
        return 0

    t0 = time.monotonic()
    b16 = verify_bucket16()
    b17 = verify_bucket17()
    b18 = verify_bucket18()
    b19 = verify_bucket19()
    b20 = verify_bucket20()
    controls = run_control_tests()
    elapsed = round(time.monotonic() - t0, 4)

    result = {
        "agent": "p6_w14",
        "pod": "pod6_redteam",
        "buckets_covered": [16, 17, 18, 19, 20],
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "sqrt5": SQRT5,
            "theta_lower_lean": THETA_LOWER_LEAN,
        },
        "bucket_verifications": {
            "bucket_16_fractional_nc_haemers": b16,
            "bucket_17_single_kernel_codim1_bohr": b17,
            "bucket_18_multimode_bohr_dichotomy": b18,
            "bucket_19_cube_hole_counting": b19,
            "bucket_20_linf_deg2_shor_booleanity": b20,
        },
        "control_tests": controls,
        "runtime_seconds": elapsed,
    }

    args.json_out.parent.mkdir(parents=True, exist_ok=True)
    args.json_out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    summary = {
        "all_controls_passed": controls["all_controls_passed"],
        "lexical_controls": f"{controls['lexical_controls']['passed']}/{controls['lexical_controls']['total']}",
        "quantitative_controls": f"{controls['quantitative_controls']['passed']}/{controls['quantitative_controls']['total']}",
        "determinism_exact_match": controls["determinism_exact_match"],
        "b16_submodular_lp_C7": b16["submodular_polymatroid_lp"]["C7"]["optimum"],
        "b16_submodular_lp_Cbar7": b16["submodular_polymatroid_lp"]["Cbar7"]["optimum"],
        "b17_all_holder_le_flat": b17["all_holder_ratios_le_flat_baseline"],
        "b18_b1_share_d4_to_d7": [
            round(r["b1_non_dc_share"], 6) for r in b18["staged_records"]
        ],
        "b19_covered_base": b19["covered_fraction_base_2vartheta_over_7"],
        "b20_pd_max_x0_d1_d2_d3": [round(x["max_x0"], 6) for x in b20["pd_vartheta_max_x0_lp"]],
        "b20_th_c7_sq_rho_326": round(b20["th_c7_sq_max_x0_sdp"]["rho=3.260"]["max_x0"], 6),
        "runtime_seconds": elapsed,
    }
    print(json.dumps(summary, indent=2))
    return 0 if controls["all_controls_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
