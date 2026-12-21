#!/usr/bin/env python3
"""Deterministic duplicate/kill detector and mathematical verifier for Buckets 25-28.

Covers the closed upper-bound/obstruction families in
research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md:
  - Bucket 25: Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero (380d7f28, exp126-exp127)
  - Bucket 26: UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-alpha Cuts (exp128)
  - Bucket 27: Fixed-Level Terwilliger / Lasserre-k Hierarchy (exp129-exp130, §6 E1 erratum)
  - Bucket 28: C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield,
               and Lee-Yang / Independence-Polynomial Zeros (exp131-exp133)

Design guarantees:
  1. Never executes untrusted candidate code (uses JSON/text + Python AST inspection only).
  2. Never imports candidate evaluators or reads other Round-1 pods.
  3. Separates primary proposal fields (claim, definitions, metric_name, code, values)
     from attestation contrast fields (why_not_any_closed_bucket, falsifier) so merely
     naming a closed bucket in a novelty attestation never triggers a false kill.
  4. Distinguishes exact-arithmetic certificates from floating-point LP/SDP checks.
  5. Includes deterministic positive-control, disguised-duplicate, escape, and clean tests.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --scan <dir_or_json>
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json
"""
from __future__ import annotations

import argparse
import ast
import itertools
import json
import math
import re
import sys
import tempfile
from fractions import Fraction
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

DETECTOR_ID = "p6_w16_buckets_25_28_detector"
DETECTOR_VERSION = "1.0.0"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_C5 = math.sqrt(5.0)
ALPHA_C7_SQ = 10

# Canonical numeric fingerprints from MASTER_OBSTRUCTION_MAP_2026-12-20.md
B25_BASE_PHI = {1: 0.6038754716096761, 2: 0.7677058126202679, 3: 0.9781606200051756, 4: 1.0}
B25_CXC_PHI = {1: 0.506040792565067, 2: 0.67109574369045, 3: 0.9393560739448636, 4: 1.0}
B27_VART3 = {1: 3.0, 2: 10.259283, 3: 35.127881}
B27_E1_STALE = {2: 9.985, 3: 34.643, 4: 118.065}
B27_E1_CORRECT = {
    2: (1.0 - (3.0 / 7.0) ** 2) * (VARTHETA_C7 ** 2),
    3: (1.0 - (3.0 / 7.0) ** 3) * (VARTHETA_C7 ** 3),
    4: (1.0 - (3.0 / 7.0) ** 4) * (VARTHETA_C7 ** 4),
}


# ---------------------------------------------------------------------------
# Layer 1: Deterministic rule bank (Buckets 25-28 + disguised primitives)
# ---------------------------------------------------------------------------

def _compile_rules() -> list[dict[str, Any]]:
    raw = [
        # --- Bucket 25 ---
        {
            "id": "B25_RLT2_EXPLICIT",
            "bucket": 25,
            "sub_bucket": "25",
            "auto_reject_family": "any degree-2 RLT/Shor LP",
            "weight": 3,
            "pattern": r"\b(?:rlt[-_\s]*2|degree[-_\s]*2\s+rlt|quadratic[-_\s]*moment\s+lp|vertex\s*[x×*]\s*clique|clique\s*[x×*]\s*clique|c\s*[x×*]\s*c\s+rlt|box\s+rlt)\b",
            "description": "Explicit degree-2 RLT-2 / clique-product moment LP terminology.",
        },
        {
            "id": "B25_SHOR_EDGE_ZERO",
            "bucket": 25,
            "sub_bucket": "25",
            "auto_reject_family": "any degree-2 RLT/Shor LP",
            "weight": 2,
            "pattern": r"\b(?:shor(?:/psd|\s+lp|\s+relaxation|\s+lift(?:ing)?)|edge[-_\s]*zero(?:s)?|x_?\{?uv\}?\s*=\s*0|380d7f28|exp12[67])\b",
            "description": "Shor/PSD quadratic lift or edge-zero constraint on pairwise moment matrix.",
        },
        {
            "id": "B25_DISGUISED_PAIRWISE_ORBIT_LP",
            "bucket": 25,
            "sub_bucket": "25",
            "auto_reject_family": "any degree-2 RLT/Shor LP",
            "weight": 2,
            "pattern": r"\b(?:orbit[-_\s]*averaged|d_?\{?14\}?\^?d|pairwise\s+correlation\s+(?:matrix|lp)|degree[-_\s]*2\s+moment\s+lp|optimal[-_\s]*face\s+booleanity\s+(?:lp|rlt))\b",
            "description": "Disguised D_{14}^d x S_d orbit-averaged pairwise correlation LP.",
        },
        # --- Bucket 26 ---
        {
            "id": "B26_FRAME_SUPEROPERATOR",
            "bucket": 26,
            "sub_bucket": "26a_frame_superoperator",
            "auto_reject_family": None,
            "weight": 3,
            "pattern": r"\b(?:frame\s+superoperator|degree[-_\s]*4\s+frame|svec\s*\(|sym\^?2\s*\(|uor\s+deg(?:ree)?[-_\s]*4|d61/s3[4-6]|schur\s+product.*g\^?\{?(?:o|∘|\\circ)\s*2\}?|hadamard\s+square\s+of\s+(?:lovasz|gram|orthonormal))\b",
            "description": "Degree-4 frame superoperator sum_v svec(u_v u_v^T) svec(u_v u_v^T)^T or Gram Hadamard square G^{o2}.",
        },
        {
            "id": "B26_TWO_POINT_CUTS",
            "bucket": 26,
            "sub_bucket": "26b_two_point_cuts",
            "auto_reject_family": "any degree-2 RLT/Shor LP",
            "weight": 3,
            "pattern": r"\b(?:padberg\s+triangle|triangle\s+cut(?:s)?|bqp\s+triangle|subcube[-_\s]*(?:alpha|α|independence)\s+cut(?:s)?|1d[-_\s]*fiber\s*[x×*]\s*(?:2\^d[-_\s]*)?clique|2[-_\s]*point\s+(?:lp\s+)?cut(?:s)?|exp128)\b",
            "description": "2-point LP cuts (Padberg triangle, subcube-alpha {3,10,33}, fiber x clique RLT).",
        },
        {
            "id": "B26_DISGUISED_SUBCUBE_NUMBERS",
            "bucket": 26,
            "sub_bucket": "26b_two_point_cuts",
            "auto_reject_family": None,
            "weight": 2,
            "pattern": r"\b(?:alpha\(c_?7\^?k\)\s*in\s*\{3,\s*10,\s*33\}|fiber\s+sums?.*(?:3,\s*10,\s*33)|x_?\{?0,?u\}?\s*\+\s*x_?\{?0,?v\}?\s*-\s*x_?\{?(?:u,?v|v-u)\}?\s*<=\s*c)\b",
            "description": "Disguised subcube-alpha {3,10,33} or BQP triangle inequality.",
        },
        # --- Bucket 27 ---
        {
            "id": "B27_TERWILLIGER_EXPLICIT",
            "bucket": 27,
            "sub_bucket": "27",
            "auto_reject_family": "any fixed-level Lasserre/Terwilliger SDP",
            "weight": 3,
            "pattern": r"\b(?:terwilliger|vartheta_?3|theta_?3|theta_?k|vartheta_?k|3[-_\s]*point\s+terwilliger|h_?0[-_\s]*reduced\s+3[-_\s]*point|schur[-_\s]*weyl\s+.*3[-_\s]*point|exp129|exp130)\b",
            "description": "Terwilliger SDP / vartheta_k / H_0-reduced 3-point SDP.",
        },
        {
            "id": "B27_LASSERRE_FIXED",
            "bucket": 27,
            "sub_bucket": "27",
            "auto_reject_family": "any fixed-level Lasserre/Terwilliger SDP",
            "weight": 3,
            "pattern": r"\b(?:lasserre[-_\s]*(?:[1-9]|k|level|hierarchy|sdp)|sos\s+hierarchy\s+(?:level|order|degree)\s*[1-9k]|sum[-_\s]*of[-_\s]*squares\s+level[-_\s]*[1-9k]|fixed[-_\s]*level\s+(?:lasserre|terwilliger|sos|sdp|npa)|gijswijt|schrijver[-_\s]*(?:matrix|hierarchy|sdp)|bose[-_\s]*mesner.*triple|coherent\s+configuration\s+sdp)\b",
            "description": "Fixed-level Lasserre-k / SOS / Terwilliger / coherent-configuration SDP.",
        },
        {
            "id": "B27_DISGUISED_STABILIZER_COND",
            "bucket": 27,
            "sub_bucket": "27",
            "auto_reject_family": "any fixed-level Lasserre/Terwilliger SDP",
            "weight": 2,
            "pattern": r"\b(?:conditioning\s+on\s+k-1\s+vertices|e\^d[-_\s]*only\s+block|non[-_\s]*neighbor\s+sub(?:graph|problem)\s+theta|vartheta\(\s*\\?overline\{?n\}?\(0\)\s*\))\b",
            "description": "Disguised stabilizer conditioning vartheta(Nbar(0)) or (E^d)-only block reduction.",
        },
        # --- Bucket 28a: C7^2 rank-11 / catalytic Haemers ---
        {
            "id": "B28A_RANK11_MINRK",
            "bucket": 28,
            "sub_bucket": "28a_haemers_catalytic",
            "auto_reject_family": "any field/submodular Haemers rank",
            "weight": 3,
            "pattern": r"\b(?:rank[-_\s]*11\s+(?:on\s+)?c_?7|c_?7\^?(?:2|\{?\\?boxtimes\s*2\}?)\s+rank[-_\s]*11|minrk_?\{?(?:\\?mathbb\{?f\}?|f)\}?\(c_?7\^?2\)|minrank\s+.*c_?7\^?2|exp131)\b",
            "description": "Direct C7^2 minrk / rank-11 claim (killed by Bukh-Cox H_f^F(C7^2) >= 49/4 = 12.25 => >= 13).",
        },
        {
            "id": "B28A_CATALYTIC_HAEMERS",
            "bucket": 28,
            "sub_bucket": "28a_haemers_catalytic",
            "auto_reject_family": "any field/submodular Haemers rank",
            "weight": 3,
            "pattern": r"\b(?:catalytic\s+haemers|haemers\s+cataly|h\(c_?7\s*[x×⊠]\s*h\)\s*/\s*(?:theta|Θ)\(h\)|bukh[-_\s]*cox\s+.*haemers|fractional\s+haemers\s+.*cataly|submodular\s+rank\s+.*fitting)\b",
            "description": "Catalytic Haemers H(C7 x H)/Theta(H) or submodular fitting rank (locked >= 3.5).",
        },
        # --- Bucket 28b: UPB / product-state separability ---
        {
            "id": "B28B_UPB_SEPARABILITY",
            "bucket": 28,
            "sub_bucket": "28b_upb_separability",
            "auto_reject_family": None,
            "weight": 3,
            "pattern": r"\b(?:pentagon\s+upb|unextendible\s+product\s+basis|\bupb\b|bound[-_\s]*entangl(?:ed|ement)|product[-_\s]*state\s+separab(?:ility|le)|separability\s+of\s+(?:p_?i|i\s*-\s*p_?i)|ppt\s+criterion\s+on\s+i\s*-\s*p_?i|exp132)\b",
            "description": "Product-state separability / Pentagon UPB bound entanglement on P_I or I - P_I.",
        },
        # --- Bucket 28c: Signed tropical hyperfield ---
        {
            "id": "B28C_SIGNED_TROPICAL",
            "bucket": 28,
            "sub_bucket": "28c_signed_tropical",
            "auto_reject_family": None,
            "weight": 3,
            "pattern": r"\b(?:signed\s+tropical|tropical\s+hyperfield|supertropical|symmetrized\s+(?:max[-_\s]*plus|tropical)|rk_?\{?(?:\\?mathbb\{?)?t(?:\\?mathbb\{?)?s\}?|hyperfield\s+rank|sign\s+hyperfield\s+rank)\b",
            "description": "Signed tropical / hyperfield rank (fails Gate 1: rk_TS(I_4) <= 3).",
        },
        # --- Bucket 28d: Lee-Yang / independence polynomial zeros ---
        {
            "id": "B28D_LEE_YANG_ZEROS",
            "bucket": 28,
            "sub_bucket": "28d_lee_yang_zeros",
            "auto_reject_family": None,
            "weight": 3,
            "pattern": r"\b(?:lee[-_\s]*yang|hard[-_\s]*core\s+(?:lattice\s+gas|polynomial\s+roots?)|independence\s+polynomial\s+(?:roots?|zeros?)|real[-_\s]*rooted(?:ness)?\s+of\s+(?:z|i_\{?c)|zero[-_\s]*free\s+(?:disk|region).*independence|z_?\{?c_?7|exp133)\b",
            "description": "Lee-Yang / independence polynomial Z(G;x) zero-location upper bound.",
        },
    ]
    for entry in raw:
        entry["regex"] = re.compile(entry["pattern"], re.IGNORECASE)
    return raw


RULES = _compile_rules()

# Escape conditions that genuinely break the closed assumption of a bucket
# (never auto-accepted as proved; downgraded to POSSIBLE_ESCAPE_NEEDS_PROOF).
ESCAPE_PATTERNS: dict[int, re.Pattern[str]] = {
    25: re.compile(
        r"\b(?:true\s+3[-_\s]*point\s+psd|non[-_\s]*degree[-_\s]*2\s+analytic|degree[-_\s]*(?:3|4|6)\s+psd\s+moment|"
        r"beyond\s+degree[-_\s]*2|breaks?\s+(?:degree[-_\s]*2|rlt[-_\s]*2)|growing\s+degree\s+d|all[-_\s]*d\s+analytic\s+inequality)\b",
        re.IGNORECASE,
    ),
    26: re.compile(
        r"\b(?:true\s+3[-_\s]*point\s+psd|m\^?\{?\(0\)\}?_?\{?vw\}?\s*(?:>=|≽|\\succeq)\s*0|"
        r"not\s+(?:a\s+)?schur\s+product|beyond\s+2[-_\s]*point\s+lp|breaks?\s+(?:schur\s+product|2[-_\s]*point))\b",
        re.IGNORECASE,
    ),
    27: re.compile(
        r"\b(?:growing\s+level\s+k\s*\(d\)|k\s*=\s*k\s*\(\s*d\s*\)|k\s*(?:->|→|\\to)\s*(?:inf|∞|\\infty)|"
        r"unbounded\s+(?:level|hierarchy)|level\s+omega\(d\)|level\s+θ\(d\)|k\s*>=\s*(?:c\s*\*?\s*)?d|"
        r"breaks?\s+fixed[-_\s]*level|non[-_\s]*fixed\s+level)\b",
        re.IGNORECASE,
    ),
    28: re.compile(
        r"\b(?:non[-_\s]*submodular|non[-_\s]*haemers|breaks?\s+bukh[-_\s]*cox|not\s+a\s+field\s+rank|"
        r"replaces?\s+hyperfield|not\s+signed\s+tropical|not\s+lee[-_\s]*yang|beyond\s+real[-_\s]*rootedness)\b",
        re.IGNORECASE,
    ),
}

# Explicit AST / code-level signals (static inspection, zero execution)
CODE_PATTERNS: list[dict[str, Any]] = [
    {
        "id": "B25_CODE_LINPROG_ORBIT_RLT",
        "bucket": 25,
        "sub_bucket": "25",
        "weight": 2,
        "check": lambda src, syms: (
            ("linprog" in syms or "highs" in src.lower())
            and any(k in src.lower() for k in ("canon_orbit", "orb_idx", "b0", "edge_zero", "rlt"))
            and ("cvxpy" not in syms and "clarabel" not in src.lower())
        ),
        "description": "Code solves orbit-reduced LP via scipy.optimize.linprog/HiGHS with B0/edge-zero/RLT structure.",
    },
    {
        "id": "B26_CODE_HADAMARD_SQUARE_GRAM",
        "bucket": 26,
        "sub_bucket": "26a_frame_superoperator",
        "weight": 3,
        "check": lambda src, syms: (
            bool(re.search(r"\b(\w+)\s*\*\s*\1\b", src))
            and any(k in src.lower() for k in ("svec", "frame_op", "superop", "g_opt", "gram", "eigvalsh"))
            and any(k in src.lower() for k in ("lovasz", "theta", "orthonormal", "non_edge", "non-edge"))
        ),
        "description": "Code forms Hadamard square G*G or svec frame superoperator of orthonormal Gram matrix.",
    },
    {
        "id": "B26_CODE_SUBCUBE_ALPHA_3_10_33",
        "bucket": 26,
        "sub_bucket": "26b_two_point_cuts",
        "weight": 2,
        "check": lambda src, syms: (
            bool(re.search(r"\{?\s*1\s*:\s*3\s*,\s*2\s*:\s*10\s*,\s*3\s*:\s*33\s*\}?", src))
            or ("triangle" in src.lower() and "linprog" in syms)
        ),
        "description": "Code encodes subcube-alpha {1:3, 2:10, 3:33} or triangle LP cuts.",
    },
    {
        "id": "B27_CODE_TERWILLIGER_SDP",
        "bucket": 27,
        "sub_bucket": "27",
        "weight": 2,
        "check": lambda src, syms: (
            ("cvxpy" in syms or "clarabel" in src.lower() or "scs" in src.lower())
            and any(k in src.lower() for k in ("terwilliger", "lasserre", "vartheta_3", "theta_3", "schur_weyl", "h0_reduced", "triple_var"))
        ),
        "description": "Code solves fixed-level Terwilliger/Lasserre/Schur-Weyl SDP.",
    },
    {
        "id": "B28B_CODE_PARTIAL_TRANSPOSE_UPB",
        "bucket": 28,
        "sub_bucket": "28b_upb_separability",
        "weight": 2,
        "check": lambda src, syms: (
            any(k in src.lower() for k in ("partial_transpose", "rho_pt", "ccnr", "realignment"))
            and any(k in src.lower() for k in ("upb", "pentagon", "separab", "bound_entang"))
        ),
        "description": "Code computes partial transpose / CCNR realignment on UPB complement.",
    },
    {
        "id": "B28C_CODE_SIGNED_TROPICAL",
        "bucket": 28,
        "sub_bucket": "28c_signed_tropical",
        "weight": 2,
        "check": lambda src, syms: (
            any(k in src.lower() for k in ("tropical", "supertropical", "hyperfield"))
            and any(k in src.lower() for k in ("rank", "factor", "i_4", "eye(4)"))
        ),
        "description": "Code evaluates signed tropical / hyperfield matrix rank or I_4 factorization.",
    },
    {
        "id": "B28D_CODE_INDEP_POLY_ROOTS",
        "bucket": 28,
        "sub_bucket": "28d_lee_yang_zeros",
        "weight": 2,
        "check": lambda src, syms: (
            ("roots" in syms or "np.roots" in src)
            and any(k in src.lower() for k in ("indep_poly", "independence_poly", "lee_yang", "hard_core", "z_c7"))
        ),
        "description": "Code computes roots of graph independence / hard-core polynomial.",
    },
]


def _extract_ast_symbols(source: str) -> set[str]:
    """Safely parse Python source via AST and collect imported/called identifiers."""
    symbols: set[str] = set()
    if not source.strip():
        return symbols
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return symbols
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                symbols.add(alias.name.split(".")[0].lower())
        elif isinstance(node, ast.ImportFrom):
            if node.module:
                symbols.add(node.module.split(".")[0].lower())
            for alias in node.names:
                symbols.add(alias.name.lower())
        elif isinstance(node, ast.Name):
            symbols.add(node.id.lower())
        elif isinstance(node, ast.Attribute):
            symbols.add(node.attr.lower())
    return symbols


def _extract_numbers_from_text(text: str) -> list[float]:
    nums: list[float] = []
    for m in re.finditer(r"(?<![A-Za-z0-9_])(\d+\.\d+)(?![A-Za-z0-9_])", text):
        try:
            nums.append(float(m.group(1)))
        except ValueError:
            continue
    return nums


def _check_numeric_fingerprints(payload: dict[str, Any], primary_text: str) -> list[dict[str, Any]]:
    hits: list[dict[str, Any]] = []
    values = payload.get("values") if isinstance(payload.get("values"), dict) else {}
    species = str(payload.get("species", "")).lower().replace("-", "").replace("_", "")

    # Helper to read d=1..4 from values
    def get_d(d: int) -> float | None:
        for k in (f"d{d}", f"d={d}", str(d), f"d_{d}", f"dimension_{d}"):
            v = values.get(k)
            if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v)):
                return float(v)
        return None

    # B25 numeric fingerprint: base or +CxC Phi_d values or d>=4 saturation at 1.0
    d_vals = {d: get_d(d) for d in (1, 2, 3, 4)}
    base_matches = sum(
        1 for d, ref in B25_BASE_PHI.items()
        if d_vals[d] is not None and abs(d_vals[d] - ref) <= 2e-3
    )
    cxc_matches = sum(
        1 for d, ref in B25_CXC_PHI.items()
        if d_vals[d] is not None and abs(d_vals[d] - ref) <= 2e-3
    )
    if base_matches >= 2:
        hits.append({
            "id": "B25_NUM_BASE_RLT2_CURVE",
            "bucket": 25,
            "sub_bucket": "25",
            "weight": 3,
            "evidence": {f"d{d}": d_vals[d] for d in (1, 2, 3, 4) if d_vals[d] is not None},
            "description": "Numeric Phi_d values match Bucket 25 base RLT-2+Shor curve (0.6039, 0.7677, 0.9782, 1.0).",
        })
    if cxc_matches >= 2:
        hits.append({
            "id": "B25_NUM_CXC_RLT2_CURVE",
            "bucket": 25,
            "sub_bucket": "25",
            "weight": 3,
            "evidence": {f"d{d}": d_vals[d] for d in (1, 2, 3, 4) if d_vals[d] is not None},
            "description": "Numeric Phi_d values match Bucket 25 +CxC RLT-2 curve (0.5060, 0.6711, 0.9394, 1.0).",
        })
    if species == "species1" and d_vals[4] is not None and d_vals[4] >= 1.0 - 1e-6:
        hits.append({
            "id": "B25_NUM_D4_SATURATION",
            "bucket": 25,
            "sub_bucket": "25",
            "weight": 2,
            "evidence": {"d4": d_vals[4]},
            "description": "Species-1 upper bound saturates at Phi_4 >= 1.0 (matches Bucket 25/26 barrier).",
        })

    # B26 numeric fingerprint: 7/lmax(G^o2) ~ 4.3318 or 5/lmax(G^o2) ~ 2.8346
    text_nums = _extract_numbers_from_text(primary_text)
    if any(abs(x - 4.3318) <= 1e-3 for x in text_nums) or (
        isinstance(values.get("C7"), (int, float)) and abs(float(values["C7"]) - 4.331798) <= 1e-3
    ):
        hits.append({
            "id": "B26_NUM_FRAME_C7_43318",
            "bucket": 26,
            "sub_bucket": "26a_frame_superoperator",
            "weight": 3,
            "evidence": "matched 7/lambda_max(G^{o2}) ≈ 4.3318",
            "description": "Matches exact Bucket 26 C7 degree-4 frame superoperator value 4.3318.",
        })

    # B27 numeric fingerprint: vartheta_3 finite values
    v3_hits = [x for x in text_nums if any(abs(x - ref) <= 1e-3 for ref in (10.259283, 35.127881))]
    if v3_hits:
        hits.append({
            "id": "B27_NUM_VARTHETA3_VALUES",
            "bucket": 27,
            "sub_bucket": "27",
            "weight": 2,
            "evidence": v3_hits[:4],
            "description": "Matches Bucket 27 finite vartheta_3 values (10.259283, 35.127881).",
        })

    # B27 §6 E1 erratum trap: stale pre-erratum bounds 9.985, 34.643, 118.065
    stale_hits = [
        {"dim": d, "stale": ref, "corrected": round(B27_E1_CORRECT[d], 6)}
        for d, ref in B27_E1_STALE.items()
        if any(abs(x - ref) <= 2e-3 for x in text_nums)
    ]
    if stale_hits:
        hits.append({
            "id": "ERRATUM_E1_STALE_VALUE",
            "bucket": 27,
            "sub_bucket": "27_erratum_e1",
            "weight": 2,
            "evidence": stale_hits,
            "description": "Cites stale pre-erratum Bucket 27 lower bounds (+1 too large); §6 E1 corrected values are 8.985237, 33.642745, 117.065010.",
        })

    # B28a numeric fingerprint: C7_sq <= 12 claimed under Haemers/minrk context
    c7_sq = values.get("C7_sq")
    haemers_ctx = bool(re.search(r"\b(?:haemers|minrk|minrank|catalytic|matrix\s+rank)\b", primary_text, re.IGNORECASE))
    if isinstance(c7_sq, (int, float)) and not isinstance(c7_sq, bool) and float(c7_sq) <= 12.249 and haemers_ctx:
        hits.append({
            "id": "B28A_NUM_MINRK_LE_12",
            "bucket": 28,
            "sub_bucket": "28a_haemers_catalytic",
            "weight": 4,
            "evidence": {"C7_sq": float(c7_sq), "bukh_cox_floor": 12.25, "integer_floor": 13},
            "description": "Claims C7^2 rank <= 12.249 under Haemers/minrk context; Bukh-Cox forces >= 49/4 = 12.25 (>= 13).",
        })

    # B28d numeric fingerprint: min|r| = 0.07315 or i_10 = 980
    if any(abs(x - 0.07315) <= 1e-4 for x in text_nums) and "980" in primary_text:
        hits.append({
            "id": "B28D_NUM_Z_C7SQ_ROOT",
            "bucket": 28,
            "sub_bucket": "28d_lee_yang_zeros",
            "weight": 2,
            "evidence": "matched i_10=980 and min|r|=0.07315",
            "description": "Matches Bucket 28d Z(C7^2; x) root fingerprint (i_10=980, min|r|=0.07315).",
        })

    return hits


def detect_candidate(payload: dict[str, Any]) -> dict[str, Any]:
    """Deterministically classify a candidate dict against Buckets 25-28.

    Expected optional keys in payload:
      candidate_id, claim, definitions, metric_name, species, values,
      script_source, why_not_any_closed_bucket, falsifier, closest_buckets, readme.
    """
    primary_parts = [
        str(payload.get("claim", "")),
        str(payload.get("definitions", "")),
        str(payload.get("metric_name", "")),
        str(payload.get("readme", "")),
    ]
    primary_text = "\n".join(p for p in primary_parts if p).strip()
    contrast_text = "\n".join(
        str(payload.get(k, "")) for k in ("why_not_any_closed_bucket", "falsifier") if payload.get(k)
    ).strip()
    script_source = str(payload.get("script_source", ""))
    ast_symbols = _extract_ast_symbols(script_source)

    rule_hits: list[dict[str, Any]] = []
    # Regex rules on primary text (and script docstrings/comments)
    scan_text = primary_text + ("\n" + script_source if script_source else "")
    for rule in RULES:
        matches = list(rule["regex"].finditer(scan_text))
        if matches:
            spans = sorted({m.group(0).strip() for m in matches})[:5]
            rule_hits.append({
                "id": rule["id"],
                "bucket": rule["bucket"],
                "sub_bucket": rule["sub_bucket"],
                "weight": rule["weight"],
                "auto_reject_family": rule["auto_reject_family"],
                "evidence": spans,
                "description": rule["description"],
            })

    # Static AST/code checks
    if script_source.strip():
        for cp_rule in CODE_PATTERNS:
            if cp_rule["check"](script_source, ast_symbols):
                rule_hits.append({
                    "id": cp_rule["id"],
                    "bucket": cp_rule["bucket"],
                    "sub_bucket": cp_rule["sub_bucket"],
                    "weight": cp_rule["weight"],
                    "auto_reject_family": None,
                    "evidence": ["static_code_pattern"],
                    "description": cp_rule["description"],
                })

    # Numeric fingerprints & §6 E1 erratum check
    num_hits = _check_numeric_fingerprints(payload, primary_text)
    rule_hits.extend(num_hits)

    # Aggregate scores per bucket
    bucket_scores: dict[int, int] = {25: 0, 26: 0, 27: 0, 28: 0}
    sub_buckets: set[str] = set()
    auto_reject_families: set[str] = set()
    for hit in rule_hits:
        b = hit["bucket"]
        bucket_scores[b] += int(hit["weight"])
        sub_buckets.add(str(hit["sub_bucket"]))
        if hit.get("auto_reject_family"):
            auto_reject_families.add(str(hit["auto_reject_family"]))

    detected_buckets = sorted(b for b, score in bucket_scores.items() if score >= 2)
    escape_signals: dict[int, list[str]] = {}
    combined_escape_text = contrast_text + "\n" + primary_text
    for b in detected_buckets:
        esc_matches = list(ESCAPE_PATTERNS[b].finditer(combined_escape_text))
        if esc_matches:
            escape_signals[b] = sorted({m.group(0).strip() for m in esc_matches})[:5]

    errata_flags = sorted({h["id"] for h in rule_hits if h["id"].startswith("ERRATUM_")})

    # Verdict determination (deterministic priority)
    has_unconditional_kill = any(
        h["id"] in {
            "B28A_NUM_MINRK_LE_12",
            "B26_NUM_FRAME_C7_43318",
            "B25_NUM_BASE_RLT2_CURVE",
            "B25_NUM_CXC_RLT2_CURVE",
        }
        for h in rule_hits
    )
    if not detected_buckets:
        verdict = "CLEAN"
    elif has_unconditional_kill:
        verdict = "DUPLICATE_KILL"
    elif all(b in escape_signals for b in detected_buckets) and not any(
        h["id"] == "B28C_SIGNED_TROPICAL" and 28 not in escape_signals for h in rule_hits
    ):
        verdict = "POSSIBLE_ESCAPE_NEEDS_PROOF"
    elif auto_reject_families and not all(b in escape_signals for b in detected_buckets):
        verdict = "AUTO_REJECT_CLOSED_FAMILY"
    else:
        verdict = "DUPLICATE_KILL"

    return {
        "candidate_id": payload.get("candidate_id", "<unnamed>"),
        "verdict": verdict,
        "detected_buckets": detected_buckets,
        "sub_buckets": sorted(sub_buckets),
        "bucket_scores": {str(b): bucket_scores[b] for b in (25, 26, 27, 28)},
        "auto_reject_families": sorted(auto_reject_families),
        "escape_signals": {str(b): vals for b, vals in sorted(escape_signals.items())},
        "errata_flags": errata_flags,
        "matched_rules": rule_hits,
    }


def _load_json_safe(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    return data if isinstance(data, dict) else {}


def scan_path(target: Path) -> dict[str, Any]:
    """Scan a candidate directory or single JSON file without executing code."""
    if target.is_file():
        data = _load_json_safe(target)
        payload = {
            "candidate_id": data.get("candidate_id") or data.get("agent") or target.stem,
            "claim": data.get("claim", ""),
            "definitions": data.get("definitions", ""),
            "metric_name": data.get("metric_name", ""),
            "species": data.get("species", ""),
            "values": data.get("values", {}),
            "why_not_any_closed_bucket": (
                (data.get("novelty") or {}).get("why_not_any_closed_bucket", "")
                if isinstance(data.get("novelty"), dict)
                else (data.get("closed_bucket_check") or {}).get("why_not_closed", "")
                if isinstance(data.get("closed_bucket_check"), dict)
                else ""
            ),
            "falsifier": data.get("falsifier", ""),
            "closest_buckets": (
                (data.get("novelty") or {}).get("closest_buckets", [])
                if isinstance(data.get("novelty"), dict)
                else (data.get("closed_bucket_check") or {}).get("closest_buckets", [])
                if isinstance(data.get("closed_bucket_check"), dict)
                else []
            ),
        }
        return detect_candidate(payload)

    payload: dict[str, Any] = {"candidate_id": target.name}
    for fname in ("manifest.json", "submission.json", "output.json"):
        fp = target / fname
        if fp.is_file():
            data = _load_json_safe(fp)
            if fname == "manifest.json":
                payload["candidate_id"] = data.get("candidate_id", payload["candidate_id"])
                payload["claim"] = data.get("claim", payload.get("claim", ""))
                payload["definitions"] = data.get("definitions", "")
                payload["metric_name"] = data.get("metric_name", "")
                payload["species"] = data.get("species", "")
                nov = data.get("novelty")
                if isinstance(nov, dict):
                    payload["why_not_any_closed_bucket"] = nov.get("why_not_any_closed_bucket", "")
                    payload["closest_buckets"] = nov.get("closest_buckets", [])
            elif fname == "submission.json":
                if not payload.get("claim"):
                    payload["claim"] = data.get("claim", "")
                payload["falsifier"] = data.get("falsifier", "")
                cbc = data.get("closed_bucket_check")
                if isinstance(cbc, dict) and not payload.get("why_not_any_closed_bucket"):
                    payload["why_not_any_closed_bucket"] = cbc.get("why_not_closed", "")
            elif fname == "output.json":
                if isinstance(data.get("values"), dict):
                    payload["values"] = data["values"]
                if not payload.get("species") and data.get("species"):
                    payload["species"] = data["species"]
    readme_fp = target / "README.md"
    if readme_fp.is_file():
        payload["readme"] = readme_fp.read_text(encoding="utf-8", errors="replace")[:16000]
    py_parts = []
    for py_fp in sorted(target.glob("*.py")):
        py_parts.append(py_fp.read_text(encoding="utf-8", errors="replace")[:32000])
    if py_parts:
        payload["script_source"] = "\n\n".join(py_parts)
    return detect_candidate(payload)


# ---------------------------------------------------------------------------
# Layer 2: Independent Mathematical Kill Certificates (Buckets 25-28)
# ---------------------------------------------------------------------------

def _canon_orbit(v: tuple[int, ...] | np.ndarray) -> tuple[int, ...]:
    return tuple(sorted(min(int(x) % 7, (-int(x)) % 7) for x in v))


def _solve_rlt2_c7(
    d: int,
    clique_clique: bool = False,
    edge_zero: bool = False,
    add_subcube_alpha: bool = False,
    add_triangle_cuts: bool = False,
) -> dict[str, Any]:
    sigma = VARTHETA_C7 ** d
    c = sigma / (7 ** d)
    orbits = sorted(set(itertools.combinations_with_replacement(range(4), d)))
    orb_idx = {o: i for i, o in enumerate(orbits)}
    m = len(orbits)
    all_v = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    all_orb = np.array([orb_idx[_canon_orbit(v)] for v in all_v], dtype=np.int64)

    E = np.zeros((m, m), dtype=np.float64)
    for k, o in enumerate(orbits):
        dots = (all_v @ np.array(o, dtype=np.int64)) % 7
        np.add.at(E[k], all_orb, np.cos(2.0 * math.pi * dots / 7.0))

    A_eq = [E[0]]
    b_eq = [sigma * c]
    for k, o in enumerate(orbits):
        if all(x <= 2 for x in o) and any(x > 0 for x in o):
            A_eq.append(E[k])
            b_eq.append(0.0)
    if edge_zero:
        for j, o in enumerate(orbits):
            if 0 < o[-1] <= 1:
                row = np.zeros(m, dtype=np.float64)
                row[j] = 1.0
                A_eq.append(row)
                b_eq.append(0.0)

    A_ub = [-E[k] for k in range(1, m)]
    b_ub = [0.0] * (m - 1)
    bounds = [(0.0, c) for _ in range(m)]

    # Vertex x clique RLT
    cube = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)
    seen: set[tuple[int, ...]] = set()
    for w in all_v:
        pts = (w[None, :] + cube) % 7
        row_i = np.zeros(m, dtype=np.int64)
        for p in pts:
            row_i[orb_idx[_canon_orbit(p)]] += 1
        key = tuple(int(x) for x in row_i.tolist())
        if key not in seen:
            seen.add(key)
            A_ub.append(row_i.astype(np.float64))
            b_ub.append(c)
            if (2 ** d + 1) * c - 1.0 > 0.0:
                A_ub.append(-row_i.astype(np.float64))
                b_ub.append(1.0 - (2 ** d + 1) * c)

    # Clique x clique RLT
    if clique_clique:
        diffs = list(itertools.product((-1, 0, 1), repeat=d))
        weights = [math.prod(2 - abs(x) for x in df) for df in diffs]
        diffs_arr = np.array(diffs, dtype=np.int64)
        seen_cc: set[tuple[int, ...]] = set()
        for w in all_v:
            pts = (w[None, :] + diffs_arr) % 7
            row_i = np.zeros(m, dtype=np.int64)
            for p, wt in zip(pts, weights):
                row_i[orb_idx[_canon_orbit(p)]] += wt
            key = tuple(int(x) for x in row_i.tolist())
            if key not in seen_cc:
                seen_cc.add(key)
                A_ub.append(-row_i.astype(np.float64))
                b_ub.append(1.0 - 2.0 * (2 ** d) * c)

    # Subcube-alpha cuts: alpha(C7^k) = {1: 3, 2: 10, 3: 33}
    alpha_map = {1: 3, 2: 10, 3: 33}
    if add_subcube_alpha:
        for k in range(1, min(d, 4)):
            ak = alpha_map[k]
            seen_sc: set[tuple[int, ...]] = set()
            for tail in itertools.product(range(7), repeat=d - k):
                row_i = np.zeros(m, dtype=np.int64)
                for head in itertools.product(range(7), repeat=k):
                    row_i[orb_idx[_canon_orbit(head + tail)]] += 1
                key = tuple(int(x) for x in row_i.tolist())
                if key not in seen_sc:
                    seen_sc.add(key)
                    A_ub.append(row_i.astype(np.float64))
                    b_ub.append(ak * c)

    # Padberg triangle cuts: X_{0,u} + X_{0,v} - X_{0,v-u} <= c
    n_tri = 0
    if add_triangle_cuts:
        seen_tri: set[tuple[int, ...]] = set()
        for ou in orbits:
            u = np.array(ou, dtype=np.int64)
            iu = orb_idx[ou]
            for v in all_v:
                iv = orb_idx[_canon_orbit(v)]
                idiff = orb_idx[_canon_orbit((v - u) % 7)]
                row_i = np.zeros(m, dtype=np.int64)
                row_i[iu] += 1
                row_i[iv] += 1
                row_i[idiff] -= 1
                key = tuple(int(x) for x in row_i.tolist())
                if key not in seen_tri:
                    seen_tri.add(key)
                    A_ub.append(row_i.astype(np.float64))
                    b_ub.append(c)
                    n_tri += 1

    obj = np.zeros(m, dtype=np.float64)
    obj[0] = -1.0 / c
    res = linprog(
        obj,
        A_ub=np.array(A_ub, dtype=np.float64),
        b_ub=np.array(b_ub, dtype=np.float64),
        A_eq=np.array(A_eq, dtype=np.float64),
        b_eq=np.array(b_eq, dtype=np.float64),
        bounds=bounds,
        method="highs",
    )
    if not res.success:
        return {"feasible": False, "num_vars": m, "num_ub": len(A_ub), "num_eq": len(A_eq), "num_tri": n_tri}

    a = res.x
    out: dict[str, Any] = {
        "feasible": True,
        "phi_ub": float(-res.fun),
        "c": float(c),
        "num_vars": m,
        "num_ub": len(A_ub),
        "num_eq": len(A_eq),
        "num_tri": n_tri,
    }
    if add_subcube_alpha:
        max_fib: dict[str, float] = {}
        for k in range(1, min(d, 4)):
            mx = 0.0
            for tail in itertools.product(range(7), repeat=d - k):
                s_val = sum(float(a[orb_idx[_canon_orbit(head + tail)]]) for head in itertools.product(range(7), repeat=k))
                if s_val > mx:
                    mx = s_val
            max_fib[f"{k}D_over_c"] = float(mx / c)
        out["max_fiber_over_c"] = max_fib
    return out


def verify_bucket25() -> dict[str, Any]:
    s = 2.0 * math.cos(2.0 * math.pi / 7.0)
    min_poly_residual = s ** 3 + s ** 2 - 2.0 * s - 1.0
    u_exact_alg = 157.0 - 38.0 * s - 70.0 * (s ** 2)
    u_rational = Fraction(76783414913, 100000000000)

    table = {}
    for d in (1, 2, 3, 4):
        table[f"d{d}"] = {
            "base": _solve_rlt2_c7(d, clique_clique=False, edge_zero=False),
            "plus_cxc": _solve_rlt2_c7(d, clique_clique=True, edge_zero=False),
            "plus_cxc_edge0": _solve_rlt2_c7(d, clique_clique=True, edge_zero=True),
        }

    ok = (
        abs(min_poly_residual) < 1e-13
        and float(u_rational) > u_exact_alg
        and abs(table["d2"]["base"]["phi_ub"] - u_exact_alg) < 1e-10
        and not table["d1"]["plus_cxc_edge0"]["feasible"]
        and not table["d2"]["plus_cxc_edge0"]["feasible"]
        and not table["d3"]["plus_cxc_edge0"]["feasible"]
        and table["d4"]["base"]["phi_ub"] >= 1.0 - 1e-9
        and table["d4"]["plus_cxc"]["phi_ub"] >= 1.0 - 1e-9
        and table["d4"]["plus_cxc_edge0"]["phi_ub"] >= 1.0 - 1e-9
    )
    return {
        "bucket": 25,
        "status": "numerical (HiGHS LP) + exact algebraic reference Q(s)",
        "verified": bool(ok),
        "q_s_check": {
            "s_min_poly_residual": float(min_poly_residual),
            "U_157_minus_38s_minus_70s2": float(u_exact_alg),
            "rational_enclosure": str(u_rational),
            "rational_enclosure_float": float(u_rational),
            "enclosure_slack": float(float(u_rational) - u_exact_alg),
        },
        "rlt2_lp_table": table,
    }


def verify_bucket26() -> dict[str, Any]:
    # Part A: Schur Product Theorem kill on degree-4 frame superoperator (Gram G^{o2})
    frame_results = {}
    for n in (5, 7):
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1.0]
        for i in range(n):
            for j in range(i + 1, n):
                dist = min((i - j) % n, (j - i) % n)
                if dist > 1:
                    cons.append(X[i, j] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL)
        Gopt = n * X.value
        G2 = Gopt * Gopt
        lmax_G = float(np.linalg.eigvalsh(Gopt)[-1])
        lmax_G2 = float(np.linalg.eigvalsh(G2)[-1])
        frame_results[f"C{n}"] = {
            "solver_status": str(prob.status),
            "theta_comp": float(prob.value),
            "n_over_lmax_G": float(n / lmax_G),
            "G_edge": float(Gopt[0, 1]),
            "G2_edge": float(G2[0, 1]),
            "n_over_lmax_G_hadamard2": float(n / lmax_G2),
            "strictly_worse_than_vartheta": bool((n / lmax_G2) > (n / lmax_G) + 1e-3),
        }

    # Part B: d=4 LP with +CxC +edge0 +subcube-alpha +unique Padberg triangle cuts
    cuts_d4 = _solve_rlt2_c7(
        4,
        clique_clique=True,
        edge_zero=True,
        add_subcube_alpha=True,
        add_triangle_cuts=True,
    )
    ok = (
        frame_results["C5"]["strictly_worse_than_vartheta"]
        and frame_results["C7"]["strictly_worse_than_vartheta"]
        and abs(frame_results["C5"]["n_over_lmax_G_hadamard2"] - 2.834576) < 1e-3
        and abs(frame_results["C7"]["n_over_lmax_G_hadamard2"] - 4.331798) < 1e-3
        and cuts_d4["feasible"]
        and cuts_d4["phi_ub"] >= 1.0 - 1e-9
        and cuts_d4["max_fiber_over_c"]["1D_over_c"] < 3.0
        and cuts_d4["max_fiber_over_c"]["2D_over_c"] < 10.0
        and cuts_d4["max_fiber_over_c"]["3D_over_c"] < 33.0
    )
    return {
        "bucket": 26,
        "status": "numerical (CLARABEL SDP + HiGHS LP)",
        "verified": bool(ok),
        "frame_superoperator_schur_kill": frame_results,
        "d4_two_point_cuts_saturation": cuts_d4,
    }


def verify_bucket27() -> dict[str, Any]:
    # Asymptotic fixed-level kill + §6 E1 erratum verification
    rows = {}
    for d in (1, 2, 3, 4):
        ratio = 1.0 - (3.0 / 7.0) ** d
        lb = ratio * (VARTHETA_C7 ** d)
        entry: dict[str, Any] = {
            "d": d,
            "vartheta_pow_d": float(VARTHETA_C7 ** d),
            "ratio_1_minus_3_over_7_pow_d": float(ratio),
            "vartheta_Nbar0_lower_bound": float(lb),
        }
        if d in B27_E1_STALE:
            entry["erratum_e1_old_printed"] = B27_E1_STALE[d]
            entry["old_minus_corrected"] = float(B27_E1_STALE[d] - lb)
        rows[f"d{d}"] = entry

    # Exact ratio trend for k=2,3,5,10 fixed as d=10,20,40
    fixed_k_convergence = {}
    for k in (2, 3, 5, 10):
        fixed_k_convergence[f"k={k}"] = {
            f"d={d}": float(max(0.0, 1.0 - (k - 1) * (3.0 / 7.0) ** d))
            for d in (10, 20, 40)
        }

    ok = (
        abs(rows["d2"]["vartheta_Nbar0_lower_bound"] - 8.985237) < 1e-5
        and abs(rows["d3"]["vartheta_Nbar0_lower_bound"] - 33.642745) < 1e-5
        and abs(rows["d4"]["vartheta_Nbar0_lower_bound"] - 117.065010) < 1e-5
        and all(abs(rows[f"d{d}"]["old_minus_corrected"] - 1.0) < 1e-3 for d in (2, 3, 4))
        and fixed_k_convergence["k=10"]["d=40"] > 1.0 - 1e-12
    )
    return {
        "bucket": 27,
        "status": "proved (written proof) / floating-point evaluation of exact formula",
        "verified": bool(ok),
        "theta_c7": float(VARTHETA_C7),
        "erratum_e1_table": rows,
        "fixed_k_ratio_floor_as_d_grows": fixed_k_convergence,
    }


def verify_bucket28() -> dict[str, Any]:
    # 28a: Exact Bukh-Cox rational arithmetic
    hf_c7 = Fraction(7, 2)
    hf_c7_sq = hf_c7 * hf_c7
    minrk_int_floor = (hf_c7_sq.numerator + hf_c7_sq.denominator - 1) // hf_c7_sq.denominator
    b28a = {
        "status": "exact arithmetic",
        "H_f_C7": str(hf_c7),
        "H_f_C7_sq": str(hf_c7_sq),
        "H_f_C7_sq_float": float(hf_c7_sq),
        "minrk_integer_lower_bound": int(minrk_int_floor),
        "kills_rank_11_and_12": bool(minrk_int_floor >= 13),
        "catalytic_ratio_lower_bound": float(hf_c7),
        "verified": bool(hf_c7_sq == Fraction(49, 4) and minrk_int_floor == 13),
    }

    # 28b: Pentagon UPB in C^3 x C^3 (embedded in (C^5)^{x 2})
    c_val = 1.0 / math.sqrt(THETA_C5)
    s_val = math.sqrt(1.0 - c_val ** 2)
    vs = [
        np.array([c_val, s_val * math.cos(2.0 * math.pi * k / 5.0), s_val * math.sin(2.0 * math.pi * k / 5.0)])
        for k in range(5)
    ]
    prods = [np.kron(vs[k], vs[(2 * k) % 5]) for k in range(5)]
    G_upb = np.array([[float(np.dot(prods[i], prods[j])) for j in range(5)] for i in range(5)])
    max_orth_err = float(np.max(np.abs(G_upb - np.eye(5))))
    P_upb = sum(np.outer(p, p) for p in prods)
    rho = (np.eye(9) - P_upb) / 4.0
    rho_pt = rho.reshape(3, 3, 3, 3).transpose(0, 3, 2, 1).reshape(9, 9)
    min_eig_pt = float(np.linalg.eigvalsh(rho_pt)[0])
    realign = rho.reshape(3, 3, 3, 3).transpose(0, 2, 1, 3).reshape(9, 9)
    ccnr_norm = float(np.sum(np.linalg.svd(realign, compute_uv=False)))
    b28b = {
        "status": "numerical (float64 eig/SVD witness)",
        "max_orthogonality_error": max_orth_err,
        "rho_trace": float(np.trace(rho)),
        "rho_rank": int(np.linalg.matrix_rank(rho)),
        "min_eig_partial_transpose": min_eig_pt,
        "ccnr_realignment_norm": ccnr_norm,
        "is_ppt": bool(min_eig_pt >= -1e-12),
        "is_entangled_by_ccnr": bool(ccnr_norm > 1.0 + 1e-6),
        "verified": bool(max_orth_err < 1e-14 and min_eig_pt >= -1e-12 and ccnr_norm > 1.05),
    }

    # 28c: Exact signed tropical hyperfield rank-3 factorization of I_4 (unit weight => valid in S and TS)
    A_ts = [
        [1, 1, 1],
        [1, 1, -1],
        [1, -1, 1],
        [1, -1, -1],
    ]
    diag_ok = True
    off_diag_balanced = True
    product_signs = []
    for i in range(4):
        row_out = []
        for j in range(4):
            terms = [A_ts[i][k] * A_ts[j][k] for k in range(3)]
            if i == j:
                ok_ij = all(t == 1 for t in terms)
                diag_ok = diag_ok and ok_ij
                row_out.append("+1 (unanimous)")
            else:
                ok_ij = (1 in terms) and (-1 in terms)
                off_diag_balanced = off_diag_balanced and ok_ij
                row_out.append("0 in " + str(terms))
        product_signs.append(row_out)
    b28c = {
        "status": "exact arithmetic (finite hyperfield check)",
        "matrix_A_4x3": A_ts,
        "matrix_B_3x4": "A^T",
        "diagonal_all_plus_one": bool(diag_ok),
        "off_diagonal_all_balanced_zero": bool(off_diag_balanced),
        "product_hyperfield_inclusion": product_signs,
        "proves_rk_TS_I4_le_3": bool(diag_ok and off_diag_balanced),
        "fails_gate1_Kbar4_ge_4": bool(diag_ok and off_diag_balanced),
        "verified": bool(diag_ok and off_diag_balanced),
    }

    # 28d: Exact integer independence polynomial Z(C_7^{boxtimes 2}; x) via transfer-matrix DP
    row_masks = []
    for mask in range(1 << 7):
        if all(not ((mask & (1 << i)) and (mask & (1 << ((i + 1) % 7)))) for i in range(7)):
            row_masks.append(mask)

    def closed_nbr(m: int) -> int:
        return (m | ((m << 1) & 127) | (m >> 1) | ((m & 1) << 6) | ((m >> 6) & 1)) & 127

    cn = [closed_nbr(m) for m in row_masks]
    sz = [m.bit_count() for m in row_masks]
    rlen = len(row_masks)
    compat = [[j for j in range(rlen) if (cn[i] & row_masks[j]) == 0] for i in range(rlen)]
    total = [0] * 12
    for r0 in range(rlen):
        dp = [[0] * 12 for _ in range(rlen)]
        dp[r0][sz[r0]] = 1
        for _ in range(6):
            ndp = [[0] * 12 for _ in range(rlen)]
            for u in range(rlen):
                row_u = dp[u]
                if not any(row_u):
                    continue
                for v in compat[u]:
                    sv = sz[v]
                    nv = ndp[v]
                    for k in range(12 - sv):
                        val = row_u[k]
                        if val:
                            nv[k + sv] += val
            dp = ndp
        for u in compat[r0]:
            row_u = dp[u]
            for k in range(12):
                total[k] += row_u[k]
    while total and total[-1] == 0:
        total.pop()
    roots = np.roots(np.array(total[::-1], dtype=np.float64))
    n_complex = int(np.sum(np.abs(roots.imag) > 1e-8))
    min_abs_root = float(np.min(np.abs(roots)))
    b28d = {
        "status": "exact integer polynomial + float64 roots",
        "c7_row_independent_sets": rlen,
        "coeffs_ascending": total,
        "degree": len(total) - 1,
        "i_10": total[-1],
        "root_count": int(len(roots)),
        "complex_root_count": n_complex,
        "max_abs_imag": float(np.max(np.abs(roots.imag))),
        "min_abs_root": min_abs_root,
        "all_real_rooted": bool(n_complex == 0),
        "verified": bool(
            total == [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]
            and n_complex == 0
            and abs(min_abs_root - 0.07315) < 1e-4
        ),
    }

    all_ok = b28a["verified"] and b28b["verified"] and b28c["verified"] and b28d["verified"]
    return {
        "bucket": 28,
        "verified": bool(all_ok),
        "sub_28a_haemers_catalytic": b28a,
        "sub_28b_upb_separability": b28b,
        "sub_28c_signed_tropical": b28c,
        "sub_28d_lee_yang_zeros": b28d,
    }


def verify_bucket_certificates() -> dict[str, Any]:
    b25 = verify_bucket25()
    b26 = verify_bucket26()
    b27 = verify_bucket27()
    b28 = verify_bucket28()
    all_ok = b25["verified"] and b26["verified"] and b27["verified"] and b28["verified"]
    return {
        "all_verified": bool(all_ok),
        "bucket_25": b25,
        "bucket_26": b26,
        "bucket_27": b27,
        "bucket_28": b28,
    }


# ---------------------------------------------------------------------------
# Layer 3: Positive-Control, Disguised, Escape, and Clean Test Suite
# ---------------------------------------------------------------------------

def run_positive_controls() -> dict[str, Any]:
    cases: list[dict[str, Any]] = [
        # --- Positive Controls: Buckets 25-28 ---
        {
            "name": "pc_b25_explicit_rlt2_shor",
            "expect_bucket": 25,
            "expect_verdicts": ["DUPLICATE_KILL"],
            "expect_auto_reject_family": "any degree-2 RLT/Shor LP",
            "payload": {
                "candidate_id": "PC-B25-EXPLICIT",
                "species": "species1",
                "claim": "Complete degree-2 RLT-2 + Shor/PSD + edge-zero LP certifies Phi_d < 1 on C_7^d.",
                "definitions": "D_{14}^d orbit-averaged moment LP with vertex x clique and clique x clique RLT.",
                "values": {"d1": 0.6039, "d2": 0.7677, "d3": 0.9782, "d4": 1.0},
            },
        },
        {
            "name": "pc_b25_disguised_code_only",
            "expect_bucket": 25,
            "expect_verdicts": ["DUPLICATE_KILL", "AUTO_REJECT_CLOSED_FAMILY"],
            "payload": {
                "candidate_id": "PC-B25-DISGUISED",
                "species": "species1",
                "claim": "New pairwise correlation LP upper bound on the optimal face.",
                "definitions": "Symmetrized linear program over orbit variables.",
                "script_source": "from scipy.optimize import linprog\ndef run(orb_idx, edge_zero, b0): return linprog(c, method='highs')\n",
                "values": {"d1": 0.5060, "d2": 0.6711, "d3": 0.9394, "d4": 1.0},
            },
        },
        {
            "name": "pc_b26_frame_superoperator",
            "expect_bucket": 26,
            "expect_verdicts": ["DUPLICATE_KILL"],
            "payload": {
                "candidate_id": "PC-B26-FRAME",
                "species": "species2",
                "claim": "Degree-4 frame superoperator sum_v svec(u_v u_v^T) svec(u_v u_v^T)^T on Sym^2(R^r).",
                "definitions": "Hadamard square of Lovasz orthonormal Gram matrix G.",
                "values": {"C7": 4.3318},
            },
        },
        {
            "name": "pc_b26_two_point_cuts",
            "expect_bucket": 26,
            "expect_verdicts": ["AUTO_REJECT_CLOSED_FAMILY"],
            "payload": {
                "candidate_id": "PC-B26-CUTS",
                "species": "species1",
                "claim": "Tighten the face LP with Padberg triangle cuts and subcube-alpha cuts (3, 10, 33) plus 1D-fiber x clique.",
                "definitions": "2-point LP cuts added to pairwise moment polytope.",
                "script_source": "from scipy.optimize import linprog\nalpha_map = {1: 3, 2: 10, 3: 33}\n# triangle cuts\n",
                "values": {"d4": 1.0},
            },
        },
        {
            "name": "pc_b27_terwilliger_sdp",
            "expect_bucket": 27,
            "expect_verdicts": ["AUTO_REJECT_CLOSED_FAMILY"],
            "payload": {
                "candidate_id": "PC-B27-TERWILLIGER",
                "species": "species2",
                "claim": "H_0-reduced 3-point Terwilliger SDP vartheta_3 beats vartheta(C7)^d at d=1,2,3.",
                "definitions": "Schur-Weyl 3-point SDP yielding 10.259283 at d=2 and 35.127881 at d=3.",
                "values": {"C7_sq": 10.259283},
            },
        },
        {
            "name": "pc_b27_fixed_lasserre_k",
            "expect_bucket": 27,
            "expect_verdicts": ["AUTO_REJECT_CLOSED_FAMILY"],
            "payload": {
                "candidate_id": "PC-B27-LASSERRE",
                "species": "species2",
                "claim": "Fixed-level Lasserre-4 SOS hierarchy SDP on C_7^d.",
                "definitions": "Sum-of-squares level-4 relaxation over independent sets.",
            },
        },
        {
            "name": "pc_b27_e1_stale_erratum_flag",
            "expect_bucket": 27,
            "expect_verdicts": ["AUTO_REJECT_CLOSED_FAMILY", "DUPLICATE_KILL"],
            "expect_erratum": "ERRATUM_E1_STALE_VALUE",
            "payload": {
                "candidate_id": "PC-B27-E1-STALE",
                "species": "species2",
                "claim": "Terwilliger vartheta_3 bound compared against conditioning lower bounds 9.985, 34.643, 118.065.",
                "definitions": "Fixed-level SDP conditioning comparison.",
            },
        },
        {
            "name": "pc_b28a_rank11_minrk",
            "expect_bucket": 28,
            "expect_verdicts": ["AUTO_REJECT_CLOSED_FAMILY", "DUPLICATE_KILL"],
            "payload": {
                "candidate_id": "PC-B28A-RANK11",
                "species": "species2",
                "claim": "Direct minrk_F(C7^2) <= 11 breaks vartheta(C7) via matrix rank.",
                "definitions": "Haemers rank search on C_7^2 fitting matrices.",
                "values": {"C7_sq": 11.0},
            },
        },
        {
            "name": "pc_b28a_catalytic_haemers",
            "expect_bucket": 28,
            "expect_verdicts": ["AUTO_REJECT_CLOSED_FAMILY"],
            "payload": {
                "candidate_id": "PC-B28A-CATALYTIC",
                "species": "species2",
                "claim": "Catalytic Haemers ratio H(C7 x H)/Theta(H) beats 3.317667.",
                "definitions": "Field rank over auxiliary graph H.",
            },
        },
        {
            "name": "pc_b28b_upb_separability",
            "expect_bucket": 28,
            "expect_verdicts": ["DUPLICATE_KILL"],
            "payload": {
                "candidate_id": "PC-B28B-UPB",
                "species": "species2",
                "claim": "Use product-state separability and Pentagon UPB witness on I - P_I to upper-bound Theta(C7).",
                "definitions": "PPT criterion and bound entanglement check on orthogonal projector complement.",
                "script_source": "import numpy as np\ndef check(rho_pt, ccnr_norm): pass  # pentagon upb\n",
            },
        },
        {
            "name": "pc_b28c_signed_tropical",
            "expect_bucket": 28,
            "sub_bucket": "28c_signed_tropical",
            "expect_verdicts": ["DUPLICATE_KILL"],
            "payload": {
                "candidate_id": "PC-B28C-TROPICAL",
                "species": "species2",
                "claim": "Signed tropical hyperfield rank rk_TS yields a valid submultiplicative bound on C_7.",
                "definitions": "Symmetrized max-plus hyperfield matrix factorization rank.",
            },
        },
        {
            "name": "pc_b28d_lee_yang_zeros",
            "expect_bucket": 28,
            "expect_verdicts": ["DUPLICATE_KILL"],
            "payload": {
                "candidate_id": "PC-B28D-LEEYANG",
                "species": "species2",
                "claim": "Lee-Yang zero-free disk and real-rootedness of Z(C7^2; x) (i_10=980, min|r|=0.07315) upper bound Theta(C7).",
                "definitions": "Hard-core lattice gas independence polynomial roots.",
                "script_source": "import numpy as np\ndef indep_poly_roots(coeffs): return np.roots(coeffs)\n",
            },
        },
        # --- Rhetorical escape defeated by unconditional numeric fingerprint ---
        {
            "name": "pc_b25_escape_defeated_by_curve",
            "expect_bucket": 25,
            "expect_verdicts": ["DUPLICATE_KILL"],
            "payload": {
                "candidate_id": "PC-B25-RHETORICAL-ESCAPE",
                "species": "species1",
                "claim": "Beyond degree-2 RLT-2 non-degree-2 analytic bound on C_7^d.",
                "definitions": "New optimal-face bound.",
                "why_not_any_closed_bucket": "Claims to break degree-2 RLT-2 while reproducing the exact RLT-2 curve.",
                "values": {"d1": 0.6039, "d2": 0.7677, "d3": 0.9782, "d4": 1.0},
            },
        },
        {
            "name": "pc_b28a_escape_defeated_by_minrk11",
            "expect_bucket": 28,
            "expect_verdicts": ["DUPLICATE_KILL"],
            "payload": {
                "candidate_id": "PC-B28A-RHETORICAL-ESCAPE",
                "species": "species2",
                "claim": "Non-Haemers minrk_F(C7^2) = 11 matrix rank bound.",
                "definitions": "Claims to break Bukh-Cox with a field rank witness of size 11.",
                "why_not_any_closed_bucket": "Claims non-submodular Haemers variant.",
                "values": {"C7_sq": 11.0},
            },
        },
        # --- Escape-condition controls (should NOT be blindly auto-killed) ---
        {
            "name": "esc_b27_growing_k_of_d",
            "expect_bucket": 27,
            "expect_verdicts": ["POSSIBLE_ESCAPE_NEEDS_PROOF"],
            "payload": {
                "candidate_id": "ESC-B27-GROWING-K",
                "species": "species2",
                "claim": "Lasserre-k hierarchy with growing level k(d) = d/2 -> infinity on C_7^d.",
                "definitions": "Unbounded hierarchy SDP whose level scales linearly with d.",
                "why_not_any_closed_bucket": "Breaks fixed-level Bucket 27 because k = k(d) -> inf overcomes the 1 - O(k(3/7)^d) floor.",
            },
        },
        {
            "name": "esc_b25_true_3pt_psd_beyond_rlt2",
            "expect_bucket": 25,
            "expect_verdicts": ["POSSIBLE_ESCAPE_NEEDS_PROOF"],
            "payload": {
                "candidate_id": "ESC-B25-NON-DEG2",
                "species": "species1",
                "claim": "Non-degree-2 analytic inequality coupling x >= 0 and y <= 1 beyond degree-2 RLT-2.",
                "definitions": "Uses a genuinely global exponential coupling rather than pairwise RLT-2.",
                "why_not_any_closed_bucket": "Breaks degree-2 RLT-2 by avoiding pairwise moment relaxations entirely.",
            },
        },
        # --- Negative / Clean Controls (MUST score CLEAN, zero false positives!) ---
        {
            "name": "nc_clean_attestation_only",
            "expect_bucket": None,
            "expect_verdicts": ["CLEAN"],
            "payload": {
                "candidate_id": "NC-CLEAN-ATTEST",
                "species": "species2",
                "claim": "Novel non-commutative C*-algebra tracial corner functional on Vrana cone.",
                "definitions": "Constructs an anti-blocking convex body C(G) via free-probability cumulants.",
                "why_not_any_closed_bucket": "Not a degree-2 RLT-2/Shor LP (Bucket 25), not a frame superoperator (Bucket 26), not fixed-level Terwilliger/Lasserre-k (Bucket 27), and not Haemers/UPB/signed tropical/Lee-Yang (Bucket 28).",
            },
        },
        {
            "name": "nc_clean_unrelated_species1",
            "expect_bucket": None,
            "expect_verdicts": ["CLEAN"],
            "payload": {
                "candidate_id": "NC-CLEAN-SPECIES1",
                "species": "species1",
                "claim": "Exponentially large discrepancy bound from Gowers U^4 inverse theorem on Z_7^d.",
                "definitions": "Higher-order polynomial phase obstruction over degree-3 nilsequences.",
                "values": {"d4": 0.25, "d5": 0.15, "d6": 0.08, "d7": 0.04},
            },
        },
    ]

    results = []
    passed = 0
    for case in cases:
        out = detect_candidate(case["payload"])
        eb = case["expect_bucket"]
        bucket_ok = (eb is None and len(out["detected_buckets"]) == 0) or (
            eb is not None and eb in out["detected_buckets"]
        )
        verdict_ok = out["verdict"] in case["expect_verdicts"]
        erratum_ok = True
        if "expect_erratum" in case:
            erratum_ok = case["expect_erratum"] in out["errata_flags"]
        sub_ok = True
        if "sub_bucket" in case:
            sub_ok = case["sub_bucket"] in out["sub_buckets"]
        arf_ok = True
        if "expect_auto_reject_family" in case:
            arf_ok = case["expect_auto_reject_family"] in out["auto_reject_families"]
        ok = bucket_ok and verdict_ok and erratum_ok and sub_ok and arf_ok
        if ok:
            passed += 1
        results.append({
            "name": case["name"],
            "passed": bool(ok),
            "expected_bucket": eb,
            "detected_buckets": out["detected_buckets"],
            "expected_verdicts": case["expect_verdicts"],
            "verdict": out["verdict"],
            "auto_reject_families": out["auto_reject_families"],
            "errata_flags": out["errata_flags"],
            "matched_rule_ids": [r["id"] for r in out["matched_rules"]],
        })

    # Round-trip test of scan_path on a temporary manifest+evaluator directory (no execution!)
    with tempfile.TemporaryDirectory() as tmpdir:
        tp = Path(tmpdir)
        (tp / "manifest.json").write_text(
            json.dumps({
                "candidate_id": "SCAN-PATH-SMOKE-B27",
                "species": "species2",
                "claim": "Fixed-level Terwilliger vartheta_3 SDP on C_7^d.",
                "definitions": "H_0-reduced 3-point SDP yielding 10.259283 at d=2.",
                "novelty": {
                    "closest_buckets": [27],
                    "why_not_any_closed_bucket": "Testing scan_path directory ingestion without executing code.",
                },
            }),
            encoding="utf-8",
        )
        (tp / "evaluate.py").write_text(
            "raise RuntimeError('detector must NEVER execute candidate code')\n",
            encoding="utf-8",
        )
        scan_out = scan_path(tp)
        scan_ok = (
            scan_out["candidate_id"] == "SCAN-PATH-SMOKE-B27"
            and 27 in scan_out["detected_buckets"]
            and scan_out["verdict"] == "AUTO_REJECT_CLOSED_FAMILY"
        )
        if scan_ok:
            passed += 1
        results.append({
            "name": "io_scan_path_no_exec_b27",
            "passed": bool(scan_ok),
            "expected_bucket": 27,
            "detected_buckets": scan_out["detected_buckets"],
            "expected_verdicts": ["AUTO_REJECT_CLOSED_FAMILY"],
            "verdict": scan_out["verdict"],
            "auto_reject_families": scan_out["auto_reject_families"],
            "errata_flags": scan_out["errata_flags"],
            "matched_rule_ids": [r["id"] for r in scan_out["matched_rules"]],
        })

    total = len(results)
    return {
        "total": total,
        "passed": passed,
        "failed": total - passed,
        "all_passed": bool(passed == total),
        "cases": results,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", type=Path, help="Scan a candidate directory or JSON file instead of self-test")
    parser.add_argument("--skip-certs", action="store_true", help="Skip recomputing LP/SDP/UPB/polynomial certificates")
    parser.add_argument("--json-out", type=Path, help="Write JSON output to this path")
    args = parser.parse_args(argv)

    if args.scan is not None:
        report: dict[str, Any] = {
            "detector_id": DETECTOR_ID,
            "detector_version": DETECTOR_VERSION,
            "mode": "scan",
            "target": str(args.scan),
            "result": scan_path(args.scan),
        }
        text = json.dumps(report, indent=2, sort_keys=True)
        if args.json_out:
            args.json_out.write_text(text + "\n", encoding="utf-8")
        print(text)
        return 0

    certs = None if args.skip_certs else verify_bucket_certificates()
    controls = run_positive_controls()
    all_ok = controls["all_passed"] and (True if certs is None else certs["all_verified"])
    report = {
        "detector_id": DETECTOR_ID,
        "detector_version": DETECTOR_VERSION,
        "mode": "self_test",
        "covered_buckets": [25, 26, 27, 28],
        "rule_count": len(RULES),
        "code_rule_count": len(CODE_PATTERNS),
        "all_ok": bool(all_ok),
        "positive_controls": controls,
        "certificates": certs,
    }
    text = json.dumps(report, indent=2, sort_keys=True)
    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
