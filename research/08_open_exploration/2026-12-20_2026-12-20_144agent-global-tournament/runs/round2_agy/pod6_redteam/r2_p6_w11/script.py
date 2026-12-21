#!/opt/homebrew/opt/python@3.15/bin/python3
"""Deterministic 3-channel duplicate/kill detector for closed obstruction
Buckets 35, 36, and 37 (Round-2 AGY Theta(C_7) tournament, Pod 6, r2_p6_w11).

Buckets covered (authoritative sources:
research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md §7-§8
and runs/round2_agy/ROUND2_AGY_BRIEF.md):
  35. Kelley-Meka diagonal-spike dominance, cube-packed M2(J) KKT floor,
      Lovasz Shell-1 bump, constant-r P_d(vartheta) collapse, and step-{-2,0,2}
      4-AP avoidance.
  36. Asymmetric entropic / Renyi / tilted-dual / polar-paired reciprocal law
      (F5_polar_KL), differential P_lambda splitting, barycentric VP-TH-STAB,
      and quantum Renyi spectrum collapse.
  37. Bare-axiom poset non-pinning (Core-7 / Ext-11 / POD1C Cbar_7 sqcup K_1),
      cross-graph pinch ceiling (Petbar = 1 + sqrt(5)), Gate-v7/v8 kills
      (p2_w11 T_7(1.75), P2-W04-CLOSEDWALK-FCC, P2-W22-MS-QUAD-47), and
      4-walk Motzkin-Straus c=0.75 Hessian saddle trap.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
      Run live reference verifications + full positive/hybrid/negative/edge
      control suite and write output.json in the script directory.

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py --input candidate.json
      Classify a single candidate JSON record (or list of records) and print JSON.
"""
from __future__ import annotations

import argparse
import json
import math
import re
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

DETECTOR_VERSION = "2026-12-21-buckets35to37-v1"
AGENT_ID = "r2_p6_w11"
POD = "pod6_redteam"

# Exact mathematical constants (computed from first principles)
SQRT5 = math.sqrt(5.0)
COS_PI_7 = math.cos(math.pi / 7.0)
COS_PI_5 = math.cos(math.pi / 5.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7  # 1 + sec(pi/7)
VARTHETA_C5 = SQRT5
THETA_LOWER_LEAN = 3.258840066218353

U1_C7 = 1.0 / (2.0 * COS_PI_7)
U1_C5 = 1.0 / (2.0 * COS_PI_5)
GAMMA_C7 = ((1.0 - U1_C7) / U1_C7) * (7.0 / VARTHETA_C7)
GAMMA_C5 = ((1.0 - U1_C5) / U1_C5) * (5.0 / VARTHETA_C5)
P_DIAG_BLOWUP_CRIT = math.log(7.0) / math.log(VARTHETA_CBAR7)
FOUR_VARTHETA_OVER_7 = 4.0 * VARTHETA_C7 / 7.0

JUMP_SUM_LOG2_7_6 = math.log2(7.0 / 6.0)
JUMP_THETA_C7 = math.log2(VARTHETA_C7 / 3.0)
JUMP_THETA_CBAR7 = math.log2(VARTHETA_CBAR7 / 2.0)
LOG2_5_OVER_4 = math.log2(5.0 / 4.0)

PETBAR_PINCH = 1.0 + SQRT5
PET_PINCH_CAP = 3.2237166370
P2_W22_PHI_P6 = 201.0 / 61.0
P2_W22_Q_P6 = 61.0 / 201.0
P2_W04_C7SQ_WEIGHT = 40729.0 / 40000.0

# Cited source benchmarks (Round-1 verified values from MASTER_OBSTRUCTION_MAP §7-§8)
KM_P3_DIAG_SUB_LB = {3: -0.5725, 4: None, 7: -6.6994}
M2_J_KKT_FLOOR = {
    4: 3.298116450945484e-5,
    5: 9.345235109792013e-6,
    6: 2.4545213842399623e-6,
    7: 6.043928469470408e-7,
}
M2_J_RATIO_BELOW_37D = {4: 541.1, 7: 2968.1}

F5_POLAR_KL_SIG = {
    "C7_sq": 10.807918,
    "C7_sq_bound": 10.674872,
    "Cbar7_sq": 4.5337,
    "Cbar7_sq_bound": 4.5902,
}

P2_W11_SIG = {
    "C5": 2.357023,
    "C7": 3.299832,
    "Cbar7": 2.474874,
    "P6": 3.266140,
    "Cbar7_minus_C5": 0.117851,
    "Cbar9_minus_Cbar7": 0.179081,
    "C7_sq_excess": 1.762857,
    "C19_unif": 8.956686,
}

P2_W04_SIG = {
    "P3": 2.4369773604518072,
    "C4": 2.068510089292281,
    "P6": 3.373720863910995,
    "C7": 3.278602262107158,
}

FOUR_WALK_MS_SIG = {
    "phi_u_d12": 3.288105,
    "h_over_dc_d3": -0.00012457089673860444,
    "h_over_dc_d4": -0.0050116226132432135,
    "h_over_dc_d5": -0.007636402841398646,
    "h_over_dc_d6": -0.008785869390604953,
}

# Deterministic scoring thresholds
KILL_MIN_CHANNELS = 2
KILL_MIN_SCORE = 4.0
KILL_STRONG_BEHAVIORAL = 4.0
FLAG_MIN_SCORE = 2.0

# Clause-local negation guard patterns
_NEGATION_WORDS = re.compile(
    r"\b(?:not|no|never|without|neither|nor|unlike|avoid(?:s|ing)?|"
    r"distinct\s+from|independent\s+of|rather\s+than|non[-\s]?duplicate|"
    r"does\s+not\s+(?:use|rely|construct|assume|apply|equal|satisfy))\b",
    re.IGNORECASE,
)


def _finite(val: Any) -> bool:
    return (
        isinstance(val, (int, float))
        and not isinstance(val, bool)
        and math.isfinite(float(val))
    )


def _approx(val: Any, target: float, tol: float) -> bool:
    return _finite(val) and abs(float(val) - target) <= tol


def _safe_str(val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, (list, tuple)):
        return " ".join(_safe_str(x) for x in val)
    if isinstance(val, dict):
        return " ".join(f"{k}:{_safe_str(v)}" for k, v in val.items())
    return str(val)


def _norm_text(record: dict[str, Any]) -> str:
    parts = [
        _safe_str(record.get("title")),
        _safe_str(record.get("description")),
        _safe_str(record.get("claim")),
        _safe_str(record.get("definitions")),
        _safe_str(record.get("notes")),
        _safe_str(record.get("code")),
        _safe_str(record.get("primitives")),
        _safe_str(record.get("keywords")),
    ]
    return "\n".join(p for p in parts if p)


def _norm_primitives(record: dict[str, Any]) -> str:
    parts = [
        _safe_str(record.get("primitives")),
        _safe_str(record.get("code")),
        _safe_str(record.get("definitions")),
        _safe_str(record.get("description")),
        _safe_str(record.get("claim")),
    ]
    return "\n".join(p for p in parts if p)


def _split_clauses(text: str) -> list[str]:
    return [c.strip() for c in re.split(r"[.;\n]+|,\s*(?:but|while|whereas|and\s+not)\b", text) if c.strip()]


def _clause_negated(clause: str, match_start: int) -> bool:
    """Conservative same-clause negation guard looking at the preceding window."""
    prefix = clause[max(0, match_start - 72):match_start]
    if _NEGATION_WORDS.search(prefix):
        # Allow double negation or explicit override like 'not only'
        if re.search(r"\bnot\s+only\b", prefix, re.IGNORECASE):
            return False
        return True
    return False


def _match_patterns(
    text: str,
    specs: list[tuple[str, str, float]],
    cap: float,
    use_negation_guard: bool,
) -> tuple[float, list[dict[str, Any]], list[str]]:
    if not text.strip():
        return 0.0, [], []
    clauses = _split_clauses(text) if use_negation_guard else [text]
    matched: list[dict[str, Any]] = []
    negated: list[str] = []
    total = 0.0
    for label, pattern, weight in specs:
        rx = re.compile(pattern, re.IGNORECASE)
        found_pos = False
        found_neg = False
        for cl in clauses:
            for m in rx.finditer(cl):
                if use_negation_guard and _clause_negated(cl, m.start()):
                    found_neg = True
                else:
                    found_pos = True
                    break
            if found_pos:
                break
        if found_pos:
            total += weight
            matched.append({"label": label, "weight": weight})
        elif found_neg:
            negated.append(label)
    return min(total, cap), matched, negated


# ---------------------------------------------------------------------------
# Keyword & mathematical-primitive rule specifications for Buckets 35-37
# ---------------------------------------------------------------------------
BUCKET_SPECS: dict[int, dict[str, Any]] = {
    35: {
        "name": (
            "Kelley-Meka Diagonal-Spike Dominance, Cube-Packed M2(J) KKT Floor, "
            "Lovasz Shell-1 Bump, & Constant-r P_d(vartheta) Collapse"
        ),
        "keywords": [
            ("kelley_meka", r"\bkelley[\s\-_]*meka\b|\bbloom[\s\-_]*sisask\b|\bKM\s+(?:spectral|positivity|density|codimension|diagonal)\b", 1.5),
            ("diagonal_spike", r"\bdiagonal[\s\-_]*(?:spike|deficit|subtract(?:ed|ion)?)\b|\bp_?diag(?:_blowup_crit)?\b", 1.5),
            ("cube_packed_m2j", r"\bcube[\s\-_]*packed\b|\bM_?2\s*\(\s*J\s*\)|\bg_J\s*=\s*(?:mu_J|μ_J)\b|\bJ\s*=\s*I\s*\+\s*\{0\s*,\s*1\}\^d\b", 1.5),
            ("shell1_bump", r"\bshell[\s\-_]*1\s*(?:bump|autocorrelation|floor|identity)\b|\bgamma\s*\(\s*C_?[57]\s*\)", 1.5),
            ("schoen_shkredov_ek", r"\bschoen[\s\-_]*shkredov\b|\bhigher[\s\-_]*order\s+energ(?:y|ies)\b|\bE_k\s*\(\s*[AS]\s*\)\s*(?:B[\s\-_]*core|dominance|excess)\b", 1.25),
            ("constant_r_collapse", r"\bconstant[\s\-_]*r\b|\bfractional\s+P_d\s*\(\s*(?:vartheta|theta|ϑ)\s*\)\s*(?:autocorrelation|collapse)\b|\br\(z\)\s*(?:≡|==|=)\s*M\^2/N\b", 1.5),
            ("four_ap_step", r"\b4[\s\-_]*AP\s+step\s+avoidance\b|\bstep[\s\-_]*\{-2\s*,\s*0\s*,\s*2\}", 1.25),
        ],
        "primitives": [
            ("all_p_km_positivity", r"sum_?\{?sum[^}]*chi[^}]*\}?.*\|hat.*\|\^?2|E\[f\^p\]\s*>=?\s*0|g_I\(0\)\^p\s*/\s*N", 2.0),
            ("odd_j_diag_growth", r"\(\s*7\s*/\s*(?:vartheta|theta|ϑ)\s*\)\s*\^?\s*d|2\.109916\^?d|ln\(7\)\s*/\s*ln\(\s*7\s*/\s*vartheta", 2.0),
            ("m2j_kkt_b0_zero", r"M_?2\s*\(\s*J\s*\).*(?:KKT|B_?0\s*=\s*0)|(?:KKT|B_?0\s*=\s*0).*M_?2\s*\(\s*J\s*\)|g_J\s*=\s*mu_J\s*\*\s*mu_\{?-J\}?", 2.0),
            ("shell1_lovasz_identity", r"K_?\{?L(?:ov)?\}?\s*\*\s*r_?\{?A-A\}?|u_1\s*=\s*1\s*/\s*\(\s*2\s*cos\(\s*pi\s*/\s*[n7]\s*\)\s*\)|\(1\s*-\s*u_1\)\s*/\s*u_1", 2.0),
            ("const_r_feasible", r"r\s*\(\s*[zw]\s*\)\s*(?:≡|==|=)\s*M\^2\s*/\s*N.*(?:hat|μ_B|mu_B|B_?0)|mu_B\s*(?:\*|·|\\cdot)\s*r\s*<\s*2\^d\s*M", 2.0),
            ("mod7_step_bijection", r"3\s*(?:\*|·|\\cdot)\s*\{\s*0\s*,\s*2\s*,\s*5\s*\}\s*(?:=|≡)\s*\{\s*0\s*,\s*6\s*,\s*1\s*\}", 2.0),
            ("b_core_ek_formula", r"\(\s*1\s*\+\s*2\^\{?1-k\}?\s*\)\s*\^d|E_k\s*\(\s*S\s*\)\s*>=?\s*\|S\|\^k", 1.5),
            ("four_vartheta_over_7", r"4\s*\*?\s*(?:vartheta|theta|ϑ)\s*/\s*7\s*<\s*2|1\.89581\d*", 1.5),
        ],
    },
    36: {
        "name": (
            "Asymmetric Entropic / Renyi / Tilted-Dual / Polar-Paired Reciprocal Law "
            "& Differential P_lambda Splitting"
        ),
        "keywords": [
            ("polar_reciprocal", r"\bpolar[\s\-_]*paired\s+(?:reciprocal|corner|law|KL)\b|\bpolar[\s\-_]*reciprocal\b", 1.5),
            ("f5_polar_kl", r"\bF5_?(?:polar_?KL|asymmetric_?KL)\b|\basymmetric[\s\-_]*KL\s+bulge\b", 1.75),
            ("diff_p_lambda", r"\bdifferential\s+P_?(?:\\?lambda|lam)\b|\bP_?(?:\\?lambda|lam)\s+(?:splitting|curve|derivative)\b", 1.5),
            ("anti_s_tilted", r"\banti[\s\-_]*S\s+tilted\b|\btilted[\s\-_]*exp(?:onential)?\s+dual\b", 1.5),
            ("quantum_renyi_spec", r"\bquantum\s+R[eé]nyi[\s\-_]*(?:alpha\s+)?spectrum\b|\bsandwiched\s+R[eé]nyi\b", 1.5),
            ("barycentric_vp_th_stab", r"\bbarycentric\s+VP[\s\-_]*TH[\s\-_]*STAB\b|\bF1_barycentric\b", 1.5),
            ("stiffness_exponent", r"\bstiffness[\s\-_]*exponent\s+duality\b|\bgamma_C\s*\(\s*C_?7\s*\)", 1.5),
            ("single_vtx_del_f2", r"\bsingle[\s\-_]*vertex[\s\-_]*deletion\s+F2\b|\bF2_lp_face_stiffness\b", 1.25),
        ],
        "primitives": [
            ("polar_recip_identity", r"\(\s*f\(C_?7\^?2\)\s*/\s*f\(C_?7\)\^?2\s*\)\s*\*?\s*\(\s*f\((?:Cbar_?7|\\overline\{C_7\})\^?2\)\s*/\s*f\((?:Cbar_?7|\\overline\{C_7\})\)\^?2\s*\)\s*=\s*1", 2.5),
            ("polar_dual_branching", r"\(\s*C_?\{?KL\}?\s*\(\s*(?:Gbar|\\overline\{G\})\s*\)\s*\)\s*\^?\s*\{?(?:o|∘|\\circ)\}?", 2.0),
            ("stiffness_sum_ge_1", r"gamma_C\s*\(\s*C_?7\s*\)\s*\+\s*gamma_C\s*\(\s*(?:Cbar_?7|\\overline\{C_7\})\s*\)\s*(?:>=|≥|\\ge)\s*1", 2.0),
            ("vrana_prop_42_split", r"D\s*\(\s*P_?(?:\\?lambda|lam)\s*\)\s*(?:<|>=|≥|\\ge)\s*0|Vrana\s+Prop\.?\s*4\.2", 1.75),
            ("renyi_spec_ge_vartheta", r"2\^\{?\s*H_?(?:\\?alpha|alpha|a)\s*\(\s*M\s*/\s*n\s*\)\s*\}?\s*(?:>=|≥|\\ge)\s*(?:vartheta|theta|ϑ)", 2.0),
            ("p6_u7_jump_split", r"0\.145207.*0\.077186|log_?2\s*\(\s*7\s*/\s*6\s*\)\s*=\s*0\.22239", 1.75),
            ("bary_vp_c5_sq", r"t\s*\*?\s*log_?2\s*\(\s*5\s*/\s*4\s*\)|\(\s*1\s*-\s*t\s*\)\s*VP\s*\+\s*t\s*(?:TH|STAB)", 1.75),
            ("tilted_psi_anti_s", r"psi\s*\(\s*0\s*\)\s*=\s*0.*psi\s*\(\s*1\s*\)\s*=\s*1.*(?:anti[\s\-_]*S|tilted|logistic)", 1.75),
        ],
    },
    37: {
        "name": (
            "Bare-Axiom Poset Non-Pinning, Cross-Graph Pinch Ceiling (Petbar), "
            "Gate-v7/v8 Kills (p2_w11, P2-W04, P2-W22), & 4-Walk MS Saddle Trap"
        ),
        "keywords": [
            ("poset_non_pinning", r"\bbare[\s\-_]*axiom\s+(?:finite[\s\-_]*)?poset\b|\bPOD1C(?:[\s\-_]*FINITE[\s\-_]*POSET[\s\-_]*ANSATZ)?\b|\b(?:Core[\s\-_]*7|Ext(?:ended)?[\s\-_]*11)\s*(?:pair|poset|polytope|LP)\b", 1.75),
            ("petbar_pinch", r"\bPetbar\s+(?:cross[\s\-_]*graph\s+)?pinch\b|\bcross[\s\-_]*graph\s+pinch\s+ceiling\b|\b\\overline\{\\mathrm\{Pet\}\}\s+pinch\b", 1.5),
            ("p2_w11_t7", r"\bp2[\s\-_]*w11\b|\bT_7\s*\(\s*1\.75\s*\)|\bT_G\s*\(\s*a\s*=\s*1\.75\s*\)|\bphi_3\^?\{?min\}?\b", 1.75),
            ("p2_w04_fcc", r"\bP2[\s\-_]*W04(?:[\s\-_]*CLOSEDWALK[\s\-_]*FCC)?\b|\bCLOSEDWALK[\s\-_]*FCC\b", 1.75),
            ("p2_w22_ms47", r"\bP2[\s\-_]*W22(?:[\s\-_]*MS[\s\-_]*QUAD[\s\-_]*47)?\b|\bMS[\s\-_]*QUAD[\s\-_]*47\b", 1.75),
            ("four_walk_ms", r"\b4[\s\-_]*walk\s+(?:Motzkin[\s\-_]*Straus|MS)\b|\bc_?trap\s*=\s*0\.75\b", 1.5),
            ("cbar7_disjoint_k1", r"\bCbar_?7\s*(?:⊔|\\sqcup|disjoint|\+|U)\s*K_?1\b|\bPaley\s*\(\s*17\s*\)", 1.5),
        ],
        "primitives": [
            ("p6_eq_kbar3_pin", r"P_?6\s*(?:⇔|<=>|\\iff|co[\s\-_]*hom[^.\n]{0,20})\s*(?:Kbar_?3|\\overline\{K_?3\})|\[0\s*,\s*0\s*,\s*1\s*,\s*1\s*,\s*2\s*,\s*2\]", 1.75),
            ("p2_w22_kkt_vec", r"\(\s*61\s*,\s*0\s*,\s*49\s*,\s*21\s*,\s*21\s*,\s*49\s*\)\s*/\s*201|201\s*/\s*61\s*=\s*3\.295", 2.5),
            ("p2_w04_witness_frac", r"40729\s*/\s*40000|1\s*\+\s*4\s*\(\s*W\s*-\s*1\s*\)\^2", 2.5),
            ("p2_w11_acrit_curve", r"a_?crit\s*\(\s*d\s*\).*(?:1\.8608|1\.8027|1\.797|1\.782)|1\.8608\s*(?:->|→)\s*1\.8027", 2.0),
            ("petbar_exact_pinch", r"1\s*\+\s*(?:sqrt\(?5\)?|√5)\s*=\s*3\.23606\d*", 2.0),
            ("four_walk_hessian_mode", r"\(\s*3\s*,\s*1\^\{?d-1\}?\s*\)|h\s*/\s*dc\^3\s*=\s*-0\.000124", 2.25),
            ("c5_plus_pendant_pinch", r"C_?5\s*\+\s*pendant|14\s+D_?7\s+size[\s\-_]*7\s+IS", 1.75),
            ("quad_47_form", r"I\s*\+\s*\(?\s*4\s*/\s*7\s*\)?\s*A_?\{?(?:P_?6|G)\}?", 2.0),
        ],
    },
}


# ---------------------------------------------------------------------------
# Behavioral fingerprint evaluators (Channel 3, capped at 5.0 per bucket)
# ---------------------------------------------------------------------------
def _eval_behavioral_35(rec: dict[str, Any]) -> tuple[float, list[dict[str, Any]]]:
    m = rec.get("metrics") or {}
    if not isinstance(m, dict):
        return 0.0, []
    hits: list[dict[str, Any]] = []
    score = 0.0

    def add(label: str, weight: float, detail: str) -> None:
        nonlocal score
        score += weight
        hits.append({"label": label, "weight": weight, "detail": detail})

    # 1. p=3 diagonal-subtracted KM LB negative
    if _finite(m.get("km_p3_diag_sub_lb")) and float(m["km_p3_diag_sub_lb"]) < 0.0:
        v = float(m["km_p3_diag_sub_lb"])
        w = 2.5 if (_approx(v, -0.5725, 0.01) or _approx(v, -6.6994, 0.05)) else 2.0
        add("km_p3_diag_sub_lb_negative", w, f"observed={v}")

    # 2. p_diag_blowup_crit == ln(7)/ln(7/vartheta(C7))
    if _approx(m.get("p_diag_blowup_crit"), P_DIAG_BLOWUP_CRIT, 1e-3):
        add("p_diag_blowup_crit_match", 2.5, f"observed={m['p_diag_blowup_crit']} vs {P_DIAG_BLOWUP_CRIT:.6f}")

    # 3. Cube-packed M2(J) KKT floor collapse (3-4 orders below (3/7)^d)
    for d, target in M2_J_KKT_FLOOR.items():
        key = f"m2_j_kkt_d{d}"
        if _approx(m.get(key), target, max(1e-6, target * 0.05)):
            add(f"m2_j_kkt_floor_d{d}", 2.25, f"{key}={m[key]} vs {target:.3e}")
    if _finite(m.get("m2_j_ratio_below_3_7_d")) and float(m["m2_j_ratio_below_3_7_d"]) >= 100.0:
        add("m2_j_kkt_collapse_ratio", 2.5, f"ratio={m['m2_j_ratio_below_3_7_d']}x below (3/7)^d")

    # 4. Lovasz Shell-1 bump constants gamma(C7), gamma(C5)
    g7 = _approx(m.get("gamma_C7"), GAMMA_C7, 1e-4)
    g5 = _approx(m.get("gamma_C5"), GAMMA_C5, 1e-4)
    if g7 and g5:
        add("shell1_bump_pair", 4.25, f"gamma_C7={m['gamma_C7']}, gamma_C5={m['gamma_C5']}")
    elif g7:
        add("shell1_bump_C7", 2.25, f"gamma_C7={m['gamma_C7']}")
    elif g5:
        add("shell1_bump_C5", 1.75, f"gamma_C5={m['gamma_C5']}")

    # 5. Constant-r fractional P_d(vartheta) collapse
    if (
        m.get("r_is_constant") is True
        and m.get("B0_zero") is True
        and m.get("r_hat_nonneg") is True
    ):
        add("constant_r_feasible_witness", 4.25, "r=const satisfies B0=0, r_hat>=0")
    elif _approx(m.get("min_E3_frac_over_rand"), 1.0, 1e-5) and _approx(
        m.get("max_Phi_d_from_r_only"), 1.0, 1e-5
    ):
        add("constant_r_autocorr_collapse", 4.25, "min_E3_frac=1.0 and max_Phi_d_from_r_only=1.0")

    # 6. B-core E_k(S) thresholds (k=37 on C7, k=15 on C5)
    if m.get("b_core_first_k_gt1_c7") == 37 and m.get("b_core_first_k_gt1_c5") == 15:
        add("b_core_thresholds_37_15", 3.0, "C7 k>=37, C5 k>=15")

    # 7. 4*vartheta(C7)/7 = 1.895810 < 2
    if _approx(m.get("four_vartheta_over_7"), FOUR_VARTHETA_OVER_7, 1e-4):
        add("four_vartheta_over_7", 1.5, f"observed={m['four_vartheta_over_7']}")

    # 8. Step {-2,0,2}^d 4-AP implied by independence
    if m.get("step_minus2_0_2_4ap_implied") is True:
        add("step_4ap_implied", 2.0, "3*{0,2,5}={0,6,1} mod 7")

    return min(score, 5.0), hits


def _eval_behavioral_36(rec: dict[str, Any]) -> tuple[float, list[dict[str, Any]]]:
    m = rec.get("metrics") or {}
    if not isinstance(m, dict):
        return 0.0, []
    hits: list[dict[str, Any]] = []
    score = 0.0

    def add(label: str, weight: float, detail: str) -> None:
        nonlocal score
        score += weight
        hits.append({"label": label, "weight": weight, "detail": detail})

    # 1. Polar-paired reciprocal law: (C7_sq/C7^2)*(Cbar7_sq/Cbar7^2) == 1
    if all(_finite(m.get(k)) and float(m[k]) > 0 for k in ("C7", "Cbar7", "C7_sq", "Cbar7_sq")):
        c7, cb7, c7sq, cb7sq = float(m["C7"]), float(m["Cbar7"]), float(m["C7_sq"]), float(m["Cbar7_sq"])
        r1 = c7sq / (c7 * c7)
        r2 = cb7sq / (cb7 * cb7)
        prod = r1 * r2
        if abs(prod - 1.0) <= 1e-3 and r1 > 1.001 and r2 < 0.999 and abs(c7 * cb7 - 7.0) <= 1e-2:
            add(
                "polar_reciprocal_law_violation",
                4.25,
                f"r(C7^2)={r1:.6f}>1, r(Cbar7^2)={r2:.6f}<1, product={prod:.6f}",
            )

    # 2. F5_polar_KL exact fingerprint
    if _approx(m.get("C7_sq"), F5_POLAR_KL_SIG["C7_sq"], 5e-3) and _approx(
        m.get("C7_sq_bound"), F5_POLAR_KL_SIG["C7_sq_bound"], 5e-3
    ):
        add("f5_polar_kl_c7sq_sig", 3.5, f"C7_sq={m['C7_sq']} > {m['C7_sq_bound']}")
    elif _approx(m.get("C7_sq"), F5_POLAR_KL_SIG["C7_sq"], 1e-3):
        add("f5_polar_kl_c7sq_point", 2.0, f"C7_sq={m['C7_sq']}")

    # 3. Differential P_lambda splitting violation D(P_lambda) < 0
    if _finite(m.get("D_P_lambda")) and float(m["D_P_lambda"]) < 0.0:
        w = 2.5 if _approx(m["D_P_lambda"], -5.24e-5, 5e-6) else 2.0
        add("diff_p_lambda_violation", w, f"D_P_lambda={m['D_P_lambda']} < 0")

    # 4. P6 -> u7 entropy jump pair
    if _approx(m.get("jump_C7"), JUMP_THETA_C7, 1e-4) and _approx(
        m.get("jump_Cbar7"), JUMP_THETA_CBAR7, 1e-4
    ):
        add("p6_u7_theta_jump_pair", 2.0, f"({m['jump_C7']}, {m['jump_Cbar7']})")

    # 5. Stiffness exponent sum >= 1
    if _finite(m.get("gamma_C_C7")) and _finite(m.get("gamma_C_Cbar7")):
        s = float(m["gamma_C_C7"]) + float(m["gamma_C_Cbar7"])
        if s >= 1.0 - 1e-9:
            add("stiffness_exponent_sum", 1.75, f"sum={s:.6f} >= 1")

    # 6. Barycentric VP-TH-STAB C5_sq excess t*log2(5/4)
    if _approx(m.get("c5_sq_log2_excess"), LOG2_5_OVER_4, 1e-4) or (
        _finite(m.get("bary_t"))
        and _finite(m.get("c5_sq_log2_excess"))
        and float(m["bary_t"]) > 0
        and abs(float(m["c5_sq_log2_excess"]) - float(m["bary_t"]) * LOG2_5_OVER_4) <= 1e-4
    ):
        add("barycentric_vp_th_stab_excess", 2.75, f"excess={m['c5_sq_log2_excess']}")

    # 7. Quantum Renyi spectrum >= vartheta(C7) for all alpha
    if _approx(m.get("quantum_renyi_min_C7"), VARTHETA_C7, 1e-4):
        add("quantum_renyi_locked_at_vartheta", 2.5, f"min={m['quantum_renyi_min_C7']}")

    # 8. Anti-S tilted-exp failing all 3 Gate-1 products
    failed_g1 = m.get("failed_gate1_products")
    if isinstance(failed_g1, list) and {"C5_sq", "C7_sq", "C7_x_Cbar7"}.issubset(set(failed_g1)):
        add("anti_s_failed_all3_gate1", 2.25, f"failed={failed_g1}")

    return min(score, 5.0), hits


def _eval_behavioral_37(rec: dict[str, Any]) -> tuple[float, list[dict[str, Any]]]:
    m = rec.get("metrics") or {}
    if not isinstance(m, dict):
        return 0.0, []
    hits: list[dict[str, Any]] = []
    score = 0.0

    def add(label: str, weight: float, detail: str) -> None:
        nonlocal score
        score += weight
        hits.append({"label": label, "weight": weight, "detail": detail})

    # 1. Exact Petbar cross-graph pinch 1 + sqrt(5) = 3.236068
    if _approx(m.get("Petbar_pinch"), PETBAR_PINCH, 1e-4):
        add("petbar_pinch_1_plus_sqrt5", 4.0, f"Petbar_pinch={m['Petbar_pinch']}")
    if _approx(m.get("Pet_pinch_cap"), PET_PINCH_CAP, 1e-4):
        add("pet_pinch_cap", 2.0, f"Pet_pinch_cap={m['Pet_pinch_cap']}")

    # 2. P2-W22-MS-QUAD-47 exact phi(P6) = 201/61 = 3.295082 > 3
    if _approx(m.get("P6"), P2_W22_PHI_P6, 1e-4) or _approx(m.get("phi_P6"), P2_W22_PHI_P6, 1e-4):
        add("p2_w22_phi_p6_201_61", 4.25, f"phi(P6)={m.get('P6', m.get('phi_P6'))} vs 201/61")
    if _approx(m.get("q_P6"), P2_W22_Q_P6, 1e-4):
        add("p2_w22_q_p6_61_201", 2.5, f"q(P6)={m['q_P6']} vs 61/201")

    # 3. P2-W04-CLOSEDWALK-FCC signature (P3, C4, P6, C7, C7^2 weight)
    w04_hits = 0
    for k, target in P2_W04_SIG.items():
        if _approx(m.get(k), target, 1e-4):
            w04_hits += 1
    if w04_hits >= 2:
        add("p2_w04_v7_values", 4.25, f"matched {w04_hits}/4 P2-W04 graph values")
    if _approx(m.get("C7_sq_weight"), P2_W04_C7SQ_WEIGHT, 1e-4):
        add("p2_w04_c7sq_weight_40729_40000", 4.0, f"C7_sq_weight={m['C7_sq_weight']}")

    # 4. p2_w11 (T_7(1.75)) retired bifurcation signature
    w11_hits = 0
    for k in ("C5", "C7", "Cbar7", "P6"):
        if _approx(m.get(k), P2_W11_SIG[k], 1e-4):
            w11_hits += 1
    if w11_hits >= 2:
        add("p2_w11_graph_values", 4.25, f"matched {w11_hits}/4 p2_w11 T_7(1.75) values")
    if _approx(m.get("Cbar7_minus_C5"), P2_W11_SIG["Cbar7_minus_C5"], 1e-4):
        add("p2_w11_cbar7_gt_c5", 2.0, f"diff={m['Cbar7_minus_C5']}")
    if _approx(m.get("Cbar9_minus_Cbar7"), P2_W11_SIG["Cbar9_minus_Cbar7"], 1e-4):
        add("p2_w11_cbar9_gt_cbar7", 2.0, f"diff={m['Cbar9_minus_Cbar7']}")
    if _approx(m.get("C7_sq_excess"), P2_W11_SIG["C7_sq_excess"], 1e-4):
        add("p2_w11_c7sq_excess", 2.0, f"excess={m['C7_sq_excess']}")
    if _approx(m.get("C19_unif"), P2_W11_SIG["C19_unif"], 1e-4):
        add("p2_w11_c19_unif", 2.0, f"C19_unif={m['C19_unif']}")

    # 5. POD1C finite-poset global extension refutation (Cbar_7 sqcup K_1, Paley(17))
    if _finite(m.get("cbar7_k1_c_times_vt7")) and _approx(m["cbar7_k1_c_times_vt7"], 1.0180, 2e-3):
        add("pod1c_cbar7_k1_refutation", 4.25, f"c*vartheta(C7)={m['cbar7_k1_c_times_vt7']} > 1")
    if _approx(m.get("Paley17"), PETBAR_PINCH, 1e-4):
        add("pod1c_paley17_1_plus_sqrt5", 2.5, f"Paley17={m['Paley17']}")

    # 6. 4-walk Motzkin-Straus c=0.75 Hessian saddle trap
    if _approx(m.get("four_walk_ms_phi_u"), FOUR_WALK_MS_SIG["phi_u_d12"], 1e-4):
        add("four_walk_ms_phi_u_trap", 2.5, f"phi_u={m['four_walk_ms_phi_u']}")
    if _finite(m.get("h_over_dc_d3")) and _approx(m["h_over_dc_d3"], FOUR_WALK_MS_SIG["h_over_dc_d3"], 2e-5):
        add("four_walk_ms_hessian_d3_neg", 3.0, f"h/dc^3={m['h_over_dc_d3']} < 0")

    return min(score, 5.0), hits


BEHAVIORAL_EVALUATORS = {
    35: _eval_behavioral_35,
    36: _eval_behavioral_36,
    37: _eval_behavioral_37,
}


# ---------------------------------------------------------------------------
# Classification engine
# ---------------------------------------------------------------------------
def classify_record(record: dict[str, Any]) -> dict[str, Any]:
    if not isinstance(record, dict):
        return {
            "id": "<invalid>",
            "verdict": "PASS_BUCKETS_35_TO_37",
            "killed_buckets": [],
            "flagged_buckets": [],
            "bucket_results": {},
            "warning": "non-dict input ignored",
        }
    rec_id = str(record.get("id", "<unnamed>"))
    text = _norm_text(record)
    prim_text = _norm_primitives(record)

    bucket_results: dict[str, Any] = {}
    killed: list[int] = []
    flagged: list[int] = []

    for bid in (35, 36, 37):
        spec = BUCKET_SPECS[bid]
        kw_score, kw_hits, kw_neg = _match_patterns(text, spec["keywords"], cap=3.0, use_negation_guard=True)
        pr_score, pr_hits, pr_neg = _match_patterns(prim_text, spec["primitives"], cap=4.0, use_negation_guard=True)
        bh_score, bh_hits = BEHAVIORAL_EVALUATORS[bid](record)

        channels_active = int(kw_score > 0.0) + int(pr_score > 0.0) + int(bh_score > 0.0)
        total_score = round(kw_score + pr_score + bh_score, 6)

        if (channels_active >= KILL_MIN_CHANNELS and total_score >= KILL_MIN_SCORE) or (
            bh_score >= KILL_STRONG_BEHAVIORAL
        ):
            status = "KILL"
            killed.append(bid)
        elif total_score >= FLAG_MIN_SCORE:
            status = "FLAG"
            flagged.append(bid)
        else:
            status = "CLEAR"

        bucket_results[str(bid)] = {
            "bucket_id": bid,
            "name": spec["name"],
            "status": status,
            "total_score": total_score,
            "channels_active": channels_active,
            "keyword_score": round(kw_score, 6),
            "primitive_score": round(pr_score, 6),
            "behavioral_score": round(bh_score, 6),
            "keyword_hits": kw_hits,
            "primitive_hits": pr_hits,
            "behavioral_hits": bh_hits,
            "negated_keywords": kw_neg,
            "negated_primitives": pr_neg,
        }

    if killed:
        verdict = "KILL_DUPLICATE"
    elif flagged:
        verdict = "FLAG_CLOSE_REVIEW"
    else:
        verdict = "PASS_BUCKETS_35_TO_37"

    return {
        "id": rec_id,
        "verdict": verdict,
        "killed_buckets": killed,
        "flagged_buckets": flagged,
        "bucket_results": bucket_results,
    }


# ---------------------------------------------------------------------------
# Live exact & numerical reference verifications (Buckets 35-37)
# ---------------------------------------------------------------------------
def _verify_cohom(adj_g: np.ndarray, adj_h: np.ndarray, f: list[int]) -> bool:
    """Verify co-homomorphism G <= H: non-adjacent distinct vertices in G map to
    non-adjacent (or equal) vertices in H."""
    n = adj_g.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            if adj_g[i, j] == 0 and adj_h[f[i], f[j]] != 0:
                return False
    return True


def _cycle_adj(n: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=int)
    for i in range(n):
        a[i, (i + 1) % n] = 1
        a[(i + 1) % n, i] = 1
    return a


def _path_adj(n: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        a[i, i + 1] = 1
        a[i + 1, i] = 1
    return a


def _kbar_adj(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def run_reference_verifications() -> dict[str, Any]:
    # --- Bucket 35 live checks ---
    b_core_c7_36 = (1.0 + 2.0 ** (1 - 36)) * ((7.0 / (2.0 * VARTHETA_C7)) ** 36) / 7.0
    b_core_c7_37 = (1.0 + 2.0 ** (1 - 37)) * ((7.0 / (2.0 * VARTHETA_C7)) ** 37) / 7.0
    b_core_c5_14 = (1.0 + 2.0 ** (1 - 14)) * ((5.0 / (2.0 * VARTHETA_C5)) ** 14) / 5.0
    b_core_c5_15 = (1.0 + 2.0 ** (1 - 15)) * ((5.0 / (2.0 * VARTHETA_C5)) ** 15) / 5.0

    # Constant-r fractional P_d(vartheta) check on Z_7^d (d=1,2)
    const_r_checks = {}
    for d in (1, 2):
        N = 7**d
        M = VARTHETA_C7**d
        r_val = (M * M) / N
        r = np.full(N, r_val, dtype=float)
        # DFT of constant vector is non-negative everywhere
        r_hat = np.fft.fftn(r.reshape((7,) * d)).real
        min_r_hat = float(np.min(r_hat))
        # |B| = 3^d, mu_B(z) = |(z + {0,1}^d) cap {0,1}^d| = prod 2^{1 - (z_j!=0)}
        # Sum mu_B(z) = 4^d, so mu_B . r = 4^d * (M^2/N)
        mu_dot_r = (4.0**d) * r_val
        rhs_2dM = (2.0**d) * M
        const_r_checks[f"d{d}"] = {
            "min_r_hat": min_r_hat,
            "mu_B_dot_r": mu_dot_r,
            "bound_2d_M": rhs_2dM,
            "ratio": mu_dot_r / rhs_2dM,
            "strictly_below": bool(mu_dot_r < rhs_2dM and min_r_hat >= -1e-12),
        }

    step_image = sorted({(3 * x) % 7 for x in (0, 2, 5)})
    b35_ref = {
        "vartheta_C7": VARTHETA_C7,
        "vartheta_Cbar7": VARTHETA_CBAR7,
        "odd_j_spike_gt_2": bool(VARTHETA_CBAR7 > 2.0),
        "p_diag_blowup_crit": P_DIAG_BLOWUP_CRIT,
        "gamma_C7": GAMMA_C7,
        "gamma_C5": GAMMA_C5,
        "four_vartheta_over_7": FOUR_VARTHETA_OVER_7,
        "four_vartheta_over_7_lt_2": bool(FOUR_VARTHETA_OVER_7 < 2.0),
        "b_core_c7_36": b_core_c7_36,
        "b_core_c7_37": b_core_c7_37,
        "b_core_c7_first_gt1": 37 if (b_core_c7_36 < 1.0 < b_core_c7_37) else None,
        "b_core_c5_14": b_core_c5_14,
        "b_core_c5_15": b_core_c5_15,
        "b_core_c5_first_gt1": 15 if (b_core_c5_14 < 1.0 < b_core_c5_15) else None,
        "constant_r_fractional_Pd": const_r_checks,
        "mod7_3_times_0_2_5": step_image,
        "mod7_step_bijection_ok": bool(step_image == [0, 1, 6]),
    }

    # --- Bucket 36 live checks ---
    jump_err = abs((JUMP_THETA_C7 + JUMP_THETA_CBAR7) - JUMP_SUM_LOG2_7_6)
    f5_c7 = math.sqrt(F5_POLAR_KL_SIG["C7_sq_bound"])
    f5_cb7 = 7.0 / f5_c7
    f5_r1 = F5_POLAR_KL_SIG["C7_sq"] / (f5_c7**2)
    f5_r2 = 1.0 / f5_r1
    b36_ref = {
        "jump_theta_C7": JUMP_THETA_C7,
        "jump_theta_Cbar7": JUMP_THETA_CBAR7,
        "jump_sum": JUMP_THETA_C7 + JUMP_THETA_CBAR7,
        "exact_log2_7_over_6": JUMP_SUM_LOG2_7_6,
        "jump_sum_abs_err": jump_err,
        "polar_reciprocal_law_algebraic": (
            "If f(G)*f(Gbar)=|V(G)| and f(G^2)*f(Gbar^2)=|V(G)|^2, "
            "then (f(G^2)/f(G)^2)*(f(Gbar^2)/f(Gbar)^2) = 1 identically."
        ),
        "f5_polar_kl_r_C7sq": f5_r1,
        "f5_polar_kl_r_Cbar7sq_implied": f5_r2,
        "f5_polar_kl_product": f5_r1 * f5_r2,
        "barycentric_C5sq_log2_excess_per_t": LOG2_5_OVER_4,
    }

    # --- Bucket 37 live checks ---
    # Exact Fraction verification of P2-W22-MS-QUAD-47 KKT witness on P_6
    x_w22 = [Fraction(v, 201) for v in (61, 0, 49, 21, 21, 49)]
    p6_adj = _path_adj(6)
    kbar3_adj = _kbar_adj(3)
    c5_adj = _cycle_adj(5)
    c7_adj = _cycle_adj(7)
    q_val = sum(
        x_w22[i] * x_w22[j] * (Fraction(1) if i == j else Fraction(4, 7) if p6_adj[i, j] else Fraction(0))
        for i in range(6)
        for j in range(6)
    )
    # Gradient g_i = ((I + (4/7) A_{P_6}) x)_i
    grad = [
        sum(
            x_w22[j] * (Fraction(1) if i == j else Fraction(4, 7) if p6_adj[i, j] else Fraction(0))
            for j in range(6)
        )
        for i in range(6)
    ]
    kkt_active_ok = all(grad[i] == Fraction(61, 201) for i in (0, 2, 3, 4, 5))
    kkt_zero_ok = grad[1] >= Fraction(61, 201)
    phi_p6_w22 = Fraction(1, 1) / q_val
    # Mirror witness check
    x_w22_rev = list(reversed(x_w22))
    q_val_rev = sum(
        x_w22_rev[i] * x_w22_rev[j] * (Fraction(1) if i == j else Fraction(4, 7) if p6_adj[i, j] else Fraction(0))
        for i in range(6)
        for j in range(6)
    )

    # Exact Fraction verification of P2-W04 C7^2 weight excess
    w04_weight = Fraction(40729, 40000)
    w04_excess = w04_weight - Fraction(1, 1)

    # Exact graph co-homomorphism checks (Gate v7/v8)
    p6_to_kbar3_ok = _verify_cohom(p6_adj, kbar3_adj, [0, 0, 1, 1, 2, 2])
    kbar3_to_p6_ok = _verify_cohom(kbar3_adj, p6_adj, [0, 2, 4])
    p6_to_c7_ok = _verify_cohom(p6_adj, c7_adj, [0, 0, 2, 2, 4, 4])
    c5_to_p6_ok = _verify_cohom(c5_adj, p6_adj, [0, 2, 1, 3, 5])  # sanity check (may be False)

    # Cbar_7 sqcup K_1 Lovasz theta sanity check
    vartheta_cbar7_sqcup_k1 = VARTHETA_CBAR7 + 1.0

    b37_ref = {
        "p2_w22_sum_x": str(sum(x_w22)),
        "p2_w22_q_P6_exact": str(q_val),
        "p2_w22_q_P6_rev_exact": str(q_val_rev),
        "p2_w22_phi_P6_exact": str(phi_p6_w22),
        "p2_w22_phi_P6_float": float(phi_p6_w22),
        "p2_w22_gap_above_3_exact": str(phi_p6_w22 - Fraction(3, 1)),
        "p2_w22_grad_exact": [str(g) for g in grad],
        "p2_w22_kkt_verified": bool(sum(x_w22) == 1 and q_val == Fraction(61, 201) and kkt_active_ok and kkt_zero_ok),
        "p2_w04_c7sq_weight_exact": str(w04_weight),
        "p2_w04_c7sq_excess_exact": str(w04_excess),
        "p2_w04_c7sq_excess_float": float(w04_excess),
        "petbar_pinch_1_plus_sqrt5": PETBAR_PINCH,
        "petbar_gap_below_theta_lb": THETA_LOWER_LEAN - PETBAR_PINCH,
        "petbar_lt_theta_lb": bool(PETBAR_PINCH < THETA_LOWER_LEAN),
        "cohom_P6_to_Kbar3_ok": p6_to_kbar3_ok,
        "cohom_Kbar3_to_P6_ok": kbar3_to_p6_ok,
        "cohom_P6_to_C7_ok": p6_to_c7_ok,
        "cohom_C5_to_P6_map_test": c5_to_p6_ok,
        "vartheta_Cbar7_sqcup_K1": vartheta_cbar7_sqcup_k1,
    }

    return {"bucket_35": b35_ref, "bucket_36": b36_ref, "bucket_37": b37_ref}


# ---------------------------------------------------------------------------
# Control suite: positive, hybrid, negative, and adversarial edge cases
# ---------------------------------------------------------------------------
def build_control_suite() -> list[dict[str, Any]]:
    return [
        # --- Bucket 35 positive controls (4) ---
        {
            "id": "pos_b35_direct_km_diag_spike",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [35],
            "title": "All-p Kelley-Meka spectral positivity with diagonal subtraction",
            "description": (
                "Applies Kelley-Meka all-p spectral positivity with diagonal-subtracted "
                "g_I(0)^p / N and cube-packed M2(J) KKT floor under B_0=0."
            ),
            "primitives": ["E[f^p] >= 0", "g_I(0)^p/N", "M2(J) KKT B_0=0"],
            "metrics": {"km_p3_diag_sub_lb": -0.5725, "p_diag_blowup_crit": 2.606194, "m2_j_ratio_below_3_7_d": 541.1},
        },
        {
            "id": "pos_b35_disguised_shell1_excess",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [35],
            "title": "Normalized unit-distance autocorrelation floor via Lovasz kernel",
            "description": (
                "Evaluates K_Lov * r_{A-A} = M with u_1 = 1/(2 cos(pi/7)) to force a "
                "higher-order energy E_k(S) B-core dominance above random density."
            ),
            "primitives": ["(1-u_1)/u_1", "E_k(S) >= |S|^k (1+2^{1-k})^d"],
            "metrics": {"gamma_C7": 1.692021, "gamma_C5": 1.381966},
        },
        {
            "id": "pos_b35_behavioral_only_const_r",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [35],
            "title": "Anonymous fractional moment bound from pair correlations",
            "description": "Reports feasibility witness metrics without naming any obstruction bucket.",
            "metrics": {"r_is_constant": True, "B0_zero": True, "r_hat_nonneg": True},
        },
        {
            "id": "pos_b35_disguised_m2j_and_4ap",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [35],
            "title": "Even-step four-term progression avoidance on cube-disjoint packings",
            "description": (
                "Tests cube-packed M_2(J) with B_0 = 0 and step {-2,0,2}^d 4-AP avoidance "
                "using the dilation 3*{0,2,5}={0,6,1} mod 7."
            ),
            "metrics": {"m2_j_kkt_d4": 3.2981e-5, "step_minus2_0_2_4ap_implied": True},
        },
        # --- Bucket 36 positive controls (4) ---
        {
            "id": "pos_b36_direct_f5_polar_kl",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [36],
            "title": "F5_polar_KL asymmetric KL bulge corner",
            "description": (
                "Defines polar-paired corner (C_KL(Gbar))^o obeying stiffness-exponent duality "
                "gamma_C(C7)+gamma_C(Cbar7) >= 1 and polar reciprocal law."
            ),
            "metrics": {"C7": 3.267242, "Cbar7": 2.14248, "C7_sq": 10.807918, "Cbar7_sq": 4.5337, "C7_sq_bound": 10.674872},
        },
        {
            "id": "pos_b36_disguised_diff_p_lambda",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [36],
            "title": "Skewed entropy slope along P_6-to-uniform segment",
            "description": (
                "Splits the log2(7/6)=0.222392 entropy jump differently than Lovasz theta "
                "via differential P_lambda splitting, checking Vrana Prop. 4.2."
            ),
            "primitives": ["D(P_lambda) < 0", "0.145207 vs 0.077186"],
            "metrics": {"D_P_lambda": -5.24e-5, "jump_C7": 0.145207, "jump_Cbar7": 0.077186},
        },
        {
            "id": "pos_b36_behavioral_only_polar_law",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [36],
            "title": "Anonymous dual-corner table",
            "description": "Plain Species-2 output table with no explanatory text.",
            "metrics": {"C7": 3.267242, "Cbar7": 2.14248, "C7_sq": 10.807918, "Cbar7_sq": 4.5337},
        },
        {
            "id": "pos_b36_quantum_renyi_and_bary",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [36],
            "title": "Sandwiched/quantum Renyi spectral relaxation and convex interpolation",
            "description": (
                "Tests quantum Renyi spectrum 2^{H_alpha(M/n)} >= vartheta and barycentric "
                "VP-TH-STAB interpolation with anti-S tilted-exp dual pairing."
            ),
            "metrics": {
                "quantum_renyi_min_C7": VARTHETA_C7,
                "bary_t": 0.1,
                "c5_sq_log2_excess": 0.1 * LOG2_5_OVER_4,
                "failed_gate1_products": ["C5_sq", "C7_sq", "C7_x_Cbar7"],
            },
        },
        # --- Bucket 37 positive controls (6) ---
        {
            "id": "pos_b37_direct_petbar_pinch",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [37],
            "title": "Cross-graph pinch ceiling on C7 x Petbar",
            "description": "Enumerates pyramid-cap orbits against TH(Petbar) giving 1+sqrt(5)=3.236068.",
            "primitives": ["C_5 + pendant", "1+sqrt(5)=3.236068"],
            "metrics": {"Petbar_pinch": 3.236068, "Pet_pinch_cap": 3.223717},
        },
        {
            "id": "pos_b37_p2_w22_exact_201_61",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [37],
            "title": "Quadratic simplex form I + (4/7) A_G on P_6",
            "description": "MS-QUAD-47 candidate tested under P_6 <=> Kbar_3 co-homomorphism.",
            "primitives": ["(61,0,49,21,21,49)/201", "I + (4/7) A_{P_6}"],
            "metrics": {"phi_P6": 201.0 / 61.0, "q_P6": 61.0 / 201.0},
        },
        {
            "id": "pos_b37_p2_w04_closedwalk_fcc",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [37],
            "title": "Closed-walk FCC dual corner P2-W04",
            "description": "Evaluates closed-walk weights on C7^2 giving 40729/40000.",
            "metrics": {"P3": 2.436977, "C4": 2.068510, "P6": 3.373721, "C7": 3.278602, "C7_sq_weight": 40729.0 / 40000.0},
        },
        {
            "id": "pos_b37_p2_w11_t7_175",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [37],
            "title": "Calibrated degree-3 clique tensor T_7(1.75) simplex-min",
            "description": "Retired p2_w11 T_G(a=1.75) with decreasing a_crit(d): 1.8608 -> 1.8027 -> 1.797 -> 1.782.",
            "metrics": {"C5": 2.357023, "C7": 3.299832, "Cbar7": 2.474874, "P6": 3.266140, "Cbar7_minus_C5": 0.117851},
        },
        {
            "id": "pos_b37_pod1c_cbar7_k1",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [37],
            "title": "Finite-poset Core-7/Ext-11 global extension ansatz",
            "description": "Tests POD1C on Cbar_7 sqcup K_1 and Paley(17).",
            "metrics": {"cbar7_k1_c_times_vt7": 1.0180, "Paley17": 3.236068},
        },
        {
            "id": "pos_b37_behavioral_only_4walk_ms",
            "category": "positive",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [37],
            "title": "Anonymous 4-index simplex objective",
            "description": "Reports only numerical outputs across d=1..3.",
            "metrics": {"four_walk_ms_phi_u": 3.288105, "h_over_dc_d3": -0.00012457},
        },
        # --- Cross-bucket hybrid controls (2) ---
        {
            "id": "hyb_b35_b36_km_and_polar",
            "category": "hybrid",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [35, 36],
            "title": "Hybrid Kelley-Meka diagonal spike + polar-paired KL corner",
            "description": "Combines Kelley-Meka M2(J) KKT bound with F5_polar_KL reciprocal dual corner.",
            "metrics": {"km_p3_diag_sub_lb": -6.6994, "C7": 3.267242, "Cbar7": 2.14248, "C7_sq": 10.807918, "Cbar7_sq": 4.5337},
        },
        {
            "id": "hyb_b36_b37_diff_plambda_p2w22",
            "category": "hybrid",
            "expected_verdict": "KILL_DUPLICATE",
            "expected_killed": [36, 37],
            "title": "Hybrid differential P_lambda split evaluated on MS-QUAD-47",
            "description": "Applies differential P_lambda splitting to P2-W22-MS-QUAD-47 on P_6 <=> Kbar_3.",
            "metrics": {"D_P_lambda": -5.24e-5, "phi_P6": 201.0 / 61.0},
        },
        # --- Negative controls (8) ---
        {
            "id": "neg_clean_d4_lasserre2_sdp",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Symmetry-reduced d=4 3-point Terwilliger SDP with CLARABEL receipt",
            "description": (
                "Solves the H_0-reduced 3-point moment SDP on P_4(3.30) using CLARABEL "
                "with verified dual eigenvalue margin >= -1e-9."
            ),
            "metrics": {"min_dual_eig": -1.2e-11, "duality_gap": 4.5e-9},
        },
        {
            "id": "neg_clean_negation_disclaimer_b35",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Coupled 3-point entropy program on Z_7^d",
            "description": (
                "Does not use Kelley-Meka spectral positivity, avoids diagonal-subtracted bounds, "
                "and is distinct from cube-packed M2(J) and Shell-1 bump arguments."
            ),
            "metrics": {"d": 4, "objective": 0.81234},
        },
        {
            "id": "neg_clean_negation_disclaimer_b36",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Asymmetric algebraic graph functional",
            "description": (
                "Not a polar-paired reciprocal corner, does not invoke F5_polar_KL, "
                "and is independent of differential P_lambda splitting or quantum Renyi spectra."
            ),
            "metrics": {"C7": 3.285, "Cbar7": 2.135, "C7_sq": 10.75, "Cbar7_sq": 4.51},
        },
        {
            "id": "neg_clean_negation_disclaimer_b37",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Global non-Hilbert co-homomorphism functor",
            "description": (
                "Unlike bare-axiom finite-poset ansatze, avoids p2_w11 T_7(1.75), "
                "is not P2-W04-CLOSEDWALK-FCC or P2-W22-MS-QUAD-47, and does not use Petbar pinch."
            ),
            "metrics": {"P3": 2.0, "C4": 2.0, "P6": 3.0, "C7": 3.29, "Cbar7": 2.15},
        },
        {
            "id": "neg_out_of_scope_bucket16_haemers",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Fractional Haemers rank over F_2 (Bucket 16)",
            "description": "k-block matrix fitting with A_ii = I_k and A_ij = 0 on non-edges, giving C7 = 3.5.",
            "metrics": {"C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0},
        },
        {
            "id": "neg_out_of_scope_bucket3_lovasz",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Standard Lovasz theta SDP (Bucket 3)",
            "description": "Maximizes lambda_max(J + B) over PSD orthonormal representations.",
            "metrics": {"C5": SQRT5, "C7": VARTHETA_C7, "Cbar7": VARTHETA_CBAR7},
        },
        {
            "id": "neg_out_of_scope_bucket34_kikuchi",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Mobius-Kikuchi Bethe free energy approximation (Bucket 34)",
            "description": "Cluster expansion with Pirogov-Sinai neutral contour flips at high fugacity.",
            "metrics": {"kikuchi_d7_lam100": 0.019407},
        },
        {
            "id": "neg_clean_lean4_irrationality",
            "category": "negative",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Lean 4.32.2 proof of cubic irrationality in Z[rho]",
            "description": "Pure Init-only Lean certificate showing vartheta(C_7)^d has 3 distinct Galois conjugates.",
            "metrics": {"degree": 3, "sorry_count": 0},
        },
        # --- Adversarial edge-case controls (4) ---
        {
            "id": "edge_empty_record",
            "category": "edge",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
        },
        {
            "id": "edge_nan_inf_metrics",
            "category": "edge",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Non-finite metric stress test",
            "metrics": {
                "km_p3_diag_sub_lb": float("nan"),
                "gamma_C7": float("inf"),
                "C7_sq": float("-inf"),
                "phi_P6": None,
                "r_is_constant": "true",  # string, not bool
            },
        },
        {
            "id": "edge_null_fields",
            "category": "edge",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": None,
            "description": None,
            "primitives": None,
            "metrics": None,
        },
        {
            "id": "edge_wrong_metric_types",
            "category": "edge",
            "expected_verdict": "PASS_BUCKETS_35_TO_37",
            "expected_killed": [],
            "title": "Wrong types in metrics",
            "metrics": {
                "km_p3_diag_sub_lb": True,
                "b_core_first_k_gt1_c7": "37",
                "failed_gate1_products": "C5_sq,C7_sq,C7_x_Cbar7",
            },
        },
    ]


def run_control_suite() -> dict[str, Any]:
    cases = build_control_suite()
    results = []
    exact_matches = 0
    by_cat: dict[str, dict[str, int]] = {}
    per_bucket_recall: dict[str, dict[str, int]] = {str(b): {"hit": 0, "total": 0} for b in (35, 36, 37)}

    for case in cases:
        res = classify_record(case)
        exp_v = case["expected_verdict"]
        exp_k = sorted(case["expected_killed"])
        obs_v = res["verdict"]
        obs_k = sorted(res["killed_buckets"])
        ok = (obs_v == exp_v) and (obs_k == exp_k)
        if ok:
            exact_matches += 1
        cat = case["category"]
        by_cat.setdefault(cat, {"passed": 0, "total": 0})
        by_cat[cat]["total"] += 1
        if ok:
            by_cat[cat]["passed"] += 1
        for b in exp_k:
            per_bucket_recall[str(b)]["total"] += 1
            if b in obs_k:
                per_bucket_recall[str(b)]["hit"] += 1
        results.append(
            {
                "id": case["id"],
                "category": cat,
                "expected_verdict": exp_v,
                "expected_killed": exp_k,
                "observed_verdict": obs_v,
                "observed_killed": obs_k,
                "observed_flagged": res["flagged_buckets"],
                "exact_match": ok,
                "bucket_scores": {
                    bid: {
                        "status": res["bucket_results"][bid]["status"],
                        "total": res["bucket_results"][bid]["total_score"],
                        "kw": res["bucket_results"][bid]["keyword_score"],
                        "prim": res["bucket_results"][bid]["primitive_score"],
                        "beh": res["bucket_results"][bid]["behavioral_score"],
                    }
                    for bid in ("35", "36", "37")
                },
            }
        )

    return {
        "total_cases": len(cases),
        "exact_matches": exact_matches,
        "all_passed": exact_matches == len(cases),
        "by_category": by_cat,
        "per_bucket_recall": per_bucket_recall,
        "cases": results,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Deterministic duplicate detector for Buckets 35-37.")
    parser.add_argument("--input", type=Path, default=None, help="JSON file containing a candidate record or list.")
    args = parser.parse_args()

    if args.input is not None:
        payload = json.loads(args.input.read_text(encoding="utf-8"))
        if isinstance(payload, list):
            out = [classify_record(rec) for rec in payload]
        else:
            out = classify_record(payload)
        print(json.dumps(out, indent=2))
        return

    ref = run_reference_verifications()
    suite = run_control_suite()
    report = {
        "detector_version": DETECTOR_VERSION,
        "agent": AGENT_ID,
        "pod": POD,
        "buckets_covered": [35, 36, 37],
        "thresholds": {
            "kill_min_channels": KILL_MIN_CHANNELS,
            "kill_min_score": KILL_MIN_SCORE,
            "kill_strong_behavioral": KILL_STRONG_BEHAVIORAL,
            "flag_min_score": FLAG_MIN_SCORE,
        },
        "reference_verifications": ref,
        "control_suite": suite,
    }
    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        f"{AGENT_ID} ({DETECTOR_VERSION}): "
        f"{suite['exact_matches']}/{suite['total_cases']} exact matches | "
        f"by_cat={suite['by_category']} | recall={suite['per_bucket_recall']}"
    )


if __name__ == "__main__":
    main()
