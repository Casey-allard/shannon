#!/opt/homebrew/opt/python@3.15/bin/python3
"""Unified Round-2 AGY sync aggregator for p6_r2_lead.

Scans runs/round2_agy/ ONLY (with explicit guardrails refusing protected paths
such as runs/round2/ and skipping symlinks that escape the scan root).

Collects:
  1. All submission.json files + contract/roster checks (24+16+28+28+24+24=144)
  2. All manifest.json, gate_result_sync_r2.json, and gate_result.json files
     + Gate v8 checks (Python 3.15 pin, AST hardcoding, CLARABEL receipt,
     Species 1/2 flags, self-run vs sync-rerun diffs, duplicate candidate_ids)
  3. All *.lean files (static sorry/admit/axiom/Mathlib scan) and Lean audit logs
  4. Pod 4 witness catalog (record codes, Gate v8 counterexamples, JSON summaries,
     SHA-256 deduplication)
  5. Buckets 1-37 + 3 new Round-2 exclusions + retired p2_w11 duplicate flags,
     distinguishing active candidate overlaps from informational/refutation hits

Pure Python standard library; zero third-party dependencies.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

AGGREGATOR_VERSION = "round2-agy-agg/1.0"
EXPECTED_GATE_VERSION = "2026-12-20-v8"
EXPECTED_PYTHON_MARKER = "python@3.15"
MAX_BUCKET_ID = 37
MAX_HASH_BYTES = 50 * 1024 * 1024

EXPECTED_PODS: dict[str, int] = {
    "pod1_transplant": 24,
    "pod2_vrana": 16,
    "pod3_globald": 28,
    "pod4_witness": 28,
    "pod5_lean": 24,
    "pod6_redteam": 24,
}
POD1_SUBTEAMS: dict[str, int] = {
    "g1_global_positivity": 6,
    "g2_asymmetric_cones": 6,
    "g3_growing_level_algebra": 6,
    "g4_hyperbolic_and_torus": 6,
}

ALLOWED_STATUSES: set[str] = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}
INFORMATIONAL_STATUSES: set[str] = {"refuted", "killed"}
REQUIRED_SUBMISSION_KEYS: set[str] = {
    "agent",
    "pod",
    "claim",
    "status",
    "is_candidate",
    "scripts",
    "outputs",
    "files",
    "falsifier",
    "closed_bucket_check",
}
SPECIES2_REQUIRED_KEYS: tuple[str, ...] = (
    "K_2",
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Cbar9",
    "C13",
    "Pet",
    "Petbar",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C9_sq",
    "C7_x_Cbar7",
)

DUAL_EIG_MIN = -1e-9
EQ_RESIDUAL_MAX = 1e-8
DUALITY_GAP_MAX = 1e-7

# Authoritative Bucket 1-37 names:
#   1-28: checks/exclusion_buckets.json & MASTER_OBSTRUCTION_MAP_2026-12-20.md §2
#  29-37: MASTER_OBSTRUCTION_MAP_2026-12-20.md §8
BUCKETS_1_37: dict[int, str] = {
    1: "Volume / Nonnegative Packing",
    2: "GL-Invariant / Rank / Haemers / CVZ",
    3: "Hilbert-Space / PSD / Orthogonal Rep",
    4: "Banach-Space / Operator-Norm Extensions",
    5: "Krein-Space alpha = 0 Relaxation",
    6: "Higher-Degree Polynomial & Tensor Cones",
    7: "Entropic / Chain-Rule / Non-Shannon",
    8: "Characteristic-p P_3 Slice Rank",
    9: "Fourier Hypercontractivity & Motzkin-Straus N(e)^{tensor d} Saddle",
    10: "Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm",
    11: "Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d",
    12: "Low-Order (U^2) Cauchy-Schwarz Additive Energy",
    13: "Schatten-p Pinching & l_p-Bessel (p < 2)",
    14: "Clique 3-Tensor Functor T_G^(3)(c)",
    15: "Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz",
    16: "Fractional / Non-Commutative Haemers H_f^F",
    17: "Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias",
    18: "Multi-Mode Bohr-Set Dichotomy",
    19: "2^d-Cube Hole-Counting / Parity Defect",
    20: "l_infinity & Degree-2 / Shor Optimal-Face Booleanity",
    21: "Pure g-Parseval Water-Filling",
    22: "Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage",
    23: "Non-Convex Schatten-p Quasi-Norm (0 < p < 1) on Fitting Matrices",
    24: "Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors",
    25: "Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero",
    26: "UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-alpha Cuts",
    27: "Fixed-Level Terwilliger / Lasserre-k Hierarchy",
    28: "C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, & Lee-Yang Zeros",
    29: "Non-Hermitian CB / Paulsen gamma_2 / Haagerup Tensor Norm / N_{p,q} / M_k-Amplified Schur & Kosaki Collapse",
    30: "Signed/Chiral/MPS Clique & P_3 k-Tensor Diagonal-Slice Haemers Floor, M^k Collapse, minrk_tdet, & Hasse-Multiplicity CLP/CNS",
    31: "Ordered Degree-3 & Intermediate H <= S_4 Degree-4 Factorization Gauge Dichotomy",
    32: "Non-Self-Dual Homogeneous/Power/Exp Cones, Octonionic/Associative Algebras, & QI Monotones",
    33: "Banach Ideal Sign-Flip Pinching / Pietsch pi_p, Nonlinear p-Hoffman / Lumer-Bauer, Continuous-Torus Rearrangement, & Hyperbolic Pencil Lock",
    34: "Non-Perturbative Hard-Core Cluster Expansions, Pirogov-Sinai Neutral Flips, Kikuchi/Bethe/TRW/GTZ, & Bethe-Hessian Instability",
    35: "Kelley-Meka Diagonal-Spike Dominance, Cube-Packed M2(J) KKT Floor, Lovasz Shell-1 Bump, & Constant-r P_d(vartheta) Collapse",
    36: "Asymmetric Entropic / Renyi / Tilted-Dual / Polar-Paired Reciprocal Law & Differential P_lambda Splitting",
    37: "Bare-Axiom Poset Non-Pinning, Cross-Graph Pinch Ceiling (Petbar), & Gate-v7 Kills (p2_w11, P2-W04, P2-W22, 4-walk MS)",
}

# Auto-rejected family patterns -> associated bucket IDs and label.
AUTO_REJECT_PATTERNS: list[tuple[str, list[int], re.Pattern[str]]] = [
    (
        "fixed_level_lasserre_terwilliger_sdp",
        [27],
        re.compile(r"\bfixed[- ]level\s+(?:lasserre|terwilliger|sos)\b", re.IGNORECASE),
    ),
    (
        "l2_hilbert_psd_relaxation",
        [3],
        re.compile(r"\b(?:l_?2|ell_?2|hilbert[- ]space|psd\s+relaxation|orthogonal\s+rep(?:resentation)?)\b", re.IGNORECASE),
    ),
    (
        "field_submodular_haemers_rank",
        [2, 16],
        re.compile(r"\b(?:fractional\s+haemers|submodular\s+haemers|h_f\^?f|field\s+haemers\s+rank)\b", re.IGNORECASE),
    ),
    (
        "degree2_rlt_shor_lp",
        [20, 25],
        re.compile(r"\b(?:deg(?:ree)?[- ]?2\s+(?:rlt|shor)|rlt[- ]?2\s*\+?\s*shor)\b", re.IGNORECASE),
    ),
    (
        "scalar_3tensor_functor",
        [14, 24],
        re.compile(r"\bscalar\s+(?:strong[- ]product\s+)?3[- ]?tensor\s+functor\b", re.IGNORECASE),
    ),
]

# Bucket-level keyword patterns focusing especially on Buckets 29-37 + common duplicates.
BUCKET_KEYWORD_PATTERNS: list[tuple[int, re.Pattern[str]]] = [
    (29, re.compile(r"\b(?:paulsen\s+gamma_?2|haagerup\s+tensor|kosaki|bp\(2,\s*n\)|m_k[- ]amplified\s+schur|n_\{?p,q\}?|cb[- ]norm\s+schur)\b", re.IGNORECASE)),
    (30, re.compile(r"\b(?:diagonal[- ]slice\s+haemers|minrk_\{?tdet\}?|multiplicity[- ]clp|hasse[- ]multiplicity|obc\s+1d\s+mps|chiral\s+clique3)\b", re.IGNORECASE)),
    (31, re.compile(r"\b(?:ordered\s+deg(?:ree)?[- ]?3|swap_23|a2_zsum|split[- ]3\s+cone|h\s*<=\s*s_4)\b", re.IGNORECASE)),
    (32, re.compile(r"\b(?:vinberg\s+cone|v\(m,\s*r\)|k_\{?\\?exp\}?|max[- ]rains|octonion(?:ic)?\s+minrk|fw_2\^\*|loc\^\(0\)|sage[- ]3)\b", re.IGNORECASE)),
    (33, re.compile(r"\b(?:sign[- ]flip\s+pinching|pietsch\s+pi_?p|p[- ]hoffman|lumer[- ]bauer|barthe\s+limit|talagrand\s+t_?2|riesz\s+rearrangement)\b", re.IGNORECASE)),
    (34, re.compile(r"\b(?:pirogov[- ]sinai|bethe[- ]hessian|kikuchi\s+free\s+energy|mayer\s+cluster|bregman[- ]minc|trw\s+bound|gtz\s+bound)\b", re.IGNORECASE)),
    (35, re.compile(r"\b(?:kelley[- ]meka|diag(?:onal)?[- ]spike|m2\(j\)\s+kkt|shell[- ]1\s+bump|constant[- ]r\s+collapse)\b", re.IGNORECASE)),
    (36, re.compile(r"\b(?:f5_polar_kl|polar[- ]paired\s+reciprocal|polar[- ]reciprocal|anti[- ]s\s+tilted|quantum\s+renyi\s+spectrum)\b", re.IGNORECASE)),
    (37, re.compile(r"\b(?:poset\s+non[- ]pinning|4[- ]walk\s+ms|p2[-_ ]w04|p2[-_ ]w22|p2[-_ ]w11)\b", re.IGNORECASE)),
]

# 3 NEW Round-2 Exclusions + retired p2_w11 seat.
NEW_EXCLUSIONS: list[tuple[str, str, re.Pattern[str]]] = [
    (
        "EXCLUSION_1_POD1C_GLOBAL",
        "POD1C-FINITE-POSET-ANSATZ global extension (refuted at 8 vertices: Cbar_7 sqcup K_1 gives 1.0180 > 1; Paley(17) hits 1+sqrt(5))",
        re.compile(r"\b(?:pod1c[-_ ]finite[-_ ]poset[-_ ]ansatz|pod1c[-_ ]global|finite[-_ ]poset[-_ ]ansatz)\b", re.IGNORECASE),
    ),
    (
        "EXCLUSION_2_SHEARER_TC_1118",
        "Finite-order k-body Shearer on cube-injection U = X - V mod 7 (T4-SHEARER-TC-1118, blind for all k < d, ceiling >= 3.419)",
        re.compile(r"\b(?:t4[-_ ]shearer[-_ ]tc[-_ ]1118|k[- ]body\s+shearer.*cube[- ]injection|u\s*=\s*x\s*-\s*v\s*mod\s*7)\b", re.IGNORECASE),
    ),
    (
        "EXCLUSION_3_P3D_LOCAL_PHI",
        "Single-vertex P_3^d local Lovasz-field Phi_I(x) (no variance floor: min|Phi-1| <= 3.24e-7 by d=10)",
        re.compile(r"\b(?:single[- ]vertex\s+p_?3\^?\{?d\}?\s+local\s+lovasz|p_?3\^?d\s+local\s+lovasz[- ]field|local\s+lovasz[- ]field\s+phi_i)\b", re.IGNORECASE),
    ),
    (
        "RETIRED_P2_W11",
        "Retired p2_w11 (T_7(1.75)) bifurcation seat (killed under Gate v7/v8: P_6=3.266140>3, Cbar_7>C_5, Cbar_9>Cbar_7)",
        re.compile(r"\b(?:p2[-_ ]w11|t_?7\(\s*1\.75\s*\))\b", re.IGNORECASE),
    ),
]

SELF_KILL_PATTERN = re.compile(
    r"\b(?:killed\s+as\s+duplicate|duplicate\s+of\s+bucket|auto[- ]?rejected|retired\s+seat)\b",
    re.IGNORECASE,
)

# Protected path fragments that MUST NEVER be scanned.
FORBIDDEN_DIR_NAMES: set[str] = {
    "round2",
    "ShannonC7",
    "papers",
    "memory",
    "02_discovery_stages",
    "05_exact_theta_stages",
}

LEAN_FORBIDDEN_PATTERNS: dict[str, re.Pattern[str]] = {
    "sorry": re.compile(r"\bsorry\b"),
    "admit": re.compile(r"\badmit\b"),
    "axiom_decl": re.compile(r"^\s*(?:private\s+|noncomputable\s+)*axiom\s+\S+", re.MULTILINE),
    "unsafe": re.compile(r"\bunsafe\b"),
    "implemented_by": re.compile(r"@\[implemented_by\b"),
    "extern": re.compile(r"@\[extern\b"),
    "import_mathlib": re.compile(r"^\s*import\s+Mathlib\b", re.MULTILINE),
}

LEAN_AXIOM_LINE_RE = re.compile(r"depends on axioms:\s*\[([^\]]*)\]", re.IGNORECASE)
LEAN_SORRY_LOG_RE = re.compile(r"(?:declaration uses 'sorry'|warning:.*sorry)", re.IGNORECASE)
LEAN_ERROR_LOG_RE = re.compile(r"(?:^|\s)error(?:\([^)]*\))?:", re.IGNORECASE | re.MULTILINE)
LEAN_WARNING_LOG_RE = re.compile(r"(?:^|\s)warning(?:\([^)]*\))?:", re.IGNORECASE | re.MULTILINE)

COUNTEREXAMPLE_KEYWORDS: dict[str, re.Pattern[str]] = {
    "C9_sq": re.compile(r"c_?9.*(?:sq|2|18)", re.IGNORECASE),
    "C11_sq": re.compile(r"c_?11.*(?:sq|2)", re.IGNORECASE),
    "C13_sq": re.compile(r"c_?13.*(?:sq|2|39)", re.IGNORECASE),
    "P6": re.compile(r"(?:^|[^a-z0-9])p_?6(?:[^a-z0-9]|$)", re.IGNORECASE),
    "Cbar9": re.compile(r"c_?bar_?9", re.IGNORECASE),
    "K2": re.compile(r"(?:^|[^a-z0-9])k_?2(?:[^a-z0-9]|$)", re.IGNORECASE),
    "Petbar": re.compile(r"pet_?bar", re.IGNORECASE),
    "Cbar7_sqcup_K1": re.compile(r"(?:cbar_?7.*k_?1|8[-_ ]?vert)", re.IGNORECASE),
    "Paley17": re.compile(r"paley[-_ ]?17", re.IGNORECASE),
    "G27": re.compile(r"(?:^|[^a-z0-9])g_?27(?:[^a-z0-9]|$)", re.IGNORECASE),
}

RECORD_CODE_RE = re.compile(
    r"(?:^|[^a-z0-9])d[_=]?(?P<dim>[4-8])(?:[^a-z0-9].{0,24}?)(?:m[_=]?)?(?P<size>103|108|314|315|343|367|942|980|1109|1118|2401|2746|3565|3670|3674|3686|10633|10976|12111|12119|12127|12143)(?:[^0-9]|$)",
    re.IGNORECASE,
)


def _finite_number(x: object) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _load_json(path: Path) -> tuple[Any | None, str | None]:
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:  # noqa: BLE001 - report every unreadable JSON
        return None, f"{type(exc).__name__}: {exc}"


def _is_contained_file(path: Path, root: Path) -> bool:
    try:
        resolved = path.resolve(strict=True)
    except OSError:
        return False
    return resolved.is_file() and resolved.is_relative_to(root)


def _safe_walk_files(root: Path) -> list[Path]:
    """Return sorted regular files strictly inside root, never following escaping symlinks."""
    out: list[Path] = []
    root_resolved = root.resolve()
    stack: list[Path] = [root_resolved]
    seen_dirs: set[Path] = {root_resolved}
    while stack:
        cur = stack.pop()
        try:
            entries = sorted(cur.iterdir(), key=lambda p: p.name)
        except OSError:
            continue
        for entry in entries:
            if entry.name == "__pycache__":
                continue
            if entry.is_symlink():
                try:
                    target = entry.resolve(strict=True)
                except OSError:
                    continue
                if not target.is_relative_to(root_resolved):
                    continue
                if target.is_dir():
                    if target not in seen_dirs:
                        seen_dirs.add(target)
                        stack.append(target)
                elif target.is_file():
                    out.append(entry)
                continue
            if entry.is_dir():
                resolved_dir = entry.resolve()
                if resolved_dir.is_relative_to(root_resolved) and resolved_dir not in seen_dirs:
                    seen_dirs.add(resolved_dir)
                    stack.append(resolved_dir)
            elif entry.is_file():
                out.append(entry)
    out.sort(key=lambda p: p.relative_to(root_resolved).as_posix())
    return out


def _validate_round_dir(round_dir: Path, *, allow_custom_name: bool) -> Path:
    resolved = round_dir.resolve()
    parts = set(resolved.parts)
    if resolved.name == "round2":
        raise ValueError(f"Refusing to scan protected directory: {resolved}")
    forbidden_hits = parts & FORBIDDEN_DIR_NAMES
    if forbidden_hits and not allow_custom_name:
        raise ValueError(f"Refusing to scan path containing protected segment(s) {sorted(forbidden_hits)}: {resolved}")
    if "round2" in parts:
        raise ValueError(f"Refusing to scan inside protected runs/round2/: {resolved}")
    if not allow_custom_name and resolved.name != "round2_agy":
        raise ValueError(
            f"Expected scan root named 'round2_agy', got {resolved!r} "
            "(pass --allow-custom-root for synthetic dry-run fixtures)"
        )
    if not resolved.is_dir():
        raise FileNotFoundError(f"Scan root does not exist or is not a directory: {resolved}")
    return resolved


def _rel_posix(path: Path, root: Path) -> str:
    return path.resolve().relative_to(root).as_posix()


def _pod_and_subteam(rel_parts: tuple[str, ...]) -> tuple[str | None, str | None]:
    pod = rel_parts[0] if rel_parts and rel_parts[0] in EXPECTED_PODS else None
    subteam = None
    if "subteams" in rel_parts:
        idx = rel_parts.index("subteams")
        if idx + 1 < len(rel_parts):
            subteam = rel_parts[idx + 1]
    elif pod == "pod1_transplant":
        for part in rel_parts[1:]:
            if part in POD1_SUBTEAMS:
                subteam = part
                break
    return pod, subteam


def _strip_lean_comments(source: str) -> str:
    """Remove Lean line comments (-- ...) and nested block comments (/- ... -/)."""
    out: list[str] = []
    i = 0
    n = len(source)
    block_depth = 0
    while i < n:
        if block_depth > 0:
            if source[i : i + 2] == "/-":
                block_depth += 1
                i += 2
            elif source[i : i + 2] == "-/":
                block_depth -= 1
                i += 2
            else:
                if source[i] == "\n":
                    out.append("\n")
                i += 1
            continue
        if source[i : i + 2] == "/-":
            block_depth = 1
            i += 2
            continue
        if source[i : i + 2] == "--":
            while i < n and source[i] != "\n":
                i += 1
            continue
        out.append(source[i])
        i += 1
    return "".join(out)


def _check_clarabel_receipt(receipt: object) -> dict[str, Any]:
    if not isinstance(receipt, dict):
        return {"present": False, "valid": False, "reason": "missing or non-object solver_receipt"}
    solver_name = str(receipt.get("solver", "")).strip().upper()
    status = str(receipt.get("status", "")).strip().lower()
    min_eig = receipt.get("min_dual_eig")
    eq_res = receipt.get("max_eq_residual")
    gap = receipt.get("duality_gap")
    reasons: list[str] = []
    if solver_name != "CLARABEL":
        reasons.append(f"solver={solver_name!r} != 'CLARABEL'")
    if status != "optimal":
        reasons.append(f"status={status!r} != 'optimal'")
    if not (_finite_number(min_eig) and float(min_eig) >= DUAL_EIG_MIN):
        reasons.append(f"min_dual_eig={min_eig!r} < {DUAL_EIG_MIN:g}")
    if not (_finite_number(eq_res) and 0.0 <= float(eq_res) <= EQ_RESIDUAL_MAX):
        reasons.append(f"max_eq_residual={eq_res!r} not in [0, {EQ_RESIDUAL_MAX:g}]")
    if not (_finite_number(gap) and 0.0 <= float(gap) <= DUALITY_GAP_MAX):
        reasons.append(f"duality_gap={gap!r} not in [0, {DUALITY_GAP_MAX:g}]")
    return {
        "present": True,
        "valid": len(reasons) == 0,
        "solver": solver_name,
        "status": status,
        "min_dual_eig": min_eig,
        "max_eq_residual": eq_res,
        "duality_gap": gap,
        "reasons": reasons,
    }


def _scan_text_for_exclusions(
    text: str,
    *,
    declared_buckets: list[int],
    is_candidate: bool,
    status: str | None,
    source_path: str,
    pod: str | None,
    agent: str | None,
) -> list[dict[str, Any]]:
    flags: list[dict[str, Any]] = []
    declared_set = set(declared_buckets)
    informational = (not is_candidate) and (status in INFORMATIONAL_STATUSES or status == "proved (Lean)")

    if SELF_KILL_PATTERN.search(text):
        flags.append(
            {
                "kind": "self_declared_duplicate_or_retired",
                "rule": "SELF_KILL",
                "bucket_ids": sorted(declared_set),
                "severity": "info",
                "path": source_path,
                "pod": pod,
                "agent": agent,
                "is_candidate": is_candidate,
                "status": status,
            }
        )

    for family_name, b_ids, pat in AUTO_REJECT_PATTERNS:
        m = pat.search(text)
        if m:
            unattested = sorted(set(b_ids) - declared_set)
            flags.append(
                {
                    "kind": "auto_rejected_family",
                    "rule": family_name,
                    "match": m.group(0),
                    "bucket_ids": b_ids,
                    "unattested_bucket_ids": unattested if declared_buckets else b_ids,
                    "severity": "info" if informational else ("high" if is_candidate else "medium"),
                    "path": source_path,
                    "pod": pod,
                    "agent": agent,
                    "is_candidate": is_candidate,
                    "status": status,
                }
            )

    for b_id, pat in BUCKET_KEYWORD_PATTERNS:
        m = pat.search(text)
        if m:
            flags.append(
                {
                    "kind": "bucket_29_37_overlap",
                    "rule": f"BUCKET_{b_id}",
                    "bucket_name": BUCKETS_1_37[b_id],
                    "match": m.group(0),
                    "bucket_ids": [b_id],
                    "attested": b_id in declared_set,
                    "severity": "info" if informational else ("high" if (is_candidate and b_id not in declared_set) else "medium"),
                    "path": source_path,
                    "pod": pod,
                    "agent": agent,
                    "is_candidate": is_candidate,
                    "status": status,
                }
            )

    for exc_id, desc, pat in NEW_EXCLUSIONS:
        m = pat.search(text)
        if m:
            flags.append(
                {
                    "kind": "round2_new_exclusion_or_retired",
                    "rule": exc_id,
                    "description": desc,
                    "match": m.group(0),
                    "bucket_ids": [37] if exc_id == "RETIRED_P2_W11" else [],
                    "severity": "info" if informational else ("high" if is_candidate else "medium"),
                    "path": source_path,
                    "pod": pod,
                    "agent": agent,
                    "is_candidate": is_candidate,
                    "status": status,
                }
            )
    return flags


def _extract_declared_buckets(raw: object) -> tuple[list[int], list[Any]]:
    valid: list[int] = []
    invalid: list[Any] = []
    if not isinstance(raw, list):
        return valid, [raw] if raw is not None else []
    for item in raw:
        if isinstance(item, int) and not isinstance(item, bool) and 1 <= item <= MAX_BUCKET_ID:
            valid.append(item)
        else:
            invalid.append(item)
    return sorted(set(valid)), invalid


def _summarize_gate_file(gate_path: Path, root: Path, expected_cid: str | None) -> dict[str, Any]:
    data, err = _load_json(gate_path)
    rel = _rel_posix(gate_path, root)
    if err or not isinstance(data, dict):
        return {"path": rel, "readable": False, "error": err or "not a JSON object", "passed": False}

    raw_out = data.get("raw_output") if isinstance(data.get("raw_output"), dict) else {}
    ast_audit = data.get("ast_audit") if isinstance(data.get("ast_audit"), dict) else {}
    py_exe = str(data.get("python_executable", ""))
    checks = data.get("checks") if isinstance(data.get("checks"), list) else []
    check_map = {c.get("id"): c for c in checks if isinstance(c, dict) and isinstance(c.get("id"), str)}

    species = data.get("species")
    receipt_info: dict[str, Any] | None = None
    if ast_audit.get("imports_cvxpy") or "solver_receipt" in raw_out or "solver.clarabel_certified_receipt" in check_map:
        receipt_info = _check_clarabel_receipt(raw_out.get("solver_receipt"))

    values_dict = raw_out.get("values") if isinstance(raw_out.get("values"), dict) else {}
    species2_missing = sorted(k for k in SPECIES2_REQUIRED_KEYS if k not in values_dict) if species == "species2" else []

    species1_flags = None
    if species == "species1":
        species1_flags = {
            "c5_control_present": check_map.get("species1.c5_control_present", {}).get("passed"),
            "c5_null_separation": check_map.get("species1.c5_null_separation", {}).get("passed"),
            "is_certified_all_coords": raw_out.get("is_certified_all_coords"),
            "assumes_irrational_integer_size": raw_out.get("assumes_irrational_integer_size"),
        }

    return {
        "path": rel,
        "readable": True,
        "gate_version": data.get("gate_version"),
        "is_v8": data.get("gate_version") == EXPECTED_GATE_VERSION,
        "python_executable": py_exe,
        "python_315_pinned": EXPECTED_PYTHON_MARKER in py_exe,
        "candidate_id": data.get("candidate_id"),
        "candidate_id_matches_manifest": (expected_cid is None or data.get("candidate_id") == expected_cid),
        "species": species,
        "passed": data.get("passed") is True,
        "failed_checks": data.get("failed_checks", []),
        "ast_is_hardcoded": ast_audit.get("is_hardcoded"),
        "ast_imports_cvxpy": ast_audit.get("imports_cvxpy"),
        "clarabel_receipt": receipt_info,
        "species2_missing_keys": species2_missing,
        "species1_flags": species1_flags,
    }


def _scan_lean_file(path: Path, root: Path) -> dict[str, Any]:
    rel = _rel_posix(path, root)
    parts = Path(rel).parts
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        return {"path": rel, "readable": False, "error": str(exc)}
    code_only = _strip_lean_comments(text)
    violations: dict[str, int] = {}
    for name, pat in LEAN_FORBIDDEN_PATTERNS.items():
        hits = len(pat.findall(code_only))
        if hits:
            violations[name] = hits
    return {
        "path": rel,
        "readable": True,
        "in_pod5_staging": len(parts) >= 2 and parts[0] == "pod5_lean" and parts[1] == "staging",
        "lines": text.count("\n") + (1 if text and not text.endswith("\n") else 0),
        "bytes": len(text.encode("utf-8")),
        "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest()[:16],
        "theorems": len(re.findall(r"^\s*(?:private\s+|protected\s+)?theorem\s+", code_only, re.MULTILINE)),
        "lemmas": len(re.findall(r"^\s*(?:private\s+|protected\s+)?lemma\s+", code_only, re.MULTILINE)),
        "print_axioms_count": len(re.findall(r"#print\s+axioms\b", code_only)),
        "static_violations": violations,
        "clean_static": len(violations) == 0,
    }


def _is_lean_audit_log(rel_path: str) -> bool:
    p = Path(rel_path)
    name = p.name.lower()
    if p.suffix.lower() not in {".log", ".txt", ".json", ".out"}:
        return False
    if name in {"submission.json", "manifest.json", "gate_result.json", "gate_result_sync_r2.json"}:
        return False
    in_pod5 = "pod5_lean" in p.parts
    has_lean_marker = any(tok in name for tok in ("lean", "compile", "axiom"))
    if has_lean_marker and any(tok in name for tok in ("log", "audit", "compile", "axiom", "report", "summary", "check")):
        return True
    if in_pod5 and any(tok in name for tok in ("audit", "compile", "axiom", "verify")):
        return True
    return False


def _scan_lean_audit_log(path: Path, root: Path) -> dict[str, Any]:
    rel = _rel_posix(path, root)
    rec: dict[str, Any] = {"path": rel, "format": path.suffix.lower().lstrip(".")}
    if path.suffix.lower() == ".json":
        data, err = _load_json(path)
        if err or not isinstance(data, dict):
            rec["readable"] = False
            rec["error"] = err or "not a JSON object"
            return rec
        rec["readable"] = True
        for key in (
            "lean_version",
            "standalone_passed",
            "standalone_total",
            "standalone_rejected",
            "passed",
            "errors",
            "warnings",
            "sorry_count",
            "static_violations",
            "unique_kernel_axioms",
            "unique_axioms",
            "axioms",
            "print_axioms_blocks",
            "files",
        ):
            if key in data:
                rec[key] = data[key]
        return rec
    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError as exc:
        rec["readable"] = False
        rec["error"] = str(exc)
        return rec
    axioms: set[str] = set()
    for match in LEAN_AXIOM_LINE_RE.findall(text):
        for tok in match.split(","):
            tok = tok.strip().strip("'\"")
            if tok:
                axioms.add(tok)
    rec["readable"] = True
    rec["bytes"] = len(text.encode("utf-8"))
    rec["error_lines"] = len(LEAN_ERROR_LOG_RE.findall(text))
    rec["warning_lines"] = len(LEAN_WARNING_LOG_RE.findall(text))
    rec["sorry_mentions"] = len(LEAN_SORRY_LOG_RE.findall(text))
    rec["axioms_reported"] = sorted(axioms)
    rec["clean_log"] = rec["error_lines"] == 0 and rec["sorry_mentions"] == 0
    return rec


def _sha256_file(path: Path) -> str | None:
    try:
        if path.stat().st_size > MAX_HASH_BYTES:
            return None
        h = hashlib.sha256()
        with path.open("rb") as fh:
            for chunk in iter(lambda: fh.read(65536), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return None


def _extract_pod4_witness_info(pod4_files: list[Path], root: Path) -> dict[str, Any]:
    entries: list[dict[str, Any]] = []
    sha_map: dict[str, list[str]] = defaultdict(list)
    counterexample_hits: dict[str, list[str]] = defaultdict(list)
    record_hits: list[dict[str, Any]] = []
    catalogs: list[dict[str, Any]] = []

    for path in pod4_files:
        rel = _rel_posix(path, root)
        low_rel = rel.lower()
        name = path.name.lower()
        if name in {"readme.md", "submission.json", "manifest.json", "gate_result.json", "gate_result_sync_r2.json"}:
            continue
        is_witness_candidate = (
            "/data/" in f"/{low_rel}"
            or any(tok in name for tok in ("witness", "catalog", "counterexample", "record", "flat", "paley", "petbar", "cbar", "c9", "c11", "c13", "g27"))
        )
        if not is_witness_candidate and path.suffix.lower() not in {".txt", ".csv"}:
            continue
        if path.suffix.lower() in {".py", ".sh", ".md", ".lean"}:
            continue

        size_bytes = path.stat().st_size if path.exists() else 0
        sha = _sha256_file(path)
        short_sha = sha[:16] if sha else None
        if sha:
            sha_map[sha].append(rel)

        matched_ce = [k for k, pat in COUNTEREXAMPLE_KEYWORDS.items() if pat.search(rel)]
        for k in matched_ce:
            counterexample_hits[k].append(rel)

        rec_match = RECORD_CODE_RE.search(path.name)
        record_tag = None
        if rec_match:
            record_tag = {"dim": int(rec_match.group("dim")), "M": int(rec_match.group("size")), "path": rel}
            record_hits.append(record_tag)

        entry: dict[str, Any] = {
            "path": rel,
            "size_bytes": size_bytes,
            "sha256_16": short_sha,
            "counterexample_tags": matched_ce,
            "record_tag": record_tag,
        }

        if path.suffix.lower() == ".json":
            data, err = _load_json(path)
            if err:
                entry["json_error"] = err
            elif isinstance(data, dict):
                summary: dict[str, Any] = {}
                for k in (
                    "dimension",
                    "d",
                    "M",
                    "size",
                    "cardinality",
                    "conflicts",
                    "conflict_count",
                    "is_maximal",
                    "maximal",
                    "all_verified_pass",
                    "total_records_checked",
                    "verified_count",
                    "failed_count",
                    "rate",
                    "max_abs_xhat_over_M",
                    "flatness_ratio",
                    "graph",
                    "status",
                ):
                    if k in data:
                        summary[k] = data[k]
                if "witnesses" in data and isinstance(data["witnesses"], list):
                    summary["witness_list_len"] = len(data["witnesses"])
                if "records" in data and isinstance(data["records"], list):
                    summary["records_list_len"] = len(data["records"])
                if summary:
                    entry["summary"] = summary
                if "catalog" in name or "witness_list_len" in summary or "total_records_checked" in summary:
                    catalogs.append({"path": rel, "summary": summary})
        entries.append(entry)

    duplicate_sha_groups = {
        sha[:16]: sorted(paths) for sha, paths in sorted(sha_map.items()) if len(paths) > 1
    }
    return {
        "file_count": len(entries),
        "catalog_json_count": len(catalogs),
        "catalogs": catalogs,
        "counterexample_coverage": {k: sorted(v) for k, v in sorted(counterexample_hits.items())},
        "missing_counterexample_tags": sorted(set(COUNTEREXAMPLE_KEYWORDS) - set(counterexample_hits)),
        "record_code_hits": record_hits,
        "duplicate_sha256_groups": duplicate_sha_groups,
        "files": entries,
    }


def scan_round2_agy(round_dir: Path, *, allow_custom_root: bool = False) -> dict[str, Any]:
    root = _validate_round_dir(round_dir, allow_custom_name=allow_custom_root)
    all_files = _safe_walk_files(root)

    submissions: list[dict[str, Any]] = []
    manifests: list[dict[str, Any]] = []
    gate_sync_files: list[dict[str, Any]] = []
    gate_self_files: list[dict[str, Any]] = []
    lean_files: list[dict[str, Any]] = []
    lean_logs: list[dict[str, Any]] = []
    pod4_files: list[Path] = []
    duplicate_flags: list[dict[str, Any]] = []
    issues: list[dict[str, Any]] = []

    pod_counts: Counter[str] = Counter()
    pod1_subteam_counts: Counter[str] = Counter()
    pod_agents: dict[str, set[str]] = defaultdict(set)
    agent_occurrences: Counter[str] = Counter()
    status_counts: Counter[str] = Counter()
    candidate_ids: Counter[str] = Counter()
    bucket_reference_counts: Counter[int] = Counter()

    manifest_by_dir: dict[Path, dict[str, Any]] = {}
    sync_gates_by_dir: dict[Path, dict[str, Any]] = {}
    self_gates_by_dir: dict[Path, dict[str, Any]] = {}

    for path in all_files:
        rel = _rel_posix(path, root)
        rel_parts = Path(rel).parts
        pod, subteam = _pod_and_subteam(rel_parts)
        if pod == "pod4_witness":
            pod4_files.append(path)

        name = path.name
        if name == "submission.json":
            data, err = _load_json(path)
            rec: dict[str, Any] = {"path": rel, "pod_from_path": pod, "subteam_from_path": subteam}
            if err or not isinstance(data, dict):
                rec["readable"] = False
                rec["error"] = err or "not a JSON object"
                submissions.append(rec)
                issues.append({"kind": "submission_unreadable", "path": rel, "error": rec["error"]})
                if pod:
                    pod_counts[pod] += 1
                continue

            rec["readable"] = True
            agent = data.get("agent")
            declared_pod = data.get("pod")
            status = data.get("status")
            is_candidate = bool(data.get("is_candidate"))
            gate_passed = data.get("gate_passed") is True
            claim = data.get("claim")
            cbc = data.get("closed_bucket_check") if isinstance(data.get("closed_bucket_check"), dict) else {}
            declared_buckets, invalid_buckets = _extract_declared_buckets(cbc.get("closest_buckets"))
            why_not_closed = str(cbc.get("why_not_closed", ""))

            missing_keys = sorted(REQUIRED_SUBMISSION_KEYS - set(data.keys()))
            missing_files: list[str] = []
            escaped_files: list[str] = []
            for field in ("scripts", "outputs", "files"):
                refs = data.get(field)
                if not isinstance(refs, list):
                    missing_files.append(f"{field}:not-a-list")
                    continue
                for ref in refs:
                    if not isinstance(ref, str) or not ref.strip():
                        missing_files.append(f"{field}:{ref!r}")
                        continue
                    target = path.parent / ref
                    if Path(ref).is_absolute():
                        escaped_files.append(f"{field}:{ref}")
                    elif not target.exists():
                        missing_files.append(f"{field}:{ref}")
                    elif not _is_contained_file(target, root):
                        escaped_files.append(f"{field}:{ref}")

            status_valid = status in ALLOWED_STATUSES
            pod_mismatch = pod is not None and isinstance(declared_pod, str) and declared_pod != pod
            for b_id in declared_buckets:
                bucket_reference_counts[b_id] += 1

            rec.update(
                {
                    "agent": agent,
                    "pod": declared_pod,
                    "subteam": data.get("subteam") or subteam,
                    "status": status,
                    "status_valid": status_valid,
                    "is_candidate": is_candidate,
                    "gate_passed_self_reported": gate_passed,
                    "claim": claim,
                    "closest_buckets": declared_buckets,
                    "invalid_buckets": invalid_buckets,
                    "why_not_closed": why_not_closed,
                    "missing_keys": missing_keys,
                    "missing_files": missing_files,
                    "escaped_files": escaped_files,
                    "pod_mismatch": pod_mismatch,
                }
            )
            submissions.append(rec)

            effective_pod = pod or (declared_pod if isinstance(declared_pod, str) else None)
            if effective_pod in EXPECTED_PODS:
                pod_counts[effective_pod] += 1
                if isinstance(agent, str) and agent.strip():
                    pod_agents[effective_pod].add(agent)
                if effective_pod == "pod1_transplant" and (subteam or data.get("subteam")):
                    pod1_subteam_counts[str(subteam or data.get("subteam"))] += 1
            if isinstance(agent, str) and agent.strip():
                agent_occurrences[agent] += 1
            status_counts[str(status)] += 1

            if missing_keys or missing_files or escaped_files or not status_valid or invalid_buckets or pod_mismatch:
                issues.append(
                    {
                        "kind": "submission_contract",
                        "path": rel,
                        "agent": agent,
                        "missing_keys": missing_keys,
                        "missing_files": missing_files,
                        "escaped_files": escaped_files,
                        "status_valid": status_valid,
                        "invalid_buckets": invalid_buckets,
                        "pod_mismatch": pod_mismatch,
                    }
                )
            if not declared_buckets:
                issues.append({"kind": "missing_closest_buckets", "path": rel, "agent": agent})

            scan_blob = " | ".join(
                str(x) for x in (agent or "", claim or "", data.get("falsifier", ""), why_not_closed)
            )
            duplicate_flags.extend(
                _scan_text_for_exclusions(
                    scan_blob,
                    declared_buckets=declared_buckets,
                    is_candidate=is_candidate,
                    status=status if isinstance(status, str) else None,
                    source_path=rel,
                    pod=effective_pod,
                    agent=agent if isinstance(agent, str) else None,
                )
            )

        elif name == "manifest.json":
            data, err = _load_json(path)
            if err or not isinstance(data, dict):
                issues.append({"kind": "manifest_unreadable", "path": rel, "error": err or "not a JSON object"})
                manifests.append({"path": rel, "pod": pod, "readable": False, "error": err})
                continue
            cid = data.get("candidate_id")
            novelty = data.get("novelty") if isinstance(data.get("novelty"), dict) else {}
            declared_buckets, invalid_buckets = _extract_declared_buckets(novelty.get("closest_buckets"))
            source = data.get("source") if isinstance(data.get("source"), dict) else {}
            mrec = {
                "path": rel,
                "pod": pod,
                "agent": source.get("agent"),
                "candidate_id": cid,
                "species": data.get("species"),
                "script": data.get("script"),
                "uses_sdp": bool(data.get("uses_sdp")),
                "closest_buckets": declared_buckets,
                "invalid_buckets": invalid_buckets,
                "why_not_closed": str(novelty.get("why_not_any_closed_bucket", "")),
                "readable": True,
            }
            manifests.append(mrec)
            manifest_by_dir[path.parent.resolve()] = mrec
            if isinstance(cid, str) and cid.strip():
                candidate_ids[cid] += 1
            if invalid_buckets or not declared_buckets:
                issues.append(
                    {
                        "kind": "manifest_bucket_attestation",
                        "path": rel,
                        "candidate_id": cid,
                        "declared_buckets": declared_buckets,
                        "invalid_buckets": invalid_buckets,
                    }
                )
            mblob = " | ".join(
                str(x)
                for x in (
                    cid or "",
                    data.get("claim", ""),
                    data.get("definitions", ""),
                    mrec["why_not_closed"],
                )
            )
            duplicate_flags.extend(
                _scan_text_for_exclusions(
                    mblob,
                    declared_buckets=declared_buckets,
                    is_candidate=True,
                    status="candidate_manifest",
                    source_path=rel,
                    pod=pod,
                    agent=str(source.get("agent")) if source.get("agent") else None,
                )
            )

        elif name == "gate_result_sync_r2.json":
            grec = _summarize_gate_file(path, root, None)
            grec["pod"] = pod
            gate_sync_files.append(grec)
            sync_gates_by_dir[path.parent.resolve()] = grec

        elif name == "gate_result.json":
            grec = _summarize_gate_file(path, root, None)
            grec["pod"] = pod
            gate_self_files.append(grec)
            self_gates_by_dir[path.parent.resolve()] = grec

        elif path.suffix.lower() == ".lean":
            lean_files.append(_scan_lean_file(path, root))

        elif _is_lean_audit_log(rel):
            lean_logs.append(_scan_lean_audit_log(path, root))

    # Reconcile manifests with gate_result_sync_r2.json and gate_result.json.
    candidate_matrix: list[dict[str, Any]] = []
    self_vs_sync_mismatches: list[dict[str, Any]] = []
    eligible_v8_sync_passers: list[dict[str, Any]] = []

    for mdir, mrec in sorted(manifest_by_dir.items(), key=lambda kv: kv[1]["path"]):
        sync_g = sync_gates_by_dir.get(mdir)
        self_g = self_gates_by_dir.get(mdir)
        expected_cid = mrec.get("candidate_id")
        if sync_g is not None and sync_g.get("readable"):
            sync_match = (expected_cid is None or sync_g.get("candidate_id") == expected_cid)
            sync_g["candidate_id_matches_manifest"] = sync_match
            if not sync_match:
                issues.append(
                    {
                        "kind": "sync_gate_candidate_id_mismatch",
                        "manifest": mrec["path"],
                        "manifest_cid": expected_cid,
                        "gate_cid": sync_g.get("candidate_id"),
                    }
                )
        if self_g is not None and self_g.get("readable"):
            self_match = (expected_cid is None or self_g.get("candidate_id") == expected_cid)
            self_g["candidate_id_matches_manifest"] = self_match
            if not self_match:
                issues.append(
                    {
                        "kind": "self_gate_candidate_id_mismatch",
                        "manifest": mrec["path"],
                        "manifest_cid": expected_cid,
                        "gate_cid": self_g.get("candidate_id"),
                    }
                )
        if sync_g is None:
            issues.append({"kind": "missing_gate_result_sync_r2", "manifest": mrec["path"], "candidate_id": expected_cid})
        if self_g is not None and sync_g is not None and self_g.get("passed") != sync_g.get("passed"):
            self_vs_sync_mismatches.append(
                {
                    "candidate_id": mrec.get("candidate_id"),
                    "manifest": mrec["path"],
                    "self_passed": self_g.get("passed"),
                    "sync_r2_passed": sync_g.get("passed"),
                    "sync_r2_failed_checks": sync_g.get("failed_checks", []),
                }
            )
        clarabel_ok = True
        if sync_g and (sync_g.get("ast_imports_cvxpy") or mrec.get("uses_sdp") or sync_g.get("clarabel_receipt") is not None):
            clarabel_ok = bool((sync_g.get("clarabel_receipt") or {}).get("valid"))
        eligible = bool(
            sync_g
            and sync_g.get("readable")
            and sync_g.get("passed") is True
            and sync_g.get("is_v8") is True
            and sync_g.get("python_315_pinned") is True
            and sync_g.get("candidate_id_matches_manifest") is True
            and sync_g.get("ast_is_hardcoded") is not True
            and clarabel_ok
        )
        entry = {
            "candidate_id": mrec.get("candidate_id"),
            "pod": mrec.get("pod"),
            "agent": mrec.get("agent"),
            "species": mrec.get("species"),
            "manifest": mrec["path"],
            "self_gate_passed": self_g.get("passed") if self_g else None,
            "sync_r2_gate_passed": sync_g.get("passed") if sync_g else None,
            "sync_r2_is_v8": sync_g.get("is_v8") if sync_g else None,
            "sync_r2_python_315": sync_g.get("python_315_pinned") if sync_g else None,
            "sync_r2_failed_checks": sync_g.get("failed_checks", []) if sync_g else [],
            "ast_is_hardcoded": sync_g.get("ast_is_hardcoded") if sync_g else None,
            "clarabel_receipt_valid": clarabel_ok if sync_g else None,
            "eligible_for_adversarial_audit": eligible,
        }
        candidate_matrix.append(entry)
        if eligible:
            eligible_v8_sync_passers.append(entry)

    # Duplicate agent/candidate_id checks.
    duplicate_candidate_ids = {cid: c for cid, c in sorted(candidate_ids.items()) if c > 1}
    for cid, c in duplicate_candidate_ids.items():
        issues.append({"kind": "duplicate_candidate_id", "candidate_id": cid, "count": c})
    duplicate_agents = {a: c for a, c in sorted(agent_occurrences.items()) if c > 1}
    for a, c in duplicate_agents.items():
        issues.append({"kind": "duplicate_agent_submission", "agent": a, "count": c})

    # Roster checks.
    roster_gaps: dict[str, dict[str, int]] = {}
    for pod_name, expected in EXPECTED_PODS.items():
        got = pod_counts.get(pod_name, 0)
        if got != expected:
            roster_gaps[pod_name] = {"observed": got, "expected": expected, "delta": got - expected}

    # Lean summary.
    lean_staging = [lf for lf in lean_files if lf.get("in_pod5_staging")]
    lean_static_failures = [lf for lf in lean_files if lf.get("readable") and not lf.get("clean_static")]
    lean_all_axioms: set[str] = set()
    for lg in lean_logs:
        for key in ("unique_kernel_axioms", "unique_axioms", "axioms", "axioms_reported"):
            vals = lg.get(key)
            if isinstance(vals, list):
                lean_all_axioms.update(str(v) for v in vals)

    # Pod 4 witness catalog.
    pod4_catalog = _extract_pod4_witness_info(pod4_files, root)

    # High-severity duplicate flags (for candidates or un-killed proposals).
    high_flags = [f for f in duplicate_flags if f.get("severity") == "high"]
    medium_flags = [f for f in duplicate_flags if f.get("severity") == "medium"]
    info_flags = [f for f in duplicate_flags if f.get("severity") == "info"]
    flag_counts_by_rule = Counter(f["rule"] for f in duplicate_flags)

    sync_gate_counts = Counter(
        "passed" if g.get("passed") else ("unreadable" if not g.get("readable") else "failed")
        for g in gate_sync_files
    )

    return {
        "schema_version": AGGREGATOR_VERSION,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "scan_root": str(root),
        "isolation_policy": "runs/round2_agy/ ONLY (no runs/round2/, no protected paths, no escaping symlinks)",
        "expected_gate_version": EXPECTED_GATE_VERSION,
        "total_files_scanned": len(all_files),
        "summary": {
            "submissions_total": len(submissions),
            "expected_total_agents": sum(EXPECTED_PODS.values()),
            "submissions_by_pod": dict(sorted(pod_counts.items())),
            "unique_agents_by_pod": {k: len(v) for k, v in sorted(pod_agents.items())},
            "pod1_subteam_counts": dict(sorted(pod1_subteam_counts.items())),
            "roster_gaps": roster_gaps,
            "status_counts": dict(sorted(status_counts.items())),
            "manifests_total": len(manifests),
            "gate_result_sync_r2_total": len(gate_sync_files),
            "gate_result_sync_r2_counts": dict(sorted(sync_gate_counts.items())),
            "gate_result_self_total": len(gate_self_files),
            "self_vs_sync_mismatches": len(self_vs_sync_mismatches),
            "eligible_v8_sync_passers": len(eligible_v8_sync_passers),
            "duplicate_candidate_ids": len(duplicate_candidate_ids),
            "duplicate_agent_submissions": len(duplicate_agents),
            "lean_files_total": len(lean_files),
            "lean_staging_files": len(lean_staging),
            "lean_static_failures": len(lean_static_failures),
            "lean_audit_logs_total": len(lean_logs),
            "lean_unique_axioms": sorted(lean_all_axioms),
            "pod4_witness_files": pod4_catalog["file_count"],
            "pod4_duplicate_sha_groups": len(pod4_catalog["duplicate_sha256_groups"]),
            "pod4_missing_counterexample_tags": pod4_catalog["missing_counterexample_tags"],
            "duplicate_flags_high": len(high_flags),
            "duplicate_flags_medium": len(medium_flags),
            "duplicate_flags_info": len(info_flags),
            "contract_issues_total": len(issues),
        },
        "eligible_v8_sync_passers": eligible_v8_sync_passers,
        "self_vs_sync_mismatches": self_vs_sync_mismatches,
        "duplicate_candidate_ids": duplicate_candidate_ids,
        "duplicate_agent_submissions": duplicate_agents,
        "candidate_matrix": candidate_matrix,
        "gate_result_sync_r2": gate_sync_files,
        "gate_result_self": gate_self_files,
        "submissions": submissions,
        "lean": {
            "files": lean_files,
            "static_failures": lean_static_failures,
            "audit_logs": lean_logs,
            "unique_axioms": sorted(lean_all_axioms),
        },
        "pod4_witness_catalog": pod4_catalog,
        "exclusion_audit": {
            "buckets_catalog_size": len(BUCKETS_1_37),
            "new_exclusions_checked": [e[0] for e in NEW_EXCLUSIONS],
            "bucket_reference_counts": {str(k): v for k, v in sorted(bucket_reference_counts.items())},
            "flag_counts_by_rule": dict(sorted(flag_counts_by_rule.items())),
            "high_severity_flags": high_flags,
            "medium_severity_flags": medium_flags,
            "info_flags": info_flags,
        },
        "contract_issues": issues,
    }


def render_markdown(report: dict[str, Any]) -> str:
    s = report["summary"]
    lines = [
        "# Round-2 AGY Sync Aggregation Digest (for `p6_r2_lead`)",
        "",
        f"- **Generated (UTC):** {report['generated_at_utc']}",
        f"- **Scan root:** `{report['scan_root']}`",
        f"- **Expected gate:** `{report['expected_gate_version']}`",
        f"- **Files scanned:** `{report['total_files_scanned']}`",
        "",
        "## 1. Roster & Submissions",
        f"- Total `submission.json`: **{s['submissions_total']}** / {s['expected_total_agents']}",
        "",
        "| Pod | Expected | Observed | Unique Agents | Delta |",
        "|---|---:|---:|---:|---:|",
    ]
    for pod_name, expected in EXPECTED_PODS.items():
        obs = s["submissions_by_pod"].get(pod_name, 0)
        uniq = s["unique_agents_by_pod"].get(pod_name, 0)
        lines.append(f"| `{pod_name}` | {expected} | {obs} | {uniq} | {obs - expected:+d} |")

    lines += [
        "",
        "## 2. Gate v8 (`gate_result_sync_r2.json`)",
        f"- Manifests: **{s['manifests_total']}**",
        f"- `gate_result_sync_r2.json`: **{s['gate_result_sync_r2_total']}** (`{s['gate_result_sync_r2_counts']}`)",
        f"- Self-run vs sync-rerun mismatches: **{s['self_vs_sync_mismatches']}**",
        f"- Eligible v8 sync passers (NOT proofs): **{s['eligible_v8_sync_passers']}**",
        f"- Duplicate `candidate_id`s: **{s['duplicate_candidate_ids']}**",
        "",
        "## 3. Lean 4.32.2 Audit",
        f"- `.lean` files: **{s['lean_files_total']}** (staging: **{s['lean_staging_files']}**, static failures: **{s['lean_static_failures']}**)",
        f"- Lean audit logs: **{s['lean_audit_logs_total']}**",
        f"- Unique axioms reported: `{s['lean_unique_axioms']}`",
        "",
        "## 4. Pod 4 Witness Catalog",
        f"- Witness/data files indexed: **{s['pod4_witness_files']}**",
        f"- Duplicate SHA-256 groups: **{s['pod4_duplicate_sha_groups']}**",
        f"- Missing Gate v8 counterexample tags: `{s['pod4_missing_counterexample_tags']}`",
        "",
        "## 5. Buckets 1-37 + 3 New Exclusions + Retired `p2_w11`",
        f"- High-severity duplicate flags (candidates): **{s['duplicate_flags_high']}**",
        f"- Medium-severity overlap flags: **{s['duplicate_flags_medium']}**",
        f"- Informational/refutation references: **{s['duplicate_flags_info']}**",
        f"- Contract issues total: **{s['contract_issues_total']}**",
        "",
    ]
    if report["exclusion_audit"]["high_severity_flags"]:
        lines.append("### High-Severity Duplicate Flags")
        for f in report["exclusion_audit"]["high_severity_flags"]:
            lines.append(f"- `{f['rule']}` ({f['kind']}) in `{f['path']}` (`{f.get('agent')}`): match `{f.get('match')}`")
        lines.append("")
    if report["eligible_v8_sync_passers"]:
        lines.append("### Eligible Gate v8 Sync Passers (Require Adversarial Proof Audit)")
        for e in report["eligible_v8_sync_passers"]:
            lines.append(f"- `{e['candidate_id']}` (`{e['pod']}` / `{e['agent']}`, {e['species']}): `{e['manifest']}`")
        lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    here = Path(__file__).resolve()
    # Expected layout: <tournament>/runs/round2_agy/pod6_redteam/r2_p6_w23/aggregate_round2_agy.py
    default_round_dir = here.parents[2] if len(here.parents) >= 3 else Path.cwd()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--round-dir",
        type=Path,
        default=default_round_dir,
        help="Path to runs/round2_agy/ (strictly isolated; refuses runs/round2/).",
    )
    parser.add_argument("--json-out", type=Path, help="Write complete aggregation JSON to this path.")
    parser.add_argument("--md-out", type=Path, help="Write concise Markdown digest for p6_r2_lead.")
    parser.add_argument("--dry-run", action="store_true", help="Do not write output files; print summary JSON.")
    parser.add_argument("--print-json", action="store_true", help="Print full JSON to stdout.")
    parser.add_argument(
        "--allow-custom-root",
        action="store_true",
        help="Allow a scan root not named 'round2_agy' (for synthetic dry-run tests only; still blocks runs/round2/).",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Exit 1 if any contract issue or high-severity duplicate flag is found.",
    )
    args = parser.parse_args(argv)

    report = scan_round2_agy(args.round_dir, allow_custom_root=args.allow_custom_root)
    text = json.dumps(report, indent=2, sort_keys=True)

    if not args.dry_run:
        if args.json_out:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(text + "\n", encoding="utf-8")
        if args.md_out:
            args.md_out.parent.mkdir(parents=True, exist_ok=True)
            args.md_out.write_text(render_markdown(report), encoding="utf-8")

    if args.print_json or (args.dry_run and not args.md_out):
        print(text)
    else:
        print(json.dumps({"dry_run": args.dry_run, "summary": report["summary"]}, indent=2, sort_keys=True))

    if args.strict and (
        report["summary"]["contract_issues_total"] > 0
        or report["summary"]["duplicate_flags_high"] > 0
    ):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
