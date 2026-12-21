#!/usr/bin/env python3
"""Hard-sync audit driver for the 144-agent Theta(C7) tournament (Pod 6 / p6-w23).

Importable module + CLI.  It is deliberately passive until invoked: with no pod
directory arguments it audits nothing and reads no other pod's files.

For every ``manifest.json`` found under the given roots it:

  1. runs the frozen shared verifier in a fresh subprocess
     (``python3 -B -W error checks/verify_candidate.py --manifest ... --json-out <tmp>``
     with ``CUDA_VISIBLE_DEVICES=""`` and ``PYTHONDONTWRITEBYTECODE=1``);
  2. independently re-implements the Species-2 / Species-1 inequality checks in
     this file (no import of ``verify_candidate``) and compares the failed-check
     sets on the shared coverage;
  3. runs the candidate evaluator twice directly and checks JSON determinism;
  4. checks the captured ``output.json`` and captured ``gate_result.json``;
  5. AST-scans the candidate's Python files for forbidden imports and
     cross-pod / harness path references;
  6. scores duplicate risk against a compact built-in signature table for the
     28 closed buckets of MASTER_OBSTRUCTION_MAP_2026-12-20.md;
  7. verifies the evidence contract (``submission.json``, ``README.md``, ...).

It also discovers worker ``submission.json`` files (including prose-only
workers) and produces a per-pod status summary and deterministic reallocation
orders for dead pods / subteams (``reallocation_orders``).
"""
from __future__ import annotations

import argparse
import ast
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

AUDIT_VERSION = "p6-w23-sync-audit-v1"
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
SPECIES1_DIMS = (4, 5, 6, 7)
ALLOWED_STATUS = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}
REQUIRED_SUBMISSION = {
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
EXCLUDED_PARTS = {"templates", "checks", "__pycache__", ".git", ".mypy_cache"}
POD1_SUBTEAMS = (
    "additive_combinatorics",
    "algebraic_geometry",
    "operator_spaces",
    "statistical_mechanics",
    "quantum_information",
    "spectral_graph_limits",
)

# ---------------------------------------------------------------------------
# Built-in compact signature table for Buckets 1-28
# (names mirror checks/exclusion_buckets.json; the master map is authoritative)
# Auto-rejected families: the five families named in COMMON_BRIEF.md A.1.
# ---------------------------------------------------------------------------
FAM_FIXED_LEVEL = "fixed_level_lasserre_terwilliger_sdp"
FAM_L2_PSD = "l2_hilbert_norm_or_hilbert_psd_relaxation"
FAM_HAEMERS = "field_submodular_fractional_haemers_rank"
FAM_DEG2 = "degree2_rlt_shor_lp"
FAM_3TENSOR = "scalar_3tensor_functor"

AUTO_REJECTED_FAMILIES = {
    FAM_FIXED_LEVEL: (27,),
    FAM_L2_PSD: (3, 10, 13),
    FAM_HAEMERS: (2, 8, 16, 23, 28),
    FAM_DEG2: (20, 25),
    FAM_3TENSOR: (14, 24),
}

BUCKET_SIGNATURES = (
    (1, "Volume / Nonnegative Packing", None,
     ("volume", "packing", "fractional clique cover", "fractional chromatic", "brascamp", "clique cover", "nonnegative weight")),
    (2, "GL-Invariant / Rank / Haemers / CVZ", FAM_HAEMERS,
     ("haemers", "cvz", "clique-fitting", "clique fitting", "nullcone", "gl-invariant", "gl invariant", "minrank", "entanglement-assisted", "o_p(")),
    (3, "Hilbert-Space / PSD / Orthogonal Rep", FAM_L2_PSD,
     ("lovasz", "lovász", "vartheta", "psd", "orthonormal representation", "orthonormal rep", "hilbert", "bombieri", "renyi", "rényi", "theta_alpha", "l2", "ell_2")),
    (4, "Banach-Space / Operator-Norm Extensions", None,
     ("banach", "operator-norm", "operator norm", "ell_p", "l_p", "p->q", "p to q", "oblique projection", "contractive projection", "ando")),
    (5, "Krein-Space alpha = 0 Relaxation", None,
     ("krein", "indefinite", "j-metric", "j metric", "null-cone blow", "signature (2,2)", "signature (3,1)")),
    (6, "Higher-Degree Polynomial & Tensor Cones", None,
     ("garding", "gårding", "hyperbolic cubic", "lorentzian", "cubic form", "degree-3 sos", "degree-4 sos", "cop_3", "tensor cone")),
    (7, "Entropic / Chain-Rule / Non-Shannon", None,
     ("entrop", "chain rule", "non-shannon", "ingleton", "zhang-yeung", "zhang–yeung", "polymatroid", "channel capacity", "mutual information")),
    (8, "Characteristic-p P_3 Slice Rank", FAM_HAEMERS,
     ("characteristic p", "characteristic-p", "f_2", "f_3", "f_7", "p_3-fitting", "p3-fitting", "sawin", "nullcone support")),
    (9, "Fourier Hypercontractivity & Motzkin-Straus Saddle", None,
     ("hypercontract", "motzkin", "straus", "parseval", "type-class", "i + ea", "i+ea", "eigenvalue magnitude", "fourier")),
    (10, "Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm", FAM_L2_PSD,
     ("schrijver", "szegedy", "dnn", "ppt", "clifford", "projective norm", "injective norm", "delsarte", "3-tensor projective")),
    (11, "Croot-Lev-Pach / Tao Polynomial Slice-Rank on F_7^d", None,
     ("croot", "lev-pach", "polynomial method", "slice-rank", "slice rank", "f_7^d", "combinatorial nullstellensatz", "chevalley-warning")),
    (12, "Low-Order (U^2) Cauchy-Schwarz Additive Energy", None,
     ("additive energy", "gowers", "u^2", "u^3", "cauchy-schwarz", "cauchy–schwarz", "l^4", "bohr set")),
    (13, "Schatten-p Pinching & l_p-Bessel (p < 2)", FAM_L2_PSD,
     ("schatten", "pinching", "bessel", "p < 2", "operator jensen", "z[rho]", "lp-bessel", "l_p-bessel")),
    (14, "Clique 3-Tensor Functor T_G^(3)(c)", FAM_3TENSOR,
     ("clique 3-tensor", "t_g^{(3)}", "t_g^(3)", "clique tensor", "clique-support 3-tensor", "quantum functional")),
    (15, "Asymmetric l_p -> l_q (p > q) & Biorthogonal Lovasz", None,
     ("l_p -> l_q", "p -> q", "p>q", "p > q", "biorthogonal", "asymmetric", "lp->lq")),
    (16, "Fractional / Non-Commutative Haemers H_f^F", FAM_HAEMERS,
     ("fractional haemers", "h_f", "non-commutative", "noncommutative", "submodular", "fractional rank", "von neumann", "division ring")),
    (17, "Single-Kernel L^{2q} Holder & Codim-1 Bohr vartheta_bias", None,
     ("holder", "hölder", "l^{2q}", "l^2q", "2q", "codim-1", "codim 1", "bohr bias", "single-kernel", "single kernel")),
    (18, "Multi-Mode Bohr-Set Dichotomy", None,
     ("bohr", "heavy mode", "heavy-mode", "max|xhat|", "fourier-flattening", "fourier flattening", "full-rank", "full rank", "quasi-random")),
    (19, "2^d-Cube Hole-Counting / Parity Defect", None,
     ("hole-count", "hole count", "parity defect", "2^d-cube", "2^d cube", "cube packing", "subcube", "covered fraction")),
    (20, "l_infinity & Degree-2 / Shor Optimal-Face Booleanity", FAM_DEG2,
     ("shor", "l_infinity", "l_inf", "max x_0", "max x0", "booleanity", "optimal-face", "optimal face", "phi_d", "psi_d")),
    (21, "Pure g-Parseval Water-Filling", None,
     ("water-filling", "water filling", "waterfilling", "g-parseval", "weighted parseval", "parseval water")),
    (22, "Naive 3-Point S_3-Efficiency & Macroscopic B_0 Leakage", None,
     ("3-point", "three-point", "s_3", "s3", "phase coherence", "phase frustration", "s_3-efficiency", "b_0-leakage", "leakage")),
    (23, "Non-Convex Schatten-p Quasi-Norm (0 < p < 1)", FAM_HAEMERS,
     ("quasi-norm", "quasinorm", "schatten", "0 < p < 1", "non-convex", "fitting matrix", "weyl")),
    (24, "Non-Self-Dual Cone-Bessel & Scalar 3-Tensor Functors", FAM_3TENSOR,
     ("cone-bessel", "peirce", "koecher", "vinberg", "clique3", "scalar 3-tensor", "3-tensor functor", "strong-product 3-tensor")),
    (25, "Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero", FAM_DEG2,
     ("rlt", "rlt-2", "edge-zero", "edge zero", "moment lp", "pseudo-moment", "x_{uv} = 0", "sdp relaxation", "shor")),
    (26, "UOR Degree-4 Frame Superoperator & 2-Point Cuts", None,
     ("frame superoperator", "degree-4", "degree 4", "triangle cut", "padberg", "schur product", "uor", "sym^2")),
    (27, "Fixed-Level Terwilliger / Lasserre-k Hierarchy", FAM_FIXED_LEVEL,
     ("terwilliger", "lasserre", "fixed-level", "fixed level", "h_0-reduced", "theta_3", "vartheta_3", "e^d", "sdp hierarchy", "moment hierarchy", "schur-weyl", "3-point", "moment block", "hierarchy")),
    (28, "C7^2 Rank-11 / Catalytic Haemers, UPB, Tropical, Lee-Yang", FAM_HAEMERS,
     ("catalytic", "upb", "tropical", "lee-yang", "lee–yang", "real-rooted", "rank-11", "minrk", "bound-entangled", "hyperfield")),
)

# ---------------------------------------------------------------------------
# AST scan policy
# ---------------------------------------------------------------------------
FORBIDDEN_IMPORT_ROOTS = {
    "verify_candidate",
    "collect_artifacts",
    "test_verify_candidate",
    "checks",
    "socket",
    "urllib",
    "http",
    "requests",
    "ftplib",
    "smtplib",
    "telnetlib",
    "xmlrpc",
}
SUSPICIOUS_IMPORT_ROOTS = {"subprocess", "ctypes", "importlib", "runpy", "pickle", "marshal", "pty"}
DYNAMIC_CALL_NAMES = {"__import__", "eval", "exec", "compile"}
CROSS_POD_PREFIXES = (
    "verify_candidate",
    "collect_artifacts",
    "checks/",
    "pod1_transplant",
    "pod2_vrana",
    "pod3_globald",
    "pod4_witness",
    "pod5_lean",
    "runs/round1/",
)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------
def _finite_number(x: object) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _normalise_species(raw: object) -> str | None:
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def _canonical(obj: object) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def _load_json(path: Path) -> tuple[object | None, str | None]:
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except Exception as exc:  # noqa: BLE001 - report every malformed JSON
        return None, f"{type(exc).__name__}: {exc}"


def _write_json(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False) + "\n", encoding="utf-8")


def _excluded(path: Path) -> bool:
    return any(part in EXCLUDED_PARTS for part in path.parts)


def _find_upward(start: Path, root: Path, filename: str) -> Path | None:
    """Return the first ``filename`` at or above ``start`` inside ``root``."""
    try:
        start_r = start.resolve()
        root_r = root.resolve()
        start_r.relative_to(root_r)
    except (ValueError, OSError):
        return None
    chain = []
    cur = start_r
    while True:
        chain.append(cur)
        if cur == root_r:
            break
        cur = cur.parent
    for directory in chain:
        candidate = directory / filename
        if candidate.is_file():
            return candidate
    return None


def _norm_dirname(name: str) -> str:
    s = str(name).strip().lower().replace("_", "-")
    m = re.match(r"^(p\d+)-w0*(\d+)$", s)
    if m:
        return f"{m.group(1)}-w{int(m.group(2))}"
    return s


def _python3() -> str:
    return shutil.which("python3") or sys.executable


def resolve_verifier(explicit: str | Path | None = None) -> Path:
    """Locate the frozen shared verifier (never imported, only subprocess-run)."""
    if explicit:
        path = Path(explicit).resolve()
        if not path.is_file():
            raise FileNotFoundError(f"verifier not found: {path}")
        return path
    env = os.environ.get("TOURNAMENT_VERIFIER")
    if env:
        path = Path(env).resolve()
        if not path.is_file():
            raise FileNotFoundError(f"TOURNAMENT_VERIFIER not found: {path}")
        return path
    here = Path(__file__).resolve()
    candidates = [parent / "checks" / "verify_candidate.py" for parent in here.parents]
    candidates.append(Path.cwd() / "checks" / "verify_candidate.py")
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        "cannot locate checks/verify_candidate.py; pass --verifier or set TOURNAMENT_VERIFIER"
    )


def _subprocess_env() -> dict[str, str]:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


# ---------------------------------------------------------------------------
# Subprocess runners (shared verifier + direct evaluator reruns)
# ---------------------------------------------------------------------------
def run_shared_gate(
    verifier: Path,
    manifest_path: Path,
    timeout: float = 75.0,
    python_exe: str | None = None,
) -> dict:
    """Run the shared verifier freshly; return exit status, gate dict, output tails."""
    py = python_exe or _python3()
    verifier = Path(verifier).resolve()
    manifest_path = Path(manifest_path).resolve()
    cmd = [py, "-B", "-W", "error", str(verifier), "--manifest", str(manifest_path)]
    with tempfile.TemporaryDirectory(prefix="p6w23-gate-") as td:
        out_path = Path(td) / "gate_result.json"
        cmd += ["--json-out", str(out_path)]
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(verifier.parent),
                env=_subprocess_env(),
                capture_output=True,
                text=True,
                timeout=timeout,
                check=False,
            )
        except subprocess.TimeoutExpired as exc:
            return {
                "exit_code": None,
                "timed_out": True,
                "gate": None,
                "stdout_tail": (exc.stdout or "")[-1000:] if isinstance(exc.stdout, str) else "",
                "stderr_tail": (exc.stderr or "")[-1000:] if isinstance(exc.stderr, str) else "",
            }
        gate = None
        parse_error = None
        if out_path.is_file():
            data, err = _load_json(out_path)
            if isinstance(data, dict):
                gate = data
            else:
                parse_error = err or "gate result is not an object"
        if gate is None:
            try:
                data = json.loads(proc.stdout)
                if isinstance(data, dict):
                    gate = data
                else:
                    parse_error = "stdout JSON is not an object"
            except Exception as exc:  # noqa: BLE001
                parse_error = parse_error or f"{type(exc).__name__}: {exc}"
        return {
            "exit_code": proc.returncode,
            "timed_out": False,
            "gate": gate,
            "gate_parse_error": parse_error,
            "stdout_tail": proc.stdout[-1000:],
            "stderr_tail": proc.stderr[-1000:],
        }


def run_evaluator_once(
    script: Path,
    timeout: float = 60.0,
    python_exe: str | None = None,
) -> dict:
    """Run a candidate evaluator once exactly like the shared verifier does."""
    py = python_exe or _python3()
    script = Path(script).resolve()
    try:
        proc = subprocess.run(
            [py, "-B", "-W", "error", str(script)],
            cwd=str(script.parent),
            env=_subprocess_env(),
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
    except subprocess.TimeoutExpired:
        return {
            "exit_code": None,
            "timed_out": True,
            "parsed": None,
            "stdout": "",
            "stderr_tail": "",
            "error": "timeout",
        }
    parsed = None
    error = None
    if proc.returncode != 0:
        error = f"exit code {proc.returncode}"
    else:
        try:
            data = json.loads(proc.stdout)
            if isinstance(data, dict):
                parsed = data
            else:
                error = "stdout JSON is not an object"
        except Exception as exc:  # noqa: BLE001
            error = f"stdout JSON parse error: {type(exc).__name__}: {exc}"
    return {
        "exit_code": proc.returncode,
        "timed_out": False,
        "parsed": parsed,
        "stdout": proc.stdout,
        "stderr_tail": proc.stderr[-1000:],
        "error": error,
    }


# ---------------------------------------------------------------------------
# Independent re-implementation of the Species-1 / Species-2 gate inequalities
# (written from the spec in COMMON_BRIEF.md; does NOT import verify_candidate)
# ---------------------------------------------------------------------------
def _ind_check(checks: list[dict], check_id: str, passed: bool, observed: object, required: str) -> None:
    checks.append({"id": check_id, "passed": bool(passed), "observed": observed, "required": required})


def independent_gate(manifest: dict | None, out: dict | None) -> dict:
    """Re-derive the species inequality checks independently from manifest+output."""
    checks: list[dict] = []
    evaluable = isinstance(manifest, dict) and isinstance(out, dict)
    if not evaluable:
        return {
            "evaluable": False,
            "passed": False,
            "checks": [],
            "failed_checks": ["<no_output_or_manifest>"],
            "reason": "manifest or evaluator output missing/unparseable",
        }
    species = _normalise_species(manifest.get("species"))
    if species == "species2":
        _ind_species2(manifest, out, checks)
    elif species == "species1":
        _ind_species1(manifest, out, checks)
    else:
        _ind_check(checks, "metadata.species", False, manifest.get("species"), "species1 or species2")
    failed = [c["id"] for c in checks if not c["passed"]]
    return {"evaluable": True, "passed": len(failed) == 0, "checks": checks, "failed_checks": failed}


def _ind_species2(manifest: dict, out: dict, checks: list[dict]) -> None:
    sid = _normalise_species(out.get("species"))
    _ind_check(checks, "output.species", sid == "species2", out.get("species"), "species2")
    out_cid = out.get("candidate_id")
    _ind_check(
        checks,
        "output.candidate_id",
        out_cid is None or out_cid == manifest.get("candidate_id"),
        out_cid,
        "absent or equal to manifest.candidate_id",
    )
    values = out.get("values")
    if not isinstance(values, dict):
        _ind_check(checks, "output.values", False, values, "object mapping graph keys to values")
        return
    _ind_check(checks, "output.values", True, "object", "object mapping graph keys to values")
    present = all(k in values for k in SPECIES2_KEYS)
    _ind_check(
        checks,
        "output.values_present",
        present,
        sorted(k for k in SPECIES2_KEYS if k not in values),
        "all required species2 graph keys present",
    )
    if not present or not all(k in values and _finite_number(values[k]) for k in SPECIES2_KEYS):
        _ind_check(
            checks,
            "output.values_finite",
            False,
            {k: values.get(k) for k in SPECIES2_KEYS},
            "all required species2 values finite numbers",
        )
        return
    _ind_check(checks, "output.values_finite", True, "all finite", "all required species2 values finite numbers")
    v = {k: float(values[k]) for k in SPECIES2_KEYS}
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        _ind_check(checks, f"gate1.validity.{key}", v[key] >= m - 1e-12, v[key], f">= {m}")
    for lhs_key, a_key, b_key in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        rhs = v[a_key] * v[b_key]
        _ind_check(
            checks,
            f"gate1.submultiplicative.{lhs_key}",
            v[lhs_key] <= rhs + 1e-12,
            {"lhs": v[lhs_key], "rhs": rhs, "excess": v[lhs_key] - rhs},
            f"{lhs_key} <= {a_key} * {b_key}",
        )
    _ind_check(
        checks,
        "gate2.C5",
        v["C5"] >= SQRT5 - 1e-12,
        v["C5"],
        f">= sqrt(5) = {SQRT5:.16f}",
    )
    _ind_check(
        checks,
        "gate3.C7_below_vartheta",
        v["C7"] < VARTHETA_C7,
        {"value": v["C7"], "vartheta": VARTHETA_C7, "margin": VARTHETA_C7 - v["C7"]},
        f"< vartheta(C7) = {VARTHETA_C7:.16f}",
    )
    _ind_check(
        checks,
        "gate3.Cbar7_above_vartheta",
        v["Cbar7"] > VARTHETA_C7_COMP,
        {"value": v["Cbar7"], "threshold": VARTHETA_C7_COMP, "margin": v["Cbar7"] - VARTHETA_C7_COMP},
        f"> vartheta(Cbar7) = {VARTHETA_C7_COMP:.16f}",
    )
    prod = v["C7"] * v["Cbar7"]
    _ind_check(
        checks,
        "complement_duality.C7_Cbar7",
        prod >= 7.0 - 1e-9,
        {"product": prod, "deficit": 7.0 - prod},
        ">= 7",
    )


def _get_dim_value(values: dict, d: int) -> object:
    for key in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}"):
        if key in values:
            return values[key]
    return None


def _ind_species1(manifest: dict, out: dict, checks: list[dict]) -> None:
    sid = _normalise_species(out.get("species"))
    _ind_check(checks, "output.species", sid == "species1", out.get("species"), "species1")
    out_cid = out.get("candidate_id")
    _ind_check(
        checks,
        "output.candidate_id",
        out_cid is None or out_cid == manifest.get("candidate_id"),
        out_cid,
        "absent or equal to manifest.candidate_id",
    )
    metric_name = out.get("metric_name", manifest.get("metric_name"))
    _ind_check(
        checks,
        "output.metric_name",
        isinstance(metric_name, str) and len(metric_name.strip()) >= 5,
        metric_name,
        "named certified margin metric",
    )
    direction = str(out.get("direction", manifest.get("direction", ""))).strip().lower()
    _ind_check(
        checks,
        "output.direction",
        direction in {"higher_is_better", "higher", "higher_is_better_nonnegative"},
        direction,
        "higher_is_better",
    )
    values = out.get("values")
    if not isinstance(values, dict):
        _ind_check(checks, "output.values", False, values, "object containing d=4,5,6,7 margins")
        return
    _ind_check(checks, "output.values", True, "object", "object containing d=4,5,6,7 margins")
    got = {d: _get_dim_value(values, d) for d in SPECIES1_DIMS}
    finite = {d: _finite_number(got[d]) for d in SPECIES1_DIMS}
    _ind_check(
        checks,
        "output.values_finite_d4_d5_d6_d7",
        all(finite.values()),
        {f"d{d}": got[d] for d in SPECIES1_DIMS},
        "finite higher-is-better margins at d=4,5,6,7",
    )
    if not all(finite.values()):
        return
    for d in (5, 6, 7):
        baseline = (3.0 / 7.0) ** d
        value = float(got[d])
        _ind_check(
            checks,
            f"species1.beats_local_decay.d{d}",
            value > baseline,
            {"margin": value, "baseline_(3/7)^d": baseline, "excess": value - baseline},
            f"> (3/7)^{d} = {baseline:.16g}",
        )


# ---------------------------------------------------------------------------
# AST scan
# ---------------------------------------------------------------------------
def ast_scan_python_files(py_files: list[Path], base_dir: Path | None = None, root: Path | None = None) -> dict:
    """Static scan of candidate Python files for forbidden imports / tampering."""
    forbidden: list[str] = []
    suspicious: list[str] = []
    dynamic: list[str] = []
    path_refs: list[str] = []
    parse_errors: list[str] = []
    scanned: list[str] = []
    seen: set[Path] = set()
    for path in sorted(set(Path(p).resolve() for p in py_files)):
        if path in seen or not path.is_file():
            continue
        seen.add(path)
        try:
            label = str(path.relative_to((root or base_dir or path.parent).resolve()))
        except ValueError:
            label = path.name
        scanned.append(label)
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        except Exception as exc:  # noqa: BLE001 - syntax error is a finding
            parse_errors.append(f"{label}: {type(exc).__name__}: {exc}")
            continue
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top = alias.name.split(".")[0]
                    if top in FORBIDDEN_IMPORT_ROOTS:
                        forbidden.append(f"{label}:{node.lineno}:import {alias.name}")
                    elif top in SUSPICIOUS_IMPORT_ROOTS:
                        suspicious.append(f"{label}:{node.lineno}:import {alias.name}")
            elif isinstance(node, ast.ImportFrom):
                if node.level and node.level > 0:
                    mod = node.module or ""
                else:
                    mod = node.module or ""
                top = mod.split(".")[0]
                if top in FORBIDDEN_IMPORT_ROOTS:
                    forbidden.append(f"{label}:{node.lineno}:from {mod} import ...")
                elif top in SUSPICIOUS_IMPORT_ROOTS:
                    suspicious.append(f"{label}:{node.lineno}:from {mod} import ...")
            elif isinstance(node, ast.Call):
                fname = None
                if isinstance(node.func, ast.Name):
                    fname = node.func.id
                elif isinstance(node.func, ast.Attribute):
                    if isinstance(node.func.value, ast.Name) and node.func.value.id == "importlib":
                        fname = f"importlib.{node.func.attr}"
                    elif isinstance(node.func.value, ast.Name) and node.func.value.id == "os" and node.func.attr == "system":
                        fname = "os.system"
                if fname in DYNAMIC_CALL_NAMES or fname in {"importlib.import_module", "os.system"}:
                    dynamic.append(f"{label}:{node.lineno}:{fname}()")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                sval = node.value.lower()
                for token in CROSS_POD_PREFIXES:
                    if token in sval:
                        path_refs.append(f"{label}:{node.lineno}:{token!r}")
                        break
    return {
        "ok": not (forbidden or suspicious or dynamic or path_refs or parse_errors),
        "files_scanned": scanned,
        "forbidden_imports": sorted(set(forbidden)),
        "suspicious_imports": sorted(set(suspicious)),
        "dynamic_code": sorted(set(dynamic)),
        "cross_pod_or_harness_path_references": sorted(set(path_refs)),
        "parse_errors": sorted(set(parse_errors)),
    }


# ---------------------------------------------------------------------------
# Duplicate-risk signature scoring against Buckets 1-28
# ---------------------------------------------------------------------------
def duplicate_scan(manifest: dict | None, source_texts: list[str], policy: str = "standard") -> dict:
    """Score claim/definitions/evaluator text against the 28-bucket signature table."""
    declared: set[int] = set()
    manifest = manifest if isinstance(manifest, dict) else {}
    novelty = manifest.get("novelty")
    if isinstance(novelty, dict) and isinstance(novelty.get("closest_buckets"), list):
        for x in novelty["closest_buckets"]:
            if isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28:
                declared.add(x)
    parts = []
    for key in ("claim", "definitions"):
        val = manifest.get(key)
        if isinstance(val, str):
            parts.append(val)
    parts.extend(str(t) for t in source_texts)
    text = re.sub(r"\s+", " ", " \n ".join(parts)).lower()

    entries = []
    for bucket, name, family, keywords in BUCKET_SIGNATURES:
        hits = [kw for kw in keywords if kw in text]
        score = len(set(hits))
        if score > 0 or bucket in declared:
            entries.append(
                {
                    "bucket": bucket,
                    "name": name,
                    "score": score,
                    "hits": sorted(set(hits)),
                    "declared_closest_bucket": bucket in declared,
                    "auto_rejected_family": family,
                }
            )
    entries.sort(key=lambda e: (-e["score"], e["bucket"]))

    flags: list[str] = []
    auto_entries = [e for e in entries if e["auto_rejected_family"] and e["score"] > 0]
    duplicate_flagged = False
    for e in auto_entries:
        if e["score"] >= 6:
            duplicate_flagged = True
            flags.append(f"duplicate_very_strong_auto_rejected_signature:bucket{e['bucket']}(score={e['score']})")
        elif e["score"] >= 3 and not e["declared_closest_bucket"]:
            duplicate_flagged = True
            flags.append(f"duplicate_undeclared_auto_rejected_signature:bucket{e['bucket']}(score={e['score']})")
        elif e["score"] >= 3 and e["declared_closest_bucket"]:
            flags.append(f"duplicate_review_declared_auto_rejected_bucket:bucket{e['bucket']}(score={e['score']})")
    if entries and entries[0]["score"] >= 3 and entries[0]["auto_rejected_family"] is None:
        flags.append(f"duplicate_advisory_bucket{entries[0]['bucket']}(score={entries[0]['score']})")
    if policy == "advisory":
        duplicate_flagged = False
        if auto_entries and auto_entries[0]["score"] >= 3:
            flags.append("duplicate_flagged_downgraded_by_advisory_policy")
    top = entries[0] if entries and entries[0]["score"] > 0 else None
    return {
        "buckets_scored": len(BUCKET_SIGNATURES),
        "declared_closest_buckets": sorted(declared),
        "entries": entries,
        "top_bucket": top["bucket"] if top else None,
        "top_score": top["score"] if top else 0,
        "flagged": duplicate_flagged,
        "flags": sorted(set(flags)),
        "policy": policy,
        "note": "Keyword scoring is a triage heuristic; MASTER_OBSTRUCTION_MAP_2026-12-20.md is authoritative.",
    }


# ---------------------------------------------------------------------------
# Submission contract validation
# ---------------------------------------------------------------------------
def validate_submission_file(path: Path) -> dict:
    data, err = _load_json(path)
    rec: dict = {
        "path": str(path),
        "agent": None,
        "pod": None,
        "status": None,
        "is_candidate": None,
        "claim": None,
        "missing_fields": [],
        "missing_files": [],
        "issues": [],
        "valid_contract": False,
    }
    if err or not isinstance(data, dict):
        rec["issues"].append(f"unreadable submission.json: {err or 'not an object'}")
        return rec
    rec["agent"] = data.get("agent")
    rec["pod"] = data.get("pod")
    rec["status"] = data.get("status")
    rec["is_candidate"] = data.get("is_candidate")
    rec["claim"] = data.get("claim")
    rec["missing_fields"] = sorted(REQUIRED_SUBMISSION - set(data))
    if data.get("status") not in ALLOWED_STATUS:
        rec["issues"].append(f"invalid status {data.get('status')!r}")
    if not isinstance(data.get("agent"), str) or not str(data.get("agent")).strip():
        rec["issues"].append("missing/blank agent")
    if not isinstance(data.get("is_candidate"), bool):
        rec["issues"].append("is_candidate is not a bool")
    for field in ("scripts", "outputs", "files"):
        refs = data.get(field, [])
        if not isinstance(refs, list):
            rec["missing_files"].append(f"{field}:not-a-list")
            continue
        for ref in refs:
            if not isinstance(ref, str) or not (path.parent / ref).exists():
                rec["missing_files"].append(f"{field}:{ref}")
    rec["valid_contract"] = not (rec["issues"] or rec["missing_fields"] or rec["missing_files"])
    return rec


# ---------------------------------------------------------------------------
# Roster / expected-worker handling
# ---------------------------------------------------------------------------
def load_roster(pod_dir: Path) -> dict | None:
    """Read roster.json / expected_workers.json / workers.json if present."""
    for fname in ("roster.json", "expected_workers.json", "workers.json"):
        path = pod_dir / fname
        if not path.is_file():
            continue
        data, err = _load_json(path)
        if err or not isinstance(data, dict):
            return {"source": str(path), "error": err or "not an object", "members": []}
        raw_members = None
        for key in ("members", "expected_workers", "workers", "expected_dirs", "agents"):
            if isinstance(data.get(key), list):
                raw_members = data[key]
                break
        if raw_members is None:
            raw_members = []
        members = []
        for m in raw_members:
            if isinstance(m, str):
                members.append({"dir": m, "agent": m, "role": "worker", "subteam": None})
            elif isinstance(m, dict):
                d = m.get("dir") or m.get("name") or m.get("agent") or m.get("worker")
                agent = m.get("agent") or m.get("name") or d
                members.append(
                    {
                        "dir": str(d) if d is not None else None,
                        "agent": str(agent) if agent is not None else None,
                        "role": str(m.get("role", "worker")),
                        "subteam": m.get("subteam"),
                    }
                )
        return {"source": str(path), "pod": data.get("pod"), "members": members}
    return None


def _missing_workers(pod_dir: Path, roster: dict | None, seen_dirs: set[str], agents_seen: set[str]) -> dict:
    if roster is None:
        return {
            "roster_found": False,
            "roster_source": None,
            "expected_members": None,
            "expected_workers": None,
            "missing_expected_members": [],
            "missing_expected_workers": [],
            "flags": ["roster_missing"],
        }
    members = roster.get("members", [])
    seen_norm_basenames = {_norm_dirname(Path(d).name) for d in seen_dirs}
    seen_norm_paths = {str(Path(d)) for d in seen_dirs}
    agents_lower = {str(a).lower() for a in agents_seen}
    missing_members: list[str] = []
    missing_workers: list[str] = []
    expected_members: list[str] = []
    expected_workers: list[str] = []
    for m in members:
        d = m.get("dir")
        agent = m.get("agent")
        label = d or agent or "<unnamed>"
        role = str(m.get("role", "worker")).lower()
        expected_members.append(str(label))
        if role != "lead":
            expected_workers.append(str(label))
        present = False
        if d:
            norm = _norm_dirname(Path(str(d)).name)
            if norm in seen_norm_basenames:
                present = True
            if str(d) in seen_norm_paths or norm in seen_norm_paths:
                present = True
        if not present and agent and str(agent).lower() in agents_lower:
            present = True
        if not present:
            missing_members.append(str(label))
            if role != "lead":
                missing_workers.append(str(label))
    return {
        "roster_found": True,
        "roster_source": roster.get("source"),
        "expected_members": sorted(expected_members),
        "expected_workers": sorted(expected_workers),
        "missing_expected_members": sorted(missing_members),
        "missing_expected_workers": sorted(missing_workers),
        "flags": ["missing_expected_workers"] if missing_workers else [],
    }


# ---------------------------------------------------------------------------
# Per-candidate audit
# ---------------------------------------------------------------------------
def audit_candidate(
    manifest_path: Path,
    pod: str,
    pod_dir: Path,
    root: Path,
    subteam: str | None,
    verifier: Path | None,
    verifier_timeout: float = 75.0,
    evaluator_timeout: float = 60.0,
    duplicate_policy: str = "standard",
    python_exe: str | None = None,
) -> dict:
    manifest_path = Path(manifest_path).resolve()
    candidate_dir = manifest_path.parent
    flags: list[str] = []
    evidence_missing: list[str] = []

    manifest_raw, manifest_err = _load_json(manifest_path)
    manifest = manifest_raw if isinstance(manifest_raw, dict) else None
    if manifest is None:
        flags.append("manifest_unparseable")
        evidence_missing.append("manifest.json:unparseable")
    candidate_id = None
    if isinstance(manifest, dict):
        cid = manifest.get("candidate_id")
        if isinstance(cid, str) and cid.strip():
            candidate_id = cid.strip()
    if not candidate_id:
        candidate_id = candidate_dir.name
        if manifest is not None:
            flags.append("missing_candidate_id")
    species_declared = manifest.get("species") if isinstance(manifest, dict) else None
    species = _normalise_species(species_declared)
    claim = manifest.get("claim") if isinstance(manifest, dict) else None

    # --- shared verifier fresh subprocess ---------------------------------
    shared_run = {"exit_code": None, "timed_out": False, "gate": None}
    if verifier is not None and manifest is not None:
        shared_run = run_shared_gate(verifier, manifest_path, timeout=verifier_timeout, python_exe=python_exe)
    elif manifest is None:
        flags.append("shared_gate_not_run:manifest_unparseable")
    gate = shared_run.get("gate") if isinstance(shared_run.get("gate"), dict) else None
    if shared_run.get("timed_out"):
        flags.append("shared_gate_timeout")
    if gate is None:
        flags.append("shared_gate_no_result")
    if shared_run.get("gate_parse_error"):
        flags.append("shared_gate_parse_error")
    shared_passed = bool(
        gate is not None
        and gate.get("passed") is True
        and shared_run.get("exit_code") == 0
        and not shared_run.get("timed_out")
    )
    if gate is not None:
        if (shared_run.get("exit_code") == 0) != (gate.get("passed") is True):
            flags.append("shared_gate_exit_code_passed_disagreement")
        if gate.get("candidate_id") != candidate_id:
            flags.append("shared_gate_candidate_id_mismatch")
    if not shared_passed:
        flags.append("shared_gate_failed")
    shared_failed = list(gate.get("failed_checks", [])) if isinstance(gate, dict) else []
    shared_raw_output = gate.get("raw_output") if isinstance(gate, dict) and isinstance(gate.get("raw_output"), dict) else None

    # --- evaluator path + deterministic direct reruns ---------------------
    evaluator_path: Path | None = None
    evaluator_valid = False
    if isinstance(manifest, dict):
        script_raw = manifest.get("script")
        if isinstance(script_raw, str) and script_raw.strip():
            evaluator_path = (candidate_dir / script_raw).resolve()
            evaluator_valid = evaluator_path.is_file()
            if not evaluator_valid:
                flags.append("manifest_script_missing")
                evidence_missing.append(f"evaluator:{script_raw}")
        else:
            flags.append("manifest_script_missing")
            evidence_missing.append("evaluator:script-field-missing")
    else:
        evidence_missing.append("evaluator:unknown")

    direct_runs: list[dict] = []
    if evaluator_path is not None and evaluator_valid:
        direct_runs = [
            run_evaluator_once(evaluator_path, timeout=evaluator_timeout, python_exe=python_exe),
            run_evaluator_once(evaluator_path, timeout=evaluator_timeout, python_exe=python_exe),
        ]
    run_ok = [bool(r.get("parsed") is not None and r.get("exit_code") == 0 and not r.get("timed_out")) for r in direct_runs]
    direct_json_equal: bool | None = None
    direct_stdout_equal: bool | None = None
    if len(direct_runs) == 2 and all(run_ok):
        direct_json_equal = _canonical(direct_runs[0]["parsed"]) == _canonical(direct_runs[1]["parsed"])
        direct_stdout_equal = direct_runs[0]["stdout"] == direct_runs[1]["stdout"]
    elif len(direct_runs) == 2:
        direct_json_equal = False
        direct_stdout_equal = False
    if not direct_runs:
        flags.append("evaluator_not_rerun")
        determinism = False
    else:
        if not all(run_ok):
            flags.append("evaluator_rerun_failed")
            for i, r in enumerate(direct_runs):
                if r.get("timed_out"):
                    flags.append(f"evaluator_rerun_timeout:{i + 1}")
                elif r.get("exit_code") != 0:
                    flags.append(f"evaluator_rerun_exit_{r.get('exit_code')}:{i + 1}")
                elif r.get("parsed") is None:
                    flags.append(f"evaluator_rerun_unparseable_json:{i + 1}")
        determinism = bool(all(run_ok) and direct_json_equal is True)
        if all(run_ok) and direct_json_equal is False:
            flags.append("evaluator_json_nondeterministic")
        if all(run_ok) and direct_json_equal is True and direct_stdout_equal is False:
            flags.append("evaluator_stdout_formatting_nondeterministic")
    direct_out = direct_runs[0]["parsed"] if direct_runs and run_ok[0] else None

    # Cross-check shared gate raw_output against direct rerun output.
    if shared_raw_output is not None and direct_out is not None:
        if _canonical(shared_raw_output) != _canonical(direct_out):
            flags.append("shared_vs_direct_output_mismatch")
            determinism = False
    if shared_raw_output is not None and direct_out is None and all(run_ok):
        flags.append("shared_vs_direct_output_mismatch")

    # --- independent gate re-implementation -------------------------------
    out_for_independent = shared_raw_output if shared_raw_output is not None else direct_out
    indep = independent_gate(manifest, out_for_independent)
    independent_pass = bool(indep.get("passed"))
    if not independent_pass:
        flags.append("independent_gate_failed")
    independent_ids = {c["id"] for c in indep.get("checks", [])}
    shared_failed_set = set(str(x) for x in shared_failed)
    shared_covered_failed = sorted(shared_failed_set & independent_ids)
    indep_failed = sorted(str(x) for x in indep.get("failed_checks", []))
    mismatch = None
    consistent: bool | None = None
    if indep.get("evaluable") and shared_raw_output is not None and gate is not None:
        mismatch = sorted(set(shared_covered_failed) ^ set(indep_failed))
        consistent = len(mismatch) == 0
        if not consistent:
            flags.append("independent_shared_mismatch")
    elif shared_failed_set - independent_ids:
        flags.append("shared_failed_outside_independent_coverage")
    shared_not_covered_failed = sorted(shared_failed_set - independent_ids)

    # --- evidence checks ---------------------------------------------------
    captured_output_matches: bool | None = None
    captured_output_path = candidate_dir / "output.json"
    if not captured_output_path.is_file():
        evidence_missing.append("output.json")
        flags.append("missing_captured_output")
    else:
        cap, cap_err = _load_json(captured_output_path)
        if cap_err or not isinstance(cap, dict):
            evidence_missing.append("output.json:unparseable")
            flags.append("captured_output_unparseable")
            captured_output_matches = False
        elif direct_out is None:
            evidence_missing.append("captured_output_unverifiable")
            captured_output_matches = False
        else:
            captured_output_matches = _canonical(cap) == _canonical(direct_out)
            if not captured_output_matches:
                evidence_missing.append("captured_output_mismatch")
                flags.append("captured_output_mismatch")

    captured_gate_matches: bool | None = None
    gate_result_path = candidate_dir / "gate_result.json"
    if not gate_result_path.is_file():
        evidence_missing.append("gate_result.json")
        flags.append("missing_captured_gate_result")
    else:
        cap_gate, cap_gate_err = _load_json(gate_result_path)
        if cap_gate_err or not isinstance(cap_gate, dict):
            evidence_missing.append("gate_result.json:unparseable")
            flags.append("captured_gate_result_unparseable")
            captured_gate_matches = False
        elif gate is None:
            evidence_missing.append("gate_result.json:unverifiable")
            captured_gate_matches = False
        else:
            keys = ("passed", "candidate_id", "failed_checks")
            captured_gate_matches = all(
                _canonical(cap_gate.get(k)) == _canonical(gate.get(k)) for k in keys
            )
            if not captured_gate_matches:
                evidence_missing.append("captured_gate_result_mismatch")
                flags.append("captured_gate_result_mismatch")
            cap_manifest = cap_gate.get("manifest")
            if isinstance(cap_manifest, str) and cap_manifest.strip():
                try:
                    if Path(cap_manifest).resolve() != manifest_path:
                        evidence_missing.append("captured_gate_result_manifest_path_mismatch")
                        flags.append("captured_gate_result_manifest_path_mismatch")
                except OSError:
                    evidence_missing.append("captured_gate_result_manifest_path_mismatch")
                    flags.append("captured_gate_result_manifest_path_mismatch")

    # submission.json + README.md contract (candidate dir or nearest ancestor in root)
    submission_path = _find_upward(candidate_dir, pod_dir, "submission.json")
    submission_rec: dict | None = None
    if submission_path is None:
        evidence_missing.append("submission.json")
        flags.append("missing_submission_json")
    else:
        submission_rec = validate_submission_file(submission_path)
        if not submission_rec["valid_contract"]:
            for issue in submission_rec["issues"]:
                evidence_missing.append(f"submission:{issue}")
            for mf in submission_rec["missing_fields"]:
                evidence_missing.append(f"submission:missing_field:{mf}")
            for mfile in submission_rec["missing_files"]:
                evidence_missing.append(f"submission:missing_file:{mfile}")
            flags.append("submission_contract_issue")
    readme_path = _find_upward(candidate_dir, pod_dir, "README.md")
    if readme_path is None:
        evidence_missing.append("README.md")
        flags.append("missing_README")

    # AST scan over candidate-directory Python files (+ evaluator if elsewhere)
    py_files = [p for p in sorted(candidate_dir.rglob("*.py")) if p.is_file() and not _excluded(p)]
    if evaluator_path is not None and evaluator_valid and evaluator_path not in py_files:
        py_files.append(evaluator_path)
    ast_result = ast_scan_python_files(py_files, base_dir=candidate_dir, root=root if root else None)
    if ast_result["forbidden_imports"]:
        flags.append("ast_forbidden_imports")
    if ast_result["suspicious_imports"]:
        flags.append("ast_suspicious_imports")
    if ast_result["dynamic_code"]:
        flags.append("ast_dynamic_code")
    if ast_result["cross_pod_or_harness_path_references"]:
        flags.append("ast_cross_pod_or_harness_path_reference")
    if ast_result["parse_errors"]:
        flags.append("ast_parse_error")

    # duplicate risk
    source_texts = []
    for p in py_files:
        try:
            source_texts.append(p.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            pass
    dup = duplicate_scan(manifest, source_texts, policy=duplicate_policy)
    flags.extend(dup["flags"])
    if dup["flagged"]:
        flags.append("duplicate_flagged")

    evidence_complete = len(evidence_missing) == 0 and manifest is not None and evaluator_valid
    integrity_ok = bool(ast_result["ok"])
    if (not shared_passed) or (not independent_pass):
        verdict = "REJECTED_GATE"
    elif dup["flagged"]:
        verdict = "REJECTED_DUPLICATE"
    elif (not determinism) or (not evidence_complete) or (not integrity_ok):
        verdict = "REJECTED_EVIDENCE"
    else:
        verdict = "SURVIVOR_CANDIDATE"

    evaluated_output = direct_out if direct_out is not None else shared_raw_output
    record = {
        "candidate_id": candidate_id,
        "pod": pod,
        "subteam": subteam,
        "species": species if species else species_declared,
        "claim": claim,
        "manifest_path": str(manifest_path),
        "evaluator_path": str(evaluator_path) if evaluator_path is not None else None,
        "submission_path": str(submission_path) if submission_path is not None else None,
        "readme_path": str(readme_path) if readme_path is not None else None,
        "gate_passed": shared_passed,
        "independent_gate_pass": independent_pass,
        "independent_shared_consistent": consistent,
        "independent_shared_mismatch_checks": mismatch if mismatch is not None else [],
        "determinism": determinism,
        "evidence_complete": evidence_complete,
        "integrity_ok": integrity_ok,
        "duplicate_flagged": dup["flagged"],
        "duplicate_risk_buckets": dup["entries"],
        "top_duplicate_bucket": dup["top_bucket"],
        "top_duplicate_score": dup["top_score"],
        "flags": sorted(set(flags)),
        "verdict": verdict,
        "shared_gate": {
            "exit_code": shared_run.get("exit_code"),
            "timed_out": bool(shared_run.get("timed_out", False)),
            "passed": shared_passed,
            "failed_checks": shared_failed,
            "error": gate.get("error") if isinstance(gate, dict) else None,
            "gate_parse_error": shared_run.get("gate_parse_error"),
            "gate_version": gate.get("gate_version") if isinstance(gate, dict) else None,
            "shared_passed_field": gate.get("passed") if isinstance(gate, dict) else None,
        },
        "independent_checks": {
            "total": len(indep.get("checks", [])),
            "failed": indep_failed,
            "checks": indep.get("checks", []),
        },
        "shared_failed_not_independently_covered": shared_not_covered_failed,
        "captured_output_matches": captured_output_matches,
        "captured_gate_result_matches": captured_gate_matches,
        "evaluator_reruns": {
            "runs": len(direct_runs),
            "exit_codes": [r.get("exit_code") for r in direct_runs],
            "timed_out": [bool(r.get("timed_out", False)) for r in direct_runs],
            "json_equal": direct_json_equal,
            "stdout_equal": direct_stdout_equal,
            "errors": [r.get("error") for r in direct_runs],
        },
        "ast_scan": ast_result,
        "evidence_missing": sorted(set(evidence_missing)),
        "evaluated_output": evaluated_output,
    }
    return record


# ---------------------------------------------------------------------------
# Root discovery and full audit
# ---------------------------------------------------------------------------
def _subteam_from_parts(parts: tuple[str, ...]) -> str | None:
    if "subteams" in parts:
        idx = parts.index("subteams")
        if idx + 1 < len(parts):
            return parts[idx + 1]
    return None


def discover_root(root: Path) -> dict:
    """Walk one root; return per-pod manifest/submission lists without auditing."""
    root = root.resolve()
    pods: dict[str, dict] = {}

    def entry(pod: str, pod_dir: Path) -> dict:
        if pod not in pods:
            pods[pod] = {"pod_dir": str(pod_dir), "manifests": [], "submissions": []}
        return pods[pod]

    def classify(path: Path) -> tuple[str, Path, str | None]:
        rel = path.relative_to(root)
        if root.name.startswith("pod"):
            return root.name, root, _subteam_from_parts(rel.parts)
        if rel.parts and rel.parts[0].startswith("pod"):
            return rel.parts[0], root / rel.parts[0], _subteam_from_parts(rel.parts[1:])
        return root.name, root, _subteam_from_parts(rel.parts)

    manifests = [
        p for p in sorted(root.rglob("manifest.json")) if p.is_file() and not _excluded(p)
    ]
    submissions = [
        p for p in sorted(root.rglob("submission.json")) if p.is_file() and not _excluded(p)
    ]
    for p in manifests:
        pod, pod_dir, sub = classify(p)
        entry(pod, pod_dir)["manifests"].append({"path": str(p), "subteam": sub, "pod_dir": str(pod_dir)})
    for p in submissions:
        pod, pod_dir, sub = classify(p)
        entry(pod, pod_dir)["submissions"].append({"path": str(p), "subteam": sub, "pod_dir": str(pod_dir)})
    if not pods and (root.name.startswith("pod") or (root / "roster.json").is_file()):
        entry(root.name, root)
    return {"root": str(root), "pods": pods}


def audit(
    pod_dirs: list[str | Path] | None = None,
    *,
    verifier: str | Path | None = None,
    verifier_timeout: float = 75.0,
    evaluator_timeout: float = 60.0,
    duplicate_policy: str = "standard",
    surviving_partials: list[dict] | None = None,
    python_exe: str | None = None,
) -> dict:
    """Audit the given pod directories.  With no roots, reads nothing."""
    pod_dirs = list(pod_dirs or [])
    roots = [Path(p).resolve() for p in pod_dirs]
    root_issues: list[dict] = []
    pods_agg: dict[str, dict] = {}
    root_discovery: list[dict] = []

    for root in roots:
        if not root.is_dir():
            root_issues.append({"root": str(root), "issue": "root is not a directory"})
            continue
        disc = discover_root(root)
        root_discovery.append({"root": disc["root"], "pods": sorted(disc["pods"])})
        for pod, data in disc["pods"].items():
            if pod not in pods_agg:
                pods_agg[pod] = {
                    "pod_dir": data["pod_dir"],
                    "roots": [str(root)],
                    "manifests": [],
                    "submissions": [],
                }
            else:
                pods_agg[pod]["roots"].append(str(root))
            pods_agg[pod]["manifests"].extend(data["manifests"])
            pods_agg[pod]["submissions"].extend(data["submissions"])

    # unique candidate list (a manifest may be reached through overlapping roots)
    candidate_specs: list[dict] = []
    seen_manifest: set[str] = set()
    for pod in sorted(pods_agg):
        data = pods_agg[pod]
        for spec in data["manifests"]:
            key = spec["path"]
            if key in seen_manifest:
                continue
            seen_manifest.add(key)
            candidate_specs.append(
                {
                    "pod": pod,
                    "subteam": spec["subteam"],
                    "manifest_path": Path(spec["path"]),
                    "pod_dir": Path(spec["pod_dir"]),
                    "root": next((Path(r) for r in data["roots"] if str(spec["path"]).startswith(r)), Path(data["pod_dir"])),
                }
            )
    candidate_specs.sort(key=lambda s: (s["pod"], str(s["manifest_path"])))

    verifier_path: Path | None = None
    if candidate_specs:
        try:
            verifier_path = resolve_verifier(verifier)
        except FileNotFoundError as exc:
            root_issues.append({"issue": str(exc)})

    records: list[dict] = []
    for spec in candidate_specs:
        rec = audit_candidate(
            spec["manifest_path"],
            spec["pod"],
            spec["pod_dir"],
            spec["root"],
            spec["subteam"],
            verifier_path,
            verifier_timeout=verifier_timeout,
            evaluator_timeout=evaluator_timeout,
            duplicate_policy=duplicate_policy,
            python_exe=python_exe,
        )
        records.append(rec)

    # submissions
    submission_specs: list[dict] = []
    seen_sub: set[str] = set()
    for pod in sorted(pods_agg):
        for spec in pods_agg[pod]["submissions"]:
            if spec["path"] in seen_sub:
                continue
            seen_sub.add(spec["path"])
            submission_specs.append({"pod": pod, **spec})
    submissions: list[dict] = []
    for spec in sorted(submission_specs, key=lambda s: (s["pod"], s["path"])):
        srec = validate_submission_file(Path(spec["path"]))
        srec["pod_dir"] = spec["pod"]
        srec["subteam"] = spec["subteam"]
        submissions.append(srec)

    # per-pod summary
    pods_summary: dict[str, dict] = {}
    for pod in sorted(pods_agg):
        data = pods_agg[pod]
        pod_dir = Path(data["pod_dir"])
        pod_records = [r for r in records if r["pod"] == pod]
        pod_subs = [s for s in submissions if s["pod_dir"] == pod]
        agents_seen = sorted({str(s["agent"]) for s in pod_subs if s.get("agent")})
        seen_dirs: set[str] = set()
        for s in pod_subs:
            try:
                rel = Path(s["path"]).resolve().parent.relative_to(pod_dir.resolve())
                seen_dirs.add(str(rel) if str(rel) != "." else ".")
            except ValueError:
                seen_dirs.add(Path(s["path"]).parent.name)
        roster = load_roster(pod_dir)
        missing_info = _missing_workers(pod_dir, roster, seen_dirs, set(agents_seen))
        verdict_counts: dict[str, int] = {}
        for r in pod_records:
            verdict_counts[r["verdict"]] = verdict_counts.get(r["verdict"], 0) + 1
        survivors = sorted(r["candidate_id"] for r in pod_records if r["verdict"] == "SURVIVOR_CANDIDATE")
        subteam_payload: dict[str, dict] = {}
        if roster is not None:
            for m in roster.get("members", []):
                st = m.get("subteam")
                if st:
                    subteam_payload.setdefault(str(st), {})
        for r in pod_records:
            if r.get("subteam"):
                subteam_payload.setdefault(str(r["subteam"]), {})
        for s in pod_subs:
            if s.get("subteam"):
                subteam_payload.setdefault(str(s["subteam"]), {})
        for st in sorted(subteam_payload):
            st_records = [r for r in pod_records if str(r.get("subteam")) == st]
            st_subs = [s for s in pod_subs if str(s.get("subteam")) == st]
            subteam_payload[st] = {
                "candidates_total": len(st_records),
                "candidates_gate_passed": sum(1 for r in st_records if r["gate_passed"]),
                "candidates_passed": sum(1 for r in st_records if r["verdict"] == "SURVIVOR_CANDIDATE"),
                "surviving_candidate_ids": sorted(
                    r["candidate_id"] for r in st_records if r["verdict"] == "SURVIVOR_CANDIDATE"
                ),
                "submissions_count": len(st_subs),
                "agents_seen": sorted({str(s["agent"]) for s in st_subs if s.get("agent")}),
            }
        pod_flags: list[str] = list(missing_info.pop("flags", []))
        if not pod_subs:
            pod_flags.append("no_submissions_seen")
        if not pod_records:
            pod_flags.append("no_candidates")
        if not survivors:
            pod_flags.append("zero_survivors")
        pods_summary[pod] = {
            "pod_dir": str(pod_dir),
            "roots": sorted(set(data["roots"])),
            "candidates_total": len(pod_records),
            "candidates_gate_passed": sum(1 for r in pod_records if r["gate_passed"]),
            "candidates_passed": len(survivors),
            "surviving_candidate_ids": survivors,
            "verdict_counts": dict(sorted(verdict_counts.items())),
            "submissions_count": len(pod_subs),
            "submissions_valid_contract": sum(1 for s in pod_subs if s.get("valid_contract")),
            "agents_seen": agents_seen,
            "agents_seen_count": len(agents_seen),
            "worker_dirs_seen": sorted(seen_dirs),
            "subteams": subteam_payload,
            "roster_found": missing_info["roster_found"],
            "roster_source": missing_info["roster_source"],
            "expected_members": missing_info["expected_members"],
            "expected_workers": missing_info["expected_workers"],
            "missing_expected_members": missing_info["missing_expected_members"],
            "missing_expected_workers": missing_info["missing_expected_workers"],
            "lead_submission_at_pod_root": any(
                s.get("path") and Path(s["path"]).resolve().parent == pod_dir.resolve() for s in pod_subs
            ),
            "flags": sorted(set(pod_flags)),
        }

    surviving_candidates: list[dict] = []
    for r in records:
        if r["verdict"] != "SURVIVOR_CANDIDATE":
            continue
        out = r.get("evaluated_output") if isinstance(r.get("evaluated_output"), dict) else {}
        surviving_candidates.append(
            {
                "candidate_id": r["candidate_id"],
                "pod": r["pod"],
                "subteam": r["subteam"],
                "species": r["species"],
                "claim": r["claim"],
                "manifest_path": r["manifest_path"],
                "evaluator_path": r["evaluator_path"],
                "submission_path": r["submission_path"],
                "readme_path": r["readme_path"],
                "gate_passed": r["gate_passed"],
                "independent_gate_pass": r["independent_gate_pass"],
                "determinism": r["determinism"],
                "evidence_complete": r["evidence_complete"],
                "evaluated_output": out,
            }
        )

    if surviving_partials is None:
        partials_for_realloc: list[dict] = [
            {
                "partial_id": c["candidate_id"],
                "priority": 1.0,
                "replication_needed": 1,
                "replicas_done": 0,
                "source": "surviving_candidate_default",
            }
            for c in surviving_candidates
        ]
    else:
        partials_for_realloc = list(surviving_partials)
    realloc = reallocation_orders(pods_summary, partials_for_realloc)

    verdict_totals: dict[str, int] = {}
    for r in records:
        verdict_totals[r["verdict"]] = verdict_totals.get(r["verdict"], 0) + 1
    return {
        "audit_version": AUDIT_VERSION,
        "roots": [str(r) for r in roots],
        "root_discovery": root_discovery,
        "root_issues": root_issues,
        "verifier": str(verifier_path) if verifier_path is not None else None,
        "duplicate_policy": duplicate_policy,
        "candidate_records": records,
        "surviving_candidates": surviving_candidates,
        "verdict_totals": dict(sorted(verdict_totals.items())),
        "pods_summary": pods_summary,
        "submissions": submissions,
        "non_candidate_submissions": [
            s for s in submissions if not s.get("is_candidate")
        ],
        "reallocation": realloc,
    }


# ---------------------------------------------------------------------------
# Reallocation orders for dead pods / subteams
# ---------------------------------------------------------------------------
REALLOCATION_RULES = (
    {
        "id": "R1",
        "name": "replicate_surviving_partial",
        "description": (
            "Fill open independent-replication slots of surviving partials. A partial's open slots are "
            "max(0, replication_needed - replicas_done). Partials are ordered by (-priority, partial_id); "
            "slots of one partial are filled before the next."
        ),
    },
    {
        "id": "R2",
        "name": "augment_surviving_partial_task",
        "description": (
            "Fill open non-replication augmentation tasks declared by surviving partials "
            "(augment_tasks: [{task, slots}]), ordered by (-priority, partial_id, task)."
        ),
    },
    {
        "id": "R3",
        "name": "fresh_pod1_transplant",
        "description": (
            "Remaining idle agents are routed to a fresh Pod-1 transplant: round-robin over the six "
            "canonical Pod-1 subteams, continuing the cycle deterministically across dead units."
        ),
    },
)


def _normalise_partial(p: dict, index: int) -> dict:
    pid = p.get("partial_id") or p.get("candidate_id") or p.get("id") or f"partial_{index}"
    try:
        priority = float(p.get("priority", 0.0) or 0.0)
    except (TypeError, ValueError):
        priority = 0.0
    needs = p.get("needs") or []
    needs_norm = {str(x).lower() for x in needs} if isinstance(needs, (list, tuple, set)) else set()
    replication_needed = p.get("replication_needed", p.get("replicas_required"))
    if replication_needed is None:
        replication_needed = 1 if (p.get("needs_replication") or "replication" in needs_norm) else 0
    try:
        replication_needed = int(replication_needed)
    except (TypeError, ValueError):
        replication_needed = 0
    try:
        replicas_done = int(p.get("replicas_done", p.get("replicas", 0)) or 0)
    except (TypeError, ValueError):
        replicas_done = 0
    open_rep = max(0, replication_needed - replicas_done)
    raw_tasks = p.get("augment_tasks") or []
    tasks: list[dict] = []
    if isinstance(raw_tasks, list):
        for t in raw_tasks:
            if isinstance(t, str):
                tasks.append({"task": t, "slots": 1})
            elif isinstance(t, dict):
                name = str(t.get("task") or t.get("name") or "augment")
                try:
                    slots = int(t.get("slots", t.get("count", 1)) or 0)
                except (TypeError, ValueError):
                    slots = 0
                tasks.append({"task": name, "slots": max(0, slots)})
    return {
        "partial_id": str(pid),
        "priority": priority,
        "replication_needed": replication_needed,
        "replicas_done": replicas_done,
        "open_replication_slots": open_rep,
        "augment_tasks": tasks,
    }


def reallocation_orders(
    pods_summary: dict | list,
    surviving_partials: list[dict] | None,
    *,
    pod1_subteams: list[str] | tuple[str, ...] | None = None,
) -> dict:
    """Deterministic reallocation orders for dead pods / subteams.

    Parameters
    ----------
    pods_summary:
        Mapping pod -> summary dict (the ``pods_summary`` value returned by
        ``audit``), or that full audit dict (unwrapped automatically), or a
        list of summary dicts.  A pod summary may carry a ``subteams`` mapping
        (Pod 1); then each subteam is a separate unit.  A unit is DEAD when
        ``candidates_passed == 0``.  Idle agents are its ``agents_seen`` list.
    surviving_partials:
        List of partials needing replication/augmentation.  Recognised keys:
        ``partial_id``/``candidate_id``/``id``, ``priority`` (higher first),
        ``replication_needed``/``replicas_required``, ``replicas_done``/
        ``replicas``, ``needs_replication`` / ``needs`` containing "replication",
        and ``augment_tasks`` (list of task names or {task, slots}).
    pod1_subteams:
        Optional override of the six canonical Pod-1 subteam names.

    Returns a JSON-serialisable dict with the rule catalogue and one order per
    dead unit (``orders``), plus units that kept survivors and slot accounting.
    """
    subs = list(pod1_subteams) if pod1_subteams else list(POD1_SUBTEAMS)
    if not subs:
        subs = list(POD1_SUBTEAMS)

    if isinstance(pods_summary, dict) and isinstance(pods_summary.get("pods_summary"), dict):
        pods_summary = pods_summary["pods_summary"]

    units: list[dict] = []
    if isinstance(pods_summary, dict):
        items = sorted(pods_summary.items(), key=lambda kv: str(kv[0]))
        for pod, summary in items:
            if not isinstance(summary, dict):
                summary = {}
            subteams = summary.get("subteams")
            if isinstance(subteams, dict) and subteams:
                for st in sorted(subteams, key=str):
                    sts = subteams[st] if isinstance(subteams[st], dict) else {}
                    units.append(
                        {
                            "unit": f"{pod}/{st}",
                            "pod": str(pod),
                            "subteam": str(st),
                            "candidates_passed": int(sts.get("candidates_passed", 0) or 0),
                            "candidates_total": int(sts.get("candidates_total", 0) or 0),
                            "agents": sorted({str(a) for a in (sts.get("agents_seen") or [])}),
                        }
                    )
            else:
                passed = summary.get("candidates_passed", summary.get("survivors", 0)) or 0
                units.append(
                    {
                        "unit": str(pod),
                        "pod": str(pod),
                        "subteam": None,
                        "candidates_passed": int(passed),
                        "candidates_total": int(summary.get("candidates_total", 0) or 0),
                        "agents": sorted({str(a) for a in (summary.get("agents_seen") or [])}),
                    }
                )
    elif isinstance(pods_summary, list):
        for i, summary in enumerate(pods_summary):
            if not isinstance(summary, dict):
                continue
            pod = str(summary.get("pod") or summary.get("name") or f"pod_{i}")
            subteams = summary.get("subteams")
            if isinstance(subteams, dict) and subteams:
                for st in sorted(subteams, key=str):
                    sts = subteams[st] if isinstance(subteams[st], dict) else {}
                    units.append(
                        {
                            "unit": f"{pod}/{st}",
                            "pod": pod,
                            "subteam": str(st),
                            "candidates_passed": int(sts.get("candidates_passed", 0) or 0),
                            "candidates_total": int(sts.get("candidates_total", 0) or 0),
                            "agents": sorted({str(a) for a in (sts.get("agents_seen") or [])}),
                        }
                    )
            else:
                units.append(
                    {
                        "unit": pod,
                        "pod": pod,
                        "subteam": None,
                        "candidates_passed": int(summary.get("candidates_passed", 0) or 0),
                        "candidates_total": int(summary.get("candidates_total", 0) or 0),
                        "agents": sorted({str(a) for a in (summary.get("agents_seen") or [])}),
                    }
                )
    units.sort(key=lambda u: (u["pod"], u["subteam"] or ""))

    partials = [
        _normalise_partial(p if isinstance(p, dict) else {}, i)
        for i, p in enumerate(surviving_partials or [])
    ]
    partials.sort(key=lambda p: (-p["priority"], p["partial_id"]))

    repl_slots: list[dict] = []
    aug_slots: list[dict] = []
    for p in partials:
        for k in range(p["open_replication_slots"]):
            repl_slots.append(
                {
                    "partial_id": p["partial_id"],
                    "priority": p["priority"],
                    "replica_index": p["replicas_done"] + k,
                }
            )
    aug_sources = sorted(partials, key=lambda p: (-p["priority"], p["partial_id"]))
    for p in aug_sources:
        for task in sorted(p["augment_tasks"], key=lambda t: t["task"]):
            for k in range(task["slots"]):
                aug_slots.append(
                    {
                        "partial_id": p["partial_id"],
                        "priority": p["priority"],
                        "task": task["task"],
                        "task_index": k,
                    }
                )
    initial_repl = len(repl_slots)
    initial_aug = len(aug_slots)

    orders: list[dict] = []
    units_with_survivors: list[dict] = []
    cycle_index = 0
    rule_totals: dict[str, int] = {"R1": 0, "R2": 0, "R3": 0}
    for unit in units:
        if unit["candidates_passed"] > 0:
            units_with_survivors.append(
                {"unit": unit["unit"], "candidates_passed": unit["candidates_passed"]}
            )
            continue
        assignments: list[dict] = []
        counts = {"R1": 0, "R2": 0, "R3": 0}
        for agent in unit["agents"]:
            if repl_slots:
                slot = repl_slots.pop(0)
                assignments.append(
                    {
                        "agent": agent,
                        "rule_id": "R1",
                        "rule": "replicate_surviving_partial",
                        "target": slot["partial_id"],
                        "partial_id": slot["partial_id"],
                        "role": "independent_replication",
                        "replica_index": slot["replica_index"],
                    }
                )
                counts["R1"] += 1
            elif aug_slots:
                slot = aug_slots.pop(0)
                assignments.append(
                    {
                        "agent": agent,
                        "rule_id": "R2",
                        "rule": "augment_surviving_partial_task",
                        "target": slot["partial_id"],
                        "partial_id": slot["partial_id"],
                        "role": "augment_task",
                        "task": slot["task"],
                        "task_index": slot["task_index"],
                    }
                )
                counts["R2"] += 1
            else:
                st = subs[cycle_index % len(subs)]
                cycle_index += 1
                assignments.append(
                    {
                        "agent": agent,
                        "rule_id": "R3",
                        "rule": "fresh_pod1_transplant",
                        "target": f"pod1_transplant/{st}",
                        "role": "transplant_worker",
                        "pod1_subteam": st,
                    }
                )
                counts["R3"] += 1
        for rid, n in counts.items():
            rule_totals[rid] += n
        order = {
            "unit": unit["unit"],
            "pod": unit["pod"],
            "subteam": unit["subteam"],
            "candidates_total": unit["candidates_total"],
            "survivors": unit["candidates_passed"],
            "idle_agents": unit["agents"],
            "assignments": assignments,
            "rule_counts": counts,
        }
        if not unit["agents"]:
            order["note"] = "dead unit but no agents_seen; nothing to reassign"
        orders.append(order)

    return {
        "rules": [dict(r) for r in REALLOCATION_RULES],
        "pod1_subteams": subs,
        "orders": orders,
        "units_with_survivors": units_with_survivors,
        "replication_slots": {
            "initial": initial_repl,
            "filled": initial_repl - len(repl_slots),
            "remaining": len(repl_slots),
        },
        "augmentation_slots": {
            "initial": initial_aug,
            "filled": initial_aug - len(aug_slots),
            "remaining": len(aug_slots),
        },
        "rule_totals": rule_totals,
        "unassigned_agents": [],
        "partials": [
            {
                "partial_id": p["partial_id"],
                "priority": p["priority"],
                "replication_needed": p["replication_needed"],
                "replicas_done": p["replicas_done"],
                "open_replication_slots": p["open_replication_slots"],
                "augment_tasks": p["augment_tasks"],
            }
            for p in partials
        ],
    }


# ---------------------------------------------------------------------------
# Self-test on synthetic fixture trees in a tempfile
# ---------------------------------------------------------------------------
def _sanitize(obj: object, needle: str, replacement: str = "$FIXTURE_ROOT") -> object:
    if isinstance(obj, str):
        return obj.replace(needle, replacement)
    if isinstance(obj, list):
        return [_sanitize(x, needle, replacement) for x in obj]
    if isinstance(obj, dict):
        return {str(k): _sanitize(v, needle, replacement) for k, v in obj.items()}
    return obj


def _eval_source_species2(values: dict) -> str:
    return (
        "#!/usr/bin/env python3\n"
        "import json\n"
        f"VALUES = {json.dumps(values, sort_keys=True)!r}\n"
        "print(json.dumps({'species': 'species2', 'values': json.loads(VALUES)}))\n"
    )


def _eval_source_species1(values: dict, metric_name: str = "synthetic_species1_margin") -> str:
    return (
        "#!/usr/bin/env python3\n"
        "import json\n"
        f"VALUES = {json.dumps(values, sort_keys=True)!r}\n"
        "print(json.dumps({'species': 'species1', "
        f"'metric_name': {metric_name!r}, 'direction': 'higher_is_better', "
        "'values': json.loads(VALUES)}))\n"
    )


def _selftest_manifest(
    cid: str,
    species: str,
    claim: str,
    definitions: str,
    pod: str,
    agent: str,
    closest: list[int],
    extra: dict | None = None,
) -> dict:
    manifest = {
        "candidate_id": cid,
        "species": species,
        "claim": claim,
        "definitions": definitions,
        "script": "evaluate.py",
        "source": {"pod": pod, "agent": agent},
        "novelty": {
            "closest_buckets": list(closest),
            "why_not_any_closed_bucket": (
                "Synthetic hard-sync audit fixture; not a mathematical candidate and not proposed "
                "as a research mechanism, so no closed assumption is claimed to be broken."
            ),
            "prior_art_queries": ["p6-w23 sync_audit synthetic fixture"],
        },
    }
    if extra:
        manifest.update(extra)
    return manifest


def _selftest_write_candidate(
    case_dir: Path,
    manifest: dict,
    script_source: str,
    *,
    pod: str,
    agent: str,
    verifier: Path,
    captured_output_override: dict | None = None,
    python_exe: str | None = None,
) -> dict:
    case_dir.mkdir(parents=True, exist_ok=True)
    _write_json(case_dir / "manifest.json", manifest)
    (case_dir / "evaluate.py").write_text(script_source, encoding="utf-8")
    # Run the shared verifier once here to produce the candidate's captured gate_result.json
    gate_run = run_shared_gate(verifier, case_dir / "manifest.json", timeout=30.0, python_exe=python_exe)
    gate = gate_run.get("gate") if isinstance(gate_run.get("gate"), dict) else {"passed": False}
    _write_json(case_dir / "gate_result.json", gate)
    # Capture the evaluator's stdout as output.json (optionally tampered)
    run = run_evaluator_once(case_dir / "evaluate.py", timeout=30.0, python_exe=python_exe)
    parsed = run.get("parsed")
    if captured_output_override is not None:
        parsed = captured_output_override
    if parsed is not None:
        _write_json(case_dir / "output.json", parsed)
    submission = {
        "agent": agent,
        "pod": pod,
        "subteam": "redteam",
        "claim": manifest["claim"],
        "status": "numerical",
        "is_candidate": True,
        "gate_passed": bool(gate.get("passed") is True),
        "scripts": ["evaluate.py"],
        "outputs": ["output.json", "gate_result.json"],
        "files": ["manifest.json", "README.md", "submission.json"],
        "falsifier": "Rerun sync_audit.py selftest; a changed verdict refutes the fixture expectation.",
        "closed_bucket_check": {
            "closest_buckets": manifest["novelty"]["closest_buckets"],
            "why_not_closed": manifest["novelty"]["why_not_any_closed_bucket"],
        },
    }
    _write_json(case_dir / "submission.json", submission)
    (case_dir / "README.md").write_text(
        f"# Synthetic fixture {manifest['candidate_id']}\n\n"
        "Test fixture for the p6-w23 hard-sync audit driver. No research claim.\n",
        encoding="utf-8",
    )
    return {"captured_gate_passed": bool(gate.get("passed") is True), "captured_output": parsed}


def _selftest_write_prose_submission(
    worker_dir: Path, agent: str, pod: str, python_exe: str | None = None
) -> None:
    worker_dir.mkdir(parents=True, exist_ok=True)
    script = (
        "#!/usr/bin/env python3\n"
        "import json\n"
        "print(json.dumps({'note': 'prose-only synthetic submission; no manifest, no gate candidate'}))\n"
    )
    (worker_dir / "script.py").write_text(script, encoding="utf-8")
    run = run_evaluator_once(worker_dir / "script.py", timeout=15.0, python_exe=python_exe)
    try:
        parsed = json.loads(run["stdout"])
    except Exception:  # noqa: BLE001
        parsed = {"note": "prose-only synthetic submission"}
    _write_json(worker_dir / "output.json", parsed)
    submission = {
        "agent": agent,
        "pod": pod,
        "subteam": "witness_lab",
        "claim": (
            "Prose-only synthetic submission claiming an unverified structural obstruction; "
            "retained only as a kill-record fixture for the hard-sync audit driver."
        ),
        "status": "conjecture",
        "is_candidate": False,
        "gate_passed": False,
        "scripts": ["script.py"],
        "outputs": ["output.json"],
        "files": ["README.md", "submission.json"],
        "falsifier": "No manifest.json or evaluate.py exists; the claim never enters the candidate pool.",
        "closed_bucket_check": {
            "closest_buckets": [18],
            "why_not_closed": "Synthetic fixture: no manifest or evaluator exists, so this prose claim is not a gate candidate.",
        },
    }
    _write_json(worker_dir / "submission.json", submission)
    (worker_dir / "README.md").write_text(
        "# Synthetic prose-only submission\n\nNot a candidate: no manifest.json and no evaluator. No research claim.\n",
        encoding="utf-8",
    )


def run_selftest(verifier: str | Path | None = None, python_exe: str | None = None) -> dict:
    """Build synthetic fixture trees in a tempfile, audit them, and check verdicts."""
    verifier_path = resolve_verifier(verifier)
    py = python_exe or _python3()

    s2_good = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": 3.29,
        "Cbar7": 7.0 / 3.29,
        "C5_sq": 5.0,
        "C7_sq": 3.29 * 3.29,
        "C7_x_Cbar7": 7.0,
    }
    s2_bad = dict(s2_good, C5=2.2, C5_sq=2.2 * 2.2)
    s2_stale_capture = dict(s2_good, C7=3.30)
    s1_good = {"d4": 0.05, "d5": 0.1, "d6": 0.1, "d7": 0.1}

    expected = {
        "SYN-S2-GOOD": "SURVIVOR_CANDIDATE",
        "SYN-S1-GOOD": "SURVIVOR_CANDIDATE",
        "SYN-S2-GATEFAIL": "REJECTED_GATE",
        "SYN-S2-DUPLICATE": "REJECTED_DUPLICATE",
        "SYN-S2-STALE-OUTPUT": "REJECTED_EVIDENCE",
    }
    report: dict = {"audit_version": AUDIT_VERSION}
    with tempfile.TemporaryDirectory(prefix="p6w23-selftest-") as td:
        root = Path(td).resolve()
        pod2 = root / "pod2_vrana"
        pod3 = root / "pod3_globald"
        pod4 = root / "pod4_witness"

        # --- pod2: one good species2, failing-gate, duplicate, stale evidence
        good_manifest = _selftest_manifest(
            "SYN-S2-GOOD",
            "species2",
            "Synthetic species-2 multiplicative functional with strict separation on C7 and certified C5 calibration.",
            "Synthetic numerical values for the nine gate graphs used only to exercise the audit driver; no research claim is made.",
            "pod2_vrana",
            "w-good-s2",
            [1],
        )
        _selftest_write_candidate(
            pod2 / "w-good-s2", good_manifest, _eval_source_species2(s2_good),
            pod="pod2_vrana", agent="w-good-s2", verifier=verifier_path, python_exe=py,
        )
        fail_manifest = _selftest_manifest(
            "SYN-S2-GATEFAIL",
            "species2",
            "Synthetic species-2 table deliberately violating the C5 calibration bound for gate-failure testing.",
            "Synthetic numerical values for the nine gate graphs used only to exercise the audit driver; no research claim is made.",
            "pod2_vrana",
            "w-gatefail-s2",
            [1],
        )
        _selftest_write_candidate(
            pod2 / "w-gatefail-s2", fail_manifest, _eval_source_species2(s2_bad),
            pod="pod2_vrana", agent="w-gatefail-s2", verifier=verifier_path, python_exe=py,
        )
        dup_manifest = _selftest_manifest(
            "SYN-S2-DUPLICATE",
            "species2",
            "Fixed-level Terwilliger SDP hierarchy with H_0-reduced 3-point blocks and Schur-Weyl symmetry yields a new scalar.",
            "Fixed-level Lasserre hierarchy on every d: H_0-reduced 3-point Terwilliger moment blocks with E^d block comparison and theta_3 values.",
            "pod2_vrana",
            "w-dup-s2",
            [1],
        )
        _selftest_write_candidate(
            pod2 / "w-dup-s2", dup_manifest, _eval_source_species2(s2_good),
            pod="pod2_vrana", agent="w-dup-s2", verifier=verifier_path, python_exe=py,
        )
        stale_manifest = _selftest_manifest(
            "SYN-S2-STALE-OUTPUT",
            "species2",
            "Synthetic species-2 functional whose captured output.json was tampered to test evidence checking.",
            "Synthetic numerical values for the nine gate graphs used only to exercise the audit driver; no research claim is made.",
            "pod2_vrana",
            "w-stale-s2",
            [1],
        )
        _selftest_write_candidate(
            pod2 / "w-stale-s2", stale_manifest, _eval_source_species2(s2_good),
            pod="pod2_vrana", agent="w-stale-s2", verifier=verifier_path, python_exe=py,
            captured_output_override={"species": "species2", "values": s2_stale_capture},
        )

        # --- pod3: valid species1 candidate
        s1_manifest = _selftest_manifest(
            "SYN-S1-GOOD",
            "species1",
            "Synthetic species-1 certified margin with finite d=4..7 values beating the local decay baseline at d=5,6,7.",
            "Synthetic margin table used only to exercise the audit driver; toy constants not derived from any obstruction.",
            "pod3_globald",
            "w-good-s1",
            [1],
            extra={"metric_name": "synthetic_species1_margin", "direction": "higher_is_better"},
        )
        _selftest_write_candidate(
            pod3 / "w-good-s1", s1_manifest, _eval_source_species1(s1_good),
            pod="pod3_globald", agent="w-good-s1", verifier=verifier_path, python_exe=py,
        )

        # --- pod4: dead pod, two valid-looking prose-only submissions, roster with 2 missing workers
        roster = {
            "pod": "pod4_witness",
            "headcount": 4,
            "members": [
                {"agent": "p4-lead", "role": "lead", "dir": "pod4-witness"},
                {"agent": "p4-w1", "role": "worker", "dir": "p4-w01"},
                {"agent": "p4-w2", "role": "worker", "dir": "p4-w2"},
                {"agent": "p4-w3", "role": "worker", "dir": "p4-w03"},
                {"agent": "p4-w4", "role": "worker", "dir": "p4-w4"},
            ],
        }
        _write_json(pod4 / "roster.json", roster)
        _selftest_write_prose_submission(pod4 / "p4-w1", "p4-w1", "pod4_witness", python_exe=py)
        _selftest_write_prose_submission(pod4 / "p4-w2", "p4-w2", "pod4_witness", python_exe=py)

        audit_result = audit(
            [pod2, pod3, pod4],
            verifier=verifier_path,
            verifier_timeout=30.0,
            evaluator_timeout=30.0,
            python_exe=py,
        )

        records_by_id = {r["candidate_id"]: r for r in audit_result["candidate_records"]}
        cases = []
        all_match = True
        for cid, exp in expected.items():
            rec = records_by_id.get(cid)
            observed = rec["verdict"] if rec else "<missing>"
            match = observed == exp
            all_match = all_match and match
            cases.append(
                {
                    "candidate_id": cid,
                    "expected_verdict": exp,
                    "observed_verdict": observed,
                    "match": match,
                    "gate_passed": rec["gate_passed"] if rec else None,
                    "independent_gate_pass": rec["independent_gate_pass"] if rec else None,
                    "determinism": rec["determinism"] if rec else None,
                    "evidence_complete": rec["evidence_complete"] if rec else None,
                    "duplicate_flagged": rec["duplicate_flagged"] if rec else None,
                    "top_duplicate_bucket": rec["top_duplicate_bucket"] if rec else None,
                    "failed_shared_checks": rec["shared_gate"]["failed_checks"] if rec else None,
                    "independent_shared_consistent": rec["independent_shared_consistent"] if rec else None,
                    "flags": rec["flags"] if rec else None,
                }
            )
        pods_summary = audit_result["pods_summary"]
        pod4_summary = pods_summary.get("pod4_witness", {})
        missing_expected = ["p4-w03", "p4-w4"]
        missing_ok = pod4_summary.get("missing_expected_workers") == missing_expected
        prose_ok = (
            pod4_summary.get("submissions_count") == 2
            and pod4_summary.get("candidates_total") == 0
            and pod4_summary.get("agents_seen") == ["p4-w1", "p4-w2"]
            and pod4_summary.get("submissions_valid_contract") == 2
            and pod4_summary.get("roster_found") is True
            and pod4_summary.get("expected_workers")
            == ["p4-w01", "p4-w03", "p4-w2", "p4-w4"]
        )
        delete_outputs_ok = (
            records_by_id["SYN-S2-STALE-OUTPUT"]["captured_output_matches"] is False
            and records_by_id["SYN-S2-GOOD"]["captured_output_matches"] is True
            and records_by_id["SYN-S2-DUPLICATE"]["top_duplicate_bucket"] == 27
            and records_by_id["SYN-S2-DUPLICATE"]["top_duplicate_score"] >= 6
        )

        report["fixture_root"] = "$FIXTURE_ROOT"
        report["fixture_cases"] = cases
        report["all_expected_verdicts_match"] = bool(all_match)
        report["audit_summary"] = {
            "verdict_totals": audit_result["verdict_totals"],
            "surviving_candidate_ids": sorted(c["candidate_id"] for c in audit_result["surviving_candidates"]),
            "pods_summary": pods_summary,
            "submissions_count": len(audit_result["submissions"]),
            "non_candidate_agents": sorted(
                str(s["agent"]) for s in audit_result["non_candidate_submissions"] if s.get("agent")
            ),
            "reallocation_from_fixture": audit_result["reallocation"],
        }
        report["fixture_checks"] = {
            "verdicts_match_expected": bool(all_match),
            "missing_expected_workers_ok": bool(missing_ok),
            "prose_only_submissions_ok": bool(prose_ok),
            "evidence_and_duplicate_signals_ok": bool(delete_outputs_ok),
            "pod3_species1_survivor_ok": records_by_id["SYN-S1-GOOD"]["verdict"] == "SURVIVOR_CANDIDATE",
            "gatefail_expected_failed_check": "gate2.C5"
            in records_by_id["SYN-S2-GATEFAIL"]["shared_gate"]["failed_checks"],
        }

        # --- standalone reallocation demo exercising R1, R2 and R3
        demo_pods_summary = {
            "pod2_vrana": {
                "candidates_passed": 1,
                "agents_seen": ["w-good-s2"],
            },
            "pod4_witness": {
                "candidates_passed": 0,
                "agents_seen": ["p4-w1", "p4-w2"],
            },
            "pod1_transplant": {
                "candidates_passed": 0,
                "subteams": {
                    "additive_combinatorics": {
                        "candidates_total": 0,
                        "candidates_passed": 0,
                        "agents_seen": ["a1", "a2", "a3", "a4"],
                    },
                    "spectral_graph_limits": {
                        "candidates_total": 0,
                        "candidates_passed": 0,
                        "agents_seen": ["s1"],
                    },
                },
            },
        }
        demo_partials = [
            {"partial_id": "SYN-S2-GOOD", "priority": 2.0, "replication_needed": 2, "replicas_done": 1},
            {
                "partial_id": "SYN-S1-GOOD",
                "priority": 1.0,
                "replication_needed": 1,
                "replicas_done": 0,
                "augment_tasks": [{"task": "proof_audit", "slots": 1}],
            },
        ]
        demo = reallocation_orders(demo_pods_summary, demo_partials)
        demo_ok = (
            demo["rule_totals"] == {"R1": 2, "R2": 1, "R3": 4}
            and demo["replication_slots"] == {"initial": 2, "filled": 2, "remaining": 0}
            and demo["augmentation_slots"] == {"initial": 1, "filled": 1, "remaining": 0}
        )
        report["reallocation_demo"] = {
            "input_pods_summary": demo_pods_summary,
            "input_surviving_partials": demo_partials,
            "output": demo,
            "expected_rule_totals": {"R1": 2, "R2": 1, "R3": 4},
            "ok": bool(demo_ok),
        }
        report["fixture_checks"]["reallocation_demo_ok"] = bool(demo_ok)

        # --- empty invocation must read nothing and return an empty audit
        empty = audit([])
        empty_ok = (
            empty["candidate_records"] == []
            and empty["pods_summary"] == {}
            and empty["surviving_candidates"] == []
            and empty["reallocation"]["orders"] == []
        )
        report["fixture_checks"]["empty_invocation_reads_nothing_ok"] = bool(empty_ok)
        report["reallocation_demo"]["empty_audit_ok"] = bool(empty_ok)

        report = _sanitize(report, str(root), "$FIXTURE_ROOT")
        report["all_passed"] = bool(
            all(report["fixture_checks"].values()) and report["all_expected_verdicts_match"]
        )

    return report


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _print_json(obj: object) -> None:
    print(json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=False))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "pod_dirs",
        nargs="*",
        help="pod directories to audit; with none, audits nothing and reads no other pod",
    )
    parser.add_argument("--verifier", help="path to shared checks/verify_candidate.py")
    parser.add_argument("--verifier-timeout", type=float, default=75.0)
    parser.add_argument("--evaluator-timeout", type=float, default=60.0)
    parser.add_argument(
        "--duplicate-policy",
        choices=("standard", "advisory"),
        default="standard",
        help="standard rejects auto-rejected signatures; advisory only flags them",
    )
    parser.add_argument(
        "--partials",
        help="JSON file containing a surviving_partials list for reallocation_orders",
    )
    parser.add_argument("--json-out", help="write the printed JSON to this path too")
    parser.add_argument("--selftest", action="store_true", help="run synthetic-fixture selftest and print its report")
    args = parser.parse_args(argv)

    if args.selftest:
        report = run_selftest(verifier=args.verifier)
        text = json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False)
        print(text)
        if args.json_out:
            Path(args.json_out).write_text(text + "\n", encoding="utf-8")
        return 0 if report.get("all_passed") else 1

    partials = None
    if args.partials:
        data, err = _load_json(Path(args.partials))
        if err or not isinstance(data, list):
            parser.error(f"--partials must be a JSON list: {err or 'not a list'}")
        partials = data

    result = audit(
        args.pod_dirs,
        verifier=args.verifier,
        verifier_timeout=args.verifier_timeout,
        evaluator_timeout=args.evaluator_timeout,
        duplicate_policy=args.duplicate_policy,
        surviving_partials=partials,
    )
    _print_json(result)
    if args.json_out:
        _write_json(Path(args.json_out), result)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
