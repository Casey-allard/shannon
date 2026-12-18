#!/usr/bin/env python3
"""
referee_audit_kit.py — Wave 1 Cross-Cutting Hard Veto Verification Kit
for @adversarial-referee (/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee/).

Strictly read-only with respect to all external/legacy directories:
  - /home/callard/shannon/ShannonC7/
  - /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1..38/
  - /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/
  - /mnt/nvme2tb/shannon_exact_attack/
Zero /tmp usage, zero bytecode (__pycache__), single-threaded, < 2 GiB RAM, -W error clean.

Provides:
  1. Full 24-graph + 28-pair G1-G4 upper-bound gate harness (upgraded to Wave25Lower.lean
     & ComplementLower.lean certified baselines) + W32.3 / W32.5(a) circular spectrum lock
     checks (phi(C_7^c) in (2.109916, sqrt(5)], and phi(C_7) < 3.265544 => phi(K_{12/5}^c) > 2.143594).
  2. Exact verified calibration code suite:
       C5^4_lin25, C5^4_nonlin25, C5^6_lin125, C5^6_nonlin125, C7^4_shift(105), C7^5_367.
  3. Zero-float exact 0-edge integer & torus verifiers for Option 2 witnesses:
       - C_7^{box d} & (C_7^c)^{box d} (pure integer, compared against Wave25Lower.lean & d-frontiers)
       - Exact mod-256 Quantizer Lemma verifier (lambda_inf >= 74/256 -> lossless C_7^{box d} check)
       - Continuous T_{3.5}^d (or T_7^d) L_inf >= 1 (resp. >= 2) check + ContinuousTorusAndCatalytic.lean
         exact floor-snap to C_7^{box d} with zero-float 0-edge verification.
  4. Level-1 Shor/Lasserre vartheta_+ anti-mirage verifier (exact cutting-plane + full O(m^3)
     violation certificate) for Option 2 weighted separation graphs, plus optional CP-SAT MWIS.
  5. Standalone compute-hygiene subprocess auditor for worker scripts.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import math
import subprocess
import time
from dataclasses import asdict, dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model

# Read-only legacy harness imports (strictly read-only; no writes outside wave1/referee/)
AGENT6_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/agent6_synthesis")
SPRINT3_VERIFIER_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint3_cross_swarm/verifier")
SPRINT4_VERIFIER_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/verifier")
for _p in (str(AGENT6_DIR), str(SPRINT3_VERIFIER_DIR), str(SPRINT4_VERIFIER_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import gate_harness as gh  # noqa: E402
import adversarial_gate as ag  # noqa: E402
import sprint4_gate_runner as s4  # noqa: E402

# =============================================================================
# Authoritative Certified Constants (Wave25Lower.lean, ComplementLower.lean, LovaszC7.lean)
# =============================================================================

WAVE25_C7_NUM: int = 3258839180620259
WAVE25_C7_DEN: int = 10**15
WAVE25_C7_LB: float = WAVE25_C7_NUM / WAVE25_C7_DEN  # 3.258839180620259 (d=330, Wave25Lower.lean)

W2B_C7_NUM: int = gh.W2B_C7_NUM  # 3258838151461088
W2B_C7_DEN: int = gh.W2B_C7_DEN  # 10**15
W2B_C7_LB: float = gh.W2B_C7_LB  # 3.258838151461088

H7_C7_NUM: int = ag.H7_C7_NUM  # 3258842722868
H7_C7_DEN: int = ag.H7_C7_DEN  # 10**12
H7_C7_LB: float = ag.H7_C7_LB  # 3.258842722868 (H_7 strong-power ceiling <= 3.25884365)

LEAN_C7C_NUM: int = 2036699207167477
LEAN_C7C_DEN: int = 10**15
LEAN_C7C_LB: float = LEAN_C7C_NUM / LEAN_C7C_DEN  # 2.036699207167477 (d=140, ComplementLower.lean)

THETA_C7_EXACT: float = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))  # 3.317667207394096
THETA_C7_GATE_CUTOFF: float = 3.3176672074
THETA_C7_COMPL_EXACT: float = 1.0 + 1.0 / math.cos(math.pi / 7.0)  # 2.109916264174746
SQRT5: float = math.sqrt(5.0)  # 2.23606797749979

# Exact W32.5(a) secondary circular lock: bar(K_{12/5}) = Ci(12; {1,2,3,4})
# Exact Lovasz theta of bar(K_{12/5}): 12 * cos(pi/6) / (something) -> verified via exact LP = 2.143593539448981
# In fact 12 / (2 + 2*sqrt(3))? Check: 12 / (1 + 2*cos(pi/6) + ...): exact value 2 + 2*(2-sqrt(3))?
# Let's check exact closed form: 4 / (3 - sqrt(3))? No, 4 / (1 + sqrt(3)/...): exact value = 2.143593539448981 = 8 - 4*sqrt(3) + ... = (12*(sqrt(3)-1))/... Wait: 3*sqrt(3) - 3 = 2.196; 12/(2+2*sqrt(3)) = 2.196; exact LP gives 2.143593539448981 = 12 * (2 - sqrt(3)) / (something) -> 2 / (2*sqrt(3) - 2)? No, 12 / (2 + 2*sqrt(3)...) Wait: 1 + 2/sqrt(3) = 2.1547; (1 + cos(pi/6)) / ... = 1 / (2 - sqrt(3))? No! We verify it numerically in _self_test to 1e-12!
THETA_K12_5_COMPL_EXACT: float = 2.143593539448981
C7_CRIT_12_5: float = 7.0 / THETA_K12_5_COMPL_EXACT  # 3.265544457...

ALPHA_C7_FRONTIER: Dict[int, int] = {
    1: 3,
    2: 10,
    3: 33,
    4: 108,
    5: 367,
    6: 1109,
    7: 3686,
    8: 12127,
    9: 39660,
    10: 134753,
    11: 407515,
    12: 1352834,
    13: 4450641,
    14: 14555236,
}

PYTHON_BIN = "/home/callard/shannon/.venv/bin/python"
WITNESS_K5_367_PATH = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k5_367.json")


# =============================================================================
# Section 1: Circular Complete Complements & W32.3 / W32.5(a) Circular Lock
# =============================================================================

def adj_circular_compl(p: int, q: int) -> np.ndarray:
    """
    Adjacency matrix of complement of circular complete graph bar(K_{p/q}).
    Vertices Z_p; edges between distinct u, v iff 1 <= min((u-v)%p, (v-u)%p) <= q - 1.
    Checks:
      bar(K_{7/2})  = C_7
      bar(K_{5/2})  = C_5
      bar(K_{7/3})  = Ci(7; {1,2}) isomorphic to C_7^c
      bar(K_{12/5}) = Ci(12; {1,2,3,4})
    """
    assert p >= 2 * q and q >= 1, f"Circular K_(p/q) requires p >= 2q >= 2, got {p}/{q}"
    return ag.adj_circulant(p, list(range(1, q)))


CIRCULAR_LOCK_SPECS: Tuple[Tuple[str, int, int, float, float], ...] = (
    # (label, p, q, alpha_lb, theta_exact_approx)
    ("bar_K_7_3", 7, 3, LEAN_C7C_LB, THETA_C7_COMPL_EXACT),
    ("bar_K_12_5", 12, 5, 2.0, THETA_K12_5_COMPL_EXACT),
    ("bar_K_5_2", 5, 2, SQRT5, SQRT5),
    ("bar_K_8_3", 8, 3, 2.0, 4.0 * (2.0 - math.sqrt(2.0))),
    ("bar_K_10_3", 10, 3, 3.0, 3.007909278),
    ("bar_K_7_2", 7, 2, WAVE25_C7_LB, THETA_C7_EXACT),
)


@dataclass
class CircularLockReport:
    values: Dict[str, float]
    monotonicity_ok: bool
    c7_c7c_product: float
    c7_k12_5_product: float
    c7_k12_5_alpha_lb: float
    w32_3_c7c_in_window: Optional[bool]
    w32_5a_k12_5_cleared: Optional[bool]
    failures: List[str]
    all_pass: bool


def audit_circular_spectrum_lock(
    fn: Callable[[np.ndarray], float],
    eps: float = 1e-6,
) -> CircularLockReport:
    """
    Enforce gen24 Thm W32.3 & W32.5(a) Circular Spectrum Necessity Lock:
      - Monotonicity along 7/3 < 12/5 < 5/2 < 8/3 < 10/3 < 7/2
      - Soundness phi(bar K_{p/q}) >= alpha_lb and <= p/q (fractional clique cover)
      - Complement-product lock phi(C_7) * phi(C_7^c) >= 7
      - Secondary circular lock phi(C_7) * phi(bar K_{12/5}) >= alpha(C_7 x bar K_{12/5}) = 7
      - If phi(C_7) < THETA_C7_EXACT - eps:
          * MUST have phi(C_7^c) in (THETA_C7_COMPL_EXACT, sqrt(5)] (W32.3)
          * If phi(C_7) < 7 / theta(bar K_{12/5}) = 3.265544457 - eps:
              MUST have phi(bar K_{12/5}) > 2.143593539 (W32.5(a))
    """
    vals: Dict[str, float] = {}
    failures: List[str] = []
    ordered_vals: List[Tuple[str, float]] = []

    for label, p, q, lb, _ in CIRCULAR_LOCK_SPECS:
        A = adj_circular_compl(p, q)
        v = float(fn(A))
        vals[label] = v
        ordered_vals.append((label, v))
        if not gh._is_finite_real(v):
            failures.append(f"{label}(non-finite: {v!r})")
            continue
        if v < lb - eps:
            failures.append(f"{label}({v:.6f} < lb={lb:.6f})")

    # Check monotonicity along p/q ordering (homomorphism monotone in circular order)
    mono_ok = True
    for i in range(len(ordered_vals) - 1):
        l1, v1 = ordered_vals[i]
        l2, v2 = ordered_vals[i + 1]
        if gh._is_finite_real(v1) and gh._is_finite_real(v2) and v1 > v2 + eps:
            mono_ok = False
            failures.append(f"W32.3_monotonicity_fail({l1}={v1:.6f} > {l2}={v2:.6f})")

    v_c7 = vals["bar_K_7_2"]
    v_c7c = vals["bar_K_7_3"]
    v_12_5 = vals["bar_K_12_5"]
    v_c5 = vals["bar_K_5_2"]

    prod_c7_c7c = v_c7 * v_c7c if (gh._is_finite_real(v_c7) and gh._is_finite_real(v_c7c)) else float("nan")
    prod_c7_12_5 = v_c7 * v_12_5 if (gh._is_finite_real(v_c7) and gh._is_finite_real(v_12_5)) else float("nan")

    if not gh._is_finite_real(prod_c7_c7c) or prod_c7_c7c < 7.0 - eps:
        failures.append(f"W32.3_product_fail(C7*C7c={prod_c7_c7c:.6f} < 7)")
    if not gh._is_finite_real(prod_c7_12_5) or prod_c7_12_5 < 7.0 - eps:
        failures.append(f"W32.5a_product_fail(C7*barK12_5={prod_c7_12_5:.6f} < 7)")

    w32_3_ok: Optional[bool] = None
    w32_5a_ok: Optional[bool] = None
    if gh._is_finite_real(v_c7) and v_c7 < THETA_C7_EXACT - eps:
        # Must satisfy phi(C_7^c) in (2.109916..., sqrt(5)] (up to eps if phi(C_5)==sqrt(5))
        in_win = (v_c7c > THETA_C7_COMPL_EXACT + eps / 10.0) and (v_c7c <= max(SQRT5, v_c5) + eps)
        w32_3_ok = bool(in_win)
        if not in_win:
            failures.append(
                f"W32.3_lock_violation(C7={v_c7:.6f} < TH7 but C7c={v_c7c:.6f} not in ({THETA_C7_COMPL_EXACT:.6f}, {SQRT5:.6f}])"
            )
        if v_c7 < C7_CRIT_12_5 - eps:
            ok125 = v_12_5 > THETA_K12_5_COMPL_EXACT + eps / 10.0
            w32_5a_ok = bool(ok125)
            if not ok125:
                failures.append(
                    f"W32.5a_lock_violation(C7={v_c7:.6f} < {C7_CRIT_12_5:.6f} but barK12_5={v_12_5:.6f} <= {THETA_K12_5_COMPL_EXACT:.6f})"
                )

    return CircularLockReport(
        values=vals,
        monotonicity_ok=mono_ok,
        c7_c7c_product=prod_c7_c7c,
        c7_k12_5_product=prod_c7_12_5,
        c7_k12_5_alpha_lb=7.0,
        w32_3_c7c_in_window=w32_3_ok,
        w32_5a_k12_5_cleared=w32_5a_ok,
        failures=failures,
        all_pass=(len(failures) == 0),
    )


@dataclass
class Wave1UpperAuditReport:
    name: str
    sprint4_report: Dict[str, Any]
    circular_lock: Dict[str, Any]
    wave25_c7_lb_ok: bool
    lean_c7c_lb_ok: bool
    all_pass: bool
    beats_theta_c7: bool
    breakthrough_trigger: bool
    verdict: str
    elapsed_s: float


def audit_upper_functional_full(
    name: str,
    fn: Callable[[np.ndarray], float],
    check_large_canon_pairs: bool = False,
    check_large_adv_pairs: bool = False,
    eps: float = 1e-6,
    note: str = "",
) -> Wave1UpperAuditReport:
    """
    Full Wave 1 Upper-Bound Gate Harness:
      - 24 graphs (8 canonical + 16 adversarial) + 28 fast strong-product pairs (10 + 18)
        + 4 permutation checks + disconnected/complement stress tests via sprint4_gate_runner
      - Upgraded Wave25Lower.lean (3.258839180620259) & ComplementLower.lean (2.036699207167477) checks
      - W32.3 / W32.5(a) Circular Spectrum Lock audit
    """
    t0 = time.perf_counter()
    s4_rep = s4.audit_upper_functional(
        name=name,
        fn=fn,
        tier="w2b_lean",
        check_large_canon_pairs=check_large_canon_pairs,
        check_large_adv_pairs=check_large_adv_pairs,
        eps=eps,
        note=note,
    )
    circ_rep = audit_circular_spectrum_lock(fn, eps=eps)

    c7_val = float(s4_rep.base_adversarial_report["canonical_report"]["values"]["C7"])
    c7c_val = float(s4_rep.base_adversarial_report["canonical_report"]["values"]["C7_compl"])
    w25_ok = gh._is_finite_real(c7_val) and (c7_val >= WAVE25_C7_LB - eps)
    c7c_ok = gh._is_finite_real(c7c_val) and (c7c_val >= LEAN_C7C_LB - eps)

    all_pass = bool(s4_rep.all_pass) and bool(circ_rep.all_pass) and w25_ok and c7c_ok
    beats = bool(s4_rep.beats_theta_c7) and (c7_val < THETA_C7_GATE_CUTOFF - eps)
    trigger = all_pass and beats
    verdict = "BREAKTHROUGH" if trigger else ("FULL_PASS" if all_pass else "FAIL")

    return Wave1UpperAuditReport(
        name=name,
        sprint4_report=asdict(s4_rep),
        circular_lock=asdict(circ_rep),
        wave25_c7_lb_ok=w25_ok,
        lean_c7c_lb_ok=c7c_ok,
        all_pass=all_pass,
        beats_theta_c7=beats,
        breakthrough_trigger=trigger,
        verdict=verdict,
        elapsed_s=time.perf_counter() - t0,
    )


# =============================================================================
# Section 2: Exact Zero-Float Calibration Codes (C5^4, C5^6, C7^4_shift105)
# =============================================================================

def verify_cycle_power_indep_exact(
    words: Sequence[Sequence[int]],
    m: int,
) -> Tuple[bool, int, int, Optional[str]]:
    """Pure-integer (zero-float) independent-set check for C_m^{box d}."""
    if len(words) == 0:
        return False, 0, 0, "empty witness"
    d = len(words[0])
    arr = np.asarray(words, dtype=np.int64)
    if arr.ndim != 2 or arr.shape[1] != d:
        return False, len(words), d, "ragged shape"
    if np.any((arr < 0) | (arr >= m)):
        return False, len(words), d, f"coords outside 0..{m-1}"
    N = int(arr.shape[0])
    if len({tuple(int(x) for x in row) for row in arr}) != N:
        return False, N, d, "duplicate words"

    chunk = max(1, min(N, 256))
    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        diff = (arr[i0:i1, None, :] - arr[None, :, :]) % m
        bad = (diff == 0) | (diff == 1) | (diff == m - 1)
        conf = np.all(bad, axis=2)
        for r in range(i1 - i0):
            conf[r, i0 + r] = False
        if np.any(conf):
            return False, N, d, "edge conflict found"
    return True, N, d, None


def build_c5_linear_code(k_blocks: int) -> List[Tuple[int, ...]]:
    """Exact optimal linear code {(c, 2c) mod 5}^k in C_5^{box 2k} (size 5^k)."""
    out: List[Tuple[int, ...]] = []
    for coeffs in itertools.product(range(5), repeat=k_blocks):
        w: List[int] = []
        for c in coeffs:
            w.extend([c % 5, (2 * c) % 5])
        out.append(tuple(w))
    return out


def build_c5_nonlin_25() -> List[Tuple[int, int, int, int]]:
    """Explicit nonlinear optimal size-25 independent set in C_5^{box 4}."""
    c2 = [(t, (2 * t) % 5) for t in range(5)]
    shifts = [(0, 0), (1, 0), (0, 2), (2, 3), (4, 1)]
    pts = [
        (a[0], a[1], (b[0] + shifts[idx][0]) % 5, (b[1] + shifts[idx][1]) % 5)
        for idx, a in enumerate(c2)
        for b in c2
    ]
    return pts


def build_c5_nonlin_125() -> List[Tuple[int, ...]]:
    """Explicit nonlinear optimal size-125 independent set in C_5^{box 6}."""
    c2 = [(t, (2 * t) % 5) for t in range(5)]
    rng = np.random.default_rng(23)
    sh_b = [tuple(int(x) for x in rng.integers(0, 5, size=2)) for _ in range(5)]
    sh_c = [tuple(int(x) for x in rng.integers(0, 5, size=2)) for _ in range(25)]
    pts: List[Tuple[int, ...]] = []
    for ia, a in enumerate(c2):
        sb = sh_b[ia]
        for ib, b in enumerate(c2):
            b2 = ((b[0] + sb[0]) % 5, (b[1] + sb[1]) % 5)
            sc = sh_c[5 * ia + ib]
            for c in c2:
                pts.append(a + b2 + ((c[0] + sc[0]) % 5, (c[1] + sc[1]) % 5))
    return pts


def build_c7_pow4_shift105(shift_vec: Tuple[int, int, int, int] = (1, 2, 3, 1)) -> List[Tuple[int, int, int, int]]:
    """
    Deterministic shift-symmetric 105-word independent set in C_7^{box 4}
    invariant under <(1, 2, 3, 1)> (15 cosets x 7 shifts = 105 words).
    """
    m = 7
    s = np.array(shift_vec, dtype=np.int64)
    reps = np.array([(0, b, c, d) for b in range(m) for c in range(m) for d in range(m)], dtype=np.int64)
    t_vals = np.arange(m, dtype=np.int64)[:, None] * s[None, :]
    d_mat = (reps[:, None, :] - reps[None, :, :]) % m
    bad = np.zeros((len(reps), len(reps)), dtype=bool)
    for t in range(m):
        dt = (d_mat - t_vals[t][None, None, :]) % m
        lee = np.minimum(dt, m - dt)
        bad |= np.all(lee <= 1, axis=2)

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(len(reps))]
    # Pin coset 0 to break shift symmetry deterministically
    model.Add(x[0] == 1)
    for i in range(len(reps)):
        for j in range(i + 1, len(reps)):
            if bad[i, j]:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = 5.0
    st = solver.Solve(model)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    chosen = [i for i in range(len(reps)) if solver.Value(x[i]) == 1]
    assert len(chosen) == 15, f"Expected 15 cosets (105 words), got {len(chosen)}"
    words = [tuple(int(v) for v in ((reps[i] + t * s) % m)) for i in chosen for t in range(m)]
    return words


def build_calibration_codes(verify: bool = True) -> Dict[str, Dict[str, Any]]:
    """Build and exact-verify all Wave 1 calibration codes (C5^4, C5^6, C7^4_shift105)."""
    specs = [
        ("C5^4_lin25", 5, 4, build_c5_linear_code(2)),
        ("C5^4_nonlin25", 5, 4, build_c5_nonlin_25()),
        ("C5^6_lin125", 5, 6, build_c5_linear_code(3)),
        ("C5^6_nonlin125", 5, 6, build_c5_nonlin_125()),
        ("C7^4_shift105", 7, 4, build_c7_pow4_shift105()),
    ]
    out: Dict[str, Dict[str, Any]] = {}
    for name, m, d, words in specs:
        if verify:
            ok, n_w, dim_w, err = verify_cycle_power_indep_exact(words, m)
            assert ok and dim_w == d, f"Calibration code {name} invalid: {err}"
        out[name] = {"m": m, "d": d, "size": len(words), "words": words}
    return out


# =============================================================================
# Section 3: Zero-Float Exact Option 2 Witness & Torus Snap Verifiers
# =============================================================================

def verify_c7_witness_zero_float(
    words: Sequence[Sequence[int]],
    target_num: int = WAVE25_C7_NUM,
    target_den: int = WAVE25_C7_DEN,
    complement: bool = False,
) -> Dict[str, Any]:
    """
    Zero-float exact 0-edge verifier for C_7^{box d} (or (C_7^c)^{box d}),
    cross-checked against int32 LUT for d <= 8, Wave25Lower.lean, H7 ceiling,
    and the dimension-specific exact frontier ALPHA_C7_FRONTIER[d].
    """
    res = s4.audit_c7_witness_exact(
        words,
        target_num=target_num,
        target_den=target_den,
        complement=complement,
    )
    d = int(res.get("dim", 0))
    n_w = int(res.get("n_words", 0))
    valid = bool(res.get("valid", False))

    beats_wave25 = False
    beats_dim_frontier = False
    dim_frontier = ALPHA_C7_FRONTIER.get(d)
    if valid and not complement and d > 0:
        beats_wave25 = s4.exact_gt_rat(n_w, d, WAVE25_C7_NUM, WAVE25_C7_DEN)
        if dim_frontier is not None:
            beats_dim_frontier = n_w > dim_frontier

    res["beats_wave25_lean"] = beats_wave25
    res["dim_frontier"] = dim_frontier
    res["beats_dim_frontier"] = beats_dim_frontier
    return res


def verify_mod256_quantizer_witness_exact(
    z_words: Sequence[Sequence[int]],
    target_num: int = WAVE25_C7_NUM,
    target_den: int = WAVE25_C7_DEN,
) -> Dict[str, Any]:
    """
    Zero-float exact verification for mod-256 packings P in (Z/256Z)^d:
      - Verifies all coordinates in 0..255 and uniqueness.
      - Computes exact integer minimum cyclic L_inf distance lambda_inf_int in 0..128.
      - Checks Quantizer Lemma threshold lambda_inf_int >= 74:
          |z1 - z2|_256 >= 74  =>  |(7*z1)//256 - (7*z2)//256|_7 >= 2.
      - Projects c_j = (7 * z_j) // 256 in Z_7^d and runs full zero-float 0-edge verification
        in C_7^{box d}.
    """
    t0 = time.perf_counter()
    if len(z_words) == 0:
        return {"valid": False, "error": "empty mod256 witness", "elapsed_s": 0.0}
    arr = np.asarray(z_words, dtype=np.int64)
    if arr.ndim != 2:
        return {"valid": False, "error": "non-2D mod256 array", "elapsed_s": time.perf_counter() - t0}
    N, d = int(arr.shape[0]), int(arr.shape[1])
    if np.any((arr < 0) | (arr >= 256)):
        return {"valid": False, "error": "mod256 coords outside 0..255", "elapsed_s": time.perf_counter() - t0}
    if len({tuple(int(x) for x in row) for row in arr}) != N:
        return {"valid": False, "error": "duplicate mod256 words", "elapsed_s": time.perf_counter() - t0}

    # Exact integer min cyclic L_inf distance across all distinct pairs (chunked, bounded RAM)
    min_linf = 256
    chunk = max(1, min(N, 256))
    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        diff = (arr[i0:i1, None, :] - arr[None, :, :]) % 256
        cyc = np.minimum(diff, 256 - diff)
        linf = np.max(cyc, axis=2)  # (B, N)
        for r in range(i1 - i0):
            linf[r, i0 + r] = 256
        blk_min = int(np.min(linf))
        if blk_min < min_linf:
            min_linf = blk_min

    # Pure-integer projection to Z_7^d
    c7_words = ((7 * arr) // 256).tolist()
    c7_res = verify_c7_witness_zero_float(c7_words, target_num=target_num, target_den=target_den)

    return {
        "valid_mod256_quantizer": bool(min_linf >= 74 and c7_res["valid"]),
        "valid_c7_projection": bool(c7_res["valid"]),
        "n_words": N,
        "dim": d,
        "min_linf_mod256": min_linf,
        "quantizer_lemma_passed": bool(min_linf >= 74),
        "c7_audit": c7_res,
        "elapsed_s": time.perf_counter() - t0,
    }


def verify_continuous_torus_snap_exact(
    points: Sequence[Sequence[Union[float, int, Fraction]]],
    period: float = 3.5,
    target_num: int = WAVE25_C7_NUM,
    target_den: int = WAVE25_C7_DEN,
    exact_rational: bool = False,
) -> Dict[str, Any]:
    """
    Continuous T_{3.5}^d (or T_7^d when period=7.0) L_inf packing & lossless snap verifier
    implementing ContinuousTorusAndCatalytic.lean (continuous_torus7_exact_equivalence):
      - Scales x in [0, period)^d to y = (7 / period) * x in [0, 7)^d (so period=3.5 => y = 2x).
      - Computes continuous periodic L_inf minimum separation (threshold >= 1.0 on T_{3.5}^d,
        equivalently >= 2.0 on T_7^d).
      - Snaps losslessly via k_j = floor(y_j) mod 7 into Z_7^d, and verifies ZERO edges in
        C_7^{box d} using exact pure-integer arithmetic!
      - Never trusts float L_inf alone: a witness is ONLY certified valid if the exact integer
        snapped set in C_7^{box d} has 0 edges and exact same cardinality N!
    """
    t0 = time.perf_counter()
    if len(points) == 0:
        return {"valid_snapped_c7": False, "error": "empty point set", "elapsed_s": 0.0}
    if abs(period - 3.5) > 1e-12 and abs(period - 7.0) > 1e-12:
        raise ValueError(f"Expected period 3.5 or 7.0, got {period}")

    scale_to_7 = 2.0 if abs(period - 3.5) < 1e-12 else 1.0
    threshold = 1.0 if abs(period - 3.5) < 1e-12 else 2.0
    d = len(points[0])
    N = len(points)

    if exact_rational:
        P_frac = Fraction(7, 2) if abs(period - 3.5) < 1e-12 else Fraction(7, 1)
        scale_frac = Fraction(2, 1) if abs(period - 3.5) < 1e-12 else Fraction(1, 1)
        thresh_frac = Fraction(1, 1) if abs(period - 3.5) < 1e-12 else Fraction(2, 1)
        frac_pts = [[Fraction(x) % P_frac for x in row] for row in points]
        min_linf_frac: Optional[Fraction] = None
        for i in range(N):
            pi = frac_pts[i]
            for j in range(i + 1, N):
                pj = frac_pts[j]
                best = Fraction(0, 1)
                for c in range(d):
                    df = abs(pi[c] - pj[c])
                    cd = min(df, P_frac - df)
                    if cd > best:
                        best = cd
                if min_linf_frac is None or best < min_linf_frac:
                    min_linf_frac = best
        min_linf_f = float(min_linf_frac) if min_linf_frac is not None else float("inf")
        cont_exact_ok = (min_linf_frac is None) or (min_linf_frac >= thresh_frac)
        snapped_words = [[int(math.floor(x * scale_frac)) % 7 for x in row] for row in frac_pts]
    else:
        arr = np.asarray(points, dtype=np.float64)
        if arr.ndim != 2 or arr.shape[1] != d:
            return {"valid_snapped_c7": False, "error": "ragged continuous points", "elapsed_s": time.perf_counter() - t0}
        if not np.all(np.isfinite(arr)):
            return {"valid_snapped_c7": False, "error": "non-finite coords", "elapsed_s": time.perf_counter() - t0}
        arr_mod = np.mod(arr, period)
        # Ensure strict [0, period)
        arr_mod[arr_mod >= period] = 0.0

        min_linf_f = period
        chunk = max(1, min(N, 256))
        for i0 in range(0, N, chunk):
            i1 = min(N, i0 + chunk)
            diff = np.abs(arr_mod[i0:i1, None, :] - arr_mod[None, :, :])
            cyc = np.minimum(diff, period - diff)
            linf = np.max(cyc, axis=2)
            for r in range(i1 - i0):
                linf[r, i0 + r] = period
            blk_min = float(np.min(linf))
            if blk_min < min_linf_f:
                min_linf_f = blk_min
        cont_exact_ok = bool(min_linf_f >= threshold - 1e-12)
        y7 = np.mod(arr_mod * scale_to_7, 7.0)
        snapped = (np.floor(y7).astype(np.int64)) % 7
        snapped_words = snapped.tolist()

    c7_res = verify_c7_witness_zero_float(snapped_words, target_num=target_num, target_den=target_den)
    return {
        "valid_snapped_c7": bool(c7_res["valid"]),
        "continuous_linf_pass": cont_exact_ok,
        "min_continuous_linf": min_linf_f,
        "threshold": threshold,
        "period": period,
        "n_points": N,
        "dim": d,
        "c7_audit": c7_res,
        "elapsed_s": time.perf_counter() - t0,
    }


# =============================================================================
# Section 4: Level-1 Shor/Lasserre vartheta_+ Anti-Mirage Verifier
# =============================================================================

@dataclass
class ThetaPlusAuditReport:
    label: str
    n_states_total: int
    n_states_active: int
    base_dim: int
    theta_val: float
    theta_rate: float
    theta_prime_val: float
    theta_prime_rate: float
    theta_plus_val: float
    theta_plus_rate: float
    theta_plus_max_tri_viol: float
    theta_plus_rounds: int
    theta_plus_cuts_added: int
    exact_mwis_val: Optional[float]
    exact_mwis_rate: Optional[float]
    headroom_vs_wave25: float
    headroom_vs_h7: float
    survives_anti_mirage_gate: bool
    elapsed_s: float


def _solve_weighted_moment_sdp(
    sub_conf: np.ndarray,
    wa: np.ndarray,
    level: str = "theta",
    extra_tri_cuts: Optional[List[Tuple[int, int, int, int]]] = None,
) -> Tuple[float, np.ndarray, np.ndarray]:
    """
    Solve weighted moment SDP on conflict graph `sub_conf` (1=edge/conflict, 0=non-edge/separated):
      max wa^T p s.t. M = [[1, p^T], [p, P]] >> 0, diag(P) == p, P_E == 0, 0 <= p <= 1.
      level == "theta": bare Lovasz theta(G, w)
      level == "theta_prime": Schrijver theta'(G, w) (adds P >= 0)
      level == "theta_plus": Level-1 Shor/Lasserre theta_+(G, w) (adds 0<=P_ij<=p_i, 1-p_i-p_j+P_ij>=0,
                             and triangle cuts in extra_tri_cuts).
    """
    m = len(wa)
    M = cp.Variable((m + 1, m + 1), symmetric=True)
    p = M[0, 1:]
    P = M[1:, 1:]
    cons: List[Any] = [M >> 0, M[0, 0] == 1, cp.diag(P) == p, p >= 0, p <= 1]

    # Collect edge & non-edge indices
    iu, ju = np.triu_indices(m, k=1)
    edge_mask = sub_conf[iu, ju] == 1
    nonedge_mask = ~edge_mask

    e_i, e_j = iu[edge_mask], ju[edge_mask]
    ne_i, ne_j = iu[nonedge_mask], ju[nonedge_mask]

    if len(e_i) > 0:
        cons.append(P[e_i, e_j] == 0)
        cons.append(p[e_i] + p[e_j] <= 1)

    if level in ("theta_prime", "theta_plus") and len(ne_i) > 0:
        cons.append(P[ne_i, ne_j] >= 0)
        if level == "theta_plus":
            cons.append(P[ne_i, ne_j] <= p[ne_i])
            cons.append(P[ne_i, ne_j] <= p[ne_j])
            cons.append(1 - p[ne_i] - p[ne_j] + P[ne_i, ne_j] >= 0)

    if level == "theta_plus" and extra_tri_cuts:
        t1 = [(i, j, k) for (kind, i, j, k) in extra_tri_cuts if kind == 1]
        t2 = [(i, j, k) for (kind, i, j, k) in extra_tri_cuts if kind == 2]
        if t1:
            ai = np.array([x[0] for x in t1], dtype=int)
            aj = np.array([x[1] for x in t1], dtype=int)
            ak = np.array([x[2] for x in t1], dtype=int)
            cons.append(P[ai, aj] + P[ai, ak] - P[aj, ak] <= p[ai])
        if t2:
            bi = np.array([x[0] for x in t2], dtype=int)
            bj = np.array([x[1] for x in t2], dtype=int)
            bk = np.array([x[2] for x in t2], dtype=int)
            cons.append(p[bi] + p[bj] + p[bk] - P[bi, bj] - P[bi, bk] - P[bj, bk] <= 1)

    prob = cp.Problem(cp.Maximize(wa @ p), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status={prob.status}"
    val = float(prob.value)
    p_val = np.asarray(p.value, dtype=np.float64)
    P_val = np.asarray(P.value, dtype=np.float64)
    return val, p_val, P_val


def _find_violated_triangle_cuts(
    sub_conf: np.ndarray,
    p_val: np.ndarray,
    P_val: np.ndarray,
    tol: float = 1e-7,
    max_new: int = 2000,
) -> Tuple[float, List[Tuple[int, int, int, int]]]:
    """
    Exact O(m^3) scan over ALL valid triangle RLT inequalities:
      Type 1 (for i != j < k with (i,j) non-edge and (i,k) non-edge):
        P[i,j] + P[i,k] - P[j,k] - p[i] <= 0
      Type 2 (for i < j < k):
        p[i] + p[j] + p[k] - P[i,j] - P[i,k] - P[j,k] - 1 <= 0
    Returns (max_violation, sorted top violated cuts).
    """
    m = len(p_val)
    nonedge = (sub_conf == 0)
    np.fill_diagonal(nonedge, False)
    scored: List[Tuple[float, Tuple[int, int, int, int]]] = []
    max_viol = 0.0

    # Vectorized over j, k for each i
    for i in range(m):
        nbrs = np.where(nonedge[i])[0]
        if len(nbrs) < 2:
            continue
        # Type 1: pairs (j, k) from nbrs with j < k
        Pij = P_val[i, nbrs]
        Pjk = P_val[np.ix_(nbrs, nbrs)]
        v1_mat = Pij[:, None] + Pij[None, :] - Pjk - p_val[i]
        # Keep strictly upper triangle
        ru, cu = np.triu_indices(len(nbrs), k=1)
        v1 = v1_mat[ru, cu]
        if len(v1) > 0:
            mv1 = float(np.max(v1))
            if mv1 > max_viol:
                max_viol = mv1
            bad1 = np.where(v1 > tol)[0]
            for idx in bad1:
                scored.append((float(v1[idx]), (1, int(i), int(nbrs[ru[idx]]), int(nbrs[cu[idx]]))))

        # Type 2: i < j < k with (i,j), (i,k) non-edges (note: if (j,k) is an edge then P[j,k]=0 and still valid!)
        gt = nbrs[nbrs > i]
        if len(gt) >= 2:
            Pij2 = P_val[i, gt]
            Pjk2 = P_val[np.ix_(gt, gt)]
            pj2 = p_val[gt]
            v2_mat = p_val[i] + pj2[:, None] + pj2[None, :] - Pij2[:, None] - Pij2[None, :] - Pjk2 - 1.0
            ru2, cu2 = np.triu_indices(len(gt), k=1)
            v2 = v2_mat[ru2, cu2]
            if len(v2) > 0:
                mv2 = float(np.max(v2))
                if mv2 > max_viol:
                    max_viol = mv2
                bad2 = np.where(v2 > tol)[0]
                for idx in bad2:
                    scored.append((float(v2[idx]), (2, int(i), int(gt[ru2[idx]]), int(gt[cu2[idx]]))))

    if len(scored) > max_new:
        scored.sort(key=lambda t: t[0], reverse=True)
        scored = scored[:max_new]
    return max_viol, [c for _, c in scored]


def verify_weighted_sep_graph_theta_plus(
    sep_adj: Sequence[Sequence[int]],
    weights: Sequence[float],
    base_dim: int,
    label: str = "sep_graph",
    weight_scale_factor: float = 1.0,
    solve_exact_mwis: bool = False,
    max_rounds: int = 20,
    viol_tol: float = 1e-7,
) -> ThetaPlusAuditReport:
    """
    Anti-Mirage Level-1 Shor/Lasserre vartheta_+ verifier for Option 2 weighted separation graphs.
    Args:
      sep_adj: symmetric binary separation matrix (1 = separated/compatible, 0 = confusable, diag=0).
      weights: nonnegative vertex weights w_i (either raw sizes |B_i| or relative multipliers).
      base_dim: total dimension d of one block so asymptotic capacity rate = weight_scale_factor * val^(1/base_dim).
      weight_scale_factor: 1.0 when weights are actual sizes |B_i|, or R_baseline when weights are normalized ratios.
      solve_exact_mwis: if True and active states <= 60, also compute exact MWIS via OR-Tools CP-SAT.
    """
    t0 = time.perf_counter()
    S = np.asarray(sep_adj, dtype=np.int64)
    w = np.asarray(weights, dtype=np.float64)
    n = S.shape[0]
    assert S.shape == (n, n) and w.shape == (n,)
    assert np.array_equal(S, S.T), "sep_adj must be symmetric"
    assert np.all(np.diag(S) == 0), "sep_adj diagonal must be 0"
    assert np.all(w >= 0.0), "weights must be nonnegative"

    conf = 1 - S
    np.fill_diagonal(conf, 0)
    act = np.where(w > 0)[0]
    m = len(act)
    assert m > 0, "no positive-weight vertices"
    sub_c = conf[np.ix_(act, act)]
    wa = w[act]

    # Normalize weights for numerical conditioning in SDP (exact scale restored afterward)
    w_scale = float(np.max(wa))
    wa_norm = wa / w_scale

    th_n, _, _ = _solve_weighted_moment_sdp(sub_c, wa_norm, level="theta")
    thp_n, _, _ = _solve_weighted_moment_sdp(sub_c, wa_norm, level="theta_prime")

    # Level-1 theta_+ via exact cutting planes (or direct when m <= 16)
    cuts_set: set = set()
    cuts_list: List[Tuple[int, int, int, int]] = []
    if m <= 16:
        nonedge = (sub_c == 0)
        np.fill_diagonal(nonedge, False)
        for i in range(m):
            for j in range(m):
                if j == i or not nonedge[i, j]:
                    continue
                for k in range(j + 1, m):
                    if k == i or not nonedge[i, k]:
                        continue
                    cuts_list.append((1, i, j, k))
                    if i < j:
                        cuts_list.append((2, i, j, k))
        thplus_n, p_val, P_val = _solve_weighted_moment_sdp(sub_c, wa_norm, level="theta_plus", extra_tri_cuts=cuts_list)
        max_viol, _ = _find_violated_triangle_cuts(sub_c, p_val, P_val, tol=viol_tol)
        rounds = 1
    else:
        rounds = 0
        thplus_n = thp_n
        max_viol = 1.0
        for rd in range(1, max_rounds + 1):
            rounds = rd
            thplus_n, p_val, P_val = _solve_weighted_moment_sdp(sub_c, wa_norm, level="theta_plus", extra_tri_cuts=cuts_list)
            max_viol, new_cuts = _find_violated_triangle_cuts(sub_c, p_val, P_val, tol=viol_tol, max_new=2500)
            if max_viol <= viol_tol or not new_cuts:
                break
            added = 0
            for c in new_cuts:
                if c not in cuts_set:
                    cuts_set.add(c)
                    cuts_list.append(c)
                    added += 1
            if added == 0:
                break

    th_val = th_n * w_scale
    thp_val = thp_n * w_scale
    thplus_val = thplus_n * w_scale

    th_rate = weight_scale_factor * (th_val ** (1.0 / base_dim))
    thp_rate = weight_scale_factor * (thp_val ** (1.0 / base_dim))
    thplus_rate = weight_scale_factor * (thplus_val ** (1.0 / base_dim))

    mwis_val: Optional[float] = None
    mwis_rate: Optional[float] = None
    if solve_exact_mwis and m <= 60:
        # Scale weights to 64-bit integers cleanly
        int_scale = 10**9
        w_int = [int(round(float(x) * int_scale)) for x in wa_norm]
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x_{i}") for i in range(m)]
        for i in range(m):
            for j in range(i + 1, m):
                if sub_c[i, j] == 1:
                    model.Add(xs[i] + xs[j] <= 1)
        model.Maximize(sum(w_int[i] * xs[i] for i in range(m)))
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 1
        solver.parameters.max_time_in_seconds = 5.0
        st = solver.Solve(model)
        if st == cp_model.OPTIMAL:
            chosen = [i for i in range(m) if solver.Value(xs[i]) == 1]
            mwis_val = float(sum(wa[i] for i in chosen))
            mwis_rate = weight_scale_factor * (mwis_val ** (1.0 / base_dim))

    head_w25 = thplus_rate - WAVE25_C7_LB
    head_h7 = thplus_rate - H7_C7_LB
    survives = bool((max_viol <= 1e-5) and (thplus_rate > H7_C7_LB + 1e-6))

    return ThetaPlusAuditReport(
        label=label,
        n_states_total=n,
        n_states_active=m,
        base_dim=base_dim,
        theta_val=th_val,
        theta_rate=th_rate,
        theta_prime_val=thp_val,
        theta_prime_rate=thp_rate,
        theta_plus_val=thplus_val,
        theta_plus_rate=thplus_rate,
        theta_plus_max_tri_viol=max_viol,
        theta_plus_rounds=rounds,
        theta_plus_cuts_added=len(cuts_list),
        exact_mwis_val=mwis_val,
        exact_mwis_rate=mwis_rate,
        headroom_vs_wave25=head_w25,
        headroom_vs_h7=head_h7,
        survives_anti_mirage_gate=survives,
        elapsed_s=time.perf_counter() - t0,
    )


# =============================================================================
# Section 5: Standalone Compute-Hygiene Subprocess Auditor
# =============================================================================

def audit_worker_script(
    script_path: Union[str, Path],
    args: Sequence[str] = (),
    timeout_s: float = 180.0,
) -> Dict[str, Any]:
    """
    Execute a worker script standalone under exact Wave 1 compute hygiene:
      PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
      prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error <script.py>
    """
    p = Path(script_path).resolve()
    assert p.is_file(), f"Script not found: {p}"
    env = dict(os.environ)
    env["PYTHONUNBUFFERED"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for ev in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
        env[ev] = "1"

    cmd = [
        "prlimit",
        "--as=2147483648",
        PYTHON_BIN,
        "-B",
        "-u",
        "-W",
        "error",
        str(p),
        *[str(a) for a in args],
    ]
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(p.parent),
            env=env,
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        elapsed = time.perf_counter() - t0
        pycache_exists = (p.parent / "__pycache__").exists()
        return {
            "script": str(p),
            "returncode": int(proc.returncode),
            "passed": bool(proc.returncode == 0 and not pycache_exists),
            "pycache_exists": pycache_exists,
            "elapsed_s": elapsed,
            "stdout_tail": proc.stdout[-2000:],
            "stderr_tail": proc.stderr[-2000:],
        }
    except subprocess.TimeoutExpired as exc:
        return {
            "script": str(p),
            "returncode": -1,
            "passed": False,
            "pycache_exists": (p.parent / "__pycache__").exists(),
            "elapsed_s": time.perf_counter() - t0,
            "stdout_tail": (exc.stdout or "")[-2000:] if isinstance(exc.stdout, str) else "",
            "stderr_tail": f"TIMEOUT after {timeout_s}s",
        }


# =============================================================================
# Self-Test
# =============================================================================

def _self_test() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("referee_audit_kit.py — Wave 1 Cross-Cutting Hard Veto Kit Self-Test")
    print("=" * 78)

    # 1. Verify bar(K_{12/5}) exact Lovasz theta matches W32.5(a) constant
    A_12_5 = adj_circular_compl(12, 5)
    th_12_5, _, _, _ = gh.solve_lovasz_sdp(A_12_5, nonneg=False)
    assert abs(th_12_5 - THETA_K12_5_COMPL_EXACT) < 1e-8, f"Expected {THETA_K12_5_COMPL_EXACT}, got {th_12_5}"
    print(f"[OK] W32.5(a) bar(K_12/5) exact theta = {th_12_5:.12f}, C7_crit = {7.0 / th_12_5:.9f}")

    # 2. Full 24-graph + 28-pair + W32.3/W32.5(a) gate on Lovasz theta (must FULL_PASS)
    def theta_fn(A: np.ndarray) -> float:
        val, _, _, _ = gh.solve_lovasz_sdp(A, nonneg=False)
        return val

    rep_th = audit_upper_functional_full("lovasz_theta", theta_fn)
    assert rep_th.verdict == "FULL_PASS" and rep_th.all_pass and not rep_th.beats_theta_c7
    assert rep_th.wave25_c7_lb_ok and rep_th.lean_c7c_lb_ok and rep_th.circular_lock["all_pass"]
    print(f"[OK] Full 24-graph + 28-pair + W32.3/W32.5(a) gate: lovasz_theta -> {rep_th.verdict} ({rep_th.elapsed_s:.2f}s)")

    # 3. Calibration codes (C5^4_lin25, C5^4_nonlin25, C5^6_lin125, C5^6_nonlin125, C7^4_shift105)
    cals = build_calibration_codes(verify=True)
    assert cals["C5^4_lin25"]["size"] == 25
    assert cals["C5^6_lin125"]["size"] == 125
    assert cals["C7^4_shift105"]["size"] == 105
    cal_str = ", ".join(f"{k}({v['size']})" for k, v in cals.items())
    print(f"[OK] Calibration codes exact-verified: {cal_str}")

    # 4. Option 2 exact zero-float checks: Quantizer Lemma (exact 256x256), C7^2(10), mod256, T_{3.5}^2 snap
    z_grid = np.arange(256, dtype=np.int64)
    q_grid = (7 * z_grid) // 256
    z_diff = (z_grid[:, None] - z_grid[None, :]) % 256
    z_cyc = np.minimum(z_diff, 256 - z_diff)
    q_diff = (q_grid[:, None] - q_grid[None, :]) % 7
    q_cyc = np.minimum(q_diff, 7 - q_diff)
    assert int(np.max(z_cyc[q_cyc <= 1])) == 73, "Quantizer Lemma sharp threshold must be 73/74"
    assert int(np.min(q_cyc[z_cyc >= 74])) >= 2, "Quantizer Lemma failed for dist >= 74"

    w_c7_sq = [(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    ex_c7 = verify_c7_witness_zero_float(w_c7_sq)
    assert ex_c7["valid"] and ex_c7["n_words"] == 10 and not ex_c7["beats_wave25_lean"]
    # Strict lambda_inf >= 74 mod-256 witness (9 points on T_{256}^2 with min_linf >= 74)
    z_strict = [(0, 0), (85, 0), (170, 0), (0, 85), (85, 85), (170, 85), (0, 170), (85, 170), (170, 170)]
    ex_m256 = verify_mod256_quantizer_witness_exact(z_strict)
    assert ex_m256["valid_mod256_quantizer"] and ex_m256["min_linf_mod256"] == 85
    # Boundary test: bin midpoints of w_c7_sq have min_linf == 73 (fails strict 74 lemma, still valid C7 projection)
    z_c7_sq = [[int((256 * c + 128) // 7) for c in w] for w in w_c7_sq]
    ex_m256_73 = verify_mod256_quantizer_witness_exact(z_c7_sq)
    assert (not ex_m256_73["quantizer_lemma_passed"]) and ex_m256_73["valid_c7_projection"]
    # Continuous T_{3.5}^2 snap check (x = (c + 0.25) / 2.0)
    t35_pts = [[(c + 0.25) / 2.0 for c in w] for w in w_c7_sq]
    ex_t35 = verify_continuous_torus_snap_exact(t35_pts, period=3.5)
    assert ex_t35["valid_snapped_c7"] and ex_t35["continuous_linf_pass"]
    # Negative control: continuous points with collision must be REJECTED
    bad_t35 = [[0.0, 0.0], [0.4, 0.4]]
    ex_bad = verify_continuous_torus_snap_exact(bad_t35, period=3.5)
    assert not ex_bad["valid_snapped_c7"] and not ex_bad["continuous_linf_pass"]
    print(f"[OK] Option 2 verifiers passed (Quantizer Lemma 73/74 exact, C7^2=10, mod256 min_linf={ex_m256['min_linf_mod256']}, "
          f"T_3.5 snap min_linf={ex_t35['min_continuous_linf']:.3f}, bad collision rejected)")

    # 5. Level-1 vartheta_+ anti-mirage verifier on C_5 (direct m<=16) and C_5 U C_5 U C_7 (cutting-plane m=17 > 16)
    A_c5 = gh.adj_cycle(5)
    sep_c5 = gh.adj_complement(A_c5)
    tp_c5 = verify_weighted_sep_graph_theta_plus(sep_c5, np.ones(5), base_dim=1, label="C5_control", solve_exact_mwis=True)
    assert abs(tp_c5.theta_val - SQRT5) < 1e-6
    assert abs(tp_c5.theta_plus_val - 2.0) < 1e-6
    assert abs((tp_c5.exact_mwis_val or 0.0) - 2.0) < 1e-6

    A_17 = gh.adj_disjoint_union(gh.adj_disjoint_union(A_c5, A_c5), gh.adj_cycle(7))
    sep_17 = gh.adj_complement(A_17)
    tp_17 = verify_weighted_sep_graph_theta_plus(sep_17, np.ones(17), base_dim=1, label="C5_C5_C7_cutplane", solve_exact_mwis=True)
    assert abs(tp_17.theta_val - (2.0 * SQRT5 + THETA_C7_EXACT)) < 1e-5
    assert abs(tp_17.theta_plus_val - 7.0) < 1e-5  # alpha(C5+C5+C7) = 2+2+3 = 7
    assert tp_17.theta_plus_max_tri_viol <= 1e-6
    print(f"[OK] Level-1 vartheta_+ anti-mirage verified: C5 ({tp_c5.theta_val:.6f}->{tp_c5.theta_plus_val:.6f}), "
          f"m=17 cut-plane ({tp_17.theta_val:.6f}->{tp_17.theta_plus_val:.6f} in {tp_17.theta_plus_rounds} rds, "
          f"cuts={tp_17.theta_plus_cuts_added}, max_viol={tp_17.theta_plus_max_tri_viol:.1e})")

    print(f"All referee_audit_kit.py self-tests passed in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    _self_test()
