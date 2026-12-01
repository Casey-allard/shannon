#!/usr/bin/env python3
"""
lab_harness.py — Fast, Reusable Benchmark & Witness Harness for `upper_attack_v6`

Provides:
1. The 8 canonical benchmark graphs from `obstruction_testbed.py`:
     K2, C5, Gilbert32, Haemers27, Schlafli27, C7, C7_compl, C7_sq
   plus `C7_x_C7_compl` (49 vertices, alpha = Theta = theta = 7).
2. Exact verified independent-set witnesses:
     S1(3), S2(10), S3(33), S4(108), S5(367), S5_lin(343), S10(134753)
   plus C5_sq(5) and C7_x_C7_compl(7).
   Loads fast from `witnesses.npz` if present, with exact Lean-parser fallback
   from `/home/callard/shannon/ShannonC7/`.
3. Reusable Lovasz spectral/Fourier helpers on (Z/7Z)^d and (Z/5Z)^d,
   fail-closed 4-gate + Complement-Product Lock evaluator, and Clarabel SDP helpers.

Compute hygiene: single-threaded (num_search_workers=1), memory-safe, fast (< 15s verify).
"""

from __future__ import annotations

import math
import os
import re
import sys
import time
import warnings
from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
from ortools.sat.python import cp_model

warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)

# =============================================================================
# Constants & Authoritative Frontier
# =============================================================================

SHANNON_LEAN_DIR = "/home/callard/shannon/ShannonC7"
WITNESS_NPZ_PATH = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

THETA_C7_EXACT = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7_COMPL_EXACT = 1.0 + 1.0 / math.cos(math.pi / 7.0)
THETA_C5_EXACT = math.sqrt(5.0)

# Authoritative Lean-verified lower bounds (PRIOR_BARRIERS_INDEX.md)
C7_CAPACITY_LB = 3.258839180620259        # Wave25Lower.lean d=330
C7_COMPL_CAPACITY_LB = 2.036699207167477  # ComplementLower.lean d=140
COMPLEMENT_LOCK_MIN_C7C = 7.0 / THETA_C7_EXACT  # 2.1099162641747426

# Lovasz C7 orthonormal representation weights: lambda_0 + lambda_1 + lambda_2 = 1
C7_LAMBDA0 = 1.0 / THETA_C7_EXACT
C7_LAMBDA1 = (2.0 / 7.0) * (1.0 + math.cos(2.0 * math.pi / 7.0) / math.cos(math.pi / 7.0))
C7_LAMBDA2 = (2.0 / 7.0) * (1.0 + math.cos(4.0 * math.pi / 7.0) / math.cos(math.pi / 7.0))
C7_W1 = C7_LAMBDA1 / (2.0 * C7_LAMBDA0)  # ~0.8019377358048383
C7_W2 = C7_LAMBDA2 / (2.0 * C7_LAMBDA0)  # ~0.3568958678922094

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-9,
    "tol_gap_rel": 1e-9,
    "tol_feas": 1e-9,
}

# =============================================================================
# Section 1: Graph Constructors & Benchmark Suite
# =============================================================================

def adj_K2() -> np.ndarray:
    return np.array([[0, 1], [1, 0]], dtype=np.int64)


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64) - A


def adj_strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = A.shape[0], B.shape[0]
    IA = A + np.eye(nA, dtype=np.int64)
    IB = B + np.eye(nB, dtype=np.int64)
    return np.kron(IA, IB) - np.eye(nA * nB, dtype=np.int64)


def adj_sason_gilbert32() -> np.ndarray:
    """Sason's 32-vertex Gilbert graph on {0,1}^5: adj iff Hamming distance in {1, 2}."""
    A = np.zeros((32, 32), dtype=np.int64)
    for u in range(32):
        for v in range(u + 1, 32):
            if (u ^ v).bit_count() in (1, 2):
                A[u, v] = A[v, u] = 1
    return A


def adj_haemers_srg27() -> np.ndarray:
    """Haemers' srg(27, 10, 1, 5) = complement of the Schlafli graph."""
    verts: List[Tuple[str, Any]] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", (i, j)) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int64)
    for i, (t1, v1) in enumerate(verts):
        for j in range(i + 1, 27):
            t2, v2 = verts[j]
            adj = False
            if t1 == "a" and t2 == "b":
                adj = v1 != v2
            elif t1 in ("a", "b") and t2 == "c":
                adj = v1 in v2
            elif t1 == "c" and t2 == "c":
                adj = len(set(v1).intersection(v2)) == 0
            if adj:
                A[i, j] = A[j, i] = 1
    return A


def exact_alpha_cpsat(A: np.ndarray) -> int:
    """Single-threaded exact independence number via OR-Tools CP-SAT."""
    n = A.shape[0]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    status = solver.Solve(model)
    assert status == cp_model.OPTIMAL, f"CP-SAT failed with status {status}"
    return int(round(solver.ObjectiveValue()))


def verify_indep_graph(A: np.ndarray, vertices: List[int]) -> bool:
    """Verify a list of vertex indices is an independent set in graph A."""
    if len(vertices) != len(set(vertices)):
        return False
    sub = A[np.ix_(vertices, vertices)]
    return bool(np.all(sub == 0))


def verify_indep_power(A: np.ndarray, points: np.ndarray) -> bool:
    """Verify rows of `points` (shape m x d) form an independent set in G^{\\boxtimes d}."""
    m, d = points.shape
    if m == 0:
        return True
    # Check uniqueness
    if len(np.unique(points, axis=0)) != m:
        return False
    A_closed = (A > 0) | np.eye(A.shape[0], dtype=bool)
    for i in range(m - 1):
        # confusable with point i across all d coords
        conf = np.ones(m - 1 - i, dtype=bool)
        for k in range(d):
            conf &= A_closed[points[i, k], points[i + 1 :, k]]
            if not np.any(conf):
                break
        if np.any(conf):
            return False
    return True


def verify_indep_c7(points: np.ndarray) -> bool:
    """Fast vectorized verification of independence in C_7^d for moderate |S|."""
    m, d = points.shape
    if m == 0:
        return True
    if len(np.unique(points, axis=0)) != m:
        return False
    for i in range(m - 1):
        diff = np.abs(points[i + 1 :] - points[i])
        close = (diff == 0) | (diff == 1) | (diff == 6)
        if np.any(np.all(close, axis=1)):
            return False
    return True


def verify_indep_c5(points: np.ndarray) -> bool:
    """Fast vectorized verification of independence in C_5^d."""
    m, d = points.shape
    if m == 0:
        return True
    if len(np.unique(points, axis=0)) != m:
        return False
    for i in range(m - 1):
        diff = np.abs(points[i + 1 :] - points[i])
        close = (diff == 0) | (diff == 1) | (diff == 4)
        if np.any(np.all(close, axis=1)):
            return False
    return True


@dataclass
class BenchGraph:
    name: str
    A: np.ndarray
    alpha: int
    theta_lb: float
    theta_lb_source: str
    analytic_theta: float
    minrank_real: Optional[int] = None


REQUIRED_BENCHMARK_GRAPHS: Tuple[str, ...] = (
    "K2",
    "C5",
    "Gilbert32",
    "Haemers27",
    "Schlafli27",
    "C7",
    "C7_compl",
    "C7_sq",
    "C7_x_C7_compl",
)


def load_benchmarks(verify_alpha: bool = False) -> Dict[str, BenchGraph]:
    """Load all 8 obstruction_testbed graphs plus C7_x_C7_compl."""
    A_K2 = adj_K2()
    A_C5 = adj_cycle(5)
    A_Gil = adj_sason_gilbert32()
    A_H27 = adj_haemers_srg27()
    A_S27 = adj_complement(A_H27)
    A_C7 = adj_cycle(7)
    A_C7c = adj_complement(A_C7)
    A_C7sq = adj_strong_prod(A_C7, A_C7)
    A_C7xC7c = adj_strong_prod(A_C7, A_C7c)

    suite = {
        "K2": BenchGraph("K2", A_K2, 1, 1.0, "exact", 1.0, 1),
        "C5": BenchGraph("C5", A_C5, 2, THETA_C5_EXACT, "5-word C5^2 witness", THETA_C5_EXACT, 3),
        "Gilbert32": BenchGraph("Gilbert32", A_Gil, 4, math.sqrt(20.0), "20-word Gil32^2 witness", 16.0 / 3.0, None),
        "Haemers27": BenchGraph("Haemers27", A_H27, 6, 6.0, "alpha(srg(27,10,1,5))=6", 9.0, 7),
        "Schlafli27": BenchGraph("Schlafli27", A_S27, 3, 3.0, "alpha(srg(27,16,10,8))=3", 3.0, 3),
        "C7": BenchGraph("C7", A_C7, 3, C7_CAPACITY_LB, "Wave25Lower.lean d=330", THETA_C7_EXACT, 4),
        "C7_compl": BenchGraph("C7_compl", A_C7c, 2, C7_COMPL_CAPACITY_LB, "ComplementLower.lean d=140", THETA_C7_COMPL_EXACT, 3),
        "C7_sq": BenchGraph("C7_sq", A_C7sq, 10, C7_CAPACITY_LB ** 2, "Theta(C7)^2 lower bound", THETA_C7_EXACT ** 2, None),
        "C7_x_C7_compl": BenchGraph("C7_x_C7_compl", A_C7xC7c, 7, 7.0, "diagonal witness (x,x), Theta=7", 7.0, 7),
    }

    if verify_alpha:
        for name, bg in suite.items():
            a_exact = exact_alpha_cpsat(bg.A)
            assert a_exact == bg.alpha, f"alpha({name}) mismatch: {a_exact} != {bg.alpha}"

    return suite


# =============================================================================
# Section 2: Witness Extraction & Verification
# =============================================================================

def _parse_trie7(expr: str, depth: int) -> np.ndarray:
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", expr)
    pos = 0

    def parse_node(cur_depth: int):
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            res = parse_node(cur_depth)
            assert tokens[pos] == ")"
            pos += 1
            return res
        if tok == ".empty":
            pos += 1
            return []
        if tok == ".leaf":
            pos += 1
            assert cur_depth == 0
            return [()]
        if tok == ".node":
            pos += 1
            assert cur_depth > 0
            out = []
            for digit in range(7):
                for tup in parse_node(cur_depth - 1):
                    out.append((digit,) + tup)
            return out
        raise ValueError(f"Unexpected token {tok}")

    res = parse_node(depth)
    assert pos == len(tokens)
    if not res:
        return np.zeros((0, depth), dtype=np.int64)
    return np.array(res, dtype=np.int64)


def _extract_lean_def_expr(text: str, name: str) -> str:
    m = re.search(rf"(?:private\s+)?def\s+{re.escape(name)}\s*:[^=]*:=\s*", text)
    if not m:
        raise ValueError(f"Could not find def {name}")
    buf = []
    for line in text[m.end() :].splitlines():
        if re.match(r"^(?:private\s+|protected\s+)?(?:def|theorem|lemma|end)\b|^/--", line):
            break
        buf.append(line)
    return "\n".join(buf).strip()


def _extract_witnesses_from_lean() -> Dict[str, Any]:
    with open(os.path.join(SHANNON_LEAN_DIR, "SmallPowers.lean"), "r") as f:
        sp_text = f.read()
    with open(os.path.join(SHANNON_LEAN_DIR, "Pow8Lower.lean"), "r") as f:
        p8_text = f.read()
    with open(os.path.join(SHANNON_LEAN_DIR, "Pow20Lower.lean"), "r") as f:
        p20_text = f.read()

    S1 = np.array([[0], [2], [4]], dtype=np.int64)
    S2 = np.array([
        [0, 1], [0, 3], [1, 5], [2, 0], [2, 2],
        [3, 4], [4, 1], [4, 6], [5, 3], [6, 5],
    ], dtype=np.int64)
    S3 = _parse_trie7(_extract_lean_def_expr(sp_text, "c7Pow3Trie"), 3)
    S4 = _parse_trie7(_extract_lean_def_expr(sp_text, "c7Pow4Trie"), 4)
    slices = [_parse_trie7(_extract_lean_def_expr(sp_text, f"ps367Slice{i}"), 4) for i in range(7)]
    S5 = np.vstack([np.column_stack([np.full(len(sl), i, dtype=np.int64), sl]) for i, sl in enumerate(slices)])

    lin_rows = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                x0 = (-(a + b + 3 * c)) % 7
                x1 = (-(2 * a + 4 * b + c)) % 7
                lin_rows.append([x0, x1, a, b, c])
    S5_lin = np.array(lin_rows, dtype=np.int64)

    g5_B = _parse_trie7(_extract_lean_def_expr(p8_text, "g5_B"), 5)
    g5_N = _parse_trie7(_extract_lean_def_expr(p8_text, "g5_N"), 5)
    g19_names = [
        "g19_HA", "g19_VA", "g19_HB", "g19_VB", "g19_HC", "g19_VC",
        "g19_X001", "g19_X002", "g19_X010", "g19_X020", "g19_X100", "g19_X101", "g19_X200", "g19_X202",
    ]
    g19_map = {"g5_B": g5_B, "g5_N": g5_N}
    for nm in g19_names:
        g19_map[nm] = _parse_trie7(_extract_lean_def_expr(p20_text, nm), 5)

    g5_19_order = [
        "g5_B", "g19_HA", "g19_VA", "g19_HB", "g19_VB", "g19_HC", "g19_VC", "g5_N",
        "g19_X001", "g19_X002", "g19_X010", "g19_X020", "g19_X100", "g19_X101", "g19_X200", "g19_X202",
        "g19_HA", "g19_VB", "g19_VC",
    ]
    sig19 = np.array([0, 2, 1, 4, 3, 6, 5, 7, 9, 8, 11, 10, 14, 15, 12, 13, 16, 17, 18], dtype=np.int64)
    g5_19 = [g19_map[nm] for nm in g5_19_order]
    sg5_19 = [g5_19[int(sig19[i])] for i in range(19)]

    m_sep = re.search(r"def sep19 \(i j : Fin 19\) : Bool :=\s*match i\.val, j with\s*(.*?)\n\n", p20_text, re.S)
    assert m_sep is not None
    sep19 = np.zeros((19, 19), dtype=bool)
    for line in m_sep.group(1).splitlines():
        line = line.strip()
        if not line.startswith("|"):
            continue
        km = re.match(r"\|\s*(\d+|_)\s*,\s*j\s*=>\s*(.*)", line)
        if km:
            i = 18 if km.group(1) == "_" else int(km.group(1))
            for j_str in re.findall(r"j\.val\s*==\s*(\d+)", km.group(2)):
                sep19[i, int(j_str)] = True

    m_rules = re.search(r"private def gao19Rules : Fin 19 → List \(Fin 19 × Fin 19\)\s*(.*?)private theorem gao19Rules_check", p20_text, re.S)
    assert m_rules is not None
    rules = {}
    for line in m_rules.group(1).splitlines():
        line = line.strip()
        if not line.startswith("|"):
            continue
        km = re.match(r"\|\s*(\d+|_)\s*=>\s*\[(.*)\]", line)
        if km:
            k = 18 if km.group(1) == "_" else int(km.group(1))
            rules[k] = [(int(a), int(b)) for a, b in re.findall(r"\((\d+),\s*(\d+)\)", km.group(2))]

    active_pairs = np.array(
        [(p, q) for k in (0, 16, 17, 18) for (p, q) in rules[k]],
        dtype=np.int64,
    )
    return {
        "S1": S1, "S2": S2, "S3": S3, "S4": S4, "S5": S5, "S5_lin": S5_lin,
        "g5_19": g5_19, "sg5_19": sg5_19,
        "active_pairs": active_pairs, "sep19": sep19, "sig19": sig19,
    }


@dataclass
class S10BlockWitness:
    """Block-product representation of S10 (134,753 points in C_7^10)."""
    sg5_19: List[np.ndarray]
    g5_19: List[np.ndarray]
    active_pairs: np.ndarray  # shape (num_pairs, 2)
    sep19: np.ndarray         # shape (19, 19) bool
    sig19: np.ndarray         # shape (19,)

    @property
    def size(self) -> int:
        return sum(len(self.sg5_19[int(p)]) * len(self.g5_19[int(q)]) for p, q in self.active_pairs)

    def materialize(self) -> np.ndarray:
        """Materialize all 134,753 x 10 coordinates as uint8."""
        chunks = []
        for p, q in self.active_pairs:
            A = self.sg5_19[int(p)]
            B = self.g5_19[int(q)]
            if len(A) == 0 or len(B) == 0:
                continue
            A_rep = np.repeat(A, len(B), axis=0)
            B_tile = np.tile(B, (len(A), 1))
            chunks.append(np.hstack([A_rep, B_tile]).astype(np.uint8))
        return np.vstack(chunks)

    def verify_block_structure(self) -> bool:
        """Verify all 19 blocks and pairwise separation imply S10 is an independent set."""
        if not np.array_equal(self.sep19, self.sep19.T):
            return False
        for i in range(19):
            if not verify_indep_c7(self.g5_19[i]):
                return False
            if not verify_indep_c7(self.sg5_19[i]):
                return False
            for j in range(i + 1, 19):
                if self.sep19[i, j]:
                    if len(self.g5_19[i]) > 0 and len(self.g5_19[j]) > 0:
                        if not verify_indep_c7(np.vstack([self.g5_19[i], self.g5_19[j]])):
                            return False
                    if len(self.sg5_19[i]) > 0 and len(self.sg5_19[j]) > 0:
                        if not verify_indep_c7(np.vstack([self.sg5_19[i], self.sg5_19[j]])):
                            return False
        for a in range(len(self.active_pairs)):
            p1, q1 = int(self.active_pairs[a, 0]), int(self.active_pairs[a, 1])
            for b in range(a + 1, len(self.active_pairs)):
                p2, q2 = int(self.active_pairs[b, 0]), int(self.active_pairs[b, 1])
                if not (self.sep19[p1, p2] or self.sep19[q1, q2]):
                    return False
        return self.size == 134753


def load_witnesses(verify: bool = True, use_cache: bool = True) -> Dict[str, Any]:
    """
    Load exact witnesses:
      - C7 powers: S1(3), S2(10), S3(33), S4(108), S5(367), S5_lin(343), S10_blocks(134753)
      - Calibration: C5_sq(5), C7_x_C7_compl(7) (both pair coords and flat 0..48 indices)
    """
    if use_cache and os.path.exists(WITNESS_NPZ_PATH):
        data = np.load(WITNESS_NPZ_PATH)
        raw = {
            "S1": data["S1"].astype(np.int64),
            "S2": data["S2"].astype(np.int64),
            "S3": data["S3"].astype(np.int64),
            "S4": data["S4"].astype(np.int64),
            "S5": data["S5"].astype(np.int64),
            "S5_lin": data["S5_lin"].astype(np.int64),
            "g5_19": [data[f"g5_{i}"].astype(np.int64) for i in range(19)],
            "sg5_19": [data[f"sg5_{i}"].astype(np.int64) for i in range(19)],
            "active_pairs": data["active_pairs"].astype(np.int64),
            "sep19": data["sep19"].astype(bool),
            "sig19": data["sig19"].astype(np.int64),
        }
    else:
        raw = _extract_witnesses_from_lean()

    s10_blocks = S10BlockWitness(
        sg5_19=raw["sg5_19"],
        g5_19=raw["g5_19"],
        active_pairs=raw["active_pairs"],
        sep19=raw["sep19"],
        sig19=raw["sig19"],
    )

    C5_sq = np.array([[x, (2 * x) % 5] for x in range(5)], dtype=np.int64)
    C7_x_C7c_pairs = np.array([[x, x] for x in range(7)], dtype=np.int64)
    C7_x_C7c_flat = np.array([7 * x + x for x in range(7)], dtype=np.int64)

    witnesses = {
        "S1": raw["S1"],
        "S2": raw["S2"],
        "S3": raw["S3"],
        "S4": raw["S4"],
        "S5": raw["S5"],
        "S5_lin": raw["S5_lin"],
        "S10_blocks": s10_blocks,
        "C5_sq": C5_sq,
        "C7_x_C7_compl": C7_x_C7c_pairs,
        "C7_x_C7_compl_flat": C7_x_C7c_flat,
    }

    if verify:
        expected = {"S1": 3, "S2": 10, "S3": 33, "S4": 108, "S5": 367, "S5_lin": 343}
        for name, sz in expected.items():
            pts = witnesses[name]
            assert len(pts) == sz, f"{name} size {len(pts)} != {sz}"
            assert verify_indep_c7(pts), f"{name} failed C7^d independence check!"
        assert s10_blocks.verify_block_structure(), "S10 failed block-separation verification!"
        assert len(C5_sq) == 5 and verify_indep_c5(C5_sq), "C5_sq failed C5^2 independence check!"
        A_C7xC7c = adj_strong_prod(adj_cycle(7), adj_complement(adj_cycle(7)))
        assert len(C7_x_C7c_flat) == 7 and verify_indep_graph(A_C7xC7c, C7_x_C7c_flat.tolist()), (
            "C7_x_C7_compl diagonal failed independence check!"
        )

    return witnesses


# =============================================================================
# Section 3: Exact Fourier / Active-Mode Conservation Helpers on (Z/7Z)^d
# =============================================================================

def indicator_tensor_zn(points: np.ndarray, n: int) -> np.ndarray:
    """Build {0,1} indicator array of shape (n,)*d from integer coordinates `points`."""
    d = points.shape[1]
    arr = np.zeros((n,) * d, dtype=np.float64)
    if len(points) > 0:
        idx = tuple(points[:, k] for k in range(d))
        arr[idx] = 1.0
    return arr


def fft_indicator_zn(points: np.ndarray, n: int) -> np.ndarray:
    """Unnormalized DFT hat(1_S)(omega) = sum_{x in S} exp(-2pi i omega.x / n)."""
    return np.fft.fftn(indicator_tensor_zn(points, n))


def active_mode_summary_c7(points: np.ndarray) -> Dict[str, float]:
    r"""
    Compute exact Stage-1 Active-Mode Conservation Law metrics for S subset C_7^d (d <= 6).
    With unnormalized DFT hat(1_S)(omega) = sum_{x in S} exp(-2pi i omega.x / 7) and mu = 1_S / |S|:
      (1 / (|S| * theta^d)) sum_{omega in {0,+-1,+-2}^d \ {0}} W1^{n1} W2^{n2} |hat(1_S)(omega)|^2 = 1 - rho_d,
      sum_{omega in {0,+-1,+-2}^d \ {0}} W1^{n1} W2^{n2} |hat(mu)(omega)|^2 = (1 - rho_d) / rho_d.
    """
    m, d = points.shape
    f_hat = fft_indicator_zn(points, 7)
    p2 = np.abs(f_hat) ** 2  # Parseval sum = 7^d * |S|
    parseval = float(7 ** d * m)

    # 1D weight vector over Z_7: 0 -> 1, +-1 -> C7_W1, +-2 -> C7_W2, +-3 -> 0
    w1d = np.array([1.0, C7_W1, C7_W2, 0.0, 0.0, C7_W2, C7_W1], dtype=np.float64)
    w_nd = w1d
    for _ in range(d - 1):
        w_nd = np.multiply.outer(w_nd, w1d)

    rho_d = m / (THETA_C7_EXACT ** d)
    weighted_total = float(np.sum(w_nd * p2))
    # Subtract omega = 0 term (weight 1, |hat(1_S)(0)|^2 = m^2)
    # Note: sum_{omega} w_nd(omega) |hat(1_S)(omega)|^2 = |S| * theta(C_7)^d  (exact Lovasz identity!)
    # Wait: let's verify exact normalization!
    # W(x-y) = lambda_0 + lambda_1 cos(2pi(x-y)/7) + lambda_2 cos(4pi(x-y)/7)
    # For independent set S, sum_{x,y in S} W^{otimes d}(x-y) = |S| (only x=y survives since W(0)=1, W(non-edge)=0).
    # In Fourier space: (1/7^d) sum_omega W_hat(omega) |hat(1_S)(omega)|^2 = |S|.
    # Since W_hat(0) = 7*lambda_0, W_hat(+-1) = 7*(lambda_1/2), W_hat(+-2) = 7*(lambda_2/2), W_hat(+-3) = 0,
    # we have lambda_0^d sum_omega W1^{n1} W2^{n2} |hat(1_S)(omega)|^2 = |S|,
    # i.e., (1/|S|) sum_{omega != 0} W1^{n1} W2^{n2} |hat(1_S)(omega)|^2 = (1/lambda_0^d) * (|S|/|S|) - |S| = theta^d - |S|?
    # Dividing by theta^d: (1 / (|S| * theta^d)) * sum_{omega != 0} ... = 1 - rho_d.
    # Let's match exact identity: sum_{omega != 0} (W1^{n1} W2^{n2} / (|S| * theta^d)) |hat(1_S)(omega)|^2 = 1 - rho_d.
    lhs = (weighted_total - float(m * m)) / (m * (THETA_C7_EXACT ** d))
    # Active (m3 == 0, omega != 0) and kernel (m3 >= 1) Parseval shares
    act_mask = w_nd > 0
    dc_energy = float(m * m)
    active_nz_energy = float(np.sum(p2[act_mask])) - dc_energy
    kernel_energy = float(np.sum(p2[~act_mask]))

    return {
        "d": float(d),
        "size": float(m),
        "rate": float(m ** (1.0 / d)),
        "rho_d": float(rho_d),
        "one_minus_rho": float(1.0 - rho_d),
        "active_lhs": float(lhs),
        "conservation_err": float(abs(lhs - (1.0 - rho_d))),
        "dc_share": dc_energy / parseval,
        "active_nz_share": active_nz_energy / parseval,
        "kernel_share": kernel_energy / parseval,
    }


def active_mode_summary_s10(s10: S10BlockWitness) -> Dict[str, float]:
    """
    Exact O(7^5) block-product Fourier verification of Active-Mode Conservation Law for S10.
    Uses hat(1_{S10})(w1, w2) = sum_{(p,q)} hat(1_{sg5[p]})(w1) * hat(1_{g5[q]})(w2).
    """
    # Compute 5D FFTs for all unique blocks
    f_left = [fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)]
    f_right = [fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)]

    w1d = np.array([1.0, C7_W1, C7_W2, 0.0, 0.0, C7_W2, C7_W1], dtype=np.float64)
    w5 = w1d
    for _ in range(4):
        w5 = np.multiply.outer(w5, w1d)
    w5_flat = w5.ravel()
    act5 = (w5_flat > 0).astype(np.float64)

    # Gram matrices G_L[a,b] = sum_{w1} weight(w1) F_L[p_a](w1) conj(F_L[p_b](w1))
    pairs = s10.active_pairs
    P = len(pairs)
    L_mat = np.stack([f_left[int(p)] for p, _ in pairs], axis=0)   # (P, 7^5)
    R_mat = np.stack([f_right[int(q)] for _, q in pairs], axis=0)  # (P, 7^5)

    # Weighted Lovasz sum over all (w1, w2)
    GL_w = (L_mat * w5_flat[None, :]) @ L_mat.conj().T
    GR_w = (R_mat * w5_flat[None, :]) @ R_mat.conj().T
    weighted_total = float(np.real(np.sum(GL_w * GR_w)))

    # Unweighted active mask sum (m3 == 0 in BOTH halves)
    GL_a = (L_mat * act5[None, :]) @ L_mat.conj().T
    GR_a = (R_mat * act5[None, :]) @ R_mat.conj().T
    active_total = float(np.real(np.sum(GL_a * GR_a)))

    m = s10.size
    d = 10
    parseval = float((7 ** d) * m)
    rho_d = m / (THETA_C7_EXACT ** d)
    lhs = (weighted_total - float(m * m)) / (m * (THETA_C7_EXACT ** d))
    dc_energy = float(m * m)
    active_nz_energy = active_total - dc_energy
    kernel_energy = parseval - active_total

    return {
        "d": 10.0,
        "size": float(m),
        "rate": float(m ** 0.1),
        "rho_d": float(rho_d),
        "one_minus_rho": float(1.0 - rho_d),
        "active_lhs": float(lhs),
        "conservation_err": float(abs(lhs - (1.0 - rho_d))),
        "dc_share": dc_energy / parseval,
        "active_nz_share": active_nz_energy / parseval,
        "kernel_share": kernel_energy / parseval,
    }


# =============================================================================
# Section 4: Baseline SDP & Fail-Closed 4-Gate + Complement-Lock Evaluator
# =============================================================================

def solve_lovasz_sdp(A: np.ndarray, nonneg: bool = False) -> Tuple[float, np.ndarray]:
    """Compute Lovasz theta (nonneg=False) or Schrijver theta' (nonneg=True) via Clarabel."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        constraints.append(X[edges[:, 0], edges[:, 1]] == 0)
    if nonneg:
        constraints.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status: {prob.status}"
    return float(prob.value), np.array(X.value, dtype=float)


def evaluate_multiplicative_candidate(
    name: str,
    values: Dict[str, Optional[float]],
    suite: Dict[str, BenchGraph],
    eps: float = 1e-6,
) -> Dict[str, Any]:
    """
    Fail-closed evaluator for single-letter \\boxtimes-submultiplicative functionals phi(G).
    Checks:
      G1: phi(G) >= theta_lb(G) on all 9 benchmark graphs
      G2: 10 <= phi(C7_sq) <= phi(C7)^2
      G3: phi(Haemers27) * phi(Schlafli27) >= 27
      G4: phi(C7) * phi(C7_compl) >= 7 AND phi(C7_x_C7_compl) <= phi(C7) * phi(C7_compl)
      Complement-Lock: reports whether phi(C7_compl) > 7/theta(C7) and phi(C7) < 3.5 / < theta(C7)
    """
    missing = [g for g in REQUIRED_BENCHMARK_GRAPHS if values.get(g) is None]
    g1_fail = []
    for g in REQUIRED_BENCHMARK_GRAPHS:
        v = values.get(g)
        if v is None:
            continue
        if not (isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v))):
            g1_fail.append(f"{g}(non-finite)")
        elif float(v) < suite[g].theta_lb - eps:
            g1_fail.append(f"{g}({float(v):.6f} < {suite[g].theta_lb:.6f})")

    g1 = (len(missing) == 0 and len(g1_fail) == 0)
    v7 = values.get("C7")
    v7c = values.get("C7_compl")
    v7sq = values.get("C7_sq")
    v7x7c = values.get("C7_x_C7_compl")
    vH = values.get("Haemers27")
    vS = values.get("Schlafli27")

    g2 = (v7 is not None and v7sq is not None and (10.0 - eps <= v7sq <= v7 * v7 + eps))
    g3 = (vH is not None and vS is not None and (vH * vS >= 27.0 - eps))
    g4 = (
        v7 is not None and v7c is not None
        and (v7 * v7c >= 7.0 - eps)
        and (v7x7c is None or v7x7c <= v7 * v7c + eps)
    )
    all_pass = g1 and g2 and g3 and g4
    escapes_lock = (v7c is not None and v7c > COMPLEMENT_LOCK_MIN_C7C + eps)
    beats_35 = (v7 is not None and v7 < 3.5 - eps)
    beats_theta = (v7 is not None and v7 < THETA_C7_EXACT - eps)

    return {
        "name": name,
        "missing": missing,
        "g1_pass": g1,
        "g1_failures": g1_fail,
        "g2_pass": g2,
        "g3_pass": g3,
        "g4_pass": g4,
        "all_pass": all_pass,
        "escapes_complement_lock": escapes_lock,
        "tier2_candidate": all_pass and escapes_lock and beats_35,
        "tier1_breakthrough": all_pass and beats_theta,
    }


# =============================================================================
# Section 5: Fast Self-Verification CLI
# =============================================================================

def run_self_verify() -> None:
    t0 = time.perf_counter()
    print("=== upper_attack_v6 lab_harness self-verification ===")

    suite = load_benchmarks(verify_alpha=True)
    t_bench = time.perf_counter() - t0
    print(f"[1/3] Benchmarks loaded & exact CP-SAT alpha verified ({len(suite)} graphs) in {t_bench:.2f}s:")
    for name in REQUIRED_BENCHMARK_GRAPHS:
        bg = suite[name]
        print(f"  - {name:14s}: n={bg.A.shape[0]:2d}, edges={int(bg.A.sum()//2):3d}, alpha={bg.alpha:2d}, lb={bg.theta_lb:.6f}, theta={bg.analytic_theta:.6f}")

    t1 = time.perf_counter()
    wits = load_witnesses(verify=True)
    t_wit = time.perf_counter() - t1
    print(f"[2/3] Witnesses loaded & independence verified in {t_wit:.2f}s:")
    print(f"  - C7 powers: S1={len(wits['S1'])}, S2={len(wits['S2'])}, S3={len(wits['S3'])}, S4={len(wits['S4'])}, S5={len(wits['S5'])}, S5_lin={len(wits['S5_lin'])}, S10={wits['S10_blocks'].size}")
    print(f"  - Calibration: C5_sq={len(wits['C5_sq'])}, C7_x_C7_compl={len(wits['C7_x_C7_compl'])}")

    t2 = time.perf_counter()
    print("[3/3] Active-Mode Conservation Law & Spectral Check:")
    print(f"  {'Witness':8s} | {'d':>2s} | {'|S|':>7s} | {'rho_d':>8s} | {'1-rho_d':>8s} | {'cons_err':>9s} | {'active%':>7s} | {'kernel%':>7s}")
    for wname in ("S1", "S2", "S3", "S4", "S5", "S5_lin"):
        s = active_mode_summary_c7(wits[wname])
        assert s["conservation_err"] < 1e-12, f"{wname} conservation err {s['conservation_err']}"
        print(
            f"  {wname:8s} | {int(s['d']):2d} | {int(s['size']):7d} | {s['rho_d']:8.6f} | "
            f"{s['one_minus_rho']:8.6f} | {s['conservation_err']:9.2e} | {100*s['active_nz_share']:6.3f}% | {100*s['kernel_share']:6.3f}%"
        )
    s10_sum = active_mode_summary_s10(wits["S10_blocks"])
    assert s10_sum["conservation_err"] < 1e-12, f"S10 conservation err {s10_sum['conservation_err']}"
    print(
        f"  {'S10':8s} | {int(s10_sum['d']):2d} | {int(s10_sum['size']):7d} | {s10_sum['rho_d']:8.6f} | "
        f"{s10_sum['one_minus_rho']:8.6f} | {s10_sum['conservation_err']:9.2e} | {100*s10_sum['active_nz_share']:6.3f}% | {100*s10_sum['kernel_share']:6.3f}%"
    )

    # Sanity check Lovasz baseline evaluator
    theta_vals = {name: suite[name].analytic_theta for name in REQUIRED_BENCHMARK_GRAPHS}
    gate = evaluate_multiplicative_candidate("Lovasz_theta_baseline", theta_vals, suite)
    assert gate["all_pass"] and not gate["escapes_complement_lock"] and not gate["tier1_breakthrough"]

    total_time = time.perf_counter() - t0
    print(f"=== ALL CHECKS PASSED in {total_time:.2f}s (budget <= 15.0s) ===")


if __name__ == "__main__":
    run_self_verify()
