#!/usr/bin/env python3
"""
benchmark_kit.py — Standalone Engineering & Benchmark Kit for the
Theta(C7) New-Mathematics Invention Lab.

Provides:
  1. Exact adjacency matrices (adj, complements, strong products) for:
       C5, C7, C7_compl, C5_sq, C7_sq, C7_cube,
       plus K2, Gilbert32, Haemers27, Schlafli27.
  2. Explicit verified optimal (and nonlinear) independent sets:
       C5(2), C5^2(5), C7(3), C7^2(10), C7^3(33), C7^4(108), C7^5(367),
       C7_compl(2), C7_compl^2(4), C7_compl^4(17),
     plus optional loader for all 1,016 Aut(C7^3)-orbits of 33-sets.
  3. Exact Lovasz optimal umbrella vectors (orthonormal representations & handles),
     primal/dual SDP matrices, and active-shell Fourier spectral masks
     (|hat(1_I)|^2 energy fractions on active modes) for C5, C7, C7_compl.
  4. Unified Charter Gate Checker `check_gates(f_fn, name=...)` testing:
       - G1: f(C5) >= sqrt(5) (plus benchmark sandwich alpha <= Theta_lb <= f <= chi_bar)
       - G2: f(C7) * f(C7_compl) >= 7 AND whether f(C7_compl) > 2.109916
       - G3: f(G x H) <= f(G) * f(H) across small strong products
       - G4: f(C7) < 3.3176672074, interfacing with gate_harness.py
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

import math
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

THETA_C5_EXACT: float = math.sqrt(5.0)
THETA_C7_EXACT: float = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7_COMPL_EXACT: float = 1.0 + 1.0 / math.cos(math.pi / 7.0)
THETA_C7_GATE_CUTOFF: float = 3.3176672074
THETA_C7_COMPL_TARGET: float = THETA_C7_COMPL_EXACT  # 2.109916264174746...

W2B_C7_LB: float = 3258838151461088 / 10**15   # 3.258838151461088 (Lean d=660)
LEAN_C7C_LB: float = 2036581869953041 / 10**15  # 2.036581869953041 (Lean d=140)

GATE_HARNESS_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/agent6_synthesis")
C7_CUBE_ORBITS_PATH = Path("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt")


def _try_import_gate_harness() -> Optional[Any]:
    if not (GATE_HARNESS_DIR / "gate_harness.py").is_file():
        return None
    if str(GATE_HARNESS_DIR) not in sys.path:
        sys.path.insert(0, str(GATE_HARNESS_DIR))
    import gate_harness  # type: ignore
    return gate_harness


# ---------------------------------------------------------------------------
# Section 1: Exact Adjacency Matrices & Graph Constructors
# ---------------------------------------------------------------------------

def adj_K2() -> np.ndarray:
    """Adjacency matrix of K2."""
    return np.array([[0, 1], [1, 0]], dtype=np.int8)


def adj_cycle(n: int) -> np.ndarray:
    """Adjacency matrix of the n-cycle C_n (vertices 0..n-1)."""
    if n < 3:
        raise ValueError(f"Cycle length must be >= 3, got {n}")
    A = np.zeros((n, n), dtype=np.int8)
    idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1
    A[idx, (idx - 1) % n] = 1
    return A


def adj_complement(A: np.ndarray) -> np.ndarray:
    """Adjacency matrix of the graph complement."""
    n = A.shape[0]
    out = np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8) - A.astype(np.int8)
    return out


def adj_strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Adjacency matrix of the strong product G boxtimes H."""
    nA, nB = A.shape[0], B.shape[0]
    IA = A.astype(np.int8) + np.eye(nA, dtype=np.int8)
    IB = B.astype(np.int8) + np.eye(nB, dtype=np.int8)
    return (np.kron(IA, IB) - np.eye(nA * nB, dtype=np.int8)).astype(np.int8)


def adj_strong_pow(A: np.ndarray, d: int) -> np.ndarray:
    """Adjacency matrix of the d-fold strong power G^{boxtimes d}."""
    if d < 1:
        raise ValueError(f"Power d must be >= 1, got {d}")
    cur = A.astype(np.int8).copy()
    for _ in range(d - 1):
        cur = adj_strong_prod(cur, A)
    return cur


def adj_sason_gilbert32() -> np.ndarray:
    """Sason's 32-vertex Gilbert graph on {0,1}^5: adj iff Hamming distance in {1, 2}."""
    A = np.zeros((32, 32), dtype=np.int8)
    for u in range(32):
        for v in range(u + 1, 32):
            if (u ^ v).bit_count() in (1, 2):
                A[u, v] = A[v, u] = 1
    return A


def adj_haemers_srg27() -> np.ndarray:
    """Haemers' srg(27, 10, 1, 5) = complement of the Schlafli graph."""
    verts: List[Tuple[str, Any]] = [("a", i) for i in range(6)] + [("b", i) for i in range(6)]
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", (i, j)))
    A = np.zeros((27, 27), dtype=np.int8)
    for idx1, (t1, v1) in enumerate(verts):
        for idx2 in range(idx1 + 1, 27):
            t2, v2 = verts[idx2]
            adj = False
            if t1 == "a" and t2 == "b":
                adj = (v1 != v2)
            elif t1 in ("a", "b") and t2 == "c":
                adj = (v1 in v2)
            elif t1 == "c" and t2 == "c":
                adj = len(set(v1).intersection(v2)) == 0
            if adj:
                A[idx1, idx2] = A[idx2, idx1] = 1
    return A


def build_standard_graphs(include_harness_graphs: bool = True) -> Dict[str, np.ndarray]:
    """Return exact adjacency matrices for all standard invention-lab graphs."""
    A_C5 = adj_cycle(5)
    A_C7 = adj_cycle(7)
    A_C7c = adj_complement(A_C7)
    graphs: Dict[str, np.ndarray] = {
        "C5": A_C5,
        "C7": A_C7,
        "C7_compl": A_C7c,
        "C5_sq": adj_strong_pow(A_C5, 2),
        "C7_sq": adj_strong_pow(A_C7, 2),
        "C7_cube": adj_strong_pow(A_C7, 3),
    }
    if include_harness_graphs:
        A_H27 = adj_haemers_srg27()
        graphs.update({
            "K2": adj_K2(),
            "Gilbert32": adj_sason_gilbert32(),
            "Haemers27": A_H27,
            "Schlafli27": adj_complement(A_H27),
        })
    return graphs


# ---------------------------------------------------------------------------
# Section 2: Explicit Verified Optimal & Nonlinear Independent Sets
# ---------------------------------------------------------------------------

def encode_base_words(words: Sequence[Sequence[int]], base: int) -> List[int]:
    """Encode d-tuples in {0..base-1}^d to base-`base` integers."""
    out: List[int] = []
    for w in words:
        v = 0
        for c in w:
            v = v * base + int(c)
        out.append(v)
    return out


def decode_base_words(codes: Sequence[int], base: int, dim: int) -> List[Tuple[int, ...]]:
    """Decode base-`base` integers to d-tuples in {0..base-1}^d."""
    out: List[Tuple[int, ...]] = []
    for code in codes:
        x = int(code)
        digits = [0] * dim
        for pos in range(dim - 1, -1, -1):
            x, rem = divmod(x, base)
            digits[pos] = rem
        if x != 0:
            raise ValueError(f"Code {code} exceeds {base}^{dim}")
        out.append(tuple(digits))
    return out


def verify_indep_graph(A: np.ndarray, vertices: Sequence[int]) -> bool:
    """Zero-float integer verification that `vertices` is independent in graph A."""
    vs = [int(v) for v in vertices]
    n = A.shape[0]
    if len(vs) != len(set(vs)):
        return False
    if any(v < 0 or v >= n for v in vs):
        return False
    if not vs:
        return True
    sub = A[np.ix_(vs, vs)]
    return not bool(np.any(sub != 0))


def verify_cycle_power_indep(
    words: Sequence[Sequence[int]],
    n: int = 7,
    complement: bool = False,
) -> bool:
    """
    Exact integer check that `words` is an independent set in C_n^{boxtimes d}
    (or (C_n^c)^{boxtimes d} if complement=True), without allocating the n^d x n^d graph.
    """
    if len(words) == 0:
        return True
    arr = np.asarray(words, dtype=np.int64)
    if arr.ndim != 2:
        return False
    N, d = arr.shape
    if d == 0 or np.any((arr < 0) | (arr >= n)):
        return False
    if len({tuple(int(x) for x in row) for row in arr}) != N:
        return False

    chunk = max(1, min(N, 256))
    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        diff = (arr[i0:i1, None, :] - arr[None, :, :]) % n
        if not complement:
            bad_coord = (diff == 0) | (diff == 1) | (diff == n - 1)
        else:
            bad_coord = (diff != 1) & (diff != n - 1)
        confusable = np.all(bad_coord, axis=2)
        for r in range(i1 - i0):
            confusable[r, i0 + r] = False
        if np.any(confusable):
            return False
    return True


# Canonical Lean-4-kernel-verified witnesses from ShannonC7/SmallPowers.lean (base-7 encoded)
_C7_POW3_33_CODES: Tuple[int, ...] = (
    8, 30, 32, 42, 47, 60, 62, 70, 94, 107, 122, 124, 139, 141, 151, 153,
    161, 176, 186, 198, 215, 220, 230, 250, 252, 267, 282, 284, 287, 297, 311, 313, 328,
)

_C7_POW4_108_CODES: Tuple[int, ...] = (
    15, 45, 59, 89, 103, 133, 147, 172, 177, 223, 240, 260, 270, 284, 295, 321,
    348, 367, 372, 392, 411, 455, 485, 499, 529, 543, 580, 594, 617, 647, 678, 700,
    724, 744, 768, 788, 807, 812, 839, 851, 902, 925, 939, 955, 969, 999, 1023, 1052,
    1076, 1096, 1120, 1147, 1164, 1184, 1208, 1228, 1247, 1259, 1321, 1326, 1351, 1356, 1385, 1409,
    1429, 1453, 1473, 1492, 1504, 1536, 1566, 1580, 1610, 1624, 1654, 1684, 1708, 1737, 1761, 1781,
    1812, 1825, 1849, 1869, 1893, 1913, 1932, 1937, 1976, 2006, 2011, 2041, 2043, 2071, 2094, 2108,
    2133, 2138, 2177, 2201, 2221, 2245, 2265, 2289, 2316, 2333, 2363, 2400,
)

_C7_POW5_367_CODES: Tuple[int, ...] = (
    45, 89, 133, 172, 177, 223, 260, 295, 348, 392, 485, 529, 580, 617, 647, 700,
    744, 788, 839, 925, 955, 969, 999, 1052, 1057, 1096, 1147, 1184, 1228, 1321, 1356, 1392,
    1409, 1429, 1473, 1566, 1610, 1654, 1684, 1708, 1737, 1749, 1781, 1832, 1869, 1913, 2006, 2041,
    2094, 2138, 2177, 2221, 2265, 2316, 2400, 2416, 2460, 2504, 2548, 2641, 2671, 2685, 2722, 2768,
    2773, 2812, 2856, 2900, 2944, 2995, 3079, 3125, 3169, 3208, 3213, 3252, 3303, 3340, 3424, 3477,
    3521, 3565, 3609, 3648, 3660, 3727, 3854, 3893, 3905, 3937, 3981, 4025, 4162, 4213, 4250, 4294,
    4333, 4338, 4377, 4412, 4472, 4509, 4602, 4646, 4690, 4734, 4764, 4841, 4892, 4924, 4929, 4968,
    5012, 5056, 5140, 5151, 5237, 5281, 5325, 5364, 5369, 5443, 5496, 5540, 5633, 5677, 5721, 5751,
    5765, 5802, 5848, 5892, 5936, 5980, 6073, 6124, 6147, 6181, 6225, 6318, 6369, 6406, 6450, 6480,
    6504, 6533, 6577, 6628, 6665, 6758, 6802, 6832, 6885, 6890, 6936, 6973, 7017, 7061, 7105, 7189,
    7212, 7256, 7307, 7393, 7437, 7481, 7511, 7564, 7615, 7652, 7696, 7789, 7833, 7863, 7921, 7923,
    7960, 8004, 8048, 8092, 8136, 8220, 8280, 8317, 8356, 8361, 8400, 8444, 8572, 8601, 8606, 8645,
    8689, 8733, 8784, 8821, 8958, 9002, 9041, 9046, 9092, 9129, 9173, 9257, 9261, 9354, 9398, 9449,
    9481, 9486, 9525, 9560, 9632, 9637, 9676, 9720, 9771, 9808, 9852, 9936, 9989, 10033, 10077, 10079,
    10116, 10160, 10204, 10288, 10292, 10385, 10436, 10473, 10512, 10517, 10556, 10591, 10644, 10695, 10732, 10825,
    10869, 10889, 10913, 10943, 10977, 11070, 11114, 11158, 11197, 11202, 11248, 11283, 11329, 11373, 11417, 11510,
    11554, 11605, 11628, 11642, 11681, 11725, 11769, 11813, 11864, 11950, 11980, 12008, 12101, 12145, 12189, 12233,
    12272, 12307, 12360, 12404, 12448, 12541, 12585, 12629, 12659, 12712, 12756, 12800, 12887, 12981, 13011, 13016,
    13069, 13108, 13113, 13195, 13239, 13368, 13404, 13441, 13485, 13529, 13573, 13666, 13696, 13761, 13793, 13798,
    13837, 13881, 13925, 13969, 14053, 14106, 14150, 14194, 14233, 14238, 14277, 14328, 14363, 14427, 14471, 14515,
    14566, 14603, 14696, 14731, 14733, 14784, 14823, 14828, 14874, 14911, 14955, 14999, 15136, 15180, 15231, 15263,
    15268, 15307, 15351, 15386, 15439, 15490, 15576, 15620, 15664, 15708, 15738, 15866, 15948, 15953, 15992, 16043,
    16046, 16124, 16175, 16261, 16305, 16349, 16400, 16423, 16483, 16520, 16564, 16657, 16708, 16745, 16775,
)


def _build_c7_compl_pow4_17() -> List[Tuple[int, int, int, int]]:
    def srot(w: Tuple[int, int, int, int]) -> Tuple[int, int, int, int]:
        a, b, c, d = w
        return (b, c, d, (-a) % 7)

    words_set = set()
    for s in ((0, 0, 0, 0), (0, 2, 4, 1), (1, 2, 4, 3)):
        cur = s
        for _ in range(8):
            words_set.add(cur)
            cur = srot(cur)
    return sorted(words_set)


def get_witness(name: str, verify: bool = True) -> List[Tuple[int, ...]]:
    """
    Return an explicit verified optimal / nonlinear independent set by name:
      'C5' (2), 'C5_sq' (5), 'C7' (3), 'C7_sq' (10), 'C7_cube' (33),
      'C7_p4' (108), 'C7_p5' (367),
      'C7_compl' (2), 'C7_compl_sq' (4), 'C7_compl_p4' (17).
    """
    specs: Dict[str, Tuple[int, bool, Callable[[], List[Tuple[int, ...]]]]] = {
        "C5": (5, False, lambda: [(0,), (2,)]),
        "C5_sq": (5, False, lambda: [(t, (2 * t) % 5) for t in range(5)]),
        "C7": (7, False, lambda: [(0,), (2,), (4,)]),
        "C7_sq": (7, False, lambda: [(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]),
        "C7_cube": (7, False, lambda: decode_base_words(_C7_POW3_33_CODES, 7, 3)),
        "C7_p4": (7, False, lambda: decode_base_words(_C7_POW4_108_CODES, 7, 4)),
        "C7_p5": (7, False, lambda: decode_base_words(_C7_POW5_367_CODES, 7, 5)),
        "C7_compl": (7, True, lambda: [(0,), (1,)]),
        "C7_compl_sq": (7, True, lambda: [(0, 0), (0, 1), (1, 0), (1, 1)]),
        "C7_compl_p4": (7, True, _build_c7_compl_pow4_17),
    }
    if name not in specs:
        raise KeyError(f"Unknown witness {name!r}; valid: {list(specs)}")
    base_n, is_compl, builder = specs[name]
    words = builder()
    if verify:
        ok = verify_cycle_power_indep(words, n=base_n, complement=is_compl)
        if not ok:
            raise AssertionError(f"Witness {name!r} failed independence verification!")
    return words


def build_verified_witnesses(verify: bool = True) -> Dict[str, List[Tuple[int, ...]]]:
    """Return all 10 explicit verified independent-set witnesses."""
    names = (
        "C5", "C5_sq",
        "C7", "C7_sq", "C7_cube", "C7_p4", "C7_p5",
        "C7_compl", "C7_compl_sq", "C7_compl_p4",
    )
    return {name: get_witness(name, verify=verify) for name in names}


def load_c7_cube_all_33_orbits(
    limit: Optional[int] = None,
    path: Path = C7_CUBE_ORBITS_PATH,
) -> List[List[Tuple[int, int, int]]]:
    """
    Fast loader for the 1,016 Aut(C7^3)-orbit representatives of 33-word independent sets
    in C7^{boxtimes 3} from /home/callard/shannon/search/upper/c7_cube_33_orbits.txt.
    """
    if not path.is_file():
        raise FileNotFoundError(f"Orbit file not found: {path}")
    orbits: List[List[Tuple[int, int, int]]] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) != 10:
                continue
            words: List[Tuple[int, int, int]] = []
            for x, hex_mask in enumerate(parts[3:]):
                m = int(hex_mask, 16)
                while m:
                    lsb = m & -m
                    bit = lsb.bit_length() - 1
                    y, z = divmod(bit, 7)
                    words.append((x, y, z))
                    m ^= lsb
            orbits.append(words)
            if limit is not None and len(orbits) >= limit:
                break
    return orbits


# ---------------------------------------------------------------------------
# Section 3: Lovasz Optimal Umbrella Vectors & Active-Shell Fourier Masks
# ---------------------------------------------------------------------------

@dataclass
class LovaszSpectralData:
    name: str
    n: int
    theta: float
    U: np.ndarray                     # (n, r) unit umbrella vectors: U[i]@U[j]=0 on non-edges
    handle: np.ndarray                # (r,) unit handle: (handle @ U[i])^2 = 1 / theta
    gram_umbrella: np.ndarray         # U @ U.T (= n * X_{G^c}^*)
    gram_primal_sdp: np.ndarray       # X_G^*: Tr=1, X_ij=0 on edges, sum(X)=theta
    dual_matrix: np.ndarray           # Z_G: Z_ii=1, Z_ij=1 on non-edges, lambda_max(Z)=theta
    primal_active_modes: Tuple[int, ...]
    umbrella_active_modes: Tuple[int, ...]
    primal_fourier_weights: np.ndarray    # (n,) eigenvalues of X_G^*, sum=1
    umbrella_fourier_weights: np.ndarray  # (n,) eigenvalues of U @ U.T, mode0=n/theta


def _circulant_fourier_diag(M: np.ndarray) -> np.ndarray:
    n = M.shape[0]
    F = np.fft.fft(np.eye(n)) / math.sqrt(n)
    return np.real(np.diag(F.conj().T @ M @ F))


def _umbrella_from_circulant_weights(weights: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Given nonnegative DFT eigenvalues `weights` (symmetric w[k] == w[-k], sum(w) == n),
    construct explicit real unit umbrella vectors U of shape (n, r) and handle c=(1,0,...,0)
    such that (U @ U.T)[x, y] = (1/n) sum_k w[k] cos(2 pi k (x-y)/n) and c @ U[x] = sqrt(w[0]/n).
    """
    n = len(weights)
    cols: List[np.ndarray] = []
    xs = np.arange(n, dtype=float)
    cols.append(np.full(n, math.sqrt(weights[0] / n), dtype=float))
    for k in range(1, (n + 1) // 2):
        wk = float(weights[k])
        if wk > 1e-12:
            amp = math.sqrt(2.0 * wk / n)
            ang = 2.0 * math.pi * k * xs / n
            cols.append(amp * np.cos(ang))
            cols.append(amp * np.sin(ang))
    U = np.column_stack(cols)
    handle = np.zeros(U.shape[1], dtype=float)
    handle[0] = 1.0
    return U, handle


def build_lovasz_spectral_data(graph_name: str) -> LovaszSpectralData:
    """
    Construct exact analytic Lovasz umbrella vectors, primal/dual SDP matrices,
    and active-shell Fourier spectral masks for C5, C7, or C7_compl.
    """
    if graph_name not in ("C5", "C7", "C7_compl"):
        raise KeyError(f"Unsupported graph {graph_name!r}; expected 'C5', 'C7', or 'C7_compl'")

    n = 5 if graph_name == "C5" else 7
    A_cycle = adj_cycle(n).astype(float)
    A = adj_complement(A_cycle).astype(float) if graph_name == "C7_compl" else A_cycle

    if graph_name in ("C5", "C7"):
        m = (n - 1) // 2
        c_pi = math.cos(math.pi / n)
        theta = (n * c_pi) / (1.0 + c_pi)
        # Primal SDP X^* supported on {0, +-m}
        x_hat = np.zeros(n, dtype=float)
        x_hat[0] = theta / n
        x_hat[m] = x_hat[n - m] = (1.0 - x_hat[0]) / 2.0
        # Umbrella Gram G_u = I + (1 / (2 cos(pi/n))) A_{C_n}, zero on {+-m}
        g_u_hat = np.array(
            [1.0 + math.cos(2.0 * math.pi * k / n) / c_pi for k in range(n)],
            dtype=float,
        )
        g_u_hat[m] = 0.0
        g_u_hat[n - m] = 0.0
        # Dual matrix Z = J + c A_{C_n} with lambda_max(Z) = theta on {0, +-m}
        c_dual = -n / (2.0 * (1.0 + c_pi))
        Z = np.ones((n, n), dtype=float) + c_dual * A_cycle
        primal_modes = (0, m, n - m)
        umb_modes = tuple(k for k in range(n) if k not in (m, n - m))
    else:
        # C7_compl: primal and umbrella roles swap with C7!
        c_pi = math.cos(math.pi / 7.0)
        theta_c7 = (7.0 * c_pi) / (1.0 + c_pi)
        theta = 1.0 + 1.0 / c_pi  # 7 / theta_c7
        # Primal SDP X^* of C7_compl is (1/7) G_{u, C7}
        x_hat = np.array(
            [(1.0 + math.cos(2.0 * math.pi * k / 7.0) / c_pi) / 7.0 for k in range(7)],
            dtype=float,
        )
        x_hat[3] = 0.0
        x_hat[4] = 0.0
        # Umbrella Gram G_u of C7_compl is 7 * X_{C7}^*
        g_u_hat = np.zeros(7, dtype=float)
        g_u_hat[0] = theta_c7
        g_u_hat[3] = g_u_hat[4] = (7.0 - theta_c7) / 2.0
        # Dual matrix Z of C7_compl: Z_ii = 1, Z_ij = 1 on edges of C7 (non-edges of C7_compl),
        # and Z = theta * I - (theta - 1) * (G_u - (1/theta) J) / (1 - 1/theta)
        # Equivalently Z has eigenvalues: theta on modes {0,1,2,5,6}, and < theta on {3,4}!
        # Let's determine exact Z = J + y_2 A_2 + y_3 A_3 where A_2, A_3 are dist-2, dist-3 edges:
        # Z_{0,0}=1, Z_{0,1}=1, so in Fourier: Z = 7*X_compl dual -> solve Z_0d = [1, 1, a, b, b, a, 1]
        #Wait: Z has eig theta on {0,1,2,5,6}: sum_{d} Z_0d cos(2pi k d/7) = theta for k=0,1,2!
        # Let d2, d3 = Z_{0,2}, Z_{0,3}.
        # k=0: 3 + 2 d2 + 2 d3 = theta
        # k=1: 1 + 2 cos(2pi/7) + 2 d2 cos(4pi/7) + 2 d3 cos(6pi/7) = theta
        # k=2: 1 + 2 cos(4pi/7) + 2 d2 cos(6pi/7) + 2 d3 cos(2pi/7) = theta
        mat = np.array([
            [2.0, 2.0],
            [2.0 * math.cos(4.0 * math.pi / 7.0), 2.0 * math.cos(6.0 * math.pi / 7.0)],
        ])
        rhs = np.array([
            theta - 3.0,
            theta - 1.0 - 2.0 * math.cos(2.0 * math.pi / 7.0),
        ])
        d2, d3 = np.linalg.solve(mat, rhs)
        row0 = np.array([1.0, 1.0, d2, d3, d3, d2, 1.0], dtype=float)
        Z = np.array([[row0[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=float)
        primal_modes = (0, 1, 2, 5, 6)
        umb_modes = (0, 3, 4)

    U, handle = _umbrella_from_circulant_weights(g_u_hat)
    G_u = U @ U.T
    # Build primal X^* from its Fourier eigenvalues x_hat
    F = np.fft.fft(np.eye(n)) / math.sqrt(n)
    X_primal = np.real(F @ np.diag(x_hat) @ F.conj().T)

    # Strict invariant self-checks
    assert np.allclose(np.diag(G_u), 1.0, atol=1e-12)
    non_edges = (A == 0) & (np.eye(n) == 0)
    assert np.allclose(G_u[non_edges], 0.0, atol=1e-12)
    assert np.allclose((U @ handle) ** 2, 1.0 / theta, atol=1e-12)
    assert np.allclose(np.trace(X_primal), 1.0, atol=1e-12)
    assert np.allclose(X_primal[A == 1], 0.0, atol=1e-12)
    assert math.isclose(float(np.sum(X_primal)), theta, abs_tol=1e-11)
    assert np.allclose(np.diag(Z), 1.0, atol=1e-12)
    assert np.allclose(Z[non_edges], 1.0, atol=1e-12)
    assert math.isclose(float(np.max(np.linalg.eigvalsh(Z))), theta, abs_tol=1e-11)

    return LovaszSpectralData(
        name=graph_name,
        n=n,
        theta=theta,
        U=U,
        handle=handle,
        gram_umbrella=G_u,
        gram_primal_sdp=X_primal,
        dual_matrix=Z,
        primal_active_modes=primal_modes,
        umbrella_active_modes=umb_modes,
        primal_fourier_weights=x_hat,
        umbrella_fourier_weights=g_u_hat,
    )


def build_all_lovasz_spectral_data() -> Dict[str, LovaszSpectralData]:
    """Return LovaszSpectralData for C5, C7, and C7_compl."""
    return {name: build_lovasz_spectral_data(name) for name in ("C5", "C7", "C7_compl")}


def fourier_energy_profile(
    words: Sequence[Sequence[int]],
    n: int,
    primal_modes: Optional[Sequence[int]] = None,
    umbrella_modes: Optional[Sequence[int]] = None,
    umbrella_weights: Optional[Sequence[float]] = None,
) -> Dict[str, Any]:
    """
    Compute exact n^d DFT energy spectrum |hat(1_I)(omega)|^2 of a word set I subset (Z/nZ)^d.
    """
    arr = np.asarray(words, dtype=np.int64)
    if arr.ndim != 2 or arr.shape[0] == 0:
        raise ValueError("words must be a non-empty (N, d) sequence")
    N, d = arr.shape
    ind = np.zeros((n,) * d, dtype=float)
    ind[tuple(arr[:, j] for j in range(d))] = 1.0

    F = np.fft.fftn(ind)
    P = (np.abs(F) ** 2)
    total_energy = float(P.sum())  # = n^d * N by Parseval
    P_norm = P / total_energy

    def _mask_energy(allowed: Sequence[int]) -> float:
        allowed_set = set(int(k) % n for k in allowed)
        mask = np.ones((n,) * d, dtype=bool)
        for ax in range(d):
            for k in range(n):
                if k not in allowed_set:
                    sl: List[Union[slice, int]] = [slice(None)] * d
                    sl[ax] = k
                    mask[tuple(sl)] = False
        return float(P_norm[mask].sum())

    # Per-coordinate frequency marginal energy
    coord_marginal = np.zeros((d, n), dtype=float)
    all_axes = tuple(range(d))
    for ax in range(d):
        other_axes = tuple(a for a in all_axes if a != ax)
        coord_marginal[ax] = P_norm.sum(axis=other_axes)

    # Shannon entropy of |hat(1_I)|^2 / total_energy
    nz = P_norm[P_norm > 1e-18]
    entropy = float(-np.sum(nz * np.log2(nz)))

    # Top symmetrized frequency-class orbits (unordered multiset of min(k, n-k))
    orbit_energy: Dict[Tuple[int, ...], float] = {}
    for idx, val in np.ndenumerate(P_norm):
        if val > 1e-15:
            orb = tuple(sorted(min(k, (n - k) % n) for k in idx))
            orbit_energy[orb] = orbit_energy.get(orb, 0.0) + float(val)
    top_orbits = sorted(orbit_energy.items(), key=lambda kv: -kv[1])[:10]

    out: Dict[str, Any] = {
        "n": n,
        "dim": d,
        "n_words": N,
        "rate": float(N ** (1.0 / d)),
        "mode0_energy_frac": float(P_norm[(0,) * d]),
        "nonzero_mode_count": int(np.sum(P_norm > 1e-14)),
        "spectral_entropy_bits": entropy,
        "mean_coord_marginal": coord_marginal.mean(axis=0).tolist(),
        "top_orbits": [(list(k), v) for k, v in top_orbits],
    }
    if primal_modes is not None:
        out["primal_shell_energy_frac"] = _mask_energy(primal_modes)
    if umbrella_modes is not None:
        out["umbrella_shell_energy_frac"] = _mask_energy(umbrella_modes)
    if umbrella_weights is not None:
        w = np.asarray(umbrella_weights, dtype=float)
        # Tensor product weights across d coordinates
        W_nd = w
        for _ in range(d - 1):
            W_nd = np.multiply.outer(W_nd, w)
        quad_form = float(np.sum(W_nd * P) / (n ** d))
        out["umbrella_gram_quad_form"] = quad_form
    return out


def active_shell_profile(words: Sequence[Sequence[int]], graph_name: str) -> Dict[str, Any]:
    """Compute Fourier spectral mask profile relative to Lovasz active shells of `graph_name`."""
    spec = build_lovasz_spectral_data(graph_name)
    prof = fourier_energy_profile(
        words,
        n=spec.n,
        primal_modes=spec.primal_active_modes,
        umbrella_modes=spec.umbrella_active_modes,
        umbrella_weights=spec.umbrella_fourier_weights,
    )
    prof["graph"] = graph_name
    prof["primal_active_modes"] = list(spec.primal_active_modes)
    prof["umbrella_active_modes"] = list(spec.umbrella_active_modes)
    return prof


def solve_lovasz_sdp_fast(A: np.ndarray, nonneg: bool = False) -> float:
    """Reference Lovasz theta(A) (or Schrijver theta'(A) if nonneg=True) via Clarabel."""
    gh = _try_import_gate_harness()
    if gh is not None:
        val, _, _, _ = gh.solve_lovasz_sdp(A.astype(int), nonneg=nonneg)
        return float(val)
    import cvxpy as cp
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    if nonneg:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Section 4: Charter Gate Checker (G1-G4) + gate_harness.py Bridge
# ---------------------------------------------------------------------------

SMALL_PRODUCT_PAIRS: Tuple[Tuple[str, str], ...] = (
    ("C5", "C5"),
    ("C7", "C7"),
    ("C5", "C7"),
    ("C7", "C7_compl"),
    ("C5", "C7_compl"),
    ("C7_compl", "C7_compl"),
    ("K2", "C5"),
    ("K2", "C7"),
    ("K2", "C7_compl"),
)


@dataclass
class GateCheckReport:
    name: str
    values: Dict[str, Optional[float]]
    pair_values: Dict[str, float]
    g1_c5_sound: Optional[bool]
    g1_c5_val: Optional[float]
    g2_compl_lock: Optional[bool]
    g2_product_c7_c7c: Optional[float]
    g2_c7_compl_val: Optional[float]
    g2_c7_compl_gt_2_109916: Optional[bool]
    g2_breaks_hilbert_duality: Optional[bool]
    g3_submultiplicative: Optional[bool]
    g3_failures: List[str]
    g4_beats_lovasz: Optional[bool]
    g4_c7_val: Optional[float]
    harness_verdict: Optional[str]
    harness_g1_sandwich: Optional[bool]
    harness_g2_pairs: Optional[bool]
    harness_g1_failures: List[str]
    harness_g2_failures: List[str]
    all_charter_gates_pass: bool
    elapsed_s: float
    note: str = ""

    def summary(self) -> str:
        c5_s = f"{self.g1_c5_val:.6f}" if self.g1_c5_val is not None else "NA"
        c7_s = f"{self.g4_c7_val:.6f}" if self.g4_c7_val is not None else "NA"
        c7c_s = f"{self.g2_c7_compl_val:.6f}" if self.g2_c7_compl_val is not None else "NA"
        prod_s = f"{self.g2_product_c7_c7c:.6f}" if self.g2_product_c7_c7c is not None else "NA"
        return (
            f"[{self.name}] G1(C5={c5_s}>=sqrt5): {self.g1_c5_sound} | "
            f"G2(C7*C7c={prod_s}>=7, C7c={c7c_s}>theta(C7c)={self.g2_breaks_hilbert_duality}): {self.g2_compl_lock} | "
            f"G3(prod_submult): {self.g3_submultiplicative} | "
            f"G4(C7={c7_s}<3.317667): {self.g4_beats_lovasz} | "
            f"harness={self.harness_verdict} ({self.elapsed_s:.2f}s)"
        )


def check_gates(
    f_fn_or_dict: Union[Callable[[np.ndarray], float], Dict[str, Optional[float]]],
    name: str = "candidate",
    include_harness: bool = True,
    check_large_pairs: bool = False,
    eps: float = 1e-6,
    note: str = "",
) -> GateCheckReport:
    """
    Evaluate a candidate graph invariant f(A) -> float (or a value dict) on Charter Gates G1-G4
    and interface with /mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py.

    If passing a dict, accepted keys include:
      'K2', 'C5', 'C7', 'C7_compl', 'C5_sq', 'C7_sq', 'Gilbert32', 'Haemers27', 'Schlafli27',
      and optional pair keys 'C5*C7', 'C7*C7_compl', etc.
    """
    t0 = time.perf_counter()
    graphs = build_standard_graphs(include_harness_graphs=True)
    pair_values: Dict[str, float] = {}

    if callable(f_fn_or_dict):
        values: Dict[str, Optional[float]] = {
            g: float(f_fn_or_dict(A)) for g, A in graphs.items() if g != "C7_cube"
        }
        for g1, g2 in SMALL_PRODUCT_PAIRS:
            key = f"{g1}*{g2}"
            if g1 == "C5" and g2 == "C5":
                pair_values[key] = float(values["C5_sq"])
            elif g1 == "C7" and g2 == "C7":
                pair_values[key] = float(values["C7_sq"])
            else:
                A_prod = adj_strong_prod(graphs[g1], graphs[g2])
                pair_values[key] = float(f_fn_or_dict(A_prod))
    else:
        values = dict(f_fn_or_dict)
        for g1, g2 in SMALL_PRODUCT_PAIRS:
            key = f"{g1}*{g2}"
            if key in values and values[key] is not None:
                pair_values[key] = float(values[key])  # type: ignore[arg-type]
        if "C5_sq" in values and values["C5_sq"] is not None:
            pair_values.setdefault("C5*C5", float(values["C5_sq"]))
        if "C7_sq" in values and values["C7_sq"] is not None:
            pair_values.setdefault("C7*C7", float(values["C7_sq"]))

    # G1: C5 >= sqrt(5)
    c5_val = float(values["C5"]) if values.get("C5") is not None else None
    g1_c5_sound = (c5_val >= THETA_C5_EXACT - eps) if c5_val is not None else None

    # G2: Complement-Product Lock f(C7) * f(C7_compl) >= 7 and f(C7_compl) > 2.109916
    c7_val = float(values["C7"]) if values.get("C7") is not None else None
    c7c_val = float(values["C7_compl"]) if values.get("C7_compl") is not None else None
    prod_c7_c7c = (c7_val * c7c_val) if (c7_val is not None and c7c_val is not None) else None
    g2_compl_lock = (prod_c7_c7c >= 7.0 - eps) if prod_c7_c7c is not None else None
    g2_c7c_gt_target = (c7c_val > THETA_C7_COMPL_TARGET + eps) if c7c_val is not None else None
    g2_breaks_duality = (c7c_val > THETA_C7_COMPL_EXACT + eps) if c7c_val is not None else None

    # G3: Product submultiplicativity f(G x H) <= f(G) f(H)
    g3_failures: List[str] = []
    checked_pairs = 0
    for g1, g2 in SMALL_PRODUCT_PAIRS:
        key = f"{g1}*{g2}"
        if key in pair_values and values.get(g1) is not None and values.get(g2) is not None:
            checked_pairs += 1
            vp = pair_values[key]
            v1 = float(values[g1])  # type: ignore[arg-type]
            v2 = float(values[g2])  # type: ignore[arg-type]
            if not math.isfinite(vp) or vp > v1 * v2 + eps:
                g3_failures.append(f"{key}({vp:.6f} > {v1:.6f}*{v2:.6f}={v1*v2:.6f})")
    g3_submult: Optional[bool] = (len(g3_failures) == 0) if checked_pairs > 0 else None

    # G4: Beats Lovasz (< 3.3176672074)
    g4_beats = (c7_val < THETA_C7_GATE_CUTOFF - eps) if c7_val is not None else None

    # Interface with gate_harness.py
    harness_verdict: Optional[str] = None
    harness_g1_sandwich: Optional[bool] = None
    harness_g2_pairs: Optional[bool] = None
    harness_g1_failures: List[str] = []
    harness_g2_failures: List[str] = []

    if include_harness:
        gh = _try_import_gate_harness()
        if gh is not None:
            harness_keys = ("K2", "C5", "Gilbert32", "Haemers27", "Schlafli27", "C7", "C7_compl", "C7_sq")
            if callable(f_fn_or_dict):
                arg: Any = lambda A: float(f_fn_or_dict(A))
            else:
                arg = {k: values.get(k) for k in harness_keys}
            rep = gh.gate_functional(
                name=name,
                fn_or_values=arg,
                tier="w2b_lean",
                check_pairs=callable(f_fn_or_dict),
                check_large_pairs=check_large_pairs,
                eps=eps,
                note=note,
            )
            harness_verdict = rep.verdict
            harness_g1_sandwich = rep.g1_sandwich_pass
            harness_g2_pairs = rep.g2_pairs_pass
            harness_g1_failures = list(rep.base_gate["g1_failures"]) + list(rep.g1_upper_failures)
            harness_g2_failures = list(rep.g2_pair_failures)
            for pf in harness_g2_failures:
                if pf not in g3_failures:
                    g3_failures.append(f"harness:{pf}")
            if harness_g2_pairs is False:
                g3_submult = False

    all_pass = (
        (g1_c5_sound is True)
        and (g2_compl_lock is True)
        and (g3_submult is True)
        and (g4_beats is True)
        and (harness_g1_sandwich in (None, True))
        and (harness_g2_pairs in (None, True))
    )

    return GateCheckReport(
        name=name,
        values=values,
        pair_values=pair_values,
        g1_c5_sound=g1_c5_sound,
        g1_c5_val=c5_val,
        g2_compl_lock=g2_compl_lock,
        g2_product_c7_c7c=prod_c7_c7c,
        g2_c7_compl_val=c7c_val,
        g2_c7_compl_gt_2_109916=g2_c7c_gt_target,
        g2_breaks_hilbert_duality=g2_breaks_duality,
        g3_submultiplicative=g3_submult,
        g3_failures=g3_failures,
        g4_beats_lovasz=g4_beats,
        g4_c7_val=c7_val,
        harness_verdict=harness_verdict,
        harness_g1_sandwich=harness_g1_sandwich,
        harness_g2_pairs=harness_g2_pairs,
        harness_g1_failures=harness_g1_failures,
        harness_g2_failures=harness_g2_failures,
        all_charter_gates_pass=all_pass,
        elapsed_s=time.perf_counter() - t0,
        note=note,
    )


# ---------------------------------------------------------------------------
# Section 5: Self-Test & Baseline Benchmark
# ---------------------------------------------------------------------------

def _self_test() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("benchmark_kit.py — Theta(C7) Invention Lab Self-Test & Baseline")
    print("=" * 78)

    # 1. Exact adjacency matrices
    graphs = build_standard_graphs(include_harness_graphs=True)
    assert graphs["C5"].shape == (5, 5)
    assert graphs["C7"].shape == (7, 7)
    assert graphs["C7_compl"].shape == (7, 7)
    assert graphs["C5_sq"].shape == (25, 25)
    assert graphs["C7_sq"].shape == (49, 49)
    assert graphs["C7_cube"].shape == (343, 343)
    assert int(graphs["C7"].sum()) == 14
    assert int(graphs["C7_compl"].sum()) == 28
    print("[OK] Exact adjacency matrices built: " + ", ".join(f"{k}{v.shape}" for k, v in graphs.items()))

    # 2. Explicit verified independent sets (including nonlinear C7^3, C7^4, C7^5)
    witnesses = build_verified_witnesses(verify=True)
    expected_sizes = {
        "C5": 2, "C5_sq": 5,
        "C7": 3, "C7_sq": 10, "C7_cube": 33, "C7_p4": 108, "C7_p5": 367,
        "C7_compl": 2, "C7_compl_sq": 4, "C7_compl_p4": 17,
    }
    for k, sz in expected_sizes.items():
        assert len(witnesses[k]) == sz, f"{k}: expected {sz}, got {len(witnesses[k])}"
    # Also check graph-level adjacency on C5_sq, C7_sq, C7_cube
    for name, base in (("C5_sq", 5), ("C7_sq", 7), ("C7_cube", 7)):
        idxs = encode_base_words(witnesses[name], base)
        assert verify_indep_graph(graphs[name], idxs), f"Graph check failed for {name}"
    print("[OK] Verified all 10 independent-set witnesses (C5(2)..C7^5(367), C7c^4(17)).")

    # 3. Lovasz umbrella vectors & active-shell Fourier spectral masks
    specs = build_all_lovasz_spectral_data()
    for gname in ("C5", "C7", "C7_compl"):
        sp = specs[gname]
        print(
            f"[OK] Lovasz {gname}: theta={sp.theta:.10f}, "
            f"primal_modes={list(sp.primal_active_modes)}, "
            f"umbrella_dim={sp.U.shape[1]}, umb_modes={list(sp.umbrella_active_modes)}"
        )

    for wname, gname in (
        ("C5_sq", "C5"),
        ("C7_sq", "C7"),
        ("C7_cube", "C7"),
        ("C7_p4", "C7"),
        ("C7_p5", "C7"),
        ("C7_compl_p4", "C7_compl"),
    ):
        prof = active_shell_profile(witnesses[wname], gname)
        assert math.isclose(prof["umbrella_gram_quad_form"], prof["n_words"], abs_tol=1e-9)
        print(
            f"     Fourier {wname:11s} (N={prof['n_words']:3d}, d={prof['dim']}): "
            f"mode0={prof['mode0_energy_frac']:.5f}, "
            f"primal_shell={prof['primal_shell_energy_frac']:.5f}, "
            f"umb_shell={prof['umbrella_shell_energy_frac']:.5f}, "
            f"G_u_quad={prof['umbrella_gram_quad_form']:.1f}"
        )

    # 4. Gate checker baseline (Lovasz theta passes G1-G3, fails G4 as expected; positive control passes G1-G4)
    rep_lovasz = check_gates(
        lambda A: solve_lovasz_sdp_fast(A, nonneg=False),
        name="lovasz_theta",
        include_harness=True,
    )
    assert rep_lovasz.g1_c5_sound is True
    assert rep_lovasz.g2_compl_lock is True
    assert rep_lovasz.g2_breaks_hilbert_duality is False
    assert rep_lovasz.g3_submultiplicative is True
    assert rep_lovasz.g4_beats_lovasz is False
    assert rep_lovasz.harness_verdict == "FULL_PASS"
    print("[OK] " + rep_lovasz.summary())

    # Positive control dict
    rep_pos = check_gates(
        {
            "K2": 1.0,
            "C5": THETA_C5_EXACT,
            "Gilbert32": 4.5,
            "Haemers27": 9.0,
            "Schlafli27": 3.0,
            "C7": 3.29,
            "C7_compl": 2.13,
            "C7_sq": 10.80,
            "C5_sq": 5.0,
        },
        name="positive_control",
        include_harness=True,
    )
    assert rep_pos.all_charter_gates_pass is True
    assert rep_pos.harness_verdict == "BREAKTHROUGH"
    print("[OK] " + rep_pos.summary())

    print(f"All benchmark_kit.py checks passed in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    _self_test()
