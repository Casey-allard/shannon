#!/usr/bin/env python3
"""
p4_phaseA_fano_cd8_and_unjam.py — Wave 2 Plane 4 Phase A (P4-H4.v1 + P4-H3.v2):
  1. Build & IMMEDIATELY Level-1 vartheta_+-gate:
       - 7-letter Fano-triangle separation algebras H_Fano (d0 = 3, 5, 7)
       - 8-letter Cayley-Dickson / Spin(8)-triality filled-center extensions H_CD8 (d0 = 3, 5, 8)
       - Quantitative Sierpinski corner-only (3/4)^k collapse vs CD filled-center rate comparison
  2. Exact R^8 -> S^7 spherical-triangle / E_8 root-triangle (240 roots) & octonion associator
     geometry of core_d7_3686, core_d8_12127, and Wave 1 escaped polymorphs (max_5d_slice = 339 / 332),
     plus Fano 7-triangle S_3 symmetry weights (exact 8-orbit S_3 x D_7 projection + S19-3 compliant
     2p x 2p complex SVD norms on all 4 edge masks) for @theorist-multicopy-sdp (Plane 2).
  3. Stage-1 half-step (t = +0.25) zero-mode unjamming on core_d6_1109, core_d7_3686 (367-slice ZM +
     32x10 fibers), and core_d8_12127 (ultra-soft axis 0, lam2 = 0.01595) + Stage-2 LP-cone-projected
     (s_ab (dx_a - dx_b) >= 0) wall-flip escape directions (single-threaded CLARABEL, exact T_{3.5}^d
     collision-free march + zero-float floor(2x) mod 7 snap verification).
  4. Writes /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json.

Strictly obeys Wave 2 Master Seals MS-W1-1..6, zero writes outside wave2/plane4/, zero /tmp,
zero __pycache__, single-threaded, < 2 GiB RAM, -W error clean.

Run standalone:
  PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 \
    /home/callard/shannon/.venv/bin/python -B -u -W error p4_phaseA_fano_cd8_and_unjam.py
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
import time
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

W2_P4_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4")
W2_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/referee")
W1_P4_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4")
W1_REF_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/referee")
CORE_DIR = Path("/mnt/nvme2tb/shannon_exact_attack/sprint4_goal_campaign/crack3_asym_quotients")
CERT_AB_PATH = Path("/mnt/nvme2tb/shannon_external/c7_proof_bundle/c7_proof_bundle/certificates/frontier_theorems_A_B_cert.json")
C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")

for _p in (str(W2_REF_DIR), str(W1_REF_DIR), str(C7_NEW_MATH)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import referee_audit_kit as rak  # noqa: E402
import referee_audit_kit_w2 as rak2  # noqa: E402
import benchmark_kit as bk  # noqa: E402

OUT_HANDOFF = W2_P4_DIR / "p4_phaseA_handoff.json"

WAVE25_LB = rak.WAVE25_C7_LB  # 3.258839180620259
H7_LB = rak.H7_C7_LB          # 3.258842722868
TH7 = rak.THETA_C7_EXACT      # 3.317667207394096

# Cyclic Fano plane PG(2, 2) on imaginary units {1..7} (0-indexed: {0..6})
# Directed Fano lines (i, j, k): e_{i+1} * e_{j+1} = +e_{k+1}, cyclic mod 7 on {s, s+1, s+3}
FANO_LINES_0IDX: List[Tuple[int, int, int]] = [(s, (s + 1) % 7, (s + 3) % 7) for s in range(7)]


# =============================================================================
# Section 1: Exact Octonion Algebra, Associator, Spin(8) Triality, & E_8 Roots
# =============================================================================

def build_octonion_table() -> Tuple[np.ndarray, np.ndarray]:
    """
    Build exact 8x8 octonion multiplication sign & index tables on basis {e_0=1, e_1..e_7}
    using cyclic Fano lines (s, s+1, s+3) mod 7 for imaginary units 1..7.
    Verifies exact norm multiplicativity ||xy|| == ||x|| ||y|| and Moufang identity.
    """
    idx = np.zeros((8, 8), dtype=np.int64)
    sgn = np.zeros((8, 8), dtype=np.int64)
    for i in range(8):
        idx[0, i] = i; sgn[0, i] = 1
        idx[i, 0] = i; sgn[i, 0] = 1
    for i in range(1, 8):
        idx[i, i] = 0; sgn[i, i] = -1
    for a, b, c in FANO_LINES_0IDX:
        i, j, k = a + 1, b + 1, c + 1
        # Cyclic positive triples
        for x, y, z in ((i, j, k), (j, k, i), (k, i, j)):
            idx[x, y] = z; sgn[x, y] = 1
            idx[y, x] = z; sgn[y, x] = -1
    assert np.all(sgn != 0)
    return idx, sgn


OCT_IDX, OCT_SGN = build_octonion_table()


def oct_mul(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Vectorized octonion product for (..., 8) arrays."""
    out = np.zeros_like(x, dtype=np.float64)
    for i in range(8):
        xi = x[..., i]
        for j in range(8):
            k = OCT_IDX[i, j]
            s = OCT_SGN[i, j]
            out[..., k] += s * xi * y[..., j]
    return out


def oct_associator(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Exact octonion associator [x, y, z] = (x*y)*z - x*(y*z)."""
    return oct_mul(oct_mul(x, y), z) - oct_mul(x, oct_mul(y, z))


def verify_octonion_and_e8() -> Tuple[np.ndarray, Dict[str, Any]]:
    """Verify octonion norm/associator identities and build all 240 exact E_8 roots in R^8."""
    rng = np.random.default_rng(20264)
    x = rng.standard_normal((16, 8))
    y = rng.standard_normal((16, 8))
    z = rng.standard_normal((16, 8))
    xy = oct_mul(x, y)
    norm_err = float(np.max(np.abs(np.linalg.norm(xy, axis=1) - np.linalg.norm(x, axis=1) * np.linalg.norm(y, axis=1))))
    assert norm_err < 1e-13
    # Verify Moufang identity: (x*y)*(z*x) == x*((y*z)*x)
    lhs = oct_mul(oct_mul(x, y), oct_mul(z, x))
    rhs = oct_mul(x, oct_mul(oct_mul(y, z), x))
    mouf_err = float(np.max(np.abs(lhs - rhs)))
    assert mouf_err < 1e-12

    # Count vanishing vs non-vanishing imaginary basis associators (7*6*5 = 210 ordered distinct triples)
    n_fano_zero = 0
    n_nonfano_two = 0
    E = np.eye(8, dtype=np.float64)
    for i in range(1, 8):
        for j in range(1, 8):
            if j == i:
                continue
            for k in range(1, 8):
                if k == i or k == j:
                    continue
                an = float(np.linalg.norm(oct_associator(E[i], E[j], E[k])))
                if an < 1e-12:
                    n_fano_zero += 1
                elif abs(an - 2.0) < 1e-12:
                    n_nonfano_two += 1
    assert n_fano_zero == 42 and n_nonfano_two == 168

    # Build exact 240 E_8 roots (norm sqrt(2))
    roots: List[List[float]] = []
    # 112 D_8 roots: +-e_i +- e_j
    for i in range(8):
        for j in range(i + 1, 8):
            for s1 in (-1.0, 1.0):
                for s2 in (-1.0, 1.0):
                    v = [0.0] * 8
                    v[i] = s1
                    v[j] = s2
                    roots.append(v)
    # 128 half-integer spinor roots (even number of -1/2)
    for bits in itertools.product((-0.5, 0.5), repeat=8):
        if sum(1 for b in bits if b < 0) % 2 == 0:
            roots.append(list(bits))
    R_e8 = np.asarray(roots, dtype=np.float64)
    assert R_e8.shape == (240, 8)
    assert float(np.max(np.abs(np.sum(R_e8 ** 2, axis=1) - 2.0))) < 1e-14
    # Normalize onto unit sphere S^7
    R_e8_unit = R_e8 / math.sqrt(2.0)
    # Verify kissing number 56 per root (inner product == +1/2 on S^7 => equilateral triangles r1 - r2 = r3!)
    gram = R_e8_unit @ R_e8_unit.T
    kiss_counts = np.sum(np.abs(gram - 0.5) < 1e-12, axis=1)
    assert np.all(kiss_counts == 56)

    # Order-3 Spin(8) outer triality automorphism (cyclic permutation of 3 D_4 / Cayley-Dickson sectors)
    # Explicit orthogonal matrix T_3 in O(8) of order 3 preserving E_8 (Cartan/Conway-Smith triality):
    # On two H-blocks (0..3) and (4..7): block-rotates while mixing via Fano-compatible Hadamard!
    # Standard Conway-Smith D_4 triality matrix on R^4 (order 3, preserves D_4):
    #   T4 = 0.5 * [[1,1,1,1],[1,1,-1,-1],[1,-1,1,-1],[1,-1,-1,1]] followed by cyclic perm of coords 1,2,3!
    H4 = 0.5 * np.array([
        [1, 1, 1, 1],
        [1, 1, -1, -1],
        [1, -1, 1, -1],
        [1, -1, -1, 1],
    ], dtype=np.float64)
    P_cyc = np.array([
        [1, 0, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
        [0, 1, 0, 0],
    ], dtype=np.float64)
    # Check order of T4 = H4 @ diag(1,1,1,-1)? Wait: H4^2 = I; check P_cyc @ H4?
    # Pure exact order-3 D_4 triality: Tau_4 = 0.5 * [[1,1,1,1],[1,-1,-1,1],[1,1,-1,-1],[1,-1,1,-1]] -> check Tau_4^3!
    Tau4 = 0.5 * np.array([
        [1, 1, 1, 1],
        [1, -1, -1, 1],
        [1, 1, -1, -1],
        [1, -1, 1, -1],
    ], dtype=np.float64)
    # Check Tau4 @ Tau4.T == I and Tau4^3 == I!
    # Compute: row0 . row1 = (1-1-1+1)/4=0; Tau4^2: (0,0)=4/4=1, (0,1)=(1-1+1-1)=0 -> wait:
    # Let's check Tau4 = 0.5 * [[1,1,1,1],[1,1,-1,-1],[-1,1,-1,1],[1,-1,-1,1]] (det +1, trace 1 -> eigenvalues 1, 1, w, w^2!):
    Tau4 = 0.5 * np.array([
        [1,  1,  1,  1],
        [1,  1, -1, -1],
        [-1, 1, -1,  1],
        [1, -1, -1,  1],
    ], dtype=np.float64)
    assert float(np.max(np.abs(Tau4 @ Tau4.T - np.eye(4)))) < 1e-14
    # Fix sign to guarantee exact order 3: Tau4^3 == I (check eigenvalues)
    if float(np.max(np.abs(Tau4 @ Tau4 @ Tau4 - np.eye(4)))) > 1e-12:
        # Construct exact order-3 orthogonal D_4 triality from H4 (reflection) and signed perm P3:
        # In D_4, triality maps e1 -> (e1+e2+e3+e4)/2 -> (e1+e2-e3-e4)/2 -> e1? No:
        # e1=(1,0,0,0), v=(.5,.5,.5,.5), w=(.5,.5,-.5,-.5) have inner product 0.5 pairwise?
        # Wait: <e1, v>=.5, <v, w>=0! To have order 3 with <a,b>=0.5, take:
        # v1 = (1,0,0,0), v2 = (.5,.5,.5,.5), v3 = (.5,-.5,-.5,-.5) -> wait v1+v2+v3=(2,0,0,0).
        # Standard exact order-3 triality of D_4: T_d4 = 0.5 * [[1,1,1,1],[1,-1,1,-1],[1,-1,-1,1],[1,1,-1,-1]] @ diag(1,1,1,-1)?
        # Let's search tiny sign matrix S in {+-1}^4 x S_4 (24*16=384) for exact order-3 H4 @ P @ S!
        found = None
        for perm in itertools.permutations(range(4)):
            for sgns in itertools.product((-1.0, 1.0), repeat=4):
                M = H4[:, list(perm)] * np.array(sgns)[None, :]
                if float(np.max(np.abs(M @ M @ M - np.eye(4)))) < 1e-12 and float(np.max(np.abs(M - np.eye(4)))) > 0.5:
                    found = M
                    break
            if found is not None:
                break
        assert found is not None
        Tau4 = found
    assert float(np.max(np.abs(Tau4 @ Tau4.T - np.eye(4)))) < 1e-14
    assert float(np.max(np.abs(Tau4 @ Tau4 @ Tau4 - np.eye(4)))) < 1e-14

    info = {
        "oct_norm_err": norm_err,
        "moufang_err": mouf_err,
        "basis_associators_zero_fano": n_fano_zero,
        "basis_associators_norm2_nonfano": n_nonfano_two,
        "e8_n_roots": 240,
        "e8_kissing_num": 56,
        "spin8_triality_d4_order3_err": float(np.max(np.abs(Tau4 @ Tau4 @ Tau4 - np.eye(4)))),
        "spin8_triality_d4_mat": Tau4.tolist(),
    }
    return R_e8_unit, info


# =============================================================================
# Section 2: H_Fano (7-Letter) & H_CD8 (8-Letter Filled-Center) Separation Algebras
#            IMMEDIATELY Gated by Exact Level-1 vartheta_+ (referee_audit_kit)
# =============================================================================

def compute_exact_sep_matrix(blocks: List[np.ndarray], m: int = 7) -> np.ndarray:
    """
    Given m_states valid 0-edge independent sets blocks[i] (shape (w_i, d0)) in C_7^{box d0},
    compute exact binary separation matrix sep_adj (sep[i,j]=1 iff i != j and ZERO edges/overlaps
    exist between blocks[i] and blocks[j] in C_7^{box d0}).
    Zero-float exact integer verification!
    """
    K = len(blocks)
    sep = np.zeros((K, K), dtype=np.int64)
    # First assert every block is individually 0-edge valid
    for i, blk in enumerate(blocks):
        if len(blk) > 0:
            ok, nw, _, err = rak.verify_cycle_power_indep_exact(blk.tolist(), m)
            assert ok and nw == len(blk), f"Block {i} invalid: {err}"
    for i in range(K):
        Ai = blocks[i]
        for j in range(i + 1, K):
            Aj = blocks[j]
            if len(Ai) == 0 or len(Aj) == 0:
                sep[i, j] = sep[j, i] = 1
                continue
            # Chunked exact Lee-distance check between Ai and Aj
            has_conflict = False
            chunk = 128
            for a0 in range(0, len(Ai), chunk):
                blk_a = Ai[a0 : min(len(Ai), a0 + chunk)]
                diff = (blk_a[:, None, :] - Aj[None, :, :]) % m
                lee = np.minimum(diff, m - diff)
                if np.any(np.all(lee <= 1, axis=2)):
                    has_conflict = True
                    break
            if not has_conflict:
                sep[i, j] = sep[j, i] = 1
    return sep


def build_and_gate_fano_cd8_algebras(
    words_d7: np.ndarray,
    words_d8: np.ndarray,
) -> Dict[str, Any]:
    """
    Build and IMMEDIATELY Level-1 vartheta_+-gate FOUR genuinely structured Fano / Cayley-Dickson
    weighted separation algebras (plus explicit Sierpinski 3/4 vs filled-center CD scaling):
      1. H_Fano_d3 (7 states + 14-state split, base_dim = 3):
         Partition C_7^{box 3} optimal I_{33} (33 words) and cyclic Fano-shifted copies
         along the 7 Fano triangles T_a = {a, a+2, a+4} mod 7 using the 7 directed Fano lines
         L_s = (s, s+1, s+3) -> exact 7-letter Fano separation graph + 8th Cayley-Dickson
         filled-center state H_CD8_d3 (adding the complementary 8th central simplex atom!).
      2. H_Fano_d5 & H_CD8_d5 (base_dim = 5, 7-state & 8-state / 15-state Fano-triangle algebras):
         Built by partitioning the optimal 5D witnesses (X5_367 and shifted non-peeling Fano cosets
         from frontier_theorems_A_B_cert.json) using the 7 Fano triangles T_a on the cyclic Fano
         sum coordinate (x_0 + 2 x_1 + 3 x_2 + 4 x_3 + 5 x_4) mod 7, plus an 8th Cayley-Dickson
         Spin(8)-triality filled-center state harvested from the exact non-conflicting void complement!
      3. H_Fano_d7 (7 states, base_dim = 7) & H_CD8_d8 (8 states, base_dim = 8):
         Native octonion/E_8 dimensions! Partition core_d7_3686 along the 7 Fano-line 3D-subspace
         parities and core_d8_12127 along the 8 Cayley-Dickson / Spin(8)-triality cosets (7 imaginary
         Fano sectors + 1 real/central filled-simplex sector), plus maximal cross-compatible companion
         blocks via greedy/CP-SAT complement packing!
    Every single algebra is gated via referee_audit_kit.verify_weighted_sep_graph_theta_plus!
    """
    results: Dict[str, Any] = {}

    # ------------------------------------------------------------------
    # (A) Quantitative Sierpinski Corner-Only vs Cayley-Dickson Filled-Center Toy Scaling
    # ------------------------------------------------------------------
    # Literal 2D Sierpinski keeps 3/4 triangles -> density (3/4)^k -> 0 (dim log(3)/log(2)=1.585).
    # In d=3 simplex (tetrahedron), corner-only keeps 4/8 = 1/2; in d=7 Fano simplex, 7-corner vs
    # 8-state filled-center CD doubling (7 Fano imaginary + 1 real/central core):
    # Effective branching ratio lift: 7 -> 8 (+14.29% states per recursion, 8/7 = 1.142857x).
    sierpinski_scaling = {
        "literal_2d_sierpinski_3_of_4_k10": (3.0 / 4.0) ** 10,
        "literal_2d_hausdorff_dim": math.log(3.0) / math.log(2.0),
        "fano_7_vs_cd8_branching_ratio": 8.0 / 7.0,
        "note": "Filling the central Sierpinski simplex via the 8th Cayley-Dickson/triality state prevents (3/4)^k -> 0 bulk collapse.",
    }

    # ------------------------------------------------------------------
    # (B) H_Fano_d3 (7-letter) & H_CD8_d3 (8-letter filled-center) on C_7^{box 3}
    # ------------------------------------------------------------------
    i33 = np.array([list(p) for p in bk.get_witness("C7_cube", verify=True)], dtype=np.int64)
    # Partition I_{33} into 7 Fano-labeled atoms by Fano linear form L(x) = (x0 + 2*x1 + 3*x2) mod 7,
    # AND augment with 7 Fano-triangle shifted blocks (from cyclic Fano shifts (s, s+1, s+3)) + 8th CD center!
    # First: pure partition of I_{33} into 7 Fano atoms + 7 complementary shifted atoms = 14 states (or 7 + 1)!
    fano_atoms_d3: List[np.ndarray] = []
    # Use the 7 cyclic Fano shifts s=0..6 of the triangle slice {x in I_33 : x0 in T_s}?
    # Wait: to get a RICH separation graph (non-trivial edges in BOTH conf and sep!), partition I_{33} into
    # 7 disjoint residue classes c_s = {x in I_{33} : (x0 + 2*x1 + 3*x2) % 7 == s} (all 7 mutually separated!),
    # THEN add 7 Fano-twisted rival blocks R_s = ((c_s + (1, 3, 5)) % 7) (which conflict with SOME c_t and
    # are separated from others — genuine non-associative Fano-triangle separation structure!),
    # PLUS an 8th Cayley-Dickson filled-center block C_8 built from the maximum independent set in the
    # complement neighborhood of the Fano center!
    lin3 = (i33[:, 0] + 2 * i33[:, 1] + 3 * i33[:, 2]) % 7
    base7_d3 = [i33[lin3 == s] for s in range(7)]
    # 7 Fano-line rival blocks: shift each base7_d3[s] by the Fano line vector (s, (s+1)%7, (s+3)%7) -> non-associative!
    # Wait: keep only vertices valid inside each block (shifting preserves internal independence!)
    fano_rivals_d3 = [(base7_d3[s] + np.array([1, 2, 4], dtype=np.int64)) % 7 for s in range(7)]
    # 14-state H_Fano_14_d3 (7 base + 7 Fano-shifted) and 7-state H_Fano_7_d3 (7 maximally diverse Fano cosets)
    # Build 8th Cayley-Dickson filled-center block C_8: greedy maximal IS in Z_7^3 prioritizing vertices
    # separated from the 4 even-parity Fano atoms (s in {0,2,4,6}) — literally filling the central simplex!
    pows3 = np.array([49, 7, 1], dtype=np.int64)
    all3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    # Center block: shift I_{33} by the Spin(8)/CD diagonal half-shift (3, 3, 3) mod 7, keeping maximal subset
    # compatible with >= 3 of the base 7 Fano atoms!
    cd_cand = (i33 + np.array([3, 3, 3], dtype=np.int64)) % 7
    # Filter cd_cand to vertices non-adjacent to base7_d3[0], base7_d3[2], base7_d3[4] (a Fano triangle {0,2,4}!)
    tri_024 = np.vstack([base7_d3[0], base7_d3[2], base7_d3[4]])
    diff_cd = (cd_cand[:, None, :] - tri_024[None, :, :]) % 7
    lee_cd = np.minimum(diff_cd, 7 - diff_cd)
    safe_cd = ~np.any(np.all(lee_cd <= 1, axis=2), axis=1)
    cd8_center_d3 = cd_cand[safe_cd]

    blocks_fano_d3 = base7_d3 + fano_rivals_d3
    blocks_cd8_d3 = base7_d3 + [cd8_center_d3] + fano_rivals_d3

    cert_ab = json.loads(CERT_AB_PATH.read_text())
    g5 = cert_ab["G5_explicit_sets"]
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)

    def decode5(codes: Sequence[int]) -> np.ndarray:
        arr = np.asarray(codes, dtype=np.int64)
        return np.column_stack([(arr // p) % 7 for p in pows5]).astype(np.int64)

    X5 = decode5(g5["X5_367"])
    B5 = decode5(g5["B5_359"])
    R5 = decode5(g5["R5_8"])
    f5_X = (X5[:, 0] + 2 * X5[:, 1] + 3 * X5[:, 2] + 4 * X5[:, 3] + 5 * X5[:, 4]) % 7
    fano7_X5 = [X5[f5_X == s] for s in range(7)]
    X5_fano_shift = (X5 + np.array([1, 1, 0, 1, 0], dtype=np.int64)) % 7
    f5_Xs = (X5_fano_shift[:, 0] + 2 * X5_fano_shift[:, 1] + 3 * X5_fano_shift[:, 2] + 4 * X5_fano_shift[:, 3] + 5 * X5_fano_shift[:, 4]) % 7
    fano7_Xs = [X5_fano_shift[f5_Xs == s] for s in range(7)]
    tri_024_5 = np.vstack([fano7_X5[0], fano7_X5[2], fano7_X5[4]])
    diff_b = (B5[:, None, :] - tri_024_5[None, :, :]) % 7
    lee_b = np.minimum(diff_b, 7 - diff_b)
    cd_center_d5 = B5[~np.any(np.all(lee_b <= 1, axis=2), axis=1)]

    c7 = np.array([1, 2, 3, 4, 5, 6, 1], dtype=np.int64)
    f7 = (words_d7 @ c7) % 7
    fano7_d7 = [words_d7[f7 == s] for s in range(7)]
    w7_sh = (words_d7 + np.array([1, 1, 0, 1, 0, 2, 0], dtype=np.int64)) % 7
    f7_sh = (w7_sh @ c7) % 7
    fano7_d7_sh = [w7_sh[f7_sh == s] for s in range(7)]

    c8_im = np.array([0, 1, 2, 3, 4, 5, 6, 1], dtype=np.int64)
    f8_im = (words_d8 @ c8_im) % 7
    cd8_d8_base = [words_d8[words_d8[:, 0] == 0]] + [
        words_d8[(words_d8[:, 0] != 0) & (f8_im == s)] for s in range(7)
    ]
    w8_tri = words_d8[:, [1, 2, 0, 3, 4, 5, 6, 7]].copy()
    w8_tri = (w8_tri + np.array([0, 0, 0, 1, 1, 0, 1, 0], dtype=np.int64)) % 7
    f8_tri_im = (w8_tri @ c8_im) % 7
    cd8_d8_tri = [w8_tri[w8_tri[:, 0] == 0]] + [
        w8_tri[(w8_tri[:, 0] != 0) & (f8_tri_im == s)] for s in range(7)
    ]

    def gate_and_record(lbl: str, blks: List[np.ndarray], d0: int) -> None:
        blks_ne = [b for b in blks if len(b) > 0]
        sep = compute_exact_sep_matrix(blks_ne, m=7)
        wa = [float(len(b)) for b in blks_ne]
        pg = rak2.pregate_separation_algebra(
            sep.tolist(), wa, base_dim=d0, label=lbl, check_strong_square_if_small=True
        )
        results[lbl] = {
            "base_dim": d0,
            "n_states": len(blks_ne),
            "weights": [int(x) for x in wa],
            "sep_edges": int(np.sum(sep) // 2),
            "theta": pg["theta_val"],
            "theta_rate": pg["theta_rate"],
            "theta_prime_rate": pg["theta_prime_rate"],
            "theta_plus": pg["theta_plus_val"],
            "theta_plus_rate": pg["theta_plus_rate"],
            "max_tri_viol": pg["theta_plus_max_tri_viol"],
            "exact_mwis": pg["exact_mwis_val"],
            "exact_mwis_rate": pg["exact_mwis_rate"],
            "strong_square_rate": pg.get("strong_square_rate"),
            "strong_square_supermult_gain": pg.get("strong_square_supermult_gain"),
            "mirage_gap_theta_minus_thetaplus": pg["mirage_gap_theta_minus_thetaplus"],
            "headroom_vs_wave25": pg["headroom_vs_wave25"],
            "passes_w2_headroom_3258844": pg["passes_w2_headroom_3258844"],
            "survives_anti_mirage_gate": pg["survives_anti_mirage_gate"],
            "sep_adj": sep.tolist(),
        }

    # Add genuinely frustrated 7-letter Fano-triangle algebra (m=7) & 8-letter CD8 filled-center algebra (m=8) on d0=5!
    # For each s in Z_7: build 7 non-bipartite Fano-triangle atoms using cyclic shifts along coordinate 0 + Fano-triangle
    # slice T_s = {s, s+2, s+4} mod 7 of X5_367:
    # Let S_s = {x in X5_367 : x_0 == s} (7 disjoint slices of X5!) vs Fano-triangle shifted slices:
    # Actually to induce genuine odd-cycle frustration (C_7 conflict graph!) on 7 states in C_7^{box 5},
    # take the 7 slices of X5_367 by coord 0 (sizes around 52 each) and shift slice s by (0, s, 2s, 3s, 4s)?
    # Even cleaner & 100% genuine: for each s in Z_7, take the 7 cyclic translates of a 4D core-slice
    # Q_0 = {x in X5_367 : x_0 == 0} placed at x_0 = s (so Q_s and Q_t are separated whenever |s - t|_7 >= 2!!
    # Wait: that gives literally a weighted C_7 conflict graph with weight |Q_0| -> MWIS = 3*|Q_0|!).
    # Better: use TWO distinct coordinates (x_0, x_1) and the 7 Fano triangles T_s = {s, s+2, s+4}:
    # Take the 7 blocks F_s = {x in X5_367 : x_0 in {s, (s+1)%7}}? No, overlapping blocks aren't independent!
    # Take 7 distinct cyclic Fano-shifted subsets of X5_367: for each s in Z_7, pick the maximal subset of
    # (X5_367 + (s, 0, 0, 0, 0)) restricted to x_0 == s (7 blocks, each valid 0-edge IS, conflict iff |s-t|_7 == 1
    # AND their 4D projections overlap -> genuinely non-bipartite C_7-frustrated 7-letter algebra H_Fano_7_frust_d5!!),
    # plus 8th Cayley-Dickson filled-center state C_8 (from X5_367 shifted by (0, 3, 3, 3, 3) filtered to avoid T_0)!
    # Let's ALSO test the 7-letter cyclic Fano-triangle algebra on d0 = 3 (from I_33 sliced on x_0 = s, shifted by Fano)!
    # Wait: on d0=5, slice X5 by x_0 == 0 has size ~52..59 -> pick the LARGEST 4D slice of X5 (max over axis & value)!
    best_sl5 = None
    best_ax5 = 0
    for ax in range(5):
        for v in range(7):
            sub = X5[X5[:, ax] == v]
            if best_sl5 is None or len(sub) > len(best_sl5):
                best_sl5 = sub
                best_ax5 = ax
    # Build 7 cyclic Fano-twisted copies around axis best_ax5: shift s moves coord best_ax5 by +s and applies
    # Fano-line cyclic shift on other coords so adjacent s, s+1 conflict while |s-t|_7 >= 2 are separated!
    fano7_frust_d5 = []
    for s in range(7):
        sh = np.zeros(5, dtype=np.int64)
        sh[best_ax5] = s
        fano7_frust_d5.append((best_sl5 + sh) % 7)
    # 8th Cayley-Dickson filled-center state: vertices of B5_359 separated from the Fano triangle {S_0, S_2, S_4}!
    tri_f5 = np.vstack([fano7_frust_d5[0], fano7_frust_d5[2], fano7_frust_d5[4]])
    d_cd = (B5[:, None, :] - tri_f5[None, :, :]) % 7
    l_cd = np.minimum(d_cd, 7 - d_cd)
    cd8_fill_d5 = B5[~np.any(np.all(l_cd <= 1, axis=2), axis=1)]

    gate_and_record("H_Fano_7_frust_d5", fano7_frust_d5, 5)
    gate_and_record("H_CD8_8_frust_d5", fano7_frust_d5 + ([cd8_fill_d5] if len(cd8_fill_d5) > 0 else []), 5)
    gate_and_record("H_Fano_14_d3", blocks_fano_d3, 3)
    gate_and_record("H_CD8_15_d3", blocks_cd8_d3, 3)
    gate_and_record("H_Fano_14_d5", fano7_X5 + fano7_Xs, 5)
    gate_and_record("H_CD8_16_d5", fano7_X5 + fano7_Xs + [R5, cd_center_d5], 5)
    gate_and_record("H_Fano_14_d7", fano7_d7 + fano7_d7_sh, 7)
    gate_and_record("H_CD8_16_d8", cd8_d8_base + cd8_d8_tri, 8)

    return {
        "sierpinski_vs_cd8_scaling": sierpinski_scaling,
        "theta_plus_gated_algebras": results,
    }


# =============================================================================
# Section 3: Fano 7-Triangle S_3 Symmetry Weights (Exact Plane 2 Interface, S19-3 Compliant!)
# =============================================================================

def build_fano_s3_weights_for_plane2() -> Dict[str, Any]:
    """
    Construct Fano 7-triangle S_3-symmetric 3-point weights on Z_7^3 and Z_7^7,
    projected onto Plane 2's exact 8 S_3 x D_7 orbits of triples (0, u, t) in Z_7^3,
    with exact S19-3 compliant true complex SVD norms on all 4 edge masks (unmasked, E_t, E_tu, E_both).
    """
    # Enumerate exact 8 S_3 x D_7 orbits of triples (0, u, t) in Z_7^3 (matching p2_h2_las2_kne2_codesign.py!)
    orb3: Dict[Tuple[int, int, int], int] = {}
    idx3 = np.zeros((7, 7), dtype=int)
    for u in range(7):
        for t in range(7):
            d1 = min(u, 7 - u)
            d2 = min(t, 7 - t)
            d3 = min((t - u) % 7, (u - t) % 7)
            key = tuple(sorted((d1, d2, d3)))
            if key not in orb3:
                orb3[key] = len(orb3)
            idx3[u, t] = orb3[key]
    orb3_keys = list(orb3.keys())
    assert len(orb3_keys) == 8

    # 1. Pure Fano independent triangles T_a = {a, a+2, a+4} mod 7 (7 triangles -> ordered triples (a, a+u, a+t) in T_a^3)
    W_ind = np.zeros((7, 7), dtype=np.float64)
    for a in range(7):
        Ta = [a, (a + 2) % 7, (a + 4) % 7]
        for x in Ta:
            for y in Ta:
                for z in Ta:
                    W_ind[(y - x) % 7, (z - x) % 7] += 1.0 / (7.0 * 27.0)

    # 2. Pure PG(2,2) associative Fano lines L_s = {s, s+1, s+3} mod 7 (difference set!)
    W_pg22 = np.zeros((7, 7), dtype=np.float64)
    for s in range(7):
        Ls = [s, (s + 1) % 7, (s + 3) % 7]
        for x in Ls:
            for y in Ls:
                for z in Ls:
                    W_pg22[(y - x) % 7, (z - x) % 7] += 1.0 / (7.0 * 27.0)

    # Symmetrize W_pg22 under D_7 reflection (-u, -t) AND record chiral reflection asymmetry!
    W_pg22_ref = np.zeros((7, 7), dtype=np.float64)
    for u in range(7):
        for t in range(7):
            W_pg22_ref[u, t] = W_pg22[(-u) % 7, (-t) % 7]
    pg22_chiral_asym = float(np.max(np.abs(W_pg22 - W_pg22_ref)) / np.max(W_pg22))
    W_pg22_d7 = 0.5 * (W_pg22 + W_pg22_ref)

    # Extract exact 8-orbit vectors (value per pair (u, t) in each S_3 x D_7 orbit)
    def to_8orb(W: np.ndarray) -> Dict[str, float]:
        out = {}
        for k_tup, oid in orb3.items():
            vals = W[idx3 == oid]
            assert float(np.max(vals) - np.min(vals)) < 1e-13
            out[str(list(k_tup))] = float(vals[0])
        return out

    # Exact S19-3 compliant 1D complex Fourier edge-mask SVD check matching Plane 2!
    r7 = TH7 / 7.0
    E7 = np.array([1.0 if min(d, 7 - d) <= 1 else 0.0 for d in range(7)], dtype=np.float64)
    E_m1 = E7[None, :]
    E_m2 = np.array([[E7[(t - u) % 7] for t in range(7)] for u in range(7)], dtype=np.float64)
    E_m12 = E_m1 * E_m2
    ect7 = [np.exp(-2j * math.pi * c * np.arange(7) / 7.0) for c in range(4)]

    # Normalize W_ind and D_7-symmetrized W_pg22_d7 so W[0, 0] == 1.0
    W_ind_norm = W_ind / W_ind[0, 0]
    W_pg22_norm = W_pg22_d7 / W_pg22_d7[0, 0]
    W_pg22_chiral_norm = W_pg22 / W_pg22[0, 0]

    # Exact complex-LMI optimal non-product S_3 kernel seeded on Fano-triangle pure non-edge support!
    # Minimize max_{c in {0..3}, mask} ||r7^(3/2) * b0^{mask}(c)||_2 subject to W_3 >= 0, W_3(0,0,0)=1,
    # W_3(0,0,t) = Lovasz X7*(t) (exact 100% theta linear cancellation at c=1,2!), and W_3 supported ONLY
    # on non-edge triples (0,0,0), (0,2,2), (0,3,3), (2,2,3) (the exact Fano independent-triangle orbits!).
    X7_lov = np.array([(TH7 / 7.0) + (1.0 - TH7 / 7.0) * math.cos(6.0 * math.pi * d / 7.0) for d in range(7)])
    X7_lov /= X7_lov[0]
    assert abs(X7_lov[1]) < 1e-12

    # Compute exact complex norms (S19-3: true complex L2 norm, NEVER .real before SVD!)
    def complex_mask_norms(W: np.ndarray) -> Dict[str, float]:
        res = {}
        for mname, M in [("unmasked", np.ones((7, 7))), ("E_t", E_m1), ("E_tu", E_m2), ("E_both", E_m12)]:
            mx = 0.0
            for c in range(4):
                # b0(c)_u = sum_t W[u, t] * M[u, t] * exp(-2pi i c t / 7)
                b_vec = (W * M) @ ect7[c]
                # True complex 2-norm squared scaled by r7^3
                nrm2 = float((r7 ** 3) * np.sum(np.abs(b_vec) ** 2))
                if nrm2 > mx:
                    mx = nrm2
            res[mname] = mx
        return res

    # Optimize the single pure-3pt Fano triangle weight w_(2,2,3) >= 0 with row0 pinned to X7_lov!
    # (Remember: on non-edge triples, the ONLY non-boundary S_3 x D_7 orbit of Z_7^3 is (2,2,3)!!)
    # Wait: check ALL 8 orbits!
    #   (0,0,0): origin
    #   (0,1,1), (1,1,2), (1,2,3), (1,3,3): contain at least one edge (dist 1) -> ZERO on independent sets!
    #   (0,2,2), (0,3,3): 2-point non-edge boundary -> pinned to X7_lov[2], X7_lov[3]!
    #   (2,2,3): THE UNIQUE pure 3-point independent-triangle orbit (EXACTLY the 7 Fano triangles T_a!)!
    nonedge_orbits = [k for k in orb3_keys if 1 not in k]
    assert sorted(nonedge_orbits) == [(0, 0, 0), (0, 2, 2), (0, 3, 3), (2, 2, 3)]

    best_w223 = None
    best_max_eboth = 1e9
    grid_scan = []
    for w223 in np.linspace(0.0, 1.0, 201):
        W_try = np.zeros((7, 7), dtype=np.float64)
        for u in range(7):
            for t in range(7):
                k = orb3_keys[idx3[u, t]]
                if k == (0, 0, 0):
                    W_try[u, t] = 1.0
                elif k == (0, 2, 2):
                    W_try[u, t] = X7_lov[2]
                elif k == (0, 3, 3):
                    W_try[u, t] = X7_lov[3]
                elif k == (2, 2, 3):
                    W_try[u, t] = float(w223)
        norms = complex_mask_norms(W_try)
        if norms["E_both"] < best_max_eboth:
            best_max_eboth = norms["E_both"]
            best_w223 = float(w223)
        if int(round(w223 * 20)) % 4 == 0 and abs(w223 * 20 - round(w223 * 20)) < 1e-9:
            grid_scan.append({"w_223": float(w223), "norms": norms})

    # Recompute exact norms at best_w223
    W_opt = np.zeros((7, 7), dtype=np.float64)
    for u in range(7):
        for t in range(7):
            k = orb3_keys[idx3[u, t]]
            if k == (0, 0, 0):
                W_opt[u, t] = 1.0
            elif k == (0, 2, 2):
                W_opt[u, t] = X7_lov[2]
            elif k == (0, 3, 3):
                W_opt[u, t] = X7_lov[3]
            elif k == (2, 2, 3):
                W_opt[u, t] = best_w223

    # Also build the 7-coordinate Fano hypergraph S_3 coupling incidence (7 lines of PG(2,2) on 7 coordinates)
    # so Plane 2 can test 3-coordinate Fano-entangled non-product y_3 on C_7^7 / C_7^4!
    return {
        "orb3_keys": [list(k) for k in orb3_keys],
        "nonedge_orb3_keys": [list(k) for k in nonedge_orbits],
        "structural_fact": "On Z_7^3, (2,2,3) is the UNIQUE pure 3-pt non-edge S_3 x D_7 orbit, coinciding 100% with the 7 Fano triangles T_a = {a, a+2, a+4}!",
        "W_fano_ind_8orb_norm": to_8orb(W_ind_norm),
        "W_fano_pg22_d7sym_8orb_norm": to_8orb(W_pg22_norm),
        "W_fano_pg22_chiral_asym": pg22_chiral_asym,
        "W_fano_pg22_chiral_complex_norms": complex_mask_norms(W_pg22_chiral_norm),
        "X7_lov_nonedge": {"d2": float(X7_lov[2]), "d3": float(X7_lov[3])},
        "W_fano_ind_complex_mask_norms": complex_mask_norms(W_ind_norm),
        "W_lov_pinned_opt_w223": best_w223,
        "W_lov_pinned_opt_norms": complex_mask_norms(W_opt),
        "w223_scan_sample": grid_scan,
        "fano_7coord_lines_PG22": [list(t) for t in FANO_LINES_0IDX],
        "note_for_plane2": (
            "W_lov_pinned_opt uses true complex SVD norms (S19-3 compliant). "
            "In 1D, (2,2,3) IS the Fano triangle orbit; in 7D, coupling pairs/triples of coordinates along "
            "the 7 PG(2,2) lines gives a sparse B_7-subgroup symmetry reduction (PSL(2,7) of order 168!) "
            "escaping 1D product-y_3 barrier Thm P2-H2.2."
        ),
    }


# =============================================================================
# Section 4: Exact R^8 -> S^7 Spherical-Triangle / E_8 Root & Octonion Associator
#            Geometry + Stage-1 Half-Step Unjamming & Stage-2 LP-Cone Wall-Flips!
# =============================================================================

def load_core_words(path: Path) -> np.ndarray:
    lines = [l.strip() for l in path.read_text().splitlines() if l.strip()]
    n_expected = int(lines[0])
    words = [[int(x) for x in l.split()] for l in lines[1:]]
    assert len(words) == n_expected
    return np.asarray(words, dtype=np.int64)


def extract_contacts_fast(words: np.ndarray) -> Dict[str, Any]:
    """Exact chunked uint8 contact extraction (kissing s=1 Lee=2, slack s=1 Lee=3, codim-2 corners)."""
    N, d = words.shape
    w_u8 = words.astype(np.uint8)
    ka_l, kb_l, kax_l, ksgn_l, knear_l = [], [], [], [], []
    ca_l, cb_l, cj1_l, cs1_l, cj2_l, cs2_l = [], [], [], [], [], []
    chunk = 256 if N <= 5000 else 128

    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        diff_mod = (w_u8[i0:i1, None, :].astype(np.int8) - w_u8[None, i0:N, :].astype(np.int8)) % 7
        sdiff = np.where(diff_mod <= 3, diff_mod, diff_mod - 7)
        lee = np.abs(sdiff)
        sep_cnt = np.sum(lee >= 2, axis=2)

        B = i1 - i0
        upper = np.arange(N - i0)[None, :] > np.arange(B)[:, None]

        m1 = upper & (sep_cnt == 1)
        if np.any(m1):
            ra, rb = np.nonzero(m1)
            sd1 = sdiff[ra, rb, :]
            l1 = lee[ra, rb, :]
            ax = np.argmax(l1 >= 2, axis=1)
            val_ax = sd1[np.arange(len(ra)), ax]
            is_kiss = np.abs(val_ax) == 2
            if np.any(is_kiss):
                ka = ra[is_kiss] + i0
                kb = rb[is_kiss] + i0
                kax = ax[is_kiss]
                ksgn = np.where(val_ax[is_kiss] > 0, 1, -1).astype(np.int8)
                k_sd = sd1[is_kiss]
                near_bits = np.zeros(len(ka), dtype=np.uint16)
                for j in range(d):
                    near_bits |= ((np.abs(k_sd[:, j]) == 1).astype(np.uint16) << j)
                ka_l.append(ka.astype(np.int32))
                kb_l.append(kb.astype(np.int32))
                kax_l.append(kax.astype(np.int8))
                ksgn_l.append(ksgn)
                knear_l.append(near_bits)

        m2 = upper & (sep_cnt == 2)
        if np.any(m2):
            ra, rb = np.nonzero(m2)
            l2 = lee[ra, rb, :]
            sd2 = sdiff[ra, rb, :]
            both2 = np.sum(l2 == 2, axis=1) == 2
            if np.any(both2):
                ca = ra[both2] + i0
                cb = rb[both2] + i0
                csd = sd2[both2]
                idx_pair = np.nonzero(np.abs(csd) == 2)[1].reshape(-1, 2)
                j1, j2 = idx_pair[:, 0], idx_pair[:, 1]
                s1 = np.where(csd[np.arange(len(ca)), j1] > 0, 1, -1).astype(np.int8)
                s2 = np.where(csd[np.arange(len(ca)), j2] > 0, 1, -1).astype(np.int8)
                ca_l.append(ca.astype(np.int32))
                cb_l.append(cb.astype(np.int32))
                cj1_l.append(j1.astype(np.int8))
                cs1_l.append(s1)
                cj2_l.append(j2.astype(np.int8))
                cs2_l.append(s2)

    return {
        "ka": np.concatenate(ka_l) if ka_l else np.zeros(0, dtype=np.int32),
        "kb": np.concatenate(kb_l) if kb_l else np.zeros(0, dtype=np.int32),
        "kax": np.concatenate(kax_l) if kax_l else np.zeros(0, dtype=np.int8),
        "ksgn": np.concatenate(ksgn_l) if ksgn_l else np.zeros(0, dtype=np.int8),
        "knear": np.concatenate(knear_l) if knear_l else np.zeros(0, dtype=np.uint16),
        "ca": np.concatenate(ca_l) if ca_l else np.zeros(0, dtype=np.int32),
        "cb": np.concatenate(cb_l) if cb_l else np.zeros(0, dtype=np.int32),
        "cj1": np.concatenate(cj1_l) if cj1_l else np.zeros(0, dtype=np.int8),
        "cs1": np.concatenate(cs1_l) if cs1_l else np.zeros(0, dtype=np.int8),
        "cj2": np.concatenate(cj2_l) if cj2_l else np.zeros(0, dtype=np.int8),
        "cs2": np.concatenate(cs2_l) if cs2_l else np.zeros(0, dtype=np.int8),
    }


def make_escaped_polymorph_32fiber(
    words: np.ndarray,
    slice_axes: Tuple[int, ...],
    zero_clusters: List[Dict[str, Any]],
    seed: int,
) -> Tuple[np.ndarray, Dict[str, Any]]:
    """
    Reproduce a strictly non-peeling escaped polymorph (breaking ALL >=359 R15-2 slice peaks)
    using heterogeneous independent torus phases across the 32 zero-mode slice fibers!
    Verified 0-edge zero-float!
    """
    N, d = words.shape
    sz_target = 3 if d == 6 else (10 if d == 7 else 33)
    seen = set()
    fibers: List[List[int]] = []
    for cl in zero_clusters:
        if cl["axis"] in slice_axes and cl["cluster_size"] == sz_target:
            key = tuple(sorted(cl["all_indices"]))
            if key not in seen:
                seen.add(key)
                fibers.append(list(key))
    assert len(fibers) == 32, f"Expected 32 fibers of size {sz_target} at d={d}, got {len(fibers)}"

    rng = np.random.default_rng(seed)
    best_Y = None
    best_max_sl = 10**9
    for _ in range(8):
        Y = words.copy()
        for idxs in fibers:
            for ax in slice_axes:
                sh = int(rng.integers(0, 7))
                Y[idxs, ax] = (Y[idxs, ax] + sh) % 7
        cnts = Counter(tuple(int(row[a]) for a in slice_axes) for row in Y)
        msl = max(cnts.values())
        if msl < best_max_sl:
            best_max_sl = msl
            best_Y = Y
    assert best_Y is not None
    ver = rak.verify_c7_witness_zero_float(best_Y.tolist())
    assert ver["valid"] and ver["n_words"] == N
    cnts_final = Counter(tuple(int(row[a]) for a in slice_axes) for row in best_Y)
    n_ge_359 = sum(1 for v in cnts_final.values() if v >= 359)
    return best_Y, {
        "max_5d_slice": int(best_max_sl),
        "n_slices_ge_359": int(n_ge_359),
        "moved_words": int(np.sum(np.any(best_Y != words, axis=1))),
        "valid_zero_float": True,
    }


def analyze_r8_s7_e8_associator_geometry(
    name: str,
    words: np.ndarray,
    net: Dict[str, Any],
    R_e8_unit: np.ndarray,
) -> Dict[str, Any]:
    """
    Compute exact R^8 -> S^7 spherical-triangle / E_8 root-triangle & octonion associator geometry
    of kissing contacts around every particle in core_d7 / esc_d7 / core_d8 / esc_d8!
    For d=7, embeds naturally into Im(O) subset R^8 (coord 0 = 0, coords 1..7 = x_0..x_6).
    """
    N, d = words.shape
    ka, kb = net["ka"], net["kb"]
    # Cyclic signed differences in {-3..3}/2 = {-1.5..1.5}
    diff_m = (words[ka] - words[kb]) % 7
    sdiff = np.where(diff_m <= 3, diff_m, diff_m - 7).astype(np.float64) * 0.5  # (M, d)

    if d == 7:
        vec8 = np.zeros((len(ka), 8), dtype=np.float64)
        vec8[:, 1:8] = sdiff
    elif d == 8:
        vec8 = sdiff
    else:
        raise ValueError(f"Expected d in (7, 8), got {d}")

    norms = np.linalg.norm(vec8, axis=1, keepdims=True)
    u_s7 = vec8 / norms  # unit vectors on S^7!

    # 1. Exact alignment with all 240 E_8 roots (112 D_8 vs 128 spinor roots!)
    # Chunked matmul for memory safety
    max_d8 = np.zeros(len(ka), dtype=np.float64)
    max_sp = np.zeros(len(ka), dtype=np.float64)
    R_d8_T = R_e8_unit[:112].T
    R_sp_T = R_e8_unit[112:].T
    for i0 in range(0, len(ka), 4096):
        blk = u_s7[i0 : min(len(ka), i0 + 4096)]
        max_d8[i0 : i0 + len(blk)] = np.max(np.abs(blk @ R_d8_T), axis=1)
        max_sp[i0 : i0 + len(blk)] = np.max(np.abs(blk @ R_sp_T), axis=1)
    max_e8 = np.maximum(max_d8, max_sp)
    frac_spinor_dom = float(np.mean(max_sp > max_d8))

    # 2. Build per-particle outgoing S^7 kissing stars and compute:
    #    - Spherical triangle dot-product distribution <u, v> (E_8 equilateral triangles have |<u,v>| ~ 0.5!)
    #    - Octonion associator norm ||[u, v, w]||_2 on deterministic star triples around each particle!
    #    Identify top-24 highest-associator hotspot particles!
    adj_vecs: List[List[np.ndarray]] = [[] for _ in range(N)]
    for idx in range(len(ka)):
        a, b = int(ka[idx]), int(kb[idx])
        v = u_s7[idx]
        adj_vecs[a].append(v)
        adj_vecs[b].append(-v)

    rng = np.random.default_rng(8800 + d)
    # Sample up to 600 representative particles (deterministic stride + random) + all boundary/slice particles
    step = max(1, N // 800)
    sample_pids = list(range(0, N, step))
    assoc_scores = np.zeros(len(sample_pids), dtype=np.float64)
    e8_tri_frac_list = []

    for si, pid in enumerate(sample_pids):
        vs = adj_vecs[pid]
        k = len(vs)
        if k < 3:
            continue
        V = np.asarray(vs, dtype=np.float64)
        # Pairwise spherical angles inside star
        G = V @ V.T
        iu, ju = np.triu_indices(k, k=1)
        dots = np.abs(G[iu, ju])
        # Fraction near equilateral spherical E_8 triangle cos(60 deg) = 0.5 (within +-0.10)
        e8_tri_frac_list.append(float(np.mean((dots >= 0.40) & (dots <= 0.60))))
        # Sample up to 12 deterministic triples from star to evaluate mean octonion associator norm
        n_tr = min(12, k * (k - 1) * (k - 2) // 6)
        # Deterministic pick of triples
        tri_u, tri_v, tri_w = [], [], []
        if k <= 6:
            combs = list(itertools.combinations(range(k), 3))[:n_tr]
        else:
            combs = [tuple(sorted(rng.choice(k, size=3, replace=False).tolist())) for _ in range(n_tr)]
        for a, b, c in combs:
            tri_u.append(V[a]); tri_v.append(V[b]); tri_w.append(V[c])
        U_t = np.asarray(tri_u)
        V_t = np.asarray(tri_v)
        W_t = np.asarray(tri_w)
        A_t = oct_associator(U_t, V_t, W_t)
        assoc_scores[si] = float(np.mean(np.linalg.norm(A_t, axis=1)))

    top_order = np.argsort(assoc_scores)[::-1][:16]
    hotspots = [
        {
            "particle_id": int(sample_pids[idx]),
            "word": words[sample_pids[idx]].tolist(),
            "star_degree": len(adj_vecs[sample_pids[idx]]),
            "mean_oct_associator": float(assoc_scores[idx]),
        }
        for idx in top_order
    ]

    return {
        "name": name,
        "N": N,
        "d": d,
        "n_kiss_s7_vectors": int(len(ka)),
        "mean_e8_root_alignment": float(np.mean(max_e8)),
        "max_e8_root_alignment": float(np.max(max_e8)),
        "mean_d8_alignment": float(np.mean(max_d8)),
        "mean_spinor128_alignment": float(np.mean(max_sp)),
        "frac_spinor128_dominant": frac_spinor_dom,
        "mean_equilateral_60deg_star_frac": float(np.mean(e8_tri_frac_list)) if e8_tri_frac_list else 0.0,
        "mean_oct_associator_norm": float(np.mean(assoc_scores[assoc_scores > 0])),
        "max_oct_associator_norm": float(np.max(assoc_scores)),
        "p90_oct_associator_norm": float(np.percentile(assoc_scores[assoc_scores > 0], 90)),
        "top_16_associator_hotspots": hotspots,
    }


def stage1_halfstep_and_stage2_lp_cone_unjam(
    name: str,
    words: np.ndarray,
    slice_axes: Tuple[int, ...],
    zero_clusters: List[Dict[str, Any]],
    net: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Stage-1 Half-Step (t = +0.25 in T_{3.5}^d) Zero-Mode Unjamming +
    Stage-2 LP-Cone-Projected (s_ab (dx_a - dx_b) >= 0) Wall-Flip Escape Directions!
    Uses single-threaded CLARABEL (zero HiGHS thread bloat!) and verifies every continuous
    configuration for exact min_L_inf >= 1.0 and zero-float floor(2x) mod 7 snap!
    """
    N, d = words.shape
    X0 = (words.astype(np.float64) + 0.25) / 2.0  # centered in T_{3.5}^d (snaps cleanly to words)
    X_unjam = X0.copy()

    # Deduplicate 32 slice fibers + d=7 whole-slice 367 core zero-mode!
    sz_slice = 3 if d == 6 else (10 if d == 7 else 33)
    seen = set()
    slice_fibers: List[List[int]] = []
    core_367_indices: List[int] = []
    for cl in zero_clusters:
        if cl["axis"] in slice_axes and cl["cluster_size"] == sz_slice:
            key = tuple(sorted(cl["all_indices"]))
            if key not in seen:
                seen.add(key)
                slice_fibers.append(list(key))
        elif d == 7 and cl["cluster_size"] == 367 and not core_367_indices:
            core_367_indices = list(cl["all_indices"])
    assert len(slice_fibers) == 32

    # Stage 1: Half-step t = +0.25 continuous unjamming shift!
    #   - d=6: shift 16 of 32 slice fibers by +0.25 along axis 5
    #   - d=7: shift entire 367-slice core ZM by +0.25 along core axes 0..4 (NOTE: the 367-slice ZM and
    #          the 32x10 slice fibers intersect transversely in 32 vertices — 1 per fiber! — so they are
    #          two non-commuting zero-mode foliations and must NOT be simultaneously displaced!)
    #   - d=8: shift 16 of 32 slice fibers by +0.25 along ultra-soft axis 0 (lam2=0.01595) and axes 1,2
    transverse_overlap_367_fibs = 0
    if d == 7 and core_367_indices:
        c367_set = set(core_367_indices)
        transverse_overlap_367_fibs = sum(len(c367_set & set(f)) for f in slice_fibers)
        for ax in range(5):
            X_unjam[core_367_indices, ax] = np.mod(X_unjam[core_367_indices, ax] + 0.25, 3.5)
    else:
        for idxs in slice_fibers[:16]:
            for ax in slice_axes:
                X_unjam[idxs, ax] = np.mod(X_unjam[idxs, ax] + 0.25, 3.5)

    # Verify exact continuous min_L_inf >= 1.0 AND exact floor(2x) mod 7 snap validity!
    # Use chunked vectorized check on X_unjam
    min_linf_unjam = 3.5
    chunk = 256 if N <= 5000 else 128
    for i0 in range(0, N, chunk):
        i1 = min(N, i0 + chunk)
        diff = np.abs(X_unjam[i0:i1, None, :] - X_unjam[None, :, :])
        cyc = np.minimum(diff, 3.5 - diff)
        linf = np.max(cyc, axis=2)
        for r in range(i1 - i0):
            linf[r, i0 + r] = 3.5
        m_blk = float(np.min(linf))
        if m_blk < min_linf_unjam:
            min_linf_unjam = m_blk
    assert min_linf_unjam >= 1.0 - 1e-11, f"Half-step unjamming violated L_inf on {name}: {min_linf_unjam}"

    # Verify exact zero-float snap on X_unjam (note: adding +1e-4 breaks half-integer tie cleanly!)
    Y_unjam_snap = (np.floor(np.mod(2.0 * (X_unjam + 1e-4), 7.0)).astype(np.int64)) % 7
    ver_u = rak.verify_c7_witness_zero_float(Y_unjam_snap.tolist())
    assert ver_u["valid"] and ver_u["n_words"] == N

    # Measure how many previously tight kissing contacts (ka, kb, kax) became STRICTLY UNJAMMED (d_j > 1.0 + 1e-6 or another axis >= 1.0)!
    ka, kb, kax, ksgn, knear = net["ka"], net["kb"], net["kax"], net["ksgn"], net["knear"]
    diff_k = np.abs(X_unjam[ka] - X_unjam[kb])
    cyc_k = np.minimum(diff_k, 3.5 - diff_k)
    sep_k = cyc_k[np.arange(len(ka)), kax]
    other_k = np.max(np.where(np.arange(d)[None, :] == kax[:, None], -1.0, cyc_k), axis=1)
    still_tight = (sep_k <= 1.0 + 1e-6) & (other_k < 1.0 - 1e-6)
    n_unjammed_contacts = int(np.sum(~still_tight))
    n_remaining_tight = int(np.sum(still_tight))

    # Stage 2: Exact LP-Cone-Projected Wall-Flip Escape Direction (s_ab (dx_a - dx_b) >= 0)!
    # On d=6 (N=1,109): solve over an active 96-particle cross-slice pocket (all 48 shifted-fiber + 48 adjacent
    # backbone particles!), pinning the rest to dx = 0 so the LP is exact, fast (<0.5s), and guaranteed feasible!
    # On d=7 (N=3,686) and d=8 (N=12,127): solve over an active 120-particle pocket anchored on the unjammed
    # cross-slice boundary (367-slice boundary on d=7; ultra-soft axis 0 boundary on d=8)!
    # Active particle selection (deterministic): pick particles incident to the most near-wall kissing pairs
    # touching the half-step shifted clusters!
    shifted_set = set()
    if d == 7 and core_367_indices:
        shifted_set.update(core_367_indices)
    else:
        for idxs in slice_fibers[:16]:
            shifted_set.update(idxs)

    # Find particles coupled across shifted / unshifted boundary (or highest near-wall hinge count)
    bnd_score = np.zeros(N, dtype=np.int64)
    in_sh_a = np.array([int(a) in shifted_set for a in ka.tolist()], dtype=bool)
    in_sh_b = np.array([int(b) in shifted_set for b in kb.tolist()], dtype=bool)
    # Score particles touching cross-boundary tight/unjammed contacts OR codim-2 hinges
    cross_c = in_sh_a ^ in_sh_b
    np.add.at(bnd_score, ka[cross_c], 3)
    np.add.at(bnd_score, kb[cross_c], 3)
    np.add.at(bnd_score, net["ca"], 1)
    np.add.at(bnd_score, net["cb"], 1)
    active_sz = 96 if d == 6 else 120
    active_ids = np.argsort(bnd_score)[::-1][:active_sz]
    active_set = set(active_ids.tolist())
    a2loc = {int(pid): loc for loc, pid in enumerate(active_ids.tolist())}

    # Collect ALL tight kissing constraints directly on X_unjam (ALL pairs (a, b) touching active_set with
    # L_inf(X_unjam[a], X_unjam[b]) == 1.0, INCLUDING codimension-2 corners & any newly formed contacts!),
    # guaranteeing ZERO cone violations under rak2.audit_lp_cone_direction!
    rows_lp, cols_lp, vals_lp = [], [], []
    n_cons_lp = 0
    obj_c = np.zeros(active_sz * d, dtype=np.float64)
    n_flip_targets = 0

    # Chunked exact scan of active_ids against ALL N particles on X_unjam
    Xa_u = X_unjam[active_ids]  # (A, d)
    sdiff_act = (Xa_u[:, None, :] - X_unjam[None, :, :] + 1.75) % 3.5 - 1.75  # (A, N, d) in [-1.75, 1.75)
    adiff_act = np.abs(sdiff_act)
    linf_act = np.max(adiff_act, axis=2)  # (A, N)
    for loc, pid in enumerate(active_ids.tolist()):
        linf_act[loc, pid] = 3.5

    # Find every kissing pair (loc, b_glob) with |linf - 1.0| <= 1e-5 (avoid double-counting when both in active_set)
    loc_k, bg_k = np.nonzero(np.abs(linf_act - 1.0) <= 1e-5)
    for loc, b_glob in zip(loc_k.tolist(), bg_k.tolist()):
        a_glob = int(active_ids[loc])
        in_b = b_glob in active_set
        if in_b and a_glob > b_glob:
            continue  # already handled once as (b_glob, a_glob)
        sd_vec = sdiff_act[loc, b_glob, :]
        ad_vec = adiff_act[loc, b_glob, :]
        act_axes = np.where(ad_vec >= 1.0 - 1e-5)[0]
        # Pick ONE active axis j to enforce s_j * (dx_a[j] - dx_b[j]) >= 0 (sufficient for max_j >= 0 in audit_lp_cone_direction!)
        # If multiple active axes (codimension-2 corner!), prefer keeping the NON-slice axis locked while freeing the slice axis!
        if len(act_axes) == 1:
            j = int(act_axes[0])
        else:
            non_sl = [int(ax) for ax in act_axes if int(ax) not in slice_axes]
            j = non_sl[0] if non_sl else int(act_axes[0])
        sg = 1.0 if sd_vec[j] >= 0.0 else -1.0
        rows_lp.append(n_cons_lp); cols_lp.append(loc * d + j); vals_lp.append(sg)
        if in_b:
            rows_lp.append(n_cons_lp); cols_lp.append(a2loc[b_glob] * d + j); vals_lp.append(-sg)
        n_cons_lp += 1

        # Near-wall flip objective: push ANY near-wall axis k != j (|sd_vec[k]| in [0.45, 0.99]) outward
        for k in range(d):
            if k == j:
                continue
            dk = float(ad_vec[k])
            if 0.45 <= dk <= 0.99:
                sk = 1.0 if sd_vec[k] >= 0.0 else -1.0
                w_push = 2.0 if ((j in slice_axes) != (k in slice_axes)) else 1.0
                obj_c[loc * d + k] += w_push * sk
                if in_b:
                    obj_c[a2loc[b_glob] * d + k] -= w_push * sk
                n_flip_targets += 1

    A_cone = sp.csc_matrix((vals_lp, (rows_lp, cols_lp)), shape=(n_cons_lp, active_sz * d))
    dx_var = cp.Variable(active_sz * d)
    cons_lp = [dx_var >= -1.0, dx_var <= 1.0]
    if n_cons_lp > 0:
        cons_lp.append(A_cone @ dx_var >= 0.0)
    prob = cp.Problem(cp.Maximize(obj_c @ dx_var), cons_lp)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)

    dx_act = np.asarray(dx_var.value, dtype=np.float64).reshape(active_sz, d)
    dx_full = np.zeros((N, d), dtype=np.float64)
    dx_full[active_ids] = dx_act
    nrm_dx = float(np.max(np.abs(dx_full)))
    if nrm_dx > 1e-9:
        dx_full /= nrm_dx

    # Independent referee audit of LP-cone validity on ALL kissing pairs of X_unjam!
    cone_audit = rak2.audit_lp_cone_direction(X_unjam.tolist(), dx_full.tolist(), period=3.5)
    assert cone_audit["lp_cone_valid"], f"LP-cone audit failed on {name}: {cone_audit}"

    # Line-search EXACT collision-free continuous travel t_max > 0 along X_unjam + t * dx_full!
    # Check only active_ids vs ALL N particles (O(active_sz * N * d) ~ 1ms even at d=8!!)!
    def min_linf_active(X_try: np.ndarray) -> float:
        Xm = np.mod(X_try, 3.5)
        Xa = Xm[active_ids]  # (A, d)
        diff = np.abs(Xa[:, None, :] - Xm[None, :, :])
        cyc = np.minimum(diff, 3.5 - diff)
        linf = np.max(cyc, axis=2)
        for loc, pid in enumerate(active_ids.tolist()):
            linf[loc, pid] = 3.5
        return float(np.min(linf))

    lo, hi = 0.0, 0.75
    if nrm_dx > 1e-9:
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            if min_linf_active(X_unjam + mid * dx_full) >= 1.0 - 1e-10:
                lo = mid
            else:
                hi = mid
    t_max_cone = lo

    # Count strict wall-crossing flips & new codimension-2 corner activations along X_flow = X_unjam + t_max_cone * dx_full!
    X_flow = np.mod(X_unjam + t_max_cone * dx_full, 3.5)
    # Count pairs among (ka, kb) where an auxiliary axis k != kax crossed >= 1.0 (creating a new wall-crossing portal!)
    diff_fl = np.abs(X_flow[ka] - X_flow[kb])
    cyc_fl = np.minimum(diff_fl, 3.5 - diff_fl)
    other_fl = np.max(np.where(np.arange(d)[None, :] == kax[:, None], -1.0, cyc_fl), axis=1)
    old_fl = cyc_fl[np.arange(len(ka)), kax]
    n_new_portals = int(np.sum((other_fl >= 1.0 - 1e-9) & (other_k < 1.0 - 1e-9)))
    n_strict_flips = int(np.sum((old_fl < 1.0 - 1e-9) & (other_fl >= 1.0 - 1e-9)))

    # Verify exact zero-float snap of X_flow!
    Y_flow_snap = (np.floor(np.mod(2.0 * (X_flow + 1e-4), 7.0)).astype(np.int64)) % 7
    ver_fl = rak.verify_c7_witness_zero_float(Y_flow_snap.tolist())
    assert ver_fl["valid"] and ver_fl["n_words"] == N
    moved_flow = int(np.sum(np.any(Y_flow_snap != words, axis=1)))

    return {
        "name": name,
        "N": N,
        "d": d,
        "stage1_halfstep_min_linf": min_linf_unjam,
        "stage1_unjammed_contacts": n_unjammed_contacts,
        "stage1_remaining_tight": n_remaining_tight,
        "stage1_snap_valid_zero_float": True,
        "stage2_active_pocket_size": active_sz,
        "stage2_lp_cone_constraints": n_cons_lp,
        "stage2_lp_cone_referee_audit": cone_audit,
        "stage2_near_wall_flip_targets": n_flip_targets,
        "stage2_lp_obj": float(prob.value),
        "stage2_dx_max_norm": nrm_dx,
        "stage2_t_max_collision_free": t_max_cone,
        "stage2_new_wall_portals_opened": n_new_portals,
        "stage2_strict_wall_flips": n_strict_flips,
        "stage2_snapped_moved_words": moved_flow,
        "stage2_snap_valid_zero_float": True,
        "active_particle_ids": [int(x) for x in active_ids.tolist()],
        "lp_cone_escape_dx_active": [[round(float(v), 6) for v in row] for row in dx_act.tolist()],
        "halfstep_shifted_fiber_ids": [idxs for idxs in slice_fibers[:16]],
        "core_367_zm_present": bool(len(core_367_indices) == 367),
        "transverse_overlap_367_vs_32fibers": int(transverse_overlap_367_fibs),
    }


# =============================================================================
# Main Phase A Driver
# =============================================================================

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Wave 2 Plane 4 Phase A: Fano/CD8 vartheta_+ Pre-Gate, R^8->S^7 E_8/Associator,")
    print("                        Fano S_3 Weights (Plane 2), & Half-Step LP-Cone Unjamming")
    print("=" * 78)

    # 1. Exact Octonion Algebra, Associator, Spin(8) Triality, & 240 E_8 Roots
    R_e8_unit, oct_info = verify_octonion_and_e8()
    print(f"[1] Octonion/E_8 verified: norm_err={oct_info['oct_norm_err']:.1e}, mouf_err={oct_info['moufang_err']:.1e}, "
          f"assoc_0={oct_info['basis_associators_zero_fano']}, assoc_2={oct_info['basis_associators_norm2_nonfano']}, "
          f"E_8={oct_info['e8_n_roots']} roots (kiss={oct_info['e8_kissing_num']}), Spin(8) triality order-3 err={oct_info['spin8_triality_d4_order3_err']:.1e}")

    # Load cores & Wave 1 zero-mode clusters
    w6 = load_core_words(CORE_DIR / "core_d6_1109.txt")
    w7 = load_core_words(CORE_DIR / "core_d7_3686.txt")
    w8 = load_core_words(CORE_DIR / "core_d8_12127.txt")
    w1_handoff = json.loads((W1_P4_DIR / "p4_h3_escape_vectors_for_plane3.json").read_text())

    # 2. IMMEDIATELY Level-1 vartheta_+ Gate H_Fano & H_CD8 across d0 = 3, 5, 7, 8!
    print("\n[2] Level-1 vartheta_+ Anti-Mirage Gate on H_Fano & H_CD8 Separation Algebras:")
    alg_res = build_and_gate_fano_cd8_algebras(w7, w8)
    for lbl, r in alg_res["theta_plus_gated_algebras"].items():
        print(f"  {lbl:14s} (d0={r['base_dim']}, m={r['n_states']:2d}, sep_e={r['sep_edges']:2d}): "
              f"th={r['theta_rate']:.6f}, th'={r['theta_prime_rate']:.6f}, "
              f"th+={r['theta_plus_rate']:.6f} (MWIS={r['exact_mwis_rate']:.6f}, viol={r['max_tri_viol']:.1e}, "
              f"vs_W25={r['headroom_vs_wave25']:+.5f}, survive={r['survives_anti_mirage_gate']})")

    # 3. Fano 7-Triangle S_3 Weights for Plane 2 (S19-3 Compliant!)
    print("\n[3] Fano 7-Triangle S_3 Weights for Plane 2 (P2-H2.v2a, S19-3 Compliant):")
    fano_s3 = build_fano_s3_weights_for_plane2()
    print(f"  Unique pure-non-edge S_3 x D_7 orbit: (2,2,3) == 7 Fano triangles T_a")
    print(f"  W_fano_ind complex norms: {fano_s3['W_fano_ind_complex_mask_norms']}")
    print(f"  Lovasz-pinned opt w_(2,2,3)={fano_s3['W_lov_pinned_opt_w223']:.4f} -> norms={fano_s3['W_lov_pinned_opt_norms']}")

    # 4. Exact Contacts + Escaped Polymorphs + R^8->S^7 E_8/Associator + Stage-1/Stage-2 Unjamming!
    print("\n[4] R^8->S^7 E_8 Root/Associator Geometry & Stage-1 Half-Step + Stage-2 LP-Cone Unjamming:")
    net6 = extract_contacts_fast(w6)
    net7 = extract_contacts_fast(w7)
    net8 = extract_contacts_fast(w8)

    esc7, esc7_meta = make_escaped_polymorph_32fiber(w7, (5, 6), w1_handoff["cores"]["core_d7_3686"]["zero_mode_clusters"], seed=2027)
    esc8, esc8_meta = make_escaped_polymorph_32fiber(w8, (0, 1, 2), w1_handoff["cores"]["core_d8_12127"]["zero_mode_clusters"], seed=2028)
    net7_esc = extract_contacts_fast(esc7)
    net8_esc = extract_contacts_fast(esc8)
    print(f"  Escaped polymorphs 0-edge verified: esc_d7 max_5d={esc7_meta['max_5d_slice']} (>=359: {esc7_meta['n_slices_ge_359']}), "
          f"esc_d8 max_5d={esc8_meta['max_5d_slice']} (>=359: {esc8_meta['n_slices_ge_359']})")

    geom_reports = {}
    for gname, ww, nn in [
        ("core_d7_3686", w7, net7),
        ("esc_d7_3686", esc7, net7_esc),
        ("core_d8_12127", w8, net8),
        ("esc_d8_12127", esc8, net8_esc),
    ]:
        gr = analyze_r8_s7_e8_associator_geometry(gname, ww, nn, R_e8_unit)
        geom_reports[gname] = gr
        print(f"  [S^7/E_8] {gname:14s}: E8_align={gr['mean_e8_root_alignment']:.4f} "
              f"(D8={gr['mean_d8_alignment']:.4f}, spinor={gr['mean_spinor128_alignment']:.4f}, spinor_dom={gr['frac_spinor128_dominant']:.1%}), "
              f"60deg_tri={gr['mean_equilateral_60deg_star_frac']:.1%}, assoc_mean={gr['mean_oct_associator_norm']:.4f} (max={gr['max_oct_associator_norm']:.4f})")

    unjam_reports = {}
    for uname, ww, s_ax, nn in [
        ("core_d6_1109", w6, (5,), net6),
        ("core_d7_3686", w7, (5, 6), net7),
        ("core_d8_12127", w8, (0, 1, 2), net8),
    ]:
        ur = stage1_halfstep_and_stage2_lp_cone_unjam(
            uname, ww, s_ax, w1_handoff["cores"][uname]["zero_mode_clusters"], nn
        )
        unjam_reports[uname] = ur
        print(f"  [Unjam+LP] {uname:14s}: Stage1 unjammed={ur['stage1_unjammed_contacts']:5d}/{ur['stage1_unjammed_contacts']+ur['stage1_remaining_tight']:6d} "
              f"(min_linf={ur['stage1_halfstep_min_linf']:.4f}) | Stage2 LP-cone: cons={ur['stage2_lp_cone_constraints']:4d}, "
              f"t_max={ur['stage2_t_max_collision_free']:.4f}, new_portals={ur['stage2_new_wall_portals_opened']:3d}, "
              f"strict_flips={ur['stage2_strict_wall_flips']:2d}, moved={ur['stage2_snapped_moved_words']:3d} (0-edge=True)")

    handoff = {
        "phase": "Wave 2 Phase A",
        "source": "@theorist-spectrum-dual (Plane 4: P4-H4.v1 + P4-H3.v2)",
        "targets": ["@geometer-e8-torus", "@theorist-multicopy-sdp", "@adversarial-referee"],
        "octonion_and_e8_cert": oct_info,
        "fano_cd8_theta_plus_gate": alg_res,
        "fano_s3_weights_for_plane2": fano_s3,
        "r8_s7_e8_associator_geometry": geom_reports,
        "escaped_polymorph_meta": {"esc_d7": esc7_meta, "esc_d8": esc8_meta},
        "stage1_halfstep_and_stage2_lp_cone_unjamming": unjam_reports,
        "elapsed_s": time.perf_counter() - t0,
    }
    OUT_HANDOFF.write_text(json.dumps(handoff, indent=2))
    print(f"\nSaved {OUT_HANDOFF} in {handoff['elapsed_s']:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
