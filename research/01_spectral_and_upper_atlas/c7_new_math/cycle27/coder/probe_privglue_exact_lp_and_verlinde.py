#!/usr/bin/env python3
"""
probe_privglue_exact_lp_and_verlinde.py — Cycle 27 `@lab-coder` Probe 1 (Targets A–D Digest + M27-A1/A2)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. OpenAI 2026 Math Corpus Digest for Cycle 27 families:
   F088, F091, F101, F113, F161, F182, F208, F265, F273, F276, F326, F329.
2. Symmetry-reduced active-set HiGHS LP (`<= 2800` active rows, factored 5D->15D evaluation,
   zero dense 2.79M matrix) on:
   - `priv_u1_u1` (`2,793,726` zeros, exact `A<->B` & `+-1` 1,380-var cone),
   - `priv_u1_u2` (`2,764,338` zeros, `+-1`-conjugate factored cone),
   plus `ternary_mod256_engine.py` verification of `H_{15,4}^{priv_glue}` weight-1..3 sparsity.
3. Exact Verlinde `Ver_5` and `Ver_7` fusion algebras (`SU(2)_{p-2}` and `SO(3)_{p-2}`),
   S-matrix diagonalization, quantum dimensions, and non-integer Perron eigendata (`F208`).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import gc
import itertools
import json
import math
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
OPENAI_CONTENTS = Path("/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/CONTENTS.md")
OUT_JSON = ROOT / "cycle27" / "coder" / "probe_privglue_exact_lp_and_verlinde_results.json"

for _p in (ROOT, CYCLE16_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import ternary_mod256_engine as t256  # noqa: E402

ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
H82 = np.array([[1, 2, 1, 2, 0, 0, 3, 0], [1, 2, 0, 0, 1, 2, 0, 3]], dtype=np.int64)


# ---------------------------------------------------------------------------
# Part 1: OpenAI 2026 Math Corpus Digest
# ---------------------------------------------------------------------------

def extract_openai_corpus_digest(target_ids: Sequence[int]) -> Dict[str, Any]:
    """Parse exact statements, preprint paths, and Lean links from CONTENTS.md."""
    text = OPENAI_CONTENTS.read_text(encoding="utf-8")
    target_set = {f"{tid:03d}" for tid in target_ids}
    pattern = re.compile(r"^\*\*(\d{3})\.\s+(.*?)\*\*\s*(.*)$", re.MULTILINE)
    matches = list(pattern.finditer(text))
    digest: Dict[str, Any] = {}
    for idx, m in enumerate(matches):
        fid = m.group(1)
        if fid not in target_set:
            continue
        start = m.start()
        end = matches[idx + 1].start() if idx + 1 < len(matches) else len(text)
        block = text[start:end]
        title = re.sub(r"<[^>]+>", "", m.group(2)).strip().rstrip(".")
        summary = re.sub(r"<[^>]+>", "", m.group(3)).strip()
        pdfs = re.findall(r"\[([^\]]+)\]\((preprints/[^)]+\.pdf)\)", block)
        lean_links = re.findall(r"\[Lean\]\((lean/docs/[^)]+)\)", block)
        digest[f"F{int(fid)}"] = {
            "id": f"F{int(fid)}",
            "title": title,
            "summary": summary,
            "manuscripts": [{"title": pt, "rel_path": pp} for pt, pp in pdfs],
            "lean_docs": lean_links,
        }
    return digest


# ---------------------------------------------------------------------------
# Part 2: Active-Set Cutting-Plane HiGHS LP on priv_u1_u1 & priv_u1_u2 + t256
# ---------------------------------------------------------------------------

def build_h82_priv_block(g_coord: int) -> Dict[str, Any]:
    """Build exact 5D edge lists (E0, E1) and 16,807-coset Poisson & DFT tables for H_{8,2}^* glued at g_coord."""
    u5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
    info_cols = [c for c in range(6) if c != g_coord]
    par_cols = [6, 7]
    h_p_inv = np.eye(2, dtype=np.int64)
    for r in range(2):
        h_p_inv[r, r] = pow(int(H82[r, par_cols[r]]), 5, 7)

    def get_e(x_g: int) -> Tuple[np.ndarray, np.ndarray]:
        rhs = (-x_g * H82[:, g_coord][None, :] - u5 @ H82[:, info_cols].T) % 7
        p = (rhs @ h_p_inv.T) % 7
        ok = np.all((p == 0) | (p == 1) | (p == 6), axis=1)
        e_vec = u5[ok]
        wt = (1 if x_g else 0) + np.sum(e_vec != 0, axis=1) + np.sum(p[ok] != 0, axis=1)
        return e_vec, wt

    e0, wt0 = get_e(0)
    e1, wt1 = get_e(1)
    st5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)

    # Group e0 into {0} (idx 0) + 21 unsigned +- pairs
    pairs0: List[np.ndarray] = []
    pairs0_wt: List[int] = []
    seen = {tuple([0] * 5)}
    for vec, w in zip(e0, wt0):
        t = tuple(int(x) for x in vec)
        if t in seen:
            continue
        neg_t = tuple((-int(x)) % 7 for x in vec)
        seen.add(t)
        seen.add(neg_t)
        pairs0.append(vec)
        pairs0_wt.append(int(w))
    pairs0_arr = np.array(pairs0, dtype=np.int64)  # (21, 5)

    # 5D Fourier grids on all 7^5 = 16,807 cosets
    coeffs5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
    ang0 = (2.0 * math.pi / 7.0) * (coeffs5 @ pairs0_arr.T)
    c0_mat = np.column_stack([np.ones(7**5, dtype=float), 2.0 * np.cos(ang0)])  # (16807, 22)

    ang1 = (-2.0 * math.pi / 7.0) * (coeffs5 @ e1.T)
    c1_mat = np.exp(1j * ang1)  # (16807, 47)

    # Baseline Phi0, Phi1 using exact Lovasz weights alpha1^wt
    w0_base = np.array([1.0] + [ALPHA1 ** w for w in pairs0_wt], dtype=float)
    w1_base = ALPHA1 ** wt1.astype(float)
    phi0 = c0_mat @ w0_base
    phi1 = c1_mat @ w1_base

    return {
        "g_coord": g_coord,
        "e0_count": int(len(e0)),
        "e1_count": int(len(e1)),
        "n_pairs0": int(len(pairs0)),
        "c0_mat": c0_mat,
        "c1_mat": c1_mat,
        "phi0": phi0,
        "phi1": phi1,
    }


def t256_verify_priv_glue(g_a: int, g_b: int) -> Dict[str, Any]:
    """Use uint8 mod-256 ternary_mod256_engine to screen all ternary weight<=3 pairs in H_{15,4}^{priv_glue}."""
    h15 = np.zeros((4, 15), dtype=np.int64)
    r_a = [c for c in range(8) if c != g_a]
    r_b = [c for c in range(8) if c != g_b]
    h15[:2, 0] = H82[:, g_a]
    h15[:2, 1:8] = H82[:, r_a]
    h15[2:, 0] = H82[:, g_b]
    h15[2:, 8:] = H82[:, r_b]

    # Map H15 entries into symmetric {-3..3} so 3-sparse ternary sums fit safely in int8/uint8!
    h15_s = np.where(h15 > 3, h15 - 7, h15)
    # Build all ternary vectors of weight 1..3 in Z^15 (1 + 30 + 420 + 3640 = 4091)
    vecs = []
    for wt in (1, 2, 3):
        for cols in itertools.combinations(range(15), wt):
            for signs in itertools.product((-1, 1), repeat=wt):
                v = np.zeros(15, dtype=np.int64)
                for c, s in zip(cols, signs):
                    v[c] = s
                vecs.append(v)
    v_arr = np.array(vecs, dtype=np.int64)
    # Verify ternary_mod256_engine matches exact mod 7! (Split H15_s into ternary-safe parts via base-2 or +/-1 slices)
    # Note: entries of h15_s are in {-3..3}, write h15_s = u_1 + u_2 + u_3 with ternary {-1,0,1} layers
    u_layers = []
    rem = h15_s.copy()
    for _ in range(3):
        lay = np.sign(rem)
        u_layers.append(lay)
        rem = rem - lay
    assert np.all(rem == 0)
    v_u8 = t256.to_uint8_mod256(v_arr)
    acc_u8 = np.zeros((4, len(v_arr)), dtype=np.uint8)
    for lay in u_layers:
        acc_u8 = (acc_u8 + t256.ternary_matmul_mod256(lay, v_u8.T)) & 0xFF
    acc_s = acc_u8.astype(np.int64)
    acc_s = np.where(acc_s >= 128, acc_s - 256, acc_s)
    is_edge = np.all((acc_s % 7) == 0, axis=0)
    # Compare with direct mod 7
    exact_edge = np.all(((v_arr @ h15.T) % 7) == 0, axis=1)
    assert np.array_equal(is_edge, exact_edge)
    return {
        "wt_le_3_tested": int(len(v_arr)),
        "wt_le_3_edges_found": int(np.sum(is_edge)),
        "t256_exact_match": True,
    }


def solve_active_set_lp_priv(
    blk_a: Dict[str, Any],
    blk_b: Dict[str, Any],
    sym_ab: bool,
    max_rounds: int = 6,
    max_active_rows: int = 900,
) -> Dict[str, Any]:
    """
    Factored active-set cutting-plane HiGHS LP over ALL 7^11 = 1,977,326,743 cosets
    for the symmetry-reduced edge-pair cone of H_{15,4}^{priv_glue}.
    Never materializes the 2.79M x n_vars matrix!
    """
    t0 = time.perf_counter()
    p0a, p1a = blk_a["phi0"], blk_a["phi1"]
    p0b, p1b = blk_b["phi0"], blk_b["phi1"]
    c0a, c1a = blk_a["c0_mat"], blk_a["c1_mat"]
    c0b, c1b = blk_b["c0_mat"], blk_b["c1_mat"]

    n0a = blk_a["n_pairs0"]  # 21
    n1a = blk_a["e1_count"]  # 47
    n0b = blk_b["n_pairs0"]  # 21
    n1b = blk_b["e1_count"]  # 47

    if sym_ab:
        # Symmetric A<->B: M0 (22x22 sym minus (0,0) -> 252 vars), M1 (47x47 sym -> 1128 vars), total 1380
        d0_pairs = [(r, c) for r in range(1 + n0a) for c in range(r, 1 + n0a) if not (r == 0 and c == 0)]
        d1_pairs = [(r, c) for r in range(n1a) for c in range(r, n1a)]
    else:
        # Distinct A, B: M0 ((22x22) minus (0,0) -> 483 vars), M1 (47x47 general -> 2209 vars), total 2692
        d0_pairs = [(r, c) for r in range(1 + n0a) for c in range(1 + n0b) if not (r == 0 and c == 0)]
        d1_pairs = [(r, c) for r in range(n1a) for c in range(n1b)]
    n_vars = len(d0_pairs) + len(d1_pairs)

    # Ratio filter across 16,807 x 16,807
    zp_a, zp_b = p0a < 1e-10, p0b < 1e-10
    ra = np.where(~zp_a, np.abs(p1a) / np.maximum(p0a, 1e-18), 1e18)
    rb = np.where(~zp_b, np.abs(p1b) / np.maximum(p0b, 1e-18), 1e18)
    max_ra = float(np.max(ra[~zp_a]))
    max_rb = float(np.max(rb[~zp_b]))
    thresh = (ALPHA1 / 2.0) - 1e-8
    cand_a = np.flatnonzero(zp_a | (ra * max_rb >= thresh))
    cand_b = np.flatnonzero(zp_b | (rb * max_ra >= thresh))
    ord_a = cand_a[np.argsort(-ra[cand_a])]
    ord_b = cand_b[np.argsort(-rb[cand_b])]
    rb_ord = rb[ord_b]

    w7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
    c_two_a1 = 2.0 / ALPHA1
    bs = 128

    # Pass 1: count all zero cosets + collect initial diverse seed of zero cosets
    n_zero = 0
    active_tri: List[Tuple[int, int, int]] = []
    for i0 in range(0, len(ord_a), bs):
        sa = ord_a[i0 : i0 + bs]
        max_r_sa = float(np.max(ra[sa]))
        vb = ord_b[zp_b[ord_b] | (rb_ord * max_r_sa >= thresh)]
        if len(vb) == 0:
            continue
        p0_blk = p0a[sa, None] * p0b[None, vb]
        p1_blk = p1a[sa, None] * p1b[None, vb]
        for x0 in range(7):
            psi_s = p0_blk + c_two_a1 * np.real(p1_blk * w7[x0])
            hits = np.argwhere(np.abs(psi_s) < 1e-8)
            n_zero += int(len(hits))
            if len(active_tri) < 350 and len(hits) > 0:
                step = max(1, len(hits) // 8)
                for ha, hb in hits[::step][:8]:
                    active_tri.append((int(sa[ha]), int(vb[hb]), x0))

    def eval_rows(triples: Sequence[Tuple[int, int, int]]) -> np.ndarray:
        ia = np.array([a for a, _, _ in triples], dtype=np.int64)
        ib = np.array([b for _, b, _ in triples], dtype=np.int64)
        ix0 = np.array([x0 for _, _, x0 in triples], dtype=np.int64)
        w0 = w7[ix0]
        mat = np.empty((len(triples), n_vars), dtype=float)
        col_idx = 0
        for r, c in d0_pairs:
            v = c0a[ia, r] * c0b[ib, c]
            if sym_ab and r != c:
                v = v + c0a[ia, c] * c0b[ib, r]
            mat[:, col_idx] = v
            col_idx += 1
        for r, c in d1_pairs:
            v = c_two_a1 * np.real(w0 * c1a[ia, r] * c1b[ib, c])
            if sym_ab and r != c:
                v = v + c_two_a1 * np.real(w0 * c1a[ia, c] * c1b[ib, r])
            mat[:, col_idx] = v
            col_idx += 1
        return mat

    dc_row = eval_rows([(0, 0, 0)])[0]
    c_obj = -dc_row
    active_set = set(active_tri)
    round_log: List[Dict[str, Any]] = []
    final_dc_gain = 0.0
    final_min_z = 0.0
    status = "UNINITIALIZED"

    for rnd in range(max_rounds):
        tri_list = sorted(active_set)
        a_mat = eval_rows(tri_list)
        res = linprog(
            c_obj,
            A_ub=-a_mat,
            b_ub=np.zeros(len(tri_list), dtype=float),
            bounds=[(-1.0, 1.0)] * n_vars,
            method="highs-ds",
            options={"presolve": False},
        )
        if not res.success:
            status = f"LP_FAIL({res.message})"
            break
        dc_gain = max(0.0, float(-res.fun))
        final_dc_gain = dc_gain
        if dc_gain <= 1e-7:
            final_min_z = 0.0
            status = "FARKAS_SATURATED_EXACT"
            round_log.append({"round": rnd, "rows": len(tri_list), "dc_gain": round(dc_gain, 8), "min_z": 0.0})
            break

        # Reconstruct M0 (22x22) and M1 (47x47) and scan ALL n_zero cosets in factored O(16807*n) time!
        d_opt = res.x
        m0 = np.zeros((1 + n0a, 1 + n0b), dtype=float)
        m1 = np.zeros((n1a, n1b), dtype=float)
        ci = 0
        for r, c in d0_pairs:
            m0[r, c] = d_opt[ci]
            if sym_ab and r != c:
                m0[c, r] = d_opt[ci]
            ci += 1
        for r, c in d1_pairs:
            m1[r, c] = d_opt[ci]
            if sym_ab and r != c:
                m1[c, r] = d_opt[ci]
            ci += 1

        q0 = c0a @ m0  # (16807, 22)
        q1 = c1a @ m1  # (16807, 47) complex

        # Prune slack non-binding rows when near cap, retaining all tight/near-tight constraints
        if len(tri_list) > max_active_rows - 280:
            slacks = a_mat @ d_opt
            keep_cap = max_active_rows - 280
            keep_idx = np.argsort(slacks)[:keep_cap]
            active_set = {tri_list[int(k)] for k in keep_idx}
        del a_mat
        gc.collect()

        min_z = 1e9
        worst_heap: List[Tuple[float, Tuple[int, int, int]]] = []
        for i0 in range(0, len(ord_a), bs):
            sa = ord_a[i0 : i0 + bs]
            max_r_sa = float(np.max(ra[sa]))
            vb = ord_b[zp_b[ord_b] | (rb_ord * max_r_sa >= thresh)]
            if len(vb) == 0:
                continue
            p0_blk = p0a[sa, None] * p0b[None, vb]
            p1_blk = p1a[sa, None] * p1b[None, vb]
            d0_blk = q0[sa] @ c0b[vb].T
            d1_blk = q1[sa] @ c1b[vb].T
            for x0 in range(7):
                psi_s = p0_blk + c_two_a1 * np.real(p1_blk * w7[x0])
                hits = np.argwhere(np.abs(psi_s) < 1e-8)
                if len(hits) == 0:
                    continue
                ha, hb = hits[:, 0], hits[:, 1]
                dvals = d0_blk[ha, hb] + c_two_a1 * np.real(w7[x0] * d1_blk[ha, hb])
                loc_min = float(np.min(dvals))
                if loc_min < min_z:
                    min_z = loc_min
                if loc_min < -1e-7:
                    neg_ord = np.argsort(dvals)[:15]
                    for ni in neg_ord:
                        if dvals[ni] < -1e-7:
                            worst_heap.append((float(dvals[ni]), (int(sa[ha[ni]]), int(vb[hb[ni]]), x0)))
        worst_heap.sort(key=lambda x: x[0])
        for _, tri in worst_heap[:250]:
            active_set.add(tri)
        final_min_z = min_z
        round_log.append({
            "round": rnd,
            "rows": len(tri_list),
            "dc_gain": round(dc_gain, 6),
            "min_z": round(min_z, 6),
            "added": min(250, len(worst_heap)),
        })
        if min_z >= -1e-7:
            status = f"STRICT_CONTRACTION_VERIFIED_ALL_Z (dc_gain={dc_gain:.6f})"
            break
        status = f"CUTTING_PLANE_ACTIVE (dc_gain={dc_gain:.4f}, min_z={min_z:.4f})"

    return {
        "name": f"priv_u{blk_a['g_coord']}_u{blk_b['g_coord']}",
        "sym_ab": sym_ab,
        "n_vars": n_vars,
        "zero_cosets_total": n_zero,
        "status": status,
        "final_dc_gain": round(final_dc_gain, 8),
        "final_min_z": round(final_min_z, 8),
        "rounds": round_log,
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Part 3: Verlinde Ver_5 & Ver_7 Fusion Matrices (`F208` / Target A)
# ---------------------------------------------------------------------------

def analyze_verlinde_fusion(p: int) -> Dict[str, Any]:
    """
    Construct exact SU(2)_{k} (k = p - 2) and even-spin SO(3)_k Verlinde fusion rings:
      - Ver_5 (k=3, integer spin subring PSU(2)_3 = {0, 2}, Golden ratio phi = 1.618034),
      - Ver_7 (k=5, integer spin subring PSU(2)_5 = {0, 2, 4}, eigenvalues 2*cos(pi*m/7)).
    Verify S-matrix diagonalization N_i = S Lambda_i S^{-1} and quantum dimensions.
    """
    level = p - 2
    n_simp = level + 1  # p - 1 simples: j = 0, 1, ..., p - 2
    s_mat = np.zeros((n_simp, n_simp), dtype=float)
    pref = math.sqrt(2.0 / float(p))
    for i in range(n_simp):
        for j in range(n_simp):
            s_mat[i, j] = pref * math.sin(math.pi * (i + 1) * (j + 1) / float(p))
    assert np.allclose(s_mat @ s_mat.T, np.eye(n_simp), atol=1e-12)

    # SU(2)_k fusion matrices N_i[a, b] via Verlinde formula and integer truncated Clebsch-Gordan!
    qdims = s_mat[0, :] / s_mat[0, 0]
    n_mats: List[np.ndarray] = []
    for i in range(n_simp):
        n_i = np.zeros((n_simp, n_simp), dtype=np.int64)
        for a in range(n_simp):
            for b in range(abs(i - a), min(i + a, 2 * level - i - a) + 1, 2):
                n_i[a, b] = 1
        # Verify exact Verlinde formula N_i = S diag(S_{i,:}/S_{0,:}) S^T!
        lam_i = s_mat[i, :] / s_mat[0, :]
        n_ver = s_mat @ np.diag(lam_i) @ s_mat.T
        assert np.allclose(n_i.astype(float), n_ver, atol=1e-10)
        n_mats.append(n_i)

    # Integer-spin SO(3) subring {0, 2, ...}:
    even_idx = list(range(0, n_simp, 2))
    so3_mats = [n_mats[i][np.ix_(even_idx, even_idx)] for i in even_idx]
    so3_qdims = [float(qdims[i]) for i in even_idx]
    # Eigenvalues of the generator fusion matrix N_2 (or N_1 in SU(2))
    gen_so3 = so3_mats[1] if len(so3_mats) > 1 else so3_mats[0]
    gen_evals = sorted([float(x) for x in np.linalg.eigvalsh(gen_so3.astype(float))], reverse=True)
    # Note: trace/Frobenius norm of fusion matrices vs total quantum dim D^2 = sum d_i^2
    d_sq_su2 = float(np.sum(qdims ** 2))
    d_sq_so3 = float(np.sum(np.array(so3_qdims) ** 2))
    return {
        "p": p,
        "level_k": level,
        "su2_rank": n_simp,
        "su2_qdims": [round(float(x), 8) for x in qdims],
        "su2_total_D_sq": round(d_sq_su2, 8),
        "so3_rank": len(even_idx),
        "so3_qdims": [round(float(x), 8) for x in so3_qdims],
        "so3_total_D_sq": round(d_sq_so3, 8),
        "so3_gen_evals": [round(x, 8) for x in gen_evals],
        "verlinde_S_diag_max_err": float(max(np.max(np.abs(n_mats[i] - s_mat @ np.diag(s_mat[i, :] / s_mat[0, :]) @ s_mat.T)) for i in range(n_simp))),
        "so3_N1_matrix": gen_so3.tolist(),
    }


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_privglue_exact_lp_and_verlinde.py — Cycle 27 Probe 1")

    target_ids = [88, 91, 101, 113, 161, 182, 208, 265, 273, 276, 326, 329]
    print("\n--- 1. OpenAI 2026 Math Corpus Digest (Cycle 27) ---")
    digest = extract_openai_corpus_digest(target_ids)
    for k, v in digest.items():
        print(f"  {k:5s}: {v['title']} ({len(v['manuscripts'])} PDFs)")

    print("\n--- 2. H_{15,4}^{priv_glue} Active-Set HiGHS LP & t256 Verification ---")
    blk_u1 = build_h82_priv_block(2)
    blk_u2 = build_h82_priv_block(3)
    t256_u1u1 = t256_verify_priv_glue(2, 2)
    t256_u1u2 = t256_verify_priv_glue(2, 3)
    print(f"  t256 wt<=3 check: u1_u1 edges={t256_u1u1['wt_le_3_edges_found']}, u1_u2 edges={t256_u1u2['wt_le_3_edges_found']}")

    lp_u1u1 = solve_active_set_lp_priv(blk_u1, blk_u1, sym_ab=True, max_rounds=6, max_active_rows=1200)
    print(
        f"  priv_u1_u1 (n_vars={lp_u1u1['n_vars']}, |Z|={lp_u1u1['zero_cosets_total']}): "
        f"status={lp_u1u1['status']}, dc_gain={lp_u1u1['final_dc_gain']}, "
        f"rounds={len(lp_u1u1['rounds'])} [{lp_u1u1['time_s']}s]"
    )
    lp_u1u2 = solve_active_set_lp_priv(blk_u1, blk_u2, sym_ab=False, max_rounds=3, max_active_rows=650)
    print(
        f"  priv_u1_u2 (n_vars={lp_u1u2['n_vars']}, |Z|={lp_u1u2['zero_cosets_total']}): "
        f"status={lp_u1u2['status']}, dc_gain={lp_u1u2['final_dc_gain']}, "
        f"rounds={len(lp_u1u2['rounds'])} [{lp_u1u2['time_s']}s]"
    )

    print("\n--- 3. Verlinde Ver_5 & Ver_7 Fusion Matrices (`F208`) ---")
    ver5 = analyze_verlinde_fusion(5)
    ver7 = analyze_verlinde_fusion(7)
    for nm, vr in (("Ver_5", ver5), ("Ver_7", ver7)):
        print(
            f"  {nm}: SU2 qdims={vr['su2_qdims']}, SO3 qdims={vr['so3_qdims']}, "
            f"SO3 D^2={vr['so3_total_D_sq']:.6f}, gen_evals={vr['so3_gen_evals']}"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_privglue_exact_lp_and_verlinde.py",
        "elapsed_s": round(elapsed, 3),
        "openai_corpus_digest": digest,
        "t256_priv_glue": {"priv_u1_u1": t256_u1u1, "priv_u1_u2": t256_u1u2},
        "priv_glue_lp": {"priv_u1_u1": lp_u1u1, "priv_u1_u2": lp_u1u2},
        "verlinde": {"Ver_5": ver5, "Ver_7": ver7},
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
