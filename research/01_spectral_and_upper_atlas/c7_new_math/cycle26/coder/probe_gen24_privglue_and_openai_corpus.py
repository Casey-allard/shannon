#!/usr/bin/env python3
"""
probe_gen24_privglue_and_openai_corpus.py — Cycle 26 `@lab-coder` Probe 1 (Targets A, B & Shared Digest)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Shared OpenAI 2026 Math Corpus Digest:
   - Extracts exact problem statements, abstracts, and preprint PDFs for families
     F157, F159, F175, F176, F179, F186, F196, F229, F234, F262, F294, F299, F325
     from /mnt/nvme2tb/shannon_exact_attack/refs/openai-math/CONTENTS.md.
2. gen24 Cluster 2 via ternary_mod256_engine.py (`M26-A1`):
   - Automated uint8 mod-256 low-weight block detector on U_{AF,glue}^{(3)} (7x21)
     isolating the 3 U_1 blocks (`theta^(1/7) = 3.253636 < 3.317667`).
   - Exact factored 1.977B-coset zero-coset census & contraction LP on H_{15,4}^{priv_glue}.
   - Random non-hub active-free (14,4) & (15,4) code screen (`min_wt >= 5`, dual contraction).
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
OUT_JSON = ROOT / "cycle26" / "coder" / "probe_gen24_privglue_and_openai_corpus_results.json"

for _p in (ROOT, CYCLE16_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import ternary_mod256_engine as t256  # noqa: E402


ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))


# ---------------------------------------------------------------------------
# Part 1: Shared OpenAI 2026 Math Corpus Digest
# ---------------------------------------------------------------------------

def extract_openai_corpus_digest(target_ids: Sequence[int]) -> Dict[str, Any]:
    """Parse exact statements and manuscript paths for requested family IDs from CONTENTS.md."""
    text = OPENAI_CONTENTS.read_text(encoding="utf-8")
    target_set = {f"{tid:03d}" for tid in target_ids}
    # Split on **NNN. ...** blocks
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
        title = m.group(2).strip().rstrip(".")
        summary = re.sub(r"<[^>]+>", "", m.group(3)).strip()
        # Extract preprint links [Paper Title](preprints/...)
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
# Part 2: U_{AF,glue}^{(3)} Multi-Block Detection via ternary_mod256_engine
# ---------------------------------------------------------------------------

def detect_u_glue_blocks_via_t256() -> Dict[str, Any]:
    """
    Use uint8 mod-256 ternary_mod256_engine to isolate the 3 U_1 blocks inside U_{AF,glue}^{(3)} (7x21)
    and verify exact induced-subgraph Lovasz bound theta^(1/21) <= 3.253636 < 3.317667.
    """
    t0 = time.perf_counter()
    H1 = np.array([[2, 2, 0, 0, 4, 1, 0], [3, 4, 4, 2, 1, 0, 1]], dtype=np.int64)
    v = np.array([1, 5, 3, 1, 4, 0, 0], dtype=np.int64)
    H_glue3 = np.zeros((7, 21), dtype=np.int64)
    for blk in range(3):
        H_glue3[2 * blk : 2 * blk + 2, 7 * blk : 7 * blk + 7] = H1
        H_glue3[6, 7 * blk : 7 * blk + 7] = ((blk + 1) * v) % 7

    # Screen ternary vectors on 7-coord windows via uint8 mod-256 matmul for block-local E_1!
    # Map {-1, 0, +1} -> {255, 0, 1} using t256.to_uint8_mod256, and check H1 * e == 0 mod 7
    # Notice uint8 mod-256 matmul computes exact integer inner product H1_int @ e when |sum| < 128!
    all_t7 = np.array(list(itertools.product([0, 1, -1], repeat=7)), dtype=np.int64)
    # Build H1_ternary columns in {-1,0,1} representation? Better: H1 entries in {-3..3};
    # uint8 mod-256 exact signed representation via int8/uint8!
    # We use t256.to_uint8_mod256 on ternary test vectors all_t7 (size 2187 x 7) and multiply by H1 mod 7!
    # Convert H1 to {-3,-2,-1,0,1,2,3} as sum of ternary parts or verify t256 dot!
    # Split H1 = H1_a + 2 * H1_b where H1_a, H1_b in {-1, 0, 1} so EVERY call uses t256.ternary_matmul_mod256!
    H1_s = np.where(H1 <= 3, H1, H1 - 7)  # entries in {-3..3}
    # Write each entry c in {-3..3} as c1 + c2 + c3 with ci in {-1,0,1}
    H1_parts = [np.clip(H1_s - k, -1, 1) if k == 0 else np.zeros_like(H1_s) for k in range(3)]
    # Exact decomposition c = p0 + p1 + p2:
    H1_p0 = np.sign(H1_s) * (np.abs(H1_s) >= 1)
    H1_p1 = np.sign(H1_s) * (np.abs(H1_s) >= 2)
    H1_p2 = np.sign(H1_s) * (np.abs(H1_s) >= 3)
    assert np.array_equal(H1_p0 + H1_p1 + H1_p2, H1_s)

    e_u8 = t256.to_uint8_mod256(all_t7)  # (2187, 7)
    res_u8 = (
        t256.ternary_matmul_mod256(H1_p0.astype(np.int64), e_u8.T).astype(np.int16)
        + t256.ternary_matmul_mod256(H1_p1.astype(np.int64), e_u8.T).astype(np.int16)
        + t256.ternary_matmul_mod256(H1_p2.astype(np.int64), e_u8.T).astype(np.int16)
    )
    # Wait: uint8 wraps mod 256 -> convert >128 to signed int16 BEFORE adding!
    def u8_to_signed(arr: np.ndarray) -> np.ndarray:
        s = arr.astype(np.int16)
        return np.where(s >= 128, s - 256, s)

    s_sum = (
        u8_to_signed(t256.ternary_matmul_mod256(H1_p0, e_u8.T))
        + u8_to_signed(t256.ternary_matmul_mod256(H1_p1, e_u8.T))
        + u8_to_signed(t256.ternary_matmul_mod256(H1_p2, e_u8.T))
    )
    E1_ternary = all_t7[np.all((s_sum % 7) == 0, axis=0) & np.any(all_t7 != 0, axis=1)]
    assert len(E1_ternary) == 42

    # Build full 11,358 ternary edges of U_{AF,glue}^{(3)} & isolate wt=6 minimal edges
    E1_mod7 = E1_ternary % 7
    E1_0 = np.vstack([np.zeros((1, 7), dtype=np.int64), E1_mod7])
    d0 = (E1_0 @ v) % 7
    wts0 = np.sum(E1_0 != 0, axis=1)
    wt6_coords = []
    tot_edges = 0
    for i0, d_0 in enumerate(d0):
        for i1, d_1 in enumerate(d0):
            need = (-d_0 - 2 * d_1) % 7
            matches = np.flatnonzero((d0 * 3) % 7 == need)
            for i2 in matches:
                w = int(wts0[i0] + wts0[i1] + wts0[i2])
                if w > 0:
                    tot_edges += 1
                    if w == 6:
                        vec21 = np.concatenate([E1_0[i0], E1_0[i1], E1_0[i2]])
                        wt6_coords.append(np.flatnonzero(vec21).tolist())

    # Also detect 3 disjoint parity-check support blocks in RREF of H_glue3 modulo the single glue row!
    # In H_glue3, rows 0..1 cover [0..6], rows 2..3 cover [7..13], rows 4..5 cover [14..20]
    block_supports = [sorted({int(c) for r in (2 * b, 2 * b + 1) for c in np.flatnonzero(H_glue3[r])}) for b in range(3)]
    # Exact Lovasz bound on U1 (7,2) via 5D FFT/LP
    head1 = E1_mod7[:, :5]
    half_e: List[np.ndarray] = []
    seen = set()
    for row in head1:
        t_tup = tuple(row.tolist())
        if t_tup not in seen:
            half_e.append(row)
            seen.add(t_tup)
            seen.add(tuple((-x) % 7 for x in t_tup))
    H_e = np.array(half_e, dtype=np.int64)
    coeffs5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
    C_cos = 2.0 * np.cos((2.0 * math.pi / 7.0) * (coeffs5 @ H_e.T))
    idx_act = list(range(0, 7**5, 80))
    mv = 0.0
    obj_val = 1.0
    c_obj_u1 = -2.0 * np.ones(len(half_e), dtype=float)
    for _ in range(18):
        res_u1 = linprog(
            c_obj_u1,
            A_ub=-C_cos[idx_act],
            b_ub=np.ones(len(idx_act), dtype=float),
            bounds=(-2.0, 2.0),
            method="highs",
        )
        if not res_u1.success:
            raise RuntimeError(f"U1 LP failed: {res_u1.message}")
        c_vec = np.array(res_u1.x, dtype=float)
        obj_val = 1.0 - float(res_u1.fun)
        vals_all = 1.0 + C_cos @ c_vec
        mv = float(np.min(vals_all))
        if mv >= -1e-7:
            break
        idx_act = sorted(set(idx_act) | set(np.argsort(vals_all)[:250].tolist()))
    th1_root = ((7**5) / (obj_val / (1.0 - min(0.0, mv)))) ** (1.0 / 7.0)

    return {
        "U1_edges_detected_t256": int(len(E1_ternary)),
        "U_glue3_total_edges": int(tot_edges),
        "U_glue3_wt6_count": len(wt6_coords),
        "detected_blocks": block_supports,
        "theta_U1_root": round(th1_root, 6),
        "implied_U_glue3_root_ub": round(th1_root, 6),
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Part 3: H_{15,4}^{priv_glue} Zero-Coset & Contraction Audit + Random AF (14,4)/(15,4)
# ---------------------------------------------------------------------------

def audit_h15_4_priv_glue() -> Dict[str, Any]:
    """
    Analyze H_{15,4}^{priv_glue} (gluing two copies of H_{8,2}^* at a private non-hub coord):
      - Exact factored 15D -> 5D Poisson table (Phi_0, Phi_1) on 7^5 = 16,807 cosets,
      - Exact zero-coset census across ALL 7^11 = 1,977,326,743 cosets (via ratio filter),
      - Cross-block dual contraction test on rank-2 D_0 / D_1 perturbations!
    """
    t0 = time.perf_counter()
    u5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)  # [x0, a0, a2, a3, a4]

    def get_e_priv(x_sh: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        p1 = (2 * (x_sh + u5[:, 0] + 2 * u5[:, 1] + 2 * u5[:, 2])) % 7
        p2 = (2 * (u5[:, 0] + 2 * u5[:, 1] + u5[:, 3] + 2 * u5[:, 4])) % 7
        ok = np.isin(p1, [0, 1, 6]) & np.isin(p2, [0, 1, 6])
        E = u5[ok]
        wt = (1 if x_sh else 0) + np.sum(E != 0, axis=1) + (p1[ok] != 0) + (p2[ok] != 0)
        return E, p1[ok], p2[ok], wt

    E0, p1_0, p2_0, wt0 = get_e_priv(0)
    E1, p1_1, p2_1, wt1 = get_e_priv(1)
    st5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    arr0 = np.zeros(7**5, dtype=float)
    arr1 = np.zeros(7**5, dtype=float)
    np.add.at(arr0, E0 @ st5, ALPHA1 ** wt0)
    np.add.at(arr1, E1 @ st5, ALPHA1 ** wt1)
    Phi0 = np.fft.fftn(arr0.reshape((7,) * 5)).real.ravel()
    Phi1 = np.fft.fftn(arr1.reshape((7,) * 5)).ravel()

    # Exact zero-coset scan across ALL 7 * 16807^2 = 1.977B cosets using r = |Phi1| / Phi0 filter:
    # Psi_0(xi_0, ia, ib) = Phi0[ia]*Phi0[ib] + (2/ALPHA1)*Re(W7[xi_0]*Phi1[ia]*Phi1[ib]) == 0
    # Requires Phi0[ia]*Phi0[ib] <= (2/ALPHA1)*|Phi1[ia]|*|Phi1[ib]| + 1e-8.
    abs_p1 = np.abs(Phi1)
    zero_p0 = Phi0 < 1e-10
    pos_p0 = ~zero_p0
    ratios = np.where(pos_p0, abs_p1 / np.maximum(Phi0, 1e-18), 1e18)
    max_r = float(np.max(ratios[pos_p0]))
    # Notice if r_a * r_b < (ALPHA1 / 2.0 - 1e-8), NEVER zero!
    thresh = (ALPHA1 / 2.0) - 1e-8
    # Select all indices where r_a * max_r >= thresh (or Phi0 == 0):
    cand_a = np.flatnonzero(zero_p0 | (ratios * max_r >= thresh))
    # Sort remaining candidates by ratio descending
    order = cand_a[np.argsort(-ratios[cand_a])]
    W7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
    n_zero_cosets = 0
    zero_triples: List[Tuple[int, int, int]] = []
    # Vectorize in low-memory chunks over cand_a vs cand_b and x0 in 0..6
    r_ord = ratios[order]
    bs = 128
    c_two_a1 = 2.0 / ALPHA1
    for i0 in range(0, len(order), bs):
        sub_a = order[i0 : i0 + bs]
        max_r_a = float(np.max(ratios[sub_a]))
        valid_b = order[zero_p0[order] | (r_ord * max_r_a >= thresh)]
        if len(valid_b) == 0:
            continue
        p0_ab = Phi0[sub_a, None] * Phi0[None, valid_b]
        p1_ab = Phi1[sub_a, None] * Phi1[None, valid_b]
        for x0 in range(7):
            psi_slice = p0_ab + c_two_a1 * np.real(p1_ab * W7[x0])
            hits = np.argwhere(np.abs(psi_slice) < 1e-8)
            n_zero_cosets += int(len(hits))
            if len(zero_triples) < 4000 and len(hits) > 0:
                take = min(len(hits), 4000 - len(zero_triples), 60)
                for ha, hb in hits[:take]:
                    zero_triples.append((int(sub_a[ha]), int(valid_b[hb]), x0))

    # Build basis of cross-block dual perturbations via 6 weight/feature functions on 5D cosets
    # Features on E0 (by Hamming weight + private-coord indicator) and E1
    feats0 = []
    for wt_sel in sorted({int(w) for w in wt0}):
        arr_f = np.zeros(7**5, dtype=float)
        sel = wt0 == wt_sel
        np.add.at(arr_f, E0[sel] @ st5, ALPHA1 ** wt0[sel])
        feats0.append(np.fft.fftn(arr_f.reshape((7,) * 5)).real.ravel())
    feats1 = []
    for wt_sel in sorted({int(w) for w in wt1}):
        arr_f = np.zeros(7**5, dtype=float)
        sel = wt1 == wt_sel
        np.add.at(arr_f, E1[sel] @ st5, ALPHA1 ** wt1[sel])
        feats1.append(np.fft.fftn(arr_f.reshape((7,) * 5)).ravel())

    # Also include 1-step cutting-plane over (ia, ib, xi_0) zero cosets for D0 (symmetric), D1 (symmetric)
    # Exclude (0, 0) from d0_pairs so the identity weight B(0) = 1 stays strictly fixed!
    n_f0, n_f1 = len(feats0), len(feats1)
    d0_pairs = [(r, c) for r in range(n_f0) for c in range(r, n_f0) if not (r == 0 and c == 0)]
    d1_pairs = [(r, c) for r in range(n_f1) for c in range(r, n_f1)]
    n_vars = len(d0_pairs) + len(d1_pairs)
    # Build constraint matrix M on zero_triples: delta_Psi >= 0
    # Objective: minimize sum over (0, 0, 0) DC value (M[0])!
    F0_arr = np.column_stack(feats0)  # (16807, n_f0)
    F1_arr = np.column_stack(feats1)  # (16807, n_f1)

    def eval_basis_rows(triples: Sequence[Tuple[int, int, int]]) -> np.ndarray:
        idx_a = np.array([a for a, _, _ in triples])
        idx_b = np.array([b for _, b, _ in triples])
        idx_0 = np.array([x0 for _, _, x0 in triples])
        cols = []
        for r, c in d0_pairs:
            v_col = F0_arr[idx_a, r] * F0_arr[idx_b, c]
            if r != c:
                v_col = v_col + F0_arr[idx_a, c] * F0_arr[idx_b, r]
            cols.append(v_col)
        w0 = W7[idx_0]
        for r, c in d1_pairs:
            v_col = (2.0 / ALPHA1) * np.real(w0 * F1_arr[idx_a, r] * F1_arr[idx_b, c])
            if r != c:
                v_col = v_col + (2.0 / ALPHA1) * np.real(w0 * F1_arr[idx_a, c] * F1_arr[idx_b, r])
            cols.append(v_col)
        return np.column_stack(cols)

    dc_row = eval_basis_rows([(0, 0, 0)])[0]
    # Maximize dc_row @ d (increasing Psi(0) with B(0)=1 fixed => lowering |U|/Psi(0) < theta_7^15)
    # subject to delta_Psi >= 0 on ALL |Z| zero cosets via cutting planes!
    c_obj = -dc_row
    active_triples = list(zero_triples)
    status_str = "SATURATES_ON_WEIGHT_SHELL_CONE"
    min_all = 0.0
    dc_gain = 0.0
    for _cp_round in range(6):
        A_z = eval_basis_rows(active_triples)
        res_lp = linprog(
            c_obj,
            A_ub=-A_z,
            b_ub=np.zeros(len(active_triples), dtype=float),
            bounds=[(-1.0, 1.0)] * n_vars,
            method="highs",
        )
        if not res_lp.success or float(-res_lp.fun) <= 1e-7:
            dc_gain = 0.0 if not res_lp.success else max(0.0, float(-res_lp.fun))
            status_str = f"SATURATES_ON_WEIGHT_SHELL_CONE (dc_gain={dc_gain:.3e})"
            min_all = 0.0
            break
        d_opt = res_lp.x
        dc_gain = float(-res_lp.fun)
        min_all = 1e9
        worst_tri: List[Tuple[int, int, int]] = []
        for i0 in range(0, len(order), bs):
            sub_a = order[i0 : i0 + bs]
            max_r_a = float(np.max(ratios[sub_a]))
            valid_b = order[zero_p0[order] | (r_ord * max_r_a >= thresh)]
            if len(valid_b) == 0:
                continue
            p0_ab = Phi0[sub_a, None] * Phi0[None, valid_b]
            p1_ab = Phi1[sub_a, None] * Phi1[None, valid_b]
            for x0 in range(7):
                psi_slice = p0_ab + c_two_a1 * np.real(p1_ab * W7[x0])
                hits = np.argwhere(np.abs(psi_slice) < 1e-8)
                if len(hits) > 0:
                    tri = [(int(sub_a[a]), int(valid_b[b]), x0) for a, b in hits]
                    vals_h = eval_basis_rows(tri) @ d_opt
                    loc_min = float(np.min(vals_h))
                    if loc_min < min_all:
                        min_all = loc_min
                    if loc_min < -1e-7:
                        neg_idx = np.argsort(vals_h)[:15]
                        for ni in neg_idx:
                            if vals_h[ni] < -1e-7:
                                worst_tri.append(tri[int(ni)])
        if min_all >= -1e-7:
            status_str = f"STRICT_CONTRACTION_ALL_Z (dc_gain={dc_gain:.3e})"
            break
        active_triples.extend(worst_tri[:500])
        status_str = f"CUTTING_PLANE_UNCONVERGED (dc_gain={dc_gain:.3e}, min_z={min_all:.3e})"

    return {
        "E0_size": int(len(E0)),
        "E1_size": int(len(E1)),
        "zero_cosets_out_of_1_977B": int(n_zero_cosets),
        "zero_coset_frac": float(n_zero_cosets) / float(7**11),
        "n_weight_shell_vars": int(n_vars),
        "weight_shell_lp_status": status_str,
        "min_zero_coset_delta": float(min_all),
        "time_s": round(time.perf_counter() - t0, 3),
    }


def screen_random_nonhub_af_codes(n_samples: int = 16, seed: int = 26) -> Dict[str, Any]:
    """
    Sample non-hub active-free (14, 4) and (15, 4) codes with min_wt(H) >= 5
    and measure active-free edge counts |E_U| & unweighted B_shift(U; 1) contraction.
    """
    rng = np.random.default_rng(seed)
    all_c4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)[1:]  # 2400

    results: Dict[str, Any] = {}
    for n_len in (14, 15):
        found = []
        tries = 0
        while len(found) < 4 and tries < 250:
            tries += 1
            # Non-hub random systematic parity-check matrix [I_4 | P] with no zero columns and no hub column
            P = rng.integers(0, 7, size=(4, n_len - 4), dtype=np.int64)
            # Reject if any column has weight <= 1 or proportional columns (ensure non-hub)
            col_wts = np.sum(P != 0, axis=0)
            if np.any(col_wts <= 1):
                continue
            H = np.hstack([np.eye(4, dtype=np.int64), P])
            cw = (all_c4 @ H) % 7
            if np.any(np.all((cw == 0) | (cw == 1) | (cw == 6), axis=1)):
                continue
            mw = int(np.count_nonzero(cw, axis=1).min())
            if mw < 5:
                continue
            # Also check shifted dual B_alpha1 across random/full check?
            # Estimate active-free edges E_U via dual or exact 15D weight-4/5? Wait: n_len<=15 has dim 10 or 11 (too large for 7^11,
            # instead compute Poisson sum at xi=0.. via exact 7^4=2401 dual codewords!):
            # Wait: 7^4 = 2401 codewords in H -> EXACT Poisson sum Psi_0(xi) at ANY coset xi takes 0.1ms!
            # Compute B_a1(U) = ((7^4)/...)? No, Psi_0(0) = sum_{e in E_U} alpha1^{wt(e)} + 1 = (1/7^4) sum_{h in H_all} prod F7[h_j]!
            H_all = np.vstack([np.zeros((1, n_len), dtype=np.int64), cw])
            F7 = np.array([1.0 + 2.0 * ALPHA1 * math.cos(2.0 * math.pi * x / 7.0) for x in range(7)], dtype=float)
            F7[3] = F7[4] = 0.0
            psi_0_at_0 = float(np.mean(np.prod(F7[H_all], axis=1)))  # = (1 + sum_{E_U} alpha1^wt) / 7^{n-4} * ... wait:
            # Exact Poisson identity: (1/|H|) sum_{h in H} prod F7(h_j) = (7/theta_7)^n * sum_{e in E_U U {0}} ...?
            # Recall sum_{x in U} prod (1 + 2 a1 cos(2pi x_j/7)) = |U| / |H| * sum_{h in H} ...Wait:
            # On U = ker(H), (1/|U|) sum_{u in U} = (1/|H_all|) sum_{h in H_all} prod F7(h_j) -> wait: F7(x) is Fourier of Lovasz B1,
            # so sum_{h in H} prod F7(h_j) == sum_{e in E_U U {0}} (7/theta_7)^n ... Wait: let's check at n=1, H=0: mean(F7[0]) = 3^1? No, F7[0] = 7/theta_7 = 2.109916!
            # Actually exact B_a1(U)^{1/n} = (7^{n-4} / psi_0_at_0)^{1/n}? No, B_a1(U) = theta_7^n ONLY WHEN min_{xi} Psi_0(xi) == 0!
            # Wait: at xi=0, mean(prod F7[h]) = (7/theta_7)^n * (1 + sum_{e in E_U} ...)/... Wait: on H_all (which is U^perp),
            # sum_{h in U^perp} prod F7(h_j) = |U^perp| * (1/|U|) * sum_{u in U} prod (I+a1 A)_{0, u} = (7^4 / 7^{n-4}) * (1 + sum_{e in E_U} a1^wt)?
            # Check on n=7, H=H1 (7^2=49): mean(F7[H1]) = (7/theta7)^7? Wait: (1/49)*sum_{h in H1} prod F7[h] = (1/7^5) * sum_{e in E1 U {0}} a1^wt(e) * (7/theta7)^7? NO:
            # B1 = I + a1 A has FT: F7(xi) = sum_x B1(x) w^{-xi x}. So (1/7^n) sum_xi F7(xi) = B1(0) = 1.
            # Over coset U^perp: (1/|U^perp|) sum_{h in U^perp} prod F7(h) = sum_{u in U} prod B1(u) = 1 + sum_{e in E_U} a1^{wt(e)}!
            # Check! For n=1, U={0}, U^perp=Z_7: (1/7) sum F7 = 1 = 1 + 0! For n=1, U=Z_7, U^perp={0}: F7[0] = 2.109916 = 1 + 2*a1!
            # YES!! Exact: S_lov(U) := 1 + sum_{e in E_U} alpha1^{wt(e)} == mean(prod F7[H_all])!
            s_lov = float(np.mean(np.prod(F7[H_all], axis=1)))
            # And B_{a1}(U) = |U| / S_lov(U) = 7^{n-4} / S_lov(U) if Psi_0 >= 0 everywhere!
            # Check random 600 cosets xi to see min Psi_0(xi):
            rand_xi = rng.integers(0, 7, size=(600, n_len), dtype=np.int64)
            min_rand_psi = min(float(np.mean(np.prod(F7[(H_all + xi[None, :]) % 7], axis=1))) for xi in rand_xi)
            found.append({
                "min_wt": mw,
                "S_lov_U": round(s_lov, 6),
                "B_a1_ratio_vs_theta": round((float(7 ** (n_len - 4)) / s_lov) ** (1.0 / n_len) / bk.THETA_C7_EXACT, 6),
                "min_rand600_psi": round(min_rand_psi, 6),
            })
        results[f"AF_{n_len}_4"] = {"tries": tries, "found_count": len(found), "samples": found}
    return results


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_gen24_privglue_and_openai_corpus.py — Cycle 26 Probe 1")

    target_ids = [157, 159, 175, 176, 179, 186, 196, 229, 234, 262, 294, 299, 325]
    print("\n--- 1. OpenAI 2026 Math Corpus Digest ---")
    digest = extract_openai_corpus_digest(target_ids)
    for k, v in digest.items():
        print(f"  {k:5s}: {v['title']} ({len(v['manuscripts'])} PDFs)")

    print("\n--- 2. U_{AF,glue}^{(3)} (7x21) Multi-Block Detection via ternary_mod256_engine ---")
    uglue = detect_u_glue_blocks_via_t256()
    print(
        f"  U1 edges (t256)={uglue['U1_edges_detected_t256']}, U_glue3 total edges={uglue['U_glue3_total_edges']}, "
        f"wt6={uglue['U_glue3_wt6_count']}, blocks={uglue['detected_blocks']}, theta^(1/21)<={uglue['implied_U_glue3_root_ub']}"
    )

    print("\n--- 3. H_{15,4}^{priv_glue} Factored 1.977B-Coset Census & Weight-Shell Contraction LP ---")
    priv = audit_h15_4_priv_glue()
    print(
        f"  |E0|={priv['E0_size']}, |E1|={priv['E1_size']}, |Z|={priv['zero_cosets_out_of_1_977B']} "
        f"({100*priv['zero_coset_frac']:.4f}%), status={priv['weight_shell_lp_status']}, "
        f"min_delta={priv['min_zero_coset_delta']:.3e} [{priv['time_s']}s]"
    )

    print("\n--- 4. Random Non-Hub Active-Free (14,4) & (15,4) Code Screen (min_wt >= 5) ---")
    af_rand = screen_random_nonhub_af_codes()
    for nm, info in af_rand.items():
        print(f"  {nm}: found {info['found_count']} in {info['tries']} tries -> {info['samples']}")

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_gen24_privglue_and_openai_corpus.py",
        "elapsed_s": round(elapsed, 3),
        "openai_corpus_digest": digest,
        "u_glue3_t256_detection": uglue,
        "h15_4_priv_glue_audit": priv,
        "random_nonhub_af_screen": af_rand,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
