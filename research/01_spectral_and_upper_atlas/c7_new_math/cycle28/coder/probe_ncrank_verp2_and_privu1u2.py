#!/usr/bin/env python3
"""
probe_ncrank_verp2_and_privu1u2.py — Cycle 28 `@lab-coder` Probe 1 (STRICT < 45s, target < 30s)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`):
1. OpenAI 2026 Math Corpus Digest for Cycle 28 families:
   F116, F126, F169, F172, F272, F276, F298, F300, F326.
2. Fast `F116` Noncommutative Rank (`ncrank`, d=1,2,3 matrix-pencil blowups over F_101)
   & Non-Semisimple F_p[eps]/(eps^2) / Ver_4 (Ising fusion) fitting baselines on
   C5, C7, C7_compl, C5_sq, Haemers27.
3. Time-capped (<= 13.0s) active-set FISTA+NNLS + `ternary_mod256_engine.py` verification
   on `priv_u1_u2` (`2,692` vars, `2,764,338` zeros) to support `M28-A2`.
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
from scipy.optimize import nnls

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE27_ALGEBRA = ROOT / "cycle27" / "algebra"
OPENAI_CONTENTS = Path("/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/CONTENTS.md")
OUT_JSON = ROOT / "cycle28" / "coder" / "probe_ncrank_verp2_and_privu1u2_results.json"

for _p in (ROOT, CYCLE16_CODER, CYCLE27_ALGEBRA):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import ternary_mod256_engine as t256  # noqa: E402

ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
H82 = np.array([[1, 2, 1, 2, 0, 0, 3, 0], [1, 2, 0, 0, 1, 2, 0, 3]], dtype=np.int64)


# ---------------------------------------------------------------------------
# Part 1: OpenAI 2026 Math Corpus Digest (Cycle 28)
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
# Part 2: F116 Matrix-Pencil ncrank & Non-Semisimple Dual-Number / Ver_4 Baselines
# ---------------------------------------------------------------------------

def gf_rank(mat: np.ndarray, p: int = 101) -> int:
    """Exact Gaussian elimination rank over prime field F_p."""
    a = (mat % p).copy()
    rows, cols = a.shape
    rk = 0
    for c in range(cols):
        piv = -1
        for r in range(rk, rows):
            if a[r, c] != 0:
                piv = r
                break
        if piv < 0:
            continue
        a[[rk, piv]] = a[[piv, rk]]
        inv = pow(int(a[rk, c]), p - 2, p)
        a[rk] = (a[rk] * inv) % p
        # Vectorized elimination on all other rows
        nz = np.flatnonzero(a[:, c])
        nz = nz[nz != rk]
        if len(nz):
            factors = a[nz, c : c + 1]
            a[nz] = (a[nz] - factors * a[rk : rk + 1]) % p
        rk += 1
    return rk


def f116_and_ver4_baselines(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Test `F116` blown-up matrix-pencil ranks (d=1,2,3 over F_101) and non-semisimple
    dual-number F_p[eps]/(eps^2) + Ver_4 (Ising SU(2)_2) fusion ring eigenvalues.
    """
    # Exact Ver_4 = SU(2)_2 fusion matrices: simples {1, sigma, psi}, N_sigma^2 = 1 + psi, d_FP = [1, sqrt(2), 1]
    n_ver4_sigma = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=float)
    n_ver4_psi = np.array([[0, 0, 1], [0, 1, 0], [1, 0, 0]], dtype=float)
    ver4_evals = sorted([float(x) for x in np.linalg.eigvalsh(n_ver4_sigma)], reverse=True)

    rng = np.random.default_rng(2801)
    p_mod = 101
    out: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "Haemers27"):
        A = graphs[nm]
        n = int(A.shape[0])
        edges = list(zip(*np.nonzero(np.triu(A, 1))))

        # 1) Generic noncommutative rank (max rank of I_n \otimes I_d + sum_{(u,v) in E} E_{uv} \otimes X_{uv})
        #    and low-rank Haemers fitting search (random + rank-1/symmetric edge blocks over F_101)
        d_stats: Dict[str, Any] = {}
        for d in (1, 2, 3):
            max_rk = 0
            min_rk = n * d
            for trial in range(10):
                M = np.kron(np.eye(n, dtype=np.int64), np.eye(d, dtype=np.int64))
                for u, v in edges:
                    if trial < 4:
                        # Generic full-rank random matrix substitution (for upper/generic ncrank)
                        x_uv = rng.integers(0, p_mod, size=(d, d), dtype=np.int64)
                        x_vu = rng.integers(0, p_mod, size=(d, d), dtype=np.int64)
                    else:
                        # Low-rank symmetric/antisymmetric substitution trying to minimize normalized rank
                        a_v = rng.integers(0, p_mod, size=(d, 1), dtype=np.int64)
                        b_v = rng.integers(0, p_mod, size=(1, d), dtype=np.int64)
                        x_uv = (a_v @ b_v) % p_mod
                        x_vu = (b_v.T @ a_v.T) % p_mod
                    M[d * u : d * u + d, d * v : d * v + d] = x_uv
                    M[d * v : d * v + d, d * u : d * u + d] = x_vu
                rk = gf_rank(M, p_mod)
                max_rk = max(max_rk, rk)
                min_rk = min(min_rk, rk)
            d_stats[f"d_{d}"] = {
                "generic_ncrank_per_d": round(max_rk / float(d), 6),
                "sampled_min_rk_per_d": round(min_rk / float(d), 6),
            }

        # 2) Non-semisimple dual-number F_p[eps]/(eps^2) fitting baseline:
        #    M = M_0 + eps * M_1 is represented by block matrix [[M_0, M_1], [0, M_0]] (size 2n x 2n)
        #    where diag(M_0) = I (unit in F_p[eps]/(eps^2)) and M_0, M_1 vanish on non-edges!
        min_eps_rk2 = 2 * n
        for _ in range(12):
            m0 = np.eye(n, dtype=np.int64)
            m1 = np.zeros((n, n), dtype=np.int64)
            for u, v in edges:
                val0 = int(rng.integers(0, p_mod))
                val1 = int(rng.integers(0, p_mod))
                m0[u, v] = m0[v, u] = val0
                m1[u, v] = m1[v, u] = val1
            blk = np.block([[m0, m1], [np.zeros((n, n), dtype=np.int64), m0]])
            rk_b = gf_rank(blk, p_mod)
            min_eps_rk2 = min(min_eps_rk2, rk_b)

        # 3) Explicit regular clique-cover d-blown-up fitting matrix M = B B^T (M_uu = I_d, M_uv = 0 on non-edges)
        clq_d, clq_r, clq_rk = None, None, None
        if nm in ("C5", "C7"):
            clqs = [(i, (i + 1) % n) for i in range(n)]
            clq_d, clq_r = 2, len(clqs)
        elif nm == "C7_compl":
            clqs = [(i, (i + 2) % 7, (i + 4) % 7) for i in range(7)]
            clq_d, clq_r = 3, len(clqs)
        elif nm == "C5_sq":
            clqs = [((i % 5) * 5 + (j % 5), ((i + 1) % 5) * 5 + (j % 5), (i % 5) * 5 + ((j + 1) % 5), ((i + 1) % 5) * 5 + ((j + 1) % 5)) for i in range(5) for j in range(5)]
            clq_d, clq_r = 4, len(clqs)
        if clq_d is not None:
            B_mat = np.zeros((n * clq_d, clq_r), dtype=np.int64)
            v_slot = [0] * n
            for c_idx, c_tup in enumerate(clqs):
                for v in c_tup:
                    B_mat[v * clq_d + v_slot[v], c_idx] = 1
                    v_slot[v] += 1
            M_clq = (B_mat @ B_mat.T) % p_mod
            # Verify M_uu == I_d and M_uv == 0 on all non-edges of G
            for u in range(n):
                assert np.array_equal(M_clq[u * clq_d : (u + 1) * clq_d, u * clq_d : (u + 1) * clq_d], np.eye(clq_d, dtype=np.int64))
                for v in range(u + 1, n):
                    if A[u, v] == 0:
                        assert np.all(M_clq[u * clq_d : (u + 1) * clq_d, v * clq_d : (v + 1) * clq_d] == 0)
            clq_rk = round(gf_rank(M_clq, p_mod) / float(clq_d), 6)

        out[nm] = {
            "n": n,
            "num_edges": len(edges),
            "blown_up_pencil_ranks": d_stats,
            "dual_number_Fp_eps2_min_rk_half": round(min_eps_rk2 / 2.0, 4),
            "explicit_clique_blowup_d": clq_d,
            "explicit_clique_blowup_rk_per_d": clq_rk,
        }

    return {
        "ver4_ising": {
            "N_sigma_matrix": n_ver4_sigma.astype(int).tolist(),
            "N_psi_matrix": n_ver4_psi.astype(int).tolist(),
            "sigma_evals": [round(x, 8) for x in ver4_evals],
            "qdims": [1.0, round(math.sqrt(2.0), 8), 1.0],
        },
        "graph_pencils": out,
    }


# ---------------------------------------------------------------------------
# Part 3: Time-Capped (<= 13.0s) Active-Set FISTA+NNLS & t256 on priv_u1_u2
# ---------------------------------------------------------------------------

def build_h82_priv_block(g_coord: int) -> Dict[str, Any]:
    """Build exact 5D edge lists and 16,807-coset DFT tables for H_{8,2}^* glued at g_coord."""
    u5 = np.array(list(itertools.product([0, 1, 6], repeat=5)), dtype=np.int64)
    info_cols = [c for c in range(6) if c != g_coord]
    h_p_inv = np.diag([pow(int(H82[0, 6]), 5, 7), pow(int(H82[1, 7]), 5, 7)])

    def get_e(x_g: int) -> Tuple[np.ndarray, np.ndarray]:
        rhs = (-x_g * H82[:, g_coord][None, :] - u5 @ H82[:, info_cols].T) % 7
        p = (rhs @ h_p_inv.T) % 7
        ok = np.all((p == 0) | (p == 1) | (p == 6), axis=1)
        e_vec = u5[ok]
        wt = (1 if x_g else 0) + np.sum(e_vec != 0, axis=1) + np.sum(p[ok] != 0, axis=1)
        return e_vec, wt

    e0, wt0 = get_e(0)
    e1, wt1 = get_e(1)
    pairs0: List[np.ndarray] = []
    pairs0_wt: List[int] = []
    seen = {tuple([0] * 5)}
    for vec, w in zip(e0, wt0):
        t = tuple(int(x) for x in vec)
        if t in seen:
            continue
        seen.add(t)
        seen.add(tuple((-int(x)) % 7 for x in vec))
        pairs0.append(vec)
        pairs0_wt.append(int(w))
    pairs0_arr = np.array(pairs0, dtype=np.int64)

    coeffs5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
    c0_mat = np.column_stack([
        np.ones(7**5, dtype=float),
        2.0 * np.cos((2.0 * math.pi / 7.0) * (coeffs5 @ pairs0_arr.T)),
    ])
    c1_mat = np.exp((-2.0j * math.pi / 7.0) * (coeffs5 @ e1.T))

    w0_base = np.array([1.0] + [ALPHA1 ** w for w in pairs0_wt], dtype=float)
    w1_base = ALPHA1 ** wt1.astype(float)
    return {
        "g_coord": g_coord,
        "n_pairs0": len(pairs0),
        "e1_count": len(e1),
        "c0": c0_mat,
        "c1": c1_mat,
        "phi0": c0_mat @ w0_base,
        "phi1": c1_mat @ w1_base,
    }


def t256_check_u1u2() -> Dict[str, Any]:
    """Verify ternary_mod256_engine exact wt<=3 edge count on priv_u1_u2 (g_a=2, g_b=3)."""
    h15 = np.zeros((4, 15), dtype=np.int64)
    r_a = [c for c in range(8) if c != 2]
    r_b = [c for c in range(8) if c != 3]
    h15[:2, 0] = H82[:, 2]
    h15[:2, 1:8] = H82[:, r_a]
    h15[2:, 0] = H82[:, 3]
    h15[2:, 8:] = H82[:, r_b]
    h15_s = np.where(h15 > 3, h15 - 7, h15)

    vecs = []
    for wt in (1, 2, 3):
        for cols in itertools.combinations(range(15), wt):
            for signs in itertools.product((-1, 1), repeat=wt):
                v = np.zeros(15, dtype=np.int64)
                for c, s in zip(cols, signs):
                    v[c] = s
                vecs.append(v)
    v_arr = np.array(vecs, dtype=np.int64)

    layers = []
    rem = h15_s.copy()
    for _ in range(3):
        lay = np.sign(rem)
        layers.append(lay)
        rem = rem - lay
    v_u8 = t256.to_uint8_mod256(v_arr)
    acc = np.zeros((4, len(v_arr)), dtype=np.uint8)
    for lay in layers:
        acc = (acc + t256.ternary_matmul_mod256(lay, v_u8.T)) & 0xFF
    acc_s = acc.astype(np.int64)
    acc_s = np.where(acc_s >= 128, acc_s - 256, acc_s)
    is_e = np.all((acc_s % 7) == 0, axis=0)
    assert np.array_equal(is_e, np.all(((v_arr @ h15.T) % 7) == 0, axis=1))
    return {"wt_le_3_tested": len(v_arr), "wt_le_3_edges": int(np.sum(is_e)), "t256_exact": True}


def timecapped_fista_nnls_u1u2(time_budget_s: float = 12.5) -> Dict[str, Any]:
    """
    Time-capped (<= 12.5s) active-set FISTA + NNLS residual contraction probe on
    priv_u1_u2 (2,692 vars, 2,764,338 zero cosets).
    """
    t0 = time.perf_counter()
    blk_a = build_h82_priv_block(2)
    blk_b = build_h82_priv_block(3)
    p0a, p1a = blk_a["phi0"], blk_a["phi1"]
    p0b, p1b = blk_b["phi0"], blk_b["phi1"]
    c0a, c1a = blk_a["c0"], blk_a["c1"]
    c0b, c1b = blk_b["c0"], blk_b["c1"]

    # Ratio-filtered exact zero coset enumeration (2,764,338 zeros)
    zp_a, zp_b = p0a < 1e-10, p0b < 1e-10
    ra = np.where(~zp_a, np.abs(p1a) / np.maximum(p0a, 1e-18), 1e18)
    rb = np.where(~zp_b, np.abs(p1b) / np.maximum(p0b, 1e-18), 1e18)
    thresh = (ALPHA1 / 2.0) - 1e-8
    ord_a = np.flatnonzero(zp_a | (ra * float(np.max(rb[~zp_b])) >= thresh))
    ord_b = np.flatnonzero(zp_b | (rb * float(np.max(ra[~zp_a])) >= thresh))
    ord_b = ord_b[np.argsort(-rb[ord_b])]
    rb_ord = rb[ord_b]
    w7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
    c_two_a1 = 2.0 / ALPHA1

    za_l, zb_l, zx_l = [], [], []
    for i0 in range(0, len(ord_a), 160):
        sa = ord_a[i0 : i0 + 160]
        vb = ord_b[zp_b[ord_b] | (rb_ord * float(np.max(ra[sa])) >= thresh)]
        if len(vb) == 0:
            continue
        p0_blk = p0a[sa, None] * p0b[None, vb]
        p1_blk = p1a[sa, None] * p1b[None, vb]
        for x0 in range(7):
            hits = np.argwhere(np.abs(p0_blk + c_two_a1 * np.real(p1_blk * w7[x0])) < 1e-8)
            if len(hits):
                za_l.append(sa[hits[:, 0]])
                zb_l.append(vb[hits[:, 1]])
                zx_l.append(np.full(len(hits), x0, dtype=np.int64))
    za = np.concatenate(za_l)
    zb = np.concatenate(zb_l)
    zx = np.concatenate(zx_l)
    n_zero = len(za)

    m0, n1 = 1 + blk_a["n_pairs0"], blk_a["e1_count"]  # 22, 47
    d0p = [(r, c) for r in range(m0) for c in range(m0) if not (r == 0 and c == 0)]
    d1p = [(r, c) for r in range(n1) for c in range(n1)]
    r0 = np.array([p[0] for p in d0p], dtype=np.int64)
    c0 = np.array([p[1] for p in d0p], dtype=np.int64)
    r1 = np.array([p[0] for p in d1p], dtype=np.int64)
    c1 = np.array([p[1] for p in d1p], dtype=np.int64)

    def eval_fn(ia: np.ndarray, ib: np.ndarray, ix: np.ndarray) -> np.ndarray:
        p0_rows = c0a[ia][:, r0] * c0b[ib][:, c0]
        p1_rows = c_two_a1 * np.real(w7[ix, None] * c1a[ia][:, r1] * c1b[ib][:, c1])
        return np.hstack([p0_rows, p1_rows])

    dc = eval_fn(np.array([0]), np.array([0]), np.array([0]))[0]
    dc_norm = float(np.linalg.norm(dc))

    rng = np.random.default_rng(28)
    perm = rng.permutation(n_zero)
    za_p, zb_p, zx_p = za[perm], zb[perm], zx[perm]
    act_idx = np.arange(min(len(dc), n_zero))
    a_act = eval_fn(za_p[act_idx], zb_p[act_idx], zx_p[act_idx])
    rn = np.maximum(np.linalg.norm(a_act, axis=1), 1e-12)
    an = a_act / rn[:, None]
    y = np.zeros(len(act_idx))

    chunk = 80000
    n_chunks = (n_zero + chunk - 1) // chunk
    cursor = 0
    rounds_done = 0
    min_v_last = 0.0
    rnorm_cur = dc_norm

    for _rnd in range(12):
        if time.perf_counter() - t0 > time_budget_s:
            break
        v_pow = np.ones(an.shape[1]) / math.sqrt(an.shape[1])
        for _ in range(7):
            v_pow = an.T @ (an @ v_pow)
            nv = float(np.linalg.norm(v_pow))
            if nv > 0:
                v_pow /= nv
        lip = float(np.linalg.norm(an @ v_pow) ** 2) * 1.05
        z_f = y.copy()
        t_f = 1.0
        for _ in range(140):
            grad = an @ (dc + an.T @ z_f)
            y_new = np.maximum(0.0, z_f - grad / lip)
            if float(np.dot(z_f - y_new, y_new - y)) > 0.0:
                t_f = 1.0
                z_f = y_new.copy()
            else:
                t_new = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t_f * t_f))
                z_f = y_new + ((t_f - 1.0) / t_new) * (y_new - y)
                t_f = t_new
            y = y_new

        d_cur = dc + an.T @ y
        rnorm_cur = float(np.linalg.norm(d_cur))
        rounds_done += 1
        if time.perf_counter() - t0 > time_budget_s:
            break

        # Scan full zero-coset pool for worst negative violations
        d0_m = np.zeros((m0, m0))
        d0_m[r0, c0] = d_cur[: len(d0p)]
        d1_m = np.zeros((n1, n1))
        d1_m[r1, c1] = d_cur[len(d0p) :]
        t0_m = c0a @ d0_m
        t1_m = c1a @ d1_m
        w_idx, w_val = [], []
        min_v = 1e18
        for _ in range(n_chunks):
            k0 = cursor * chunk
            cursor = (cursor + 1) % n_chunks
            sl = slice(k0, min(k0 + chunk, n_zero))
            vals = np.sum(t0_m[za_p[sl]] * c0b[zb_p[sl]], axis=1) + c_two_a1 * np.real(
                w7[zx_p[sl]] * np.sum(t1_m[za_p[sl]] * c1b[zb_p[sl]], axis=1)
            )
            mv = float(vals.min())
            if mv < min_v:
                min_v = mv
            neg = np.flatnonzero(vals < -1e-7 * max(rnorm_cur, 1e-12))
            if len(neg):
                take_k = min(600, len(neg))
                sub = neg[np.argpartition(vals[neg], take_k - 1)[:take_k]] if len(neg) > take_k else neg
                w_idx.append(k0 + sub)
                w_val.append(vals[sub])
                if min_v < -0.35 * max(rnorm_cur, 1e-12):
                    break
        min_v_last = min_v
        if not w_idx:
            break
        all_vi = np.concatenate(w_idx)
        all_vv = np.concatenate(w_val)
        take = min(600, len(all_vi))
        pick = all_vi[np.argpartition(all_vv, take - 1)[:take]]
        sup = np.flatnonzero(y > 1e-12)
        act_idx = np.concatenate([act_idx[sup], pick])
        a_act = np.vstack([a_act[sup], eval_fn(za_p[pick], zb_p[pick], zx_p[pick])])
        rn = np.maximum(np.linalg.norm(a_act, axis=1), 1e-12)
        an = a_act / rn[:, None]
        y = np.concatenate([y[sup], np.zeros(len(pick))])

    # Final exact NNLS polish on current active support (if time allows)
    if time.perf_counter() - t0 < time_budget_s + 1.5:
        sup = np.flatnonzero(y > 1e-12)
        if len(sup) > 0:
            y_n, rnorm_n = nnls(-an[sup].T, dc)
            rnorm_cur = float(rnorm_n)
            support_sz = int(np.sum(y_n > 1e-12))
        else:
            support_sz = 0
    else:
        support_sz = int(np.sum(y > 1e-12))

    return {
        "n_vars": len(dc),
        "zero_cosets": n_zero,
        "rounds_completed": rounds_done,
        "dc_norm": round(dc_norm, 6),
        "residual_norm": round(rnorm_cur, 6),
        "rel_residual": round(rnorm_cur / dc_norm, 6),
        "support_size": support_sz,
        "min_violation": round(min_v_last, 6),
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_ncrank_verp2_and_privu1u2.py — Cycle 28 Probe 1")

    target_ids = [116, 126, 169, 172, 272, 276, 298, 300, 326]
    print("\n--- 1. OpenAI 2026 Math Corpus Digest (Cycle 28) ---")
    digest = extract_openai_corpus_digest(target_ids)
    for k, v in digest.items():
        print(f"  {k:5s}: {v['title']} ({len(v['manuscripts'])} PDFs)")

    print("\n--- 2. F116 Matrix-Pencil ncrank & Dual-Number / Ver_4 Baselines ---")
    graphs = bk.build_standard_graphs()
    f116_res = f116_and_ver4_baselines(graphs)
    print(f"  Ver_4 Ising qdims={f116_res['ver4_ising']['qdims']}, sigma_evals={f116_res['ver4_ising']['sigma_evals']}")
    for nm, info in f116_res["graph_pencils"].items():
        p_d = info["blown_up_pencil_ranks"]
        print(
            f"  {nm:9s}: d1_min={p_d['d_1']['sampled_min_rk_per_d']:.3f}, "
            f"d2_min={p_d['d_2']['sampled_min_rk_per_d']:.3f}, "
            f"d3_min={p_d['d_3']['sampled_min_rk_per_d']:.3f}, "
            f"eps2_half={info['dual_number_Fp_eps2_min_rk_half']:.3f}, "
            f"clq_blow_rk/d={info['explicit_clique_blowup_rk_per_d']}"
        )

    print("\n--- 3. Time-Capped FISTA+NNLS & t256 on priv_u1_u2 (2,692 vars) ---")
    t256_res = t256_check_u1u2()
    u1u2_res = timecapped_fista_nnls_u1u2(time_budget_s=12.5)
    print(f"  t256 wt<=3 check: edges={t256_res['wt_le_3_edges']}/{t256_res['wt_le_3_tested']}")
    print(
        f"  priv_u1_u2 (|Z|={u1u2_res['zero_cosets']}, rounds={u1u2_res['rounds_completed']}, "
        f"sup={u1u2_res['support_size']}): dc_norm={u1u2_res['dc_norm']} -> res={u1u2_res['residual_norm']} "
        f"(rel={u1u2_res['rel_residual']}), min_v={u1u2_res['min_violation']} [{u1u2_res['time_s']}s]"
    )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_ncrank_verp2_and_privu1u2.py",
        "elapsed_s": round(elapsed, 3),
        "openai_corpus_digest": digest,
        "f116_and_ver4": f116_res,
        "t256_priv_u1_u2": t256_res,
        "priv_u1_u2_fista_nnls": u1u2_res,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
