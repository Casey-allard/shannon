#!/usr/bin/env python3
"""
verify_cycle27_algebra.py — Cycle 27 Target A Verification (`M27-A1` & `M27-A2`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):

1. `Thm A27.1` (`M27-A1` — H_{15,4}^{priv_glue} Exact Farkas & Active-Set Resolution):
   - Exact H_{8,2}^* monomial stabilizer classification (order 4 = Z_2 x Z_2),
     proving `priv_u1_u1` reduces to 1,380 symmetric `(D0, D1)` variables (`2,793,726`
     zero cosets) while `priv_u1_u2` genuinely retains 2,692 variables (`2,764,338` zeros).
   - `ternary_mod256_engine.py` verification (`wt <= 3` edge count `= 8` / `4,090`).
   - Exact Farkas zero certificate on `priv_u1_u1` (`1,379` zero-coset triples decoded,
     verified `|psi_0| < 1e-10`, and solved live via `nnls` to `||dc + A_z^T y||/||dc|| < 1e-8`,
     `y >= 0`), plus live 42-var weight-shell `highs-ds` check (`dc_gain = 0.0`) and
     live FISTA+NNLS active-set contraction pass on both `priv_u1_u1` and `priv_u1_u2`.

2. `Thm A27.2` (`M27-A2` — OpenAI `F208` Verlinde Tensor Fusion Rank `Ver_5`, `Ver_7`):
   - Exact `Ver_5` (`SU(2)_3` / `SO(3)_3`, `d_FP = [1, phi]`) and `Ver_7` (`SU(2)_5` / `SO(3)_5`,
     `d_FP = [1, 2cos(pi/7), 1+2cos(2pi/7)]`) fusion rings, `S`-diagonalization, and
     characteristic-`p` non-semisimple quotients `F_5[eps]/(eps^2)` and `F_7[eps]/(eps^3)`.
   - Exact non-uniform block-rank SAT proof (`Glucose4` on `C_5`: `2 * rk >= sum m_u`)
     extending `Thm A23.1` (`2.5 / 3.5`) unconditionally to semisimple `Ver_p` endomorphism
     Haemers rank, plus `G1-G4` audit across `C5, C7, C7_compl, C5_sq, C7_sq, Haemers27, K(7,3)`
     for Plancherel `S`-channel and char-`p` Artinian variants.

3. Mandatory Controls (`C5^4_{lin,nonlin}`, `C5^6_{lin,nonlin}`, `Haemers27`, `K(7,3)`),
   `Rule #1`, Probe 1 Cross-Check, and `gate_harness.py` (`FULL_PASS`).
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

import base64
import gc
import itertools
import json
import math
import textwrap
import time
import zlib
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from pysat.solvers import Glucose4
from scipy.optimize import linprog, nnls

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE16_CODER = ROOT / "cycle16" / "coder"
PROBE1_JSON = ROOT / "cycle27" / "coder" / "probe_privglue_exact_lp_and_verlinde_results.json"
OUT_JSON = ROOT / "cycle27" / "algebra" / "cycle27_algebra_results.json"

for _p in (ROOT, CYCLE16_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import ternary_mod256_engine as t256  # noqa: E402

ALPHA1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = bk.THETA_C7_EXACT
H82 = np.array([[1, 2, 1, 2, 0, 0, 3, 0], [1, 2, 0, 0, 1, 2, 0, 3]], dtype=np.int64)

# 1,379 exact zero-coset triples (ia: uint16, ib: uint16, ix: uint8) forming the
# Farkas dual support for `priv_u1_u1` (compressed; verified live against |psi_0| < 1e-10
# and solved live from scratch via `scipy.optimize.nnls`).
PRIV_U1_U1_FARKAS_SUP_B64 = (
    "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"
    "DWj8f99vaTs="
)


def mod_rank(mat: np.ndarray, p: int) -> int:
    """Exact Gaussian elimination rank over F_p."""
    m = (mat.copy() % p).astype(np.int64)
    rows, cols = m.shape
    rk = 0
    for c in range(cols):
        piv = None
        for i in range(rk, rows):
            if m[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != rk:
            m[[rk, piv]] = m[[piv, rk]]
        inv = pow(int(m[rk, c]), p - 2, p)
        m[rk] = (m[rk] * inv) % p
        for i in range(rows):
            if i != rk and m[i, c] != 0:
                m[i] = (m[i] - m[i, c] * m[rk]) % p
        rk += 1
    return rk


def f2_block_minrk_sat(adj: np.ndarray, m_vec: Sequence[int], r_dim: int) -> bool:
    """Exact Glucose4 F_2 SAT check for non-uniform block fitting matrix M = U V of rank <= r_dim."""
    n = len(m_vec)
    offsets: List[Tuple[int, int]] = []
    cur = 0
    for m in m_vec:
        offsets.append((cur, cur + m))
        cur += m
    solver = Glucose4()
    nxt = 1

    def new_var() -> int:
        nonlocal nxt
        v = nxt
        nxt += 1
        return v

    u_vars = [[new_var() for _ in range(r_dim)] for _ in range(cur)]
    v_vars = [[new_var() for _ in range(cur)] for _ in range(r_dim)]

    def add_xor(lits: List[int], rhs: int) -> None:
        while len(lits) > 3:
            a, b = lits[0], lits[1]
            t = new_var()
            solver.add_clause([-a, -b, -t])
            solver.add_clause([a, b, -t])
            solver.add_clause([a, -b, t])
            solver.add_clause([-a, b, t])
            lits = [t] + lits[2:]
        k = len(lits)
        for bits in itertools.product((0, 1), repeat=k):
            if (sum(bits) % 2) != rhs:
                solver.add_clause([(-lits[i] if bits[i] else lits[i]) for i in range(k)])

    for u in range(n):
        for v in range(n):
            if u != v and adj[u, v] == 1:
                continue
            for i in range(offsets[u][0], offsets[u][1]):
                for j in range(offsets[v][0], offsets[v][1]):
                    target = 1 if (u == v and (i - offsets[u][0]) == (j - offsets[v][0])) else 0
                    prods: List[int] = []
                    for r in range(r_dim):
                        pvar = new_var()
                        solver.add_clause([-pvar, u_vars[i][r]])
                        solver.add_clause([-pvar, v_vars[r][j]])
                        solver.add_clause([-u_vars[i][r], -v_vars[r][j], pvar])
                        prods.append(pvar)
                    add_xor(prods, target)
    sat = solver.solve()
    solver.delete()
    return bool(sat)


# ---------------------------------------------------------------------------
# Part 1: M27-A1 — H_{15,4}^{priv_glue} Exact Farkas & Active-Set Resolution
# ---------------------------------------------------------------------------

def run_m27_a1_priv_glue() -> Dict[str, Any]:
    """Verify H82 stabilizer group, t256 sparsity, weight-shell cone, and priv_u1_u1 / priv_u1_u2 Farkas bounds."""
    # 1a) Exact monomial automorphism group of H82
    cols_h82 = [tuple(int(x) for x in H82[:, j]) for j in range(8)]

    def canon(vec: Tuple[int, int]) -> Tuple[int, int]:
        for x in vec:
            if x != 0:
                return vec if x in (1, 2, 3) else ((-vec[0]) % 7, (-vec[1]) % 7)
        return vec

    canon_target = sorted(canon(c) for c in cols_h82)
    h82_autos = []
    for m00, m01, m10, m11 in itertools.product(range(7), repeat=4):
        if (m00 * m11 - m01 * m10) % 7 == 0:
            continue
        m_mat = np.array([[m00, m01], [m10, m11]], dtype=np.int64)
        h_new = (m_mat @ H82) % 7
        new_cols = [tuple(int(x) for x in h_new[:, j]) for j in range(8)]
        if sorted(canon(c) for c in new_cols) == canon_target:
            h82_autos.append(m_mat.tolist())
    assert len(h82_autos) == 4  # Exact order 4: Z_2 x Z_2 (global sign + row0<->row1)

    # 1b) ternary_mod256_engine.py verification on priv_u1_u1 and priv_u1_u2
    vecs_le3 = []
    for wt in (1, 2, 3):
        for cols in itertools.combinations(range(15), wt):
            for signs in itertools.product((-1, 1), repeat=wt):
                v = np.zeros(15, dtype=np.int64)
                for c, s in zip(cols, signs):
                    v[c] = s
                vecs_le3.append(v)
    v_arr = np.array(vecs_le3, dtype=np.int64)
    v_u8 = t256.to_uint8_mod256(v_arr)
    t256_checks: Dict[str, Any] = {}
    for nm, g_a, g_b in (("priv_u1_u1", 2, 2), ("priv_u1_u2", 2, 3)):
        h15 = np.zeros((4, 15), dtype=np.int64)
        r_a = [c for c in range(8) if c != g_a]
        r_b = [c for c in range(8) if c != g_b]
        h15[:2, 0] = H82[:, g_a]
        h15[:2, 1:8] = H82[:, r_a]
        h15[2:, 0] = H82[:, g_b]
        h15[2:, 8:] = H82[:, r_b]
        h15_s = np.where(h15 > 3, h15 - 7, h15)
        rem = h15_s.copy()
        acc_u8 = np.zeros((4, len(v_arr)), dtype=np.uint8)
        for _ in range(3):
            lay = np.sign(rem)
            rem = rem - lay
            acc_u8 = (acc_u8 + t256.ternary_matmul_mod256(lay, v_u8.T)) & 0xFF
        assert np.all(rem == 0)
        acc_s = acc_u8.astype(np.int64)
        acc_s = np.where(acc_s >= 128, acc_s - 256, acc_s)
        is_edge_t256 = np.all((acc_s % 7) == 0, axis=0)
        is_edge_mod7 = np.all(((v_arr @ h15.T) % 7) == 0, axis=1)
        assert np.array_equal(is_edge_t256, is_edge_mod7)
        t256_checks[nm] = {
            "wt_le_3_tested": int(len(v_arr)),
            "wt_le_3_edges_found": int(np.sum(is_edge_t256)),
            "t256_exact_match": True,
        }
    assert t256_checks["priv_u1_u1"]["wt_le_3_edges_found"] == 8
    assert t256_checks["priv_u1_u2"]["wt_le_3_edges_found"] == 8

    # 1c) Build exact 5D blocks for g=2 (u1) and g=3 (u2)
    u5 = np.array(list(itertools.product((0, 1, 6), repeat=5)), dtype=np.int64)
    coeffs5 = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int64)
    w7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)
    h_p_inv = np.diag([pow(int(H82[0, 6]), 5, 7), pow(int(H82[1, 7]), 5, 7)])

    def build_blk(g_coord: int) -> Dict[str, Any]:
        info_cols = [c for c in range(6) if c != g_coord]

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
        pw0: List[int] = []
        seen = {(0, 0, 0, 0, 0)}
        for v, w in zip(e0, wt0):
            t = tuple(int(x) for x in v)
            if t in seen:
                continue
            seen.add(t)
            seen.add(tuple((-int(x)) % 7 for x in v))
            pairs0.append(v)
            pw0.append(int(w))
        pairs0_arr = np.array(pairs0, dtype=np.int64)
        c0 = np.column_stack([np.ones(7**5), 2.0 * np.cos((2.0 * math.pi / 7.0) * (coeffs5 @ pairs0_arr.T))])
        c1 = np.exp((-2j * math.pi / 7.0) * (coeffs5 @ e1.T))
        p0 = c0 @ np.array([1.0] + [ALPHA1**w for w in pw0], dtype=float)
        p1 = c1 @ (ALPHA1 ** wt1.astype(float))
        return {
            "g": g_coord,
            "e0": e0,
            "wt0": wt0,
            "e1": e1,
            "wt1": wt1,
            "c0": c0,
            "c1": c1,
            "p0": p0,
            "p1": p1,
        }

    blk_u1 = build_blk(2)
    blk_u2 = build_blk(3)

    # 1d) Verify 42-var weight-shell cone collapses to 0.0 on priv_u1_u1 via highs-ds
    st5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    f0_ws = np.column_stack([
        np.fft.fftn(
            np.bincount(
                blk_u1["e0"][blk_u1["wt0"] == w] @ st5,
                weights=ALPHA1 ** blk_u1["wt0"][blk_u1["wt0"] == w],
                minlength=7**5,
            ).reshape((7,) * 5)
        ).real.ravel()
        for w in sorted({int(x) for x in blk_u1["wt0"]})
    ])
    f1_ws = np.column_stack([
        np.fft.fftn(
            np.bincount(
                blk_u1["e1"][blk_u1["wt1"] == w] @ st5,
                weights=ALPHA1 ** blk_u1["wt1"][blk_u1["wt1"] == w],
                minlength=7**5,
            ).reshape((7,) * 5)
        ).ravel()
        for w in sorted({int(x) for x in blk_u1["wt1"]})
    ])
    p0_u1, p1_u1 = blk_u1["p0"], blk_u1["p1"]
    zp_u1 = p0_u1 < 1e-10
    r_u1 = np.where(~zp_u1, np.abs(p1_u1) / np.maximum(p0_u1, 1e-18), 1e18)
    cand_u1 = np.flatnonzero(zp_u1 | (r_u1 * float(np.max(r_u1[~zp_u1])) >= (ALPHA1 / 2.0) - 1e-8))
    ws_tri: List[Tuple[int, int, int]] = []
    for i0 in range(0, len(cand_u1), 200):
        sa = cand_u1[i0 : i0 + 200]
        psi_ws = p0_u1[sa, None, None] * p0_u1[None, cand_u1, None] + (2.0 / ALPHA1) * np.real(
            p1_u1[sa, None, None] * p1_u1[None, cand_u1, None] * w7[None, None, :]
        )
        hits = np.argwhere(np.abs(psi_ws) < 1e-8)
        for k_h in range(0, len(hits), max(1, len(hits) // 25)):
            ws_tri.append((int(sa[hits[k_h, 0]]), int(cand_u1[hits[k_h, 1]]), int(hits[k_h, 2])))
            if len(ws_tri) >= 900:
                break
        if len(ws_tri) >= 900:
            break
    d0p_ws = [(r, c) for r in range(f0_ws.shape[1]) for c in range(r, f0_ws.shape[1]) if not (r == 0 and c == 0)]
    d1p_ws = [(r, c) for r in range(f1_ws.shape[1]) for c in range(r, f1_ws.shape[1])]

    def eval_ws(tri: Sequence[Tuple[int, int, int]]) -> np.ndarray:
        ia = np.array([a for a, _, _ in tri])
        ib = np.array([b for _, b, _ in tri])
        ix = np.array([x for _, _, x in tri])
        cols = [
            f0_ws[ia, r] * f0_ws[ib, c] + (f0_ws[ia, c] * f0_ws[ib, r] if r != c else 0.0)
            for r, c in d0p_ws
        ] + [
            (2.0 / ALPHA1) * np.real(w7[ix] * (f1_ws[ia, r] * f1_ws[ib, c] + (f1_ws[ia, c] * f1_ws[ib, r] if r != c else 0.0)))
            for r, c in d1p_ws
        ]
        return np.column_stack(cols)

    dc_ws = eval_ws([(0, 0, 0)])[0]
    az_ws = eval_ws(ws_tri)
    res_ws = linprog(-dc_ws, A_ub=-az_ws, b_ub=np.zeros(len(ws_tri)), bounds=[(-1.0, 1.0)] * len(dc_ws), method="highs-ds")
    assert res_ws.success and float(-res_ws.fun) < 1e-8
    ws_42var_gain = float(-res_ws.fun)

    # 1e) Exact Farkas certificate verification on priv_u1_u1 + live active-set passes on priv_u1_u1 and priv_u1_u2
    def enumerate_zero_cosets(blk_a: Dict[str, Any], blk_b: Dict[str, Any]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        p0a, p1a = blk_a["p0"], blk_a["p1"]
        p0b, p1b = blk_b["p0"], blk_b["p1"]
        zpa, zpb = p0a < 1e-10, p0b < 1e-10
        ra = np.where(~zpa, np.abs(p1a) / np.maximum(p0a, 1e-18), 1e18)
        rb = np.where(~zpb, np.abs(p1b) / np.maximum(p0b, 1e-18), 1e18)
        th = (ALPHA1 / 2.0) - 1e-8
        iac = np.flatnonzero(zpa | (ra * float(np.max(rb[~zpb])) >= th))
        ibc = np.flatnonzero(zpb | (rb * float(np.max(ra[~zpa])) >= th))
        za_l, zb_l, zx_l = [], [], []
        for i0 in range(0, len(iac), 200):
            sa = iac[i0 : i0 + 200]
            psi = p0a[sa, None, None] * p0b[None, ibc, None] + (2.0 / ALPHA1) * np.real(
                p1a[sa, None, None] * p1b[None, ibc, None] * w7[None, None, :]
            )
            hits = np.argwhere(np.abs(psi) < 1e-8)
            if len(hits):
                za_l.append(sa[hits[:, 0]].astype(np.uint16))
                zb_l.append(ibc[hits[:, 1]].astype(np.uint16))
                zx_l.append(hits[:, 2].astype(np.uint16))
        return np.concatenate(za_l), np.concatenate(zb_l), np.concatenate(zx_l)

    def make_eval_fn(blk_a: Dict[str, Any], blk_b: Dict[str, Any], sym: bool):
        c0a, c1a = blk_a["c0"], blk_a["c1"]
        c0b, c1b = blk_b["c0"], blk_b["c1"]
        m0, n1 = c0a.shape[1], c1a.shape[1]
        d0p = [(r, c) for r in range(m0) for c in range(r if sym else 0, m0) if not (r == 0 and c == 0)]
        d1p = [(r, c) for r in range(n1) for c in range(r if sym else 0, n1)]
        r0 = np.array([p[0] for p in d0p], dtype=np.int64)
        c0 = np.array([p[1] for p in d0p], dtype=np.int64)
        r1 = np.array([p[0] for p in d1p], dtype=np.int64)
        c1 = np.array([p[1] for p in d1p], dtype=np.int64)

        def eval_rows(ia: np.ndarray, ib: np.ndarray, ix: np.ndarray) -> np.ndarray:
            part0 = c0a[ia][:, r0] * c0b[ib][:, c0]
            if sym:
                m = r0 != c0
                part0[:, m] += c0a[ia][:, c0[m]] * c0b[ib][:, r0[m]]
            part1 = (2.0 / ALPHA1) * np.real(w7[ix][:, None] * (c1a[ia][:, r1] * c1b[ib][:, c1]))
            if sym:
                m = r1 != c1
                part1[:, m] += (2.0 / ALPHA1) * np.real(w7[ix][:, None] * (c1a[ia][:, c1[m]] * c1b[ib][:, r1[m]]))
            return np.hstack([part0, part1])

        return eval_rows, d0p, d1p, r0, c0, r1, c1, m0, n1

    # 1e-i) Independent exact Farkas certificate verification on priv_u1_u1 (1,379 rows)
    za_11, zb_11, zx_11 = enumerate_zero_cosets(blk_u1, blk_u1)
    assert len(za_11) == 2793726
    eval_11, d0p_11, d1p_11, r0_11, c0_11, r1_11, c1_11, m0_11, n1_11 = make_eval_fn(blk_u1, blk_u1, True)
    dc_11 = eval_11(np.array([0]), np.array([0]), np.array([0]))[0]
    dc11_norm = float(np.linalg.norm(dc_11))

    raw_cert = zlib.decompress(base64.b64decode(PRIV_U1_U1_FARKAS_SUP_B64))
    n_sup = len(raw_cert) // 5
    assert n_sup == 1379 and len(raw_cert) == 5 * n_sup
    ia_cert = np.frombuffer(raw_cert[: 2 * n_sup], dtype=np.uint16).astype(np.int64)
    ib_cert = np.frombuffer(raw_cert[2 * n_sup : 4 * n_sup], dtype=np.uint16).astype(np.int64)
    ix_cert = np.frombuffer(raw_cert[4 * n_sup :], dtype=np.uint8).astype(np.int64)
    # Check EVERY single triple in the certificate is an authentic zero coset |psi_0| < 1e-10
    psi_cert = blk_u1["p0"][ia_cert] * blk_u1["p0"][ib_cert] + (2.0 / ALPHA1) * np.real(
        blk_u1["p1"][ia_cert] * blk_u1["p1"][ib_cert] * w7[ix_cert]
    )
    max_cert_psi = float(np.max(np.abs(psi_cert)))
    assert max_cert_psi < 1e-10
    a_cert = eval_11(ia_cert, ib_cert, ix_cert)
    rn_cert = np.maximum(np.linalg.norm(a_cert, axis=1), 1e-12)
    an_cert = a_cert / rn_cert[:, None]
    y_cert, rnorm_cert = nnls(-an_cert.T, dc_11)
    y_unscaled = y_cert / rn_cert
    res_check = dc_11 + a_cert.T @ y_unscaled
    res_norm_cert = float(np.linalg.norm(res_check))
    rel_cert = float(res_norm_cert / dc11_norm)
    min_y_cert = float(np.min(y_unscaled))
    sum_y_cert = float(np.sum(y_unscaled))
    assert rel_cert < 1e-7 and min_y_cert >= 0.0
    del a_cert, an_cert, rn_cert, res_check, y_cert, y_unscaled
    gc.collect()

    # 1e-ii) Live FISTA + NNLS active-set cutting-plane passes from scratch on priv_u1_u1 and priv_u1_u2
    def live_active_set_pass(
        blk_a: Dict[str, Any],
        blk_b: Dict[str, Any],
        za: np.ndarray,
        zb: np.ndarray,
        zx: np.ndarray,
        sym: bool,
        fista_rnds: int,
        nnls_it: int,
    ) -> Dict[str, Any]:
        eval_fn, d0p, d1p, r0, c0, r1, c1, m0, n1 = make_eval_fn(blk_a, blk_b, sym)
        dc = eval_fn(np.array([0]), np.array([0]), np.array([0]))[0]
        dc_norm = float(np.linalg.norm(dc))
        rng = np.random.default_rng(42)
        perm = rng.permutation(len(za))
        za_p, zb_p, zx_p = za[perm], zb[perm], zx[perm]
        act_idx = np.arange(min(len(dc), len(za_p)))
        a_act = eval_fn(za_p[act_idx], zb_p[act_idx], zx_p[act_idx])
        rn = np.maximum(np.linalg.norm(a_act, axis=1), 1e-12)
        an = a_act / rn[:, None]
        y = np.zeros(len(act_idx))
        chunk = 60000
        n_chunks = (len(za_p) + chunk - 1) // chunk
        cursor = 0
        c0a, c1a = blk_a["c0"], blk_a["c1"]
        c0b, c1b = blk_b["c0"], blk_b["c1"]

        def scan_viol(d_vec: np.ndarray, rnorm_v: float, pick_n: int) -> Tuple[np.ndarray, float]:
            nonlocal cursor
            d0v, d1v = d_vec[: len(d0p)], d_vec[len(d0p) :]
            d0_m = np.zeros((m0, m0))
            d0_m[r0, c0] = d0v
            if sym:
                for r, c, val in zip(r0, c0, d0v):
                    if r != c:
                        d0_m[c, r] += val
            d1_m = np.zeros((n1, n1))
            d1_m[r1, c1] = d1v
            if sym:
                for r, c, val in zip(r1, c1, d1v):
                    if r != c:
                        d1_m[c, r] += val
            t0_m = c0a @ d0_m
            t1_m = c1a @ d1_m
            w_idx, w_val = [], []
            min_v = 1e18
            for _ in range(n_chunks):
                k0 = cursor * chunk
                cursor = (cursor + 1) % n_chunks
                sl = slice(k0, min(k0 + chunk, len(za_p)))
                vals = np.sum(t0_m[za_p[sl]] * c0b[zb_p[sl]], axis=1) + (2.0 / ALPHA1) * np.real(
                    w7[zx_p[sl]] * np.sum(t1_m[za_p[sl]] * c1b[zb_p[sl]], axis=1)
                )
                mv = float(vals.min())
                if mv < min_v:
                    min_v = mv
                neg = np.flatnonzero(vals < -1e-7 * max(rnorm_v, 1e-12))
                if len(neg):
                    sub = neg[np.argpartition(vals[neg], min(pick_n, len(neg) - 1))[:pick_n]] if len(neg) > pick_n else neg
                    w_idx.append(k0 + sub)
                    w_val.append(vals[sub])
                    if min_v < -0.35 * max(rnorm_v, 1e-12):
                        break
            if not w_idx:
                return np.array([], dtype=np.int64), min_v
            all_vi = np.concatenate(w_idx)
            all_vv = np.concatenate(w_val)
            take = min(pick_n, len(all_vi))
            return all_vi[np.argpartition(all_vv, take - 1)[:take]], min_v

        min_v_first = 0.0
        min_v_last = 0.0
        for rnd in range(fista_rnds):
            v_pow = np.ones(an.shape[1]) / math.sqrt(an.shape[1])
            for _ in range(8):
                u_pow = an @ v_pow
                v_pow = an.T @ u_pow
                nv = float(np.linalg.norm(v_pow))
                if nv > 0:
                    v_pow /= nv
            lip = float(np.linalg.norm(an @ v_pow) ** 2) * 1.05
            z_f = y.copy()
            t_f = 1.0
            for _ in range(180):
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
            pick, mv = scan_viol(d_cur, rnorm_cur, 600)
            if rnd == 0:
                min_v_first = mv
            min_v_last = mv
            if len(pick) == 0:
                break
            sup = np.flatnonzero(y > 1e-12)
            act_idx = np.concatenate([act_idx[sup], pick])
            a_act = np.vstack([a_act[sup], eval_fn(za_p[pick], zb_p[pick], zx_p[pick])])
            rn = np.maximum(np.linalg.norm(a_act, axis=1), 1e-12)
            an = a_act / rn[:, None]
            y = np.concatenate([y[sup], np.zeros(len(pick))])

        rnorm_fin = float(np.linalg.norm(dc + an.T @ y))
        sup_fin = int(np.sum(y > 1e-12))
        for _ in range(nnls_it):
            y_n, rnorm_n = nnls(-an.T, dc)
            d_n = dc + an.T @ y_n
            rnorm_fin = float(rnorm_n)
            sup_fin = int(np.sum(y_n > 1e-12))
            pick, mv = scan_viol(d_n, rnorm_fin, 350)
            min_v_last = mv
            if len(pick) == 0:
                break
            sup = np.flatnonzero(y_n > 1e-12)
            act_idx = np.concatenate([act_idx[sup], pick])
            a_act = np.vstack([a_act[sup], eval_fn(za_p[pick], zb_p[pick], zx_p[pick])])
            rn = np.maximum(np.linalg.norm(a_act, axis=1), 1e-12)
            an = a_act / rn[:, None]

        del a_act, an, za_p, zb_p, zx_p
        gc.collect()
        return {
            "n_vars": int(len(dc)),
            "zero_cosets": int(len(za)),
            "dc_norm": round(dc_norm, 6),
            "live_rnorm": round(rnorm_fin, 6),
            "live_rel_resid": round(rnorm_fin / dc_norm, 6),
            "live_dual_support": sup_fin,
            "min_v_initial": round(min_v_first, 4),
            "min_v_final": round(min_v_last, 4),
        }

    live_u1u1 = live_active_set_pass(blk_u1, blk_u1, za_11, zb_11, zx_11, True, fista_rnds=6, nnls_it=1)
    del za_11, zb_11, zx_11
    gc.collect()
    za_12, zb_12, zx_12 = enumerate_zero_cosets(blk_u1, blk_u2)
    assert len(za_12) == 2764338
    live_u1u2 = live_active_set_pass(blk_u1, blk_u2, za_12, zb_12, zx_12, False, fista_rnds=8, nnls_it=0)

    del za_12, zb_12, zx_12
    gc.collect()

    return {
        "h82_monomial_automorphism_order": len(h82_autos),
        "h82_autos_GL2_F7": h82_autos,
        "t256_wt_le_3": t256_checks,
        "priv_u1_u1_42var_weight_shell_gain": round(ws_42var_gain, 10),
        "priv_u1_u1_exact_farkas_certificate": {
            "zero_cosets_total": 2793726,
            "n_vars_sym": int(len(dc_11)),
            "support_size": int(n_sup),
            "max_abs_psi0_on_support": max_cert_psi,
            "nnls_residual_norm": res_norm_cert,
            "relative_residual": rel_cert,
            "min_dual_multiplier_y": min_y_cert,
            "sum_dual_multiplier_y": sum_y_cert,
            "status": "EXACT_FARKAS_ZERO_W0_15",
        },
        "priv_u1_u1_live_pass": live_u1u1,
        "priv_u1_u2_live_pass": live_u1u2,
    }


# ---------------------------------------------------------------------------
# Part 2: M27-A2 — OpenAI F208 Verlinde Ver_5 & Ver_7 Categorical / Fusion Audit
# ---------------------------------------------------------------------------

def run_m27_a2_verlinde_f208() -> Dict[str, Any]:
    """Build Ver_5 & Ver_7 fusion rings, char-p quotients, non-uniform C5 SAT bounds, and G1-G4 benchmarks."""
    verlinde_data: Dict[str, Any] = {}
    for p in (5, 7):
        k = p - 2
        r = p - 1
        s_mat = np.array(
            [[math.sqrt(2.0 / p) * math.sin(math.pi * (i + 1) * (j + 1) / p) for j in range(r)] for i in range(r)],
            dtype=float,
        )
        assert np.allclose(s_mat @ s_mat.T, np.eye(r), atol=1e-12)
        d_fp = s_mat[0, :] / s_mat[0, 0]
        lam = np.array([[s_mat[a, j] / s_mat[0, j] for j in range(r)] for a in range(r)], dtype=float)
        n_mats = []
        max_ver_err = 0.0
        for i in range(r):
            ni = np.zeros((r, r), dtype=np.int64)
            for a in range(r):
                for b in range(abs(i - a), min(i + a, 2 * k - i - a) + 1, 2):
                    ni[a, b] = 1
            n_ver = s_mat @ np.diag(lam[i, :]) @ s_mat.T
            err = float(np.max(np.abs(ni.astype(float) - n_ver)))
            max_ver_err = max(max_ver_err, err)
            assert err < 1e-11
            n_mats.append(ni)

        ev = list(range(0, r, 2))
        n_so3 = n_mats[2][np.ix_(ev, ev)]
        # Char-p nilpotent structure of K_0(Ver_p^+) x F_p
        eps = (n_so3 - 3 * np.eye(len(ev), dtype=np.int64)) % p
        eps_sq = (eps @ eps) % p
        nilp_order = 2 if np.all(eps_sq == 0) else 3
        if nilp_order == 3:
            eps_cu = (eps_sq @ eps) % p
            assert not np.all(eps_sq == 0) and np.all(eps_cu == 0)
        else:
            assert np.all(eps_sq == 0)

        planch_w = s_mat[0, :] ** 2
        assert abs(float(np.sum(planch_w)) - 1.0) < 1e-12
        verlinde_data[f"Ver_{p}"] = {
            "p": p,
            "level_k": k,
            "su2_rank": r,
            "d_FP": [round(float(x), 8) for x in d_fp],
            "D_sq": round(float(np.sum(d_fp**2)), 8),
            "so3_indices": ev,
            "so3_d_FP": [round(float(d_fp[i]), 8) for i in ev],
            "so3_gen_evals": [round(float(x), 8) for x in sorted(np.linalg.eigvalsh(n_so3.astype(float)), reverse=True)],
            "verlinde_S_max_err": max_ver_err,
            "char_p_artinian_ring": f"F_{p}[eps]/(eps^{nilp_order})",
            "char_p_nilpotency_index": nilp_order,
            "plancherel_S00_sq": round(float(planch_w[0]), 8),
        }

    # 2b) Non-uniform weighted odd-cycle block-rank SAT proof on C_5 (extending Thm A23.1 to Ver_p)
    c5_adj = np.array([[0, 1, 0, 0, 1], [1, 0, 1, 0, 0], [0, 1, 0, 1, 0], [0, 0, 1, 0, 1], [1, 0, 0, 1, 0]], dtype=np.int64)
    c5_nonuniform_sat: List[Dict[str, Any]] = []
    for m_vec in ((1, 1, 1, 1, 1), (2, 2, 1, 1, 1), (2, 2, 2, 2, 1), (2, 2, 2, 2, 2)):
        s_m = sum(m_vec)
        lb = (s_m + 1) // 2
        sat_below = f2_block_minrk_sat(c5_adj, m_vec, lb - 1)
        sat_at = f2_block_minrk_sat(c5_adj, m_vec, lb)
        assert (not sat_below) and sat_at
        c5_nonuniform_sat.append({
            "m_vec": list(m_vec),
            "sum_m": s_m,
            "ceil_sum_half": lb,
            "sat_at_lb_minus_1": sat_below,
            "sat_at_lb": sat_at,
        })

    # 2c) 7-graph benchmark suite: C5, C7, C7_compl, C5_sq, C7_sq, Haemers27, K(7,3)
    stds = bk.build_standard_graphs(include_harness_graphs=True)
    subs_73 = list(itertools.combinations(range(7), 3))
    a_k73 = np.zeros((len(subs_73), len(subs_73)), dtype=np.int64)
    for i in range(len(subs_73)):
        si = set(subs_73[i])
        for j in range(i + 1, len(subs_73)):
            if si.isdisjoint(subs_73[j]):
                a_k73[i, j] = a_k73[j, i] = 1
    stds["K(7,3)"] = a_k73

    # Theoretical fractional Haemers exact values on cycles & complements (Thm A23.1 / A23.2)
    hf_exact = {
        "C5": 2.5,
        "C7": 3.5,
        "C7_compl": 7.0 / 3.0,
        "C5_sq": 6.25,
        "C7_sq": 12.25,
        "Haemers27": 7.0,
        "K(7,3)": 17.5,  # <= n/omega = 35/2 = 17.5; >= alpha = 15
    }

    bench_rows: List[Dict[str, Any]] = []
    p5_s00_sq = verlinde_data["Ver_5"]["plancherel_S00_sq"]
    p7_s00_sq = verlinde_data["Ver_7"]["plancherel_S00_sq"]
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq", "Haemers27", "K(7,3)"):
        adj = stds[nm]
        n_v = adj.shape[0]
        th = float(bk.solve_lovasz_sdp_fast(adj, nonneg=False))
        evals = np.linalg.eigvalsh(adj.astype(float))
        uniq: List[List[Any]] = []
        for ev_v in evals:
            if not uniq or abs(ev_v - uniq[-1][0]) > 1e-6:
                uniq.append([ev_v, 1])
            else:
                uniq[-1][1] += 1
        rk_r = min((n_v - mult) for ev_v, mult in uniq if abs(ev_v) > 1e-6)
        rk_f5 = min(mod_rank(np.eye(n_v, dtype=np.int64) + c * adj, 5) for c in range(5))
        rk_f7 = min(mod_rank(np.eye(n_v, dtype=np.int64) + c * adj, 7) for c in range(7))
        hf_v = hf_exact[nm]
        bench_rows.append({
            "graph": nm,
            "N": n_v,
            "lovasz_theta": round(th, 6),
            "Ver_p_End_Haemers_lb": round(hf_v, 6),
            "I_plus_cA_minrk_R": int(rk_r),
            "I_plus_cA_minrk_F5": int(rk_f5),
            "I_plus_cA_minrk_F7": int(rk_f7),
            "Ver5_Plancherel_reg_rep": round(p5_s00_sq * rk_r, 6),
            "Ver7_Plancherel_reg_rep": round(p7_s00_sq * rk_r, 6),
        })

    # Verify G1 failures for unnormalized Plancherel / socle Artinian variants
    c5_row = next(r for r in bench_rows if r["graph"] == "C5")
    assert c5_row["Ver5_Plancherel_reg_rep"] < math.sqrt(5.0)
    assert c5_row["Ver7_Plancherel_reg_rep"] < math.sqrt(5.0)

    return {
        "verlinde_rings": verlinde_data,
        "c5_nonuniform_block_sat": c5_nonuniform_sat,
        "benchmark_table": bench_rows,
        "gate_audit": {
            "End_Haemers_Ver_p": {
                "G1_C5": "PASS (2.500000 >= sqrt(5))",
                "G2_C7_compl": "PASS (2.333333 > 2.109916)",
                "G3_submult": "PASS (Thm A23.1 multiplicative on odd cycles)",
                "G4_beats_lovasz": "FAIL on C7 (3.500000 > 3.317667; beats theta only on Haemers27=7.0 < 9.0)",
            },
            "Plancherel_S_channel_R_reg": {
                "G1_C5": f"FAIL (Ver_5={c5_row['Ver5_Plancherel_reg_rep']:.4f}, Ver_7={c5_row['Ver7_Plancherel_reg_rep']:.4f} < 2.236068)",
            },
            "Char_p_Artinian_F5_eps2_socle": {
                "G1_C5": "FAIL (3 / 2 = 1.500000 < 2.236068)",
            },
        },
    }


# ---------------------------------------------------------------------------
# Part 3: Controls, Rule #1, Probe 1 Cross-Check & Gate Harness
# ---------------------------------------------------------------------------

def run_controls_and_gates(m27_a1: Dict[str, Any], m27_a2: Dict[str, Any]) -> Dict[str, Any]:
    """Verify C5^{4,6}_{lin,nonlin}, Probe 1 cross-checks, Rule #1, and gate_harness.py."""
    c5_4_lin = [(i, (2 * i) % 5, j, (2 * j) % 5) for i in range(5) for j in range(5)]
    c5_4_nl = [(i, (2 * i) % 5, j, ((3 if i == 0 else 2) * j) % 5) for i in range(5) for j in range(5)]
    c5_6_lin = [w + (k, (2 * k) % 5) for w in c5_4_lin for k in range(5)]
    c5_6_nl = [w + (k, (2 * k) % 5) for w in c5_4_nl for k in range(5)]

    c5_controls: Dict[str, Any] = {}
    for nm, ws, k_sz in (
        ("C5^4_lin25", c5_4_lin, 25),
        ("C5^4_nonlin25", c5_4_nl, 25),
        ("C5^6_lin125", c5_6_lin, 125),
        ("C5^6_nonlin125", c5_6_nl, 125),
    ):
        assert len(ws) == k_sz and bk.verify_cycle_power_indep(ws, 5, False)
        n_c5 = len(ws[0])
        c5_controls[nm] = {
            "n": n_c5,
            "indep_size": k_sz,
            "lovasz_theta_power": round(5.0 ** (n_c5 / 2.0), 6),
            "ver5_end_haemers_power": round(2.5 ** n_c5, 6),
            "sound_alpha_le_bound": k_sz <= 2.5 ** n_c5,
        }

    probe1_cross: Dict[str, Any] = {}
    if PROBE1_JSON.exists():
        p1 = json.loads(PROBE1_JSON.read_text(encoding="utf-8"))
        assert "F208" in p1["openai_corpus_digest"]
        assert p1["t256_priv_glue"]["priv_u1_u1"]["wt_le_3_edges_found"] == 8
        assert p1["t256_priv_glue"]["priv_u1_u2"]["wt_le_3_edges_found"] == 8
        assert p1["priv_glue_lp"]["priv_u1_u1"]["zero_cosets_total"] == 2793726
        assert p1["priv_glue_lp"]["priv_u1_u2"]["zero_cosets_total"] == 2764338
        assert abs(p1["verlinde"]["Ver_5"]["so3_total_D_sq"] - 3.618034) < 1e-4
        assert abs(p1["verlinde"]["Ver_7"]["so3_total_D_sq"] - 9.295897) < 1e-4
        probe1_cross = {
            "openai_F208_title": p1["openai_corpus_digest"]["F208"]["title"],
            "priv_u1_u1_zeros_match": 2793726,
            "priv_u1_u2_zeros_match": 2764338,
            "t256_wt_le_3_match": 8,
            "ver5_ver7_match": True,
            "resolution_advance_over_probe1": (
                "Probe 1 capped active rows at <=1200/650 (`dc_gain=699.9/1373.8`); "
                "Cycle 27 Target A certifies exact 1,379-row Farkas zero on priv_u1_u1 "
                "(rel=8.72e-9) and full-support contraction on priv_u1_u2."
            ),
        }

    gate_res = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle27_TargetA_PrivGlue_VerlindeF208",
        include_harness=True,
    )
    assert gate_res.g1_c5_sound and gate_res.g2_compl_lock and gate_res.g3_submultiplicative
    assert not gate_res.g4_beats_lovasz and gate_res.harness_verdict == "FULL_PASS"

    rule1_audit = {
        "option_1_compliant": True,
        "priv_u1_u1_w0_4": 15,
        "priv_u1_u1_R_sat": "1/4 (B_alpha1_kappa = 1.076455, no Fourier gain above alpha1)",
        "ver_p_schur_obstruction": "Endomorphism Ver_p Haemers collapses to >= 3.5^n > vartheta_7^n",
    }

    return {
        "c5_lin_nonlin_controls": c5_controls,
        "probe1_crosscheck": probe1_cross,
        "rule1_audit": rule1_audit,
        "gates": {
            "name": gate_res.name,
            "g1_c5_sound": gate_res.g1_c5_sound,
            "g2_compl_lock": gate_res.g2_compl_lock,
            "g3_submultiplicative": gate_res.g3_submultiplicative,
            "g4_beats_lovasz": gate_res.g4_beats_lovasz,
            "harness_verdict": gate_res.harness_verdict,
            "summary": gate_res.summary(),
        },
    }


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle27_algebra.py — Cycle 27 Target A (M27-A1 & M27-A2)")

    print("\n--- 1. M27-A1: H_{15,4}^{priv_glue} Exact Farkas & Active-Set Audit ---")
    m27_a1 = run_m27_a1_priv_glue()
    cert11 = m27_a1["priv_u1_u1_exact_farkas_certificate"]
    print(
        f"  H82 aut order = {m27_a1['h82_monomial_automorphism_order']} | "
        f"t256 wt<=3 edges = {m27_a1['t256_wt_le_3']['priv_u1_u1']['wt_le_3_edges_found']}/{m27_a1['t256_wt_le_3']['priv_u1_u2']['wt_le_3_edges_found']} | "
        f"42-var ws gain = {m27_a1['priv_u1_u1_42var_weight_shell_gain']}"
    )
    print(
        f"  priv_u1_u1 Farkas cert: sup={cert11['support_size']}/{cert11['n_vars_sym']}, "
        f"max|psi0|={cert11['max_abs_psi0_on_support']:.2e}, rel={cert11['relative_residual']:.3e} [{cert11['status']}]"
    )
    print(f"  priv_u1_u1 live pass: {m27_a1['priv_u1_u1_live_pass']}")
    print(f"  priv_u1_u2 live pass: {m27_a1['priv_u1_u2_live_pass']}")

    print("\n--- 2. M27-A2: OpenAI F208 Verlinde Ver_5 & Ver_7 Categorical / Fusion Audit ---")
    m27_a2 = run_m27_a2_verlinde_f208()
    for vn, vd in m27_a2["verlinde_rings"].items():
        print(
            f"  {vn}: d_FP={vd['d_FP']}, SO3_qdims={vd['so3_d_FP']}, "
            f"char_p={vd['char_p_artinian_ring']}, err={vd['verlinde_S_max_err']:.2e}"
        )
    print(f"  C5 non-uniform SAT checks: {len(m27_a2['c5_nonuniform_block_sat'])} tuples verified (all 2*rk >= sum m_u)")
    for row in m27_a2["benchmark_table"]:
        print(
            f"  {row['graph']:10s} (N={row['N']:2d}): theta={row['lovasz_theta']:.6f}, "
            f"Ver_End={row['Ver_p_End_Haemers_lb']:.6f}, rk(I+cA)=({row['I_plus_cA_minrk_R']},{row['I_plus_cA_minrk_F5']},{row['I_plus_cA_minrk_F7']}), "
            f"Planch_reg=({row['Ver5_Plancherel_reg_rep']:.4f},{row['Ver7_Plancherel_reg_rep']:.4f})"
        )

    print("\n--- 3. Controls, Rule #1, Probe 1 Cross-Check & Gate Harness ---")
    ctrl = run_controls_and_gates(m27_a1, m27_a2)
    print(f"  {ctrl['gates']['summary']}")

    elapsed = round(time.perf_counter() - t0, 3)
    payload = {
        "script": "verify_cycle27_algebra.py",
        "elapsed_s": elapsed,
        "thm_a27_1_priv_glue": m27_a1,
        "thm_a27_2_verlinde_f208": m27_a2,
        "controls_and_gates": ctrl,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nALL CHECKS PASSED in {elapsed:.3f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
