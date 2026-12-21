#!/usr/bin/env python3
"""p4_w05: Flat-spectrum / low-rank-Bohr probe on C_7^{\\boxtimes 7}.

Constructs, verifies, and profiles (exact 7D FFT, Bohr bias, GF(7) heavy-mode
rank, B_0 share, b-weight Parseval distribution, additive energy, chiral
concentration, and function-graph test):
  1. Staged benchmarks: d7_3670_func (M=3670), d7_3686 (M=3686),
     untwisted products A10 x B367 (M=3670) and A33 x B108 (M=3564).
  2. Automorphism-twisted non-function-graph products (C_7 analogue of
     c5_nonlinear_keyed_flat_4d):
       - twist_10x367_trans (M=3670, pure translations)
       - twist_10x367_full  (M=3670, D_14^5 wr S_5 fiber twists, low heavy-mode rank)
       - twist_33x108_trans (M=3564, pure translations)
       - twist_33x108_full  (M=3564, D_14^4 wr S_4 fiber twists, low heavy-mode rank)
  3. Direct Fourier-flattening neutral-swap SA (1<->1 swaps + opportunistic
     0->1 / 1->2 expansion) starting from d7_3686, d7_3670_func,
     twist_10x367_full, and twist_33x108_full.
  4. Control: 1D rank-1 Bohr-slice greedy packing in C_7^{\\boxtimes 7}.

CPU-only, pure NumPy, zero external compilation.
"""
from __future__ import annotations

import json
import math
import re
import time
from pathlib import Path

import numpy as np

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[6]

PATH_D4_108 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
PATH_D5_367 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"
PATH_D7_3670 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"
PATH_D7_3686 = REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"
PATH_SMALL_POWERS_LEAN = REPO_ROOT / "ShannonC7/SmallPowers.lean"

D = 7
N = 7 ** D  # 823,543
POW7 = np.array([7 ** (D - 1 - k) for k in range(D)], dtype=np.int32)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def load_json_witness(path: Path) -> np.ndarray:
    with path.open("r", encoding="utf-8") as f:
        data = json.load(f)
    return np.asarray(data["vertices"], dtype=np.int64)


def load_txt_witness(path: Path) -> np.ndarray:
    rows = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if s:
                rows.append([int(x) for x in s.split()])
    return np.asarray(rows, dtype=np.int64)


def parse_lean_trie(path: Path, name: str, dim: int) -> np.ndarray:
    """Parse a read-only Trie7 definition from ShannonC7/SmallPowers.lean."""
    text = path.read_text(encoding="utf-8")
    m = re.search(rf"def\s+{re.escape(name)}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n(?:def|theorem|end|private|#)|\Z)", text, re.S)
    if not m:
        raise ValueError(f"Could not locate {name} in {path}")
    body = m.group(1)
    tokens = re.findall(r"\.node|\.leaf|\.empty", body)
    pos = 0

    def parse(prefix: tuple[int, ...], out: list[tuple[int, ...]]) -> None:
        nonlocal pos
        tok = tokens[pos]
        pos += 1
        if tok == ".empty":
            return
        if tok == ".leaf":
            out.append(prefix)
            return
        for c in range(7):
            parse(prefix + (c,), out)

    pts: list[tuple[int, ...]] = []
    parse((), pts)
    if pos != len(tokens):
        raise ValueError(f"Trailing tokens parsing {name}: {pos} vs {len(tokens)}")
    return np.asarray(pts, dtype=np.int64)


def verify_independent_set(pts: np.ndarray) -> dict:
    """Exact verification: range [0,6], zero duplicates, zero C_7^{\\boxtimes d} conflicts."""
    pts = np.asarray(pts, dtype=np.int64)
    M, d = pts.shape
    in_range = bool(np.all((pts >= 0) & (pts < 7)))
    powers = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
    codes = pts @ powers
    n_unique = int(len(np.unique(codes)))
    duplicates = M - n_unique
    conflicts = 0
    for i in range(0, M, 256):
        block = pts[i : i + 256]
        diff = np.abs(block[:, None, :] - pts[None, :, :])
        dist = np.minimum(diff, 7 - diff)
        adj = np.all(dist <= 1, axis=2)
        rows = np.arange(block.shape[0])
        adj[rows, i + rows] = False
        conflicts += int(adj.sum())
    assert conflicts % 2 == 0
    conflicts //= 2
    ok = in_range and duplicates == 0 and conflicts == 0
    if not ok:
        raise AssertionError(f"INVALID IS: M={M}, in_range={in_range}, dup={duplicates}, conflicts={conflicts}")
    return {"valid": ok, "M": int(M), "d": int(d), "duplicates": duplicates, "conflicts": conflicts}


def save_witness(path: Path, pts: np.ndarray) -> None:
    # Sort lexicographically for deterministic output
    order = np.lexsort([pts[:, k] for k in range(pts.shape[1] - 1, -1, -1)])
    pts_s = pts[order]
    with path.open("w", encoding="utf-8") as f:
        for row in pts_s:
            f.write(" ".join(str(int(x)) for x in row) + "\n")


def gf7_rank(mat: np.ndarray) -> int:
    if len(mat) == 0:
        return 0
    A = (np.asarray(mat, dtype=np.int64) % 7).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def function_graph_coords(pts: np.ndarray) -> list[int]:
    M, d = pts.shape
    out = []
    powers = (7 ** np.arange(d - 2, -1, -1, dtype=np.int64))
    for c in range(d):
        others = np.delete(pts, c, axis=1)
        codes = others @ powers
        if len(np.unique(codes)) == M:
            out.append(c)
    return out


# Precompute global 7D masks once
_COORDS_7D = np.indices((7,) * D, dtype=np.int8)
_B_WEIGHT_7D = ((_COORDS_7D == 3) | (_COORDS_7D == 4)).sum(axis=0).astype(np.int8)
_NON_DC_7D = np.ones((7,) * D, dtype=bool)
_NON_DC_7D[(0,) * D] = False
_B1_MASK_7D = _B_WEIGHT_7D == 1
_B0_MASK_7D = _B_WEIGHT_7D == 0
_B2_MASK_7D = _B_WEIGHT_7D == 2
_B12_MASK_7D = (_B_WEIGHT_7D == 1) | (_B_WEIGHT_7D == 2)
_PERM_FOLD = [1, 6, 2, 5, 3, 4]
_AXES_FOLD = list(range(0, 2 * D, 2)) + list(range(1, 2 * D, 2))


def fft_profile_7d(name: str, pts: np.ndarray, extra: dict | None = None) -> dict:
    """Compute exact 7D FFT / Bohr / rank / additive-energy / chiral profile."""
    ver = verify_independent_set(pts)
    M = ver["M"]
    ind = np.zeros((7,) * D, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    F = np.fft.fftn(ind) / M
    P = F.real * F.real + F.imag * F.imag
    absF = np.sqrt(P)
    absF_nondc = absF.copy()
    absF_nondc[(0,) * D] = 0.0

    tot_nondc = float(P[_NON_DC_7D].sum())
    expected_tot = (N / M) - 1.0
    assert abs(tot_nondc - expected_tot) < 1e-9, f"Parseval mismatch: {tot_nondc} vs {expected_tot}"

    b_share = {f"b{k}": float(P[(_B_WEIGHT_7D == k) & _NON_DC_7D].sum()) / tot_nondc for k in range(D + 1)}
    max_abs = float(absF_nondc.max())
    idx_max = [int(x) for x in np.unravel_index(int(np.argmax(absF_nondc)), absF_nondc.shape)]
    absF_b1 = np.where(_B1_MASK_7D, absF, 0.0)
    max_b1 = float(absF_b1.max())
    idx_max_b1 = [int(x) for x in np.unravel_index(int(np.argmax(absF_b1)), absF_b1.shape)]

    # Exact RMS baseline on non-DC modes
    rms_nondc = math.sqrt(tot_nondc / (N - 1))

    # Additive energy ratios: sum_chi |F(chi)|^4 = E_add * 7^d / M^4
    e_add_vs_rand = float((P * P).sum())
    l4_nondc = float((P[_NON_DC_7D] ** 2).sum())
    l8_nondc = float((P[_NON_DC_7D] ** 4).sum())

    # Heavy-mode counts and GF(7) ranks across thresholds
    thresholds = (0.15, 0.20, 0.25, 0.30, 0.40, 0.50)
    ranks = {}
    for th in thresholds:
        pts_all = np.argwhere(absF_nondc >= th)
        pts_b1 = np.argwhere(absF_b1 >= th)
        ranks[f"ge_{th:.2f}"] = {
            "all_count": int(len(pts_all)),
            "all_rank": gf7_rank(pts_all),
            "b1_count": int(len(pts_b1)),
            "b1_rank": gf7_rank(pts_b1),
        }

    # Best-3-consecutive-coset concentration along max non-DC mode and max b=1 mode
    def coset_stats(vec: list[int]) -> dict:
        proj = (pts @ np.asarray(vec, dtype=np.int64)) % 7
        hist = [int(x) for x in np.bincount(proj, minlength=7)]
        best3 = max(hist[k] + hist[(k + 1) % 7] + hist[(k + 2) % 7] for k in range(7))
        return {"chi": vec, "hist": hist, "best3": best3, "best3_frac": best3 / M}

    # Exact chiral concentration on full-support frequencies
    P_re = P
    for ax in range(D):
        P_re = np.take(P_re, _PERM_FOLD, axis=ax)
    P_grp = np.transpose(P_re.reshape((3, 2) * D), _AXES_FOLD).reshape(3 ** D, 2 ** D)
    prof_sum = P_grp.sum(axis=1)
    prof_max = P_grp.max(axis=1)
    chiral_conc = float((prof_max * (prof_sum > 0)).sum() / (prof_sum.sum() / (2 ** D)))

    # Top 10 non-DC frequencies (dedup by keeping one of {chi, -chi})
    flat_idx = np.argpartition(absF_nondc.ravel(), -40)[-40:]
    flat_idx = flat_idx[np.argsort(absF_nondc.ravel()[flat_idx])[::-1]]
    top_modes = []
    seen = set()
    for fi in flat_idx:
        chi = tuple(int(x) for x in np.unravel_index(int(fi), absF_nondc.shape))
        neg = tuple((7 - c) % 7 for c in chi)
        key = min(chi, neg)
        if key in seen:
            continue
        seen.add(key)
        top_modes.append({
            "chi": list(chi),
            "abs_xhat": float(absF_nondc[chi]),
            "b": int(_B_WEIGHT_7D[chi]),
            "support": int(sum(1 for c in chi if c != 0)),
        })
        if len(top_modes) == 10:
            break

    # Mean-subtracted support-restricted max|xhat| on eta != 0 blocks not needed generally,
    # also measure effective rank of heavy-mode power (Shannon entropy of normalized P_nondc)
    p_norm = P[_NON_DC_7D] / tot_nondc
    nz = p_norm[p_norm > 0]
    spec_entropy = float(-np.sum(nz * np.log(nz)))
    eff_modes = float(math.exp(spec_entropy))

    func_coords = function_graph_coords(pts)
    rec = {
        "name": name,
        "M": M,
        "M_per_dim": M ** (1.0 / D),
        "ratio_to_vartheta": (M ** (1.0 / D)) / VARTHETA_C7,
        "valid": ver["valid"],
        "conflicts": ver["conflicts"],
        "duplicates": ver["duplicates"],
        "is_function_graph": len(func_coords) > 0,
        "function_coords": func_coords,
        "max_abs_xhat": max_abs,
        "max_abs_xhat_mode": idx_max,
        "max_over_rms": max_abs / rms_nondc,
        "max_abs_b1": max_b1,
        "max_b1_mode": idx_max_b1,
        "rms_nondc": rms_nondc,
        "sum_P_nondc": tot_nondc,
        "B0_share": b_share["b0"],
        "B0_vs_random_5_7_pow7": b_share["b0"] / ((5.0 / 7.0) ** D),
        "b_share": b_share,
        "E_add_vs_rand": e_add_vs_rand,
        "L4_nondc": l4_nondc,
        "L8_nondc": l8_nondc,
        "spectral_eff_modes": eff_modes,
        "spectral_eff_frac": eff_modes / (N - 1),
        "chiral_conc": chiral_conc,
        "coset_max_mode": coset_stats(idx_max),
        "coset_max_b1": coset_stats(idx_max_b1),
        "heavy_mode_ranks": ranks,
        "top_10_modes": top_modes,
    }
    if extra:
        rec["notes"] = extra
    return rec


def print_summary(rec: dict) -> None:
    r20 = rec["heavy_mode_ranks"]["ge_0.20"]
    r30 = rec["heavy_mode_ranks"]["ge_0.30"]
    print(
        f"[{rec['name']:24s}] M={rec['M']:4d} ({rec['M_per_dim']:.4f}/dim) func={str(rec['function_coords']):4s} | "
        f"max={rec['max_abs_xhat']:.4f} b1max={rec['max_abs_b1']:.4f} L4={rec['L4_nondc']:.4f} "
        f"Eadd={rec['E_add_vs_rand']:.3f} B0={100*rec['B0_share']:.2f}% b1={100*rec['b_share']['b1']:.2f}% "
        f"eff={rec['spectral_eff_modes']:.0f} rk30={r30['b1_rank']}/{r30['all_rank']} "
        f"rk20={r20['b1_rank']}/{r20['all_rank']} chir={rec['chiral_conc']:.2f}x",
        flush=True,
    )


def build_terms() -> np.ndarray:
    grid = np.indices((7,) * D, dtype=np.int16).reshape(D, -1).T
    dist = np.minimum(grid, 7 - grid)
    mask = np.all(dist <= 1, axis=1)
    offs = grid[mask]
    offs = offs[np.any(offs != 0, axis=1)].astype(np.int32)
    terms = np.empty((D, 7, len(offs)), dtype=np.int32)
    for c in range(D):
        for x in range(7):
            terms[c, x] = ((offs[:, c] + x) % 7) * int(POW7[c])
    return terms


def make_twisted_product(
    A: np.ndarray,
    B: np.ndarray,
    rng: np.random.Generator,
    allow_perm_sign: bool,
    n_opt_iters: int = 800,
) -> tuple[np.ndarray, list[dict]]:
    """Build U_{a in A} {a} x sigma_a(B) with sigma_a in D_14^k wr S_k.

    Optimizes fiber twists sigma_a to minimize max_{eta != 0} |xhat(xi, eta)|
    and L4 energy on eta != 0 blocks (exact analytic factorization!).
    Note: eta = 0 modes remain pinned to xhat_A(xi) by construction, giving
    guaranteed low-rank Bohr bias when A is small-dimensional.
    """
    mA, dA = A.shape
    mB, dB = B.shape
    assert dA + dB == D

    def sample_sigma() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        t = rng.integers(0, 7, size=dB, dtype=np.int64)
        if allow_perm_sign:
            perm = rng.permutation(dB)
            sign = rng.choice(np.array([1, 6], dtype=np.int64), size=dB)
        else:
            perm = np.arange(dB, dtype=np.int64)
            sign = np.ones(dB, dtype=np.int64)
        return t, perm, sign

    def apply_sigma(t: np.ndarray, perm: np.ndarray, sign: np.ndarray) -> np.ndarray:
        return (B[:, perm] * sign[None, :] + t[None, :]) % 7

    # For pure translations, optimize exact sum_eta |hat{B}(eta)|^p * |sum_a omega^{-(xi.a + eta.t_a)}|^p
    # For full twists, optimize directly via full 7D FFT of the assembled set!
    sigmas = [sample_sigma() for _ in range(mA)]

    def assemble(sigs: list[tuple[np.ndarray, np.ndarray, np.ndarray]]) -> np.ndarray:
        blocks = []
        for i in range(mA):
            a = np.broadcast_to(A[i], (mB, dA))
            b = apply_sigma(*sigs[i])
            blocks.append(np.concatenate([a, b], axis=1))
        return np.concatenate(blocks, axis=0)

    def eval_pts(pts: np.ndarray) -> tuple[float, float, float]:
        # Evaluate only on eta != 0 frequencies (since eta=0 is invariant under fiber twists!)
        ind = np.zeros((7,) * D, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        F = np.fft.fftn(ind) / (mA * mB)
        P = F.real * F.real + F.imag * F.imag
        # Mask out eta = 0
        sl = (slice(None),) * dA + (0,) * dB
        P_eta0 = P[sl].copy()
        P[sl] = 0.0
        mx = float(math.sqrt(P.max()))
        l8 = float((P ** 4).sum())
        l4 = float((P * P).sum())
        return mx, l4, l8

    # Fast exact scoring for translation-only mode (precompute B FFT once!)
    if not allow_perm_sign:
        indB = np.zeros((7,) * dB, dtype=np.float64)
        indB[tuple(B.T)] = 1.0
        FB = np.fft.fftn(indB) / mB
        PB = FB.real * FB.real + FB.imag * FB.imag
        PB[(0,) * dB] = 0.0
        # Keep top 400 non-DC frequencies of B (which dominate max|xhat|!)
        flat_b = np.argpartition(PB.ravel(), -400)[-400:]
        etas = np.array([np.unravel_index(int(k), PB.shape) for k in flat_b], dtype=np.int64)  # (K, dB)
        ampB = np.sqrt(PB.ravel()[flat_b])  # (K,)
        # All xi in Z_7^dA
        xis = np.indices((7,) * dA).reshape(dA, -1).T  # (7^dA, dA)
        omega = np.exp(-2j * np.pi * np.arange(7) / 7.0)
        # phase_xi[i, x] = omega[-(A[i] . xis[x]) mod 7]
        phase_A = omega[(A @ xis.T) % 7]  # (mA, 7^dA)
        ts = np.stack([s[0] for s in sigmas], axis=0)  # (mA, dB)
        # phase_t[i, k] = omega[(ts[i] . etas[k]) mod 7]
        phase_t = omega[(ts @ etas.T) % 7]  # (mA, K)
        # S[k, x] = sum_i phase_t[i, k] * phase_A[i, x] -> matrix mult!
        # |xhat(x, k)| = ampB[k] / mA * |S[k, x]|
        def fast_score(pt: np.ndarray) -> tuple[float, float]:
            S = (pt.T @ phase_A) / mA  # (K, 7^dA)
            mag = np.abs(S) * ampB[:, None]
            p4 = float((mag ** 4).sum())
            p8 = float((mag ** 8).sum())
            return float(mag.max()), p8 + 0.01 * p4

        cur_mx, cur_obj = fast_score(phase_t)
        best_ts = ts.copy()
        best_mx, best_obj = cur_mx, cur_obj
        for step in range(n_opt_iters):
            i = int(rng.integers(0, mA))
            new_t = rng.integers(0, 7, size=dB, dtype=np.int64)
            old_row = phase_t[i].copy()
            phase_t[i] = omega[(new_t @ etas.T) % 7]
            mx, obj = fast_score(phase_t)
            temp = 0.002 * (0.05 ** (step / max(1, n_opt_iters)))
            if obj <= cur_obj or rng.random() < math.exp(-(obj - cur_obj) / max(temp, 1e-12)):
                ts[i] = new_t
                cur_mx, cur_obj = mx, obj
                if obj < best_obj:
                    best_obj = obj
                    best_mx = mx
                    best_ts = ts.copy()
            else:
                phase_t[i] = old_row
        sigmas = [(best_ts[i], np.arange(dB, dtype=np.int64), np.ones(dB, dtype=np.int64)) for i in range(mA)]
        pts = assemble(sigmas)
    else:
        # Full D_14^dB wr S_dB twist: optimize using exact 7D FFT over eta != 0
        # For dB=4,5, precompute the B_sigma FFTs! Even better, use direct random restarts + hill climb
        pts = assemble(sigmas)
        best_sigs = [(t.copy(), p.copy(), s.copy()) for (t, p, s) in sigmas]
        cur_mx, cur_l4, cur_l8 = eval_pts(pts)
        best_score = cur_mx + 0.05 * cur_l4
        best_pts = pts
        # Precompute per-fiber block contribution with fast 7D FFT
        ind = np.zeros((7,) * D, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        cur_F = np.fft.fftn(ind) / (mA * mB)
        sl_eta0 = (slice(None),) * dA + (0,) * dB
        # Exact single-fiber FFT update: changing fiber i only changes a 1-slice along A[i]!
        # Because A[i] is fixed, Delta_F(xi, eta) = omega^{-(xi.A[i])} * (F_new(eta) - F_old(eta)) / mA!
        # That takes only ONE dB-dim FFT (~0.1 ms!) instead of a 7D FFT (~25 ms)!
        omega = np.exp(-2j * np.pi * np.arange(7) / 7.0)
        xis = np.indices((7,) * dA).reshape(dA, -1).T  # (7^dA, dA)
        phase_A = omega[(A @ xis.T) % 7].reshape((mA,) + (7,) * dA)  # (mA, 7, ..., 7)

        def fiber_fft(t: np.ndarray, perm: np.ndarray, sign: np.ndarray) -> np.ndarray:
            arr = np.zeros((7,) * dB, dtype=np.float64)
            bb = apply_sigma(t, perm, sign)
            arr[tuple(bb.T)] = 1.0
            return np.fft.fftn(arr) / mB

        f_ffts = [fiber_fft(*s) for s in sigmas]
        # Reconstruct cur_F cleanly
        cur_F = np.zeros((7,) * D, dtype=np.complex128)
        for i in range(mA):
            cur_F += (phase_A[i].reshape((7,) * dA + (1,) * dB) * f_ffts[i].reshape((1,) * dA + (7,) * dB)) / mA

        def score_F(Fm: np.ndarray) -> tuple[float, float, float]:
            P = Fm.real * Fm.real + Fm.imag * Fm.imag
            P_tmp = P.copy()
            P_tmp[sl_eta0] = 0.0
            mx = float(math.sqrt(P_tmp.max()))
            l4 = float((P_tmp * P_tmp).sum())
            return mx, l4, mx + 0.02 * l4

        # Fast path: only score on top-256? No, 7^7 float ops is 3ms, so 200 iters = 0.6s!
        # Do 150 random-twist + coordinate-descent moves
        cur_mx, cur_l4, cur_sc = score_F(cur_F)
        best_sc = cur_sc
        for step in range(n_opt_iters):
            i = int(rng.integers(0, mA))
            # half pure translation tweaks, half full automorphism tweaks
            if rng.random() < 0.5:
                cand = sample_sigma()
            else:
                new_t = rng.integers(0, 7, size=dB, dtype=np.int64)
                cand = (new_t, sigmas[i][1].copy(), sigmas[i][2].copy())
            new_f = fiber_fft(*cand)
            delta = (phase_A[i].reshape((7,) * dA + (1,) * dB) * (new_f - f_ffts[i]).reshape((1,) * dA + (7,) * dB)) / mA
            cand_F = cur_F + delta
            mx, l4, sc = score_F(cand_F)
            if sc < cur_sc:
                sigmas[i] = cand
                f_ffts[i] = new_f
                cur_F = cand_F
                cur_mx, cur_l4, cur_sc = mx, l4, sc
                if sc < best_sc:
                    best_sc = sc
                    best_sigs = [(t.copy(), p.copy(), s.copy()) for (t, p, s) in sigmas]
        pts = assemble(best_sigs)
        sigmas = best_sigs

    meta_sigs = [
        {"t": [int(x) for x in t], "perm": [int(x) for x in p], "sign": [int(x) for x in s]}
        for (t, p, s) in sigmas
    ]
    return pts, meta_sigs


def check_free_and_12_expansions(pts: np.ndarray, terms: np.ndarray, max_check: int = 200) -> dict:
    """Check if an independent set has any 0->1 free vertices or simple (1,2) swaps."""
    occ = np.zeros(N, dtype=np.int8)
    deg = np.zeros(N, dtype=np.int16)
    idx_list = (pts @ POW7).astype(np.int32)
    for row, u in zip(pts, idx_list):
        occ[u] = 1
        nbr = terms[0, row[0]] + terms[1, row[1]] + terms[2, row[2]] + terms[3, row[3]] + terms[4, row[4]] + terms[5, row[5]] + terms[6, row[6]]
        deg[nbr] += 1
    free0 = int(np.sum((occ == 0) & (deg == 0)))
    # Check (1,2) expansions across up to max_check vertices
    found_12 = 0
    for row, u in zip(pts[:max_check], idx_list[:max_check]):
        nbr = terms[0, row[0]] + terms[1, row[1]] + terms[2, row[2]] + terms[3, row[3]] + terms[4, row[4]] + terms[5, row[5]] + terms[6, row[6]]
        cands = nbr[(occ[nbr] == 0) & (deg[nbr] == 1)]
        if len(cands) >= 2:
            # decode cands
            cc = np.empty((len(cands), D), dtype=np.int32)
            tmp = cands.copy()
            for k in range(D - 1, -1, -1):
                cc[:, k] = tmp % 7
                tmp //= 7
            # check if any pair is non-adjacent
            diff = np.abs(cc[:, None, :] - cc[None, :, :])
            dist = np.minimum(diff, 7 - diff)
            non_adj = np.any(dist >= 2, axis=2)
            if np.any(np.triu(non_adj, k=1)):
                found_12 += 1
    return {"free_0_to_1": free0, "checked_vertices": int(min(max_check, len(pts))), "vertices_with_1_to_2_expansion": found_12}


def flatten_sa(
    name: str,
    start_pts: np.ndarray,
    terms: np.ndarray,
    rng: np.random.Generator,
    n_iters: int = 12000,
    K_track: int = 1024,
    refresh_every: int = 200,
    objective: str = "l8_mix",
    t_start: float = 0.01,
    t_end: float = 1e-5,
) -> tuple[np.ndarray, dict]:
    """Neutral 1<->1 swap SA with opportunistic 0->1 / 1->2 expansion.

    Tracks the top-K non-DC Fourier modes (refreshed by exact 7D FFT every
    `refresh_every` accepted swaps) and updates tracked F(chi) exactly in
    O(K) per candidate swap.
    """
    t0 = time.time()
    pts = start_pts.astype(np.int32).copy()
    M = len(pts)

    occ = np.zeros(N, dtype=np.int8)
    deg = np.zeros(N, dtype=np.int16)
    sel_idx = (pts @ POW7).astype(np.int32).tolist()
    sel_coords = pts.tolist()

    def nbrs_of(c: list[int] | np.ndarray) -> np.ndarray:
        return (
            terms[0, c[0]] + terms[1, c[1]] + terms[2, c[2]] + terms[3, c[3]]
            + terms[4, c[4]] + terms[5, c[5]] + terms[6, c[6]]
        )

    for c, u in zip(sel_coords, sel_idx):
        occ[u] = 1
        deg[nbrs_of(c)] += 1

    # Check immediate free vertices
    omega = np.exp(-2j * np.pi * np.arange(7) / 7.0)
    def decode_idx(u: int) -> list[int]:
        out = [0] * D
        for k in range(D - 1, -1, -1):
            out[k] = u % 7
            u //= 7
        return out

    # Tracked frequencies
    chis = np.empty((K_track, D), dtype=np.int32)
    F_tr = np.empty(K_track, dtype=np.complex128)
    full_max_hist = []
    full_l4_hist = []
    cur_full_max = 1.0
    cur_full_l4 = 1e9
    best_full_max = 1e9
    best_full_l4 = 1e9
    best_pts = start_pts.copy()
    best_M = M
    expansions = 0

    # Precompute exp table lookup helper: given mode matrix chis (K, D) and coord c (D,)
    def mode_phase(c: list[int] | np.ndarray) -> np.ndarray:
        dot = (chis @ np.asarray(c, dtype=np.int32)) % 7
        return omega[dot]

    def refresh_tracked() -> float:
        nonlocal chis, F_tr, cur_full_max, cur_full_l4, best_full_max, best_full_l4, best_pts, best_M
        arr = np.zeros((7,) * D, dtype=np.float64)
        sc = np.asarray(sel_coords, dtype=np.int64)
        arr[tuple(sc.T)] = 1.0
        F = np.fft.fftn(arr) / len(sel_coords)
        P = F.real * F.real + F.imag * F.imag
        P[(0,) * D] = 0.0
        cur_full_max = float(math.sqrt(P.max()))
        cur_full_l4 = float((P * P).sum())
        full_max_hist.append(cur_full_max)
        full_l4_hist.append(cur_full_l4)
        cur_M = len(sel_coords)
        # Keep best by (M descending, max_abs ascending)
        if cur_M > best_M or (cur_M == best_M and cur_full_max < best_full_max):
            best_M = cur_M
            best_full_max = cur_full_max
            best_full_l4 = cur_full_l4
            best_pts = sc.copy()
        # Pick top K_track frequencies (note: F is conjugate-symmetric; include both or half)
        # Picking top K_track by power directly keeps exact tracking of the worst modes
        flat = np.argpartition(P.ravel(), -K_track)[-K_track:]
        flat = flat[np.argsort(P.ravel()[flat])[::-1]]
        chis = np.empty((K_track, D), dtype=np.int32)
        tmp = flat.copy()
        for k in range(D - 1, -1, -1):
            chis[:, k] = tmp % 7
            tmp //= 7
        F_tr = F.ravel()[flat].copy()
        return score_vec(F_tr)

    def score_vec(Fv: np.ndarray) -> float:
        p2 = Fv.real * Fv.real + Fv.imag * Fv.imag
        if objective == "l8_mix":
            return float(np.sum(p2 ** 4) * 100.0 + np.sum(p2 * p2) * 0.5)
        if objective == "l12_max":
            return float(np.max(p2) * 10.0 + np.sum(p2 ** 6) * 500.0)
        return float(np.sum(p2 * p2))

    cur_obj = refresh_tracked()
    init_max = cur_full_max
    init_l4 = cur_full_l4
    accepted = 0
    since_refresh = 0

    for it in range(n_iters):
        cur_M = len(sel_idx)
        pos = int(rng.integers(0, cur_M))
        u = sel_idx[pos]
        cu = sel_coords[pos]
        nbr = nbrs_of(cu)
        # Candidates v adjacent to u with deg[v] == 1 (only blocked by u!) plus any deg[v] == 0
        cands = nbr[(occ[nbr] == 0) & (deg[nbr] == 1)]
        if len(cands) == 0:
            continue
        # Opportunistic 1->2 expansion check when >= 2 candidates exist!
        if len(cands) >= 2 and len(cands) <= 64:
            cc = np.empty((len(cands), D), dtype=np.int32)
            tmp = cands.copy()
            for k in range(D - 1, -1, -1):
                cc[:, k] = tmp % 7
                tmp //= 7
            diff = np.abs(cc[:, None, :] - cc[None, :, :])
            dist = np.minimum(diff, 7 - diff)
            non_adj = np.triu(np.any(dist >= 2, axis=2), k=1)
            pairs = np.argwhere(non_adj)
            if len(pairs) > 0:
                a_i, b_i = int(pairs[0, 0]), int(pairs[0, 1])
                va, vb = int(cands[a_i]), int(cands[b_i])
                cva, cvb = decode_idx(va), decode_idx(vb)
                # Remove u, add va and vb!
                occ[u] = 0
                deg[nbr] -= 1
                occ[va] = 1
                deg[nbrs_of(cva)] += 1
                occ[vb] = 1
                deg[nbrs_of(cvb)] += 1
                sel_idx[pos] = va
                sel_coords[pos] = cva
                sel_idx.append(vb)
                sel_coords.append(cvb)
                expansions += 1
                accepted += 1
                cur_obj = refresh_tracked()
                since_refresh = 0
                continue

        # Also check if we can do a swap (u -> v) chosen from up to 4 candidates (greedy/SA)
        # First compute phase(cu)
        ph_u = mode_phase(cu)
        n_try = min(len(cands), 4)
        pick_idx = rng.choice(len(cands), size=n_try, replace=False) if len(cands) > n_try else np.arange(len(cands))
        best_v = -1
        best_cv = None
        best_newF = None
        best_newObj = 1e18
        inv_M = 1.0 / cur_M
        for pi in pick_idx:
            v = int(cands[pi])
            cv = decode_idx(v)
            ph_v = mode_phase(cv)
            newF = F_tr + (ph_v - ph_u) * inv_M
            sc = score_vec(newF)
            if sc < best_newObj:
                best_newObj = sc
                best_v = v
                best_cv = cv
                best_newF = newF
        if best_v < 0:
            continue
        frac = it / max(1, n_iters - 1)
        temp = t_start * ((t_end / t_start) ** frac)
        delta = best_newObj - cur_obj
        if delta <= 0.0 or rng.random() < math.exp(-delta / max(temp, 1e-12)):
            # Execute exact swap u -> best_v
            occ[u] = 0
            deg[nbr] -= 1
            occ[best_v] = 1
            deg[nbrs_of(best_cv)] += 1
            sel_idx[pos] = best_v
            sel_coords[pos] = best_cv
            F_tr = best_newF
            cur_obj = best_newObj
            accepted += 1
            since_refresh += 1
            # Check for any newly free (deg == 0) vertex among nbr!
            free_now = nbr[(occ[nbr] == 0) & (deg[nbr] == 0)]
            if len(free_now) > 0:
                vf = int(free_now[0])
                cvf = decode_idx(vf)
                occ[vf] = 1
                deg[nbrs_of(cvf)] += 1
                sel_idx.append(vf)
                sel_coords.append(cvf)
                expansions += 1
                cur_obj = refresh_tracked()
                since_refresh = 0
            elif since_refresh >= refresh_every:
                cur_obj = refresh_tracked()
                since_refresh = 0

    refresh_tracked()
    verify_independent_set(best_pts)
    dt = time.time() - t0
    stats = {
        "name": name,
        "elapsed_sec": round(dt, 2),
        "n_iters": n_iters,
        "accepted_swaps": accepted,
        "expansions_achieved": expansions,
        "start_M": int(M),
        "best_M": int(best_M),
        "init_max_xhat": init_max,
        "best_max_xhat": best_full_max,
        "init_L4_nondc": init_l4,
        "best_L4_nondc": best_full_l4,
        "n_refreshes": len(full_max_hist),
        "max_xhat_trajectory_sample": [round(x, 5) for x in full_max_hist[:: max(1, len(full_max_hist) // 12)]],
    }
    print(
        f"  SA [{name}] {dt:.1f}s | acc={accepted}/{n_iters} exp={expansions} "
        f"M:{M}->{best_M} max:{init_max:.4f}->{best_full_max:.4f} L4:{init_l4:.3f}->{best_full_l4:.3f}",
        flush=True,
    )
    return best_pts, stats


def rank1_bohr_slice_greedy(chi: list[int], width: int, terms: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Fast randomized greedy packing inside a 1D Bohr slice {x : chi.x mod 7 in [0, width-1]}."""
    c_arr = np.asarray(chi, dtype=np.int32)
    # Build allowed mask vectorized
    grid = _COORDS_7D.reshape(D, -1).T.astype(np.int32)
    proj = (grid @ c_arr) % 7
    allowed = np.flatnonzero(proj < width)
    rng.shuffle(allowed)
    occ = np.zeros(N, dtype=np.int8)
    deg = np.zeros(N, dtype=np.int16)
    chosen = []
    # Check each allowed vertex
    for u in allowed:
        if deg[u] == 0:
            cu = [0] * D
            tmp = int(u)
            for k in range(D - 1, -1, -1):
                cu[k] = tmp % 7
                tmp //= 7
            occ[u] = 1
            nbr = (
                terms[0, cu[0]] + terms[1, cu[1]] + terms[2, cu[2]] + terms[3, cu[3]]
                + terms[4, cu[4]] + terms[5, cu[5]] + terms[6, cu[6]]
            )
            deg[nbr] += 1
            chosen.append(cu)
    return np.asarray(chosen, dtype=np.int64)


def main() -> None:
    t_start = time.time()
    rng = np.random.default_rng(20261220)
    print("=== p4_w05: Flat-spectrum / low-rank-Bohr probe d=7 ===", flush=True)

    # Load base codes (read-only)
    A10 = np.asarray([[0, 0], [2, 0], [4, 6], [6, 5], [1, 5], [3, 4], [5, 3], [0, 3], [2, 2], [4, 1]], dtype=np.int64)
    A33 = parse_lean_trie(PATH_SMALL_POWERS_LEAN, "c7Pow3Trie", 3)
    B108 = load_json_witness(PATH_D4_108)
    B367 = load_json_witness(PATH_D5_367)
    W3670 = load_txt_witness(PATH_D7_3670)
    W3686 = load_txt_witness(PATH_D7_3686)

    for lbl, arr, exp_m in [("A10", A10, 10), ("A33", A33, 33), ("B108", B108, 108), ("B367", B367, 367), ("W3670", W3670, 3670), ("W3686", W3686, 3686)]:
        v = verify_independent_set(arr)
        assert v["M"] == exp_m, f"{lbl} size {v['M']} != {exp_m}"
    print("Base codes loaded and verified (A10, A33, B108, B367, W3670, W3686).", flush=True)

    terms = build_terms()
    profiles: list[dict] = []
    sa_logs: list[dict] = []
    expansion_checks: dict[str, dict] = {}

    # --- 1. Untwisted baselines ---
    P_10x367 = np.concatenate(
        [np.concatenate([np.broadcast_to(A10[i], (len(B367), 2)), B367], axis=1) for i in range(len(A10))],
        axis=0,
    )
    P_33x108 = np.concatenate(
        [np.concatenate([np.broadcast_to(A33[i], (len(B108), 3)), B108], axis=1) for i in range(len(A33))],
        axis=0,
    )

    print("\n--- Benchmarks & Untwisted Products ---", flush=True)
    for name, pts, note in [
        ("d7_3670_func", W3670, {"source": "staged cycle2 witness_wa_c2_d7_func_from3670.txt"}),
        ("d7_3686", W3686, {"source": "staged cycle2 witness_wa_c2_d7_from3686.txt"}),
        ("prod_10x367_3670", P_10x367, {"source": "untwisted A10 x B367"}),
        ("prod_33x108_3564", P_33x108, {"source": "untwisted A33 (Lean c7Pow3Trie) x B108"}),
    ]:
        rec = fft_profile_7d(name, pts, note)
        print_summary(rec)
        profiles.append(rec)

    # --- 2. Automorphism-twisted non-function-graph products ---
    print("\n--- Twisted / Keyed-Flat Products (C_7 analogue of c5_nonlinear_keyed_flat_4d) ---", flush=True)
    T_10x367_tr, _ = make_twisted_product(A10, B367, rng, allow_perm_sign=False, n_opt_iters=1500)
    T_10x367_full, _ = make_twisted_product(A10, B367, rng, allow_perm_sign=True, n_opt_iters=250)
    T_33x108_tr, _ = make_twisted_product(A33, B108, rng, allow_perm_sign=False, n_opt_iters=2000)
    T_33x108_full, _ = make_twisted_product(A33, B108, rng, allow_perm_sign=True, n_opt_iters=300)

    for name, pts, note in [
        ("twist_10x367_trans_3670", T_10x367_tr, {"construction": "U_{a in A10} {a} x (B367 + t(a))"}),
        ("twist_10x367_full_3670", T_10x367_full, {"construction": "U_{a in A10} {a} x sigma_a(B367), sigma_a in D14^5 wr S5"}),
        ("twist_33x108_trans_3564", T_33x108_tr, {"construction": "U_{a in A33} {a} x (B108 + t(a))"}),
        ("twist_33x108_full_3564", T_33x108_full, {"construction": "U_{a in A33} {a} x sigma_a(B108), sigma_a in D14^4 wr S4"}),
    ]:
        rec = fft_profile_7d(name, pts, note)
        print_summary(rec)
        profiles.append(rec)
        exp_chk = check_free_and_12_expansions(pts, terms, max_check=300)
        expansion_checks[name] = exp_chk
        print(f"    expansion check: {exp_chk}", flush=True)

    # Save low-rank twisted non-function-graph witnesses
    save_witness(OUT_DIR / "witness_lowrank_twist_3670.txt", T_10x367_full)
    save_witness(OUT_DIR / "witness_lowrank_twist_3564.txt", T_33x108_full)

    # Also measure eta != 0 max|xhat| explicitly for twisted products!
    def max_eta_nonzero(pts: np.ndarray, dA: int) -> float:
        ind = np.zeros((7,) * D, dtype=np.float64)
        ind[tuple(pts.T)] = 1.0
        F = np.fft.fftn(ind) / len(pts)
        P = F.real * F.real + F.imag * F.imag
        P[(slice(None),) * dA + (0,) * (D - dA)] = 0.0
        return float(math.sqrt(P.max()))

    eta_nonzero_stats = {
        "prod_10x367_3670": max_eta_nonzero(P_10x367, 2),
        "twist_10x367_trans_3670": max_eta_nonzero(T_10x367_tr, 2),
        "twist_10x367_full_3670": max_eta_nonzero(T_10x367_full, 2),
        "prod_33x108_3564": max_eta_nonzero(P_33x108, 3),
        "twist_33x108_trans_3564": max_eta_nonzero(T_33x108_tr, 3),
        "twist_33x108_full_3564": max_eta_nonzero(T_33x108_full, 3),
    }
    print("\nMax |xhat(xi, eta)| restricted to eta != 0:", {k: round(v, 4) for k, v in eta_nonzero_stats.items()}, flush=True)

    # --- 3. Direct Fourier-Flattening Neutral-Swap SA ---
    print("\n--- Direct Fourier-Flattening Neutral-Swap SA (1<->1 + opportunistic expansion) ---", flush=True)
    F_3686, log_3686 = flatten_sa("flat_from_3686", W3686, terms, rng, n_iters=14000, K_track=1024, refresh_every=200, objective="l8_mix", t_start=0.02, t_end=1e-5)
    F_3670_tw, log_3670_tw = flatten_sa("flat_from_twist3670", T_10x367_full, terms, rng, n_iters=16000, K_track=1024, refresh_every=200, objective="l8_mix", t_start=0.03, t_end=1e-5)
    F_3670_fn, log_3670_fn = flatten_sa("flat_from_3670_func", W3670, terms, rng, n_iters=14000, K_track=1024, refresh_every=200, objective="l8_mix", t_start=0.02, t_end=1e-5)
    F_3564_tw, log_3564_tw = flatten_sa("flat_from_twist3564", T_33x108_full, terms, rng, n_iters=18000, K_track=1024, refresh_every=200, objective="l8_mix", t_start=0.04, t_end=1e-5)

    sa_logs = [log_3686, log_3670_tw, log_3670_fn, log_3564_tw]
    for name, pts, note in [
        ("flat_from_3686", F_3686, {"start": "d7_3686", "method": "1<->1 neutral-swap Fourier-flattening SA"}),
        ("flat_from_twist3670", F_3670_tw, {"start": "twist_10x367_full_3670", "method": "1<->1 neutral-swap Fourier-flattening SA"}),
        ("flat_from_3670_func", F_3670_fn, {"start": "d7_3670_func", "method": "1<->1 neutral-swap Fourier-flattening SA"}),
        ("flat_from_twist3564", F_3564_tw, {"start": "twist_33x108_full_3564", "method": "1<->1 neutral-swap Fourier-flattening SA"}),
    ]:
        rec = fft_profile_7d(name, pts, note)
        print_summary(rec)
        profiles.append(rec)

    # Save best flattened witnesses
    save_witness(OUT_DIR / "witness_best_flat_3686.txt", F_3686)
    # Pick flatter of F_3670_tw and F_3670_fn (preferring larger M if expanded)
    rec_tw = next(r for r in profiles if r["name"] == "flat_from_twist3670")
    rec_fn = next(r for r in profiles if r["name"] == "flat_from_3670_func")
    if (rec_tw["M"], -rec_tw["max_abs_xhat"]) >= (rec_fn["M"], -rec_fn["max_abs_xhat"]):
        best_3670_name, best_3670_pts = "flat_from_twist3670", F_3670_tw
    else:
        best_3670_name, best_3670_pts = "flat_from_3670_func", F_3670_fn
    save_witness(OUT_DIR / "witness_best_flat_3670.txt", best_3670_pts)
    save_witness(OUT_DIR / "witness_best_flat_3564.txt", F_3564_tw)

    # --- 4. Control: Pure rank-1 1D Bohr-slice greedy packing ---
    print("\n--- Control: Pure Rank-1 Bohr-Slice Greedy Packings ---", flush=True)
    bohr_pts_a = rank1_bohr_slice_greedy([1, 1, 1, 1, 1, 1, 3], 3, terms, rng)
    bohr_rec_a = fft_profile_7d("rank1_bohr_fullsup_w3", bohr_pts_a, {"chi": [1, 1, 1, 1, 1, 1, 3], "width": 3, "method": "single-pass greedy"})
    print_summary(bohr_rec_a)
    profiles.append(bohr_rec_a)

    # Also test exact baseline max|xhat| of pure A10 and A33
    ind2 = np.zeros((7, 7), dtype=np.float64)
    ind2[tuple(A10.T)] = 1.0
    F2 = np.abs(np.fft.fftn(ind2) / len(A10))
    F2[0, 0] = 0.0
    ind3 = np.zeros((7, 7, 7), dtype=np.float64)
    ind3[tuple(A33.T)] = 1.0
    F3 = np.abs(np.fft.fftn(ind3) / len(A33))
    F3[0, 0, 0] = 0.0
    ind4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    ind4[tuple(B108.T)] = 1.0
    F4 = np.abs(np.fft.fftn(ind4) / len(B108))
    F4[0, 0, 0, 0] = 0.0
    ind5 = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    ind5[tuple(B367.T)] = 1.0
    F5 = np.abs(np.fft.fftn(ind5) / len(B367))
    F5[0, 0, 0, 0, 0] = 0.0

    # Save exact 7D summary JSON
    out = {
        "agent": "p4_w05",
        "pod": "pod4_witness",
        "runtime_seconds": round(time.time() - t_start, 2),
        "environment": {
            "python_numpy": np.__version__,
            "device": "CPU-only (CUDA_VISIBLE_DEVICES='')",
        },
        "constants": {
            "d": D,
            "N": N,
            "vartheta_C7": VARTHETA_C7,
            "benchmarks": {"prod_33x108": 3564, "staged_func": 3670, "staged_champion": 3686},
            "factor_max_abs_xhat": {
                "A10_d2": float(F2.max()),
                "A33_d3": float(F3.max()),
                "B108_d4": float(F4.max()),
                "B367_d5": float(F5.max()),
            },
        },
        "eta_nonzero_max_abs_xhat": eta_nonzero_stats,
        "expansion_checks_on_twisted_seeds": expansion_checks,
        "sa_logs": sa_logs,
        "saved_witnesses": {
            "witness_lowrank_twist_3670.txt": "twist_10x367_full_3670",
            "witness_lowrank_twist_3564.txt": "twist_33x108_full_3564",
            "witness_best_flat_3686.txt": "flat_from_3686",
            "witness_best_flat_3670.txt": best_3670_name,
            "witness_best_flat_3564.txt": "flat_from_twist3564",
        },
        "profiles": profiles,
    }
    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {out_path} in {out['runtime_seconds']:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
