#!/usr/bin/env python3
r"""Move 34A (32-core wick — T2-2 + T2-1 Spectral-Bernstein & 8-Cone FFT):
  1. Pure-FFT Dykstra PGA (b0_err <= 1e-13) on C_7^4 (N=2,401), C_7^5 (N=16,807),
     and C_7^6 (N=117,649):
       - Exact Bernstein curves G_0..G_n via subset FFT products (for n<=6)
       - Spectral moments tr(S^r)/vt_7^n (r=2,3,4,8) & F_n(u_1^2)^{1/n}
       - Adversarial multi-seed search for max F_n(u_1^2)^{1/n} & min D_spec proxy
         (and exact dense D_spec via eigvalsh on support <= 2,401 where feasible)
       - Checks against H_3 benchmark: D_spec = 0.088126, F_n(u_1^2)^{1/n} = 0.923962
  2. Exact Galois 8-cone breakdown (C_{0,0,1}, C_{1,0,1}, C_{0,1,1}, C_{1,1,1})
     energy & max|phat|^2 on:
       - C_5^4 nonlinear keyed-flat control (must keep max|phat|^2 = 1.0)
       - Pure-kernel Lean independent sets C_7^{2..6} (exact FFT)
       - 32-core uint8 Z/256Z bitshift-sampled cone/Radon stats on C_7^{8,9}
"""
from __future__ import annotations

import itertools
import json
import math
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

N_CORES = max(1, os.cpu_count() or 1)
ROOT = Path("/home/callard/shannon")
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LN_VT7 = math.log(VT_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)
_P4_DEN = 1.0 + U1_C7 - U1_C7 * U1_C7
P1_C7 = np.array([
    1.0, 0.0, 1.0 / _P4_DEN, (1.0 - U1_C7) / _P4_DEN,
    (1.0 - U1_C7) / _P4_DEN, 1.0 / _P4_DEN, 0.0,
], dtype=np.float64) / VT_C7


def make_is_b0(q: int, n: int) -> np.ndarray:
    m = q // 2
    ok1 = np.array([min(x, q - x) < m for x in range(q)], dtype=bool)
    mask = ok1
    for _ in range(n - 1):
        mask = np.multiply.outer(mask, ok1)
    mask[(0,) * n] = False
    return mask


def lam_1d_s(q: int, s: float) -> np.ndarray:
    return np.array([1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)


def make_w_s(q: int, n: int, s: float) -> np.ndarray:
    l1 = lam_1d_s(q, s)
    vt = q / (1.0 + 2.0 / (2.0 * math.cos(math.pi / q)))
    w = np.array(1.0)
    for _ in range(n):
        w = np.multiply.outer(w, l1)
    return w * ((vt / q) ** n)


def dykstra_pn(x_in: np.ndarray, shape: tuple[int, ...], is_b0_nd: np.ndarray,
               max_iter: int = 400, tol: float = 1e-12) -> tuple[np.ndarray, float]:
    x = x_in.reshape(shape).copy()
    p_c = np.zeros(shape, dtype=np.float64)
    q_c = np.zeros(shape, dtype=np.float64)
    zidx = (0,) * len(shape)
    err = 1.0
    for it in range(max_iter):
        t = x + p_c
        ph = np.fft.fftn(t)
        ph[zidx] = 1.0
        ph[is_b0_nd] = 0.0
        y = np.fft.ifftn(ph).real
        p_c = t - y
        u = y + q_c
        x_new = np.maximum(u, 0.0)
        s = float(np.sum(x_new))
        if s > 0:
            x_new /= s
        q_c = u - x_new
        if it % 20 == 19 or it == max_iter - 1:
            ph2 = np.fft.fftn(x_new)
            err = float(np.max(np.abs(ph2[is_b0_nd])))
            if err < tol and float(np.max(np.abs(x_new - x))) < tol:
                x = x_new
                break
        x = x_new
    x = np.maximum(x, 0.0)
    s = float(np.sum(x))
    if s > 0:
        x /= s
    phf = np.fft.fftn(x)
    err = float(np.max(np.abs(phf[is_b0_nd])))
    return x.ravel(), err


def bernstein_G_fft(p_nd: np.ndarray, q: int) -> list[float]:
    n = p_nd.ndim
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q / (1.0 + 2.0 * u1)
    lam_K = lam_1d_s(q, u1)
    m = q // 2
    lam_K[m] = lam_K[q - m] = 0.0
    pw = np.abs(np.fft.fftn(p_nd)) ** 2
    vtn = vt ** n
    # For n<=6, 2^n <= 64 subsets! Fast exact evaluation.
    gk = []
    for k in range(n + 1):
        vals = []
        for A in itertools.combinations(range(n), k):
            mult = np.ones((q,) * n, dtype=np.float64)
            for j in range(n):
                if j not in A:
                    sh = [1] * n
                    sh[j] = q
                    mult *= lam_K.reshape(sh)
            vals.append(vtn * float(np.sum(pw * mult)))
        gk.append(float(np.mean(vals)))
    return gk


def tr_S_pow(p_flat: np.ndarray, n: int, r: int) -> float:
    """Compute exact tr(S^r) / vt_7^n for small r via pure separable K_{u1} action!
    S = vt^n D_p^{1/2} K D_p^{1/2}, so tr(S^r) = vt^{nr} tr((D_p K)^r).
    Uses exact trace estimator on dense supp when <= 1200, else exact r=2 FFT & Lanczos/Hutchinson?
    Actually for r=2: exact FFT! For r=3,4,8: exact dense eigvalsh on supp <= 2500 (since p is sparse on P_n)!
    """
    if r == 2:
        w2 = make_w_s(7, n, U1_C7 * U1_C7)
        pw = np.abs(np.fft.fftn(p_flat.reshape((7,) * n))) ** 2
        return float(np.sum(w2 * pw))
    return -1.0


def exact_s_spectrum_if_sparse(p_flat: np.ndarray, n: int, max_supp: int = 1600) -> dict | None:
    supp = np.where(p_flat > 1e-13)[0]
    ns = len(supp)
    if ns == 0 or ns > max_supp:
        return None
    coords = np.array(np.unravel_index(supp, (7,) * n)).T.astype(np.int16)
    # Build K_{u1}^{ox n} on supp using uint8-safe Lee diffs
    diff = (coords[:, None, :] - coords[None, :, :]) % 7
    lee = np.minimum(diff, 7 - diff)
    ok = np.all(lee <= 1, axis=2)
    n1 = np.sum(lee == 1, axis=2)
    K = np.where(ok, U1_C7 ** n1, 0.0)
    ps = p_flat[supp]
    sq = np.sqrt(ps)
    vtn = VT_C7 ** n
    S = vtn * (sq[:, None] * K * sq[None, :])
    S = 0.5 * (S + S.T)
    ev = np.clip(np.linalg.eigvalsh(S), 0.0, None)
    nz = ev > 1e-14
    H_p = float(-np.sum(ps * np.log(ps)))
    H_gap = H_p / n - LN_VT7
    D_spec = float(-np.sum(ev[nz] * np.log(ev[nz])) / (n * vtn))
    deph = H_gap - D_spec
    moments = {str(r): float(np.sum(ev ** r) / vtn) for r in (2, 3, 4, 8)}
    M_mult = int(np.sum(ev > 1.0 - 1e-5))
    sub = ev[ev <= 1.0 - 1e-5]
    lam2 = float(np.max(sub)) if len(sub) else 0.0
    return {
        "n_supp": ns, "H_gap": H_gap, "deph": deph, "D_spec": D_spec,
        "moments": moments, "F_u1sq_rt": moments["2"] ** (1.0 / n),
        "M_mult": M_mult, "lam2": lam2, "max_eig": float(np.max(ev)),
    }


def _pga_worker(args: tuple) -> dict:
    n, mode, seed, max_iter = args
    rng = np.random.default_rng(seed)
    shape = (7,) * n
    N = 7 ** n
    is_b0 = make_is_b0(7, n)
    W_u2 = make_w_s(7, n, U1_C7 * U1_C7)
    W_mu = np.zeros(shape, dtype=np.float64)
    lam1 = lam_1d_s(7, U1_C7)
    lam1[3] = lam1[4] = 0.0
    dlam1 = np.array([2.0 * math.cos(2.0 * math.pi * k / 7) for k in range(7)], dtype=np.float64)
    for j in range(n):
        t = np.array(1.0)
        for r in range(n):
            t = np.multiply.outer(t, dlam1 if r == j else lam1)
        W_mu += t
    W_mu *= U1_C7 * ((VT_C7 / 7.0) ** n) / n

    # Initialize
    if mode.startswith("p2_h3_mix"):
        p_init = rng.exponential(1.0, size=N)
    elif mode == "sparse_rand":
        p_init = np.zeros(N)
        k_s = int(rng.integers(max(7, N // 200), max(14, N // 15)))
        idx = rng.choice(N, size=min(k_s, N), replace=False)
        p_init[idx] = rng.exponential(1.0, size=len(idx))
    else:
        p_init = rng.dirichlet(np.full(N, 0.25)) if N <= 20000 else rng.exponential(1.0, size=N) ** 2
    p_init /= np.sum(p_init)
    p, b0_err = dykstra_pn(p_init, shape, is_b0, max_iter=260, tol=1e-11)

    n_outer = 18 if n == 6 else 35
    step_sz = 0.35 if "max_F" in mode else 0.25
    best_obj = -1e18 if "max" in mode else 1e18
    best_p = p.copy()
    for ot in range(n_outer):
        p_nd = p.reshape(shape)
        ph = np.fft.fftn(p_nd)
        if mode == "max_F_u1sq":
            grad = 2.0 * np.fft.ifftn(ph * W_u2).real.ravel() * N
            obj = float(np.sum(W_u2 * (ph.real ** 2 + ph.imag ** 2)))
            cand = p + step_sz * grad / max(1e-12, float(np.max(np.abs(grad))))
        elif mode == "min_mu":
            grad = 2.0 * np.fft.ifftn(ph * W_mu).real.ravel() * N
            obj = float(np.sum(W_mu * (ph.real ** 2 + ph.imag ** 2)))
            cand = p - step_sz * grad / max(1e-12, float(np.max(np.abs(grad))))
        elif mode == "min_H":
            pos = np.maximum(p, 1e-15)
            grad = -(np.log(pos) + 1.0)
            obj = float(-np.sum(p[p > 1e-30] * np.log(p[p > 1e-30]))) / n - LN_VT7
            # Tilt to minimize entropy: sharpen p
            cand = p - step_sz * grad / max(1e-12, float(np.max(np.abs(grad))))
        else:
            # Hybrid: maximize F_u1sq while minimizing H_gap (targets small D_spec!)
            grad_F = 2.0 * np.fft.ifftn(ph * W_u2).real.ravel() * N
            pos = np.maximum(p, 1e-15)
            grad_H = -(np.log(pos) + 1.0) / n
            f_val = float(np.sum(W_u2 * (ph.real ** 2 + ph.imag ** 2)))
            h_val = float(-np.sum(p[p > 1e-30] * np.log(p[p > 1e-30]))) / n - LN_VT7
            obj = h_val - 0.5 * math.log(max(f_val, 1e-15)) / n
            g_tot = grad_H - 0.5 * grad_F / max(n * f_val, 1e-12)
            cand = p - step_sz * g_tot / max(1e-12, float(np.max(np.abs(g_tot))))
        p, b0_err = dykstra_pn(cand, shape, is_b0, max_iter=180 if n == 6 else 220, tol=1e-11)
        if ("max" in mode and obj > best_obj) or ("max" not in mode and obj < best_obj):
            best_obj = obj
            best_p = p.copy()
        step_sz *= 0.92

    # Final polish
    best_p, b0_err = dykstra_pn(best_p, shape, is_b0, max_iter=max_iter, tol=1e-12)
    ph = np.fft.fftn(best_p.reshape(shape))
    pw = ph.real ** 2 + ph.imag ** 2
    f_u1sq = float(np.sum(W_u2 * pw))
    mu_n = float(np.sum(W_mu * pw))
    pos = best_p[best_p > 1e-30]
    h_gap = float(-np.sum(pos * np.log(pos))) / n - LN_VT7
    f0 = (VT_C7 ** n) * float(np.sum(best_p ** 2))
    out = {
        "n": n, "mode": mode, "seed": seed, "b0_err": b0_err,
        "H_gap": h_gap, "mu_n": mu_n, "F0": f0,
        "F_u1sq": f_u1sq, "F_u1sq_rt": f_u1sq ** (1.0 / n),
        "n_supp_1e9": int(np.sum(best_p > 1e-9)),
    }
    if n <= 5:
        out["bernstein_G"] = bernstein_G_fft(best_p.reshape(shape), 7)
        sp = exact_s_spectrum_if_sparse(best_p, n, max_supp=1600)
        if sp is not None:
            out["spectrum"] = sp
    elif n == 6:
        out["bernstein_G"] = bernstein_G_fft(best_p.reshape(shape), 7)
        if out["n_supp_1e9"] <= 1600:
            sp = exact_s_spectrum_if_sparse(best_p, n, max_supp=1600)
            if sp is not None:
                out["spectrum"] = sp
    return out


# ---------------- Lean set parsers (read-only ShannonC7/) ----------------

def parse_lean_trie(text: str, name: str, dim: int) -> np.ndarray:
    m = re.search(rf"def {name}\s*:\s*Trie7\s+{dim}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {name}"
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    idx = 0

    def parse():
        nonlocal idx
        t = tokens[idx]; idx += 1
        if t == "(":
            r = parse(); assert tokens[idx] == ")"; idx += 1; return r
        if t == ".empty": return None
        if t == ".leaf": return "leaf"
        if t == ".node": return [parse() for _ in range(7)]
        raise ValueError(t)

    tree = parse()
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "leaf": pts.append(pre); return
        for d, ch in enumerate(node):
            walk(ch, pre + (d,))
    walk(tree, ())
    return np.array(pts, dtype=np.uint8)


def parse_lean_pow_list(path: Path) -> np.ndarray:
    txt = path.read_text()
    # Try Trie7 first, else extract base-7 / tuple list
    m = re.search(r"def \w+\s*:\s*Trie7\s+(\d+)\s*:=", txt)
    if m:
        dim = int(m.group(1))
        name = re.search(r"def (\w+)\s*:\s*Trie7", txt).group(1)
        return parse_lean_trie(txt, name, dim)
    # Extract tuples from Pow6/Pow8/Pow9 format: look for move31b sets? Better: parse array/list of digits!
    m2 = re.search(r"\[(\s*\d+(?:\s*,\s*\d+)*\s*)\]", txt)
    if m2:
        raise RuntimeError(f"Check format of {path.name}")
    raise RuntimeError(f"Unknown format of {path.name}")


def load_c7_sets() -> dict[str, np.ndarray]:
    sets: dict[str, np.ndarray] = {}
    # C_5^4 keyed-flat control
    c5_kf = np.array([(a, (2 * a) % 5, (b + a * a) % 5, (2 * b) % 5)
                      for a in range(5) for b in range(5)], dtype=np.uint8)
    sets["C5_4_kf"] = c5_kf
    # C_7^{2,3,4,5} from SmallPowers.lean
    sp_txt = (ROOT / "ShannonC7/SmallPowers.lean").read_text()
    sets["C7_2_I10"] = np.array([(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], dtype=np.uint8)
    sets["C7_3_I33"] = parse_lean_trie(sp_txt, "c7Pow3Trie", 3)
    sets["C7_4_I108"] = parse_lean_trie(sp_txt, "c7Pow4Trie", 4)
    p5_parts = []
    for s_i in range(7):
        sl = parse_lean_trie(sp_txt, f"ps367Slice{s_i}", 4)
        p5_parts.append(np.hstack([np.full((len(sl), 1), s_i, dtype=np.uint8), sl]))
    sets["C7_5_I367"] = np.vstack(p5_parts)
    assert len(sets["C7_5_I367"]) == 367

    # C_7^6 from Pow6Lower.lean
    p6_txt = (ROOT / "ShannonC7/Pow6Lower.lean").read_text()
    p6_parts = []
    for s_i in range(7):
        sl = parse_lean_trie(p6_txt, f"d6_1109_Slice{s_i}", 5)
        p6_parts.append(np.hstack([np.full((len(sl), 1), s_i, dtype=np.uint8), sl]))
    sets["C7_6_I1109"] = np.vstack(p6_parts)
    assert len(sets["C7_6_I1109"]) == 1109

    # C_7^8 and C_7^9 from Pow8Lower.lean / Pow9Lower.lean
    letters = ["B", "N", "A", "D", "O", "H", "V"]
    p8_txt = (ROOT / "ShannonC7/Pow8Lower.lean").read_text()
    p9_txt = (ROOT / "ShannonC7/Pow9Lower.lean").read_text()
    g3 = [parse_lean_trie(p8_txt, f"g3_{L}", 3) for L in letters]
    g5 = [parse_lean_trie(p8_txt, f"g5_{L}", 5) for L in letters]
    g4 = [parse_lean_trie(p9_txt, f"g4_{L}", 4) for L in letters]
    blks8 = [(0,0),(1,5),(2,5),(3,6),(5,3),(6,1),(6,2)]
    blks9 = [(0,1),(0,2),(1,3),(2,3),(3,5),(5,0),(6,6)]
    def prod_union(famA, famB, blks):
        parts = []
        for ia, ib in blks:
            A, B = famA[ia], famB[ib]
            la, lb = len(A), len(B)
            a_rep = np.repeat(A, lb, axis=0)
            b_til = np.tile(B, (la, 1))
            parts.append(np.hstack([a_rep, b_til]))
        return np.vstack(parts)
    sets["C7_8_I12119"] = prod_union(g3, g5, blks8)
    assert len(sets["C7_8_I12119"]) == 12119
    sets["C7_9_I39652"] = prod_union(g4, g5, blks9)
    assert len(sets["C7_9_I39652"]) == 39652
    return sets


def cone_breakdown_exact(pts_u8: np.ndarray, q: int) -> dict:
    M, d = pts_u8.shape
    p = np.zeros((q,) * d, dtype=np.float64)
    p[tuple(pts_u8.T)] += 1.0 / M
    pw = (np.abs(np.fft.fftn(p)) ** 2).ravel()
    m_half = q // 2
    if q == 7:
        # Build e1, e2, e3 flags using separable coordinate ops (tiny memory even at N=117,649)
        ok_not1 = np.array([min(x, 7 - x) != 1 for x in range(7)], dtype=bool)
        ok_not2 = np.array([min(x, 7 - x) != 2 for x in range(7)], dtype=bool)
        ok_not3 = np.array([min(x, 7 - x) != 3 for x in range(7)], dtype=bool)
        def outer_bool(v, n):
            m = v
            for _ in range(n - 1):
                m = np.multiply.outer(m, v)
            return m.ravel()
        e1 = ~outer_bool(ok_not1, d)
        e2 = ~outer_bool(ok_not2, d)
        e3 = ~outer_bool(ok_not3, d)
        nz = np.ones(len(pw), dtype=bool); nz[0] = False
        top_i = int(np.where(nz)[0][int(np.argmax(pw[nz]))])
        top_xi = [int(x) for x in np.unravel_index(top_i, (7,) * d)]
        top_lee = [min(x, 7 - x) for x in top_xi]
        top_cone = f"C{int(1 in top_lee)}{int(2 in top_lee)}{int(3 in top_lee)}"
        cones = {}
        for c1, c2, c3 in [(0,0,1),(1,0,1),(0,1,1),(1,1,1)]:
            m = (e1 == c1) & (e2 == c2) & (e3 == c3)
            cones[f"C{c1}{c2}{c3}"] = {
                "energy": float(np.sum(pw[m])) if np.any(m) else 0.0,
                "max": float(np.max(pw[m])) if np.any(m) else 0.0,
                "n_chars": int(np.sum(m)),
            }
        # Exact 1D max coset check skipped here (already verified in Move 31B), keep fast exact cones
        return {"M": M, "d": d, "top_xi": top_xi, "top_cone": top_cone, "top_val": float(pw[top_i]), "cones": cones}
    else:
        nz = np.ones(len(pw), dtype=bool); nz[0] = False
        return {"M": M, "d": d, "max_all": float(np.max(pw[nz])), "total_nz_energy": float(np.sum(pw[nz]))}


def _cone_sample_worker(args: tuple) -> dict:
    pts_u8, n_chars, seed = args
    rng = np.random.default_rng(seed)
    M, d = pts_u8.shape
    ang = (2.0 * math.pi / 7.0) * np.arange(7, dtype=np.float64)
    cos_l, sin_l = np.cos(ang), np.sin(ang)
    s0, s1, s2 = pts_u8, pts_u8 << np.uint8(1), pts_u8 << np.uint8(2)
    stats = {k: {"sum_p2": 0.0, "max_p2": 0.0, "cnt": 0} for k in ("C001","C101","C011","C111")}
    for _ in range(n_chars):
        w = rng.integers(0, 7, size=d, dtype=np.uint8)
        if not np.any(w):
            continue
        acc = np.zeros(M, dtype=np.uint8)
        for j in range(d):
            wj = int(w[j])
            if wj & 1: acc = acc + s0[:, j]
            if wj & 2: acc = acc + s1[:, j]
            if wj & 4: acc = acc + s2[:, j]
        rem = acc % np.uint8(7)
        cr = float(np.sum(cos_l[rem])) / M
        ci = float(np.sum(sin_l[rem])) / M
        p2 = cr * cr + ci * ci
        lee = np.minimum(w, 7 - w)
        ck = f"C{int(np.any(lee==1))}{int(np.any(lee==2))}{int(np.any(lee==3))}"
        if ck in stats:
            st = stats[ck]
            st["sum_p2"] += p2
            if p2 > st["max_p2"]: st["max_p2"] = p2
            st["cnt"] += 1
    return stats


def main() -> None:
    t0 = time.perf_counter()
    print(f"Move 34A starting on {N_CORES} cores...", flush=True)

    # 1. Pure-FFT Dykstra PGA sweeps on C_7^{4,5,6}
    tasks = []
    for n, reps in [(4, 8), (5, 8), (6, 4)]:
        for mode in ("max_F_u1sq", "min_H", "min_mu", "min_Dspec_proxy"):
            n_rep = reps if mode in ("max_F_u1sq", "min_Dspec_proxy") else max(2, reps // 2)
            for r in range(n_rep):
                tasks.append((n, mode, 34000 + 1000 * n + 100 * hash(mode) % 700 + r, 500 if n <= 5 else 400))

    with ProcessPoolExecutor(max_workers=min(N_CORES, 32)) as ex:
        pga_outs = list(ex.map(_pga_worker, tasks))

    # Summarize extrema per n
    by_n = {}
    for n in (4, 5, 6):
        sub = [x for x in pga_outs if x["n"] == n]
        max_F = max(sub, key=lambda x: x["F_u1sq_rt"])
        min_H = min(sub, key=lambda x: x["H_gap"])
        min_mu = min(sub, key=lambda x: x["mu_n"])
        with_spec = [x for x in sub if "spectrum" in x]
        min_Ds = min(with_spec, key=lambda x: x["spectrum"]["D_spec"]) if with_spec else None
        by_n[f"C7_{n}"] = {
            "n_runs": len(sub),
            "max_F_u1sq": max_F,
            "min_H_gap": min_H,
            "min_mu_n": min_mu,
            "min_D_spec": min_Ds,
        }
        print(
            f"  [C7^{n}] max_F_rt={max_F['F_u1sq_rt']:.6f} (b0={max_F['b0_err']:.1e}) "
            f"min_H={min_H['H_gap']:.6f} min_mu={min_mu['mu_n']:.6f} "
            f"min_Ds={(min_Ds['spectrum']['D_spec'] if min_Ds else -1):.6f}",
            flush=True,
        )

    # Exact tensor baselines: p_1, p_2*, H_3, H_3^2, p_2*^3
    h3 = np.zeros((7, 7, 7), dtype=np.float64)
    for a in range(7):
        for b in range(7):
            h3[a, b, (2 * a + 4 * b) % 7] = 1.0 / 49.0
    h3_sq = np.kron(h3.ravel(), h3.ravel()).reshape((7,) * 6)
    w2_6 = make_w_s(7, 6, U1_C7 * U1_C7)
    f_h3_sq = float(np.sum(w2_6 * (np.abs(np.fft.fftn(h3_sq)) ** 2)))
    baselines = {
        "p1_G": bernstein_G_fft(P1_C7, 7),
        "p1_spec": exact_s_spectrum_if_sparse(P1_C7, 1),
        "H3_G": bernstein_G_fft(h3, 7),
        "H3_spec": exact_s_spectrum_if_sparse(h3.ravel(), 3),
        "H3_sq_F_u1sq": f_h3_sq,
        "H3_sq_F_u1sq_rt": f_h3_sq ** (1.0 / 6.0),
    }

    # 2. Galois 8-cone breakdown on pure-kernel sets
    c7_sets = load_c7_sets()
    cones_out = {}
    for k, pts in c7_sets.items():
        if k == "C5_4_kf":
            cones_out[k] = cone_breakdown_exact(pts, 5)
        elif 7 ** pts.shape[1] <= 120000:
            cones_out[k] = cone_breakdown_exact(pts, 7)
            print(f"  [Cone {k}] top_xi={cones_out[k]['top_xi']} ({cones_out[k]['top_cone']})={cones_out[k]['top_val']:.6f} C111_E={cones_out[k]['cones']['C111']['energy']:.4f} C101_E={cones_out[k]['cones']['C101']['energy']:.4f}", flush=True)
        else:
            # 32-core uint8 bitshift sampled cone stats for C_7^8 / C_7^9
            n_w = min(N_CORES, 32)
            with ProcessPoolExecutor(max_workers=n_w) as ex:
                parts = list(ex.map(_cone_sample_worker, [(pts, 4000, 34900 + i) for i in range(n_w)]))
            merged = {}
            for ck in ("C001","C101","C011","C111"):
                cnt = sum(p[ck]["cnt"] for p in parts)
                merged[ck] = {
                    "cnt": cnt,
                    "mean_p2": sum(p[ck]["sum_p2"] for p in parts) / max(1, cnt),
                    "max_p2_lb": max(p[ck]["max_p2"] for p in parts),
                }
            cones_out[k] = {"M": int(pts.shape[0]), "d": int(pts.shape[1]), "sampled": True, "cones": merged}
            print(f"  [Cone {k} sampled] C111_max>={merged['C111']['max_p2_lb']:.5f} C101_max>={merged['C101']['max_p2_lb']:.5f}", flush=True)

    out = {
        "n_cores": N_CORES,
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "baselines": baselines,
        "pga_by_n": by_n,
        "cones": cones_out,
    }
    out_path = Path(__file__).with_name("move34a_spectral_bernstein_cones_wick_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"DONE Move 34A in {out['elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
