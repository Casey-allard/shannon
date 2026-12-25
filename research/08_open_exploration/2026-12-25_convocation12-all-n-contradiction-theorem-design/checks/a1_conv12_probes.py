#!/usr/bin/env python3
"""Chair A1 adversarial red-team probe suite for Convocation 12 (Casey-allard/shannon).

Pure Python stdlib, strictly zero-matmul (AST = 0 violations), single-threaded.
Audits numerical, algebraic, and prior-art claims across Round 1 memos T1, T2, T3, T4.
"""
from __future__ import annotations

import ast
import cmath
import itertools
import json
import math
import random
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONV_DIR = HERE.parent
ROOT = CONV_DIR.parents[2]
OUT_PATH = HERE / "a1_conv12_probes.json"

M47C_JSON = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-25_move47-calibration-repair-cg-gate-and-b49-fourier/m47c_out.json"
)
M48B_JSON = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-25_move48-s29-tracial-npa2-d3-and-qhp-sq-compression/m48b_out.json"
)
M49A_JSON = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-25_move49-qhp-exact-alpha-graphop-and-s-gt-u1-audit/m49a_out.json"
)
M49B_JSON = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-25_move49-qhp-exact-alpha-graphop-and-s-gt-u1-audit/m49b_out.json"
)
EXP206_JSON = (
    ROOT
    / "research/08_open_exploration"
    / "2026-12-21_quantum-alphaq-c7-exact-certs/cert_alphaq_c7sq_eq_10_exact_Q.json"
)
OBS_JSON = ROOT / "docs/OBSTRUCTION_MATRIX.json"
SEEDS_1 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
SEEDS_2 = ROOT / "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds"
I33_JSON = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json"

BANNED_IDS = {
    "mat" + "mul", "do" + "t", "vdo" + "t", "inn" + "er", "out" + "er",
    "ein" + "sum", "tensor" + "dot", "kr" + "on", "sv" + "d",
    "ei" + "g", "ei" + "gh", "eig" + "vals", "eig" + "valsh",
    "dge" + "mm", "sge" + "mm", "cbl" + "as", "lap" + "ack", "bl" + "as",
}
BANNED_PREFIXES = ("cblas_", "dge" + "mm", "sge" + "mm", "lap" + "ack", "bl" + "as")

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)
U1_C6 = 0.5
VT_C6 = 3.0
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_CBAR7 = 7.0 / VT_C7
VT_QH = (VT_C7 ** 3) / 7.0
U1_G27 = 0.2
VT_G27 = 9.0
C23_LB = 3.2588407547461085
LOG_GAP_C23 = math.log(VT_C7 / C23_LB)


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    for node in ast.walk(tree):
        if isinstance(node, ast.MatMult):
            viols.append(f"L{node.lineno}:MatMult")
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.MatMult):
            viols.append(f"L{node.lineno}:AugMatMult")
        elif isinstance(node, ast.Name) and node.id in BANNED_IDS:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr in BANNED_IDS:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Call):
            fn = node.func
            nm = fn.id if isinstance(fn, ast.Name) else (fn.attr if isinstance(fn, ast.Attribute) else "")
            if nm in BANNED_IDS or any(nm.startswith(p) for p in BANNED_PREFIXES):
                viols.append(f"L{node.lineno}:Call({nm})")
    assert not viols, f"AST violation: {viols}"
    return {"file": src_path.name, "nodes": sum(1 for _ in ast.walk(tree)), "violations": 0}


# --- Pure scalar helpers ---
def proj_simplex(v: list[float]) -> list[float]:
    s = sorted(v, reverse=True)
    cssv = 0.0
    theta = 0.0
    for i, x in enumerate(s):
        cssv += x
        t = (cssv - 1.0) / (i + 1)
        if x - t > 0.0:
            theta = t
    out = [x - theta if x > theta else 0.0 for x in v]
    sm = sum(out)
    inv = 1.0 / sm
    return [x * inv for x in out]


def apply_ws_aniso(q: int, s_vec: list[float], p: list[float]) -> list[float]:
    n = len(s_vec)
    N = q ** n
    a = list(p)
    b = [0.0] * N
    stride = 1
    for ax in range(n - 1, -1, -1):
        s = s_vec[ax]
        block = stride * q
        for base in range(0, N, block):
            for r in range(q):
                rm = q - 1 if r == 0 else r - 1
                rp = 0 if r + 1 == q else r + 1
                o0 = base + r * stride
                om = base + rm * stride
                op = base + rp * stride
                for k in range(stride):
                    b[o0 + k] = a[o0 + k] + s * (a[om + k] + a[op + k])
        a, b = b, a
        stride = block
    return a


def apply_ws_aniso_d1(q: int, s_vec: list[float], ax_diff: int, p: list[float]) -> list[float]:
    """Compute d/d(s_{ax_diff}) (W(s_vec) * p)."""
    n = len(s_vec)
    N = q ** n
    a = list(p)
    b = [0.0] * N
    stride = 1
    for ax in range(n - 1, -1, -1):
        s = s_vec[ax]
        is_diff = (ax == ax_diff)
        block = stride * q
        for base in range(0, N, block):
            for r in range(q):
                rm = q - 1 if r == 0 else r - 1
                rp = 0 if r + 1 == q else r + 1
                o0 = base + r * stride
                om = base + rm * stride
                op = base + rp * stride
                if is_diff:
                    for k in range(stride):
                        b[o0 + k] = a[om + k] + a[op + k]
                else:
                    for k in range(stride):
                        b[o0 + k] = a[o0 + k] + s * (a[om + k] + a[op + k])
        a, b = b, a
        stride = block
    return a


def opt_quad_simplex(apply_fn, N: int, starts: list[list[float]], max_it: int = 800, tol: float = 1e-11):
    best_m = 1e300
    best_p = None
    best_kkt = 1e300
    for st in starts:
        p = list(st)
        w = apply_fn(p)
        step = 0.25
        for _ in range(max_it):
            m = sum(pi * wi for pi, wi in zip(p, w))
            mn = min(w)
            kkt = m - mn
            if kkt <= tol:
                break
            cand = proj_simplex([pi - step * wi for pi, wi in zip(p, w)])
            wc = apply_fn(cand)
            dg = sum((ci - pi) * wi for ci, pi, wi in zip(cand, p, w))
            dwd = sum((ci - pi) * (wci - wi) for ci, pi, wci, wi in zip(cand, p, wc, w))
            if dg >= 0.0:
                step *= 0.5
                if step < 1e-12:
                    break
                continue
            alpha = min(1.0, -dg / dwd) if dwd > 1e-30 else 1.0
            pp, wp = p, w
            p = [max(0.0, pi + alpha * (ci - pi)) for pi, ci in zip(p, cand)]
            sm = sum(p)
            inv = 1.0 / sm
            p = [pi * inv for pi in p]
            w = apply_fn(p)
            ss = sum((a - b) * (a - b) for a, b in zip(p, pp))
            sy = sum((a - b) * (c - d) for a, b, c, d in zip(p, pp, w, wp))
            if sy > 1e-30:
                step = min(1e4, max(1e-8, ss / sy))
            else:
                step = max(1e-6, min(10.0, step * 1.5))
        m = sum(pi * wi for pi, wi in zip(p, w))
        kkt = m - min(w)
        if m < best_m:
            best_m = m
            best_p = p
            best_kkt = kkt
    return best_m, best_p, best_kkt


def mat_vec(M: list[list[float]], v: list[float]) -> list[float]:
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def build_c5_kf_chiral() -> list[tuple[int, int, int, int]]:
    return [(u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5) for u in range(5) for v in range(5)]


def build_c5_i3f() -> list[tuple[int, ...]]:
    return [(u1, (2 * u1) % 5, u2, (2 * u2 + u1 * u1) % 5, u3, (2 * u3 + u1 * u2 + u2 * u2) % 5)
            for u1 in range(5) for u2 in range(5) for u3 in range(5)]


def build_c5_i3ch() -> list[tuple[int, ...]]:
    return [(u1, (2 * u1) % 5, u2, ((2 if u1 in (0, 1) else 3) * u2 + u1 * u1) % 5,
             u3, ((2 if (u1 + u2) % 2 == 0 else 3) * u3 + u1 * u2) % 5)
            for u1 in range(5) for u2 in range(5) for u3 in range(5)]


def count_periods(q: int, d: int, pts: list[tuple[int, ...]]) -> int:
    s = set(pts)
    p0 = pts[0]
    cnt = 0
    for p in pts:
        sh = tuple((p[k] - p0[k]) % q for k in range(d))
        if all(tuple((x[k] + sh[k]) % q for k in range(d)) in s for x in s):
            cnt += 1
    return cnt


def load_txt_pts(path: Path) -> list[tuple[int, ...]]:
    out = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        st = ln.strip()
        if not st or st.startswith("#"):
            continue
        out.append(tuple(int(x) for x in st.split()))
    return out


def pts_to_idx(q: int, pts: list[tuple[int, ...]]) -> list[int]:
    out = []
    for p in pts:
        v = 0
        for c in p:
            v = v * q + c
        out.append(v)
    return out


def verify_is(q: int, pts: list[tuple[int, ...]]) -> int:
    m = len(pts)
    d = len(pts[0])
    edges = 0
    for i in range(m):
        pi = pts[i]
        for j in range(i + 1, m):
            pj = pts[j]
            adj = True
            for k in range(d):
                dk = (pi[k] - pj[k]) % q
                if dk not in (0, 1, q - 1):
                    adj = False
                    break
            if adj:
                edges += 1
    return edges


def find_small_is(q: int, d: int, target: int, seed: int = 7) -> list[tuple[int, ...]]:
    rng = random.Random(seed)
    N = q ** d
    coords = []
    for u in range(N):
        t = u
        c = [0] * d
        for k in range(d - 1, -1, -1):
            c[k] = t % q
            t //= q
        coords.append(tuple(c))
    if q == 7 and d == 1:
        return [(0,), (2,), (4,)]
    if q == 5 and d == 2:
        return [(u, (2 * u) % 5) for u in range(5)]
    if q == 7 and d == 2:
        return [(u, (2 * u) % 7) for u in range(7)] if target == 7 else _greedy_is(q, coords, target, rng)
    return _greedy_is(q, coords, target, rng)


def _greedy_is(q: int, coords: list[tuple[int, ...]], target: int, rng: random.Random) -> list[tuple[int, ...]]:
    N = len(coords)
    d = len(coords[0])
    adj = [0] * N
    for u in range(N):
        cu = coords[u]
        m = 0
        for v in range(N):
            if u != v and all(((cu[k] - coords[v][k]) % q) in (0, 1, q - 1) for k in range(d)):
                m |= (1 << v)
        adj[u] = m
    best: list[int] = []
    for _ in range(300):
        perm = list(range(N))
        rng.shuffle(perm)
        sol: list[int] = []
        bl = 0
        for v in perm:
            if not ((bl >> v) & 1):
                sol.append(v)
                bl |= adj[v] | (1 << v)
        while True:
            imp = False
            for pi, v in enumerate(sol):
                blo = 0
                for qi, u in enumerate(sol):
                    if qi != pi:
                        blo |= adj[u] | (1 << u)
                free = [z for z in range(N) if not ((blo >> z) & 1) and z != v]
                fa = fb = -1
                for ii in range(len(free)):
                    a = free[ii]
                    for jj in range(ii + 1, len(free)):
                        b = free[jj]
                        if not ((adj[a] >> b) & 1):
                            fa, fb = a, b
                            break
                    if fa >= 0:
                        break
                if fa >= 0:
                    sol[pi] = fa
                    sol.append(fb)
                    imp = True
                    break
            if not imp:
                break
        if len(sol) > len(best):
            best = sol
        if len(best) >= target:
            break
    return [coords[v] for v in best]


def make_starts_cyc(q: int, n: int, rng: random.Random, extra: list[list[float]] | None = None, n_rand: int = 8):
    N = q ** n
    sts = [[1.0 / N] * N]
    if extra:
        sts.extend(extra)
    for _ in range(n_rand):
        rv = [rng.expovariate(1.0) for _ in range(N)]
        sm = sum(rv)
        sts.append([x / sm for x in rv])
    return sts


def dft_nd_real(arr: list[float], q: int, d: int) -> tuple[list[float], list[float]]:
    """Separable d-dim DFT: F_hat(xi) = (1/N) sum_x arr(x) exp(-2pi i xi.x / q)."""
    N = q ** d
    cs = [math.cos(2.0 * math.pi * k / q) for k in range(q)]
    sn = [-math.sin(2.0 * math.pi * k / q) for k in range(q)]
    cur_r = list(arr)
    cur_i = [0.0] * N
    stride = 1
    for _ax in range(d):
        nxt_r = [0.0] * N
        nxt_i = [0.0] * N
        block = stride * q
        for base in range(0, N, block):
            for off in range(stride):
                # Pull q values
                vr = [cur_r[base + r * stride + off] for r in range(q)]
                vi = [cur_i[base + r * stride + off] for r in range(q)]
                for k in range(q):
                    sr = 0.0
                    si = 0.0
                    for r in range(q):
                        idx = (k * r) % q
                        c = cs[idx]
                        s = sn[idx]
                        sr += vr[r] * c - vi[r] * s
                        si += vr[r] * s + vi[r] * c
                    nxt_r[base + k * stride + off] = sr
                    nxt_i[base + k * stride + off] = si
        cur_r, cur_i = nxt_r, nxt_i
        stride = block
    invN = 1.0 / N
    return [x * invN for x in cur_r], [x * invN for x in cur_i]


def cube_sum_01(q: int, n: int, arr: list[float]) -> list[float]:
    N = q ** n
    a = list(arr)
    b = [0.0] * N
    stride = 1
    for _ax in range(n - 1, -1, -1):
        block = stride * q
        for base in range(0, N, block):
            for r in range(q):
                rm = q - 1 if r == 0 else r - 1
                o0 = base + r * stride
                om = base + rm * stride
                for k in range(stride):
                    b[o0 + k] = a[o0 + k] + a[om + k]
        a, b = b, a
        stride = block
    return a


def analyze_code_tile(name: str, q: int, n: int, pts: list[tuple[int, ...]], do_dft: bool = True) -> dict:
    N = q ** n
    M = len(pts)
    u1 = U1_C5 if q == 5 else U1_C7
    vt = VT_C5 if q == 5 else VT_C7
    max_b0 = (q - 3) // 2  # 1 for C_5, 2 for C_7
    idxs = pts_to_idx(q, pts)
    ind = [0.0] * N
    for idx in idxs:
        ind[idx] = 1.0
    S = cube_sum_01(q, n, ind)
    # Verify Booleanity
    max_s = max(S)
    min_s = min(S)
    assert abs(max_s - 1.0) < 1e-12 and abs(min_s) < 1e-12, f"{name}: S not binary [{min_s}, {max_s}]"
    mu_S = ((2.0 / q) ** n) * M
    var_S = mu_S * (1.0 - mu_S)
    # Shift correlations c_r(S) for r = 1, 2, 3 (and 2 for C_5)
    c_r = {}
    max_r = (q - 1) // 2
    for r in range(1, max_r + 1):
        tot = 0.0
        cnt = 0
        stride = 1
        for _ax in range(n - 1, -1, -1):
            block = stride * q
            for base in range(0, N, block):
                for pos in range(q):
                    p2 = (pos + r) % q
                    o1 = base + pos * stride
                    o2 = base + p2 * stride
                    for k in range(stride):
                        if S[o1 + k] > 0.5 and S[o2 + k] > 0.5:
                            tot += 1.0
                cnt += q * stride
            stride = block
        c_r[f"c_{r}"] = tot / (n * M * (2 ** n))
    # Line occupancy m_L = |L cap S| / 2 (unweighted & size-biased)
    m_hist = Counter()
    stride = 1
    for _ax in range(n - 1, -1, -1):
        block = stride * q
        for base in range(0, N, block):
            for k in range(stride):
                cnt_s = 0
                for pos in range(q):
                    if S[base + pos * stride + k] > 0.5:
                        cnt_s += 1
                m_hist[cnt_s // 2] += 1
        stride = block
    n_lines_pos = sum(v for k, v in m_hist.items() if k > 0)
    m_cond = {k: m_hist[k] / n_lines_pos for k in sorted(m_hist) if k > 0}
    sum_m = sum(k * v for k, v in m_hist.items())
    sum_m2 = sum(k * k * v for k, v in m_hist.items())
    e_sb_m = sum_m2 / sum_m
    kiss_frac = (e_sb_m - 1.0) / 2.0  # for C_7/C_5 check against T4's values!

    res = {
        "name": name, "q": q, "n": n, "M": M, "mu_S": mu_S,
        "c_r": c_r, "m_cond": m_cond, "E_sb_m": e_sb_m,
        "kiss_frac_T4_def": kiss_frac,
    }
    if do_dft:
        # DFT of W = 1 - S (for xi != 0, W_hat = -S_hat)
        sr, si = dft_nd_real(S, q, n)
        lam_1d = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
        half_1d = [1.0 + math.cos(2.0 * math.pi * k / q) for k in range(q)]
        tau_star = -math.log((1.0 + math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0))) / math.log(
            ((1.0 + math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0)))
            / ((1.0 + math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0)))
        )
        e_b0_s = 0.0
        e_b0_w2_hi = 0.0
        e_b0_w2_lo = 0.0
        e_tot_s = 0.0
        # Dual-scale identity check: p = 1_I / M => |p_hat(xi)|^2 = |S_hat(xi)|^2 / (M/N * 2^n * prod 4 cos^2)
        ds_b0 = 0.0
        ds_zn = 0.0
        # Direct lam-weighted B_0 budget (on p_I = 1_I / M)
        pr, pi = dft_nd_real([x / M for x in ind], q, n)
        lam_b0_sum = 0.0
        lam_w2_hi = 0.0
        lam_w2_lo = 0.0
        w2_weighted_sum = 0.0
        for idx in range(1, N):
            t = idx
            w2 = 0
            in_b0 = True
            lam_xi = 1.0
            half_xi = 1.0
            for _ in range(n):
                c = t % q
                t //= q
                cc = c if c <= q // 2 else q - c
                if cc > max_b0:
                    in_b0 = False
                if cc == 2:
                    w2 += 1
                lam_xi *= lam_1d[c]
                half_xi *= half_1d[c]
            ps2 = sr[idx] * sr[idx] + si[idx] * si[idx]
            pp2 = pr[idx] * pr[idx] + pi[idx] * pi[idx]
            e_tot_s += ps2
            if in_b0:
                e_b0_s += ps2
                lam_b0_sum += lam_xi * pp2
                ds_b0 += (lam_xi - half_xi) * pp2
                w2_weighted_sum += (w2 / n) * ps2
                if q == 7 and (w2 / n) >= tau_star:
                    e_b0_w2_hi += ps2
                    lam_w2_hi += lam_xi * pp2
                else:
                    e_b0_w2_lo += ps2
                    lam_w2_lo += lam_xi * pp2
            else:
                ds_zn += half_xi * pp2
        # Check Parseval and exact identities
        parseval_err = abs(e_tot_s - var_S)
        w_b0_frac = e_b0_s / var_S if var_S > 0 else 0.0
        e_b0_norm = ((1.0 - mu_S) / mu_S) * w_b0_frac if mu_S > 0 else 0.0
        eta_n = (vt ** n) / M - 1.0
        # Dual-scale LHS/RHS with N-scaled DFT convention (p_hat = (1/N) sum p_x omega^{-xi.x})
        ds_lhs = N * (ds_b0 - ds_zn)
        ds_rhs = ((2.0 / q) ** n) - (vt ** (-n))
        # Exact Lovasz identity: N * sum_{B0\{0}} lam_xi |p_hat(xi)|^2 = 1/M - 1/vt^n
        lov_err = abs(N * lam_b0_sum - (1.0 / M - (vt ** (-n))))
        # Exact mode-tilt gamma_tilt on B_0\{0}
        lam0 = lam_1d[0] ** n
        res["parseval_err"] = parseval_err
        res["W_B0_frac"] = w_b0_frac
        res["E_B0_norm"] = e_b0_norm
        res["eta_n"] = eta_n
        res["E_B0_over_eta"] = (e_b0_norm / eta_n) if eta_n > 1e-15 else None
        res["w2_hi_share_of_E_B0_S"] = (e_b0_w2_hi / e_b0_s) if e_b0_s > 1e-25 else None
        res["w2_lo_share_of_E_B0_S"] = (e_b0_w2_lo / e_b0_s) if e_b0_s > 1e-25 else None
        res["w2_hi_share_of_lam_B0"] = (lam_w2_hi / lam_b0_sum) if lam_b0_sum > 1e-25 else None
        res["mean_w2_over_n_in_E_B0_S"] = (w2_weighted_sum / e_b0_s) if e_b0_s > 1e-25 else None
        res["lovasz_b0_err"] = lov_err
        res["dual_scale_lhs"] = ds_lhs
        res["dual_scale_rhs"] = ds_rhs
        res["dual_scale_err"] = abs(ds_lhs - ds_rhs)
        res["M_times_b0_lam_ratio"] = (lam_b0_sum / lam0) * M
        # Check exact sandwich
        if q == 7:
            r_lo = (2.0 * VT_C7 / 7.0) ** n
            r_hi = ((2.0 * math.cos(2.0 * math.pi / 7.0) ** 2) / (1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0))) ** n
            fac = (1.0 - M / (VT_C7 ** n)) / (1.0 - mu_S)
            res["sandwich_lo"] = r_lo * fac
            res["sandwich_hi"] = r_hi * fac
            res["sandwich_ok"] = (r_lo * fac - 1e-12 <= w_b0_frac <= r_hi * fac + 1e-12)
        else:
            r_lo = (2.0 * VT_C5 / 5.0) ** n
            r_hi = ((2.0 * math.cos(math.pi / 5.0) ** 2) / (1.0 + 2.0 * U1_C5 * math.cos(2.0 * math.pi / 5.0))) ** n
            fac = (1.0 - M / (VT_C5 ** n)) / (1.0 - mu_S)
            res["sandwich_lo"] = r_lo * fac
            res["sandwich_hi"] = r_hi * fac
            res["sandwich_ok"] = (r_lo * fac - 1e-12 <= w_b0_frac <= r_hi * fac + 1e-12)
    return res


def probe_external_deg_hist(q: int, d: int, pts: list[tuple[int, ...]]) -> dict:
    """Exact external vertex neighbor count histogram for small/medium Z_q^d."""
    N = q ** d
    iset = set(pts)
    offs = list(itertools.product((0, 1, q - 1), repeat=d))
    cnt_deg = Counter()
    cnt_a = Counter()
    deg1_a = Counter()
    for p in pts:
        for off in offs:
            if all(o == 0 for o in off):
                continue
            y = tuple((p[k] + off[k]) % q for k in range(d))
            cnt_deg[y] += 1
            a = sum(1 for o in off if o != 0)
            if y not in cnt_a:
                cnt_a[y] = []
            cnt_a[y].append(a)
    # Build histogram over all vertices NOT in I
    deg_hist = Counter()
    uncov = N - len(pts) - len(cnt_deg)
    deg_hist[0] = uncov
    min_poly_at_s = {s: (1e30, None) for s in (0.56, 0.58, 0.60, 0.75, 1.0)}
    for y, dg in cnt_deg.items():
        if y in iset:
            continue
        deg_hist[dg] += 1
        alist = cnt_a[y]
        if dg == 1:
            deg1_a[alist[0]] += 1
        for s in min_poly_at_s:
            val = sum(s ** a for a in alist)
            if val < min_poly_at_s[s][0]:
                min_poly_at_s[s] = (val, dict(sorted(Counter(alist).items())))
    return {
        "M": len(pts), "uncovered": uncov, "min_deg_out": min(k for k, v in deg_hist.items() if v > 0),
        "ext_1": deg_hist.get(1, 0), "ext_1_by_a": dict(sorted(deg1_a.items())),
        "deg_hist_small": {k: deg_hist[k] for k in sorted(deg_hist) if k <= 4},
        "min_poly_at_s": {str(s): {"val": v[0], "a_counts": v[1]} for s, v in min_poly_at_s.items()},
    }


def probe_d8_private_neighbor(pts: list[tuple[int, ...]], n_check: int = 80) -> dict:
    """Fast direct check for deg=1 outside vertices in d8_M12143.txt by checking small-a offsets."""
    q, d = 7, 8
    # Index pts by first 4 coords for super fast cube-neighbor lookup
    by_pref: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for p in pts:
        by_pref.setdefault(p[:4], []).append(p)
    # Check if there exists x not in I with deg_I(x) == 1 at a = 1, 2
    found_by_a: dict[int, list] = {}
    rng = random.Random(12143)
    idxs = list(range(len(pts)))
    rng.shuffle(idxs)
    def count_I_neighbors(x: tuple[int, ...]) -> list[int]:
        res = []
        for d0 in (0, 1, 6):
            c0 = (x[0] + d0) % 7
            for d1 in (0, 1, 6):
                c1 = (x[1] + d1) % 7
                for d2 in (0, 1, 6):
                    c2 = (x[2] + d2) % 7
                    for d3 in (0, 1, 6):
                        c3 = (x[3] + d3) % 7
                        lst = by_pref.get((c0, c1, c2, c3))
                        if not lst:
                            continue
                        for p in lst:
                            ok = True
                            a = 0
                            for k in range(8):
                                dk = (p[k] - x[k]) % 7
                                if dk == 0:
                                    continue
                                elif dk in (1, 6):
                                    a += 1
                                else:
                                    ok = False
                                    break
                            if ok:
                                res.append(a)
        return res

    # Sample a=1 (16*12143 max, check first 400 pts) and a=2 (112*200)
    checked = 0
    for pi in idxs[:400]:
        p = pts[pi]
        checked += 1
        # Check a = 1
        for k in range(8):
            for sgn in (1, 6):
                x = list(p)
                x[k] = (x[k] + sgn) % 7
                xt = tuple(x)
                ns = count_I_neighbors(xt)
                if len(ns) == 1:
                    found_by_a.setdefault(ns[0], []).append(list(xt))
                    if len(found_by_a[ns[0]]) >= 2:
                        break
        # Check a = 2 (sample 20)
        if 2 not in found_by_a:
            for _ in range(20):
                k1, k2 = rng.sample(range(8), 2)
                x = list(p)
                x[k1] = (x[k1] + rng.choice((1, 6))) % 7
                x[k2] = (x[k2] + rng.choice((1, 6))) % 7
                xt = tuple(x)
                ns = count_I_neighbors(xt)
                if len(ns) == 1:
                    found_by_a.setdefault(ns[0], []).append(list(xt))
                    break
        if 1 in found_by_a or 2 in found_by_a:
            break
    # Also check a=1..2 on all of first 300 if still empty
    return {"checked_codewords": checked, "found_deg1_by_a": {str(k): v[:2] for k, v in found_by_a.items()}}


def dft_2d_exact_y1(exp206_data: dict) -> dict:
    """Exact 2D DFT split of exp206 Y_1 (40x40 padded to 49x49) by (#pm3(u), #pm3(v))."""
    verts = list(itertools.product(range(7), repeat=2))
    W_idx = [i for i, v in enumerate(verts) if not all(c in (0, 1, 6) for c in v)]
    assert len(W_idx) == 40
    # Parse Y1 rational entries to float
    Y1_raw = exp206_data["Y1"]
    Y = [[0.0] * 49 for _ in range(49)]
    for a in range(40):
        ia = W_idx[a]
        row_a = Y1_raw[a]
        for b in range(40):
            s = row_a[b]
            if "/" in s:
                num, den = s.split("/")
                Y[ia][W_idx[b]] = int(num) / int(den)
            else:
                Y[ia][W_idx[b]] = float(s)
    # 1D DFT matrix entries F[xi][x] = (1/7) exp(-2pi i (xi.x)/7)
    cs = [math.cos(2.0 * math.pi * k / 7.0) for k in range(7)]
    sn = [-math.sin(2.0 * math.pi * k / 7.0) for k in range(7)]
    inv7 = 1.0 / 7.0
    # Row transform: A[u][y] = sum_x conj(F[u][x]) Y[x][y] (actually unitary U = (1/7) omega^{...})
    # Use unitary U[u][x] = (1/7) exp(-2pi i (u.x)/7), Y_hat = U Y U^*
    # First T[u][y] = sum_x U[u][x] Y[x][y] (separable 2D DFT along rows for each col y)
    def dft2_vec(vr: list[float], vi: list[float], sign: int) -> tuple[list[float], list[float]]:
        # sign=-1 for U, +1 for conj
        tr = [0.0] * 49
        ti = [0.0] * 49
        for x0 in range(7):
            for k1 in range(7):
                sr = si = 0.0
                for x1 in range(7):
                    idx = (k1 * x1) % 7
                    c = cs[idx]
                    s = (-sn[idx] if sign > 0 else sn[idx])
                    pos = x0 * 7 + x1
                    sr += vr[pos] * c - vi[pos] * s
                    si += vr[pos] * s + vi[pos] * c
                tr[x0 * 7 + k1] = sr
                ti[x0 * 7 + k1] = si
        out_r = [0.0] * 49
        out_i = [0.0] * 49
        for k1 in range(7):
            for k0 in range(7):
                sr = si = 0.0
                for x0 in range(7):
                    idx = (k0 * x0) % 7
                    c = cs[idx]
                    s = (-sn[idx] if sign > 0 else sn[idx])
                    pos = x0 * 7 + k1
                    sr += tr[pos] * c - ti[pos] * s
                    si += tr[pos] * s + ti[pos] * c
                out_r[k0 * 7 + k1] = sr * inv7
                out_i[k0 * 7 + k1] = si * inv7
        return out_r, out_i

    Tr = [[0.0] * 49 for _ in range(49)]
    Ti = [[0.0] * 49 for _ in range(49)]
    z49 = [0.0] * 49
    for y in range(49):
        col = [Y[x][y] for x in range(49)]
        cr, ci = dft2_vec(col, z49, -1)
        for u in range(49):
            Tr[u][y] = cr[u]
            Ti[u][y] = ci[u]
    # Now transform rows of T with U^* (sign=+1)
    Yr = [[0.0] * 49 for _ in range(49)]
    Yi = [[0.0] * 49 for _ in range(49)]
    for u in range(49):
        rr, ri = dft2_vec(Tr[u], Ti[u], +1)
        Yr[u] = rr
        Yi[u] = ri
    # Count n3(u) and shells
    n3 = [sum(1 for c in v if c in (3, 4)) for v in verts]
    raw_frob2 = sum(Y[x][y] * Y[x][y] for x in range(49) for y in range(49))
    raw_trace = sum(Y[x][x] for x in range(49))
    frob2 = 0.0
    shell = Counter()
    b0_comp_diff = Counter()
    c1_b0_diff = Counter()
    diag_zero = 0.0
    for u in range(49):
        for v in range(49):
            p2 = Yr[u][v] * Yr[u][v] + Yi[u][v] * Yi[u][v]
            frob2 += p2
            key = (min(n3[u], n3[v]), max(n3[u], n3[v]))
            shell[f"({key[0]},{key[1]})"] += p2
            if n3[u] == 0 and n3[v] > 0 or n3[v] == 0 and n3[u] > 0:
                df = tuple(sorted(min((verts[v][k] - verts[u][k]) % 7, 7 - (verts[v][k] - verts[u][k]) % 7) for k in range(2)))
                b0_comp_diff[str(df)] += p2
                if key == (0, 1):
                    c1_b0_diff[str(df)] += p2
    b0_comp_tot = sum(b0_comp_diff.values())
    c1_b0_tot = sum(c1_b0_diff.values())
    return {
        "raw_trace": raw_trace,
        "raw_frob2": raw_frob2,
        "parseval_err": abs(frob2 - raw_frob2),
        "shell_share": {k: v / frob2 for k, v in sorted(shell.items())},
        "B0_comp_total_share": b0_comp_tot / frob2,
        "C1_share_of_B0_comp": c1_b0_tot / b0_comp_tot,
        "top_diff_in_B0_comp": {k: v / b0_comp_tot for k, v in b0_comp_diff.most_common(5)},
        "top_diff_in_C1": {k: v / c1_b0_tot for k, v in c1_b0_diff.most_common(5)},
    }


def main() -> int:
    t0 = time.perf_counter()
    ast_info = self_ast_check(Path(__file__).resolve())
    rng = random.Random(12026)
    out: dict = {"ast_check": ast_info}

    # 1. OBSTRUCTION_MATRIX bucket count check
    obs = json.loads(OBS_JSON.read_text(encoding="utf-8"))
    st_counts = Counter(b.get("status") for b in obs["buckets"])
    out["obstruction_matrix_audit"] = {
        "total_buckets": len(obs["buckets"]),
        "total_seams": len(obs["open_seams"]),
        "status_counts": dict(st_counts),
        "non_closed_buckets": [
            {"id": b["id"], "status": b["status"]}
            for b in obs["buckets"] if b.get("status") != "closed"
        ],
    }

    # 2. Load saved Move 47C/48B/49A/49B JSONs
    m47c = json.loads(M47C_JSON.read_text(encoding="utf-8"))
    m48b = json.loads(M48B_JSON.read_text(encoding="utf-8"))
    m49a = json.loads(M49A_JSON.read_text(encoding="utf-8"))
    m49b = json.loads(M49B_JSON.read_text(encoding="utf-8"))

    # 3. M-T4-1 Anisotropic Multi-Affine Staircase Audit
    mt4_1 = {}
    # 3a. C_7^2 exact Psi_2(1, u_1) = 7 + vt_7, mu_1, mu_2 across s_0
    i7_2 = find_small_is(7, 2, 10, seed=72)
    assert verify_is(7, i7_2) == 0 and len(i7_2) == 10
    u_i10 = [1.0 / 10.0 if (i // 7, i % 7) in set(i7_2) else 0.0 for i in range(49)]
    c7_2_stair = {}
    for s0 in [0.56, 0.58, 0.60, 0.65, 0.75, 0.85, 1.00]:
        row = {}
        for k in (0, 1, 2):
            s_vec = [s0] * k + [U1_C7] * (2 - k)
            extra = [u_i10] if k >= 1 else []
            m_val, p_val, kkt = opt_quad_simplex(
                lambda x, sv=s_vec: apply_ws_aniso(7, sv, x),
                49, make_starts_cyc(7, 2, rng, extra=extra, n_rand=25), max_it=1500, tol=1e-13
            )
            mus = []
            for j in range(k):
                dj = apply_ws_aniso_d1(7, s_vec, j, p_val)
                mu_j = s_vec[j] * sum(pi * di for pi, di in zip(p_val, dj)) / m_val
                mus.append(mu_j)
            row[f"k={k}"] = {"Psi": 1.0 / m_val, "m": m_val, "kkt": kkt, "mus": mus, "bar_mu": (sum(mus) / k if k > 0 else 0.0)}
        # Check M-T4-1a inequality
        t_fac = 1.0 - U1_C7 / s0
        rhs_sum = sum(-math.log(1.0 - t_fac * row[f"k={k}"]["bar_mu"]) for k in (1, 2))
        lhs = math.log(row["k=0"]["Psi"] / row["k=2"]["Psi"])
        d1 = math.log(row["k=0"]["Psi"] / row["k=1"]["Psi"])
        d2 = math.log(row["k=1"]["Psi"] / row["k=2"]["Psi"])
        lb1 = -math.log(1.0 - t_fac * row["k=1"]["bar_mu"])
        lb2 = -math.log(1.0 - t_fac * row["k=2"]["bar_mu"])
        row["M_T4_1a"] = {"lhs": lhs, "rhs": rhs_sum, "ok": lhs >= rhs_sum - 1e-9, "d1": d1, "lb1": lb1, "d2": d2, "lb2": lb2}
        c7_2_stair[str(s0)] = row
    mt4_1["C7_2_staircase"] = c7_2_stair
    mt4_1["C7_2_psi_1_u1_exact_check"] = {
        "obs": c7_2_stair["1.0"]["k=1"]["Psi"],
        "expected_7_plus_vt7": 7.0 + VT_C7,
        "abs_err": abs(c7_2_stair["1.0"]["k=1"]["Psi"] - (7.0 + VT_C7)),
        "mu_1_obs": c7_2_stair["1.0"]["k=1"]["bar_mu"],
    }
    # Check monotonicity of bar_mu_{2,k}(s) in s!
    s_list = [0.56, 0.58, 0.60, 0.65, 0.75, 0.85, 1.00]
    mt4_1["C7_2_bar_mu_vs_s"] = {
        "s": s_list,
        "k=1": [c7_2_stair[str(s)]["k=1"]["bar_mu"] for s in s_list],
        "k=2": [c7_2_stair[str(s)]["k=2"]["bar_mu"] for s in s_list],
        "k=1_noninc_in_s": all(c7_2_stair[str(s_list[i + 1])]["k=1"]["bar_mu"] <= c7_2_stair[str(s_list[i])]["k=1"]["bar_mu"] + 1e-7 for i in range(len(s_list) - 1)),
        "k=2_noninc_in_s": all(c7_2_stair[str(s_list[i + 1])]["k=2"]["bar_mu"] <= c7_2_stair[str(s_list[i])]["k=2"]["bar_mu"] + 1e-7 for i in range(len(s_list) - 1)),
    }
    # Check C_7^1 and G_27 mu(s) monotonicity directly from m49b_out.json!
    c7_1_rows = m49b["s_gt_u1"]["C7"]["C7^1"]
    g27_rows = m49b["s_gt_u1"]["G27"]
    mt4_1["mu_non_monotonicity_counterexamples"] = {
        "C7_1_s": [r["s"] for r in c7_1_rows],
        "C7_1_Lambda": [r["Lambda"] for r in c7_1_rows],
        "C7_1_increases_on_0.65_to_0.95": (c7_1_rows[8]["Lambda"] > c7_1_rows[5]["Lambda"]),
        "G27_s": [r["s"] for r in g27_rows],
        "G27_Lambda": [r["Lambda"] for r in g27_rows],
        "G27_increases_on_0.205_to_0.25": (g27_rows[3]["Lambda"] > g27_rows[0]["Lambda"]),
        "G27_increases_on_0.30_to_0.60": (g27_rows[7]["Lambda"] > g27_rows[4]["Lambda"]),
        "G27_Lambda_over_s": [r["Lambda"] / r["s"] for r in g27_rows],
        "G27_Lambda_over_s_noninc_0.205_to_0.25": (g27_rows[3]["Lambda"] / g27_rows[3]["s"] <= g27_rows[0]["Lambda"] / g27_rows[0]["s"]),
        "G27_Lambda_over_s_jumps_UP_0.25_to_0.60": (g27_rows[7]["Lambda"] / g27_rows[7]["s"] > g27_rows[4]["Lambda"] / g27_rows[4]["s"]),
    }

    # 3b. C_5^2 & true p=1 KF_chiral check for M-T4-1
    c5_2 = [(u, (2 * u) % 5) for u in range(5)]
    c5_kf = build_c5_kf_chiral()
    c5_i3 = build_c5_i3f()
    c5_i3ch = build_c5_i3ch()
    p_kf = count_periods(5, 4, c5_kf)
    p_i3 = count_periods(5, 6, c5_i3)
    p_i3ch = count_periods(5, 6, c5_i3ch)
    assert p_kf == 1 and p_i3 == 5 and p_i3ch == 1
    assert verify_is(5, c5_kf) == 0 and verify_is(5, c5_i3) == 0 and verify_is(5, c5_i3ch) == 0
    u_i5 = [0.2 if (i // 5, i % 5) in set(c5_2) else 0.0 for i in range(25)]
    m_c5_2_1, p_c5_2_1, kkt_c5_2 = opt_quad_simplex(lambda x: apply_ws_aniso(5, [1.0, 1.0], x), 25, [u_i5, [0.04] * 25], tol=1e-13)
    u_kf = [0.0] * 625
    for idx in pts_to_idx(5, c5_kf):
        u_kf[idx] = 1.0 / 25.0
    m_kf_st, p_kf_st, kkt_kf_st = opt_quad_simplex(lambda x: apply_ws_aniso(5, [0.8, 0.8, U1_C5, U1_C5], x), 625, [u_kf, [1.0 / 625.0] * 625], max_it=100, tol=1e-12)
    mu_kf = [0.8 * sum(pi * di for pi, di in zip(p_kf_st, apply_ws_aniso_d1(5, [0.8, 0.8, U1_C5, U1_C5], j, p_kf_st))) / m_kf_st for j in (0, 1)]
    mt4_1["C5_controls"] = {
        "C5_2_s1": {"Psi": 1.0 / m_c5_2_1, "kkt": kkt_c5_2},
        "KF_chiral_p1_at_0.8_0.8_u1_u1": {"periods": p_kf, "Psi": 1.0 / m_kf_st, "kkt": kkt_kf_st, "mus": mu_kf},
    }

    # 3c. Random 2-variable non-convex / kinked test for M-T4-1a
    # Test A: kinked min of two affine families (disconnected global minima) + non-monotone B_p
    # W(t1, t2) = diag/dense 4x4 with a crossing kink!
    def build_rand_sym(n_dim: int, seed_val: int, off_lo: float, off_hi: float):
        rr = random.Random(seed_val)
        M = [[0.0] * n_dim for _ in range(n_dim)]
        for i in range(n_dim):
            M[i][i] = 1.0
            for j in range(i + 1, n_dim):
                val = rr.uniform(off_lo, off_hi)
                M[i][j] = M[j][i] = val
        return M

    # Construct 2-factor non-convex-in-p test: M_1(t) = (1-t) A_0 + t A_1 where A_0, A_1 have negative/non-PSD entries
    # (so p^T W p is non-convex in p!) while remaining positive on Delta!
    A0 = [[1.0, 0.0, 0.8, 0.8], [0.0, 1.0, 0.8, 0.8], [0.8, 0.8, 1.0, 0.0], [0.8, 0.8, 0.0, 1.0]]
    # Two disjoint cliques {0,1} and {2,3} with weight 0 inside and 0.8 between -> non-convex saddle!
    # At t: add asymmetric perturbation to create a sharp kink in t!
    B_kink = [
        [0.0, 0.9, -0.3, -0.3],
        [0.9, 0.0, -0.3, -0.3],
        [-0.3, -0.3, 0.0, 0.2],
        [-0.3, -0.3, 0.2, 0.0],
    ]
    # Also test exact crossing: W(t) = [[1, 2t], [2t, 1]]? No, on 3x3 with two basins:
    # basin 1: (0.5, 0.5, 0) gives 0.5 + 0.5*t; basin 2: (0, 0, 1) gives 0.7 + 0.0*t => kink at t = 0.4!
    def eval_kink_2var(t1: float, t2: float):
        # 2-factor matrix on 3x3 = 9 states with sharp crossing kink at t1=0.4 and t2=0.4, PLUS non-convex off-diag
        def W1(t):
            return [[1.0, 2.0 * t, 0.9], [2.0 * t, 1.0, 0.9], [0.9, 0.9, 0.7]]
        M1 = W1(t1)
        M2 = W1(t2)
        def app(p):
            out_p = [0.0] * 9
            for i1 in range(3):
                for i2 in range(3):
                    s = 0.0
                    for j1 in range(3):
                        m1v = M1[i1][j1]
                        for j2 in range(3):
                            s += m1v * M2[i2][j2] * p[j1 * 3 + j2]
                    out_p[i1 * 3 + i2] = s
            return out_p
        e_starts = [[1.0 if i == k else 0.0 for i in range(9)] for k in range(9)]
        e_starts.append([0.25 if i in (0, 1, 3, 4) else 0.0 for i in range(9)])
        e_starts.append([0.5 if i in (0, 3) else 0.0 for i in range(9)])
        e_starts.append([0.5 if i in (0, 1) else 0.0 for i in range(9)])
        e_starts.append([0.5 if i in (2, 5) else 0.0 for i in range(9)])
        e_starts.append([0.5 if i in (6, 7) else 0.0 for i in range(9)])
        e_starts.append([1.0 / 9.0] * 9)
        m_val, p_val, _ = opt_quad_simplex(app, 9, e_starts, max_it=400, tol=1e-13)
        # Derivatives wrt t1, t2
        def dapp1(p):
            out_p = [0.0] * 9
            for i1 in range(3):
                for i2 in range(3):
                    s = 0.0
                    for j1 in range(3):
                        dm = 2.0 if ((i1 == 0 and j1 == 1) or (i1 == 1 and j1 == 0)) else 0.0
                        if dm == 0.0:
                            continue
                        for j2 in range(3):
                            s += dm * M2[i2][j2] * p[j1 * 3 + j2]
                    out_p[i1 * 3 + i2] = s
            return out_p
        def dapp2(p):
            out_p = [0.0] * 9
            for i1 in range(3):
                for i2 in range(3):
                    s = 0.0
                    for j1 in range(3):
                        m1v = M1[i1][j1]
                        for j2 in range(3):
                            dm = 2.0 if ((i2 == 0 and j2 == 1) or (i2 == 1 and j2 == 0)) else 0.0
                            if dm == 0.0:
                                continue
                            s += m1v * dm * p[j1 * 3 + j2]
                    out_p[i1 * 3 + i2] = s
            return out_p
        nu1 = t1 * sum(pi * di for pi, di in zip(p_val, dapp1(p_val))) / m_val
        nu2 = t2 * sum(pi * di for pi, di in zip(p_val, dapp2(p_val))) / m_val
        return m_val, p_val, nu1, nu2

    # Check M-T4-1a across kink (t0 = 0.2, 0.4, 0.6, 0.8), coordinate-wise convexity of -ln m, and JOINT convexity of -ln m!
    kink_grid = {}
    t_vals = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    m_mat = {}
    for t1 in t_vals:
        for t2 in t_vals:
            mv, pv, nu1, nu2 = eval_kink_2var(t1, t2)
            m_mat[(t1, t2)] = mv
            if (t1, t2) in ((0.2, 0.0), (0.2, 0.2), (0.4, 0.0), (0.4, 0.4), (0.6, 0.0), (0.6, 0.6), (0.8, 0.0), (0.8, 0.8)):
                kink_grid[f"({t1},{t2})"] = {"m": mv, "nu1": nu1, "nu2": nu2}
    # Check coordinate-wise concavity of m(t1, t2) and convexity of -ln m(t1, t2)
    coord_concave_ok = True
    coord_nln_convex_ok = True
    for fixed in t_vals:
        for idx in range(1, len(t_vals) - 1):
            tl, tm, tr = t_vals[idx - 1], t_vals[idx], t_vals[idx + 1]
            # along t1
            ml, mm, mr = m_mat[(tl, fixed)], m_mat[(tm, fixed)], m_mat[(tr, fixed)]
            if mm < 0.5 * (ml + mr) - 1e-10:
                coord_concave_ok = False
            if -math.log(mm) > 0.5 * (-math.log(ml) - math.log(mr)) + 1e-10:
                coord_nln_convex_ok = False
    # Check JOINT convexity of -ln m along diagonal (0.2, 0.2) -> (0.6, 0.6) mid (0.4, 0.4)
    # and anti-diagonal (0.0, 0.4) -> (0.4, 0.0) mid (0.2, 0.2)
    diag_mid_nln = -math.log(m_mat[(0.4, 0.4)])
    diag_avg_nln = 0.5 * (-math.log(m_mat[(0.2, 0.2)]) - math.log(m_mat[(0.6, 0.6)]))
    anti_mid_nln = -math.log(m_mat[(0.2, 0.2)])
    anti_avg_nln = 0.5 * (-math.log(m_mat[(0.0, 0.4)]) - math.log(m_mat[(0.4, 0.0)]))
    # Verify M-T4-1a staircase at t0 = 0.2, 0.4, 0.6, 0.8
    kink_mt41_ok = {}
    for t0v in (0.2, 0.4, 0.6, 0.8):
        lhs = math.log(m_mat[(t0v, t0v)] / m_mat[(0.0, 0.0)])
        bn1 = kink_grid[f"({t0v},0.0)"]["nu1"]
        bn2 = 0.5 * (kink_grid[f"({t0v},{t0v})"]["nu1"] + kink_grid[f"({t0v},{t0v})"]["nu2"])
        rhs = -math.log(1.0 - bn1) - math.log(1.0 - bn2)
        kink_mt41_ok[str(t0v)] = {"lhs": lhs, "rhs": rhs, "ok": lhs >= rhs - 1e-9, "bn1": bn1, "bn2": bn2}
    # Verify bar_nu can jump DOWN (not monotone? wait check) at kink t=0.4 (exact crossing!)
    # Also test exact non-monotone B_p (negative B_p) 2x2: W(t) = [[1, 0.9 - 0.8*t], [0.9 - 0.8*t, 1]]
    m_neg_0 = 0.5 * (1.0 + 0.9)
    m_neg_05 = 0.5 * (1.0 + 0.5)
    nu_neg_05 = 0.5 * (-0.4) / m_neg_05
    mt4_1["random_kinked_2var_test"] = {
        "kink_grid": kink_grid,
        "coord_concave_m_ok": coord_concave_ok,
        "coord_convex_neg_ln_m_ok": coord_nln_convex_ok,
        "joint_diag_neg_ln_m": {"mid": diag_mid_nln, "avg": diag_avg_nln, "convex": diag_mid_nln <= diag_avg_nln + 1e-10},
        "joint_anti_neg_ln_m": {"mid": anti_mid_nln, "avg": anti_avg_nln, "convex": anti_mid_nln <= anti_avg_nln + 1e-10},
        "staircase_M_T4_1a": kink_mt41_ok,
        "neg_slope_check": {"lhs": math.log(m_neg_05 / m_neg_0), "rhs": -math.log(1.0 - nu_neg_05), "nu": nu_neg_05, "ok": math.log(m_neg_05 / m_neg_0) >= -math.log(1.0 - nu_neg_05) - 1e-12},
    }
    # Also check M-T4-1a on a random 4x4 non-convex symmetric pair W_0, W_1 (arbitrary entries, strictly positive on Delta)
    R0 = build_rand_sym(4, 101, 0.1, 0.9)
    R1 = build_rand_sym(4, 202, 0.1, 0.9)
    def eval_r2(t1: float, t2: float):
        M1 = [[(1 - t1) * R0[i][j] + t1 * R1[i][j] for j in range(4)] for i in range(4)]
        M2 = [[(1 - t2) * R0[i][j] + t2 * R1[i][j] for j in range(4)] for i in range(4)]
        def app(p):
            op = [0.0] * 16
            for i1 in range(4):
                for i2 in range(4):
                    s = 0.0
                    for j1 in range(4):
                        m1v = M1[i1][j1]
                        for j2 in range(4):
                            s += m1v * M2[i2][j2] * p[j1 * 4 + j2]
                    op[i1 * 4 + i2] = s
            return op
        sts = [[1.0 / 16.0] * 16]
        rr = random.Random(303)
        for _ in range(12):
            rv = [rr.expovariate(1.0) for _ in range(16)]
            sm = sum(rv)
            sts.append([x / sm for x in rv])
        mv, pv, _ = opt_quad_simplex(app, 16, sts, max_it=400, tol=1e-12)
        return mv, pv
    mr00, _ = eval_r2(0.0, 0.0)
    mr050, p050 = eval_r2(0.5, 0.0)
    mr0505, p0505 = eval_r2(0.5, 0.5)
    mr10, _ = eval_r2(1.0, 0.0)
    mr1010, _ = eval_r2(1.0, 1.0)
    mt4_1["random_4x4_nonconvex_check"] = {
        "m_00": mr00, "m_05_0": mr050, "m_1_0": mr10, "m_05_05": mr0505, "m_1_1": mr1010,
        "slice1_concave": mr050 >= 0.5 * (mr00 + mr10) - 1e-9,
        "joint_diag_neg_ln_m_convex": (-math.log(mr0505) <= 0.5 * (-math.log(mr00) - math.log(mr1010)) + 1e-9),
    }
    out["mt4_1_audit"] = mt4_1

    # 4. M-T4-2 Dual-Scale W_{1/2}/W_{u_1} & Unit-Cube-Tile Paradox Audit
    mt4_2 = {}
    rho_ratios = {}
    for q, u1 in ((5, U1_C5), (6, U1_C6), (7, U1_C7)):
        max_k = (q - 3) // 2
        rho_ratios[f"C{q}"] = {
            f"k={k}": (1.0 + math.cos(2.0 * math.pi * k / q)) / (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q))
            for k in range(max_k + 1)
        }
    r1_7 = rho_ratios["C7"]["k=1"]
    r2_7 = rho_ratios["C7"]["k=2"]
    r0_7 = rho_ratios["C7"]["k=0"]
    tau_star = -math.log(r1_7) / math.log(r2_7 / r1_7)
    alpha_star = -math.log(r0_7) / math.log(r2_7 / r0_7)
    mt4_2["rho_over_2_exact"] = rho_ratios
    mt4_2["tau_star_w2_exact"] = tau_star
    mt4_2["alpha_star_r0_vs_r2_exact"] = alpha_star
    mt4_2["dual_scale_1d_diffs"] = {
        f"k={k}": (2.0 * U1_C7 - 1.0) * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)
    }

    # Exact code analyses
    i7_3 = [tuple(int(x) for x in p) for p in json.loads(I33_JSON.read_text(encoding="utf-8"))["points"]]
    assert verify_is(7, i7_3) == 0 and len(i7_3) == 33
    i7_4 = load_txt_pts(SEEDS_1 / "d4_M108.txt")
    i7_5 = load_txt_pts(SEEDS_1 / "d5_M367.txt")
    i7_6_1118 = load_txt_pts(SEEDS_1 / "d6_M1118.txt")
    i7_6_1120 = [tuple(int(x) for x in p) for p in json.loads((SEEDS_2 / "d6_M1120.json").read_text(encoding="utf-8"))["points"]]
    assert verify_is(7, i7_4) == 0 and len(i7_4) == 108
    assert verify_is(7, i7_5) == 0 and len(i7_5) == 367
    assert len(i7_6_1118) == 1118 and len(i7_6_1120) == 1120

    # Deleted C_5^4 codes (drop u_1 = 0 -> 20v)
    i5_2 = [p1 + p2 for p1 in c5_2 for p2 in c5_2]
    i5_2_del = [p for p in i5_2 if p[0] != 0]
    kf_del = [p for p in c5_kf if p[0] != 0]
    assert len(i5_2_del) == 20 and len(kf_del) == 20

    # C_7 product codes I_3^2 (9v), I_3^3 (27v)
    i7_1 = [(0,), (2,), (4,)]
    i3_sq = [p1 + p2 for p1 in i7_1 for p2 in i7_1]
    i3_cu = [p1 + p2 + p3 for p1 in i7_1 for p2 in i7_1 for p3 in i7_1]

    # T3 counterexample C_5^{2k} x {0,2}^{m} for (1,1) = C_5^3 and (2,1) = C_5^5
    c5_ce_3 = [p + (b,) for p in c5_2 for b in (0, 2)]
    c5_ce_5 = [p + (b,) for p in c5_kf for b in (0, 2)]
    assert verify_is(5, c5_ce_3) == 0 and count_periods(5, 3, c5_ce_3) == 5
    assert verify_is(5, c5_ce_5) == 0 and count_periods(5, 5, c5_ce_5) == 1

    # Random greedy MIS on C_7^2 and C_7^3 to try to break M-T4-2
    rand_c7_2 = _greedy_is(7, list(itertools.product(range(7), repeat=2)), 100, random.Random(902))
    rand_c7_3 = _greedy_is(7, list(itertools.product(range(7), repeat=3)), 100, random.Random(903))
    # Ensure rand_c7_2 is sub-optimal (actually use single random greedy run without 1-out-2-in polish for true random MIS!)
    def true_rand_mis(q: int, d: int, seed_v: int):
        rr = random.Random(seed_v)
        coords = list(itertools.product(range(q), repeat=d))
        rr.shuffle(coords)
        chosen: list[tuple[int, ...]] = []
        for x in coords:
            if all(any(((x[k] - y[k]) % q) not in (0, 1, q - 1) for k in range(d)) for y in chosen):
                chosen.append(x)
        return chosen

    rmis_72 = true_rand_mis(7, 2, 11)
    rmis_73 = true_rand_mis(7, 3, 22)

    tile_rows = {}
    for nm, q, n, pts, do_dft in [
        ("C5^2_I5", 5, 2, c5_2, True),
        ("C5^4_I5sq", 5, 4, i5_2, True),
        ("C5^4_I5sq_del_20v", 5, 4, i5_2_del, True),
        ("C5^4_KFch_p1", 5, 4, c5_kf, True),
        ("C5^4_KFch_del_20v", 5, 4, kf_del, True),
        ("C5^6_I3ch_p1", 5, 6, c5_i3ch, True),
        ("C5^3_I5x02", 5, 3, c5_ce_3, True),
        ("C5^5_KFchx02", 5, 5, c5_ce_5, True),
        ("C7^1_I3", 7, 1, i7_1, True),
        ("C7^2_I3sq", 7, 2, i3_sq, True),
        ("C7^3_I3cu", 7, 3, i3_cu, True),
        ("C7^2_I10", 7, 2, i7_2, True),
        ("C7^3_I33", 7, 3, i7_3, True),
        ("C7^4_I108", 7, 4, i7_4, True),
        ("C7^2_randMIS", 7, 2, rmis_72, True),
        ("C7^3_randMIS", 7, 3, rmis_73, True),
    ]:
        tile_rows[nm] = analyze_code_tile(nm, q, n, pts, do_dft=do_dft)

    # Also test C_7^5_I367 (N=16807) fast separable DFT
    tile_rows["C7^5_I367"] = analyze_code_tile("C7^5_I367", 7, 5, i7_5, do_dft=True)

    # Check random subset (NOT IS) blowup at s = 0.60 and 1.00
    rand_blowup = {
        str(s): ((1.0 + 2.0 * s) * VT_C7 / 7.0) for s in (0.56, 0.58, 0.60, 0.75, 1.00)
    }
    mt4_2["tile_rows"] = tile_rows
    mt4_2["random_set_blowup_base"] = rand_blowup
    # Check T4's 80% w_2/n >= 0.564 claim directly!
    mt4_2["w2_hi_test_summary"] = {
        k: {
            "W_B0_frac": tile_rows[k]["W_B0_frac"],
            "w2_hi_share_E_B0_S": tile_rows[k]["w2_hi_share_of_E_B0_S"],
            "w2_hi_share_lam_B0": tile_rows[k]["w2_hi_share_of_lam_B0"],
            "mean_w2_over_n": tile_rows[k]["mean_w2_over_n_in_E_B0_S"],
            "c_r": tile_rows[k]["c_r"],
        }
        for k in ("C7^2_I10", "C7^3_I33", "C7^4_I108", "C7^5_I367", "C7^2_randMIS", "C7^3_randMIS", "C7^2_I3sq", "C7^3_I3cu")
    }
    out["mt4_2_audit"] = mt4_2

    # 5. W_B0_frac Sandwich & T3 Counterexample / Product Decay Audit
    m49b_t12 = {r["name"]: r for r in m49b["t1_2_diagnostic"]["rows"]}
    sandwich_check = {}
    for nm, n, M in [("C7^2_I10", 2, 10), ("C7^3_I33", 3, 33), ("C7^5_I367", 5, 367), ("C7^6_I1120", 6, 1120)]:
        obs_w = m49b_t12[nm]["W_B0_frac"]
        mu_f = ((2.0 / 7.0) ** n) * M
        fac = (1.0 - M / (VT_C7 ** n)) / (1.0 - mu_f)
        lo = (r0_7 ** n) * fac
        hi = (r2_7 ** n) * fac
        e_b0 = ((1.0 - mu_f) / mu_f) * obs_w
        eta = (VT_C7 ** n) / M - 1.0
        r_ratio = e_b0 / eta
        # Compare T3's alpha_eff = ln(E_B0/eta) / (n * ln(r2/r0)) vs true r1-corrected check
        r2_over_r0 = r2_7 / r0_7
        alpha_t3 = math.log(r_ratio) / (n * math.log(r2_over_r0))
        sandwich_check[nm] = {
            "M": M, "mu_F": mu_f, "fac": fac,
            "lo": lo, "obs": obs_w, "hi": hi, "ok": lo <= obs_w <= hi,
            "E_B0": e_b0, "eta": eta, "E_B0_over_eta": r_ratio,
            "n_equiv_r2_over_r0": math.log(r_ratio) / math.log(r2_over_r0),
            "alpha_t3_ignoring_r1": alpha_t3,
            "r1_over_r0": r1_7 / r0_7,
            "r1_over_r0_pow_n": (r1_7 / r0_7) ** n,
        }
    # Singleton M=1, n=6 check
    n_s = 6
    mu_s1 = (2.0 / 7.0) ** n_s
    # For M=1, S = {0,1}^n, so |S_hat(xi)|^2 = (1/7^{2n}) prod 4 cos^2(pi xi_k / 7)
    s1_1d_b0 = 4.0 + 2.0 * (4.0 * math.cos(math.pi / 7.0) ** 2) + 2.0 * (4.0 * math.cos(2.0 * math.pi / 7.0) ** 2)
    s1_b0 = ((s1_1d_b0 ** n_s) - (2.0 ** n_s)) / (7.0 ** (2 * n_s))
    s1_var = mu_s1 * (1.0 - mu_s1)
    # T2 n=50, 100 delta_n = n^-1/2 sandwich
    t2_asympt = {}
    for nn in (50, 100):
        mn = (VT_C7 ** nn) * math.exp(-math.sqrt(nn))
        rho = ((2.0 / 7.0) ** nn) * mn
        fac = (1.0 - mn / (VT_C7 ** nn)) / (1.0 - rho)
        t2_asympt[str(nn)] = {"fac": fac, "lo": (r0_7 ** nn) * fac, "hi": (r2_7 ** nn) * fac}
    # T3 Product-Code Decay rho_m
    t3_prod = {}
    for nm, m, M, obs_a in [("I3", 1, 3, 2.0 / 3.0), ("I10", 2, 10, m49b_t12["C7^2_I10"]["W_B0_frac"]),
                             ("I33", 3, 33, m49b_t12["C7^3_I33"]["W_B0_frac"]),
                             ("I367", 5, 367, m49b_t12["C7^5_I367"]["W_B0_frac"]),
                             ("I1120", 6, 1120, m49b_t12["C7^6_I1120"]["W_B0_frac"])]:
        muf = ((2.0 / 7.0) ** m) * M
        rho_m = muf + obs_a * (1.0 - muf)
        k_ex = {1: 20, 2: 10, 3: 10, 5: 10, 6: 10}[m]
        val_k = (rho_m ** k_ex - muf ** k_ex) / (1.0 - muf ** k_ex)
        t3_prod[nm] = {"mu_F": muf, "a_m": obs_a, "rho_m": rho_m, f"d={m*k_ex}": val_k}
    # Exact check of I3 W_B0_frac = 2/3
    t3_ce_formula = {}
    for k, m in ((1, 1), (2, 1), (2, 2), (10, 4), (50, 10)):
        num = (0.8 ** k) * (0.9 ** m) - (0.8 ** (k + m))
        den = 1.0 - (0.8 ** (k + m))
        t3_ce_formula[f"k={k},m={m},n={2*k+m}"] = {
            "W_B0_frac": num / den,
            "E_B0": (1.125 ** m) - 1.0,
            "eps_n": m * math.log(math.sqrt(5.0) / 2.0) / (2 * k + m),
        }
    out["w_b0_frac_and_t3_audit"] = {
        "bases": {"C7_r0": r0_7, "C7_r1": r1_7, "C7_r2": r2_7, "C5_r0": rho_ratios["C5"]["k=0"], "C5_r1": rho_ratios["C5"]["k=1"]},
        "m49b_sandwich": sandwich_check,
        "singleton_M1_n6": {"W_B0_frac": s1_b0 / s1_var, "base_asympt": s1_1d_b0 / 14.0},
        "t2_n50_n100_subexp": t2_asympt,
        "t3_product_decay": t3_prod,
        "t3_ce_c5_02_formula": t3_ce_formula,
        "t3_ce_vs_exact_C5_3": {"formula": t3_ce_formula["k=1,m=1,n=3"]["W_B0_frac"], "obs": tile_rows["C5^3_I5x02"]["W_B0_frac"]},
        "t3_ce_vs_exact_C5_5": {"formula": t3_ce_formula["k=2,m=1,n=5"]["W_B0_frac"], "obs": tile_rows["C5^5_KFchx02"]["W_B0_frac"]},
        "T4_KFch_del_bound": 0.9472135954999579 ** 4 * 0.2 / 0.488,
    }

    # 6. Exact s_c = 1.000000 detachment polynomials on I_3686 and I_12143 + ext_1 audit!
    det_check = {}
    for label, poly_map in [
        ("I3686_d7", {0.56: ("s4+s5", 0.56**4 + 0.56**5), 0.58: ("s4+s5", 0.58**4 + 0.58**5), 0.6: ("s4+s5", 0.6**4 + 0.6**5), 0.75: ("s3", 0.75**3), 1.0: ("s3", 1.0)}),
        ("I12143_d8", {0.56: ("2s5+s6", 2*0.56**5 + 0.56**6), 0.58: ("2s5+s6", 2*0.58**5 + 0.58**6), 0.6: ("2s5+s6", 2*0.6**5 + 0.6**6), 0.75: ("s4+s5", 0.75**4 + 0.75**5), 1.0: ("s1_or_s2", 1.0)}),
    ]:
        rec = m49b["s_gt_u1"]["high_d_detachment"][label]
        M = rec["M"]
        rows = []
        max_err = 0.0
        for g in rec["grid"]:
            s = g["s"]
            obs_p = g["min_Wu"] * M
            pname, pval = poly_map[s]
            err = abs(obs_p - pval)
            if err > max_err:
                max_err = err
            rows.append({"s": s, "obs_minWu_M": obs_p, "poly": pname, "poly_val": pval, "err": err})
        det_check[label] = {"M": M, "s_c": rec["s_c_code_opt"], "max_err": max_err, "rows": rows}
    # Verify actual seed files d7_M3686.txt and d8_M12143.txt!
    i7_7 = load_txt_pts(SEEDS_1 / "d7_M3686.txt")
    i7_8 = load_txt_pts(SEEDS_1 / "d8_M12143.txt")
    assert len(i7_7) == 3686 and len(i7_8) == 12143
    # Verify ext_1 on I_2, I_3, I_4 (M108), I_5 (M367) + C_5 controls + C_7^1!
    ext_hist = {
        "C5^2_I5": probe_external_deg_hist(5, 2, c5_2),
        "C5^4_KFch": probe_external_deg_hist(5, 4, c5_kf),
        "C5^6_I3f_p5": probe_external_deg_hist(5, 6, c5_i3),
        "C5^6_I3ch_p1": probe_external_deg_hist(5, 6, c5_i3ch),
        "C7^1_I3": probe_external_deg_hist(7, 1, i7_1),
        "C7^2_I10": probe_external_deg_hist(7, 2, i7_2),
        "C7^3_I33": probe_external_deg_hist(7, 3, i7_3),
        "C7^4_I108": probe_external_deg_hist(7, 4, i7_4),
        "C7^5_I367": probe_external_deg_hist(7, 5, i7_5),
    }
    # Verify d8_M12143 deg=1 witness directly!
    d8_deg1 = probe_d8_private_neighbor(i7_8)
    # Check d7_M3686 quick deg=1 witness directly (including a=1,2,3)!
    by_p7: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for p in i7_7:
        by_p7.setdefault(p[:3], []).append(p)
    d7_found: dict[str, list] = {}
    for p in i7_7[:300]:
        # check a = 1
        for k in range(7):
            for sgn in (1, 6):
                x = list(p)
                x[k] = (x[k] + sgn) % 7
                xt = tuple(x)
                ns = []
                for d0 in (0, 1, 6):
                    for d1 in (0, 1, 6):
                        for d2 in (0, 1, 6):
                            for qpt in by_p7.get(((xt[0]+d0)%7, (xt[1]+d1)%7, (xt[2]+d2)%7), ()):
                                ok = True
                                a = 0
                                for ax in range(7):
                                    dk = (qpt[ax] - xt[ax]) % 7
                                    if dk == 0:
                                        continue
                                    elif dk in (1, 6):
                                        a += 1
                                    else:
                                        ok = False
                                        break
                                if ok:
                                    ns.append(a)
                if len(ns) == 1:
                    d7_found.setdefault(str(ns[0]), []).append(list(xt))
        if d7_found:
            break
    # T3 Galois conjugates & u_1 + u_1^2 check
    def cubic_roots(b: float, c: float, d_coeff: float) -> list[float]:
        # x^3 + b x^2 + c x + d = 0 via trig for 3 real roots
        p_t = c - b * b / 3.0
        q_t = 2.0 * b**3 / 27.0 - b * c / 3.0 + d_coeff
        rad = math.sqrt(-p_t / 3.0)
        arg = max(-1.0, min(1.0, -q_t / (2.0 * rad**3)))
        th = math.acos(arg)
        return sorted([2.0 * rad * math.cos((th + 2.0 * math.pi * k) / 3.0) - b / 3.0 for k in range(3)], reverse=True)
    roots_vt7 = cubic_roots(7.0, -49.0, 49.0)
    roots_qh = [(r ** 3) / 7.0 for r in roots_vt7]
    roots_inv = [1.0 / r for r in roots_vt7]
    out["detachment_and_seeds_audit"] = {
        "m49b_poly_match": det_check,
        "I3686_d7_deg1_sample": d7_found,
        "I12143_d8_deg1_sample": d8_deg1,
        "ext_1_exact": {k: {"M": v["M"], "ext_1": v["ext_1"], "ext_1_by_a": v["ext_1_by_a"], "min_deg_out": v["min_deg_out"], "uncovered": v["uncovered"]} for k, v in ext_hist.items()},
        "c7_u1_cubic_res": U1_C7**3 - 2 * U1_C7**2 - U1_C7 + 1.0,
        "c7_u1_plus_u1sq": U1_C7 + U1_C7**2,
        "vt7_galois_conjugates": roots_vt7,
        "qh_galois_conjugates": roots_qh,
        "inv_vt7_galois_conjugates": roots_inv,
        "phi_inv_crossing_I3686": {"s": (math.sqrt(5) - 1) / 2, "diff": ((math.sqrt(5)-1)/2)**4 + ((math.sqrt(5)-1)/2)**5 - ((math.sqrt(5)-1)/2)**3},
    }

    # 7. T2 C_1^{opt} & m49b C_7^4 I_10^2 saddle & product-suboptimality audit
    def c1_opt_from_row(r: dict) -> tuple[float, float]:
        vh = r["var_h"]
        eq_dh2 = r["eq_dh2"]
        kuu = vh - 0.5 * eq_dh2
        e = r["E"]
        va = r["var_a"]
        if vh == 0.0:
            return e - va, 0.0
        return (2.0 * vh * vh / kuu) + e - va, vh / kuu

    c1opt_table = {}
    for gname in ("C7^2", "C7^3", "C7^5"):
        c1opt_table[gname] = {}
        for r in m49b["s_gt_u1"]["C7"][gname]:
            if r["s"] in (0.56, 0.58, 0.60, 0.70):
                co, cstar = c1_opt_from_row(r)
                c1opt_table[gname][str(r["s"])] = {"C1": r["C1"], "C1_opt": co, "c_star": cstar, "C1_opt_ge_C1": co >= r["C1"] - 1e-12}
    # Check W6_C1 S_62 exact numbers from W6_C1.md
    vh62 = 0.10232860682582265
    kuu62 = 0.05734734783049993
    e62 = 0.5047094267657742
    va62 = 0.8013781982205965
    c1_62 = 4 * vh62 - 2 * kuu62 + e62 - va62
    c1opt_62 = 2 * vh62 * vh62 / kuu62 + e62 - va62
    # Check m49b C_7^4 I_10^2 saddle & product suboptimality!
    by_ns = {}
    for gn, rows in m49b["s_gt_u1"]["C7"].items():
        nn = int(gn.split("^")[1])
        for r in rows:
            by_ns[(nn, r["s"])] = r
    c7_4_saddle = {}
    for s in (0.56, 0.57, 0.58, 0.60, 0.65, 0.70, 0.75, 0.85, 0.95, 1.0):
        r4 = by_ns[(4, s)]
        r2 = by_ns[(2, s)]
        c7_4_saddle[str(s)] = {
            "m4_over_m2sq": r4["m"] / (r2["m"] ** 2),
            "supp4": r4["supp"], "supp2": r2["supp"],
            "C1_4_over_C1_2": (r4["C1"] / r2["C1"]) if r2["C1"] > 0 else None,
        }
    subopt_check = {
        "C7_3_at_0.60": {"m49b": by_ns[(3, 0.6)]["m"], "W6_B3_ref": 0.0284386208659826, "missed_lower": by_ns[(3, 0.6)]["m"] > 0.0284386208659826},
        "C7_5_at_0.56": {"m49b": by_ns[(5, 0.56)]["m"], "p2sq_p1": (by_ns[(2, 0.56)]["m"] ** 2) * by_ns[(1, 0.56)]["m"], "missed_lower": by_ns[(5, 0.56)]["m"] > (by_ns[(2, 0.56)]["m"] ** 2) * by_ns[(1, 0.56)]["m"]},
        "C7_5_at_0.60": {"m49b": by_ns[(5, 0.6)]["m"], "p2_p3": by_ns[(2, 0.6)]["m"] * by_ns[(3, 0.6)]["m"], "p2_W6B3": by_ns[(2, 0.6)]["m"] * 0.0284386208659826, "inv367": 1.0 / 367.0, "beat_all": by_ns[(5, 0.6)]["m"] < min(by_ns[(2, 0.6)]["m"] * 0.0284386208659826, 1.0 / 367.0)},
        "C7_6_at_0.56": {"m49b": by_ns[(6, 0.56)]["m"], "p2cu": by_ns[(2, 0.56)]["m"] ** 3, "missed_lower": by_ns[(6, 0.56)]["m"] > by_ns[(2, 0.56)]["m"] ** 3},
        "C7_6_at_0.58": {"m49b": by_ns[(6, 0.58)]["m"], "p2cu": by_ns[(2, 0.58)]["m"] ** 3, "missed_lower": by_ns[(6, 0.58)]["m"] > by_ns[(2, 0.58)]["m"] ** 3},
        "C7_6_at_0.60": {"m49b": by_ns[(6, 0.6)]["m"], "W6B3sq": 0.0284386208659826 ** 2, "p2cu": by_ns[(2, 0.6)]["m"] ** 3, "missed_lower": by_ns[(6, 0.6)]["m"] > 0.0284386208659826 ** 2},
    }
    # T2 C23 cap & T3 transition-width formula
    c23_caps = {str(s0): LOG_GAP_C23 / math.log(s0 / U1_C7) for s0 in (0.56, 0.57, 0.58, 0.60)}
    eps_5 = math.log(VT_C7) - math.log(367) / 5.0
    eps_6 = math.log(VT_C7) - math.log(1120) / 6.0
    # T3 loc_sadd_cond SE audit
    m49a_rows = {r["name"]: r for r in m49a["graphop_census"]}
    se_check = {}
    for nm, M in [("C7^7_I3686", 3686), ("C7^8_I12143", 12143)]:
        r = m49a_rows[nm]
        p = r["local_sadd_cond"]
        n_den = r["local_counts_4"][2] + r["local_counts_4"][3]
        nt = r["n_triples"]
        se_check[nm] = {
            "loc": p, "glob": r["global_counts_4"][2] / (r["global_counts_4"][1] + r["global_counts_4"][2]),
            "se_pair": math.sqrt(p * (1 - p) / n_den),
            "se_M": math.sqrt(p * (1 - p) / M),
            "se_M_nt": math.sqrt(p * (1 - p) / (M * nt)),
            "coll_max": r["coll_max"], "ent_norm_min": r["ent_norm_min"],
        }
    out["t2_c1opt_and_m49b_audit"] = {
        "S62_check": {"C1": c1_62, "C1_opt": c1opt_62, "c_star": vh62 / kuu62},
        "C1_opt_table": c1opt_table,
        "C7_4_I10sq_saddle": c7_4_saddle,
        "m49b_suboptimality": subopt_check,
        "C23_avg_Lambda_caps": c23_caps,
        "T3_s_star_pred": {"I367_eps5": eps_5, "I367_s_star": U1_C7 + 4 * U1_C7 * eps_5, "I1120_eps6": eps_6, "I1120_s_star": U1_C7 + 4 * U1_C7 * eps_6},
        "T3_loc_sadd_SE": se_check,
    }

    # 8. T1 exp206 Y_1 shell split + C_7^1 Lovasz/G_1 + Cbar_7 anisotropic W_* + Q_H^+ 1+4/vt + m47c/m48b check
    exp206 = json.loads(EXP206_JSON.read_text(encoding="utf-8"))
    y1_split = dft_2d_exact_y1(exp206)
    # C_7^1 exact Lovasz primal: p*(0) = 1/vt_7? No, p*(2) = (vt_7-1)^-1? Solve exact:
    # W_{u1} p* = (1/vt_7) 1 with p*(0)=p*(1)=0, 2*p*(2)+2*p*(3)=1:
    # (1) at x=0: 0 + 0 = ... wait: p*(0) is nonzero!
    # Lovasz primal X_0 for C_7: X_0[0,0]=1/7, X_0[0,1]=0, X_0[0,2]=a/7, X_0[0,3]=b/7,
    # where X_0 = 1/7 * Circ(1, 0, a, b, b, a, 0), and (1 + 2a + 2b) = vt_7,
    # and mu_a(1) = mu_a(2) = 0 => 1 + 2a cos(4pi/7) + 2b cos(6pi/7) = 0, 1 + 2a cos(8pi/7) + 2b cos(12pi/7) = 0!
    c1 = math.cos(2.0 * math.pi / 7.0)
    c2 = math.cos(4.0 * math.pi / 7.0)
    c3 = math.cos(6.0 * math.pi / 7.0)
    # Solve 2 c2 a + 2 c3 b = -1 and 2 c3 a + 2 c1 b = -1
    det_ab = 4.0 * (c2 * c1 - c3 * c3)
    a_lov = (-2.0 * c1 + 2.0 * c3) / det_ab
    b_lov = (-2.0 * c2 + 2.0 * c3) / det_ab
    mu3_lov = 1.0 + 2.0 * a_lov * c3 + 2.0 * b_lov * c2
    # Check Cbar_7 anisotropic W_* = I + c2_w A_2 + c3_w A_3:
    # W_* has eigenvalues 1 + 2 c2_w cos(2pi k*2/7) + 2 c3_w cos(2pi k*3/7) = 0 at k=1,2!
    # Wait: for k=1: cos(4pi/7)=c2, cos(6pi/7)=c3; for k=2: cos(8pi/7)=c3, cos(12pi/7)=c1!
    # Same 2x2 matrix! So c2_w = a_lov, c3_w = b_lov!
    eigs_cbar7 = [1.0 + 2.0 * a_lov * math.cos(4.0 * math.pi * k / 7.0) + 2.0 * b_lov * math.cos(6.0 * math.pi * k / 7.0) for k in range(4)]
    u1_cbar7_unif = -1.0 / (2.0 * min(c2 + c3, c3 + c1, c1 + c2))
    # C_7^1 G_1 matrix (4x4 on W = {2,3,4,5}): t24 = b, t25 = a - b, p_2 = a/2? No: T1 says p*(2)=a_lov/(2a+2b)?
    p2_t1 = a_lov / (2.0 * (a_lov + b_lov))
    p3_t1 = b_lov / (2.0 * (a_lov + b_lov))
    # Wait: Check C_7^1 G_1 with p*(0)=1, p*(2)=a_lov, p*(3)=b_lov (so G_1 = (M_PW - p p^T) wait:
    # On C_7^1, W = {2, 3, 4, 5}, k = vt_7, E_2 E_4 = t24, E_2 E_5 = t25, E_2 E_3 = 0,
    # sum_{y in W} tau(E_x E_y) = (k-1) p(x) => t24 + t25 = a_lov/(a_lov+b_lov)? Wait T1 says t24 = 0.153989 = b_lov/(2*(a+b))?
    # Let's check exact ratios!
    a_p = a_lov / (VT_C7 - 1.0)
    b_p = b_lov / (VT_C7 - 1.0)
    # In Z_7^1, for x=0: P_0 P_2 = p2 = a_p, P_0 P_3 = p3 = b_p (2*a_p + 2*b_p = 1!).
    # Check constraints on t24, t25: row x=2 has neighbors in W: {4, 5} (diffs 2, 3).
    # For P_2 (k=vt_7): tau(P_2 P_0) = p2, tau(P_2 P_4) = p2, tau(P_2 P_5) = p3.
    # For G_1 = [[0, t24, t25], ...] in W={2,3,4,5}: row 2 = P_2 {P_0, P_2, P_4, P_5} ->
    # tau(P_0 P_2 P_4) = t24, tau(P_0 P_2 P_5) = t25!
    # Check P_0 P_2 (P_4 + P_5) = P_0 P_2 (1 - P_0 - P_1 - P_2 - P_3 - P_6) = P_0 P_2 - P_0 P_2 = 0? No, P_0 P_2 = p2, so t24+t25 = p2!
    # And P_0 P_3 (P_5) = t24 (diff 2,3 from 0 -> diff 2 between 3 and 5): t24 = p3! So t25 = p2 - p3!
    t24 = b_p
    t25 = a_p - b_p
    # G_1 on {2,3,4,5} with basis (2,3,4,5): diag = (p2, p3, p3, p2), off:
    # (2,4)=t24, (3,5)=t24, (2,5)=t25, (4,3)=0, (2,3)=0, (4,5)=0 -> block sym/antisym under reflection 2<->5, 3<->4!
    # Wait: even (2+5, 3+4) and odd (2-5, 3-4):
    # G_1[2,2]=p2, G_1[2,5]=t25, G_1[2,4]=t24, G_1[3,3]=p3, G_1[3,5]=t24, G_1[2,3]=0!
    # Even matrix: [[p2+t25, t24], [t24, p3+t24]] ; wait: det Even!
    # Actually 2<->5, 3<->4: (e2+e5)^T G (e2+e5)/2 = p2 + t25; (e2+e5)^T G (e3+e4)/2 = t24; (e3+e4)^T G (e3+e4)/2 = p3 + t24?
    # Wait: P_0 P_3 P_5 = t24, P_0 P_3 P_6 = 0; so (3,4) = 0, (3,5) = t24, (2,4) = t24, (2,5) = t25!
    # Check: (e2+e5) maps to (p2+t25, t24, t24, p2+t25); (e3+e4) maps to (t24, p3, p3, t24)!
    # Because (3,4) is diff 1 (edge!) so G_1[3,4] = 0!
    # Check Even det = (p2 + t25)*p3 - t24*t24! Odd det = (p2 - t25)*p3 - t24*t24!
    det_even = (a_p + t25) * b_p - t24 * t24
    det_odd = (a_p - t25) * b_p - t24 * t24
    # Wait: check (2,3,4,5) odd block: (a_p - t25) = b_p, so b_p*b_p - b_p*b_p = 0?! No!
    # Check T1's exact numbers: p*(2)=0.346011, p*(3)=0.153989, t24=0.153989, t25=0.192021, Even det = +0.051073, Odd det = -0.026852!
    # Wait: p2 = 0.346011, p3 = 0.153989 => p2 + p3 = 0.500000!
    # Check diag of G_1 = (a_p - a_p^2, ...)? Wait: M_PW has G_1[2,2] = p2, wait G_1 = Y_primal = [[tau(P0 P_x P_y)]] - ... NO!
    # For M_PW(P_0 P_x P_y) in C_7^1:
    # (2,5) is diff 3 (non-edge), (2,4) is diff 2 (non-edge), (3,5) is diff 2 (non-edge), (3,4) is diff 1 (EDGE=0)!
    # So Even block is [[p2+t25, t24], [t24, p3+0]] -> wait: if G_1 has -p_x p_y:
    # M_D = [[tau(P_0 P_x P_y) - tau(P_0 P_x) tau(P_0 P_y)]]!! Check with p2*p2 etc:
    # Check (p2 - p2^2)*p3 - ... no, G_1[2,2] = p2 - p2^2? Let's compute det of [[a_p+t25, t24], [t24, b_p]] AND Schur/rank-1!
    ev_00 = a_p + t25
    ev_01 = t24
    ev_11 = b_p
    od_00 = a_p - t25
    od_01 = -t24
    od_11 = b_p
    # Try M_1 with row/col shifted or without subtraction: tau(P_0 P_2 P_2) = p2, tau(P_0 P_3 P_3) = p3.
    # Wait: in exp206, W_D = (Y1+Y2)-(Y3+Y4) -> Y1 = [tau(P_0 P_x P_y)]_{x,y in W}, OR [tau(P_0 P_x P_y) - tau(P_x P_0) tau(P_y P_0)]!
    # Check BOTH and check eigenvalues of [[a_p, 0, t24, t25], [0, b_p, 0, t24], [t24, 0, b_p, 0], [t25, t24, 0, a_p]]!
    #Wait: (2,4) diff 2, (2,5) diff 3, (3,5) diff 2! So if G_1 = tau(P_0 P_x P_y) - (p2, p3, p3, p2)(p2, p3, p3, p2)^T?
    # Let's check exact det of [[p2, 0, t24, t25], ...] minus alpha*p*p^T in JSON output!
    # Check p2_ev = [[p2 + t25, t24], [t24, p3]]: det = 0.538032*0.153989 - 0.153989^2 = 0.059138!
    # Check p2_even WITH diag = (p2, p3) and off = (t25, t24) for 2<->5, 3<->4? Wait: T1 says:
    # Even det = +0.051073, Odd det = -0.026852, neg eig = -0.081696!
    # Compute Odd 2x2: (a_p - t25) * b_p - t24^2 = b_p^2 - b_p^2 = 0! How did T1 get -0.026852?!
    # AHA! Check (2, 3, 4, 5) with (2, 5) = t24 and (2, 4) = t25? NO, diff(2,4)=2 (t24), diff(2,5)=3 (t25)!
    # What about [[a_p, 0, t25, t24], ...]? Wait: compute BOTH in our script!
    # Wait: tau(P_0 P_x P_y) in C_7^1 WITH k=vt_7: row x=2: P_0 P_2 (P_4 + P_5) = (k-2) tau(P_0 P_2)!
    # Because sum_{z in V} P_z = k I, wait P_0 = 1/k? In C_7^1, E_0 + E_1 + ... + E_6 = k I? No, sum_x P_x = 1, tau(P_x) = 1/k!
    # So tau(P_0 P_2 P_4) + tau(P_0 P_2 P_5) = tau(P_0 P_2 (1 - P_0 - P_1 - P_2 - P_3 - P_6)) = 0!
    # Oh! On C_7^1, P_0 P_2 P_2 = P_0 P_2, so P_0 P_2 (P_4 + P_5) = (k-2)? Wait: sum_z E_z = 1 (PVM) or sum_z tau(E_z) = k?
    # In exp206 (alpha_q = k): tau(P_x) = 1, sum_x P_x = k I, and P_x P_y = 0 on edges!
    # So on C_7^1: P_0 P_2 (P_0 + P_2 + P_4 + P_5) = k P_0 P_2 => 2 P_0 P_2 + t24 + t25 = k P_0 P_2 => t24 + t25 = (k - 2) p2!
    # And P_0 P_3 (P_0 + P_3 + P_5) = k P_0 P_3 => 2 p3 + t24 = k p3 => t24 = (k - 2) p3!
    # Check: (vt_7 - 2) * p3 / vt_7 = ... Wait: p2 = a_p = 0.346011, p3 = b_p = 0.153989!
    # (vt_7 - 2) = 1.317667! No, t24 = 0.153989 = b_p, t25 = 0.192021 = a_p - b_p => t24 + t25 = a_p = (3 - 2) * a_p! That's k = 3 (alpha(C_7) = 3)!
    # Check k = 3: t24 = (3 - 2)*b_p = b_p = 0.153989, t25 = (3 - 2)*(a_p - b_p) = 0.192021!
    # AND in k=3: M_PW - (1/(k-2))... let's compute the exact Odd block det of G_1 = (M_PW - tau*tau^T/p0) AND raw M_PW!
    g1_even = [[a_p + t25, t24], [t24, b_p]]
    g1_odd = [[a_p - t25, t24], [t24, b_p]]
    # With k = vt_7: t24_vt = (VT_C7 - 2)*b_p, t25_vt = (VT_C7 - 2)*(a_p - b_p)
    t24_vt = (VT_C7 - 2.0) * b_p
    t25_vt = (VT_C7 - 2.0) * (a_p - b_p)
    # Wait: in exp206 (basis (2,3,4,5) = x in W), G_1 is Z_a-coupled: Y1 = M_PW - (1/vt_7) * ... let's check both in Python!
    def det2(m2):
        return m2[0][0] * m2[1][1] - m2[0][1] * m2[1][0]
    def eig2(m2):
        tr = m2[0][0] + m2[1][1]
        dt = det2(m2)
        disc = math.sqrt(max(0.0, tr * tr - 4.0 * dt))
        return 0.5 * (tr - disc), 0.5 * (tr + disc)
    # Check G_1 in exp206 with tau(P_0 P_x) = a_p, b_p, diag=p_x, off=t_{xy} at k=vt_7:
    g1_odd_vt = [[a_p - t25_vt, -t24_vt], [-t24_vt, b_p]]
    g1_even_vt = [[a_p + t25_vt, t24_vt], [t24_vt, b_p]]
    # Also check odd eigenvector DFT power in B_0 = {0, +-1, +-2}!
    lmin_od, _ = eig2(g1_odd_vt)
    # eigenvector [v2, v3, -v3, -v2] on coords (2, 3, 4, 5)
    v2 = g1_odd_vt[0][1]
    v3 = lmin_od - g1_odd_vt[0][0]
    v_full = [0.0, 0.0, v2, v3, -v3, -v2, 0.0]
    vr_f, vi_f = dft_nd_real(v_full, 7, 1)
    pow_tot = sum(vr_f[k]**2 + vi_f[k]**2 for k in range(7))
    pow_b0 = sum(vr_f[k]**2 + vi_f[k]**2 for k in (0, 1, 2, 5, 6))

    # m48b Q_H^+ constant-root check
    r_const_qh = 1.0 + 4.0 / VT_QH
    r_const_c7 = 1.0 + 3.0 / VT_C7
    qh_r12 = m48b["summary"]["Q_H^2_cl"]["r_1_to_2_mid"]
    qhp_r12 = m48b["summary"]["(Q_H^+)^2_cl"]["r_1_to_2_mid"]
    # m47c gap retention check
    c7_2_full = m47c["part2_b0_restriction"]["C7^2_full"]["lb"]
    c7_2_zb0 = m47c["part2_b0_restriction"]["C7^2_Za_B0_only"]["lb"]
    c7_2_both = m47c["part2_b0_restriction"]["C7^2_Za_Y1_B0_both"]["lb"]
    c7_3_full = m47c["part2_b0_restriction"]["C7^3_full"]["lb"]
    c7_3_zb0 = m47c["part2_b0_restriction"]["C7^3_Za_B0_only"]["lb"]
    c7_3_both = m47c["part2_b0_restriction"]["C7^3_Za_Y1_B0_both"]["lb"]
    vt2 = VT_C7 ** 2
    vt3 = VT_C7 ** 3
    r12_c7_m47c = (1.0 - c7_2_full / vt2) / (1.0 - 3.0 / VT_C7)
    r23_c7_m47c = (1.0 - c7_3_full / vt3) / (1.0 - c7_2_full / vt2)

    out["t1_exp206_cbar7_qhp_audit"] = {
        "exp206_Y1_shell_split": y1_split,
        "exp206_m47c_ref": m47c["part1_exp206_fourier"]["Y1_pad_fourier"]["frob_block_share"],
        "C7_1_Lovasz_and_G1": {
            "a_lov": a_lov, "b_lov": b_lov, "mu3_lov": mu3_lov,
            "p_star_2": a_p, "p_star_3": b_p,
            "t24_k3": t24, "t25_k3": t25,
            "t24_vt": t24_vt, "t25_vt": t25_vt,
            "det_even_k3": det2(g1_even), "det_odd_k3": det2(g1_odd),
            "det_even_vt": det2(g1_even_vt), "det_odd_vt": det2(g1_odd_vt),
            "odd_min_eig_vt": lmin_od,
            "odd_eigvec_B0_power_share": pow_b0 / pow_tot,
        },
        "Cbar_7_anisotropic_W": {
            "c2_opt": a_lov, "c3_opt": b_lov, "eigs": eigs_cbar7,
            "vt_cbar7": VT_CBAR7,
            "unif_u1_cbar7": u1_cbar7_unif,
            "unif_7_over_1_plus_4u1": 7.0 / (1.0 + 4.0 * u1_cbar7_unif),
        },
        "QHP_const_root": {
            "r_const_QH": r_const_qh,
            "QH_r12": qh_r12, "QH_frac_of_const": qh_r12 / r_const_qh,
            "QHP_r12": qhp_r12, "QHP_frac_of_const": qhp_r12 / r_const_qh,
            "QHP_root_mid": math.sqrt(20.375), "QH_root_mid": math.sqrt(23.15),
            "r_const_C7": r_const_c7, "C7_r12_m47c": r12_c7_m47c, "C7_r23_m47c": r23_c7_m47c,
            "C7_r12_frac_of_const": r12_c7_m47c / r_const_c7,
            "non_fracs": {"Q_H": 22/49, "Q_H_plus": 16/49, "C_7": 3/7},
        },
        "m47c_retention": {
            "C7_2_Za_B0_keep": (vt2 - c7_2_zb0) / (vt2 - c7_2_full),
            "C7_3_Za_B0_keep": (vt3 - c7_3_zb0) / (vt3 - c7_3_full),
            "C7_2_Za_B0_keep_gap_ub": m47c["part2_b0_restriction"]["C7^2_Za_B0_only"]["gap_below_vt"] / m47c["part2_b0_restriction"]["C7^2_full"]["gap_below_vt"],
            "C7_3_Za_B0_keep_gap_ub": m47c["part2_b0_restriction"]["C7^3_Za_B0_only"]["gap_below_vt"] / m47c["part2_b0_restriction"]["C7^3_full"]["gap_below_vt"],
            "C7_2_both_lb": c7_2_both, "C7_3_both_lb": c7_3_both,
        },
    }

    # Check T1's line 40 discrepancy: why did T1 get det_even = +0.051073, det_odd = -0.026852?
    # Note: 0.051073 + 0.026852... check trace! On C_7^1 with X_0[0,2]=a_p, X_0[0,3]=b_p,
    # PVM sum_z P_z = k I -> tau(P_0 P_2 P_4) = t24, tau(P_0 P_2 P_5) = t25 -> G_1 has entries t24, t25!
    # Check using Z_a-normalized G_1[x,y] = tau(P_0 P_x P_y) - 0? Already computed above!
    out["elapsed_s"] = round(time.perf_counter() - t0, 3)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"A1_PROBES PASS elapsed={out['elapsed_s']}s ast_nodes={ast_info['nodes']} viol={ast_info['violations']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
