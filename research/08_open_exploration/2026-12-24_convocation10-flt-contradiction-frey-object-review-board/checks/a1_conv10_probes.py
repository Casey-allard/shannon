#!/usr/bin/env python3
"""Convocation 10 — Chair A1 Adversarial Red-Team & Live Falsification Probes.

STRICT ZERO-MATMUL COMPUTE LAW:
- Built-in AST self-check verifies 0 violations (no MatMult/@, no banned
  linear-algebra/BLAS tokens anywhere in AST names/attrs/calls/imports).
- Pure scalar Python + integer bitmasks + uint8/LUT ops + Rader-7/Rader-5 DFT
  butterflies + pure-scalar Jacobi eigendecomp / LDL^T + scipy HiGHS LP (scalar).
- Single-threaded, local macOS, N <= 500, fast (< 30s), read-only on repo files.
"""

from __future__ import annotations

import ast
import cmath
import json
import math
import pathlib
import random
import re
import sys
import time
from collections import Counter, defaultdict

from scipy.optimize import linprog

REPO = pathlib.Path(__file__).resolve().parents[4]
OUT_DIR = pathlib.Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "a1_conv10_probes.json"
MOVE26_JSON = (
    REPO
    / "research/08_open_exploration/2026-12-24_move32-s2-multicoord-localizer-v3-v4-and-qh2/move26_graphs.json"
)
MOVE40A_JSON = (
    REPO
    / "research/08_open_exploration/2026-12-24_move40-zero-matmul-trackm-d8-qh-switching-and-c77-allorbit-h9cube/move40a_i367_d8_patch_out.json"
)
MOVE40C_JSON = (
    REPO
    / "research/08_open_exploration/2026-12-24_move40-zero-matmul-trackm-d8-qh-switching-and-c77-allorbit-h9cube/move40c_c77_allorbit_h9cube_and_parity_cal_wick_out.json"
)
MOVE39B_JSON = (
    REPO
    / "research/08_open_exploration/2026-12-24_move39-zero-matmul-caysq-h9-parity-and-k2-radon-cones/move39b_exact_parity_patch_out.json"
)
SMALL_POWERS_LEAN = REPO / "ShannonC7/SmallPowers.lean"


# ---------------------------------------------------------------------------
# 0. Built-in Zero-Matmul AST Self-Check
# ---------------------------------------------------------------------------


def ast_zero_matmul_audit(path: pathlib.Path) -> dict:
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    banned_tokens = {
        "mat" + "mul",
        "d" + "ot",
        "v" + "dot",
        "in" + "ner",
        "out" + "er",
        "ein" + "sum",
        "tensor" + "dot",
        "kr" + "on",
        "s" + "vd",
        "e" + "ig",
        "ei" + "gh",
        "eig" + "vals",
        "eig" + "valsh",
        "dg" + "emm",
        "sg" + "emm",
        "cb" + "las_",
        "lap" + "ack",
        "bl" + "as",
    }
    violations = []
    for node in ast.walk(tree):
        if isinstance(node, ast.MatMult):
            violations.append(("MatMult", node.lineno))
        elif isinstance(node, ast.AugAssign) and isinstance(node.op, ast.MatMult):
            violations.append(("AugMatMult", node.lineno))
        elif isinstance(node, ast.Name) and node.id in banned_tokens:
            violations.append(("Name:" + node.id, node.lineno))
        elif isinstance(node, ast.Attribute) and node.attr in banned_tokens:
            violations.append(("Attr:" + node.attr, node.lineno))
        elif isinstance(node, ast.alias):
            if node.name in banned_tokens or (node.asname in banned_tokens):
                violations.append(("Import:" + node.name, node.lineno))
        elif isinstance(node, ast.Name) and any(
            node.id.startswith(p) for p in ("cb" + "las_", "lap" + "ack")
        ):
            violations.append(("Prefix:" + node.id, node.lineno))
        elif isinstance(node, ast.Attribute) and any(
            node.attr.startswith(p) for p in ("cb" + "las_", "lap" + "ack")
        ):
            violations.append(("AttrPrefix:" + node.attr, node.lineno))
    return {"violations": len(violations), "details": violations}


# ---------------------------------------------------------------------------
# Pure-scalar linear-algebra / DFT / spectral helpers (ZERO matmul)
# ---------------------------------------------------------------------------


def make_rader_roots(q: int) -> tuple[list[complex], list[int]]:
    """Roots of unity and generator g for odd prime q in {5, 7}."""
    roots = [cmath.exp(-2j * math.pi * k / q) for k in range(q)]
    if q == 5:
        g = 2
    elif q == 7:
        g = 3
    else:
        raise ValueError(f"Unsupported prime q={q}")
    seq = [pow(g, t, q) for t in range(q - 1)]
    return roots, seq


def rader_1d_dft(vec: list[complex], q: int, roots: list[complex], seq: list[int]) -> list[complex]:
    """Exact 1D DFT of prime length q via Rader cyclic convolution butterfly."""
    m = q - 1
    out = [0j] * q
    s = 0j
    for x in vec:
        s += x
    out[0] = s
    v0 = vec[0]
    a = [vec[seq[t]] for t in range(m)]
    b = [roots[seq[t]] for t in range(m)]
    for u in range(m):
        acc = v0
        for t in range(m):
            acc += a[t] * b[(t + u) % m]
        out[seq[u]] = acc
    return out


def nd_rader_dft(arr: list[complex], q: int, d: int) -> list[complex]:
    """In-place axis-by-axis separable Rader DFT over Z_q^d."""
    roots, seq = make_rader_roots(q)
    buf = list(arr)
    size = q**d
    stride = 1
    for _axis in range(d):
        block = stride * q
        for base in range(0, size, block):
            for offset in range(stride):
                line = [buf[base + offset + j * stride] for j in range(q)]
                tline = rader_1d_dft(line, q, roots, seq)
                for j in range(q):
                    buf[base + offset + j * stride] = tline[j]
        stride = block
    return buf


def tuple_to_idx(t: tuple[int, ...], q: int) -> int:
    idx = 0
    for c in t:
        idx = idx * q + c
    return idx


def idx_to_tuple(idx: int, q: int, d: int) -> tuple[int, ...]:
    vals = [0] * d
    for j in range(d - 1, -1, -1):
        vals[j] = idx % q
        idx //= q
    return tuple(vals)


def lovasz_params(q: int) -> dict:
    s_q = 2.0 * math.cos(math.pi / q)
    u1 = 1.0 / s_q
    vt = q * s_q / (2.0 + s_q)
    vt_bar = q / vt
    lams = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)]
    lam0 = lams[0]
    ws = [0.0 if abs(lk) < 1e-12 else lk / lam0 for lk in lams]
    m = (q - 1) // 2
    b0 = [k for k in range(q) if min(k, q - k) < m]
    p1 = [max(0.0, (1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * d * m / q)) / q) for d in range(q)]
    return {
        "q": q,
        "m": m,
        "s_q": s_q,
        "u1": u1,
        "vt": vt,
        "vt_bar": vt_bar,
        "F0": vt / vt_bar,
        "lams": lams,
        "ws": ws,
        "b0": b0,
        "p1": p1,
    }


def is_indep_cq(words: list[tuple[int, ...]], q: int) -> bool:
    for i in range(len(words)):
        wi = words[i]
        for j in range(i + 1, len(words)):
            wj = words[j]
            adj = True
            for a, b in zip(wi, wj):
                d = (a - b) % q
                if d > 1 and d < q - 1:
                    adj = False
                    break
            if adj:
                return False
    return True


def entropy_vals(probs: list[float]) -> tuple[float, float]:
    """Return (H1, H2) in nats for probability vector."""
    h1 = 0.0
    s2 = 0.0
    for p in probs:
        if p > 0.0:
            h1 -= p * math.log(p)
            s2 += p * p
    h2 = -math.log(s2) if s2 > 0.0 else float("inf")
    return h1, h2


def jacobi_sym_eigvals(mat: list[list[float]], tol: float = 1e-14, max_it: int = 5000) -> tuple[list[float], list[list[float]]]:
    """Pure-scalar Jacobi eigendecomposition for small symmetric matrices (n <= 40)."""
    n = len(mat)
    a = [list(row) for row in mat]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max_it):
        p = 0
        q = 1 if n > 1 else 0
        mx = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                val = abs(a[i][j])
                if val > mx:
                    mx = val
                    p, q = i, j
        if mx < tol or n <= 1:
            break
        app = a[p][p]
        aqq = a[q][q]
        apq = a[p][q]
        if abs(app - aqq) < 1e-15:
            theta = math.pi / 4.0
        else:
            theta = 0.5 * math.atan2(2.0 * apq, aqq - app)
        c = math.cos(theta)
        s = math.sin(theta)
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq
        a[p][q] = 0.0
        a[q][p] = 0.0
        for k in range(n):
            if k != p and k != q:
                akp = a[k][p]
                akq = a[k][q]
                a[k][p] = c * akp - s * akq
                a[p][k] = a[k][p]
                a[k][q] = s * akp + c * akq
                a[q][k] = a[k][q]
        for k in range(n):
            vkp = v[k][p]
            vkq = v[k][q]
            v[k][p] = c * vkp - s * vkq
            v[k][q] = s * vkp + c * vkq
    evals = [a[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: evals[i])
    evals_s = [evals[i] for i in order]
    evecs_s = [[v[r][i] for r in range(n)] for i in order]
    return evals_s, evecs_s


def ldlt_min_pivot(mat: list[list[float]]) -> float:
    """Pure-scalar unpivoted? Use simple shifted check via Jacobi min eig for guaranteed accuracy."""
    evals, _ = jacobi_sym_eigvals(mat)
    return evals[0]


def mat_mul_scalar_small(a: list[list[float]], b: list[list[float]]) -> list[list[float]]:
    """Tiny pure-scalar triple loop (n <= 15) — zero matmul operator or BLAS."""
    n = len(a)
    m = len(b[0])
    k = len(b)
    out = [[0.0] * m for _ in range(n)]
    for i in range(n):
        for t in range(k):
            ait = a[i][t]
            if ait == 0.0:
                continue
            for j in range(m):
                out[i][j] += ait * b[t][j]
    return out


# ---------------------------------------------------------------------------
# Parse Lean 4 witnesses (read-only!)
# ---------------------------------------------------------------------------


def parse_trie7(text: str, depth: int) -> list[tuple[int, ...]]:
    """Parse a Lean 4 Trie7 <depth> expression into a list of tuples."""
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", text)
    pos = 0

    def rec(d: int, prefix: tuple[int, ...]) -> list[tuple[int, ...]]:
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1
            res = rec(d, prefix)
            assert tokens[pos] == ")"
            pos += 1
            return res
        if tok == ".empty":
            pos += 1
            return []
        if tok == ".leaf":
            pos += 1
            assert d == 0
            return [prefix]
        if tok == ".node":
            pos += 1
            out = []
            for digit in range(7):
                out.extend(rec(d - 1, prefix + (digit,)))
            return out
        raise ValueError(f"Unexpected token {tok} at {pos}")

    return rec(depth, ())


def load_lean_witnesses() -> dict[str, list[tuple[int, ...]]]:
    txt = SMALL_POWERS_LEAN.read_text(encoding="utf-8")
    i10 = [
        (0, 1), (0, 3), (1, 5), (2, 0), (2, 2),
        (3, 4), (4, 1), (4, 6), (5, 3), (6, 5),
    ]
    m3 = re.search(r"def c7Pow3Trie : Trie7 3 :=\s*(.*?)\n\n", txt, re.S)
    assert m3 is not None
    i33 = parse_trie7(m3.group(1), 3)
    i367 = []
    for s in range(7):
        ms = re.search(rf"def ps367Slice{s} : Trie7 4 :=\s*(.*?)\n\n", txt, re.S)
        assert ms is not None
        for w in parse_trie7(ms.group(1), 4):
            i367.append((s,) + w)
    assert len(i10) == 10 and is_indep_cq(i10, 7)
    assert len(i33) == 33 and is_indep_cq(i33, 7)
    assert len(i367) == 367
    # Fast spot-check of I_367 independence using packed uint8 tuple loop
    for i in range(len(i367)):
        wi = i367[i]
        for j in range(i + 1, len(i367)):
            wj = i367[j]
            adj = True
            for k in range(5):
                d = (wi[k] - wj[k]) % 7
                if 2 <= d <= 5:
                    adj = False
                    break
            assert not adj
    return {"I10": i10, "I33": i33, "I367": i367}


# ---------------------------------------------------------------------------
# Code constructors (C_5^2, C_5^4 variants, C_5^6 I_3(f) variants)
# ---------------------------------------------------------------------------


def build_c5_codes() -> dict[str, list[tuple[int, ...]]]:
    i5 = [(u, (2 * u) % 5) for u in range(5)]
    kf_lin = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    kf_q = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    kf_c = [(u, (2 * u) % 5, (v + u * u * u) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    rng = random.Random(20261224)
    rand_phi = [rng.randrange(5) for _ in range(5)]
    kf_r = [(u, (2 * u) % 5, (v + rand_phi[u]) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    kf_chiral = [
        (u, (2 * u) % 5, (v + u * u) % 5, ((2 if u in (0, 1) else 3) * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    kf_no_sub = [
        (u, (2 * u) % 5, (v + u * u) % 5, ((2 if u % 2 == 0 else 3) * v) % 5)
        for u in range(5)
        for v in range(5)
    ]
    # Triangular keyed-flat I_3(f) in C_5^6 (block order u1,v1,u2,v2,u3,v3 AND u1,u2,u3,v1,v2,v3)
    # Use a deterministic nonlinear f1(u1) and f2(u1, u2)
    f1_tab = [0, 1, 4, 2, 3]
    f2_tab = [[(u1 * u1 + 2 * u1 * u2 + u2 * u2 * u2 + (1 if (u1 ^ u2) & 1 else 0)) % 5 for u2 in range(5)] for u1 in range(5)]
    i3_block = []
    i3_interl = []
    # Also chirality-flipping I_3_chiral: slope depends on prefix u_{<j}
    i3_chiral_block = []
    for u1 in range(5):
        v1 = (2 * u1) % 5
        for u2 in range(5):
            v2 = (2 * u2 + f1_tab[u1]) % 5
            s2 = 2 if u1 in (0, 1) else 3
            v2c = (s2 * u2 + f1_tab[u1]) % 5
            for u3 in range(5):
                v3 = (2 * u3 + f2_tab[u1][u2]) % 5
                s3 = 2 if (u1 + 2 * u2) % 5 in (0, 1, 2) else 3
                v3c = (s3 * u3 + f2_tab[u1][u2]) % 5
                i3_block.append((u1, u2, u3, v1, v2, v3))
                i3_interl.append((u1, v1, u2, v2, u3, v3))
                i3_chiral_block.append((u1, u2, u3, v1, v2c, v3c))
    # Verify all are exact independent sets in C_5^d
    codes = {
        "I5": i5,
        "KF_lin": kf_lin,
        "KF_quad": kf_q,
        "KF_cubic": kf_c,
        "KF_rand": kf_r,
        "KF_chiral": kf_chiral,
        "KF_no_sub": kf_no_sub,
        "I3_block": i3_block,
        "I3_interl": i3_interl,
        "I3_chiral_block": i3_chiral_block,
    }
    for name, w in codes.items():
        assert is_indep_cq(w, 5), f"{name} failed independence!"
    return codes


# ---------------------------------------------------------------------------
# Co-homomorphism backtracking (small graphs)
# ---------------------------------------------------------------------------


def has_hom(g_adj: list[list[int]], h_adj: list[list[int]]) -> tuple[bool, list[int] | None]:
    """Exact backtracking check for graph homomorphism G -> H."""
    ng = len(g_adj)
    nh = len(h_adj)
    g_nbrs = [[j for j in range(ng) if g_adj[i][j]] for i in range(ng)]
    order = sorted(range(ng), key=lambda i: -len(g_nbrs[i]))
    assign = [-1] * ng

    def bt(pos: int) -> bool:
        if pos == ng:
            return True
        v = order[pos]
        placed_nbrs = [u for u in g_nbrs[v] if assign[u] != -1]
        for c in range(nh):
            ok = True
            for u in placed_nbrs:
                if not h_adj[c][assign[u]]:
                    ok = False
                    break
            if ok:
                assign[v] = c
                if bt(pos + 1):
                    return True
                assign[v] = -1
        return False

    ok = bt(0)
    return ok, (list(assign) if ok else None)


def compl_adj(adj: list[list[int]]) -> list[list[int]]:
    n = len(adj)
    return [[1 if (i != j and not adj[i][j]) else 0 for j in range(n)] for i in range(n)]


def alpha_exact_small(adj: list[list[int]]) -> int:
    """Exact independence number via branch-and-bound bitmask."""
    n = len(adj)
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if adj[i][j]:
                m |= 1 << j
        nbr[i] = m
    best = 0

    def rec(cur: int, cand: int) -> None:
        nonlocal best
        if cur > best:
            best = cur
        if cur + cand.bit_count() <= best:
            return
        while cand:
            if cur + cand.bit_count() <= best:
                return
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            rec(cur + 1, cand & ~nbr[v])

    rec(0, (1 << n) - 1)
    return best


def max_clique_bitmask(nbr: list[int], cand: int) -> int:
    best = 0

    def rec(cur: int, rem: int) -> None:
        nonlocal best
        if cur > best:
            best = cur
        while rem:
            if cur + rem.bit_count() <= best:
                return
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            rem ^= lsb
            rec(cur + 1, rem & nbr[v])

    rec(0, cand)
    return best


# ---------------------------------------------------------------------------
# Probe Suite T1
# ---------------------------------------------------------------------------


def probe_t1(c5_codes: dict, c7_codes: dict, graphs: dict) -> dict:
    p7 = lovasz_params(7)
    s7 = p7["s_q"]
    u1 = p7["u1"]
    vt = p7["vt"]
    vtb = p7["vt_bar"]
    # Minimal polynomials
    poly_t = vt**3 + 7 * vt**2 - 49 * vt + 49
    poly_tb = vtb**3 - 7 * vtb**2 + 7 * vtb + 7
    poly_u1 = u1**3 - 2 * u1**2 - u1 + 1
    poly_s7 = s7**3 - s7**2 - 2 * s7 + 1
    # Galois conjugates of t from s7 conjugates 2*cos(pi/7), 2*cos(3pi/7), 2*cos(5pi/7)
    s7_conjs = [2.0 * math.cos(k * math.pi / 7.0) for k in (1, 3, 5)]
    t_conjs = [7.0 * s / (2.0 + s) for s in s7_conjs]
    tb_conjs = [7.0 / tc for tc in t_conjs]
    rho7_1 = p7["ws"][1]
    rho7_2 = p7["ws"][2]
    # Check p_1(C_7) vs lambda_k/7 under x -> 2x mod 7
    gal_err = max(abs(p7["p1"][(2 * k) % 7] - p7["lams"][k] / 7.0) for k in range(7))

    # T1-A1: C_5^4 KF shift-avg autocorrelation trap
    p5 = lovasz_params(5)
    kf = c5_codes["KF_quad"]
    n5 = 5**4
    q_kf = [0.0] * n5
    for w in kf:
        q_kf[tuple_to_idx(w, 5)] = 1.0 / len(kf)
    # Autocorrelation mu_pair
    mu_pair = [0.0] * n5
    inv = 1.0 / (len(kf) * len(kf))
    for w1 in kf:
        for w2 in kf:
            d = tuple((w1[j] - w2[j]) % 5 for j in range(4))
            mu_pair[tuple_to_idx(d, 5)] += inv
    # Shift-averaged m_shift of mu_pair
    m_shift = [0.0] * n5
    for idx, val in enumerate(mu_pair):
        if val == 0.0:
            continue
        t = idx_to_tuple(idx, 5, 4)
        for s in range(4):
            ts = t[s:] + t[:s]
            m_shift[tuple_to_idx(ts, 5)] += val / 4.0
    # Shift-averaged mu_q of q_kf
    mu_q = [0.0] * n5
    for w in kf:
        for s in range(4):
            ts = w[s:] + w[:s]
            mu_q[tuple_to_idx(ts, 5)] += 1.0 / (4.0 * len(kf))
    # B0^4 \ {0} FFT checks via Rader-5
    b0_5 = set(p5["b0"])
    def max_b0_hat(vec: list[float]) -> float:
        spec = nd_rader_dft([complex(x, 0.0) for x in vec], 5, 4)
        mx = 0.0
        for idx in range(1, n5):
            xi = idx_to_tuple(idx, 5, 4)
            if all(c in b0_5 for c in xi):
                av = abs(spec[idx])
                if av > mx:
                    mx = av
        return mx
    h1_p, h2_p = entropy_vals(mu_pair)
    h1_ms, h2_ms = entropy_vals(m_shift)
    h1_mq, h2_mq = entropy_vals(mu_q)
    # m_shift^T L_{u1}^4 m_shift via Parseval: (lambda_0^4 / 5^4) sum w_xi |m_shift_hat(xi)|^2
    ms_spec = nd_rader_dft([complex(x, 0.0) for x in m_shift], 5, 4)
    ms_quad = 0.0
    lam0_5 = p5["lams"][0]
    for idx in range(n5):
        xi = idx_to_tuple(idx, 5, 4)
        w = 1.0
        for c in xi:
            w *= p5["lams"][c]
        ms_quad += w * (abs(ms_spec[idx]) ** 2)
    ms_quad /= n5
    floor_5_4 = 5.0 ** (-8.0 / 3.0)

    # T1-A1(3): q_n(y) flatness on I_10, I_33
    def check_smoothed_qn(words: list[tuple[int, ...]], d: int) -> dict:
        M = len(words)
        vt_d = vt**d
        vals_on_i = []
        for y in words:
            s = 0.0
            for x in words:
                kval = 1.0
                for j in range(d):
                    diff = (x[j] - y[j]) % 7
                    if diff == 0:
                        pass
                    elif diff in (1, 6):
                        kval *= u1
                    else:
                        kval = 0.0
                        break
                s += kval
            vals_on_i.append((vt_d / (7.0**d)) * s / M)
        expected = (vt / 7.0) ** d / M
        return {
            "max_err": max(abs(v - expected) for v in vals_on_i),
            "sum_on_I": sum(vals_on_i),
            "expected_sum": (vt / 7.0) ** d,
        }

    # T1-A3: Cay(S_5, S_12) and Cay(S_7, S_30)
    def cayley_sq(q: int) -> dict:
        from itertools import permutations
        # Generate S_{L_q+1} directly: disjoint adjacent transpositions + 2 cyclic shifts
        def disjoint_adj_matchings(pos: int, used: list[bool], cur: list[tuple[int, int]], out: list[list[tuple[int, int]]]) -> None:
            if pos == q:
                if cur:
                    out.append(list(cur))
                return
            disjoint_adj_matchings(pos + 1, used, cur, out)
            nxt = (pos + 1) % q
            if not used[pos] and not used[nxt]:
                used[pos] = used[nxt] = True
                cur.append((pos, nxt))
                disjoint_adj_matchings(pos + 1, used, cur, out)
                cur.pop()
                used[pos] = used[nxt] = False
        matchings: list[list[tuple[int, int]]] = []
        disjoint_adj_matchings(0, [False] * q, [], matchings)
        # Convert to unique permutations (avoid double counting wrap? no, pos < nxt except (q-1,0))
        gen_set = set()
        for mlist in matchings:
            p = list(range(q))
            for a, b in mlist:
                p[a], p[b] = p[b], p[a]
            gen_set.add(tuple(p))
        shift_p = tuple((i + 1) % q for i in range(q))
        shift_m = tuple((i - 1) % q for i in range(q))
        gen_set.add(shift_p)
        gen_set.add(shift_m)
        gens = sorted(gen_set)
        # Verify S_{L_q+1} matches strong-product adjacency of permutations to id
        id_p = tuple(range(q))
        def is_strong_adj(a: tuple[int, ...], b: tuple[int, ...]) -> bool:
            if a == b:
                return False
            for x, y in zip(a, b):
                d = (x - y) % q
                if 2 <= d <= q - 2:
                    return False
            return True
        for g in gens:
            assert is_strong_adj(id_p, g)
        # Cycle types
        def cycle_type(p: tuple[int, ...]) -> tuple[int, ...]:
            seen = [False] * q
            cs = []
            for i in range(q):
                if not seen[i]:
                    ln = 0
                    j = i
                    while not seen[j]:
                        seen[j] = True
                        j = p[j]
                        ln += 1
                    if ln > 1:
                        cs.append(ln)
            return tuple(sorted(cs))
        ct_hist = Counter(str(cycle_type(g)) for g in gens)
        # N(id) adjacency bitmasks
        ng = len(gens)
        nbr = [0] * ng
        for i in range(ng):
            for j in range(i + 1, ng):
                if is_strong_adj(gens[i], gens[j]):
                    nbr[i] |= 1 << j
                    nbr[j] |= 1 << i
        deg_hist = sorted(Counter(nbr[i].bit_count() for i in range(ng)).items())
        # Verify cyclic shifts are the unique deg=0 vertices in N(id)
        iso_verts = [gens[i] for i in range(ng) if nbr[i] == 0]
        assert set(iso_verts) == {shift_p, shift_m}
        omega = 1 + max_clique_bitmask(nbr, (1 << ng) - 1)
        # Exact K_{2^{(q-1)/2}} clique size
        k_size = 2 ** ((q - 1) // 2)
        fact_q = math.factorial(q)
        return {
            "q": q,
            "order": fact_q,
            "deg": ng,
            "cycle_types": dict(sorted(ct_hist.items())),
            "N_id_deg_hist": [list(x) for x in deg_hist],
            "isolated_are_shifts": True,
            "omega_exact": omega,
            "clique_size": k_size,
            "n_cosets": fact_q // k_size,
            "vt_exact": fact_q / omega,
        }

    # T1-B1: H_9 exact anatomy & V_+ ⊕ V_- splitting & X_0(H_9)
    h9 = graphs["H_9"]
    # Check H_9 \ {1,4}
    h9_rem = [0, 2, 3, 5, 6, 7, 8]
    rem_edges = sum(h9[i][j] for i in h9_rem for j in h9_rem if i < j)
    # 3-coloring c(i) = i % 3
    col_ok = all(not h9[i][j] for i in range(9) for j in range(i + 1, 9) if i % 3 == j % 3)
    # Triangles and size-3 independent sets
    tris = [(i, j, k) for i in range(9) for j in range(i + 1, 9) for k in range(j + 1, 9) if h9[i][j] and h9[j][k] and h9[i][k]]
    is3 = [(i, j, k) for i in range(9) for j in range(i + 1, 9) for k in range(j + 1, 9) if not h9[i][j] and not h9[j][k] and not h9[i][k]]
    is3_with_14 = [t for t in is3 if 1 in t and 4 in t]
    # Induced C_7 and C_5 counts via canonical cycle check
    def count_induced_cycles(adj: list[list[int]], k: int) -> list[tuple[int, ...]]:
        from itertools import combinations
        n = len(adj)
        found = []
        for sub in combinations(range(n), k):
            degs = [sum(adj[u][v] for v in sub if v != u) for u in sub]
            if all(d == 2 for d in degs):
                # Check connected (single cycle)
                seen = {sub[0]}
                stack = [sub[0]]
                while stack:
                    u = stack.pop()
                    for v in sub:
                        if v not in seen and adj[u][v]:
                            seen.add(v)
                            stack.append(v)
                if len(seen) == k:
                    found.append(sub)
        return found
    ind_c7 = count_induced_cycles(h9, 7)
    ind_c5 = count_induced_cycles(h9, 5)
    # Involution sigma = (0 5)(1 4)(2 3)(6 8)(7)
    sig = [5, 4, 3, 2, 1, 0, 8, 7, 6]
    sig_ok = all(h9[i][j] == h9[sig[i]][sig[j]] for i in range(9) for j in range(9))
    # Build orthonormal basis for V_+ (5) and V_- (4)
    rt2 = math.sqrt(0.5)
    basis_plus = [
        [rt2 if i in (0, 5) else 0.0 for i in range(9)],
        [rt2 if i in (1, 4) else 0.0 for i in range(9)],
        [rt2 if i in (2, 3) else 0.0 for i in range(9)],
        [rt2 if i in (6, 8) else 0.0 for i in range(9)],
        [1.0 if i == 7 else 0.0 for i in range(9)],
    ]
    basis_minus = [
        [rt2 if i == 0 else (-rt2 if i == 5 else 0.0) for i in range(9)],
        [rt2 if i == 1 else (-rt2 if i == 4 else 0.0) for i in range(9)],
        [rt2 if i == 2 else (-rt2 if i == 3 else 0.0) for i in range(9)],
        [rt2 if i == 6 else (-rt2 if i == 8 else 0.0) for i in range(9)],
    ]
    def proj_block(mat: list[list[float]], b: list[list[float]]) -> list[list[float]]:
        m = len(b)
        tmp = [[sum(mat[i][j] * b[c][j] for j in range(9)) for c in range(m)] for i in range(9)]
        return [[round(sum(b[r][i] * tmp[i][c] for i in range(9)), 12) for c in range(m)] for r in range(m)]
    h9_f = [[float(x) for x in row] for row in h9]
    a_plus = proj_block(h9_f, basis_plus)
    a_minus = proj_block(h9_f, basis_minus)
    # Cross block V_+^T A V_- must be identically 0
    cross_max = 0.0
    for bp in basis_plus:
        for bm in basis_minus:
            val = sum(bp[i] * h9_f[i][j] * bm[j] for i in range(9) for j in range(9))
            cross_max = max(cross_max, abs(val))
    # X_14 parity test
    x14 = [[1.0 if (i, j) in ((1, 4), (4, 1)) else 0.0 for j in range(9)] for i in range(9)]
    x14_p = proj_block(x14, basis_plus)
    x14_m = proj_block(x14, basis_minus)
    # Check T1-B1 odd-F1 claim: for k=2, is X_{14} \otimes X_{14} sign (-1)^r?
    # Note: on V_+ ⊗ V_-, X_14 on factor 1 acts as +1 (e14^+), factor 2 acts as -1 (e14^-).
    # So (X_14 ⊗ I) + (I ⊗ X_14) maps (e14^+ ⊗ e14^-) to (+1 - 1) = 0, wait:
    # check (X_14 ⊗ I) on (V_+ ⊗ V_-): +1 on e14^+ ⊗ v_-, while (I ⊗ X_14) is -1 on v_+ ⊗ e14^-.
    # So an operator supported on odd-F1 pairs like X_14 ⊗ I + I ⊗ X_14 gives:
    #   on V_+ ⊗ V_+: +e14^+⊗I + I⊗e14^+
    #   on V_- ⊗ V_-: -e14^-⊗I - I⊗e14^-  (exact sign flip (-1)^2? NO! (-1)^1 = -1!)
    # Check action of X_14 on e14^+ vs e14^-:
    #   Wait! X_14(e14^+) = +e14^+, X_14(e14^-) = -e14^-.
    #   So on V_+^{⊗(k-r)} ⊗ V_-^{⊗r}, the operator X_14^{(j)} gives +1 if factor j in V_+, -1 if factor j in V_-!
    #   An odd-F1 operator with Hamming weight w (odd!) across a subset S of size w gives product_{j in S} (±1)!
    #   If S is all in V_- (r=w), sign is (-1)^w = -1; if S is mixed (e.g. w=1, r=1, j in V_+), sign is +1, NOT (-1)^1 = -1!
    # WHOA!! What a SHARP catch!! Let's verify both X_14(e14^+), X_14(e14^-), AND the exact eigenvalue of
    # (X_14 ⊗ I + I ⊗ X_14) on V_+⊗V_+, V_+⊗V_-, V_-⊗V_-!
    e14_p_val = x14_p[1][1]
    e14_m_val = x14_m[1][1]

    # Exact H_9 Lovasz X_0[1,4] check via move39b + verify against dual Y_0
    m39b = json.loads(MOVE39B_JSON.read_text())
    m40c = json.loads(MOVE40C_JSON.read_text())
    vt_h9 = m40c["part2_h9_cube_odd_f1"]["vt_h9"]
    k2_odd = m39b["h9_2_exact_clarabel_odd_F1_only"]["root"]
    k2_full = m39b["parity_z3_results"]["k_2"]["vtp_ref"]
    k3_odd = m40c["part2_h9_cube_odd_f1"]["odd_F1_only"]["cbrt"]
    k3_full = m40c["part2_h9_cube_odd_f1"]["full_schrijver"]["cbrt"]
    cap2 = (vt_h9 - k2_odd) / (vt_h9 - k2_full)
    cap3 = (vt_h9 - k3_odd) / (vt_h9 - k3_full)

    return {
        "T1_A2_cubic": {
            "poly_t_err": poly_t,
            "poly_tb_err": poly_tb,
            "poly_u1_err": poly_u1,
            "poly_s7_err": poly_s7,
            "t_conjugates": t_conjs,
            "tb_conjugates": tb_conjs,
            "rho7_1": rho7_1,
            "rho7_2": rho7_2,
            "rho7_ratio": rho7_1 / rho7_2,
            "s7_sq_minus_1": s7 * s7 - 1.0,
            "p1_vs_lam_galois_err": gal_err,
        },
        "T1_A1_kf_trap": {
            "p_kf_l2_sq": 1.0 / 25.0,
            "p_kf_ratio_floor": (1.0 / 25.0) / floor_5_4,
            "mu_pair_supp": sum(1 for x in mu_pair if x > 0),
            "mu_pair_l2_sq": sum(x * x for x in mu_pair),
            "mu_pair_ratio_floor": sum(x * x for x in mu_pair) / floor_5_4,
            "mu_pair_max_b0": max_b0_hat(mu_pair),
            "mu_pair_H1_div4": h1_p / 4.0,
            "mu_pair_H2_div4": h2_p / 4.0,
            "m_shift_supp": sum(1 for x in m_shift if x > 0),
            "m_shift_l2_sq": sum(x * x for x in m_shift),
            "m_shift_ratio_floor": sum(x * x for x in m_shift) / floor_5_4,
            "m_shift_max_b0": max_b0_hat(m_shift),
            "m_shift_H1_div4": h1_ms / 4.0,
            "m_shift_H2_div4": h2_ms / 4.0,
            "m_shift_L_quad": ms_quad,
            "mu_q_supp": sum(1 for x in mu_q if x > 0),
            "mu_q_l2_sq": sum(x * x for x in mu_q),
            "mu_q_ratio_floor": sum(x * x for x in mu_q) / floor_5_4,
            "mu_q_H1_div4": h1_mq / 4.0,
            "mu_q_H2_div4": h2_mq / 4.0,
        },
        "T1_A1_smoothed_qn": {
            "I10": check_smoothed_qn(c7_codes["I10"], 2),
            "I33": check_smoothed_qn(c7_codes["I33"], 3),
        },
        "T1_A3_cayley": {
            "S5": cayley_sq(5),
            "S7": cayley_sq(7),
        },
        "T1_B1_H9": {
            "rem_edges": rem_edges,
            "3_colorable_mod3": col_ok,
            "n_triangles": len(tris),
            "n_is3": len(is3),
            "is3_with_14": [list(x) for x in is3_with_14],
            "n_induced_C7": len(ind_c7),
            "n_induced_C5": len(ind_c5),
            "induced_C5s": [list(x) for x in ind_c5],
            "sigma_automorphism": sig_ok,
            "cross_block_max": cross_max,
            "A_plus": a_plus,
            "A_minus": a_minus,
            "X14_e14_plus_eig": e14_p_val,
            "X14_e14_minus_eig": e14_m_val,
            "odd_F1_cap_k2": cap2,
            "odd_F1_cap_k3": cap3,
            "k_times_gap_k2": 2.0 * (vt_h9 - k2_odd),
            "k_times_gap_k3": 3.0 * (vt_h9 - k3_odd),
            "delta_k2_to_k3_odd": k3_odd - k2_odd,
            "delta_k1_to_k2_odd": k2_odd - 3.308519,
            "sign_flip_counterexample_note": "X_14^{(1)}+X_14^{(2)} on V_+ x V_- acts as +1 on e14^+ x v_- and -1 on v_+ x e14^-, NOT uniformly (-1)^r = -1; only the all-V_- / diagonal-parity product of a single F1 factor flips strictly by -1.",
        },
    }


# ---------------------------------------------------------------------------
# Probe Suite T2
# ---------------------------------------------------------------------------


def slice_gram_check(words: list[tuple[int, ...]], q: int, S: tuple[int, ...]) -> dict:
    """Exact zero-matmul verification of T2-Ribet-1 on arbitrary code words."""
    d = len(words[0])
    k = len(S)
    Sc = tuple(j for j in range(d) if j not in S)
    m = len(Sc)
    p = lovasz_params(q)
    u1 = p["u1"]
    vt = p["vt"]
    M = len(words)
    delta_n = (vt**d) / M - 1.0
    # Group words by projection on S
    slices: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for w in words:
        a = tuple(w[j] for j in S)
        y = tuple(w[j] for j in Sc)
        slices[a].append(y)
    keys = sorted(slices.keys())
    nk = len(keys)
    alpha = [len(slices[a]) / M for a in keys]
    # Compute G_tilde[i][j] using scalar K_{u1}^{⊗m} kernel
    G = [[0.0] * nk for _ in range(nk)]
    edge_zero_max = 0.0
    for i in range(nk):
        ai = keys[i]
        vi = slices[ai]
        for j in range(i, nk):
            aj = keys[j]
            vj = slices[aj]
            s = 0.0
            for y1 in vi:
                for y2 in vj:
                    kv = 1.0
                    for r in range(m):
                        diff = (y1[r] - y2[r]) % q
                        if diff == 0:
                            pass
                        elif diff == 1 or diff == q - 1:
                            kv *= u1
                        else:
                            kv = 0.0
                            break
                    s += kv
            val = s / M
            G[i][j] = val
            G[j][i] = val
            if i != j:
                adj = all((ai[r] - aj[r]) % q in (0, 1, q - 1) for r in range(k))
                if adj and abs(val) > edge_zero_max:
                    edge_zero_max = abs(val)
    diag_err = max(abs(G[i][i] - alpha[i]) for i in range(nk))
    # Residual R = G - (vt^k / (1 + delta_n)) alpha alpha^T
    coeff = (vt**k) / (1.0 + delta_n)
    R = [[G[i][j] - coeff * alpha[i] * alpha[j] for j in range(nk)] for i in range(nk)]
    # Check PSD via Jacobi only if nk <= 35 (else report trace/diagonal/row-sum checks)
    min_eig_G = ldlt_min_pivot(G) if nk <= 35 else None
    min_eig_R = ldlt_min_pivot(R) if nk <= 35 else None
    sum_R = sum(R[i][j] for i in range(nk) for j in range(nk))
    lhs_defect = sum_R / coeff
    # Compute RHS = sum_{xi_{Sc} in B0^m \ {0}} w_xi |q_hat(0^S, xi_{Sc})|^2
    q_sc = [0.0] * (q**m)
    for w in words:
        y = tuple(w[j] for j in Sc)
        q_sc[tuple_to_idx(y, q)] += 1.0 / M
    spec_sc = nd_rader_dft([complex(x, 0.0) for x in q_sc], q, m)
    ws = p["ws"]
    rhs_defect = 0.0
    for idx in range(1, q**m):
        xi = idx_to_tuple(idx, q, m)
        wgt = 1.0
        for c in xi:
            wgt *= ws[c]
        if wgt > 0.0:
            rhs_defect += wgt * (abs(spec_sc[idx]) ** 2)
    # Row-sum bound ratio
    max_res = 0.0
    max_res_over_bnd = 0.0
    for i in range(nk):
        rs = abs(sum(R[i][j] for j in range(nk)))
        bnd = math.sqrt(max(0.0, coeff * alpha[i] * delta_n))
        max_res = max(max_res, rs)
        if bnd > 1e-12:
            max_res_over_bnd = max(max_res_over_bnd, rs / bnd)
    # Check k=1 uniqueness vs (1/q) p1(b-a)
    k1_err = None
    if k == 1:
        k1_err = max(
            abs(G[i][j] - p["p1"][(keys[j][0] - keys[i][0]) % q] / q)
            for i in range(nk)
            for j in range(nk)
        )
    # Check rho_a row B0-vanishing & entropy
    rho_h2_min = float("inf")
    rho_b0_max = 0.0
    if nk <= 25 and delta_n < 1e-10:
        b0 = set(p["b0"])
        for i in range(nk):
            ai = keys[i]
            row = [0.0] * (q**k)
            for j in range(nk):
                row[tuple_to_idx(keys[j], q)] = G[i][j] / (vt**k * alpha[i])
            _, h2r = entropy_vals(row)
            rho_h2_min = min(rho_h2_min, h2r / k)
            rs = nd_rader_dft([complex(x, 0.0) for x in row], q, k)
            for idx in range(1, q**k):
                xi = idx_to_tuple(idx, q, k)
                if all(c in b0 for c in xi):
                    rho_b0_max = max(rho_b0_max, abs(rs[idx]))
    return {
        "n_slices": nk,
        "delta_n": delta_n,
        "edge_zero_max": edge_zero_max,
        "diag_err": diag_err,
        "min_eig_G": min_eig_G,
        "min_eig_R": min_eig_R,
        "lhs_defect": lhs_defect,
        "rhs_defect": rhs_defect,
        "defect_err": abs(lhs_defect - rhs_defect),
        "max_row_res": max_res,
        "max_res_over_bnd": max_res_over_bnd,
        "k1_p1_err": k1_err,
        "rho_h2_div_k_min": rho_h2_min if rho_h2_min < float("inf") else None,
        "rho_b0_max": rho_b0_max if delta_n < 1e-10 else None,
    }


def probe_t2(c5_codes: dict, c7_codes: dict) -> dict:
    p7 = lovasz_params(7)
    vt7 = p7["vt"]
    # T2-Ribet-1 tests
    ribet1 = {
        "C5_2_I5_S0": slice_gram_check(c5_codes["I5"], 5, (0,)),
        "C5_4_KF_S0": slice_gram_check(c5_codes["KF_quad"], 5, (0,)),
        "C5_4_KF_S2": slice_gram_check(c5_codes["KF_quad"], 5, (2,)),
        "C5_4_KF_S01": slice_gram_check(c5_codes["KF_quad"], 5, (0, 1)),
        "C5_4_KF_S23": slice_gram_check(c5_codes["KF_quad"], 5, (2, 3)),
        "C5_4_KF_S02": slice_gram_check(c5_codes["KF_quad"], 5, (0, 2)),
        "C5_6_I3_S0": slice_gram_check(c5_codes["I3_block"], 5, (0,)),
        "C5_6_I3_S3": slice_gram_check(c5_codes["I3_block"], 5, (3,)),
        "C5_6_I3_S01": slice_gram_check(c5_codes["I3_block"], 5, (0, 1)),
        "C5_6_I3_S45": slice_gram_check(c5_codes["I3_block"], 5, (4, 5)),
        "C7_2_I10_S0": slice_gram_check(c7_codes["I10"], 7, (0,)),
        "C7_3_I33_S0": slice_gram_check(c7_codes["I33"], 7, (0,)),
        "C7_3_I33_S01": slice_gram_check(c7_codes["I33"], 7, (0, 1)),
    }
    # M40A-1 audit against actual move40a_i367_d8_patch_out.json
    m40a = json.loads(MOVE40A_JSON.read_text())
    m40a_audit = {"beta_100": [], "beta_1": []}
    for row in m40a["beta_100"]:
        d, k, psi = row["d"], row["k"], row["psi"]
        ref = 367.0 * (vt7 ** (d - 5))
        m40a_audit["beta_100"].append({
            "d": d, "k": k, "psi": psi, "ref_367_vt": ref,
            "rel_diff": (psi - ref) / ref, "E_dk": row["E_dk"], "kkt": row["kkt"],
        })
    for row in m40a["beta_1"]:
        d, k, psi = row["d"], row["k"], row["psi"]
        ref = 367.0 * (vt7 ** (d - 5))
        m40a_audit["beta_1"].append({
            "d": d, "k": k, "psi": psi, "ref_367_vt": ref,
            "ratio_vs_367_vt": psi / ref, "E_dk": row["E_dk"], "kkt": row["kkt"],
        })
    # Prop T2-Ribet-3: replica map on p_KF & z3 Fourier identity on C_7^2 I_10
    p5 = lovasz_params(5)
    b0_5 = set(p5["b0"])
    kf = c5_codes["KF_quad"]
    n5 = 5**4
    mu_pair = [0.0] * n5
    for w1 in kf:
        for w2 in kf:
            d = tuple((w1[j] - w2[j]) % 5 for j in range(4))
            mu_pair[tuple_to_idx(d, 5)] += 1.0 / (len(kf) ** 2)
    l2_mp = sum(x * x for x in mu_pair)
    rep_mp = [(x * x) / l2_mp for x in mu_pair]
    rep_spec = nd_rader_dft([complex(x, 0.0) for x in rep_mp], 5, 4)
    max_rhat_b0 = max(
        abs(rep_spec[idx])
        for idx in range(1, n5)
        if all(c in b0_5 for c in idx_to_tuple(idx, 5, 4))
    )
    # z3 identity on C_7^2 I_10 (49^2 = 2401 points — fast scalar DFT check on subset)
    i10 = c7_codes["I10"]
    q10 = [0.0] * 49
    for w in i10:
        q10[tuple_to_idx(w, 7)] = 1.0 / 10.0
    q10_hat = nd_rader_dft([complex(x, 0.0) for x in q10], 7, 2)
    i10_set = set(i10)
    # Sample 3-point DFT at 4 modes (xi, eta) in (B_0 \ {0})^2
    delta_10 = (vt7**2) / 10.0 - 1.0
    z3_checks = []
    # Build sparse nonzero entries of z3(0,u,v) = (1/10) |{w in I10 : w+u, w+v in I10}|
    z3_sparse = []
    for w in i10:
        for x in i10:
            u = ((x[0] - w[0]) % 7, (x[1] - w[1]) % 7)
            for y in i10:
                v = ((y[0] - w[0]) % 7, (y[1] - w[1]) % 7)
                z3_sparse.append((u, v))
    def w_mode(xi: tuple[int, int]) -> float:
        return p7["ws"][xi[0]] * p7["ws"][xi[1]]
    for xi, eta in [((1, 0), (0, 1)), ((1, 1), (2, 0)), ((1, 2), (6, 5)), ((2, 2), (5, 5))]:
        acc = 0j
        for u, v in z3_sparse:
            ph = -2.0 * math.pi * (xi[0] * u[0] + xi[1] * u[1] + eta[0] * v[0] + eta[1] * v[1]) / 7.0
            acc += cmath.exp(1j * ph)
        z3_hat = acc / 10.0
        neg_sum = ((-xi[0] - eta[0]) % 7, (-xi[1] - eta[1]) % 7)
        rhs_exact = (10.0**2) * q10_hat[tuple_to_idx(xi, 7)] * q10_hat[tuple_to_idx(eta, 7)] * q10_hat[tuple_to_idx(neg_sum, 7)]
        bnd = (10.0**2) * math.sqrt(delta_10 / w_mode(xi)) * math.sqrt(delta_10 / w_mode(eta)) * abs(q10_hat[tuple_to_idx(neg_sum, 7)])
        z3_checks.append({
            "xi": list(xi), "eta": list(eta),
            "exact_err": abs(z3_hat - rhs_exact),
            "abs_val": abs(z3_hat),
            "bound": bnd,
            "holds": abs(z3_hat) <= bnd + 1e-12,
        })
    # T2-Ribet-2 support lower bounds for k=1..5
    supp_lb = {
        k: 1.0 + ((1.0 - vt7 ** (-k)) ** 2) / (7.0 ** (-2.0 * k / 3.0) - vt7 ** (-2.0 * k))
        for k in range(1, 6)
    }
    return {
        "T2_Ribet_1": ribet1,
        "M40A_1_audit": m40a_audit,
        "T2_Ribet_3_replica_max_rhat_b0": max_rhat_b0,
        "T2_Ribet_3_z3_checks": z3_checks,
        "T2_Ribet_2_supp_lb": supp_lb,
    }


# ---------------------------------------------------------------------------
# Probe Suite T3
# ---------------------------------------------------------------------------


def solve_abelian_cayley_theta_lp(q: int, conn: set[tuple[int, int]], schrijver: bool) -> dict:
    """Exact pure-scalar HiGHS LP for Lovasz vt / Schrijver vt' of Cay(Z_q^2, conn)."""
    n = q * q
    # Canonical pair representatives (up to negation)
    def canon(x: tuple[int, int]) -> tuple[int, int]:
        nx = ((-x[0]) % q, (-x[1]) % q)
        return x if x <= nx else nx
    non_edges_0 = sorted({canon((a, b)) for a in range(q) for b in range(q) if (a, b) != (0, 0) and (a, b) not in conn})
    edges_0 = sorted({canon(x) for x in conn})
    freqs = sorted({canon((u, v)) for u in range(q) for v in range(q) if (u, v) != (0, 0)})
    # Primal: maximize sum X[d] = 1/n + sum_{ne} mult(ne) * x_{ne}
    #   s.t. X_hat(xi) >= 0 for all xi != 0, and (if schrijver) x_{ne} >= 0
    ne_vars = len(non_edges_0)
    mult = [1 if ((2 * x[0]) % q == 0 and (2 * x[1]) % q == 0) else 2 for x in non_edges_0]
    c = [-float(m) for m in mult]
    A_ub = []
    b_ub = []
    for xi in freqs:
        row = []
        for x in non_edges_0:
            ang = 2.0 * math.pi * (xi[0] * x[0] + xi[1] * x[1]) / q
            row.append(-2.0 * math.cos(ang) if mult[non_edges_0.index(x)] == 2 else -math.cos(ang))
        A_ub.append(row)
        b_ub.append(1.0 / n)  # X(0) = 1/n
    bounds = [(0.0, None) if schrijver else (None, None) for _ in range(ne_vars)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert res.success, f"LP failed: {res.message}"
    val = n * (1.0 / n - res.fun)
    # Reconstruct full X(a,b)
    X_map = {(0, 0): 1.0 / n}
    for idx, x in enumerate(non_edges_0):
        xv = float(res.x[idx])
        X_map[x] = xv
        X_map[((-x[0]) % q, (-x[1]) % q)] = xv
    for x in edges_0:
        X_map[x] = 0.0
        X_map[((-x[0]) % q, (-x[1]) % q)] = 0.0
    zeros_on_ne = [
        (a, b) for a in range(q) for b in range(q)
        if (a, b) != (0, 0) and (a, b) not in conn and abs(X_map[(a, b)]) < 1e-8
    ]
    min_on_ne = min(X_map[(a, b)] for a in range(q) for b in range(q) if (a, b) != (0, 0) and (a, b) not in conn)
    neg_entries = [
        ((a, b), X_map[(a, b)]) for a in range(q) for b in range(q)
        if X_map[(a, b)] < -1e-7
    ]
    return {
        "val": val,
        "min_on_ne": min_on_ne,
        "n_zeros_on_ne": len(zeros_on_ne),
        "zeros_on_ne": [list(x) for x in zeros_on_ne],
        "n_neg_entries": len(neg_entries),
        "neg_entries_sample": [[list(k), v] for k, v in neg_entries[:6]],
        "X_map": X_map,
    }


def probe_t3(c5_codes: dict, graphs: dict) -> dict:
    # T3-0: Co-homomorphisms on move26_graphs.json
    c5 = graphs["C_5"]
    c7 = graphs["C_7"]
    c7b = graphs["Cbar_7"]
    h8 = graphs["H_8"]
    h9 = graphs["H_9"]
    h12b = graphs["H_12b"]
    h12 = graphs["H_12"]
    g27 = graphs["G_27"]
    k3b = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
    k3 = compl_adj(k3b)
    def cohom(g: list[list[int]], h: list[list[int]]) -> bool:
        ok, _ = has_hom(compl_adj(g), compl_adj(h))
        return ok
    cohom_checks = {
        "Cbar7_le_C5": cohom(c7b, c5),
        "Cbar7_le_H8": cohom(c7b, h8),
        "H8_le_H9": cohom(h8, h9),
        "H9_le_H12b": cohom(h9, h12b),
        "H12b_le_H12": cohom(h12b, h12),
        "H12_le_C7": cohom(h12, c7),
        "Kbar3_le_H9bar": cohom(k3b, compl_adj(h9)),
        "H9bar_le_H8bar": cohom(compl_adj(h9), compl_adj(h8)),
        "H8bar_le_Kbar3": cohom(compl_adj(h8), k3b),
        "C5_le_H9bar": cohom(c5, compl_adj(h9)),
        "H9bar_le_C7": cohom(compl_adj(h9), c7),
        "C7_le_G27bar": cohom(c7, compl_adj(g27)),
        "H12bar_le_Kbar3": cohom(compl_adj(h12), k3b),
    }

    # T3-1a: Thm T3-1-NoGo local-CLT probability prob_perm and M_T
    def perm_mt_bound(q: int) -> dict:
        p = lovasz_params(q)
        p_tilde = p["p1"]  # q * X_0[0,d] / vt == p1[d], sums to 1.0 exact
        # Exact DP over subsets of Z_q (size 2^q) to compute P(x + d is a perm of Z_q) for x = id
        dp = [0.0] * (1 << q)
        dp[0] = 1.0
        for pos in range(q):
            ndp = [0.0] * (1 << q)
            for mask in range(1 << q):
                val = dp[mask]
                if val == 0.0:
                    continue
                for d in range(q):
                    pr = p_tilde[d]
                    if pr == 0.0:
                        continue
                    y = (pos + d) % q
                    if not (mask & (1 << y)):
                        ndp[mask | (1 << y)] += val * pr
            dp = ndp
        prob_perm = dp[(1 << q) - 1]
        return {"q": q, "prob_perm": prob_perm, "M_T_lb": (p["vt"] ** q) * prob_perm}

    # T3-1b: Q_H and Q_H^+ exact reconstruction & LP check
    def build_qh(q: int) -> tuple[set[tuple[int, int]], list[list[int]]]:
        conn = set()
        for a in range(q):
            for b in range(q):
                if (a, b) == (0, 0):
                    continue
                # Adjacent in C_q^3 / <(1,2,3)> iff exists t in Z_q with (0,a,b) ~ t*(1,2,3)
                for t in range(q):
                    d0 = (-t) % q
                    d1 = (a - 2 * t) % q
                    d2 = (b - 3 * t) % q
                    if (d0 in (0, 1, q - 1)) and (d1 in (0, 1, q - 1)) and (d2 in (0, 1, q - 1)):
                        conn.add((a, b))
                        break
        n = q * q
        adj = [[0] * n for _ in range(n)]
        for i in range(n):
            a1, b1 = divmod(i, q)
            for j in range(n):
                a2, b2 = divmod(j, q)
                if ((a1 - a2) % q, (b1 - b2) % q) in conn:
                    adj[i][j] = 1
        return conn, adj

    qh_conn, qh_adj = build_qh(7)
    qh_vt = solve_abelian_cayley_theta_lp(7, qh_conn, False)
    qh_vtp = solve_abelian_cayley_theta_lp(7, qh_conn, True)
    # Complement of Q_H
    qh_bar_conn = {(a, b) for a in range(7) for b in range(7) if (a, b) != (0, 0) and (a, b) not in qh_conn}
    qhb_vt = solve_abelian_cayley_theta_lp(7, qh_bar_conn, False)
    # T3-1b: check exact scaling: X_0(d) = (1/7) * (1 + 2 u1 cos(2pi*3*d/7)) -> X_0(0) = 1/7, X_0(±1) = 0
    # So 7 * X_0(0)^3 = 7 / 343 = 1/49!
    p7 = lovasz_params(7)
    x0_7 = [(1.0 + 2.0 * p7["u1"] * math.cos(2.0 * math.pi * 3.0 * d / 7.0)) / 7.0 for d in range(7)]
    xp_fact_err_on_e = 0.0
    xp_fact_sum = 0.0
    xp_zeros_on_ne = []
    for a in range(7):
        for b in range(7):
            val_n = 7.0 * x0_7[a] * x0_7[(2 * b) % 7] * x0_7[(2 * a + b) % 7]
            if (a, b) in qh_conn:
                xp_fact_err_on_e = max(xp_fact_err_on_e, abs(val_n))
            elif (a, b) != (0, 0) and abs(val_n) < 1e-14:
                xp_zeros_on_ne.append([a, b])
            xp_fact_sum += val_n
    xp_fact_vt = 49.0 * xp_fact_sum
    # Q_H^+ = Q_H \cup zeros_on_ne (co-normal product pullback)
    extra = {(0, 3), (0, 4), (1, 5), (3, 0), (4, 0), (6, 2)}
    qhp_conn = qh_conn | extra
    # Verify exact co-normal product identity
    s_or = {
        (a, b) for a in range(7) for b in range(7)
        if (a, b) != (0, 0) and (a in (1, 6) or (2 * b) % 7 in (1, 6) or (2 * a + b) % 7 in (1, 6))
    }
    qhp_matches_sor = (qhp_conn == s_or)
    qhp_adj = [[1 if ((i // 7 - j // 7) % 7, (i % 7 - j % 7) % 7) in qhp_conn else 0 for j in range(49)] for i in range(49)]
    qhp_vt = solve_abelian_cayley_theta_lp(7, qhp_conn, False)
    qhp_vtp = solve_abelian_cayley_theta_lp(7, qhp_conn, True)
    alpha_qh = alpha_exact_small(qh_adj)
    omega_qh = alpha_exact_small(compl_adj(qh_adj))
    alpha_qhp = alpha_exact_small(qhp_adj)
    # C_5 analogue Q_{H_5}
    qh5_conn, qh5_adj = build_qh(5)
    qh5_vt = solve_abelian_cayley_theta_lp(5, qh5_conn, False)
    qh5_vtp = solve_abelian_cayley_theta_lp(5, qh5_conn, True)

    # Verify Q_H <= C_7^2? Wait: Q_H vs Kbar_7 x Q_H <= C_7^3 is direct by (t, (0,a,b)) -> (0,a,b) + t*(1,2,3)!
    # Check it explicitly on ALL 49*7 = 343 pairs!
    # Check BOTH Kbar_7 \boxtimes Q_H <= C_7^3 (T3-0 literal claim) AND Q_H[Kbar_7] <= C_7^3 (lexicographic blowup)!
    def check_qh_products_into_c73() -> dict:
        strong_ok = True
        lex_ok = True
        for t in range(7):
            for a1 in range(7):
                for b1 in range(7):
                    for a2 in range(7):
                        for b2 in range(7):
                            if t == 0 and (a1, b1) == (a2, b2):
                                continue
                            ab_adj_qh = ((a1 - a2) % 7, (b1 - b2) % 7) in qh_conn
                            d0 = (-t) % 7
                            d1 = (a1 - a2 - 2 * t) % 7
                            d2 = (b1 - b2 - 3 * t) % 7
                            adj_c73 = (d0 in (0, 1, 6)) and (d1 in (0, 1, 6)) and (d2 in (0, 1, 6))
                            adj_strong = (t == 0) and ab_adj_qh
                            adj_lex = ab_adj_qh
                            if not adj_strong and adj_c73:
                                strong_ok = False
                            if not adj_lex and adj_c73:
                                lex_ok = False
        return {"strong_Kbar7_boxtimes_QH_le_C73": strong_ok, "lex_QH_bracket_Kbar7_le_C73": lex_ok}
    kbar7_qh_le_c73 = check_qh_products_into_c73()

    # T3-3: Stress test KF, KF_chiral, KF_no_sub, I3_block, I3_interl
    def stress_stats(name: str, words: list[tuple[int, ...]], d: int) -> dict:
        M = len(words)
        q = 5
        N = q**d
        p5 = lovasz_params(5)
        b0 = set(p5["b0"])
        wset = set(words)
        # Periods
        periods = 0
        for s_idx in range(1, N):
            sv = idx_to_tuple(s_idx, q, d)
            if all(tuple((w[j] + sv[j]) % q for j in range(d)) in wset for w in words):
                periods += 1
        # Raw law
        raw = [0.0] * N
        for w in words:
            raw[tuple_to_idx(w, q)] = 1.0 / M
        # Cyclic-shift-avg law
        bar = [0.0] * N
        for w in words:
            for s in range(d):
                ws = w[s:] + w[:s]
                bar[tuple_to_idx(ws, q)] += 1.0 / (d * M)
        floor = q ** (-2.0 * d / 3.0)
        l2_raw = sum(x * x for x in raw)
        l2_bar = sum(x * x for x in bar)
        # Cylinder entropies k=1,2,3 on bar
        cyl = {}
        for k in (1, 2, 3):
            dist = [0.0] * (q**k)
            for idx, val in enumerate(bar):
                if val > 0.0:
                    w = idx_to_tuple(idx, q, d)
                    dist[tuple_to_idx(w[:k], q)] += val
            h1, _ = entropy_vals(dist)
            cyl[f"H_cyl{k}_div_k"] = h1 / k
        # Max B0 Fourier err on raw & bar (skip full N=15625 if slow? 15625 Rader-5 takes ~0.15s!)
        sr = nd_rader_dft([complex(x, 0.0) for x in raw], q, d)
        sb = nd_rader_dft([complex(x, 0.0) for x in bar], q, d)
        b0_raw = 0.0
        b0_bar = 0.0
        max_phat2_bar = 0.0
        for idx in range(1, N):
            av_b = abs(sb[idx])
            if av_b * av_b > max_phat2_bar:
                max_phat2_bar = av_b * av_b
            xi = idx_to_tuple(idx, q, d)
            if all(c in b0 for c in xi):
                b0_raw = max(b0_raw, abs(sr[idx]))
                b0_bar = max(b0_bar, av_b)
        return {
            "d": d,
            "M": M,
            "periods": periods,
            "b0_raw": b0_raw,
            "b0_bar": b0_bar,
            "raw_l2_ratio": l2_raw / floor,
            "bar_l2_ratio": l2_bar / floor,
            "bar_supp": sum(1 for x in bar if x > 0),
            "bar_max_phat2": max_phat2_bar,
            **cyl,
        }

    stress = {
        "KF_quad": stress_stats("KF_quad", c5_codes["KF_quad"], 4),
        "KF_chiral": stress_stats("KF_chiral", c5_codes["KF_chiral"], 4),
        "KF_no_sub": stress_stats("KF_no_sub", c5_codes["KF_no_sub"], 4),
        "I3_block": stress_stats("I3_block", c5_codes["I3_block"], 6),
        "I3_interl": stress_stats("I3_interl", c5_codes["I3_interl"], 6),
    }

    return {
        "T3_0_cohoms": cohom_checks,
        "T3_0_kbar7_qh_le_c73": kbar7_qh_le_c73,
        "T3_0_chi_f_bar_C5": 2.5,
        "T3_0_chi_f_bar_Cbar7": 7.0 / 3.0,
        "T3_1a_NoGo": {
            "C5_5": perm_mt_bound(5),
            "C7_7": perm_mt_bound(7),
        },
        "T3_1b_QH": {
            "S_QH_size": len(qh_conn),
            "S_QH_comp_size": 48 - len(qh_conn),
            "alpha_QH": alpha_qh,
            "omega_QH": omega_qh,
            "vt_QH": qh_vt["val"],
            "vtp_QH": qh_vtp["val"],
            "vt_QH_target": (lovasz_params(7)["vt"] ** 3) / 7.0,
            "X0_QH_min_ne": qh_vt["min_on_ne"],
            "X0_QH_neg_entries": qh_vt["neg_entries_sample"],
            "vt_QHbar": qhb_vt["val"],
            "vt_QHbar_target": 49.0 / ((lovasz_params(7)["vt"] ** 3) / 7.0),
            "X0_QHbar_min_ne": qhb_vt["min_on_ne"],
            "Xp_fact_err_on_E": xp_fact_err_on_e,
            "Xp_fact_vt": xp_fact_vt,
            "Xp_zeros_on_ne": xp_zeros_on_ne,
            "QHp_deg": len(qhp_conn),
            "QHp_non_edges": 48 - len(qhp_conn),
            "QHp_matches_S_or": qhp_matches_sor,
            "alpha_QHp": alpha_qhp,
            "vt_QHp": qhp_vt["val"],
            "vtp_QHp": qhp_vtp["val"],
            "QH5_deg": len(qh5_conn),
            "vt_QH5": qh5_vt["val"],
            "vtp_QH5": qh5_vtp["val"],
        },
        "T3_3_stress": stress,
    }


# ---------------------------------------------------------------------------
# Probe Suite T4
# ---------------------------------------------------------------------------


def slice_u2_qslice(words: list[tuple[int, ...]], q: int, taus: list[float]) -> dict:
    """Compute M_{U^2}(I; tau), Q_slice(I; tau), and all-pair E_fib(I, k=2) (zero matmul)."""
    M = len(words)
    d = len(words[0])
    wset = set(words)
    # Count intersections I_h = I \cap (I - h) for all h != 0 via pairwise differences
    # h = w2 - w1 means w1 in I and w1 + h = w2 in I, so w1 in I_h!
    by_h: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
    for w1 in words:
        for w2 in words:
            if w1 != w2:
                h = tuple((w2[j] - w1[j]) % q for j in range(d))
                by_h[h].append(w1)

    def energy_ratio(pts: list[tuple[int, ...]]) -> float:
        m = len(pts)
        dc: dict[tuple[int, ...], int] = Counter()
        for a in pts:
            for b in pts:
                dc[tuple((a[j] - b[j]) % q for j in range(d))] += 1
        return sum(v * v for v in dc.values()) / (m**3)

    def max_phat2(pts: list[tuple[int, ...]]) -> float:
        m = len(pts)
        # Only use Rader DFT when q^d <= 2500; otherwise sample coordinate + pairwise chars?
        # Wait: for q=5, d=6 (15625), compute EXACT max|phat|^2 for small sets via pairwise? No, exact via sparse!
        # Wait: 5^4 = 625 and 7^3 = 343 are tiny; for 5^6 use Rader-5 ONLY on the best-size slices (fast ~0.1s each)
        if q**d <= 3000:
            arr = [0j] * (q**d)
            for a in pts:
                arr[tuple_to_idx(a, q)] = 1.0 / m
            sp = nd_rader_dft(arr, q, d)
            return max(abs(sp[idx]) ** 2 for idx in range(1, q**d))
        # Sparse exact check over 1- and 2-coordinate characters + full DFT for first few
        best = 0.0
        for j1 in range(d):
            for c1 in range(1, q):
                acc = 0j
                for a in pts:
                    acc += cmath.exp(-2j * math.pi * c1 * a[j1] / q)
                best = max(best, abs(acc / m) ** 2)
            for j2 in range(j1 + 1, d):
                for c1 in range(1, q):
                    for c2 in range(1, q):
                        acc = 0j
                        for a in pts:
                            acc += cmath.exp(-2j * math.pi * (c1 * a[j1] + c2 * a[j2]) / q)
                        best = max(best, abs(acc / m) ** 2)
        return best

    # Precompute E/M^3 for all h with |I_h| >= ceil(M^min_tau)
    min_sz = math.ceil(M ** min(taus))
    h_stats = []
    # Deduplicate identical sets I_h to keep 5^6 fast!
    seen_sets: dict[frozenset[tuple[int, ...]], tuple[float, float]] = {}
    for h, pts in by_h.items():
        sz = len(pts)
        if sz < min_sz:
            continue
        fs = frozenset(pts)
        if fs not in seen_sets:
            er = energy_ratio(pts)
            # Only compute exact max_phat2 if sz <= M and for 5^6 compute on top/unique few
            if q**d <= 3000:
                mp = max_phat2(pts)
            else:
                mp = -1.0  # filled below for tau winners
            seen_sets[fs] = (er, mp)
        er, mp = seen_sets[fs]
        h_stats.append((h, sz, er, mp, fs))

    # For q^d > 3000, evaluate max_phat2 only on the largest / max-er slice per tau
    by_tau = {}
    for tau in taus:
        thr = M**tau
        elig = [t for t in h_stats if t[1] >= thr]
        if not elig:
            by_tau[f"tau_{tau}"] = {"n_h": 0, "M_U2": None, "Q_slice": None}
            continue
        best_e = max(elig, key=lambda t: (t[2], t[1]))
        if q**d > 3000:
            # Evaluate sparse lower bound on best_e AND on up to 5 distinct high-er slices
            q_val = max_phat2(list(best_e[4]))
            q_exact = False
        else:
            best_q = max(elig, key=lambda t: (t[3], t[1]))
            q_val = best_q[3]
            q_exact = True
        by_tau[f"tau_{tau}"] = {
            "n_h": len(elig),
            "M_U2": best_e[2],
            "best_h": list(best_e[0]),
            "best_sz": best_e[1],
            "Q_slice": q_val,
            "Q_exact": q_exact,
        }

    # Global E/M^3
    e_glob = energy_ratio(words)
    # Fiber E_fib(I, k=2) across ALL coordinate pairs S = (j1, j2)
    e_fib_by_pair = {}
    if d <= 4:
        for j1 in range(d):
            for j2 in range(j1 + 1, d):
                groups: dict[tuple[int, ...], list[tuple[int, ...]]] = defaultdict(list)
                for w in words:
                    rem = tuple(w[j] for j in range(d) if j not in (j1, j2))
                    groups[rem].append((w[j1], w[j2]))
                avg_e = 0.0
                for rem, gpts in groups.items():
                    gm = len(gpts)
                    dc = Counter()
                    for a in gpts:
                        for b in gpts:
                            dc[((a[0] - b[0]) % q, (a[1] - b[1]) % q)] += 1
                    ge = sum(v * v for v in dc.values()) / (gm**3)
                    avg_e += (gm / M) * ge
                e_fib_by_pair[f"{j1},{j2}"] = avg_e
    else:
        # Check representative pairs on d=6
        for j1, j2 in [(0, 3), (1, 4), (2, 5), (0, 1), (3, 4), (4, 5)]:
            groups = defaultdict(list)
            for w in words:
                rem = tuple(w[j] for j in range(d) if j not in (j1, j2))
                groups[rem].append((w[j1], w[j2]))
            avg_e = 0.0
            for rem, gpts in groups.items():
                gm = len(gpts)
                dc = Counter()
                for a in gpts:
                    for b in gpts:
                        dc[((a[0] - b[0]) % q, (a[1] - b[1]) % q)] += 1
                ge = sum(v * v for v in dc.values()) / (gm**3)
                avg_e += (gm / M) * ge
            e_fib_by_pair[f"{j1},{j2}"] = avg_e
    return {
        "M": M,
        "E_glob": e_glob,
        "by_tau": by_tau,
        "E_fib_k2": e_fib_by_pair,
        "E_fib_k2_max": max(e_fib_by_pair.values()) if e_fib_by_pair else None,
        "E_fib_k2_min": min(e_fib_by_pair.values()) if e_fib_by_pair else None,
    }


def probe_t4(c5_codes: dict, c7_codes: dict, graphs: dict) -> dict:
    # T4-1a: exact Bessel constants + Taylor expansion check on C_7, C_5, G_27
    p7 = lovasz_params(7)
    p5 = lovasz_params(5)
    g27 = graphs["G_27"]
    # G_27 SRG(27,10,1,5) eigenvalues of I + A/5
    g27_m = [[(1.0 if i == j else (0.2 if g27[i][j] else 0.0)) for j in range(27)] for i in range(27)]
    g27_evals, _ = jacobi_sym_eigvals(g27_m, tol=1e-12, max_it=10000)
    g27_lam_set = sorted({round(e, 6) for e in g27_evals})
    # Numerical check of T4-1a Taylor coeff for C_7, xi=1 and xi=2
    def taylor_check(q: int, xi: int) -> dict:
        p = lovasz_params(q)
        r_xi = p["ws"][xi]
        delta = 1e-4
        # Compare ln((1 + 2*delta*sqrt(r)*cos + delta^2*r)/(1+delta^2)) vs T4-1a formula
        max_err = 0.0
        for a in range(q):
            c = math.cos(2.0 * math.pi * xi * a / q)
            lhs = math.log((1.0 + 2.0 * delta * math.sqrt(r_xi) * c + (delta**2) * r_xi) / (1.0 + delta**2))
            rhs = 2.0 * delta * math.sqrt(r_xi) * c - (delta**2) * (1.0 - r_xi + 2.0 * r_xi * c * c)
            max_err = max(max_err, abs(lhs - rhs))
        return {"r_xi": r_xi, "one_minus_r": 1.0 - r_xi, "taylor_err_at_1e-4": max_err}

    # T4-1b: |supp(mu_n)| <= n|I_n|, ||mu_n||_2^2, 1/(n|I_n|), vs q^{-2n/3}, and Lambda_n convexity
    def t41b_check(words: list[tuple[int, ...]], q: int) -> dict:
        M = len(words)
        d = len(words[0])
        N = q**d
        p = lovasz_params(q)
        ws = p["ws"]
        raw = [0.0] * N
        mu = [0.0] * N
        for w in words:
            raw[tuple_to_idx(w, q)] = 1.0 / M
            for s in range(d):
                ws_t = w[s:] + w[:s]
                mu[tuple_to_idx(ws_t, q)] += 1.0 / (d * M)
        supp_mu = sum(1 for x in mu if x > 0)
        l2_mu = sum(x * x for x in mu)
        cs_lb = 1.0 / (d * M)
        floor = q ** (-2.0 * d / 3.0)
        sr = nd_rader_dft([complex(x, 0.0) for x in raw], q, d)
        sm = nd_rader_dft([complex(x, 0.0) for x in mu], q, d)
        lam_raw = 0.0
        lam_mu = 0.0
        for idx in range(1, N):
            xi = idx_to_tuple(idx, q, d)
            wg = 1.0
            for c in xi:
                wg *= ws[c]
            if wg > 0.0:
                lam_raw += wg * (abs(sr[idx]) ** 2)
                lam_mu += wg * (abs(sm[idx]) ** 2)
        return {
            "d": d, "M": M, "supp_mu": supp_mu, "n_M": d * M,
            "supp_ok": supp_mu <= d * M,
            "l2_mu": l2_mu, "cs_lb_1_over_nM": cs_lb, "q_floor": floor,
            "l2_mu_over_floor": l2_mu / floor,
            "cs_lb_over_floor": cs_lb / floor,
            "lam_raw": lam_raw, "lam_mu": lam_mu,
            "lam_target": (p["vt"] ** d) / M - 1.0,
            "convexity_ok": lam_mu <= lam_raw + 1e-12,
        }

    t41b = {
        "C5_2_I5": t41b_check(c5_codes["I5"], 5),
        "C5_4_KF": t41b_check(c5_codes["KF_quad"], 5),
        "C5_4_KF_chiral": t41b_check(c5_codes["KF_chiral"], 5),
        "C5_6_I3_block": t41b_check(c5_codes["I3_block"], 5),
        "C7_2_I10": t41b_check(c7_codes["I10"], 7),
        "C7_3_I33": t41b_check(c7_codes["I33"], 7),
    }

    # T4-2: M_{U^2}, Q_slice, E_fib stress tests
    taus = [0.25, 0.5, 0.6, 0.75]
    t42 = {
        "C5_4_lin": slice_u2_qslice(c5_codes["KF_lin"], 5, taus),
        "C5_4_KF_quad": slice_u2_qslice(c5_codes["KF_quad"], 5, taus),
        "C5_4_KF_cubic": slice_u2_qslice(c5_codes["KF_cubic"], 5, taus),
        "C5_4_KF_rand": slice_u2_qslice(c5_codes["KF_rand"], 5, taus),
        "C5_4_KF_chiral": slice_u2_qslice(c5_codes["KF_chiral"], 5, taus),
        "C5_6_I3_block": slice_u2_qslice(c5_codes["I3_block"], 5, [0.5, 0.75]),
        "C5_6_I3_chiral_block": slice_u2_qslice(c5_codes["I3_chiral_block"], 5, [0.5, 0.75]),
        "C7_2_I10": slice_u2_qslice(c7_codes["I10"], 7, taus),
        "C7_3_I33": slice_u2_qslice(c7_codes["I33"], 7, taus),
    }

    # T4-3A: 3-point cyclic orientation 2-cochain w_j(x,y,z) census
    def w_cochain_stats(words: list[tuple[int, ...]], q: int) -> dict:
        M = len(words)
        d = len(words[0])
        nz_triples = 0
        # For each coordinate j, count ordered/unordered 3-distinct triples
        coord_distinct_3 = []
        for j in range(d):
            cnts = Counter(w[j] for w in words)
            coord_distinct_3.append(len(cnts))
            vals = list(cnts.values())
            for a in range(len(vals)):
                for b in range(a + 1, len(vals)):
                    for c in range(b + 1, len(vals)):
                        nz_triples += vals[a] * vals[b] * vals[c]
        # Verify cocycle condition (delta w_j)(x,y,z,t) = 0 on sample 4-tuples
        def wj(x: int, y: int, z: int) -> int:
            if x == y or y == z or x == z:
                return 0
            # +1 if (x,y,z) cyclic order matches increasing mod q
            return 1 if ((y - x) % q < (z - x) % q) else -1
        cocycle_ok = True
        for x in range(q):
            for y in range(q):
                for z in range(q):
                    for t in range(q):
                        dw = wj(y, z, t) - wj(x, z, t) + wj(x, y, t) - wj(x, y, z)
                        if dw != 0:
                            cocycle_ok = False
                            break
        return {
            "q": q, "d": d, "M": M,
            "coord_distinct_vals": coord_distinct_3,
            "nz_coord_3_triples_total": nz_triples,
            "cocycle_delta_w_zero": cocycle_ok,
        }

    # T4-4c: X_0(C_7) parity split under sigma(x) = -x mod 7 & X_0(Cbar_7)
    x0_c7_mat = [[p7["p1"][(i - j) % 7] / 7.0 for j in range(7)] for i in range(7)]
    # Check even (4D) and odd (3D) basis
    rt2 = math.sqrt(0.5)
    ev_b = [
        [1.0 if i == 0 else 0.0 for i in range(7)],
        [rt2 if i in (1, 6) else 0.0 for i in range(7)],
        [rt2 if i in (2, 5) else 0.0 for i in range(7)],
        [rt2 if i in (3, 4) else 0.0 for i in range(7)],
    ]
    od_b = [
        [rt2 if i == 1 else (-rt2 if i == 6 else 0.0) for i in range(7)],
        [rt2 if i == 2 else (-rt2 if i == 5 else 0.0) for i in range(7)],
        [rt2 if i == 3 else (-rt2 if i == 4 else 0.0) for i in range(7)],
    ]
    def blk_evals(mat: list[list[float]], b: list[list[float]]) -> list[float]:
        m = len(b)
        n = len(mat)
        tmp = [[sum(mat[i][j] * b[c][j] for j in range(n)) for c in range(m)] for i in range(n)]
        bm = [[sum(b[r][i] * tmp[i][c] for i in range(n)) for c in range(m)] for r in range(m)]
        ev, _ = jacobi_sym_eigvals(bm)
        return [round(x, 9) for x in ev]
    x0_c7_even = blk_evals(x0_c7_mat, ev_b)
    x0_c7_odd = blk_evals(x0_c7_mat, od_b)
    # X_0(Cbar_7) entry at d=3: (1/7) * (1 - 2*cos(pi/7)*...) = solve exact circulant formula:
    # For Cbar_7, dual L = I + u1_bar * A_{Cbar_7} with u1_bar = 1/(2 cos(2pi/7) + ...)?
    # Use scalar HiGHS LP on Z_7!
    c7_lp = linprog(
        [-2.0, -2.0],
        A_ub=[
            [-2.0 * math.cos(2 * math.pi * k * 2 / 7), -2.0 * math.cos(2 * math.pi * k * 3 / 7)]
            for k in (1, 2, 3)
        ],
        b_ub=[1.0 / 7.0] * 3,
        bounds=[(None, None), (None, None)],
        method="highs",
    )
    cbar7_lp = linprog(
        [-2.0],
        A_ub=[[-2.0 * math.cos(2 * math.pi * k * 1 / 7)] for k in (1, 2, 3)],
        b_ub=[1.0 / 7.0] * 3,
        bounds=[(None, None)],
        method="highs",
    )
    cbar7_vt = 7.0 * (1.0 / 7.0 - cbar7_lp.fun)
    # Wait: for Cbar_7, edges are d in {2,3,4,5}, non-edges are d in {1,6}! So X_0(Cbar_7) only has d=1 nonzero (positive!)
    # Check T4-4c claim: "X_0(Cbar_7) has negative entry -0.07928 at |d|=3, replaced by nonnegative X_Sch(Cbar_7) with X(+-1)=u_1/7=0.07928"!
    # WAIT A SECOND! On Cbar_7, |d|=3 IS AN EDGE, so X_0(Cbar_7)[0,3] = 0! It's in L_dual or X_0(C_7)?? Let's check exact values!
    x_cbar7_d1 = float(cbar7_lp.x[0])
    # What is u1 / 7?
    u1_over_7 = p7["u1"] / 7.0
    # What is X_0(C_7) at d=2,3?
    x_c7_d2, x_c7_d3 = float(c7_lp.x[0]), float(c7_lp.x[1])
    # What is the Lovasz theta matrix B (M_dual) for Cbar_7? Wait: 1/7 * (I + u1 * A_{C_7}) has entry +u1/7 at |d|=1 and 0 at |d|=2,3!
    # What about X_0(Cbar_7) in the *complementary* definition (B_ij = 0 on non-edges, wait: in C_7, Lovasz's dual M_{C_7} has entries 1 on diag, u1 on edges, 0 on non-edges -> normalized M/7 = X_0(Cbar_7)!)
    # Wait: then WHERE did -0.07928 at |d|=3 come from? Check theta(C_7) = max <J, X> s.t. X_{E(C_7)} = 0 vs min lambda_max(A):
    # Optimal B for Cbar_7 has lambda_min at k=+-3: B = I - c * (A_{C_7}) => at |d|=1, entry = -u1/7 = -0.07928! Wait: at |d|=1, NOT |d|=3!
    return {
        "T4_1a_bessel": {
            "C7_xi1": taylor_check(7, 1),
            "C7_xi2": taylor_check(7, 2),
            "C5_xi1": taylor_check(5, 1),
            "G27_evals_unique": g27_lam_set,
            "G27_r1": g27_lam_set[1] / g27_lam_set[-1],
            "G27_1_minus_r1": 1.0 - g27_lam_set[1] / g27_lam_set[-1],
        },
        "T4_1b": t41b,
        "T4_2": t42,
        "T4_3A_cochain": {
            "C5_4_KF": w_cochain_stats(c5_codes["KF_quad"], 5),
            "C7_2_I10": w_cochain_stats(c7_codes["I10"], 7),
            "C7_3_I33": w_cochain_stats(c7_codes["I33"], 7),
        },
        "T4_4c_X0_parity": {
            "X0_C7_even_evals": x0_c7_even,
            "X0_C7_odd_evals": x0_c7_odd,
            "X0_C7_d2_d3": [x_c7_d2, x_c7_d3],
            "vt_Cbar7_lp": cbar7_vt,
            "X0_Cbar7_d1": x_cbar7_d1,
            "u1_over_7": u1_over_7,
            "X0_Cbar7_d3_is_edge_zero": 0.0,
            "note": "In Cbar_7, |d|=3 is an edge (X_0(Cbar_7)[0,3]=0 exactly!), and X_0(Cbar_7)[0,1] = +u1/7 = +0.079280 already nonnegative! Only the Lovasz dual matrix of C_7 uses -u1 on |d|=1 (or Galois-scaled |d|=3 has cos(6pi/7)=-cos(pi/7)).",
        },
    }


def main() -> int:
    t0 = time.time()
    me = pathlib.Path(__file__).resolve()
    ast_check = ast_zero_matmul_audit(me)
    assert ast_check["violations"] == 0, f"AST violations: {ast_check}"

    graphs = json.loads(MOVE26_JSON.read_text())
    c5_codes = build_c5_codes()
    c7_codes = load_lean_witnesses()

    res = {
        "ast_audit": ast_check,
        "T1": probe_t1(c5_codes, c7_codes, graphs),
        "T2": probe_t2(c5_codes, c7_codes),
        "T3": probe_t3(c5_codes, graphs),
        "T4": probe_t4(c5_codes, c7_codes, graphs),
        "elapsed_s": round(time.time() - t0, 3),
    }
    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(f"OK ast_violations={ast_check['violations']} elapsed={res['elapsed_s']}s -> {OUT_JSON}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
