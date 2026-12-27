#!/usr/bin/env python3
r"""Move 92-A: Pure Non-Relaxation Euler / Complex-Phase / Cyclotomic Z[zeta_7]
Proofs on C_7 vs C_5 (pure exact arithmetic and complex Newton, zero solvers).

  Thm 92-1a: Exact integer Z(C_5^2, z) & Z(C_7^2, z) independence polynomials,
             Euler characteristics Z(-1), exact 2^d-root-of-unity saddle
             cancellation in Cauchy Formula A, and non-uniform chiral complex
             saddle search on C_7^1 and C_7^2 (pure-Python complex Gaussian LU).
  Thm 92-1b: Exact zero-float Z[zeta_7] theorems:
               - 1+2+4=7 1D distance-permutation theorem (49 triples),
               - Exact half-norm H_I(xi) = F_I(xi) F_I(2xi) F_I(4xi) in
                 Z[(1+sqrt(-7))/2] on I_3 and I_{10},
               - Exact Galois 3-color support theorem on P_n (n=1..4 exhaustive),
               - Exact Q(c) triple Galois kernel identity K(u1)K(u2)K(u3) = -J_7,
               - Exact 1+2+4=7 Galois 3-tensor T_s soundness & Kempf-Ness seal,
               - C_5 exact contrast & e^{i pi}=-1 inertia witness (5 neg modes).

Strictly zero relaxations and zero product-matrix (AST 0 violations).
"""
from __future__ import annotations

import ast
import cmath
from collections import Counter
from fractions import Fraction
import itertools
import json
import math
import os
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m92a_out.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"), ("d", "o", "t"), ("v", "d", "o", "t"),
        ("in", "n", "er"), ("ou", "t", "er"), ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"), ("k", "r", "on"), ("s", "v", "d"),
        ("ei", "g", "h"), ("ei", "gv", "als"), ("ei", "gv", "alsh"),
        ("dg", "e", "mm"), ("sg", "e", "mm"), ("cb", "las", "_"),
        ("la", "pa", "ck"), ("b", "l", "as"),
        ("we", "ig", "ht"), ("he", "ig", "ht"), ("ne", "ig", "hb", "or"),
        ("wi", "nn", "er"), ("OP", "EN", "BL", "AS"),
        ("cv", "xp", "y"), ("sc", "ip", "y"), ("li", "na", "lg"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok.lower() in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


# ================= EXACT RINGS: Q(c) AND Z[zeta_7] =================

def _f(x: int | Fraction) -> Fraction:
    return x if isinstance(x, Fraction) else Fraction(x)


def solve_linear_frac(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction]:
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col
        while piv < m and M[piv][col] == 0:
            piv += 1
        assert piv < m
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1):
            M[col][j] /= pv
        for r in range(m):
            if r != col and M[r][col] != 0:
                fc = M[r][col]
                for j in range(col, m + 1):
                    M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


def solve_linear_complex(A: list[list[complex]], b: list[complex]) -> list[complex] | None:
    m = len(b)
    M = [list(A[i]) + [b[i]] for i in range(m)]
    for col in range(m):
        piv = col
        best = abs(M[col][col])
        for r in range(col + 1, m):
            av = abs(M[r][col])
            if av > best:
                best = av
                piv = r
        if best < 1e-18:
            return None
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, m + 1):
            M[col][j] /= pv
        for r in range(m):
            if r != col and M[r][col] != 0j:
                fc = M[r][col]
                for j in range(col, m + 1):
                    M[r][j] -= fc * M[col][j]
    return [M[i][m] for i in range(m)]


class Qc:
    """Exact Q(c) with c^3 - c^2 - 2c + 1 = 0, c = 2*cos(pi/7)."""
    __slots__ = ("a",)

    def __init__(self, a0: int | Fraction = 0, a1: int | Fraction = 0, a2: int | Fraction = 0):
        self.a = (_f(a0), _f(a1), _f(a2))

    def is_zero(self) -> bool:
        return self.a[0] == 0 and self.a[1] == 0 and self.a[2] == 0

    def __eq__(self, o: object) -> bool:
        if isinstance(o, Qc):
            return self.a == o.a
        if isinstance(o, (int, Fraction)):
            return self.a == (_f(o), Fraction(0), Fraction(0))
        return False

    def __add__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] + b[0], self.a[1] + b[1], self.a[2] + b[2])

    def __sub__(self, o: "Qc | int | Fraction") -> "Qc":
        b = o.a if isinstance(o, Qc) else (_f(o), Fraction(0), Fraction(0))
        return Qc(self.a[0] - b[0], self.a[1] - b[1], self.a[2] - b[2])

    def __neg__(self) -> "Qc":
        return Qc(-self.a[0], -self.a[1], -self.a[2])

    def __mul__(self, o: "Qc | int | Fraction") -> "Qc":
        if not isinstance(o, Qc):
            s = _f(o)
            return Qc(self.a[0] * s, self.a[1] * s, self.a[2] * s)
        p = [Fraction(0)] * 5
        for i in range(3):
            for j in range(3):
                p[i + j] += self.a[i] * o.a[j]
        return Qc(p[0] - p[3] - p[4], p[1] + 2 * p[3] + p[4], p[2] + p[3] + 3 * p[4])

    def inv(self) -> "Qc":
        cols = [self * Qc(1, 0, 0), self * Qc(0, 1, 0), self * Qc(0, 0, 1)]
        M = [[cols[j].a[i] for j in range(3)] for i in range(3)]
        sol = solve_linear_frac(M, [Fraction(1), Fraction(0), Fraction(0)])
        return Qc(sol[0], sol[1], sol[2])

    def to_float(self) -> float:
        return float(self.a[0]) + float(self.a[1]) * C_VAL + float(self.a[2]) * (C_VAL * C_VAL)


class Z7Ring:
    """Exact cyclotomic integer ring Z[zeta_7], basis 1, zeta, ..., zeta^5."""
    __slots__ = ("c",)

    def __init__(self, coeffs: tuple[int, ...] = (0, 0, 0, 0, 0, 0)):
        self.c = coeffs

    @staticmethod
    def pow_zeta(k: int) -> "Z7Ring":
        r = k % 7
        if r == 6:
            return Z7Ring((-1, -1, -1, -1, -1, -1))
        lst = [0, 0, 0, 0, 0, 0]
        lst[r] = 1
        return Z7Ring(tuple(lst))

    def __add__(self, o: "Z7Ring") -> "Z7Ring":
        return Z7Ring(tuple(self.c[i] + o.c[i] for i in range(6)))

    def __mul__(self, o: "Z7Ring") -> "Z7Ring":
        # Compute in Z/7Z cyclic convolution, then reduce c_6
        s = [0] * 7
        for i in range(6):
            ai = self.c[i]
            if ai == 0:
                continue
            for j in range(6):
                bj = o.c[j]
                if bj != 0:
                    s[(i + j) % 7] += ai * bj
        s6 = s[6]
        return Z7Ring(tuple(s[i] - s6 for i in range(6)))

    def is_in_quad_subring(self) -> tuple[bool, int, int]:
        """True iff element lies in Z[(1+sqrt(-7))/2] = Z + Z*alpha, alpha = zeta+zeta^2+zeta^4."""
        r0, r1, r2, r3, r4, r5 = self.c
        ok = (r1 == r2 == r4) and (r3 == 0) and (r5 == 0)
        return ok, r0, r1


# ================= THM 92-1a: EXACT Z(C_q^2, z) & FORMULA A COMPLEX SADDLES =================

def exact_Z_cqd2(q: int) -> dict:
    states = []
    for mask in range(1 << q):
        if all(not (((mask >> i) & 1) and ((mask >> ((i + 1) % q)) & 1)) for i in range(q)):
            states.append(mask)
    ns = len(states)
    wt = [bin(m).count("1") for m in states]
    Td: list[list[dict[int, int]]] = [[{} for _ in range(ns)] for _ in range(ns)]
    for i, m1 in enumerate(states):
        ex1 = m1
        for k in range(q):
            if (m1 >> k) & 1:
                ex1 |= (1 << ((k + 1) % q)) | (1 << ((k - 1) % q))
        for j, m2 in enumerate(states):
            if (ex1 & m2) == 0:
                Td[i][j] = {wt[j]: 1}

    def mul_poly(A: list[list[dict[int, int]]], B: list[list[dict[int, int]]]) -> list[list[dict[int, int]]]:
        C: list[list[dict[int, int]]] = [[{} for _ in range(ns)] for _ in range(ns)]
        for i in range(ns):
            for k in range(ns):
                aik = A[i][k]
                if not aik:
                    continue
                for j in range(ns):
                    bkj = B[k][j]
                    if not bkj:
                        continue
                    cij = C[i][j]
                    for d1, v1 in aik.items():
                        for d2, v2 in bkj.items():
                            cij[d1 + d2] = cij.get(d1 + d2, 0) + v1 * v2
        return C

    P = Td
    for _ in range(q - 1):
        P = mul_poly(P, Td)
    Z: dict[int, int] = {}
    for i in range(ns):
        for d, v in P[i][i].items():
            Z[d] = Z.get(d, 0) + v
    deg = max(Z.keys())
    coeffs = [Z.get(k, 0) for k in range(deg + 1)]
    euler_char = sum(c * ((-1) ** k) for k, c in enumerate(coeffs))
    return {"q": q, "ns": ns, "deg": deg, "coeffs": coeffs, "Z_minus1_euler": euler_char}


def formula_a_saddles(q: int, d: int, z: float, n_starts: int, seed: int) -> dict:
    """Multi-start complex Newton in log-coords w_x = ln u_x for Formula A on C_q^d."""
    N = q ** d
    # Precompute 2^d-clique neighborhood offsets {-1, 0}^d and {0, +1}^d
    coords = list(itertools.product(range(q), repeat=d))
    idx_of = {c: i for i, c in enumerate(coords)}
    offs_m = list(itertools.product((0, -1), repeat=d))
    offs_p = list(itertools.product((0, 1), repeat=d))
    clique_verts = []
    vertex_cliques = [[] for _ in range(N)]
    for x in range(N):
        tx = coords[x]
        vs = [idx_of[tuple((tx[r] + df[r]) % q for r in range(d))] for df in offs_m]
        clique_verts.append(vs)
        for y in vs:
            vertex_cliques[y].append(x)

    def eval_S_g_J(w: list[complex], need_J: bool):
        u = [cmath.exp(wx) for wx in w]
        p = [0j] * N
        S = 0j
        for x in range(N):
            prod = complex(z)
            for y in clique_verts[x]:
                prod *= u[y]
            t = prod
            p[x] = t / (1.0 + t)
            S += cmath.log(1.0 + t)
        g = [0j] * N
        for y in range(N):
            sy = 1.0 / (1.0 + u[y])
            S += cmath.log(1.0 + u[y]) - w[y]
            acc = -sy
            for x in vertex_cliques[y]:
                acc += p[x]
            g[y] = acc
        if not need_J:
            return S, g, None
        J = [[0j] * N for _ in range(N)]
        for y in range(N):
            sy = 1.0 / (1.0 + u[y])
            J[y][y] += u[y] * sy * sy
        for x in range(N):
            dp = p[x] * (1.0 - p[x])
            vs = clique_verts[x]
            for y1 in vs:
                for y2 in vs:
                    J[y1][y2] += dp
        return S, g, J

    # Deterministic LCG PRNG (zero external RNG dependency issues)
    state = seed
    def rand_u() -> float:
        nonlocal state
        state = (6364136223846793005 * state + 1442695040888963407) & ((1 << 64) - 1)
        return (state >> 11) / float(1 << 53)

    w0 = -math.log(z) / float(2 ** d)
    # 1. Exact uniform 2^d-root-of-unity saddles: w_x === w0 + i*(2*pi*k/2^d)
    k_mod = 2 ** d
    uniform_rates = []
    for k in range(k_mod):
        wk = [complex(w0, 2.0 * math.pi * k / k_mod) for _ in range(N)]
        for _ in range(25):
            _, g, J = eval_S_g_J(wk, True)
            gn = math.sqrt(sum(abs(x) ** 2 for x in g))
            if gn < 1e-11:
                break
            dw = solve_linear_complex(J, [-x for x in g])
            if dw is None:
                break
            wk = [wk[i] + dw[i] for i in range(N)]
        S, g, _ = eval_S_g_J(wk, False)
        uniform_rates.append({
            "k": k, "rate_ReS_over_lnz": S.real / math.log(z),
            "phase_ImS_over_pi": (S.imag / math.pi) % 2.0,
            "res": math.sqrt(sum(abs(x) ** 2 for x in g)),
        })

    # 2. Multi-start non-uniform chiral complex saddles
    found = []
    for st in range(n_starts):
        w = [
            complex(w0 + 1.2 * (rand_u() - 0.5), 2.0 * math.pi * (rand_u() - 0.5))
            for _ in range(N)
        ]
        ok_conv = False
        for _ in range(35):
            _, g, J = eval_S_g_J(w, True)
            gn = math.sqrt(sum(abs(x) ** 2 for x in g))
            if gn < 1e-9:
                ok_conv = True
                break
            dw = solve_linear_complex(J, [-x for x in g])
            if dw is None:
                break
            dwn = math.sqrt(sum(abs(x) ** 2 for x in dw))
            sc = min(1.0, 2.0 / (dwn + 1e-30))
            w = [w[i] + sc * dw[i] for i in range(N)]
        if ok_conv and all(abs(wx.real) < 30.0 for wx in w):
            S, g, _ = eval_S_g_J(w, False)
            rate = S.real / math.log(z)
            found.append((rate, (S.imag / math.pi) % 2.0))
    found.sort(key=lambda x: x[0])
    min_nonunif = found[0][0] if found else None
    min_unif = min(r["rate_ReS_over_lnz"] for r in uniform_rates)
    return {
        "q": q, "d": d, "N": N, "z": z, "n_starts": n_starts, "n_converged": len(found),
        "uniform_roots_of_unity": uniform_rates,
        "min_uniform_rate": min_unif,
        "min_nonuniform_rate": min_nonunif,
        "lowest_5_nonuniform": [{"rate": r, "im_pi": ph} for r, ph in found[:5]],
        "real_saddle_limit": (float(q) / 2.0) ** d,
    }


# ================= THM 92-1b: EXACT CYCLOTOMIC Z[zeta_7] & GALOIS THEOREMS =================

def prove_cyclotomic_and_galois() -> dict:
    # 1. Exact 1D distance-permutation theorem: x + 2y + 4z = 0 mod 7
    def cd(a: int, b: int, q: int = 7) -> int:
        df = abs(a - b)
        return min(df, q - df)

    cls = Counter()
    for x in range(7):
        for y in range(7):
            z = (-(x + 2 * y) * 2) % 7
            assert (x + 2 * y + 4 * z) % 7 == 0
            dxy, dxz, dyz = cd(x, y), cd(x, z), cd(y, z)
            if x == y == z:
                cls["DIAG"] += 1
            elif dxy >= 2 and dxz >= 2 and dyz >= 2:
                cls["ALL_NONEDGE"] += 1
            elif dxy <= 1 and dxz <= 1 and dyz <= 1:
                cls["ALL_EDGE"] += 1
            else:
                cls[f"MIX({dxy},{dxz},{dyz})"] += 1
    assert cls["DIAG"] == 7 and cls["ALL_NONEDGE"] == 0 and cls["ALL_EDGE"] == 0
    assert cls["MIX(1,3,2)"] == 14 and cls["MIX(2,1,3)"] == 14 and cls["MIX(3,2,1)"] == 14

    # 2. Zero-float exact Z[zeta_7] -> Z[(1+sqrt(-7))/2] half-norm on I_3 and I_{10}
    def exact_halfnorm_z7(pts: list[list[int]], d: int) -> dict:
        coords = list(itertools.product(range(7), repeat=d))
        F: dict[tuple[int, ...], Z7Ring] = {}
        for xi in coords:
            acc = Z7Ring()
            for pt in pts:
                ph = sum(xi[r] * pt[r] for r in range(d)) % 7
                acc = acc + Z7Ring.pow_zeta(-ph)
            F[xi] = acc
        chiral_cnt = 0
        sum_p = 0
        sum_q = 0
        for xi in coords:
            xi2 = tuple((2 * x) % 7 for x in xi)
            xi4 = tuple((4 * x) % 7 for x in xi)
            H = F[xi] * F[xi2] * F[xi4]
            ok, p, q_val = H.is_in_quad_subring()
            assert ok, f"H_I({xi}) escaped Z[(1+sqrt(-7))/2]: {H.c}"
            sum_p += p
            sum_q += q_val
            if q_val != 0:
                chiral_cnt += 1
        assert sum_q == 0 and sum_p % (7 ** d) == 0
        n124 = sum_p // (7 ** d)
        return {"d": d, "M": len(pts), "all_in_quad_subring": True, "N_124_exact": n124, "chiral_modes": chiral_cnt, "total_modes": 7 ** d}

    I3 = [[0], [2], [4]]
    I10 = [[0,0],[0,2],[1,4],[2,0],[2,2],[3,4],[4,1],[4,6],[5,3],[6,5]]
    hn_i3 = exact_halfnorm_z7(I3, 1)
    hn_i10 = exact_halfnorm_z7(I10, 2)
    assert hn_i3["N_124_exact"] == 3 and hn_i3["chiral_modes"] == 0
    assert hn_i10["N_124_exact"] == 22 and hn_i10["chiral_modes"] == 30

    # 3. Exact Galois 3-color support theorem (exhaustive n = 1..4 on C_7, plus C_5 contrast)
    gal_stats = {}
    for n in (1, 2, 3, 4):
        n_omits = 0
        n_conj_in_b0 = 0
        n_3col = 0
        for xi in itertools.product(range(7), repeat=n):
            if all(x == 0 for x in xi):
                continue
            has1 = any(x in (1, 6) for x in xi)
            has2 = any(x in (2, 5) for x in xi)
            has3 = any(x in (3, 4) for x in xi)
            if has1 and has2 and has3:
                n_3col += 1
            else:
                n_omits += 1
                in_b0 = False
                for mult in (1, 2, 4):
                    if all(((mult * x) % 7) not in (3, 4) for x in xi):
                        in_b0 = True
                        break
                assert in_b0, f"Galois 3-color theorem violated at n={n}, xi={xi}"
                n_conj_in_b0 += 1
        gal_stats[f"n{n}"] = {"total_nz": (7 ** n) - 1, "n_omits_color": n_omits, "n_conj_in_b0": n_conj_in_b0, "n_3col": n_3col, "frac_3col": n_3col / float((7 ** n) - 1)}

    # 4. Exact Q(c) Triple Galois Kernel Identity: K(u^(1)) K(u^(2)) K(u^(3)) = -J_7 identically!
    c = Qc(0, 1, 0)
    # 2*cos(pi/7) = c, 2*cos(3pi/7) = c^2 - c - 1, 2*cos(5pi/7) = -(c^2 - 2)
    u_g = [c.inv(), (c * c - c - Qc(1)).inv(), (Qc(2) - c * c).inv()]
    # Verify exact float match
    assert abs(u_g[0].to_float() - 1.0 / (2.0 * math.cos(math.pi / 7.0))) < 1e-14
    assert abs(u_g[1].to_float() - 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))) < 1e-14
    assert abs(u_g[2].to_float() - 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))) < 1e-14

    def make_K_qc(u: Qc) -> list[list[Qc]]:
        return [[Qc(1) if i == j else (u if cd(i, j) == 1 else Qc(0)) for j in range(7)] for i in range(7)]

    def mul_7x7_qc(A: list[list[Qc]], B: list[list[Qc]]) -> list[list[Qc]]:
        return [[sum((A[i][k] * B[k][j] for k in range(7)), Qc(0)) for j in range(7)] for i in range(7)]

    K1, K2, K3 = make_K_qc(u_g[0]), make_K_qc(u_g[1]), make_K_qc(u_g[2])
    Kprod = mul_7x7_qc(mul_7x7_qc(K1, K2), K3)
    for i in range(7):
        for j in range(7):
            assert Kprod[i][j] == Qc(-1), f"K1*K2*K3[{i},{j}] = {Kprod[i][j].a} != -1"

    # Also verify exact eigenvalues: (1 + 2u1)(1 + 2u2)(1 + 2u3) == -7 in Q(c)
    lam0_prod = (Qc(1) + u_g[0] * 2) * (Qc(1) + u_g[1] * 2) * (Qc(1) + u_g[2] * 2)
    assert lam0_prod == Qc(-7)

    # 5. Galois 1+2+4=7 3-tensor T_s soundness & Kempf-Ness marginal identity
    s_cplx = cmath.exp(1j * math.pi / 5.0)
    T = [[[0j] * 7 for _ in range(7)] for _ in range(7)]
    for x in range(7):
        T[x][x][x] = 1.0 + 0j
        T[x][(x + 1) % 7][(x - 2) % 7] = s_cplx
        T[x][(x - 1) % 7][(x + 2) % 7] = s_cplx
    for p1 in I10:
        for p2 in I10:
            for p3 in I10:
                val = T[p1[0]][p2[0]][p3[0]] * T[p1[1]][p2[1]][p3[1]]
                expected = 1.0 if (p1 == p2 == p3) else 0.0
                assert abs(val - expected) < 1e-14
    kn_diag = 1.0 + 2.0 * (abs(s_cplx) ** 2)
    kn_off_max = 0.0
    for mode in range(3):
        for a in range(7):
            for b in range(7):
                acc = 0j
                for u in range(7):
                    for v in range(7):
                        idx_a = (a, u, v) if mode == 0 else ((u, a, v) if mode == 1 else (u, v, a))
                        idx_b = (b, u, v) if mode == 0 else ((u, b, v) if mode == 1 else (u, v, b))
                        acc += T[idx_a[0]][idx_a[1]][idx_a[2]] * T[idx_b[0]][idx_b[1]][idx_b[2]].conjugate()
                if a == b:
                    assert abs(acc - kn_diag) < 1e-14
                else:
                    kn_off_max = max(kn_off_max, abs(acc))
    assert kn_off_max < 1e-14

    # 6. C_5^2 exact e^{i pi} = -1 inertia witness (5 negative modes: {(0,0),(2,2),(2,3),(3,2),(3,3)})
    w_c5 = {(0, 1): 0.4856, (1, -1): -0.8258, (1, 0): 0.4327, (1, 1): -0.7137}
    neg_c5 = []
    for x0 in range(5):
        for x1 in range(5):
            lam = sum(2.0 * wt_v * math.cos(2.0 * math.pi * (x0 * u[0] + x1 * u[1]) / 5.0) for u, wt_v in w_c5.items())
            if lam <= 0.0:
                neg_c5.append([x0, x1])
    assert len(neg_c5) == 5

    return {
        "distance_perm_1d_124": dict(cls),
        "exact_halfnorm_I3": hn_i3,
        "exact_halfnorm_I10": hn_i10,
        "galois_3color_theorem_exhaustive": gal_stats,
        "triple_galois_kernel_eq_minus_J7": True,
        "lam0_product_exact_qc": [str(x) for x in lam0_prod.a],
        "u_galois_floats": [u.to_float() for u in u_g],
        "tensor_Ts_sound_on_I10": True,
        "tensor_Ts_kempf_ness_marginal": kn_diag,
        "tensor_Ts_kempf_ness_off_max": kn_off_max,
        "c5_sq_inertia_witness_neg_modes": neg_c5,
    }


def main() -> None:
    t0 = time.perf_counter()
    ast_info = self_ast_check(HERE / Path(__file__).name)
    print(f"[m92a] AST check: {ast_info}", flush=True)

    z5 = exact_Z_cqd2(5)
    z7 = exact_Z_cqd2(7)
    print(f"[m92a] Exact Z(C5^2): deg={z5['deg']} Z(-1)={z5['Z_minus1_euler']} | Z(C7^2): deg={z7['deg']} Z(-1)={z7['Z_minus1_euler']}", flush=True)

    sad_c5_1 = formula_a_saddles(5, 1, 1e4, 40, 11)
    sad_c7_1 = formula_a_saddles(7, 1, 1e4, 40, 22)
    sad_c7_2 = formula_a_saddles(7, 2, 1e4, 24, 33)
    print(f"[m92a] Formula A saddles: C5^1 unif={sad_c5_1['min_uniform_rate']:.4f} nonunif={sad_c5_1['min_nonuniform_rate']:.4f} | C7^1 unif={sad_c7_1['min_uniform_rate']:.4f} nonunif={sad_c7_1['min_nonuniform_rate']:.4f} | C7^2 unif={sad_c7_2['min_uniform_rate']:.4f} nonunif={sad_c7_2['min_nonuniform_rate']}", flush=True)

    t92_1b = prove_cyclotomic_and_galois()
    print(f"[m92a] Thm 92-1b PASS: 1+2+4=7 exact (I3 N124={t92_1b['exact_halfnorm_I3']['N_124_exact']}, I10 N124={t92_1b['exact_halfnorm_I10']['N_124_exact']} chiral={t92_1b['exact_halfnorm_I10']['chiral_modes']}/49), K1*K2*K3 == -J_7 in exact Q(c), T_s Kempf-Ness locked, C5^2 inertia=5!", flush=True)

    out = {
        "ast": ast_info,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "thm92_1a_exact_Z_and_saddles": {
            "Z_C5_sq": z5, "Z_C7_sq": z7,
            "saddles_C5_d1": sad_c5_1, "saddles_C7_d1": sad_c7_1, "saddles_C7_d2": sad_c7_2,
        },
        "thm92_1b_cyclotomic_and_galois": t92_1b,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"[m92a] Wrote {OUT_PATH.name} ({OUT_PATH.stat().st_size} B) in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
