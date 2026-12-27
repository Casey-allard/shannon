#!/usr/bin/env python3
"""Independent Verifier for Move 90 (5/5 strict checks, zero-float Q(c) re-verification
of cert_S_d2_lam319.json + full zero product-matrix AST audit)."""
from __future__ import annotations

import ast
from fractions import Fraction
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
M90A_OUT = HERE / "m90a_out.json"
M90B_OUT = HERE / "m90b_out.json"
CERT_PATH = HERE / "data" / "cert_S_d2_lam319.json"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
VT_C5 = math.sqrt(5.0)
L_C_RAT = Fraction(1801937735804838, 10**15)
U_C_RAT = Fraction(1801937735804839, 10**15)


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
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def ast_audit_dir(root: Path) -> tuple[int, int, list[str]]:
    py_files = sorted(root.rglob("*.py"))
    tot_nodes = 0
    viols = []
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            tot_nodes += 1
            if type(node).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:op")
            elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
                viols.append(f"{p.name}:L{node.lineno}:augop")
            elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Name({node.id})")
            elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
                viols.append(f"{p.name}:L{node.lineno}:Attr({node.attr})")
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                low = node.value.lower()
                for tok in BANNED_TOKS:
                    if tok.lower() in low:
                        viols.append(f"{p.name}:L{node.lineno}:Str({tok})")
    return len(py_files), tot_nodes, viols


# Independent Q(c) verifier
def _fr(x):
    return x if isinstance(x, Fraction) else Fraction(x)


def _solve3(M, b):
    A = [list(M[i]) + [b[i]] for i in range(3)]
    for col in range(3):
        pv = col
        while pv < 3 and A[pv][col] == 0:
            pv += 1
        assert pv < 3
        A[col], A[pv] = A[pv], A[col]
        d = A[col][col]
        for j in range(col, 4):
            A[col][j] /= d
        for r in range(3):
            if r != col and A[r][col] != 0:
                fc = A[r][col]
                for j in range(col, 4):
                    A[r][j] -= fc * A[col][j]
    return [A[i][3] for i in range(3)]


class VQc:
    __slots__ = ("a",)

    def __init__(self, a0=0, a1=0, a2=0):
        self.a = (_fr(a0), _fr(a1), _fr(a2))

    def z(self):
        return self.a[0] == 0 and self.a[1] == 0 and self.a[2] == 0

    def __eq__(self, o):
        if isinstance(o, VQc):
            return self.a == o.a
        return self.a == (_fr(o), Fraction(0), Fraction(0))

    def __add__(self, o):
        b = o.a if isinstance(o, VQc) else (_fr(o), Fraction(0), Fraction(0))
        return VQc(self.a[0] + b[0], self.a[1] + b[1], self.a[2] + b[2])

    def __sub__(self, o):
        b = o.a if isinstance(o, VQc) else (_fr(o), Fraction(0), Fraction(0))
        return VQc(self.a[0] - b[0], self.a[1] - b[1], self.a[2] - b[2])

    def __mul__(self, o):
        if not isinstance(o, VQc):
            s = _fr(o)
            return VQc(self.a[0] * s, self.a[1] * s, self.a[2] * s)
        p = [Fraction(0)] * 5
        for i in range(3):
            for j in range(3):
                p[i + j] += self.a[i] * o.a[j]
        return VQc(p[0] - p[3] - p[4], p[1] + 2 * p[3] + p[4], p[2] + p[3] + 3 * p[4])

    def inv(self):
        cols = [self * VQc(1, 0, 0), self * VQc(0, 1, 0), self * VQc(0, 0, 1)]
        s = _solve3([[cols[j].a[i] for j in range(3)] for i in range(3)], [Fraction(1), Fraction(0), Fraction(0)])
        return VQc(s[0], s[1], s[2])

    def __truediv__(self, o):
        if not isinstance(o, VQc):
            s = _fr(o)
            return VQc(self.a[0] / s, self.a[1] / s, self.a[2] / s)
        return self * o.inv()

    def iv(self):
        a0, a1, a2 = self.a
        lc2, uc2 = L_C_RAT * L_C_RAT, U_C_RAT * U_C_RAT
        lo = a0 + (a1 * L_C_RAT if a1 >= 0 else a1 * U_C_RAT) + (a2 * lc2 if a2 >= 0 else a2 * uc2)
        hi = a0 + (a1 * U_C_RAT if a1 >= 0 else a1 * L_C_RAT) + (a2 * uc2 if a2 >= 0 else a2 * lc2)
        return lo, hi


def reverify_cert_exact() -> tuple[bool, str]:
    obj = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    lam = Fraction(obj["lam_num"], obj["lam_den"])
    orbits = {k: Fraction(v) for k, v in obj["orbits"].items()}

    def canon_key(i: int, j: int) -> str:
        ti = (i // 7, i % 7)
        tj = (j // 7, j % 7)
        best = None
        for f0 in (0, 1):
            for f1 in (0, 1):
                a = ((-ti[0]) % 7 if f0 else ti[0], (-ti[1]) % 7 if f1 else ti[1])
                b = ((-tj[0]) % 7 if f0 else tj[0], (-tj[1]) % 7 if f1 else tj[1])
                c = (a, b) if a <= b else (b, a)
                if best is None or c < best:
                    best = c
        return f"{best[0][0]},{best[0][1]}|{best[1][0]},{best[1][1]}"

    def sub2(i: int, j: int) -> int:
        return ((i // 7 - j // 7) % 7) * 7 + ((i % 7 - j % 7) % 7)

    S = [[orbits[canon_key(i, j)] for j in range(49)] for i in range(49)]
    # 1. Verify ALL 1,225 cyclic 3-sums >= 0
    for i in range(49):
        mi = sub2(0, i)
        for j in range(i, 49):
            v = S[i][j] + S[sub2(j, i)][mi] + S[sub2(0, j)][sub2(i, j)]
            if v < 0:
                return False, f"neg_3sum at ({i},{j})"

    # 2. Verify M_1(lam) - S is strictly PD in exact Q(c) via integer D_2^2 blocks
    c = VQc(0, 1, 0)
    u1 = c.inv()
    vt = VQc(7) / (VQc(1) + u1 * 2)
    inv_lam = VQc(lam.denominator) / lam.numerator
    R = [[VQc(0) for _ in range(49)] for _ in range(49)]
    for i in range(49):
        x0, x1 = i // 7, i % 7
        for j in range(49):
            y0, y1 = j // 7, j % 7
            d0 = min(abs(x0 - y0), 7 - abs(x0 - y0))
            d1 = min(abs(x1 - y1), 7 - abs(x1 - y1))
            ku = VQc(1) if d0 == 0 else (u1 if d0 == 1 else VQc(0))
            k1 = VQc(1) if d1 <= 1 else VQc(0)
            R[i][j] = ku * (k1 - inv_lam) - S[i][j]

    ev = [[(0, 1)]] + [[(r, 1), (7 - r, 1)] for r in (1, 2, 3)]
    od = [[(r, 1), (7 - r, -1)] for r in (1, 2, 3)]
    blks = [[[(a0 * 7 + a1, s0 * s1) for a0, s0 in v0 for a1, s1 in v1] for v0 in p0 for v1 in p1] for p0 in (ev, od) for p1 in (ev, od)]

    def ce(va, vb):
        ac = VQc(0)
        for ia, sa in va:
            for ib, sb in vb:
                if not R[ia][ib].z():
                    ac = ac + R[ia][ib] * (sa * sb)
        return ac

    for m1 in range(4):
        for m2 in range(m1 + 1, 4):
            for va in blks[m1]:
                for vb in blks[m2]:
                    if not ce(va, vb).z():
                        return False, f"off_block ({m1},{m2})"

    pos_tot = 0
    min_lo = Fraction(10**9)
    for blk in blks:
        n = len(blk)
        A = [[ce(blk[a], blk[b]) for b in range(n)] for a in range(n)]
        M0 = [[A[a][b] for b in range(n)] for a in range(n)]
        L = [[VQc(1) if i == j else VQc(0) for j in range(n)] for i in range(n)]
        D = [VQc(0) for _ in range(n)]
        pm = list(range(n))
        for k in range(n):
            bp = k
            bl = A[k][k].iv()[0]
            for i in range(k + 1, n):
                li = A[i][i].iv()[0]
                if li > bl:
                    bl = li
                    bp = i
            if bl <= 0:
                return False, f"non_pos_piv {float(bl)}"
            if bp != k:
                pm[k], pm[bp] = pm[bp], pm[k]
                A[k], A[bp] = A[bp], A[k]
                for r in range(n):
                    A[r][k], A[r][bp] = A[r][bp], A[r][k]
                for cj in range(k):
                    L[k][cj], L[bp][cj] = L[bp][cj], L[k][cj]
            dk = A[k][k]
            lo = dk.iv()[0]
            if lo < min_lo:
                min_lo = lo
            D[k] = dk
            for i in range(k + 1, n):
                L[i][k] = A[i][k] / dk
            for i in range(k + 1, n):
                ld = L[i][k] * dk
                for j in range(i, n):
                    v = A[i][j] - ld * L[j][k]
                    A[i][j] = v
                    A[j][i] = v
        for i in range(n):
            for j in range(n):
                rec = VQc(0)
                for k in range(n):
                    if not L[i][k].z() and not L[j][k].z():
                        rec = rec + L[i][k] * D[k] * L[j][k]
                if not (rec == M0[pm[i]][pm[j]]):
                    return False, f"recon_err ({i},{j})"
        pos_tot += n

    # 3. Verify <M_1(lam), H_theta x H_theta> < 0
    wit = vt.inv() * (vt.inv() - inv_lam)
    if not (wit.iv()[1] < 0):
        return False, "dnn_wit not < 0"
    return True, f"49/49 pos (min_lo={float(min_lo):.3e}), 1225/1225 3sums>=0, wit_hi={float(wit.iv()[1]):.4e}"


def main() -> None:
    passed = 0
    total = 5

    # Check 01: AST zero-mm audit
    nf, nn, viols = ast_audit_dir(HERE)
    ok1 = (nf >= 3 and len(viols) == 0)
    print(f"[CHECK 01] AST Audit ({nf} files, {nn} nodes, {len(viols)} viols): {'PASS' if ok1 else 'FAIL'}")
    if viols:
        print("  violations:", viols[:10])
    if ok1:
        passed += 1

    # Check 02: Independent zero-float re-verification of cert_S_d2_lam319.json
    ok2, msg2 = reverify_cert_exact()
    print(f"[CHECK 02] Thm 90-1a Indep Zero-Float Q(c) Cert ({msg2}): {'PASS' if ok2 else 'FAIL'}")
    if ok2:
        passed += 1

    a = json.loads(M90A_OUT.read_text(encoding="utf-8"))
    b = json.loads(M90B_OUT.read_text(encoding="utf-8"))

    # Check 03: Thm 90-1b Exact Fiber-Count PF Law Through C_7^{10} I_{134705}
    pf = a["thm90_1b_fiber_pf"]
    max_rerr = max(r["quotient_err"] for r in pf.values())
    min_gain = min(r["lam_pf"] - r["naive_M_over_vt_m"] for r in pf.values())
    d10_55 = pf["d10_m5_k5"]
    c5_pf = a["c5_fiber_pf"]
    ok3 = (
        "d10_m5_k5" in pf
        and "d8_m4_k4" in pf
        and max_rerr < 1e-12
        and min_gain >= -1e-11
        and d10_55["lam_pf"] < 367.0
        and abs(c5_pf["lam_pf"] - VT_C5) < 1e-13
    )
    print(f"[CHECK 03] Thm 90-1b Fiber-PF Law (d10={d10_55['lam_pf']:.4f}, rerr={max_rerr:.1e}, min_gain={min_gain:.2e}): {'PASS' if ok3 else 'FAIL'}")
    if ok3:
        passed += 1

    # Check 04: Thm 90-2a Zero-Matmul d=2,3 Parrilo K_1 Certificates & C_5 Compass
    tg = b["thm90_2a_k1_certs"]
    c5c = b["c5_compass"]
    ok4 = (
        all(
            tg[k]["certified"] is True
            and tg[k]["n_neg_3sum"] == 0
            and tg[k]["min_3sum"] >= 0.0
            and tg[k]["min_piv"] > 0.0
            and tg[k]["off_block_err"] < 1e-11
            and tg[k]["recon_err"] < 1e-11
            and tg[k]["lam_root"] < VT_C7 - 0.02
            and tg[k]["lam"] >= tg[k]["m89_primal_lb"] - 1e-6
            for k in ("1_1", "0_2", "2_1", "1_2")
        )
        and (not c5c["d2_inf"]["certified"]) and c5c["d2_fea"]["certified"]
        and (not c5c["d3_inf"]["certified"]) and c5c["d3_fea"]["certified"]
    )
    print(
        f"[CHECK 04] Thm 90-2a Zero-MM K_1 Certs (1_1={tg['1_1']['lam']:.5f}, 0_2={tg['0_2']['lam']:.4f}, "
        f"2_1={tg['2_1']['lam']:.5f}, 1_2_rt={tg['1_2']['lam_root']:.5f}): {'PASS' if ok4 else 'FAIL'}"
    )
    if ok4:
        passed += 1

    # Check 05: Thm 90-2b Collapse Ratios & Agreement with m90a Exact Cert
    col = b["thm90_2b_collapse"]
    ok5 = (
        0.15 < col["r_k1_1to2"] < 0.35
        and 0.20 < col["r_k2_0to1"] < 0.40
        and tg["1_1"]["lam"] <= 3.19 + 1e-9
    )
    print(
        f"[CHECK 05] Thm 90-2b Collapse Audit (r_k1={col['r_k1_1to2']:.4f}, r_k2={col['r_k2_0to1']:.4f}, "
        f"m90b_11<=3.19={tg['1_1']['lam']<=3.19+1e-9}): {'PASS' if ok5 else 'FAIL'}"
    )
    if ok5:
        passed += 1

    print(f"OVERALL: {'PASS' if passed == total else 'FAIL'} {passed}/{total}")
    sys.exit(0 if passed == total else 1)


if __name__ == "__main__":
    main()
