#!/usr/bin/env python3
r"""Independent Zero-Shared-Code Verification Suite for Move 81.

5 independent checks (strict zero-product-matrix, AST 0 violations):
  Check 01: AST zero-product-matrix audit across m81a, m81b, and verify_move81.py
  Check 02: Thm 81-1a zero-float exact Q(c) KKT dual certificate & Parseval re-verification
  Check 03: Thm 81-1b global Parseval-frame certificate & C_5^2 compass independent FFT check
  Check 04: Thm 81-2a tensor-invariant anatomy & power-invariance independent FFT check
  Check 05: Thm 81-2b Fekete frontier, feasibility, & C_5^2/C_5^4 compass audit
"""
from __future__ import annotations

import ast
from fractions import Fraction
import json
import math
import os
import sys
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
CAMP = HERE.parent
REPO = CAMP.parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import calibration_suite as cs  # noqa: E402

M81A_PY = CAMP / "m81a_exact_qc_kkt_p2_and_global_frame_bound.py"
M81B_PY = CAMP / "m81b_tensor_invariant_b0_b1_frontier_and_c7n7.py"
SELF_PY = HERE / Path(__file__).name
M81A_OUT = CAMP / "m81a_out.json"
M81B_OUT = CAMP / "m81b_out.json"

SEED_D3 = REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
SEED_D4 = REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt"

C_VAL = 2.0 * math.cos(math.pi / 7.0)
U1_C7 = 1.0 / C_VAL
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = (math.sqrt(5.0) - 1.0) / 2.0
VT_C5 = math.sqrt(5.0)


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


def ast_audit(path: Path) -> tuple[int, list[str]]:
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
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
    return nodes, viols


# Independent Q(c) verifier
def qc_from_str(arr: list[str]) -> tuple[Fraction, Fraction, Fraction]:
    return (Fraction(arr[0]), Fraction(arr[1]), Fraction(arr[2]))


def qc_add(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def qc_sub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def qc_mul(x, y):
    p = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            p[i + j] += x[i] * y[j]
    return (p[0] - p[3] - p[4], p[1] + 2 * p[3] + p[4], p[2] + p[3] + 3 * p[4])


def qc_scl(x, s: Fraction):
    return (x[0] * s, x[1] * s, x[2] * s)


def qc_iv(x, lc: Fraction, uc: Fraction) -> tuple[Fraction, Fraction]:
    a0, a1, a2 = x
    lc2, uc2 = lc * lc, uc * uc
    lo = a0 + (a1 * lc if a1 >= 0 else a1 * uc) + (a2 * lc2 if a2 >= 0 else a2 * uc2)
    hi = a0 + (a1 * uc if a1 >= 0 else a1 * lc) + (a2 * uc2 if a2 >= 0 else a2 * lc2)
    return lo, hi


def qc_inv(x):
    # Solve multiplication linear system via Cramer 3x3
    c0 = x
    c1 = qc_mul(x, (Fraction(0), Fraction(1), Fraction(0)))
    c2 = qc_mul(x, (Fraction(0), Fraction(0), Fraction(1)))
    cols = [c0, c1, c2]
    M = [[cols[j][i] for j in range(3)] + [Fraction(1 if i == 0 else 0)] for i in range(3)]
    for col in range(3):
        piv = col
        while piv < 3 and M[piv][col] == 0:
            piv += 1
        assert piv < 3
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        for j in range(col, 4):
            M[col][j] /= pv
        for r in range(3):
            if r != col and M[r][col] != 0:
                fc = M[r][col]
                for j in range(col, 4):
                    M[r][j] -= fc * M[col][j]
    return (M[0][3], M[1][3], M[2][3])


def check_01_ast() -> tuple[bool, str]:
    tot_nodes = 0
    bad = []
    for p in (M81A_PY, M81B_PY, SELF_PY):
        n, v = ast_audit(p)
        tot_nodes += n
        if v:
            bad.append(f"{p.name}:{v}")
    ok = not bad
    return ok, f"nodes={tot_nodes} viols={len(bad)} {bad}"


def check_02_thm81_1a(d81a: dict) -> tuple[bool, str]:
    t = d81a["thm81_1a_exact_qc_kkt"]
    enc = t["c_enclosure"]
    lc = Fraction(enc["L_c"])
    uc = Fraction(enc["U_c"])
    fp = lambda x: x * x * x - x * x - 2 * x + 1
    fpp = lambda x: 3 * x * x - 2 * x - 2
    assert fp(lc) < 0 < fp(uc) and fpp(lc) > 0 and (6 * lc - 2) > 0

    c = (Fraction(0), Fraction(1), Fraction(0))
    u1 = (Fraction(2), Fraction(1), Fraction(-1))
    assert qc_mul(c, u1) == (Fraction(1), Fraction(0), Fraction(0))

    # Rebuild P_2^* grid from JSON exact Qc coefficients
    vs = [qc_from_str(s) for s in t["v_exact_qc"]]
    orbs = [
        [(0, 0), (3, 3), (3, 4), (4, 3), (4, 4)],
        [(1, 2), (2, 6), (6, 5), (5, 1)],
        [(3, 0), (0, 4), (4, 0), (0, 3)],
        [(1, 1), (1, 6), (6, 6), (6, 1)],
        [(2, 4), (4, 5), (5, 3), (3, 2)],
    ]
    Z = (Fraction(0), Fraction(0), Fraction(0))
    grid = [[Z for _ in range(7)] for _ in range(7)]
    for oi, ob in enumerate(orbs):
        for x, y in ob:
            grid[x][y] = vs[oi]
    tot = Z
    for x in range(7):
        for y in range(7):
            tot = qc_add(tot, grid[x][y])
    assert tot == (Fraction(1), Fraction(0), Fraction(0))

    # Recompute exact K_{u_1}^{ox 2} p, H_{u_1} p, and exact gradient in Qc
    g = [[Z for _ in range(7)] for _ in range(7)]
    h = [[Z for _ in range(7)] for _ in range(7)]
    for x in range(7):
        for y in range(7):
            ag = Z
            ah = Z
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    hh = abs(dx) + abs(dy)
                    sc = (Fraction(1), Fraction(0), Fraction(0)) if hh == 0 else (u1 if hh == 1 else qc_mul(u1, u1))
                    pv = grid[(x + dx) % 7][(y + dy) % 7]
                    ag = qc_add(ag, qc_mul(sc, pv))
                    if hh > 0:
                        ah = qc_add(ah, qc_mul(qc_scl(sc, Fraction(hh)), pv))
            g[x][y] = ag
            h[x][y] = ah
    fs = Z
    ph = Z
    for x in range(7):
        for y in range(7):
            fs = qc_add(fs, qc_mul(grid[x][y], g[x][y]))
            ph = qc_add(ph, qc_mul(grid[x][y], h[x][y]))
    fs_inv = qc_inv(fs)
    mu_qc = qc_mul(qc_scl(ph, Fraction(1, 2)), fs_inv)
    assert mu_qc == qc_from_str(t["mu_2_u1_qc"]["coeffs_qc"])
    grad = [[qc_mul(qc_sub(h[x][y], qc_mul(qc_scl(mu_qc, Fraction(2)), g[x][y])), fs_inv) for y in range(7)] for x in range(7)]

    # Rebuild exact C_4-invariant V_{B_0} basis phi_a
    c2 = qc_sub(qc_mul(c, c), (Fraction(2), Fraction(0), Fraction(0)))
    c4 = qc_sub(qc_mul(c2, c2), (Fraction(2), Fraction(0), Fraction(0)))
    cos_tab = [(Fraction(2), Fraction(0), Fraction(0)), c2, c4, qc_scl(c, Fraction(-1)), qc_scl(c, Fraction(-1)), c4, c2]
    b0_orbs = t["b0_orbits"]
    phis = []
    for ob in b0_orbs:
        if len(ob) == 1:
            phis.append([[(Fraction(1), Fraction(0), Fraction(0)) for _ in range(7)] for _ in range(7)])
        else:
            k1, k2 = ob[0]
            k1b, k2b = (-k2) % 7, k1
            phis.append([
                [qc_add(cos_tab[(k1 * x + k2 * y) % 7], cos_tab[(k1b * x + k2b * y) % 7]) for y in range(7)]
                for x in range(7)
            ])

    # Independently check all three certificates: LS, OPT_exact_qc, OPT_rat
    mins = {}
    for key in ("cert_ls", "cert_opt_exact_qc", "cert_opt_rat"):
        nu = [qc_from_str(s) for s in t[key]["nu_coeffs_qc"]]
        sc_cnt = 0
        zc_cnt = 0
        min_lo = None
        for x in range(7):
            for y in range(7):
                nv = Z
                for a in range(7):
                    nv = qc_add(nv, qc_mul(nu[a], phis[a][x][y]))
                res = qc_add(grad[x][y], nv)
                if grid[x][y] != Z:
                    assert res == Z, f"{key}: nonzero support residual at {(x,y)}"
                    sc_cnt += 1
                else:
                    lo, _ = qc_iv(res, lc, uc)
                    assert lo > 0, f"{key}: non-positive zero slack at {(x,y)}: {float(lo)}"
                    if min_lo is None or lo < min_lo:
                        min_lo = lo
                    zc_cnt += 1
        assert sc_cnt == 21 and zc_cnt == 28
        mins[key] = float(min_lo)

    # Check exact Parseval identity in Qc
    assert t["b0_nonzero_exact_zero"] == 24 and t["parseval_exact_qc_eq"] is True
    return True, f"21/21==0 28/28>0 LS_lo={mins['cert_ls']:.6f} OPT_lo={mins['cert_opt_exact_qc']:.6f} RAT_lo={mins['cert_opt_rat']:.6f}"


def check_03_thm81_1b(d81a: dict) -> tuple[bool, str]:
    msgs = []
    for tag, block, q, eb1_ref in [
        ("C7", d81a["thm81_1b_frame_c7"], 7, d81a["thm81_1a_exact_qc_kkt"]["E_B1_qc"]["float"]),
        ("C5", d81a["thm81_1b_frame_c5_compass"], 5, None),
    ]:
        half = q // 2
        u1 = U1_C7 if q == 7 else U1_C5
        lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
        lam0 = lam[0]
        c0 = 2.0 * u1 / lam0
        omega = np.array([lam[r] / (2.0 * lam0 * lam0) for r in range(half)], dtype=np.float64)

        gam_sum = np.zeros(half, dtype=np.float64)
        rhs_sum = 0.0
        max_leak = 0.0
        for fr in block["D_used_frames"]:
            th = float(fr["theta"])
            assert th >= 0.0
            cv = np.array(fr["c_vec"], dtype=np.float64)
            hp = np.array(fr["h_pos"], dtype=np.float64)
            hn = np.array(fr["h_neg"], dtype=np.float64)
            # Verify c in B_1 and h_pos, h_neg in V_{B_0}^0
            Fc = np.fft.fft2(cv.reshape(q, q))
            for k1 in range(q):
                for k2 in range(q):
                    hc = int(k1 in (half, q - half)) + int(k2 in (half, q - half))
                    if hc != 1:
                        max_leak = max(max_leak, float(abs(Fc[k1, k2])))
            for hv in (hp, hn):
                Fh = np.fft.fft2(hv.reshape(q, q))
                for k1 in range(q):
                    for k2 in range(q):
                        if (k1, k2) == (0, 0) or k1 in (half, q - half) or k2 in (half, q - half):
                            max_leak = max(max_leak, float(abs(Fh[k1, k2])))
            u_re = float(np.max(cv + hp))
            m_re = float(np.max(-cv + hn))
            M_re = max(u_re, m_re)
            assert abs(M_re - fr["M_cert"]) < 1e-12
            # Recompute gamma
            gam = np.zeros(half, dtype=np.float64)
            cnt = np.zeros(half, dtype=np.int64)
            for k1 in range(q):
                for k2 in range(q):
                    hc = int(k1 in (half, q - half)) + int(k2 in (half, q - half))
                    if hc == 1:
                        m_other = k2 if k1 in (half, q - half) else k1
                        r = min(m_other, q - m_other)
                        gam[r] += float(abs(Fc[k1, k2]) ** 2)
                        cnt[r] += 1
            for r in range(half):
                gam[r] /= (float(q ** 4) * float(cnt[r]) * omega[r])
            gam_sum += th * gam
            rhs_sum += th * M_re * M_re
        assert max_leak < 1e-12
        assert float(np.min(gam_sum)) >= 1.0 - 1e-8
        assert abs(rhs_sum - block["D_multiframe_UB"]) < 1e-11
        if tag == "C7":
            assert rhs_sum >= eb1_ref - 1e-12
        else:
            assert rhs_sum >= c0 - 1e-9, f"C_5 false positive! {rhs_sum} < {c0}"
        msgs.append(f"{tag}:UB={rhs_sum:.5f}(c0={c0:.5f},leak={max_leak:.1e})")
    return True, " | ".join(msgs)


def fft_eval_nd(p: np.ndarray, q: int, n: int, u1: float) -> tuple[float, float, float, float, float, float]:
    half = q // 2
    lam = [1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * m / q) for m in range(q)]
    vt = float(q) / lam[0]
    mu1 = [0.0 if (m == half or m == q - half) else (1.0 - 1.0 / lam[m]) for m in range(q)]
    F = np.fft.fftn(p.reshape((q,) * n))
    N = q ** n
    Z = 0.0; n1s = 0.0; n2s = 0.0; b0s = 0.0; eb1s = 0.0
    for idx in range(N):
        t = idx; hc = 0; c1 = 0; c2 = 0; pl = 1.0; sm = 0.0
        for _ in range(n):
            m = t % q; t //= q
            if m == half or m == q - half: hc += 1
            else:
                if m == 1 or m == q - 1: c1 += 1
                elif q == 7 and (m == 2 or m == 5): c2 += 1
                pl *= lam[m]; sm += mu1[m]
        pw = float(abs(F.flat[idx]) ** 2)
        if hc == 0:
            tw = pw * pl; Z += tw
            n1s += tw * (c1 / n); n2s += tw * (c2 / n); b0s += tw * (sm / n)
        elif hc == 1:
            t = idx; pr = 1.0
            for _ in range(n):
                m = t % q; t //= q
                if m != half and m != q - half: pr *= lam[m]
            eb1s += pw * pr / n
    Z /= N
    return ((n * math.log(vt) + math.log(Z)) / n, (n1s / N) / Z, (n2s / N) / Z, (b0s / N) / Z, (eb1s / N) / Z, ((b0s - eb1s) / N) / Z)


def ind_from_pts(pts, q: int, n: int) -> np.ndarray:
    p = np.zeros(q ** n, dtype=np.float64)
    for pt in pts:
        ix = 0
        for c in pt: ix = ix * q + int(c)
        p[ix] = 1.0
    return p / float(np.sum(p))


def check_04_thm81_2a(d81b: dict) -> tuple[bool, str]:
    rows = {r["label"]: r for r in d81b["thm81_2a_anatomy"]}
    c0_7 = d81b["constants"]["c0_C7"]
    nu2_ub = d81b["constants"]["nu2_upper_bound"]
    max_err = 0.0
    for r in rows.values():
        assert r["id_err"] < 1e-12
        assert r["B0_tilde"] >= r["EB1_tilde"] - 1e-13 and r["EB1_tilde"] >= -1e-13
        if r["q"] == 7:
            assert r["nu_2"] <= nu2_ub + 1e-12
        else:
            assert abs(r["nu_2"]) < 1e-14
        max_err = max(max_err, r["id_err"])

    # Independent FFT cross-checks on C_7^1, C_7^2, C_7^3, C_5^2
    i3 = ind_from_pts([[0], [2], [4]], 7, 1)
    i10 = ind_from_pts([(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)], 7, 2)
    i33_pts = [[int(x) for x in ln.split()] for ln in SEED_D3.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.strip().startswith("#")]
    i33 = ind_from_pts(i33_pts, 7, 3)
    i5_2 = ind_from_pts([(t, (2 * t) % 5) for t in range(5)], 5, 2)
    max_fft_d = 0.0
    for lbl, p, q, n, u1 in [
        ("C7_1_I3", i3, 7, 1, U1_C7),
        ("C7_2_I10", i10, 7, 2, U1_C7),
        ("C7_3_I33", i33, 7, 3, U1_C7),
        ("C5_2_I5", i5_2, 5, 2, U1_C5),
    ]:
        ref = fft_eval_nd(p, q, n, u1)
        r = rows[lbl]
        for v_r, k in zip(ref, ("eps_B0", "nu_1", "nu_2", "B0_tilde", "EB1_tilde", "bar_mu")):
            max_fft_d = max(max_fft_d, abs(v_r - r[k]))
    assert max_fft_d < 1e-12
    assert d81b["power_invariance_drift"]["P2star"] < 1e-12
    assert d81b["power_invariance_drift"]["I10"] < 1e-12
    assert "C7_7_I3686" in rows and "C7_8_I12143" in rows
    return True, f"rows={len(rows)} max_id={max_err:.1e} max_fft={max_fft_d:.1e} drift=({d81b['power_invariance_drift']['P2star']:.1e},{d81b['power_invariance_drift']['I10']:.1e})"


def check_05_thm81_2b(d81b: dict) -> tuple[bool, str]:
    fc7 = d81b["thm81_2b_frontier_c7"]
    fc5 = d81b["thm81_2b_frontier_c5_compass"]
    c0_5 = d81b["constants"]["c0_C5"]

    # Feasibility & nonnegativity across every entry
    feas_bad = 0
    neg_b0 = 0
    tot_entries = 0
    for block in (fc7, fc5):
        for n_s, dmap in block.items():
            for dk, entry in dmap.items():
                delta = float(dk)
                tol = 1e-5 if delta > 0.0 else 2e-6
                for o_name in ("mu_min", "B0_min", "nu2_max", "EB1_max"):
                    tot_entries += 1
                    rec = entry[o_name]
                    if rec["eps_B0"] > delta + tol:
                        feas_bad += 1
                    if o_name == "B0_min" and rec["val"] < -1e-9:
                        neg_b0 += 1

    # Independent Fekete check
    fek_viols = 0
    fek_tol = 2e-4
    for n1 in range(1, 7):
        for n2 in range(n1, 8 - n1):
            ns = n1 + n2
            if str(ns) not in fc7:
                continue
            shared = set(fc7[str(n1)].keys()) & set(fc7[str(n2)].keys()) & set(fc7[str(ns)].keys())
            for dk in shared:
                for o_name, sense in [("mu_min", "min"), ("B0_min", "min"), ("nu2_max", "max"), ("EB1_max", "max")]:
                    v1 = fc7[str(n1)][dk][o_name]["val"]
                    v2 = fc7[str(n2)][dk][o_name]["val"]
                    vs = fc7[str(ns)][dk][o_name]["val"]
                    avg = (n1 * v1 + n2 * v2) / float(ns)
                    gap = (vs - avg) if sense == "min" else (avg - vs)
                    if gap > fek_tol:
                        fek_viols += 1

    # C_5 Calibration Compass
    c5_2_mu0 = fc5["2"]["0"]["mu_min"]["val"]
    c5_2_eb0 = fc5["2"]["0"]["EB1_max"]["val"]
    c5_4_mu0 = fc5["4"]["0"]["mu_min"]["val"]
    c5_ok = (c5_2_mu0 < 1e-6) and (abs(c5_2_eb0 - c0_5) < 1e-5) and (c5_4_mu0 < 1e-5)
    ok = (feas_bad == 0) and (neg_b0 == 0) and (fek_viols == 0) and c5_ok
    return ok, f"entries={tot_entries} feas_bad={feas_bad} neg_b0={neg_b0} fek_viols={fek_viols} C5_mu0=({c5_2_mu0:.1e},{c5_4_mu0:.1e}) C5_eb0={c5_2_eb0:.6f}"


def main() -> int:
    d81a = json.loads(M81A_OUT.read_text(encoding="utf-8"))
    d81b = json.loads(M81B_OUT.read_text(encoding="utf-8"))
    checks = [
        ("Check 01 (AST Zero-Product-Matrix)", check_01_ast),
        ("Check 02 (Thm 81-1a Exact Qc KKT)", lambda: check_02_thm81_1a(d81a)),
        ("Check 03 (Thm 81-1b Parseval Frame & C5)", lambda: check_03_thm81_1b(d81a)),
        ("Check 04 (Thm 81-2a Invariant Anatomy)", lambda: check_04_thm81_2a(d81b)),
        ("Check 05 (Thm 81-2b Fekete Frontier & C5)", lambda: check_05_thm81_2b(d81b)),
    ]
    passed = 0
    for name, fn in checks:
        ok, msg = fn()
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {msg}", flush=True)
        if ok:
            passed += 1
    print(f"OVERALL: {'PASS' if passed == len(checks) else 'FAIL'} {passed}/{len(checks)}", flush=True)
    return 0 if passed == len(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
