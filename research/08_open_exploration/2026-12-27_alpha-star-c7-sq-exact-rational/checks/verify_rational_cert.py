#!/usr/bin/env python3
"""Zero-shared-code, stdlib-only exact rational verifier for alpha*(C7^2) = 10.

Imports ONLY Python standard library modules (json, fractions, pathlib, sys, time).
Zero numpy, zero scipy, zero cvxpy, zero imports from any repo file.

Reconstructs C_7 x C_7, its Aut(C_7^2) = (Z_7^2) rtimes D_4 orbits, the 392-parameter
degree-3 moment layout, the 24 exact integer sum-consistency rows from their
human-readable specs, and the exact integer unnormalized M2_50 (50x50) and
L_99 (99x99) tensors from scratch. Then checks in exact Fraction arithmetic:
  1. Exact symmetry of Z_M2 and exact Hermiticity of Z_L.
  2. Exact strict PD of Z_M2 via Gershgorin dominance of Z_M2 - L_M2 L_M2^T.
  3. Exact strict PD of Z_L via Gershgorin dominance of Z_L - L_L L_L^H.
  4. Exact zero stationarity g[k] == 0/1 for all 388 free non-p parameters.
  5. Exact strict negativity F = Z_M2[0][0] + g[idx_p] < 0.
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

CAMP = Path(__file__).resolve().parent.parent
CERT_PATH = CAMP / "results" / "alpha_star_c7sq_m11_rational_cert.json"


def norm7(x: int) -> int:
    r = x % 7
    return r if r <= 7 - r else 7 - r


def build_graph_and_orbits():
    verts = [(x, y) for x in range(7) for y in range(7)]
    n = 49
    adj = [[False] * n for _ in range(n)]
    closed = [[False] * n for _ in range(n)]
    for i, (x1, y1) in enumerate(verts):
        for j, (x2, y2) in enumerate(verts):
            d = max(norm7(x2 - x1), norm7(y2 - y1))
            if d <= 1:
                closed[i][j] = True
                if i != j:
                    adj[i][j] = True

    def pair_orb_key(dx: int, dy: int):
        a, b = norm7(dx), norm7(dy)
        return (a, b) if a <= b else (b, a)

    pair_orbs = sorted({pair_orb_key(x, y) for x in range(7) for y in range(7)})
    oidx = {o: i for i, o in enumerate(pair_orbs)}
    orb_counts = [
        sum(1 for x in range(7) for y in range(7) if pair_orb_key(x, y) == o)
        for o in pair_orbs
    ]
    closed_orbs = {oidx[(0, 0)], oidx[(0, 1)], oidx[(1, 1)]}
    pair_reps = [None] * len(pair_orbs)
    for u in range(n):
        for v in range(n):
            d = oidx[pair_orb_key(verts[v][0] - verts[u][0], verts[v][1] - verts[u][1])]
            if pair_reps[d] is None:
                pair_reps[d] = (u, v)

    # D4 canonicalization of vertex triples (u, v, w) modulo translations & D4
    def canon_triple(iu: int, iv: int, iw: int):
        u, v, w = verts[iu], verts[iv], verts[iw]
        d1 = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
        d2 = ((w[0] - u[0]) % 7, (w[1] - u[1]) % 7)
        best = None
        for s1 in (1, -1):
            for s2 in (1, -1):
                for sw in (0, 1):
                    a1 = (d1[0] * s1) % 7
                    b1 = (d1[1] * s2) % 7
                    g1 = (b1, a1) if sw else (a1, b1)
                    a2 = (d2[0] * s1) % 7
                    b2 = (d2[1] * s2) % 7
                    g2 = (b2, a2) if sw else (a2, b2)
                    cand = (g1, g2)
                    if best is None or cand < best:
                        best = cand
        return best

    # Map canonical vertex triple to vo index, then cyclic orbit index same_idx
    v_index = {}
    v_reps = []
    vo = [[[0] * n for _ in range(n)] for _ in range(n)]
    for iu in range(n):
        for iv in range(n):
            for iw in range(n):
                c = canon_triple(iu, iv, iw)
                idx = v_index.get(c)
                if idx is None:
                    idx = len(v_reps)
                    v_index[c] = idx
                    v_reps.append((iu, iv, iw))
                vo[iu][iv][iw] = idx
    n_vo = len(v_reps)

    cyc_index = {}
    cyc_reps = []
    same_idx = [[[0] * n for _ in range(n)] for _ in range(n)]
    for iu in range(n):
        for iv in range(n):
            for iw in range(n):
                k = tuple(sorted((vo[iu][iv][iw], vo[iv][iw][iu], vo[iw][iu][iv])))
                idx = cyc_index.get(k)
                if idx is None:
                    idx = len(cyc_reps)
                    cyc_index[k] = idx
                    cyc_reps.append((iu, iv, iw))
                same_idx[iu][iv][iw] = idx
    n_cy = len(cyc_reps)

    rev_same = [same_idx[iw][iv][iu] for (iu, iv, iw) in cyc_reps]
    rev_two = [vo[iv][iu][iw] for (iu, iv, iw) in v_reps]
    zero_two = [closed[iv][iw] or closed[iw][iu] for (iu, iv, iw) in v_reps]
    zero_dist = [closed[iu][iv] or closed[iv][iw] or closed[iw][iu] for (iu, iv, iw) in cyc_reps]

    return {
        "verts": verts, "n": n, "adj": adj, "closed": closed,
        "pair_orbs": pair_orbs, "oidx": oidx, "orb_counts": orb_counts,
        "closed_orbs": closed_orbs, "pair_reps": pair_reps, "pair_orb_key": pair_orb_key,
        "vo": vo, "n_vo": n_vo, "same_idx": same_idx, "n_cy": n_cy,
        "rev_same": rev_same, "rev_two": rev_two,
        "zero_two": zero_two, "zero_dist": zero_dist,
    }


def build_layout(G):
    names = []

    def new(nm):
        names.append(nm)
        return len(names) - 1

    idx_p = new("p")
    n_orb = len(G["pair_orbs"])
    idx_a = [new(f"a_{d}") for d in range(n_orb)]
    idx_b = [new(f"b_{d}") for d in range(n_orb)]

    fam_info = {
        "same": (G["n_cy"], G["rev_same"], [False] * G["n_cy"]),
        "two": (G["n_vo"], G["rev_two"], G["zero_two"]),
        "dist": (G["n_cy"], G["rev_same"], G["zero_dist"]),
    }
    tcode = {}
    for fam in ("same", "two", "dist"):
        norb, rev, zero = fam_info[fam]
        codes = [None] * norb
        for o in range(norb):
            if zero[o]:
                continue
            ro = rev[o]
            if ro == o:
                ir = new(f"T_{fam}_{o}_re")
                codes[o] = (ir, 1, -1, 0)
            elif o < ro:
                ir = new(f"T_{fam}_{o}_{ro}_re")
                ii = new(f"T_{fam}_{o}_{ro}_im")
                codes[o] = (ir, 1, ii, 1)
                codes[ro] = (ir, 1, ii, -1)
        tcode[fam] = codes

    def t_orbit_of(msgs, vs):
        m0, m1, m2 = msgs
        if m0 == m1 == m2:
            return "same", G["same_idx"][vs[0]][vs[1]][vs[2]]
        if m0 != m1 and m1 != m2 and m0 != m2:
            o = G["same_idx"][vs[0]][vs[1]][vs[2]]
            return "dist", None if G["zero_dist"][o] else o
        # Exactly two equal messages: cyclically rotate singleton to slot 2
        ms = [m0, m1, m2]
        vl = [vs[0], vs[1], vs[2]]
        for s in range(3):
            if sum(1 for x in ms if x == ms[s]) == 1:
                break
        r = (s - 2) % 3
        vl2 = vl[r:] + vl[:r]
        o = G["vo"][vl2[0]][vl2[1]][vl2[2]]
        return "two", None if G["zero_two"][o] else o

    return {
        "npar": len(names), "names": names,
        "idx_p": idx_p, "idx_a": idx_a, "idx_b": idx_b,
        "tcode": tcode, "t_orbit_of": t_orbit_of,
    }


def load_compact_mat(obj, is_lower_tri=False):
    den = int(obj["base_den"])
    ints = obj["int_mat"]
    n = len(ints)
    ov = obj["overrides"]
    mat = [[Fraction(0, 1)] * n for _ in range(n)]
    for i in range(n):
        jmax = (i + 1) if is_lower_tri else n
        for j in range(jmax):
            key = f"{i},{j}"
            if key in ov:
                mat[i][j] = Fraction(ov[key])
            else:
                v = ints[i][j]
                if v != 0:
                    mat[i][j] = Fraction(v, den)
    return mat


def load_compact_vec(obj):
    den = int(obj["base_den"])
    ints = obj["int_vec"]
    ov = obj["overrides"]
    out = []
    for i, v in enumerate(ints):
        k = str(i)
        if k in ov:
            out.append(Fraction(ov[k]))
        else:
            out.append(Fraction(v, den) if v != 0 else Fraction(0, 1))
    return out


def verify_gershgorin_real(Z, L):
    n = len(Z)
    for i in range(n):
        for j in range(i + 1, n):
            if L[i][j] != 0:
                raise AssertionError(f"L_M2 not lower triangular at ({i},{j})")
    min_margin = None
    min_ratio = None
    for i in range(n):
        diag = Fraction(0, 1)
        off = Fraction(0, 1)
        for j in range(n):
            acc = Fraction(0, 1)
            lim = i if i < j else j
            for t in range(lim + 1):
                acc += L[i][t] * L[j][t]
            d = Z[i][j] - acc
            if i == j:
                diag = d
            else:
                off += abs(d)
        margin = diag - off
        if margin <= 0:
            raise AssertionError(f"M2_50 Gershgorin FAILED at row {i}: diag={diag}, off={off}")
        ratio = diag / off if off > 0 else Fraction(10**18, 1)
        if min_margin is None or margin < min_margin:
            min_margin = margin
        if min_ratio is None or ratio < min_ratio:
            min_ratio = ratio
    return min_margin, min_ratio


def verify_gershgorin_herm(Zr, Zi, Lr, Li):
    n = len(Zr)
    for i in range(n):
        if Li[i][i] != 0:
            raise AssertionError(f"L_L imaginary diagonal nonzero at {i}")
        for j in range(i + 1, n):
            if Lr[i][j] != 0 or Li[i][j] != 0:
                raise AssertionError(f"L_L not lower triangular at ({i},{j})")
    min_margin = None
    min_ratio = None
    for i in range(n):
        diag = Fraction(0, 1)
        off = Fraction(0, 1)
        for j in range(n):
            acc_r = Fraction(0, 1)
            acc_i = Fraction(0, 1)
            lim = i if i < j else j
            for t in range(lim + 1):
                acc_r += Lr[i][t] * Lr[j][t] + Li[i][t] * Li[j][t]
                acc_i += Li[i][t] * Lr[j][t] - Lr[i][t] * Li[j][t]
            dr = Zr[i][j] - acc_r
            di = Zi[i][j] - acc_i
            if i == j:
                if di != 0:
                    raise AssertionError(f"L_99 delta imaginary diag nonzero at {i}")
                diag = dr
            else:
                off += abs(dr) + abs(di)
        margin = diag - off
        if margin <= 0:
            raise AssertionError(f"L_99 Gershgorin FAILED at row {i}: diag={diag}, off={off}")
        ratio = diag / off if off > 0 else Fraction(10**18, 1)
        if min_margin is None or margin < min_margin:
            min_margin = margin
        if min_ratio is None or ratio < min_ratio:
            min_ratio = ratio
    return min_margin, min_ratio


def main() -> int:
    t0 = time.time()
    print("=== ZERO-SHARED-CODE STDLIB-ONLY RATIONAL VERIFIER: alpha*(C7^2) = 10 ===")
    G = build_graph_and_orbits()
    lay = build_layout(G)
    n = G["n"]
    m = 11
    K = 10
    npar = lay["npar"]
    idx_p = lay["idx_p"]
    idx_a = lay["idx_a"]
    idx_b = lay["idx_b"]
    tcode = lay["tcode"]
    t_orbit_of = lay["t_orbit_of"]
    assert n == 49 and len(G["pair_orbs"]) == 10 and npar == 392
    print(f"[PASS] Graph & orbit layout: |V|={n}, pair_orbs={len(G['pair_orbs'])}, n_vo={G['n_vo']}, n_cy={G['n_cy']}, npar={npar}")

    cert = json.loads(CERT_PATH.read_text(encoding="utf-8"))
    assert cert["meta"]["m"] == 11 and cert["meta"]["K"] == 10

    nu = load_compact_vec(cert["nu"])
    Z_M2 = load_compact_mat(cert["Z_M2"])
    Z_L_re = load_compact_mat(cert["Z_L_re"])
    Z_L_im = load_compact_mat(cert["Z_L_im"])
    L_M2 = load_compact_mat(cert["L_M2"], is_lower_tri=True)
    L_L_re = load_compact_mat(cert["L_L_re"], is_lower_tri=True)
    L_L_im = load_compact_mat(cert["L_L_im"], is_lower_tri=True)
    assert len(Z_M2) == 50 and len(Z_L_re) == 99 and len(Z_L_im) == 99

    # Check 1: Exact symmetry / Hermiticity
    for i in range(50):
        for j in range(i + 1, 50):
            if Z_M2[i][j] != Z_M2[j][i]:
                raise AssertionError(f"Z_M2 not symmetric at ({i},{j})")
    for i in range(99):
        if Z_L_im[i][i] != 0:
            raise AssertionError(f"Z_L_im diag nonzero at {i}")
        for j in range(i + 1, 99):
            if Z_L_re[i][j] != Z_L_re[j][i]:
                raise AssertionError(f"Z_L_re not symmetric at ({i},{j})")
            if Z_L_im[i][j] != -Z_L_im[j][i]:
                raise AssertionError(f"Z_L_im not skew-symmetric at ({i},{j})")
    print("[PASS] Check 1: Exact symmetry of Z_M2 (50x50) and Hermiticity of Z_L (99x99).")

    # Check 2 & 3: Exact rational Gershgorin strict PD checks
    m2_margin, m2_ratio = verify_gershgorin_real(Z_M2, L_M2)
    print(f"[PASS] Check 2: Z_M2 >> 0 exact rational Gershgorin (min_margin={float(m2_margin):.3e}, min_ratio={float(m2_ratio):.1f}x).")
    l_margin, l_ratio = verify_gershgorin_herm(Z_L_re, Z_L_im, L_L_re, L_L_im)
    print(f"[PASS] Check 3: Z_L  >> 0 exact rational Gershgorin (min_margin={float(l_margin):.3e}, min_ratio={float(l_ratio):.1f}x).")

    # Check 4: Exact zero stationarity g[k] == 0/1 for all 388 free non-p parameters
    g = [Fraction(0, 1)] * npar

    # 4a. Accumulate sum_r nu[r] * E_row[r] directly from self-contained specs
    specs = cert["sum_row_specs"]
    assert len(specs) == len(nu)
    for r, spec in enumerate(specs):
        nr = nu[r]
        if nr == 0:
            continue
        kind = spec["kind"]
        if kind == "lvl2_Sa_minus_Sb":
            # Exact identity: sum_v tau(A_{0,0} A_{0,v}) = tau(A_{0,0} rho) = sum_v tau(A_{0,0} A_{1,v})
            for d, cnt in enumerate(G["orb_counts"]):
                g[idx_a[d]] += cnt * nr
                g[idx_b[d]] -= cnt * nr
        elif kind == "t3_sum":
            # Exact identity: sum_w tau(A_{msg_i, w} A_{msg_a, u} A_{msg_b, v})
            #               - sum_w tau(A_{msg_j, w} A_{msg_a, u} A_{msg_b, v}) = 0
            u = spec["u"]
            v = spec["v"]
            ma = spec["msg_a"]
            mb = spec["msg_b"]
            mi = spec["msg_i"]
            mj = spec["msg_j"]
            part = spec["part"]
            assert 0 <= u < n and 0 <= v < n
            assert 0 <= ma < m and 0 <= mb < m and 0 <= mi < m and 0 <= mj < m
            assert part in ("re", "im")
            # Verify (u, v) is genuinely in pair_orbit spec["pair_orbit"]
            d_chk = G["oidx"][G["pair_orb_key"](G["verts"][v][0] - G["verts"][u][0], G["verts"][v][1] - G["verts"][u][1])]
            assert d_chk == spec["pair_orbit"]
            for sgn, mm in ((1, mi), (-1, mj)):
                for w in range(n):
                    fam, o = t_orbit_of((mm, ma, mb), (w, u, v))
                    if o is None:
                        continue
                    code = tcode[fam][o]
                    if code is None:
                        continue
                    ir, sr, ii, si = code
                    if part == "re":
                        g[ir] += (sgn * sr) * nr
                    else:
                        if ii >= 0 and si != 0:
                            g[ii] += (sgn * si) * nr
        else:
            raise AssertionError(f"Unknown sum row kind: {kind}")

    # 4b. Accumulate <Z_M2, M2_50>
    verts = G["verts"]
    oidx = G["oidx"]
    pkey = G["pair_orb_key"]
    closed_orbs = G["closed_orbs"]
    for u in range(n):
        z0 = Z_M2[0][1 + u] + Z_M2[1 + u][0]
        g[idx_p] += m * z0
    for u in range(n):
        xu, yu = verts[u]
        for v in range(n):
            xv, yv = verts[v]
            d = oidx[pkey(xv - xu, yv - yu)]
            zuv = Z_M2[1 + u][1 + v]
            g[idx_a[d]] += m * zuv
            if d not in closed_orbs:
                g[idx_b[d]] += (m * K) * zuv

    # 4c. Accumulate <Z_L, L_99>
    g[idx_p] += Z_L_re[0][0]
    for u in range(n):
        xu, yu = verts[u]
        d = oidx[pkey(xu, yu)]
        g[idx_a[d]] += Z_L_re[0][1 + u] + Z_L_re[1 + u][0]
        if d not in closed_orbs:
            g[idx_b[d]] += K * (Z_L_re[0][50 + u] + Z_L_re[50 + u][0])

    def acc_t3(zr, zi, msgs, vs, weight):
        fam, o = t_orbit_of(msgs, vs)
        if o is None:
            return
        code = tcode[fam][o]
        if code is None:
            return
        ir, sr, ii, si = code
        g[ir] += (weight * sr) * zr
        if ii >= 0 and si != 0:
            g[ii] += (weight * si) * zi

    for u in range(n):
        for v in range(n):
            acc_t3(Z_L_re[1 + u][1 + v], Z_L_im[1 + u][1 + v], (0, 0, 0), (u, 0, v), 1)
            acc_t3(Z_L_re[1 + u][50 + v], Z_L_im[1 + u][50 + v], (0, 0, 1), (u, 0, v), K)
            acc_t3(Z_L_re[50 + u][1 + v], Z_L_im[50 + u][1 + v], (1, 0, 0), (u, 0, v), K)
            acc_t3(Z_L_re[50 + u][50 + v], Z_L_im[50 + u][50 + v], (1, 0, 1), (u, 0, v), K)
            acc_t3(Z_L_re[50 + u][50 + v], Z_L_im[50 + u][50 + v], (1, 0, 2), (u, 0, v), K * (K - 1))

    closed_b_idx = {idx_b[d] for d in closed_orbs}
    free_other = [k for k in range(npar) if k != idx_p and k not in closed_b_idx]
    assert len(free_other) == 388
    nonzero = [(lay["names"][k], str(g[k])) for k in free_other if g[k] != 0]
    if nonzero:
        raise AssertionError(f"Stationarity FAILED for {len(nonzero)} params, e.g. {nonzero[:5]}")
    print(f"[PASS] Check 4: Exact zero stationarity g[k] == 0/1 for ALL {len(free_other)}/388 free non-p parameters.")

    # Check 5: Exact strict negativity F = Z_M2[0][0] + g[idx_p] < 0
    const_term = Z_M2[0][0]
    gp_term = g[idx_p]
    F = const_term + gp_term
    if F >= 0:
        raise AssertionError(f"F >= 0: {F}")
    print(f"[PASS] Check 5: Exact rational F = {float(F):+.12f} < 0  (const={float(const_term):+.8f}, g_p={float(gp_term):+.8f}, digits={len(str(abs(F.numerator)))}/{len(str(F.denominator))}).")
    print(f"=== ALL CHECKS PASS — alpha*(C_7^2) = 10 CERTIFIED (runtime {time.time() - t0:.2f}s) ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
