#!/usr/bin/env python3
"""
Phase 1 Charter Anatomy: Exact Lovasz Fourier-Idempotence Defect & Box Structure (d=1..7).

Verifies on zero-conflict witnesses in C_7^{\boxtimes d}:
  Delta_theta(S) := 1 - |S| / vartheta(C_7)^d
                  = (1 / (7^d |S|)) * sum_{xi in U_d} fhat_d(xi) |1hat_S(xi)|^2
where U_d = {0,1,2,5,6}^d \ {0} (c_3(xi) = 0), and analyzes:
  1. Parseval energy partition by c_3(xi) vs uniform-random baseline.
  2. (c_0, c_1, c_2) shell decomposition of U_d defect (367 vs 315 lattice, 1108 vs 1109, 3686).
  3. Spectral concentration (top-k%, IPR) and top dominant modes.
  4. Sheared {0..4}^5 box coordinates and Z_5^5 DFT / fiber / shell anatomy of W55555_367.
"""
import json
import math
import os
import re
import time
from collections import Counter
from fractions import Fraction
from itertools import product

import numpy as np


THETA_1 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_EDGE = 1.0 / (2.0 * math.cos(math.pi / 7.0))
F_1 = np.array([1.0, C_EDGE, 0.0, 0.0, 0.0, 0.0, C_EDGE], dtype=np.float64)
FHAT_1_RAW = np.fft.fft(F_1).real
assert abs(FHAT_1_RAW[3]) < 1e-14 and abs(FHAT_1_RAW[4]) < 1e-14
FHAT_1 = np.where(np.arange(7) == 3, 0.0, np.where(np.arange(7) == 4, 0.0, FHAT_1_RAW))
assert np.all(FHAT_1 >= 0.0)


def verify_c7_is(pts, d):
    """Exact verification that pts is a duplicate-free independent set in C_7^{\boxtimes d}."""
    assert len(pts) > 0, "Empty witness"
    uniq = set(pts)
    assert len(uniq) == len(pts), f"Duplicate vertices: {len(pts)} vs {len(uniq)}"
    grid = np.zeros((7,) * d, dtype=bool)
    idx = tuple(np.array([p[k] for p in pts], dtype=np.int64) for k in range(d))
    for k in range(d):
        assert np.all((idx[k] >= 0) & (idx[k] < 7)), f"Out-of-range coord at dim {k}"
    grid[idx] = True
    assert int(grid.sum()) == len(pts)
    for dt in product((-1, 0, 1), repeat=d):
        if not any(dt):
            continue
        # Only check half of +/- pairs via lexicographically first positive sign
        for val in dt:
            if val != 0:
                if val < 0:
                    dt = None
                break
        if dt is None:
            continue
        shifted = np.roll(grid, shift=dt, axis=tuple(range(d)))
        assert not np.any(grid & shifted), f"Conflict found along shift {dt} at d={d}"
    return grid


def find_canonical_d2_10():
    """Exact deterministic backtracking search for a 10-IS in C_7^{\boxtimes 2} (49 vertices)."""
    pts2 = list(product(range(7), repeat=2))
    cnbr = []
    for i, (x0, y0) in enumerate(pts2):
        mask = 0
        for j, (x1, y1) in enumerate(pts2):
            dx = min((x0 - x1) % 7, (x1 - x0) % 7)
            dy = min((y0 - y1) % 7, (y1 - y0) % 7)
            if dx <= 1 and dy <= 1:
                mask |= 1 << j
        cnbr.append(mask)

    chosen = []

    def dfs(start, avail_mask):
        if len(chosen) == 10:
            return True
        if len(chosen) + avail_mask.bit_count() < 10:
            return False
        m = avail_mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if v < start:
                continue
            chosen.append(pts2[v])
            if dfs(v + 1, avail_mask & ~cnbr[v] & ~((1 << (v + 1)) - 1)):
                return True
            chosen.pop()
        return False

    assert dfs(0, (1 << 49) - 1)
    return chosen


def load_txt_witness(path, d):
    pts = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            vals = [int(x) for x in line.split()]
            assert len(vals) == d
            pts.append(tuple(vals))
    return pts


def load_d3_orbit(path, orbit_idx=0):
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            oid = int(parts[0])
            if oid != orbit_idx:
                continue
            pts = []
            for x in range(7):
                mask = int(parts[3 + x], 16)
                for bit in range(49):
                    if (mask >> bit) & 1:
                        y, z = divmod(bit, 7)
                        pts.append((x, y, z))
            return pts
    raise ValueError(f"Orbit {orbit_idx} not found in {path}")


def parse_trie7(s, depth=5):
    tokens = re.findall(r"\.node|\.empty|\.leaf|\(|\)", s)
    pos = [0]

    def parse(d, prefix):
        tok = tokens[pos[0]]
        if tok == "(":
            pos[0] += 1
            res = parse(d, prefix)
            assert tokens[pos[0]] == ")"
            pos[0] += 1
            return res
        if tok == ".empty":
            pos[0] += 1
            return []
        if tok == ".leaf":
            pos[0] += 1
            return [tuple(prefix)]
        if tok == ".node":
            pos[0] += 1
            out = []
            for digit in range(7):
                out.extend(parse(d - 1, prefix + [digit]))
            return out
        raise ValueError(tok)

    return parse(depth, [])


def load_baseR5_sets():
    with open("/home/callard/shannon/ShannonC7/TandonDataLower.lean") as f:
        txt = f.read()
    tries = {}
    for m in re.finditer(r"def\s+(t[A-Za-z0-9_]+)\s*:\s*Trie7\s+5\s*:=\s*(.+)", txt):
        tries[m.group(1)] = parse_trie7(m.group(2))
    I_H = tries["tB5"] + tries["tPH5"]
    X = tries["tX05"] + tries["tXH5"] + tries["tXV5"]
    return I_H, X


def exact_fraction_inv(mat):
    """Exact inverse of an integer d x d matrix via Fraction Gauss-Jordan."""
    d = len(mat)
    aug = [[Fraction(mat[i][j]) for j in range(d)] + [Fraction(1 if i == j else 0) for j in range(d)] for i in range(d)]
    for col in range(d):
        piv = next((r for r in range(col, d) if aug[r][col] != 0), None)
        assert piv is not None, "Singular matrix"
        aug[col], aug[piv] = aug[piv], aug[col]
        inv_p = Fraction(1) / aug[col][col]
        aug[col] = [x * inv_p for x in aug[col]]
        for r in range(d):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * d)]
    return [row[d:] for row in aug]


def lower_hnf_cols(B):
    """Reduce integer matrix B by column unimodular ops to lower-triangular L (L_ii > 0)."""
    d = len(B)
    M = [[int(B[i][j]) for j in range(d)] for i in range(d)]
    for row in range(d):
        while True:
            nz = [(abs(M[row][c]), c) for c in range(row, d) if M[row][c] != 0]
            assert nz, "Rank deficient matrix"
            _, p = min(nz)
            if p != row:
                for r in range(d):
                    M[r][row], M[r][p] = M[r][p], M[r][row]
            if M[row][row] < 0:
                for r in range(d):
                    M[r][row] = -M[r][row]
            piv = M[row][row]
            changed = False
            for c in range(row + 1, d):
                if M[row][c] != 0:
                    q = M[row][c] // piv
                    if q != 0:
                        for r in range(d):
                            M[r][c] -= q * M[r][row]
                    changed = True
            if not changed and all(M[row][c] == 0 for c in range(row + 1, d)):
                break
        for c in range(row):
            q = M[row][c] // M[row][row]
            for r in range(d):
                M[r][c] -= q * M[r][row]
    return M


def build_lattice_pts(B, expected_det):
    """Exact 7 * B^{-1} Z^d / 7 Z^d coset reps via Fraction floor."""
    d = len(B)
    L = lower_hnf_cols(B)
    diag = [L[i][i] for i in range(d)]
    prod_diag = 1
    for v in diag:
        prod_diag *= v
    assert prod_diag == expected_det, f"Det mismatch: {prod_diag} vs {expected_det}"

    for use_transpose in (False, True):
        mat = [[B[j][i] for j in range(d)] for i in range(d)] if use_transpose else B
        inv = exact_fraction_inv(mat)
        # Recompute L on mat
        L_cur = lower_hnf_cols(mat)
        diag_cur = [L_cur[i][i] for i in range(d)]
        pts = []
        for u in product(*[range(x) for x in diag_cur]):
            # x = mat^{-1} u mod 1 -> floor(7 * x_i) mod 7
            pt = []
            for r in range(d):
                xr = sum(inv[r][c] * u[c] for c in range(d))
                xr_mod1 = xr - math.floor(xr)  # exact since xr is Fraction? Wait: Fraction floor:
                # math.floor works on Fraction in Python 3! Still avoid any ambiguity:
                xr_f = xr - (xr.numerator // xr.denominator)
                pt.append(int((7 * xr_f).numerator // (7 * xr_f).denominator) % 7)
            pts.append(tuple(pt))
        try:
            verify_c7_is(pts, d)
            return pts, ("B.T" if use_transpose else "B")
        except AssertionError:
            continue
    raise AssertionError("Neither B^{-1} nor B^{-T} produced a valid C_7 lattice IS")


def build_fhat_tensor(d):
    res = FHAT_1.copy()
    for _ in range(1, d):
        res = np.multiply.outer(res, FHAT_1)
    return res


def analyze_fourier(name, pts, d):
    grid = verify_c7_is(pts, d)
    n_pts = len(pts)
    ind = grid.astype(np.float64)
    F = np.fft.fftn(ind)
    power = F.real ** 2 + F.imag ** 2
    denom = float((7 ** d) * n_pts)
    E_tilde = power / denom

    # Verify Parseval sum == 1.0 and DC matches |S|/7^d
    parseval_err = abs(float(E_tilde.sum()) - 1.0)
    assert parseval_err < 1e-11, f"{name} Parseval err {parseval_err}"
    dc_val = float(E_tilde[(0,) * d])
    assert abs(dc_val - n_pts / (7 ** d)) < 1e-12

    fhat_d = build_fhat_tensor(d)
    assert abs(float(fhat_d[(0,) * d]) - (7.0 / THETA_1) ** d) < 1e-11

    # Coordinates index grid for c_0, c_1, c_2, c_3 counts
    # Class map for Z_7: 0 -> 0; 1,6 -> 1; 2,5 -> 2; 3,4 -> 3
    cls1 = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int8)
    c0 = np.zeros((7,) * d, dtype=np.int8)
    c1 = np.zeros((7,) * d, dtype=np.int8)
    c2 = np.zeros((7,) * d, dtype=np.int8)
    c3 = np.zeros((7,) * d, dtype=np.int8)
    axes_idx = np.indices((7,) * d)
    for k in range(d):
        ck = cls1[axes_idx[k]]
        c0 += (ck == 0)
        c1 += (ck == 1)
        c2 += (ck == 2)
        c3 += (ck == 3)

    is_dc = (c0 == d)
    in_Ud = (c3 == 0) & (~is_dc)
    non_dc = ~is_dc

    lhs_defect = 1.0 - n_pts / (THETA_1 ** d)
    weighted = fhat_d * E_tilde
    rhs_defect = float(weighted[in_Ud].sum())
    c3_leak = float(weighted[c3 >= 1].sum())
    defect_err = abs(lhs_defect - rhs_defect)
    assert defect_err < 1e-11, f"{name} Defect err {defect_err}"
    assert c3_leak < 1e-13, f"{name} c_3 leak {c3_leak}"

    # Verify Fourier idempotence for d <= 5 cleanly (convolution on small dims or IFFT check on all dims)
    recon = np.fft.ifftn(F)
    idem_spatial_err = float(np.max(np.abs(recon.real - ind)) + np.max(np.abs(recon.imag)))
    assert idem_spatial_err < 1e-12
    conv_idem_err = None
    if d <= 4:
        # Explicit cyclic convolution check: sum_eta F[eta] F[xi - eta] == 7^d F[xi]
        # Equivalent to np.fft.fftn(np.fft.ifftn(F) ** 2) == F, verify directly at sampled xi
        F_flat = F.reshape(-1)
        rng = np.random.default_rng(12345 + d)
        sample_xis = [tuple([0] * d)] + [tuple(int(v) for v in rng.integers(0, 7, size=d)) for _ in range(8)]
        max_ce = 0.0
        for xi in sample_xis:
            # F shifted & flipped: F[(xi - eta) mod 7]
            sl = tuple((xi[k] - np.arange(7)) % 7 for k in range(d))
            F_shift = F[np.ix_(*sl)]
            conv_val = np.sum(F * F_shift) / (7 ** d)
            max_ce = max(max_ce, float(abs(conv_val - F[xi])))
        conv_idem_err = max_ce
        assert conv_idem_err < 1e-10, f"{name} conv idem err {conv_idem_err}"

    # Non-DC Parseval distribution by c_3
    E_non_dc_total = float(E_tilde[non_dc].sum())
    E_norm = E_tilde[non_dc] / E_non_dc_total
    c3_breakdown = {}
    for k in range(d + 1):
        mask_k = non_dc & (c3 == k)
        n_modes_k = int(mask_k.sum())
        e_frac = float(E_tilde[mask_k].sum() / E_non_dc_total)
        rand_frac = n_modes_k / float((7 ** d) - 1)
        ratio = e_frac / rand_frac if rand_frac > 0 else 0.0
        c3_breakdown[str(k)] = {
            "n_modes": n_modes_k,
            "parseval_frac": round(e_frac, 6),
            "random_frac": round(rand_frac, 6),
            "ratio_to_random": round(ratio, 4),
        }

    # Spectral concentration across non-DC modes
    sorted_e = np.sort(E_norm)[::-1]
    csum = np.cumsum(sorted_e)
    ipr = float(1.0 / np.sum(E_norm ** 2))
    conc = {
        "n_non_dc_modes": int((7 ** d) - 1),
        "ipr_effective_modes": round(ipr, 2),
        "ipr_frac_of_all": round(ipr / ((7 ** d) - 1), 6),
        "k50": int(np.searchsorted(csum, 0.50) + 1),
        "k80": int(np.searchsorted(csum, 0.80) + 1),
        "k90": int(np.searchsorted(csum, 0.90) + 1),
        "k95": int(np.searchsorted(csum, 0.95) + 1),
        "max_mode_frac": round(float(sorted_e[0]), 6),
    }

    # (c0, c1, c2) shell decomposition inside U_d (c3 == 0)
    shell_rows = []
    # Random uniform non-DC baseline weight for defect comparison: E_tilde_flat = (1 - |S|/7^d) / (7^d - 1)
    flat_e = (1.0 - n_pts / (7 ** d)) / float((7 ** d) - 1)
    for a0 in range(d, -1, -1):
        for a1 in range(d - a0, -1, -1):
            a2 = d - a0 - a1
            if a0 == d:
                continue
            smask = in_Ud & (c0 == a0) & (c1 == a1) & (c2 == a2)
            cnt = int(smask.sum())
            assert cnt > 0
            fval = float((FHAT_1[0] ** a0) * (FHAT_1[1] ** a1) * (FHAT_1[2] ** a2))
            e_sum = float(E_tilde[smask].sum())
            d_contrib = float(weighted[smask].sum())
            flat_e_sum = cnt * flat_e
            flat_d = fval * flat_e_sum
            shell_rows.append({
                "shell": f"({a0},{a1},{a2})",
                "c0": a0, "c1": a1, "c2": a2,
                "n_modes": cnt,
                "fhat_weight": round(fval, 6),
                "parseval_E": round(e_sum, 6),
                "defect_contrib": round(d_contrib, 6),
                "defect_share": round(d_contrib / lhs_defect, 5) if lhs_defect > 0 else 0.0,
                "E_ratio_to_flat": round(e_sum / flat_e_sum, 4),
                "flat_defect_contrib": round(flat_d, 6),
            })
    shell_rows.sort(key=lambda r: r["defect_contrib"], reverse=True)

    # Top-15 dominant modes in (a) all non-DC and (b) U_d by defect contribution
    flat_non_dc_idx = np.flatnonzero(non_dc)
    order_all = flat_non_dc_idx[np.argsort(E_tilde.reshape(-1)[flat_non_dc_idx])[::-1][:15]]
    top15_parseval = []
    for idx_f in order_all:
        xi = np.unravel_index(int(idx_f), (7,) * d)
        top15_parseval.append({
            "xi": [int(v) for v in xi],
            "c0123": [int(c0[xi]), int(c1[xi]), int(c2[xi]), int(c3[xi])],
            "abs_F_over_S": round(float(abs(F[xi]) / n_pts), 5),
            "phase_deg": round(float(np.angle(F[xi], deg=True)), 1),
            "parseval_frac": round(float(E_tilde[xi] / E_non_dc_total), 6),
            "defect_contrib": round(float(weighted[xi]), 6),
        })

    flat_ud_idx = np.flatnonzero(in_Ud)
    order_ud = flat_ud_idx[np.argsort(weighted.reshape(-1)[flat_ud_idx])[::-1][:15]]
    top15_ud_defect = []
    for idx_f in order_ud:
        xi = np.unravel_index(int(idx_f), (7,) * d)
        top15_ud_defect.append({
            "xi": [int(v) for v in xi],
            "c012": [int(c0[xi]), int(c1[xi]), int(c2[xi])],
            "abs_F_over_S": round(float(abs(F[xi]) / n_pts), 5),
            "fhat_weight": round(float(fhat_d[xi]), 4),
            "defect_contrib": round(float(weighted[xi]), 6),
            "defect_share": round(float(weighted[xi] / lhs_defect), 5),
        })

    # Verify sum of flat defect on U_d ~ 1 - 1/theta^d:
    # (1/7^d) sum_{xi in U_d} fhat(xi) = 1 - (7/theta)^d / 7^d = 1 - 1/theta^d.
    flat_ud_defect_total = float(sum(r["flat_defect_contrib"] for r in shell_rows))

    return {
        "name": name,
        "d": d,
        "size": n_pts,
        "rate": round(n_pts ** (1.0 / d), 9),
        "theta_d": round(THETA_1 ** d, 6),
        "ratio_to_theta_d": round(n_pts / (THETA_1 ** d), 6),
        "delta_theta_defect": round(lhs_defect, 8),
        "parseval_err": float(parseval_err),
        "defect_identity_err": float(defect_err),
        "c3_leak_err": float(c3_leak),
        "conv_idem_err": conv_idem_err,
        "flat_ud_defect_baseline": round(flat_ud_defect_total, 6),
        "ud_suppression_vs_flat": round(lhs_defect / flat_ud_defect_total, 5),
        "c3_breakdown": c3_breakdown,
        "concentration": conc,
        "ud_shells": shell_rows,
        "top15_parseval_modes": top15_parseval,
        "top15_ud_defect_modes": top15_ud_defect,
    }


def analyze_w55555_box(pts_367):
    """Map W55555_367 into sheared {0..4}^5 coordinates and inspect its internal combinatorics & Z_5^5 DFT."""
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds/c7_5_W55555_3125v.meta.json") as f:
        meta = json.load(f)
    norms = meta["norms"]
    keeps = meta["keeps"]
    starts = []
    for kset in keeps:
        s_set = set(kset)
        # Find contiguous 5-element arc start mod 7
        st = next(a for a in range(7) if all(((a + t) % 7) in s_set for t in range(5)))
        starts.append(st)

    # Verify invertibility mod 7 via determinant & check W55555 vertices
    box_verts_x = [tuple(v) for v in meta["vertices"]]
    assert len(box_verts_x) == 3125
    inv_norms = exact_fraction_inv(norms)
    # Check determinant of norms is coprime to 7
    det_num = 1
    # Quick exact check: all y in {0..4}^5 map bijectively onto box_verts_x
    seen_y_box = set()
    for p in box_verts_x:
        y = tuple((sum(norms[i][k] * p[k] for k in range(5)) - starts[i]) % 7 for i in range(5))
        assert all(0 <= c < 5 for c in y)
        seen_y_box.add(y)
    assert len(seen_y_box) == 3125

    y_pts = []
    for p in pts_367:
        y = tuple((sum(norms[i][k] * p[k] for k in range(5)) - starts[i]) % 7 for i in range(5))
        assert all(0 <= c < 5 for c in y), f"Point {p} outside W55555 box: y={y}"
        y_pts.append(y)
    assert len(set(y_pts)) == 367

    y_arr = np.array(y_pts, dtype=np.int32)
    # Marginal coordinate counts along each axis 0..4
    marginals = {f"y{i}": [int(np.sum(y_arr[:, i] == v)) for v in range(5)] for i in range(5)}

    # Parity / distance-to-center / sum mod 5 & mod 7
    l1_center = Counter(int(np.sum(np.abs(y_arr - 2), axis=1)[idx]) for idx in range(367))
    border_depth = Counter(int(min(min(row), 4 - max(row))) for row in y_arr)
    boundary_count = Counter(int(np.sum((row == 0) | (row == 4))) for row in y_arr)
    sum_mod5 = [int(np.sum(np.sum(y_arr, axis=1) % 5 == r)) for r in range(5)]
    sum_mod7 = [int(np.sum(np.sum(y_arr, axis=1) % 7 == r)) for r in range(7)]

    # Symmetry checks in y-space: reversal y -> 4-y, cyclic shift y -> (y+1)%5, coord perms
    y_set = set(y_pts)
    rev_overlap = sum(1 for y in y_pts if tuple(4 - c for c in y) in y_set)
    # Check ALL 120 coord perms with optional sign reversal on coords -> max overlap (stabilizer size)
    import itertools
    aut_box_hits = 0
    best_nonid_perm_overlap = 0
    for perm in itertools.permutations(range(5)):
        for rev_mask in range(32):
            if perm == (0, 1, 2, 3, 4) and rev_mask == 0:
                continue
            ov = sum(
                1 for y in y_pts
                if tuple((4 - y[perm[k]] if ((rev_mask >> k) & 1) else y[perm[k]]) for k in range(5)) in y_set
            )
            if ov == 367:
                aut_box_hits += 1
            if ov > best_nonid_perm_overlap:
                best_nonid_perm_overlap = ov

    # 1D axis fibers in {0..4}^5: for each axis ax, group by other 4 coords
    fiber_hist = {}
    pattern_hist = {}
    for ax in range(5):
        by_line = {}
        for y in y_pts:
            key = y[:ax] + y[ax + 1:]
            by_line.setdefault(key, []).append(y[ax])
        cnts = Counter(len(v) for v in by_line.values())
        cnts[0] = 625 - len(by_line)
        fiber_hist[f"axis_{ax}"] = {str(k): int(cnts[k]) for k in sorted(cnts)}
        pats = Counter(tuple(sorted(v)) for v in by_line.values())
        pattern_hist[f"axis_{ax}"] = {str(list(k)): int(v) for k, v in pats.most_common()}

    # Edges inside W55555 expressed in delta_y = (M * dt) mod 7 (mod {0..6}^5, how many adjacent patterns exist?)
    # Map all 242 nonzero {-1,0,1}^5 diffs to dy = M * dt mod 7, plus min_inf wait: each edge is a diff in y <= 4 in abs!
    deltas_in_x = [dt for dt in product((-1, 0, 1), repeat=5) if any(dt)]
    norms_arr = np.array(norms, dtype=np.int32)
    edges_dy = set()
    for dt in deltas_in_x:
        dy = tuple(int(v) % 7 for v in norms_arr @ np.array(dt, dtype=np.int32))
        edges_dy.add(dy)
    # Count how many of the 242 x-edges ever actually connect two {0..4}^5 points (i.e. all entries in {-4..4} / mod 7 in {0,1,2,3,4,5,6} where |y_i - y'_i| <= 4)
    # Notice: ALL 242 x-edges with dy_i in {0, 1, 2, 3, 4, 5, 6}? Actually if dy_i is e.g. 5 (= -2 mod 7) AND both points are in {0..4}, y' - y = -2 works whenever y in {2,3,4}!
    # Compute actual vertex degrees in W55555 in y-space
    box_grid = verify_c7_is(pts_367, 5)  # already checked IS

    # Z_5^5 DFT of y_pts indicator inside {0..4}^5
    ind5 = np.zeros((5, 5, 5, 5, 5), dtype=np.float64)
    for y in y_pts:
        ind5[y] = 1.0
    F5 = np.fft.fftn(ind5)
    p5 = F5.real ** 2 + F5.imag ** 2
    e5_norm = p5 / (3125.0 * 367.0)
    non_dc5 = np.ones((5, 5, 5, 5, 5), dtype=bool)
    non_dc5[(0, 0, 0, 0, 0)] = False
    e5_nondc_tot = float(e5_norm[non_dc5].sum())
    e5_ndc = e5_norm[non_dc5] / e5_nondc_tot
    s5 = np.sort(e5_ndc)[::-1]
    cs5 = np.cumsum(s5)
    ipr5 = float(1.0 / np.sum(e5_ndc ** 2))
    flat5 = np.flatnonzero(non_dc5)
    ord5 = flat5[np.argsort(p5.reshape(-1)[flat5])[::-1][:15]]
    top15_z5 = []
    for idx5 in ord5:
        eta = np.unravel_index(int(idx5), (5,) * 5)
        top15_z5.append({
            "eta": [int(v) for v in eta],
            "abs_F5_over_367": round(float(abs(F5[eta]) / 367.0), 5),
            "parseval_frac": round(float(e5_norm[eta] / e5_nondc_tot), 6),
        })

    return {
        "norms": norms,
        "keeps": keeps,
        "starts": starts,
        "marginals_y0_to_y4": marginals,
        "boundary_zeros_or_fours_count": {str(k): int(v) for k, v in sorted(boundary_count.items())},
        "border_depth_min_dist_to_edge": {str(k): int(v) for k, v in sorted(border_depth.items())},
        "l1_dist_to_center_22222": {str(k): int(v) for k, v in sorted(l1_center.items())},
        "sum_y_mod5": sum_mod5,
        "sum_y_mod7": sum_mod7,
        "box_reversal_overlap_of_367": int(rev_overlap),
        "box_signed_perm_stabilizer_extra": int(aut_box_hits),
        "box_signed_perm_best_nonid_overlap": int(best_nonid_perm_overlap),
        "fiber_occupancy_625_lines": fiber_hist,
        "fiber_pattern_counts": pattern_hist,
        "z5_pow5_dft": {
            "n_non_dc": 3124,
            "ipr_effective_modes": round(ipr5, 2),
            "k50": int(np.searchsorted(cs5, 0.50) + 1),
            "k80": int(np.searchsorted(cs5, 0.80) + 1),
            "k90": int(np.searchsorted(cs5, 0.90) + 1),
            "max_mode_frac": round(float(s5[0]), 6),
            "top15_modes": top15_z5,
        },
    }


def main():
    t0 = time.time()
    print(f"THETA(C7) = {THETA_1:.12f}")
    print("FHAT_1 =", [round(float(x), 8) for x in FHAT_1])

    pts_d1 = [(0,), (2,), (4,)]
    pts_d2 = find_canonical_d2_10()
    pts_d3 = load_d3_orbit("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt", orbit_idx=0)
    pts_d4 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", 4)
    pts_b5_IH, pts_b5_X = load_baseR5_sets()
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json") as f:
        pts_w55555 = [tuple(p) for p in json.load(f)["vertices"]]
    with open("/home/callard/shannon/research/03_charter_probes/stage24_direct/strike2_out.json") as f:
        s2 = json.load(f)
    lat5_info = next(x for x in s2["single_lattices"] if x["d"] == 5 and x["det"] == 315)
    pts_lat5, lat5_orient = build_lattice_pts(lat5_info["B"], 315)
    print(f"d=5 lattice 315 verified cleanly ({lat5_orient})")

    pts_d6_1108 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d6_WLxWL_1108.txt", 6)
    pts_d6_1109 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt", 6)
    pts_d7_seed = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", 7)
    pts_d7_mix = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4d_d7_full_mix3564_3426_3686.txt", 7
    )

    witnesses = [
        ("d1_3", pts_d1, 1),
        ("d2_10", pts_d2, 2),
        ("d3_33_orb0", pts_d3, 3),
        ("d4_108", pts_d4, 4),
        ("d5_baseR5_X_367", pts_b5_X, 5),
        ("d5_baseR5_IH_367", pts_b5_IH, 5),
        ("d5_W55555_367", pts_w55555, 5),
        ("d5_lattice_315", pts_lat5, 5),
        ("d6_WLxWL_1108", pts_d6_1108, 6),
        ("d6_full_1109", pts_d6_1109, 6),
        ("d7_seed_3686", pts_d7_seed, 7),
        ("d7_mix_3686", pts_d7_mix, 7),
    ]

    results = []
    for name, pts, d in witnesses:
        t_w = time.time()
        res = analyze_fourier(name, pts, d)
        results.append(res)
        c3_0 = res["c3_breakdown"]["0"]
        print(
            f"[{name:18s}] d={d} |S|={res['size']:4d} rate={res['rate']:.6f} "
            f"|S|/th^d={res['ratio_to_theta_d']:.5f} Delta={res['delta_theta_defect']:.6f} "
            f"(err={res['defect_identity_err']:.1e}) "
            f"U_d_E%={100*c3_0['parseval_frac']:.2f}% (vs rand {100*c3_0['random_frac']:.2f}%, {c3_0['ratio_to_random']:.3f}x) "
            f"IPR={res['concentration']['ipr_effective_modes']} "
            f"[{time.time()-t_w:.2f}s]",
            flush=True,
        )

    print("\n=== d=5 Shell Comparison: baseR5_X_367 vs W55555_367 vs lattice_315 ===")
    d5_map = {r["name"]: r for r in results if r["d"] == 5}
    for nm in ("d5_baseR5_X_367", "d5_baseR5_IH_367", "d5_W55555_367", "d5_lattice_315"):
        r = d5_map[nm]
        print(f"  {nm} (Delta={r['delta_theta_defect']:.6f}, vs flat={r['ud_suppression_vs_flat']:.4f}x):")
        for sh in r["ud_shells"][:10]:
            print(
                f"    {sh['shell']:8s} n={sh['n_modes']:4d} fhat={sh['fhat_weight']:7.3f} "
                f"E={sh['parseval_E']:.5f} D={sh['defect_contrib']:.6f} "
                f"({100*sh['defect_share']:5.2f}%) E/flat={sh['E_ratio_to_flat']:6.3f}x"
            )

    print("\n=== W55555_367 Box Geometry in {0..4}^5 ===")
    box_info = analyze_w55555_box(pts_w55555)
    print("  marginals:", box_info["marginals_y0_to_y4"])
    print("  boundary {0,4} counts per point:", box_info["boundary_zeros_or_fours_count"])
    print("  sum(y) mod 5:", box_info["sum_y_mod5"])
    print("  sum(y) mod 7:", box_info["sum_y_mod7"])
    print("  box reversal overlap:", box_info["box_reversal_overlap_of_367"],
          "signed_perm_stab_extra:", box_info["box_signed_perm_stabilizer_extra"],
          "best_nonid_ov:", box_info["box_signed_perm_best_nonid_overlap"])
    print("  fiber occupancy:", box_info["fiber_occupancy_625_lines"])
    print("  fiber patterns axis 0:", box_info["fiber_pattern_counts"]["axis_0"])
    print("  Z_5^5 DFT:", {k: v for k, v in box_info["z5_pow5_dft"].items() if k != "top15_modes"})

    out = {
        "theta_1": THETA_1,
        "fhat_1": [float(x) for x in FHAT_1],
        "witnesses": results,
        "w55555_box_anatomy": box_info,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    out_path = "/home/callard/shannon/research/03_charter_probes/charter_p1/anatomy_c7_ladder.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved -> {out_path} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
