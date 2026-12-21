#!/usr/bin/env python3
"""Exact gadget utilities for qd-p3-w02 (multi-layer / generalized Gao blow-ups).

All arithmetic is exact integer arithmetic on Z7^d; no floating point is used for
any independence / profile / block-separation decision.
"""
from __future__ import annotations
import itertools
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
OFF5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)  # (243,5)
OFF5L = [tuple(int(v) for v in r) for r in OFF5]


def T(pts):
    """List of integer tuples."""
    return [tuple(int(v) for v in p) for p in pts]


def cyc_diff(a, b):
    """Coordinatewise cyclic distance in Z7^d (0..3)."""
    d = (int(a) - int(b)) % 7
    return d if d <= 3 else 7 - d


def confusable(a, b, d=None):
    if d is None:
        d = len(a)
    for i in range(d):
        x = (int(a[i]) - int(b[i])) % 7
        if x > 3:
            x = 7 - x
        if x > 1:
            return False
    return True


def cross_conflicts(A, B, d=None):
    """Exact count of confusable pairs between lists A and B (small sets only)."""
    if d is None:
        d = len(A[0]) if A else len(B[0])
    n = 0
    for a in A:
        for b in B:
            if confusable(a, b, d):
                n += 1
    return n


def is_independent(pts, d=None):
    pts = T(pts)
    if d is None:
        d = len(pts[0]) if pts else 0
    n = len(pts)
    for i in range(n):
        for j in range(i + 1, n):
            if confusable(pts[i], pts[j], d):
                return False
    return True


def encode5(pts):
    """Z7^5 -> integer index 0..16806 (little-endian base 7)."""
    idx = []
    for p in pts:
        v = 0
        for c in p:
            v = v * 7 + int(c)
        idx.append(v)
    return idx


def decode5(v):
    p = []
    for _ in range(5):
        p.append(v % 7)
        v //= 7
    return tuple(reversed(p))


def neighborhood5(pts, closed=True):
    """Boolean array (7^5,) of the closed (closed=True) or open neighborhood."""
    pts = T(pts)
    if closed:
        offsets = [tuple(o) for o in itertools.product((-1, 0, 1), repeat=5)]
    else:
        offsets = [tuple(o) for o in itertools.product((-1, 0, 1), repeat=5)
                   if any(x != 0 for x in o)]
    mask = np.zeros(7 ** 5, dtype=bool)
    arr = np.array(pts, dtype=np.int64).reshape(-1, 5) if pts else np.zeros((0, 5), dtype=np.int64)
    for off in offsets:
        sh = (arr + np.array(off, dtype=np.int64)) % 7
        idx = np.zeros(len(arr), dtype=np.int64)
        for c in range(5):
            idx = idx * 7 + sh[:, c]
        mask[idx] = True
    return mask


def set_to_mask5(pts):
    m = np.zeros(7 ** 5, dtype=bool)
    arr = T(pts)
    if arr:
        idx = np.zeros(len(arr), dtype=np.int64)
        for c in range(5):
            idx = idx * 7 + np.array([p[c] for p in arr], dtype=np.int64)
        m[idx] = True
    return m


def conj(a, b):
    """Cyclic addition a+b in Z7^5."""
    return tuple((int(x) + int(y)) % 7 for x, y in zip(a, b))


def gao_profile(L, R):
    aL, tL, sL, oL, hL, vL = L
    aR, tR, sR, oR, hR, vR = R
    return (
        (aL - tL) * (aR - tR) + tL * sR + sL * tR,
        tL * oR + oL * tR,
        sL * sR,
        oL * oR + (hL + vL) * (hR + vR),
        hL * oR + oL * vR,
        vL * oR + oL * hR,
    )


def het_profile(L, R, params):
    """Theorem 1 heterogeneous profile update.

    params = ((j0, o0, h0, v0), (jH, qH), (jV, qV)).
    """
    (j0, o0, h0, v0), (jH, qH), (jV, qV) = params
    aL, tL, sL, oL, hL, vL = L
    aR, tR, sR, oR, hR, vR = R
    return (
        (aL - tL) * (aR - tR) + tL * sR + sL * tR,
        tL * oR + oL * tR,
        j0 * oR + jH * hR + jV * vR,
        o0 * oR + qH * hR + qV * vR,
        h0 * oR + (jV - qV) * vR,
        v0 * oR + (jH - qH) * hR,
    )


def rev(p):
    a, t, s, o, h, v = p
    return (a, t, s, o, v, h)


def load_w07_gadget():
    raw = json.loads((ROOT / "input_w07_gadget.json").read_text())
    return {
        "name": "w07_seed_gadget",
        "I": T(raw["I"]), "R": T(raw["R"]), "Q": T(raw["Q"]),
        "PH": T(raw["P_H"]), "PV": T(raw["P_V"]),
        "X": T(raw["X"]), "X0": T(raw["X0"]), "XH": T(raw["XH"]), "XV": T(raw["XV"]),
        "raw": raw,
    }


def load_canonical_gadget():
    raw = json.loads((ROOT / "input_w09_base_data.json").read_text())
    g = {
        "name": "canonical_PS_gadget",
        "I": T(raw["canonical_PS_I5"]),
        "R": T(raw["R5_centers"]),
        "PH": T(raw["PH5"]), "PV": T(raw["PV5"]),
        "X": T(raw["X5"]),
        "X0": T(raw["X05"]), "XH": T(raw["XH5"]), "XV": T(raw["XV5"]),
        "pairs": [(T([p["center"]])[0], T([p["private_neighbor"]])[0]) for p in raw["private_pairs"]],
        "raw": raw,
    }
    g["Q"] = T([p[1] for p in g["pairs"]])
    return g


def verify_gadget(g, verbose=True):
    """Exact verification of the six Gao-gadget axioms and the profile."""
    d = 5
    I, R, Q, PH, PV, X = g["I"], g["R"], g["Q"], g["PH"], g["PV"], g["X"]
    X0, XH, XV = g["X0"], g["XH"], g["XV"]
    chec = {}
    chec["I_independent"] = is_independent(I, d)
    chec["PH_independent"] = is_independent(PH, d)
    chec["PV_independent"] = is_independent(PV, d)
    chec["X_independent"] = is_independent(X, d)
    # private pairs: every q in Q has N(q) cap I == {r}, and (r,q) are endpoint-disjoint
    S_I = set(I)
    pairs = []
    ok_private = True
    for r, q in zip(R, Q):
        assert r in S_I and q not in S_I
        nb = []
        for off in OFF5L:
            v = tuple((q[i] + off[i]) % 7 for i in range(5))
            if v in S_I:
                nb.append(v)
        if nb != [r]:
            ok_private = False
        pairs.append((r, q))
    chec["private_pairs_exact"] = ok_private
    chec["R_equals_centers"] = set(R) == set(r for r, _ in pairs)
    chec["R_subset_I"] = set(R) <= S_I
    chec["Q_disjoint_I"] = set(Q).isdisjoint(S_I)
    chec["R_Q_disjoint"] = set(R).isdisjoint(set(Q))
    # transversals: complementary transversals of the pairs
    comp = all(((r in PH and q in PV) or (q in PH and r in PV)) and
               (r in PH) != (q in PH) for r, q in pairs)
    chec["transversals_complementary"] = comp
    chec["PH_PV_sizes"] = (len(PH), len(PV))
    chec["PH_PV_union_eq_RQ"] = (set(PH) | set(PV)) == (set(R) | set(Q))
    chec["PH_PV_disjoint"] = set(PH).isdisjoint(set(PV))
    # auxiliary partition
    NPH = neighborhood5(PH, closed=True)
    NPV = neighborhood5(PV, closed=True)
    Z = NPH & NPV
    chec["X_avoids_Z"] = not any(Z[int(x[0]) * 7**4 + int(x[1]) * 7**3 + int(x[2]) * 7**2 + int(x[3]) * 7 + int(x[4])] for x in X)
    # recompute X0/XH/XV from X and transversals
    def _nbr(mask, pts):
        return [p for p in pts if mask[int(p[0]) * 7**4 + int(p[1]) * 7**3 + int(p[2]) * 7**2 + int(p[3]) * 7 + int(p[4])]]
    rX0 = [p for p in X if not NPH[int(p[0]) * 7**4 + int(p[1]) * 7**3 + int(p[2]) * 7**2 + int(p[3]) * 7 + int(p[4])] and not NPV[int(p[0]) * 7**4 + int(p[1]) * 7**3 + int(p[2]) * 7**2 + int(p[3]) * 7 + int(p[4])]]
    rXH = _nbr(NPH, X)
    rXV = _nbr(NPV, X)
    chec["X0_matches"] = set(rX0) == set(X0)
    chec["XH_matches"] = set(rXH) == set(XH)
    chec["XV_matches"] = set(rXV) == set(XV)
    chec["X_partition"] = set(X0) | set(XH) | set(XV) == set(X) and len(X0) + len(XH) + len(XV) == len(X)
    prof = (len(I), len(R), len(X), len(X0), len(XH), len(XV))
    chec["profile"] = list(prof)
    chec["all_ok"] = all(v is True for k, v in chec.items() if isinstance(v, bool)) and \
        all(chec[k] for k in ("R_subset_I", "Q_disjoint_I", "R_Q_disjoint", "PH_PV_union_eq_RQ", "PH_PV_disjoint",
                              "X_avoids_Z", "X0_matches", "XH_matches", "XV_matches", "X_partition"))
    if verbose:
        for k, v in chec.items():
            print(f"  {k}: {v}")
    return prof, chec


def gao_block_certificate(g1, g2):
    """Exact certificate for the Gao binary product of two concrete gadgets.

    Returns the list of Cartesian blocks as (name, first_set, second_set);
    asserts factor independence and pairwise cross-separation exactly.
    """
    I1, R1, PH1, PV1 = g1["I"], g1["R"], g1["PH"], g1["PV"]
    I2, R2, PH2, PV2 = g2["I"], g2["R"], g2["PH"], g2["PV"]
    X0_1, XH1, XV1 = g1["X0"], g1["XH"], g1["XV"]
    X0_2, XH2, XV2 = g2["X0"], g2["XH"], g2["XV"]
    SR1 = set(R1)
    B1 = [x for x in I1 if x not in SR1]
    B2 = [x for x in I2 if x not in set(R2)]
    blocks = [
        ("B1xB2", B1, B2),
        ("R1xX2_0", R1, X0_2),
        ("PH1xX2_H", PH1, XH2),
        ("PV1xX2_V", PV1, XV2),
        ("X1_0xR2", X0_1, R2),
        ("X1_HxP2_V", XH1, PV2),
        ("X1_VxP2_H", XV1, PH2),
    ]
    # exact factor independence
    for name, A, C in blocks:
        assert is_independent(A, len(A[0])) and is_independent(C, len(C[0])), name
    # exact cross separation for every pair of blocks
    pair_ok = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok_first = cross_conflicts(Ai, Aj, len(Ai[0])) == 0
            ok_second = cross_conflicts(Ci, Cj, len(Ci[0])) == 0 if not ok_first else None
            assert ok_first or ok_second, (ni, nj)
            pair_ok.append((ni, nj, bool(ok_first), bool(ok_second) if ok_second is not None else False))
    blocksum = sum(len(A) * len(C) for _, A, C in blocks)
    return blocks, pair_ok, blocksum
