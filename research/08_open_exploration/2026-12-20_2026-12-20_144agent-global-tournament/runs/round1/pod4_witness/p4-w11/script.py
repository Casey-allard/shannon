#!/usr/bin/env python3
"""p4-w11: exact period-subgroup / Fourier analysis and new periodic coset-union codes.

Standalone deterministic script (stdlib + numpy).  Run:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
All coordinates are elements of F_7^d, represented by integers 0..6.
"""
import hashlib
import itertools
import json
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
POD = HERE.parent
DATA = POD / "data"
WIT = HERE / "witnesses"
WIT.mkdir(parents=True, exist_ok=True)
D8_FILES = {
    "d8_quotient_10633": DATA / "d8_quotient_10633.txt",
    "d8_stage21_12143": DATA / "d8_stage21_12143.txt",
    "d8_venn_12119": DATA / "d8_venn_12119.txt",
    "d8_WIT_STRIKE3_12111": DATA / "d8_WIT_STRIKE3_12111_coords.txt",
}
SEED_FILES = {
    4: DATA / "seed_d4_108.txt",
    5: DATA / "seed_d5_367.txt",
    6: DATA / "seed_d6_1109.txt",
}
RECORD_M = {4: 108, 5: 367, 6: 1109, 7: 3686, 8: 12143}


# ---------------------------------------------------------------------------
# basic parsing and exact independent-set verification
# ---------------------------------------------------------------------------
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_coords(path, d):
    pts = []
    raw_n = 0
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            raw_n += 1
            vals = [int(x) for x in s.split()]
            if len(vals) != d:
                raise ValueError(f"bad coordinate length in {path}: {len(vals)} != {d}")
            pts.append(tuple(vals))
    return pts, raw_n


def verify_points(pts, d):
    """Exact standalone verifier for C7^{boxtimes d}, using coordinate bitmasks."""
    M = len(pts)
    out_of_range = sum(1 for u in pts for x in u if x < 0 or x > 6)
    norm = [tuple(x % 7 for x in u) for u in pts]
    S = set(norm)
    unique = len(S)
    duplicates = M - unique
    # bit masks B[j][a] of vertices whose coordinate j equals a
    B = [[0] * 7 for _ in range(d)]
    for i, u in enumerate(norm):
        bit = 1 << i
        for j, a in enumerate(u):
            B[j][a] |= bit
    conflict_degree_sum = 0
    witness_pair = None
    for i, u in enumerate(norm):
        mask = (1 << M) - 1
        for j, a in enumerate(u):
            mask &= B[j][(a - 1) % 7] | B[j][a] | B[j][(a + 1) % 7]
        others = mask & ~(1 << i)
        c = others.bit_count()
        conflict_degree_sum += c
        if c and witness_pair is None:
            j = (others & -others).bit_length() - 1
            witness_pair = [list(u), list(norm[j])]
    conflicting_pairs = conflict_degree_sum // 2
    passed = (out_of_range == 0 and duplicates == 0 and conflicting_pairs == 0)
    return {
        "M": M,
        "d": d,
        "rate": round(float(M ** (1.0 / d)), 12) if M > 0 else 0.0,
        "parsed": M,
        "unique": unique,
        "duplicates": duplicates,
        "out_of_range": out_of_range,
        "conflicting_pairs": conflicting_pairs,
        "first_conflicting_pair": witness_pair,
        "pass": bool(passed),
    }


# ---------------------------------------------------------------------------
# finite-field linear algebra / translation periods
# ---------------------------------------------------------------------------
def rref_mod7(rows, d):
    A = [[int(x) % 7 for x in row] for row in rows]
    m = len(A)
    r = 0
    piv = []
    for c in range(d):
        p = next((i for i in range(r, m) if A[i][c]), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        inv = pow(A[r][c], -1, 7)
        A[r] = [(x * inv) % 7 for x in A[r]]
        for i in range(m):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][j] - f * A[r][j]) % 7 for j in range(d)]
        piv.append(c)
        r += 1
        if r == m:
            break
    return A[:r], piv


def rank_mod7_rows(rows, max_rank=None):
    """Incremental F7 rank.  Stops early once max_rank is reached."""
    basis = []
    pivots = []
    for row in rows:
        v = [int(x) % 7 for x in row]
        for b, p in zip(basis, pivots):
            if v[p]:
                f = v[p]
                v = [(v[j] - f * b[j]) % 7 for j in range(len(v))]
        p = next((j for j, x in enumerate(v) if x), None)
        if p is not None:
            inv = pow(v[p], -1, 7)
            v = [(x * inv) % 7 for x in v]
            basis.append(v)
            pivots.append(p)
            if max_rank is not None and len(basis) >= max_rank:
                break
    return len(basis)


def find_translation_periods(pts, d):
    """Exact H = {t in F7^d : I+t = I}.

    Every period maps u0 to some v in I, hence t = v-u0.  Testing all distinct
    candidates from u0 is therefore exhaustive.
    """
    S = set(pts)
    M = len(pts)
    u0 = pts[0]
    cands = []
    seen = set()
    for v in pts:
        t = tuple((v[j] - u0[j]) % 7 for j in range(d))
        if t not in seen:
            seen.add(t)
            cands.append(t)
    # deterministic anchors for early rejection; every survivor gets full test
    anchors = pts[: min(M, 64)]
    periods = []
    for t in cands:
        ok = True
        for u in anchors:
            if tuple((u[j] + t[j]) % 7 for j in range(d)) not in S:
                ok = False
                break
        if ok:
            for u in pts:
                if tuple((u[j] + t[j]) % 7 for j in range(d)) not in S:
                    ok = False
                    break
        if ok:
            periods.append(t)
    Pset = set(periods)
    closed = all(tuple((a[j] + b[j]) % 7 for j in range(d)) in Pset
                 for a in periods for b in periods)
    basis, piv = rref_mod7(periods, d)
    rank = len(basis)
    order = len(periods)
    return {
        "candidate_count_from_u0": len(cands),
        "period_order": order,
        "rank": rank,
        "generator_basis_rref": [list(r) for r in basis],
        "pivot_columns_0based": piv,
        "closed_under_addition": bool(closed),
        "equals_generated_subgroup": bool(closed and order == 7 ** rank),
        "trivial": bool(order == 1),
        "quotient_total_cosets": 7 ** (d - rank),
        "occupied_cosets": (M // order) if order and M % order == 0 else None,
    }


# ---------------------------------------------------------------------------
# Fourier facts for the periodic 10633 code
# ---------------------------------------------------------------------------
def canonical_free_encoded(v, basis, piv, free):
    vv = list(v)
    for row, p in zip(basis, piv):
        f = vv[p] % 7
        if f:
            for j in range(len(vv)):
                vv[j] = (vv[j] - f * row[j]) % 7
    x = 0
    for j in free:
        x = x * 7 + vv[j]
    return x


def exact_fourier_10633(pts, d, period_info):
    basis = [tuple(r) for r in period_info["generator_basis_rref"]]
    piv = period_info["pivot_columns_0based"]
    rank = len(basis)
    free = [j for j in range(d) if j not in piv]
    m = d - rank
    N = 7 ** m
    cos = sorted({canonical_free_encoded(u, basis, piv, free) for u in pts})
    f = np.zeros(N, dtype=np.float64)
    for c in cos:
        f[c] = 1.0
    F = np.fft.fftn(f.reshape((7,) * m))
    mag = np.abs(F).ravel()
    # exact algebraic zero test: sum_c zeta^{<chi,c>} = 0 iff its seven
    # residue counts are all equal (minimal polynomial 1+X+...+X^6 of zeta_7).
    K = np.arange(N, dtype=np.int64)
    Kdig = np.zeros((N, m), dtype=np.int16)
    for i in range(m - 1, -1, -1):
        Kdig[:, i] = (K % 7).astype(np.int16)
        K //= 7
    R = np.zeros((len(cos), m), dtype=np.int16)
    for ii, c in enumerate(cos):
        x = c
        for i in range(m - 1, -1, -1):
            R[ii, i] = x % 7
            x //= 7
    counts = np.zeros((N, 7), dtype=np.int16)
    rowidx = np.arange(N)
    for ii in range(len(cos)):
        e = (Kdig @ R[ii]) % 7
        counts[rowidx, e] += 1
    exact_zero = np.all(counts == counts[:, :1], axis=1)
    support = ~exact_zero
    # physical characters chi in F7^d for supported frequency indices
    supK = Kdig[support]
    supchi = []
    for krow in supK:
        k = [int(x) for x in krow]
        kk = {free[i]: k[i] for i in range(m)}
        chi = [0] * d
        for j in free:
            chi[j] = kk[j]
        for row, p in zip(basis, piv):
            s = 0
            for j in free:
                s += row[j] * kk[j]
            chi[p] = (-s) % 7
        supchi.append(tuple(chi))
    supp_rank = rank_mod7_rows(supchi, max_rank=m)
    all_in_perp = all(
        sum(chi[j] * row[j] for j in range(d)) % 7 == 0
        for chi in supchi for row in basis
    )
    numeric_nz = mag > 1e-6
    mismatch = int((numeric_nz != support).sum())
    return {
        "method": "exact cyclotomic-residue zero test on quotient F7^{d-r}; FFT magnitudes are cross-checks only",
        "quotient_array_size": N,
        "occupied_cosets": len(cos),
        "exact_support_size": int(support.sum()),
        "equals_all_of_H_perp": bool(int(support.sum()) == N and all_in_perp),
        "H_perp_dimension": m,
        "exact_support_F7_rank": int(supp_rank),
        "rank_strictly_below_d": bool(supp_rank < d),
        "all_support_characters_annihilate_H": bool(all_in_perp),
        "numeric_threshold_1e-6_support_size": int(numeric_nz.sum()),
        "numeric_vs_exact_mismatches": mismatch,
        "min_nonzero_abs_coefficient_numeric": round(float(mag[support].min()), 12),
        "max_abs_coefficient_numeric": round(float(mag.max()), 12),
    }


# ---------------------------------------------------------------------------
# full d=8 Fourier statistics for the three aperiodic records
# ---------------------------------------------------------------------------
def full_fourier_stats(pts, d):
    M = len(pts)
    N = 7 ** d
    idx = np.array([sum(p[j] * 7 ** (d - 1 - j) for j in range(d)) for p in pts],
                   dtype=np.int64)
    arr = np.zeros(N, dtype=np.float64)
    arr[idx] = 1.0
    F = np.fft.fftn(arr.reshape((7,) * d))
    mag = np.abs(F).ravel()
    del F, arr
    support_count = int((mag > 1e-7).sum())
    top = np.argsort(-mag)[:50]

    def idx_to_digits(ids):
        ids = np.asarray(ids, dtype=np.int64).copy()
        digs = np.zeros((len(ids), d), dtype=np.int16)
        for j in range(d - 1, -1, -1):
            digs[:, j] = (ids % 7).astype(np.int16)
            ids //= 7
        return digs

    top_rank = rank_mod7_rows(idx_to_digits(top), max_rank=d)
    all_ids = np.arange(N, dtype=np.int64)
    digs = idx_to_digits(all_ids)
    b1mask = np.all((digs == 0) | (digs == 1) | (digs == 6), axis=1)
    del digs, all_ids
    b1ids = np.flatnonzero(b1mask)
    b1mag = mag[b1ids]
    b1_sel = b1ids[b1mag > 0.5]
    b1_rank = rank_mod7_rows(idx_to_digits(b1_sel), max_rank=d)
    b1_count = int(len(b1ids))
    b1_mass_rel_M2 = float((b1mag ** 2).sum() / (M ** 2))
    parseval_rel_err = float(abs((mag ** 2).sum() - N * M) / (N * M))
    out = {
        "M": M,
        "d": d,
        "fft_grid_size": N,
        "trivial_coefficient": round(float(mag[0]), 12),
        "full_support_numeric_count_tol1e-7": support_count,
        "top50_frequency_F7_rank": int(top_rank),
        "B1_shell_definition": "characters with every coordinate in {0,1,6}",
        "B1_shell_mode_count": b1_count,
        "B1_mass_sum_abshat2_over_M2": round(b1_mass_rel_M2, 12),
        "B1_heavy_modes_abshat_gt_0.5_count": int(len(b1_sel)),
        "B1_heavy_modes_F7_rank": int(b1_rank),
        "parseval_relative_error": parseval_rel_err,
        "label": "numerical FFT diagnostics; support count is thresholded, not an exact algebraic zero certificate",
    }
    del mag, b1mag
    return out


# ---------------------------------------------------------------------------
# new periodic / coset-union constructions
# ---------------------------------------------------------------------------
# Small base independent sets (verified in lines below before use)
BASE_D2 = [
    (0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
    (3, 5), (4, 1), (4, 3), (5, 6), (6, 4),
]
BASE_D3 = [
    (4, 6, 6), (2, 4, 2), (6, 2, 6), (3, 5, 4), (4, 1, 6), (5, 2, 2),
    (2, 1, 6), (1, 4, 4), (1, 1, 1), (5, 4, 0), (0, 3, 1), (1, 2, 4),
    (4, 6, 1), (0, 5, 0), (2, 6, 2), (1, 6, 5), (4, 4, 2), (5, 1, 4),
    (6, 0, 6), (6, 0, 1), (2, 6, 0), (0, 0, 3), (6, 5, 5), (1, 3, 6),
    (3, 0, 4), (6, 3, 4), (5, 6, 3), (3, 3, 5), (3, 4, 0), (0, 5, 2),
    (3, 1, 1), (3, 2, 3),
]
# quotient F7^3 = F7^5 / H5 independent set C5 of size 7
C5_FREE = [
    (0, 4, 4), (1, 1, 2), (1, 6, 3), (2, 3, 1),
    (5, 2, 5), (5, 5, 0), (6, 0, 6),
]


def check_H_avoids_D(basis, d):
    k = len(basis)
    for coeff in itertools.product(range(7), repeat=k):
        if not any(coeff):
            continue
        v = [0] * d
        for a, row in zip(coeff, basis):
            if a:
                for j in range(d):
                    v[j] = (v[j] + a * row[j]) % 7
        if all(x in (0, 1, 6) for x in v):
            return False
    return True


def load_seed(d):
    pts, _ = parse_coords(SEED_FILES[d], d)
    return pts


def lift_h2_k1(d, base_code):
    """H = span(1,0,...,0,2) supported on coords {0,d-1}; |H|=7.

    Quotient graph is C7^{boxtimes(d-2)} strong-product K7, so one quotient
    coordinate times any base code in the middle d-2 coordinates is independent.
    """
    assert d >= 3
    h = [0] * d
    h[0] = 1
    h[d - 1] = 2
    assert check_H_avoids_D([h], d), "H2 meets D"
    I = set()
    for b in base_code:
        assert len(b) == d - 2
        for a in range(7):
            u = [0] * d
            u[0] = a
            for i, val in enumerate(b):
                u[1 + i] = val % 7
            u[d - 1] = (2 * a) % 7
            I.add(tuple(u))
    return sorted(I), [h], 1


def lift_h5_k2(d, base_code):
    """H5=<[1,0,2,0,6,0..],[0,1,2,0,1,0..]> on coords 0..4; |H|=49.

    Quotient graph is G5 (Cayley on F7^3 with |S|=122) strong-product
    C7^{boxtimes(d-5)}.  C5_FREE x base_code is quotient-independent.
    """
    assert d >= 5
    h1 = [1, 0, 2, 0, 6] + [0] * (d - 5)
    h2 = [0, 1, 2, 0, 1] + [0] * (d - 5)
    assert check_H_avoids_D([h1, h2], d), "H5 meets D"
    I = set()
    for b in base_code:
        assert len(b) == d - 5
        for crep in C5_FREE:
            rep = [0] * d
            rep[2], rep[3], rep[4] = crep
            for i, val in enumerate(b):
                rep[5 + i] = val % 7
            for a in range(7):
                for bcoef in range(7):
                    u = [(rep[j] + a * h1[j] + bcoef * h2[j]) % 7 for j in range(d)]
                    I.add(tuple(u))
    return sorted(I), [h1, h2], 2


def lift_h4_k2_d4(base_code):
    """H4=<[1,0,1,2],[0,1,1,4]> on F7^4; quotient independent set of size 2."""
    d = 4
    h1 = [1, 0, 1, 2]
    h2 = [0, 1, 1, 4]
    assert check_H_avoids_D([h1, h2], d), "H4 meets D"
    # free coords are (2,3); quotient cosets (0,0) and (3,1) are nonadjacent
    creps = [(0, 0), (3, 1)]
    I = set()
    for crep in creps:
        rep = [0, 0, crep[0], crep[1]]
        for a in range(7):
            for bcoef in range(7):
                u = [(rep[j] + a * h1[j] + bcoef * h2[j]) % 7 for j in range(d)]
                I.add(tuple(u))
    return sorted(I), [h1, h2], 2


def build_new_witnesses():
    # verify the embedded small base codes first
    assert verify_points(BASE_D2, 2)["pass"] and len(set(BASE_D2)) == 10
    assert verify_points(BASE_D3, 3)["pass"] and len(set(BASE_D3)) == 32
    seed4 = load_seed(4)
    seed5 = load_seed(5)
    seed6 = load_seed(6)
    assert verify_points(seed4, 4)["pass"]
    assert verify_points(seed5, 5)["pass"]
    assert verify_points(seed6, 6)["pass"]

    specs = []
    # k=1 family
    specs.append((4, 1, BASE_D2, "h2_k1"))
    specs.append((5, 1, BASE_D3, "h2_k1"))
    specs.append((6, 1, seed4, "h2_k1"))
    specs.append((7, 1, seed5, "h2_k1"))
    specs.append((8, 1, seed6, "h2_k1"))
    # k=2 family
    specs.append((4, 2, [()], "h4_k2"))
    specs.append((5, 2, [()], "h5_k2"))
    specs.append((6, 2, [(0,), (2,), (4,)], "h5_k2"))
    specs.append((7, 2, BASE_D2, "h5_k2"))
    specs.append((8, 2, BASE_D3, "h5_k2"))

    out = []
    for d, k, base, fam in specs:
        if fam == "h2_k1":
            pts, H, kk = lift_h2_k1(d, base)
        elif fam == "h5_k2":
            pts, H, kk = lift_h5_k2(d, base)
        elif fam == "h4_k2":
            pts, H, kk = lift_h4_k2_d4(base)
        else:
            raise ValueError(fam)
        assert kk == k and len(H) == k
        ver = verify_points(pts, d)
        M = len(pts)
        # exact H-invariance check on the set
        Sset = set(pts)
        Hinv = True
        for row in H:
            for u in pts:
                if tuple((u[j] + row[j]) % 7 for j in range(d)) not in Sset:
                    Hinv = False
                    break
            if not Hinv:
                break
        # verify all cosets distinct / count
        occupied = M // (7 ** k) if M % (7 ** k) == 0 else None
        fname = f"p4w11_d{d}_k{k}_M{M}.txt"
        path = WIT / fname
        with open(path, "w", encoding="utf-8") as fh:
            for u in pts:
                fh.write(" ".join(map(str, u)) + "\n")
        out.append({
            "family": fam,
            "d": d,
            "k": k,
            "H_basis_rref": H,
            "H_avoids_D": True,
            "H_order": 7 ** k,
            "H_period_verified_on_witness": bool(Hinv),
            "occupied_quotient_cosets": occupied,
            "M": M,
            "rate_M_pow_1_over_d": round(float(M ** (1.0 / d)), 12),
            "record_M_at_d": RECORD_M[d],
            "beats_verified_record": bool(M > RECORD_M[d]),
            "Fourier_support_rank_bound": d - k,
            "Fourier_rank_bound_reason": "H-periodicity forces hat{1_I}(chi)=0 for chi not in H^perp; dim H^perp=d-k",
            "file": str(Path("witnesses") / fname),
            "sha256": sha256_file(path),
            "verification": ver,
        })
    return out


def main():
    result = {"agent": "p4-w11", "pod": "pod4_witness", "scope": "coset-union/periodic codes and translation-period analysis"}

    # ---------------- Part (a): staged d8 record analysis ----------------
    part_a = {"d8_records": {}}
    for name, path in D8_FILES.items():
        pts, raw_n = parse_coords(path, 8)
        ver = verify_points(pts, 8)
        per = find_translation_periods(pts, 8)
        entry = {
            "file": str(path),
            "sha256": sha256_file(path),
            "raw_noncomment_lines": raw_n,
            "verification": ver,
            "translation_period_subgroup": per,
        }
        part_a["d8_records"][name] = entry

    qinfo = part_a["d8_records"]["d8_quotient_10633"]
    pts10633, _ = parse_coords(D8_FILES["d8_quotient_10633"], 8)
    qinfo["fourier_exact"] = exact_fourier_10633(pts10633, 8, qinfo["translation_period_subgroup"])
    # explicit finite-field dual rank statement
    qinfo["fourier_exact"]["d_minus_rank_H"] = 8 - qinfo["translation_period_subgroup"]["rank"]
    qinfo["fourier_exact"]["rank_leq_6_lt_8"] = bool(
        qinfo["fourier_exact"]["exact_support_F7_rank"]
        <= 8 - qinfo["translation_period_subgroup"]["rank"]
        < 8
    )

    # full FFT diagnostics for the three aperiodic d8 records
    for name in ["d8_stage21_12143", "d8_venn_12119", "d8_WIT_STRIKE3_12111"]:
        pts, _ = parse_coords(D8_FILES[name], 8)
        part_a["d8_records"][name]["fourier_numeric"] = full_fourier_stats(pts, 8)
    part_a["prior_art_note"] = (
        "d8_quotient_10633 is periodic with exact H order 49 (rank 2), 217 occupied cosets "
        "out of 7^6=117649, and hatx supported on exactly all of H^perp (rank 6 < 8). "
        "The three verified high records 12143/12119/12111 have trivial translation period."
    )
    result["part_a"] = part_a

    # ---------------- Part (b): new periodic witnesses ----------------
    new_w = build_new_witnesses()
    part_b = {
        "constructions": new_w,
        "best_by_d": {},
        "summary": (
            "All witnesses are union-of-cosets I = C+H with H linear and H cap D = empty; "
            "exact bitmask verification gives zero conflicting pairs for every lifted set. "
            "No new witness beats the overall staged records (108,367,1109,3686,12143). "
            "The d=8 k=2 witness M=10976 improves the prior periodic d8_quotient_10633 (10633) by +343."
        ),
    }
    for d in [4, 5, 6, 7, 8]:
        cand = [w for w in new_w if w["d"] == d]
        best = max(cand, key=lambda w: w["M"])
        part_b["best_by_d"][str(d)] = {
            "M": best["M"],
            "rate": best["rate_M_pow_1_over_d"],
            "k": best["k"],
            "H_basis_rref": best["H_basis_rref"],
            "record_M": RECORD_M[d],
            "beats_record": best["beats_verified_record"],
            "file": best["file"],
        }
    result["part_b"] = part_b

    # write manifest of witnesses
    manifest = {
        "witnesses": [
            {k: w[k] for k in ["family", "d", "k", "M", "rate_M_pow_1_over_d", "H_basis_rref",
                               "H_period_verified_on_witness", "Fourier_support_rank_bound",
                               "file", "sha256"]}
            for w in new_w
        ]
    }
    with open(WIT / "manifest.json", "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2, sort_keys=True)

    # remove ephemeral helper outputs if any are in this directory
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
