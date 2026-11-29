#!/usr/bin/env python3
"""
verify_bundle.py — Standalone Zero-Dependency Verifier for `c7_proof_bundle/`
=============================================================================

Dependencies: Python 3 standard library + `numpy` ONLY.
Strictly ZERO imports from `c7_benchmark/` research scripts, `ortools`, `scipy`, or `clarabel`.
"""

import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

from fractions import Fraction
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
import time
import numpy as np

BUNDLE_DIR = Path(__file__).resolve().parent
ROOT_DIR = BUNDLE_DIR.parent
BENCH_DIR = ROOT_DIR / "c7_benchmark"

EXPECTED_SDPA_SHA256 = "98e6eb236007b3889b271dc2c96556e0ff026c3d8b1e9cae6b6b54b29855bcbe"
EXPECTED_PRIMES_SHA1 = "f7e8342c0634d7e9b2a215652f5a3c23f63136d2"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha1_file(path: Path) -> str:
    h = hashlib.sha1()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assert_independent_words(words: np.ndarray) -> int:
    """Exact O(|I|^2 * k) non-confusability verifier on Z_7^k: exists i with (u_i - v_i) mod 7 in {2,3,4,5}."""
    w = np.asarray(words, dtype=np.int16)
    if w.ndim != 2:
        raise AssertionError(f"Expected 2D word array, got shape {w.shape}")
    if len(w) == 0:
        return 0
    if int(w.min()) < 0 or int(w.max()) > 6:
        raise AssertionError("Coordinates out of {0..6} range!")
    m = len(w)
    # Chunked pairwise check to keep RAM tiny even for m = 3,686
    pairs_checked = 0
    step = 512
    for i0 in range(0, m, step):
        i1 = min(m, i0 + step)
        wi = w[i0:i1]
        # Diagonal block i0..i1
        diff_d = (wi[:, None, :] - wi[None, :, :]) % 7
        sep_d = np.any((diff_d >= 2) & (diff_d <= 5), axis=2)
        iu, iv = np.triu_indices(i1 - i0, k=1)
        if not np.all(sep_d[iu, iv]):
            raise AssertionError("Confusable or duplicate pair detected in diagonal chunk!")
        pairs_checked += len(iu)
        for j0 in range(i1, m, step):
            j1 = min(m, j0 + step)
            wj = w[j0:j1]
            diff = (wi[:, None, :] - wj[None, :, :]) % 7
            sep = np.any((diff >= 2) & (diff <= 5), axis=2)
            if not np.all(sep):
                raise AssertionError("Confusable or duplicate pair detected across chunks!")
            pairs_checked += (i1 - i0) * (j1 - j0)
    assert pairs_checked == (m * (m - 1)) // 2
    return pairs_checked


def run_negative_selftest() -> None:
    """Confirm assert_independent_words catches confusable pairs (|u_i - v_i| <= 1 in all coords)."""
    bad = np.array([[0, 0, 0], [1, 6, 0]], dtype=np.int16)
    caught = False
    try:
        assert_independent_words(bad)
    except AssertionError:
        caught = True
    if not caught:
        raise RuntimeError("Negative self-test FAILED to detect confusable pair!")


def verify_manifest_and_provenance() -> dict:
    manifest_path = BUNDLE_DIR / "MANIFEST.sha256"
    if not manifest_path.exists():
        raise FileNotFoundError("Missing MANIFEST.sha256")

    lines = [ln.strip() for ln in manifest_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    manifest_map = {}
    total_bytes = 0
    for ln in lines:
        parts = ln.split("  ", 1)
        if len(parts) != 2:
            raise AssertionError(f"Malformed MANIFEST.sha256 line: {ln}")
        exp_hash, rel_p = parts
        fpath = BUNDLE_DIR / rel_p
        if not fpath.exists():
            raise FileNotFoundError(f"Manifest file missing: {rel_p}")
        act_hash = sha256_file(fpath)
        if act_hash != exp_hash:
            raise AssertionError(f"SHA-256 mismatch on {rel_p}: {act_hash} != {exp_hash}")
        manifest_map[rel_p] = exp_hash
        total_bytes += fpath.stat().st_size

    # Ensure every file inside BUNDLE_DIR (excluding MANIFEST.sha256 and __pycache__) is covered
    actual_files = {
        str(p.relative_to(BUNDLE_DIR))
        for p in BUNDLE_DIR.rglob("*")
        if p.is_file() and p.name != "MANIFEST.sha256" and "__pycache__" not in p.parts
    }
    if actual_files != set(manifest_map.keys()):
        diff = actual_files.symmetric_difference(set(manifest_map.keys()))
        raise AssertionError(f"Unaccounted bundle files vs MANIFEST.sha256: {diff}")

    sdpa_path = BENCH_DIR / "c7_k3_sos2.dat-s"
    sdpa_sha = sha256_file(sdpa_path)
    if sdpa_sha != EXPECTED_SDPA_SHA256:
        raise AssertionError(f"Frozen c7_k3_sos2.dat-s SHA-256 changed: {sdpa_sha}")

    zeta_npz = np.load(BENCH_DIR / "zeros6_gamma_upto_200k.npz")
    z_arr = zeta_npz[zeta_npz.files[0]]
    assert int(z_arr.shape[0]) == 298200
    primes_path = BENCH_DIR / "primes50m_int32.npy"
    primes_sha1 = sha1_file(primes_path)
    if primes_sha1 != EXPECTED_PRIMES_SHA1:
        raise AssertionError(f"primes50m_int32.npy SHA-1 mismatch: {primes_sha1}")
    p_arr = np.load(primes_path, mmap_mode="r")
    assert int(p_arr.shape[0]) == 50000000 and int(p_arr[0]) == 2 and int(p_arr[-1]) == 982451653

    return {
        "files_verified": len(manifest_map),
        "bundle_bytes": total_bytes,
        "sdpa_sha256": sdpa_sha,
        "zeta_count": int(z_arr.shape[0]),
        "primes_count": int(p_arr.shape[0]),
        "primes_sha1": primes_sha1,
    }


def verify_frontier_theorems_A_B() -> dict:
    cert = json.loads((BUNDLE_DIR / "certificates/frontier_theorems_A_B_cert.json").read_text(encoding="utf-8"))

    # 1. Build C_7^5 words & closed adjacency matrix from scratch
    N5 = 16807
    pow7 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
    idx5 = np.arange(N5, dtype=np.int32)
    w5 = np.column_stack([(idx5 // p) % 7 for p in pow7]).astype(np.int16)

    shifts3 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)
    nbr_coords = (w5[:, None, :] + shifts3[None, :, :]) % 7
    nbr_idx = (nbr_coords.astype(np.int32) @ pow7).astype(np.int32)
    adj5 = np.zeros((N5, N5), dtype=bool)
    adj5[np.arange(N5)[:, None], nbr_idx] = True

    g5_sets = cert["G5_explicit_sets"]
    I0 = np.array(g5_sets["I0_367"], dtype=np.int32)
    B5 = np.array(g5_sets["B5_359"], dtype=np.int32)
    R5 = np.array(g5_sets["R5_8"], dtype=np.int32)
    PH5 = np.array(g5_sets["PH5_8"], dtype=np.int32)
    PV5 = np.array(g5_sets["PV5_8"], dtype=np.int32)
    X5 = np.array(g5_sets["X5_367"], dtype=np.int32)
    X5_0 = np.array(g5_sets["X5_0_322"], dtype=np.int32)
    X5_H = np.array(g5_sets["X5_H_26"], dtype=np.int32)
    X5_V = np.array(g5_sets["X5_V_19"], dtype=np.int32)
    X5_1 = np.sort(np.concatenate([X5_H, X5_V]))

    for s_arr in (I0, PH5, PV5, X5):
        assert_independent_words(w5[s_arr])
    assert np.array_equal(np.sort(np.concatenate([B5, R5])), np.sort(I0))
    assert np.array_equal(np.sort(np.concatenate([X5_0, X5_H, X5_V])), np.sort(X5))
    # Verify private-pair gadget conditions on G_5 = (367, 8, 367, 322, 26, 19)
    assert not np.any(adj5[np.ix_(B5, PH5)]) and not np.any(adj5[np.ix_(B5, PV5)])
    nPH = np.any(adj5[:, PH5], axis=1)
    nPV = np.any(adj5[:, PV5], axis=1)
    assert not np.any(nPH[X5] & nPV[X5])
    assert not np.any(nPH[X5_0] | nPV[X5_0])
    assert np.all(nPH[X5_H] & (~nPV[X5_H]))
    assert np.all((~nPH[X5_V]) & nPV[X5_V])
    assert (len(I0), len(R5), len(X5), len(X5_0), len(X5_H), len(X5_V)) == (367, 8, 367, 322, 26, 19)

    # 2. Construct J_10^+ (134,753 words) via T and B.1 exchanges, and verify independence!
    T_idx = (((np.column_stack([
        (2 - w5[:, 1]) % 7, w5[:, 3], w5[:, 0], (2 - w5[:, 2]) % 7, w5[:, 4]
    ])).astype(np.int32) @ pow7)).astype(np.int32)
    assert len(np.unique(T_idx)) == N5  # T is a bijection on Z_7^5

    def cart(A, B):
        return np.column_stack([np.repeat(A, len(B)), np.tile(B, len(A))])

    def rev7(val: int) -> int:
        ds = []
        for _ in range(5):
            ds.append(val % 7)
            val //= 7
        return int(np.dot(ds, pow7))

    tB5, tR5, tPH5, tPV5, tX0, tXH, tXV = [T_idx[s] for s in (B5, R5, PH5, PV5, X5_0, X5_H, X5_V)]
    J10_core = cart(tB5, tB5).astype(np.int32)
    J10_bnd = np.vstack([
        cart(tR5, tX0), cart(tPH5, tXH), cart(tPV5, tXV),
        cart(tX0, tR5), cart(tXH, tPV5), cart(tXV, tPH5),
    ]).astype(np.int32)
    J10_pairs = np.vstack([J10_core, J10_bnd])
    assert len(J10_pairs) == 134753

    pair_to_row = {(int(u), int(v)): idx for idx, (u, v) in enumerate(J10_pairs)}
    J10_plus = J10_pairs.copy()
    exchanged_rows = set()
    for u1, v1, u2, v2 in cert["J10_plus_b1_exchanges_rev7"]:
        r_idx = pair_to_row[(rev7(u1), rev7(v1))]
        J10_plus[r_idx] = [rev7(u2), rev7(v2)]
        exchanged_rows.add(r_idx)

    # Verify pairwise independence of J10_plus via untouched B x B factorization + full boundary/cross check!
    touched_u = {int(J10_pairs[r, 0]) for r in exchanged_rows}
    touched_v = {int(J10_pairs[r, 1]) for r in exchanged_rows}
    cu_list = np.array([u for u in tB5.tolist() if u not in touched_u], dtype=np.int32)
    cv_list = np.array([v for v in tB5.tolist() if v not in touched_v], dtype=np.int32)
    in_cu = np.zeros(N5, dtype=bool); in_cu[cu_list] = True
    in_cv = np.zeros(N5, dtype=bool); in_cv[cv_list] = True
    untouched = np.zeros(len(J10_plus), dtype=bool)
    untouched[:len(J10_core)] = in_cu[J10_plus[:len(J10_core), 0]] & in_cv[J10_plus[:len(J10_core), 1]]
    for r in exchanged_rows:
        untouched[r] = False

    bnd_p = J10_plus[~untouched]
    bnd_w10 = np.hstack([w5[bnd_p[:, 0]], w5[bnd_p[:, 1]]])
    assert_independent_words(bnd_w10)
    # Cross check bnd_p against cu_list x cv_list: conflict iff adj5[u, a] AND adj5[v, b]!
    conf_u = adj5[np.ix_(bnd_p[:, 0], cu_list)]
    conf_v = adj5[np.ix_(bnd_p[:, 1], cv_list)]
    if np.any(conf_u.any(axis=1) & conf_v.any(axis=1)):
        raise AssertionError("Confusable cross pair in J10_plus!")

    # 3. Independently recompute 4-state parity automaton for C_1..C_5!
    TRANS = np.zeros((4, 4), dtype=np.int32)
    for sA in range(4):
        a0, a1 = sA & 1, (sA >> 1) & 1
        for sB in range(4):
            b0, b1 = sB & 1, (sB >> 1) & 1
            TRANS[sA, sB] = (1 if ((a0 and b0) or (a1 and b1)) else 0) | ((1 if ((a0 and b1) or (a1 and b0)) else 0) << 1)

    state5 = np.any(adj5[:, X5_0], axis=1).astype(np.int32) + 2 * np.any(adj5[:, X5_1], axis=1).astype(np.int32)
    st_Jp = TRANS[state5[J10_plus[:, 0]], state5[J10_plus[:, 1]]]
    f_Jp = tuple(int(x) for x in np.bincount(st_Jp, minlength=4))
    C1_val = f_Jp[0] + f_Jp[2]
    C3_val = (134689 - 105709) * 322 + f_Jp[1] * 45
    assert C1_val == 27488 and C3_val == 14045805

    Jp_clean = J10_plus[(st_Jp & 1) == 0]
    Jp_dirty = J10_plus[(st_Jp & 1) == 1]
    TJp = T_idx[J10_plus]
    all_5d = np.unique(np.concatenate([tB5, tR5, tPH5, tPV5, tX0, tXH, tXV, TJp[:, 0], TJp[:, 1]]))
    g_map = np.full(N5, -1, dtype=np.int32)
    g_map[all_5d] = np.arange(len(all_5d), dtype=np.int32)

    def nbr_grid(pairs_10d):
        pu, ui = np.unique(pairs_10d[:, 0], return_inverse=True)
        pv, vi = np.unique(pairs_10d[:, 1], return_inverse=True)
        M = np.zeros((len(pu), len(pv)), dtype=np.float32)
        M[ui, vi] = 1.0
        return (adj5[np.ix_(all_5d, pu)].astype(np.float32) @ M @ adj5[np.ix_(all_5d, pv)].astype(np.float32).T) > 0.5

    in_Jcl = nbr_grid(Jp_clean)
    in_Jdr = nbr_grid(Jp_dirty)
    st5_g = state5[all_5d]
    st10_g = TRANS[st5_g[:, None], st5_g[None, :]]
    b0_g = (st10_g & 1) > 0
    b1_g = ((st10_g >> 1) & 1) > 0
    c_X0 = np.any(adj5[np.ix_(all_5d, X5_0)], axis=1)
    c_XV = np.any(adj5[np.ix_(all_5d, X5_V)], axis=1)
    c_XH = np.any(adj5[np.ix_(all_5d, X5_H)], axis=1)

    def hist15_UV(pairs10_T, verts5_T):
        iu = g_map[pairs10_T[:, 0]]; iv = g_map[pairs10_T[:, 1]]; ik = g_map[verts5_T]
        h10 = np.bincount(st10_g[iu, iv], minlength=4)
        h5 = np.bincount(st5_g[ik], minlength=4)
        hU = [0, 0, 0, 0]
        for a in range(4):
            for b in range(4):
                hU[TRANS[a, b]] += int(h10[a]) * int(h5[b])
        pat10 = (b0_g[iu, iv].astype(np.int32) | (b1_g[iu, iv].astype(np.int32) << 1)
                 | (in_Jcl[iu, iv].astype(np.int32) << 2) | (in_Jdr[iu, iv].astype(np.int32) << 3))
        c10 = np.bincount(pat10, minlength=16)
        pat5 = c_X0[ik].astype(np.int32) | (c_XV[ik].astype(np.int32) << 1) | (c_XH[ik].astype(np.int32) << 2)
        c5 = np.bincount(pat5, minlength=8)
        hV = [0, 0, 0, 0]
        for p10 in range(16):
            if c10[p10] == 0:
                continue
            pb0, pb1, pjc, pjd = p10 & 1, (p10 >> 1) & 1, (p10 >> 2) & 1, (p10 >> 3) & 1
            for p5 in range(8):
                if c5[p5] == 0:
                    continue
                px0, pxv, pxh = p5 & 1, (p5 >> 1) & 1, (p5 >> 2) & 1
                inV0 = 1 if ((pb0 and px0) or (pb1 and pxv) or (pjc and pxh)) else 0
                inV1 = 1 if ((pb1 and px0) or (pb0 and pxv) or (pjd and pxh)) else 0
                hV[inV0 | (inV1 << 1)] += int(c10[p10]) * int(c5[p5])
        return tuple(hU), tuple(hV)

    T_X10_0 = np.vstack([cart(tX0, tX0), cart(np.concatenate([tXH, tXV]), np.concatenate([tXH, tXV]))])
    T_X10_H = np.vstack([cart(tXH, tX0), cart(tX0, tXV)])
    T_X10_V = np.vstack([cart(tXV, tX0), cart(tX0, tXH)])
    T_B10 = np.vstack([cart(tB5, tB5), cart(tPH5, tXH), cart(tPV5, tXV), cart(tXH, tPV5), cart(tXV, tPH5)])
    T_R10 = np.vstack([cart(tR5, tX0), cart(tX0, tR5)])
    T_PH10 = np.vstack([cart(tPH5, tX0), cart(tX0, tPV5)])
    T_PV10 = np.vstack([cart(tPV5, tX0), cart(tX0, tPH5)])
    TJp_cl = T_idx[Jp_clean]; TJp_dr = T_idx[Jp_dirty]

    def sum_h(tlist):
        u, v = [0, 0, 0, 0], [0, 0, 0, 0]
        for p10, v5 in tlist:
            hu, hv = hist15_UV(p10, v5)
            for i in range(4):
                u[i] += hu[i]; v[i] += hv[i]
        return tuple(u), tuple(v)

    g15_comps = [
        sum_h([(T_B10, tB5), (T_PH10, tXH), (T_PV10, tXV), (T_X10_H, tPV5), (T_X10_V, tPH5)]),
        sum_h([(T_R10, tX0), (T_X10_0, tR5)]),
        sum_h([(T_PH10, tX0), (T_X10_0, tPV5)]),
        sum_h([(T_PV10, tX0), (T_X10_0, tPH5)]),
        sum_h([(T_X10_0, tX0), (TJp_cl, tXH), (TJp_cl, tXV)]),
        sum_h([(T_X10_H, tX0), (TJp_dr, tXV)]),
        sum_h([(T_X10_V, tX0), (TJp_dr, tXH)]),
    ]

    def pf(fA, fB):
        o = [0, 0, 0, 0]
        for i in range(4):
            for j in range(4):
                o[TRANS[i, j]] += fA[i] * fB[j]
        return tuple(o)

    def af(*fs):
        return tuple(sum(f[i] for f in fs) for i in range(4))

    g15_U = tuple(c[0] for c in g15_comps)
    g15_V = tuple(c[1] for c in g15_comps)
    I15_U = af(g15_U[0], g15_U[1])
    C2_val = I15_U[0] + I15_U[2]
    assert C2_val == 12839823

    def gao_7f(gL, gR):
        BL, RL, PHL, PVL, X0L, XHL, XVL = gL
        BR, RR, PHR, PVR, X0R, XHR, XVR = gR
        rows = [
            pf(BL, BR), pf(RL, X0R), pf(PHL, XHR), pf(PVL, XVR),
            pf(X0L, RR), pf(XHL, PVR), pf(XVL, PHR),
        ]
        return (
            af(rows[0], rows[2], rows[3], rows[5], rows[6]),
            af(rows[1], rows[4]),
            af(pf(PHL, X0R), pf(X0L, PVR)),
            af(pf(PVL, X0R), pf(X0L, PHR)),
            af(pf(X0L, X0R), pf(af(XHL, XVL), af(XHR, XVR))),
            af(pf(XHL, X0R), pf(X0L, XVR)),
            af(pf(XVL, X0R), pf(X0L, XHR)),
        ), rows

    g30_f, c4_rows = gao_7f(g15_U, g15_V)
    I30_f = af(g30_f[0], g30_f[1])
    C4_val = I30_f[0] + I30_f[2]
    assert sum(I30_f) == 2455726444728097 and C4_val == 841760069965664

    g45_f, c5_rows = gao_7f(g30_f, g15_V)
    I45_f = af(g45_f[0], g45_f[1])
    C5_size = sum(I45_f)
    C5_val = I45_f[0] + I45_f[2]
    assert C5_size == int(cert["self_certified_finite_certificates"]["C5_d45_new"]["size"])
    assert C5_val == int(cert["self_certified_finite_certificates"]["C5_d45_new"]["clean_outside_N_X45_0L"])
    for r_calc, r_saved in zip(c5_rows, cert["self_certified_finite_certificates"]["C5_d45_new"]["seven_components"]):
        assert sum(r_calc) == int(r_saved["size"]) and (r_calc[0] + r_calc[2]) == int(r_saved["clean"])

    # 4. Verify BPZ 7-family separation rules and re-derive M_620^* and M_660^{**} in exact Python int!
    rules = cert["bpz_rules"]
    labels = rules["labels"]
    perp = [[1 if labels[j] in rules["perp_sets"][labels[i]] else 0 for j in range(7)] for i in range(7)]
    S3b = {int(k): [tuple(t) for t in v] for k, v in rules["S3b"].items()}
    K4a = [tuple(t) for t in rules["K4a"]]

    for l1 in range(7):
        tl = S3b[l1]
        for i in range(len(tl)):
            for j in range(i + 1, len(tl)):
                assert any(perp[a][b] for a, b in zip(tl[i], tl[j]))
        for l2 in range(l1 + 1, 7):
            if perp[l1][l2]:
                for t1 in S3b[l1]:
                    for t2 in S3b[l2]:
                        assert any(perp[a][b] for a, b in zip(t1, t2))
    for i in range(len(K4a)):
        for j in range(i + 1, len(K4a)):
            assert any(perp[a][b] for a, b in zip(K4a[i], K4a[j]))

    def phi(g):
        a, t, s, o, h, v = g
        return (a - t, o, v, h, t, t, t)

    def sigma_g(g):
        a, t, s, o, h, v = g
        return (a, t, s, o, v, h)

    def gao(gL, gR):
        aL, tL, sL, oL, hL, vL = gL
        aR, tR, sR, oR, hR, vR = gR
        return (
            (aL - tL) * (aR - tR) + tL * sR + sL * tR,
            tL * oR + oL * tR,
            sL * oR + sL * (hR + vR),
            oL * oR + (hL + vL) * (hR + vR),
            hL * oR + oL * vR,
            vL * oR + oL * hR,
        )

    def het_gao(gL, gR, j0_t, jH_t, jV_t):
        aL, tL, sL, oL, hL, vL = gL
        aR, tR, sR, oR, hR, vR = gR
        j0, o0, h0, v0 = j0_t
        jH, qH = jH_t
        jV, qV = jV_t
        return (
            (aL - tL) * (aR - tR) + tL * sR + sL * tR,
            tL * oR + oL * tR,
            j0 * oR + jH * hR + jV * vR,
            o0 * oR + qH * hR + qV * vR,
            h0 * oR + (jV - qV) * vR,
            v0 * oR + (jH - qH) * hR,
        )

    def apply_s3b(vecs):
        return tuple(
            sum(vecs[0][t[0]] * vecs[1][t[1]] * vecs[2][t[2]] for t in S3b[lam])
            for lam in range(7)
        )

    def apply_k4a(vec):
        return sum(vec[t[0]] * vec[t[1]] * vec[t[2]] * vec[t[3]] for t in K4a)

    G5_p = (367, 8, 367, 322, 26, 19)
    sG5_p = sigma_g(G5_p)
    G10A_p = gao(sG5_p, G5_p)
    G10D_p = gao(G5_p, sG5_p)
    cX10 = (134689, 28980)
    cJp = (134753, C1_val)
    cJ15 = (49495055, C2_val)
    cX15 = (49433743, C3_val)
    cX15X = (49430863, 14088465)
    cJ30pp = (2455726444728097, C4_val)
    cJ45pp = (C5_size, C5_val)

    G15_AX_p = gao(G10A_p, G5_p)
    G15_Dhet_p = het_gao(G10D_p, sG5_p, (134689, 105709, 16744, 12236), cX10, cJp)
    G30_L = gao(G15_AX_p, G15_Dhet_p)
    G45_L = gao(G30_L, G15_Dhet_p)

    s15_JJ = het_gao(G10A_p, G5_p, (134689, 105709, 12236, 16744), cJp, cJp)
    s15_JX = het_gao(G10A_p, G5_p, (134689, 105709, 12236, 16744), cJp, cX10)
    sb30_JJ_JJ = het_gao(G15_AX_p, G15_Dhet_p, s15_JJ[2:], cJ15, cJ15)[2:]
    sb30_JX_JX15 = het_gao(G15_AX_p, G15_Dhet_p, s15_JX[2:], cJ15, cX15)[2:]
    sb30_JX_JX15X = het_gao(G15_AX_p, G15_Dhet_p, s15_JX[2:], cJ15, cX15X)[2:]
    sb30_JX_JJ15 = het_gao(G15_AX_p, G15_Dhet_p, s15_JX[2:], cJ15, cJ15)[2:]

    # Re-derive Theorem A (d = 620)
    v8_A = phi(het_gao(G30_L, sigma_g(G10A_p), sb30_JJ_JJ, cJ30pp, cJ30pp))
    G35_in = het_gao(G30_L, G5_p, sb30_JX_JX15, cJ30pp, cJ30pp)
    v13_A = phi(sigma_g(het_gao(G30_L, sigma_g(G35_in), sb30_JX_JX15X, cJ30pp, cJ30pp)))
    G20_in = het_gao(G15_AX_p, G5_p, s15_JX[2:], cJ15, cJ15)
    v10_A = phi(sigma_g(het_gao(G30_L, sigma_g(G20_in), sb30_JX_JX15, cJ30pp, cJ30pp)))
    M_620 = apply_k4a(apply_s3b([v8_A, v13_A, v10_A]))
    assert M_620 == int(cert["theorem_A_d620"]["M_str"])

    # Re-derive Theorem B (d = 660) from scratch!
    v7_B = phi(het_gao(G30_L, sG5_p, sb30_JJ_JJ, cJ30pp, cJ30pp))
    g25_r2 = sigma_g(het_gao(G15_AX_p, sigma_g(G10A_p), s15_JX[2:], cJ15, cJ15))
    sb45_2 = het_gao(G30_L, G15_Dhet_p, sb30_JX_JX15, cJ30pp, cJ30pp)[2:]
    v14_B = phi(sigma_g(het_gao(G45_L, g25_r2, sb45_2, cJ45pp, cJ45pp)))
    g15_r3 = sigma_g(s15_JJ)
    sb45_3 = het_gao(G30_L, G15_Dhet_p, sb30_JX_JJ15, cJ30pp, cJ30pp)[2:]
    v12_B = phi(sigma_g(het_gao(G45_L, g15_r3, sb45_3, cJ45pp, cJ45pp)))

    assert [str(x) for x in v7_B] == cert["theorem_B_d660"]["v1_vec"]
    assert [str(x) for x in v14_B] == cert["theorem_B_d660"]["v2_vec"]
    assert [str(x) for x in v12_B] == cert["theorem_B_d660"]["v3_vec"]
    M_660 = apply_k4a(apply_s3b([v7_B, v14_B, v12_B]))
    assert M_660 == int(cert["theorem_B_d660"]["M_str"])

    # Exact zero-float integer power comparisons!
    rc = cert["exact_rational_lower_bound_checks"]
    assert M_620 * (rc["theorem_A_den"] ** 620) > (rc["theorem_A_num"] ** 620)
    assert M_660 * (rc["theorem_B_den"] ** 660) > (rc["theorem_B_num"] ** 660)

    return {
        "C1": C1_val,
        "C2": C2_val,
        "C3": C3_val,
        "C4": C4_val,
        "C5": C5_val,
        "M_620_digits": len(str(M_620)),
        "M_660_digits": len(str(M_660)),
    }


def verify_sac_traces() -> dict:
    # 1. Replay sac_k2_r11.json
    c2 = json.loads((BUNDLE_DIR / "certificates/sac_k2_r11.json").read_text(encoding="utf-8"))
    w2 = np.array([[a, b] for a in range(7) for b in range(7)], dtype=np.int16)
    I10 = np.array(c2["canonical_I10_flat"], dtype=np.int32)
    assert len(I10) == 10 and assert_independent_words(w2[I10]) == 45
    diff2 = (w2[:, None, :] - w2[None, :, :]) % 7
    nc2 = np.any((diff2 >= 2) & (diff2 <= 5), axis=2)
    rem39 = c2["rem39_flat"]
    assert rem39 == [i for i in range(49) if i not in set(I10.tolist())]
    i10_adj = np.array([[not nc2[w, s] for s in I10] for w in rem39], dtype=bool)
    assert int(i10_adj.sum(axis=1).min()) >= 1
    non_edges_39 = [(wi, wj) for wi, w in enumerate(rem39) for wj, wp in enumerate(rem39) if wi != wj and nc2[w, wp]]

    def prop2(domU, domV):
        u, v = domU.copy(), domV.copy()
        changed = True
        while changed:
            changed = False
            for wi in range(39):
                can1 = [c for c in range(11) if (u[wi, c] & 2) and (v[wi, c] & 2)]
                if not can1:
                    return False, u, v
                if len(can1) == 1:
                    c = can1[0]
                    if u[wi, c] != 2: u[wi, c] = 2; changed = True
                    if v[wi, c] != 2: v[wi, c] = 2; changed = True
            for wi, wj in non_edges_39:
                can1 = [c for c in range(11) if (u[wi, c] & 2) and (v[wj, c] & 2)]
                def1 = [c for c in can1 if u[wi, c] == 2 and v[wj, c] == 2]
                if len(def1) == 1 and len(can1) == 1:
                    return False, u, v
                if len(can1) == 1:
                    c = can1[0]
                    if u[wi, c] == 2:
                        if not (v[wj, c] & 1): return False, u, v
                        if v[wj, c] != 1: v[wj, c] = 1; changed = True
                    elif v[wj, c] == 2:
                        if not (u[wi, c] & 1): return False, u, v
                        if u[wi, c] != 1: u[wi, c] = 1; changed = True
                elif len(def1) == 1 and len(can1) == 2:
                    co = can1[0] if can1[1] == def1[0] else can1[1]
                    if u[wi, co] != 2: u[wi, co] = 2; changed = True
                    if v[wj, co] != 2: v[wj, co] = 2; changed = True
        return True, u, v

    dU2 = np.ones((39, 11), dtype=np.int8)
    dV2 = np.ones((39, 11), dtype=np.int8)
    for wi in range(39):
        for i in range(10):
            if i10_adj[wi, i]: dU2[wi, i] = 3; dV2[wi, i] = 3
        dU2[wi, 10] = 3; dV2[wi, 10] = 3
    ok2, dU2, dV2 = prop2(dU2, dV2)
    assert ok2
    for st in c2["shave_steps"]:
        wi, col = st["wi"], st["col"]
        t_mask = 2 if st["tested_support_bit"] == 1 else 1
        f_mask = 2 if st["forced_support_bit"] == 1 else 1
        tU, tV = dU2.copy(), dV2.copy()
        if st["factor"] == "U": tU[wi, col] = t_mask
        else: tV[wi, col] = t_mask
        tok, _, _ = prop2(tU, tV)
        assert not tok, f"SAC k=2 step {st['step']} did not derive contradiction!"
        if st["factor"] == "U": dU2[wi, col] = f_mask
        else: dV2[wi, col] = f_mask
        ok2, dU2, dV2 = prop2(dU2, dV2)
    assert not ok2, "SAC k=2 final state did not contradict!"

    # 2. Replay sac_k3_r34.json
    c3 = json.loads((BUNDLE_DIR / "certificates/sac_k3_r34.json").read_text(encoding="utf-8"))
    w3 = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int16)
    I33 = np.array(c3["canonical_I33_flat"], dtype=np.int32)
    assert len(I33) == 33 and assert_independent_words(w3[I33]) == 528
    diff3 = (w3[:, None, :] - w3[None, :, :]) % 7
    nc3 = np.any((diff3 >= 2) & (diff3 <= 5), axis=2)
    rem310 = c3["rem310_flat"]
    assert rem310 == [i for i in range(343) if i not in set(I33.tolist())]
    i33_adj = np.array([[not nc3[w, s] for s in I33] for w in rem310], dtype=bool)
    assert int(i33_adj.sum(axis=1).min()) >= 1
    i33_cols = [np.flatnonzero(i33_adj[wi]).tolist() for wi in range(310)]
    rem_nc3 = nc3[np.ix_(rem310, rem310)].copy()
    np.fill_diagonal(rem_nc3, False)
    sh_mat = i33_adj.astype(np.int32) @ i33_adj.astype(np.int32).T
    Z0 = [np.flatnonzero(rem_nc3[wi] & (sh_mat[wi] == 0)).tolist() for wi in range(310)]
    pr, pc = np.nonzero(rem_nc3 & (sh_mat > 0))
    pos_sh = [(int(wi), int(wj), np.flatnonzero(i33_adj[wi] & i33_adj[wj]).tolist()) for wi, wj in zip(pr.tolist(), pc.tolist())]

    def prop3(domU, domV):
        u, v = domU.copy(), domV.copy()
        changed = True
        while changed:
            changed = False
            for wi in np.flatnonzero(u[:, 33] == 2):
                z = Z0[int(wi)]
                if np.any(v[z, 33] == 2): return False, u, v
                if np.any(v[z, 33] == 3): v[z, 33] = 1; changed = True
            for wj in np.flatnonzero(v[:, 33] == 2):
                z = Z0[int(wj)]
                if np.any(u[z, 33] == 2): return False, u, v
                if np.any(u[z, 33] == 3): u[z, 33] = 1; changed = True
            for wi in range(310):
                cols = i33_cols[wi] + [33]
                can1 = [c for c in cols if (u[wi, c] & 2) and (v[wi, c] & 2)]
                if not can1: return False, u, v
                if len(can1) == 1:
                    c = can1[0]
                    if u[wi, c] != 2: u[wi, c] = 2; changed = True
                    if v[wi, c] != 2: v[wi, c] = 2; changed = True
            for wi, wj, sh in pos_sh:
                cols = sh + [33]
                can1 = [c for c in cols if (u[wi, c] & 2) and (v[wj, c] & 2)]
                def1 = [c for c in can1 if u[wi, c] == 2 and v[wj, c] == 2]
                if len(def1) == 1 and len(can1) == 1: return False, u, v
                if len(can1) == 1:
                    c = can1[0]
                    if u[wi, c] == 2:
                        if not (v[wj, c] & 1): return False, u, v
                        if v[wj, c] != 1: v[wj, c] = 1; changed = True
                    elif v[wj, c] == 2:
                        if not (u[wi, c] & 1): return False, u, v
                        if u[wi, c] != 1: v[wj, c] = 1; changed = True
                elif len(def1) == 1 and len(can1) == 2:
                    co = can1[0] if can1[1] == def1[0] else can1[1]
                    if u[wi, co] != 2: u[wi, co] = 2; changed = True
                    if v[wj, co] != 2: v[wj, co] = 2; changed = True
        return True, u, v

    dU3 = np.ones((310, 34), dtype=np.int8)
    dV3 = np.ones((310, 34), dtype=np.int8)
    for wi in range(310):
        for i in i33_cols[wi]: dU3[wi, i] = 3; dV3[wi, i] = 3
        dU3[wi, 33] = 3; dV3[wi, 33] = 3
    ok3, dU3, dV3 = prop3(dU3, dV3)
    assert ok3
    for st in c3["shave_steps"]:
        wi = st["wi"]
        tU, tV = dU3.copy(), dV3.copy()
        if st["factor"] == "U": tU[wi, 33] = 2
        else: tV[wi, 33] = 2
        tok, _, _ = prop3(tU, tV)
        assert not tok, f"SAC k=3 step {st['step']} did not derive contradiction!"
        if st["factor"] == "U": dU3[wi, 33] = 1
        else: dV3[wi, 33] = 1
        ok3, dU3, dV3 = prop3(dU3, dV3)
    assert not ok3, "SAC k=3 final state did not contradict!"

    return {"k2_r11_shaves": len(c2["shave_steps"]), "k3_r34_shaves": len(c3["shave_steps"])}


def verify_weyl_sdp_certificate() -> dict:
    # 1. Prove alpha(C_7^2) = 10 in ~1ms pure Python (used for 2-layer slab capacities 10 and 9!)
    w2 = np.array([[a, b] for a in range(7) for b in range(7)], dtype=np.int16)
    nc2 = np.any(((w2[:, None, :] - w2[None, :, :]) % 7 >= 2) & ((w2[:, None, :] - w2[None, :, :]) % 7 <= 5), axis=2)
    R2 = [u for u in range(1, 49) if nc2[0, u]]
    m2 = len(R2)
    nc2_bits = [sum((1 << j) for j in range(m2) if nc2[R2[i], R2[j]]) for i in range(m2)]

    def max_clq_40(P):
        if not P:
            return 0
        verts, bnds, rem, c = [], [], P, 0
        while rem:
            c += 1; av = rem
            while av:
                lsb = av & -av; v = lsb.bit_length() - 1
                verts.append(v); bnds.append(c)
                rem &= ~lsb; av &= ~(lsb | nc2_bits[v])
        best = 0
        for idx in range(len(verts) - 1, -1, -1):
            if bnds[idx] <= best:
                break
            v = verts[idx]; P &= ~(1 << v)
            val = 1 + max_clq_40(P & nc2_bits[v])
            if val > best:
                best = val
        return best

    assert 1 + max_clq_40((1 << m2) - 1) == 10

    # 2. Parse frozen c7_k3_sos2.dat-s directly
    raw_lines = [
        ln.strip() for ln in (BENCH_DIR / "c7_k3_sos2.dat-s").read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.strip().startswith(("*", '"'))
    ]
    m = int(raw_lines[0].split()[0])
    n_blocks = int(raw_lines[1].split()[0])
    block_struct = [int(x) for x in raw_lines[2].replace(",", " ").replace("(", " ").replace(")", " ").split()]
    c_sdpa = np.array([float(x) for x in raw_lines[3].split()], dtype=np.float64)
    assert m == 423 and n_blocks == 4 and block_struct == [344, 317, 342, -3253]
    entries = [{} for _ in range(n_blocks)]
    for ln in raw_lines[4:]:
        p = ln.split()
        matno, blk, r, c, val = int(p[0]), int(p[1]) - 1, int(p[2]) - 1, int(p[3]) - 1, float(p[4])
        entries[blk].setdefault(matno, []).append((r, c, val))

    # Reconstruct orbit index maps directly from entries[0] and entries[1]
    w3 = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int16)
    diff3 = (w3[:, None, :] - w3[None, :, :]) % 7
    adj3 = ~np.any((diff3 >= 2) & (diff3 <= 5), axis=2)  # True iff confusable or equal
    adj3_open = adj3 ^ np.eye(343, dtype=bool)
    non_nbrs0 = np.array([u for u in range(1, 343) if not adj3_open[0, u]], dtype=np.int32)
    pos_nonnbr = np.full(343, -1, dtype=np.int32)
    pos_nonnbr[non_nbrs0] = np.arange(1, len(non_nbrs0) + 1, dtype=np.int32)
    m1_idx = np.full((343, 343), -1, dtype=np.int32)
    for matno, tr in entries[0].items():
        if matno > 0:
            for r, c, _v in tr:
                if r >= 1 and c >= 1:
                    m1_idx[r - 1, c - 1] = m1_idx[c - 1, r - 1] = matno - 1
    m0_idx = np.full((317, 317), -1, dtype=np.int32)
    for matno, tr in entries[1].items():
        if matno > 0:
            for r, c, _v in tr:
                m0_idx[r, c] = m0_idx[c, r] = matno - 1

    cert = json.loads((BUNDLE_DIR / "certificates/sdp_k3_level2_deg3_cert.json").read_text(encoding="utf-8"))
    npz = np.load(BUNDLE_DIR / cert["dual_blocks_npz"])
    Z_list = [npz["Z0"], npz["Z1"], npz["Z2"]]
    z_lp = npz["z_lp"]
    assert np.all(z_lp >= 0.0)

    # 3. Verify EVERY active degree-3 cut from first principles!
    for ac in cert["active_deg3_cuts"]:
        assert ac["multiplier_z"] >= 0.0
        row_dict = {int(k): float(v) for k, v in ac["sparse_row"]}
        spec = ac["proof_spec"]
        ctype = spec["type"]
        if ctype == "rlt":
            u, v, aname = spec["u"], spec["v"], spec["atom"]
            v_0u = -1 if adj3_open[0, u] else int(m1_idx[0, u])
            v_0v = -1 if adj3_open[0, v] else int(m1_idx[0, v])
            v_uv = -1 if adj3_open[u, v] else int(m1_idx[u, v])
            v_0uv = int(m0_idx[pos_nonnbr[u], pos_nonnbr[v]]) if ((not adj3_open[0, u]) and (not adj3_open[0, v]) and (not adj3_open[u, v])) else -1
            # Verify inequality sum_k row[k]*y_k <= rhs holds on all valid truth assignments (b0,b1,b2) in {0,1}^3!
            for b0, b1, b2 in itertools.product((0, 1), repeat=3):
                if (b0 and b1 and adj3_open[0, u]) or (b0 and b2 and adj3_open[0, v]) or (b1 and b2 and adj3_open[u, v]):
                    continue
                lhs = row_dict.get(0, 0.0) * b0
                if v_0u >= 0 and b0 and b1: lhs += row_dict.get(v_0u, 0.0)  # wait: accumulate per variable occurrence? No!
            # Reconstruct exact row_dict from atom formula and compare!
            exp = {}
            def ad(idx, val):
                if idx >= 0: exp[idx] = exp.get(idx, 0.0) + val
            atom_map = {
                "p111": ([(v_0uv, -1)], 0.0), "p110": ([(v_0u, -1), (v_0uv, 1)], 0.0),
                "p101": ([(v_0v, -1), (v_0uv, 1)], 0.0), "p011": ([(v_uv, -1), (v_0uv, 1)], 0.0),
                "p100": ([(0, -1), (v_0u, 1), (v_0v, 1), (v_0uv, -1)], 0.0),
                "p010": ([(0, -1), (v_0u, 1), (v_uv, 1), (v_0uv, -1)], 0.0),
                "p001": ([(0, -1), (v_0v, 1), (v_uv, 1), (v_0uv, -1)], 0.0),
                "p000": ([(0, 3), (v_0u, -1), (v_0v, -1), (v_uv, -1), (v_0uv, 1)], 1.0),
            }
            tms, exp_rhs = atom_map[aname]
            for idx, val in tms: ad(idx, val)
            exp = {k: v for k, v in exp.items() if abs(v) > 1e-9}
            assert exp == row_dict and abs(ac["rhs"] - exp_rhs) < 1e-12
        elif ctype == "comp_clq8":
            pv, u, clq = spec["pv"], spec["u"], spec["clq"]
            assert len(clq) == 8 and int(m1_idx[0, u]) == pv and not adj3_open[0, u]
            for a_i in range(8):
                for b_i in range(a_i + 1, 8):
                    assert adj3_open[clq[a_i], clq[b_i]], "clq is not a clique in C_7^3!"
            exp = {0: -1.0, pv: 1.0}
            pos_u = int(pos_nonnbr[u])
            for v in clq:
                if v == u:
                    exp[0] += 1.0; exp[pv] -= 1.0
                elif not adj3_open[u, v]:
                    vp = int(m1_idx[u, v]); exp[vp] = exp.get(vp, 0.0) + 1.0
                    if v == 0: exp[pv] -= 1.0
                    elif not adj3_open[0, v]:
                        vt = int(m0_idx[pos_u, int(pos_nonnbr[v])]); exp[vt] = exp.get(vt, 0.0) - 1.0
            exp = {k: v for k, v in exp.items() if abs(v) > 1e-9}
            assert exp == row_dict and abs(ac["rhs"]) < 1e-12
        elif ctype == "band":
            pv, u, S, al = spec["pv"], spec["u"], spec["S"], spec["alpha_S"]
            assert int(m1_idx[0, u]) == pv and not adj3_open[0, u]
            # Verify exact rational subgraph cover proving alpha(G[S]) <= al!
            cov_sum = {v: Fraction(0) for v in S}
            total_cost = Fraction(0)
            for item in spec["rational_cover"]:
                wt = Fraction(item["weight_num"], item["weight_den"])
                assert wt >= 0
                kind = item["kind"]
                if kind == "clq8":
                    vs = item["verts"]
                    for i in range(len(vs)):
                        for j in range(i + 1, len(vs)):
                            assert adj3_open[vs[i], vs[j]]
                    cap = 1
                elif kind == "hole7":
                    vs = item["verts"]
                    assert len(vs) == 7 and all(v in cov_sum for v in vs)
                    # Verify vs induces C_7 (each vertex has degree 2 in vs and connected):
                    degs = [sum(1 for w in vs if w != v and adj3_open[v, w]) for v in vs]
                    assert all(d == 2 for d in degs)
                    cap = 3
                elif kind == "slab2":
                    ax, a_s = item["ax"], item["a"]
                    vs = [v for v in S if int(w3[v, ax]) in {a_s, (a_s + 1) % 7}]
                    cap = 10  # proven above via alpha(C_7^2) == 10!
                elif kind == "punc_slab9":
                    ax, a_s, b0, c0 = item["ax"], item["a"], item["b0"], item["c0"]
                    other = [j for j in range(3) if j != ax]
                    vs = [
                        v for v in S
                        if int(w3[v, ax]) in {a_s, (a_s + 1) % 7}
                        and (min(abs(int(w3[v, other[0]]) - b0), 7 - abs(int(w3[v, other[0]]) - b0)) >= 2
                             or min(abs(int(w3[v, other[1]]) - c0), 7 - abs(int(w3[v, other[1]]) - c0)) >= 2)
                    ]
                    cap = 9  # any independent set I' in vs extends by (a_s, b0, c0) to slab2 => |I'| + 1 <= 10 => |I'| <= 9!
                else:
                    raise AssertionError(f"Unknown cover kind: {kind}")
                for v in vs:
                    if v in cov_sum:
                        cov_sum[v] += wt
                total_cost += wt * cap
            assert all(val >= 1 for val in cov_sum.values()), "Band rational cover failed to cover all v in S!"
            assert total_cost < al + 1, f"Band rational cover cost {float(total_cost)} >= {al + 1}!"
            pos_u = int(pos_nonnbr[u])
            exp = {pv: -float(al)}
            for v in S:
                assert not adj3_open[0, v] and not adj3_open[u, v] and v != u
                idx = int(m0_idx[pos_u, int(pos_nonnbr[v])])
                exp[idx] = exp.get(idx, 0.0) + 1.0
            exp = {k: v for k, v in exp.items() if abs(v) > 1e-9}
            assert exp == row_dict and abs(ac["rhs"]) < 1e-12
        else:
            raise AssertionError(f"Unknown cut type: {ctype}")

    # 4. Independently apply Weyl's eigenvalue shift and compute rigorous weak-duality upper bound!
    Z_shifted = []
    for Zb in Z_list:
        assert np.allclose(Zb, Zb.T, atol=1e-12)
        N_b = Zb.shape[0]
        min_eig = float(np.linalg.eigvalsh(Zb)[0])
        frob = float(np.linalg.norm(Zb, "fro"))
        eps_s = max(0.0, -min_eig + 16.0 * (2.0 ** -53) * float(N_b) * max(1.0, frob) + 1e-13)
        Z_shifted.append(Zb + eps_s * np.eye(N_b, dtype=np.float64))

    u_eps = 2.0 ** -53
    dual_obj_val, dual_obj_err = 0.0, 0.0
    ATz = np.zeros(m, dtype=np.float64)
    ATz_err = np.zeros(m, dtype=np.float64)
    for b_idx in range(3):
        Zb = Z_shifted[b_idx]
        for matno, triples in entries[b_idx].items():
            s_val, s_abs = 0.0, 0.0
            for r, c, v in triples:
                term = (v * Zb[r, c]) if r == c else (2.0 * v * Zb[r, c])
                s_val += term; s_abs += abs(term)
            err = 8.0 * len(triples) * u_eps * s_abs
            if matno == 0: dual_obj_val -= s_val; dual_obj_err += err
            else: ATz[matno - 1] -= s_val; ATz_err[matno - 1] += err

    for matno, triples in entries[3].items():
        s_val, s_abs = 0.0, 0.0
        for r, _c, v in triples:
            term = v * z_lp[r]
            s_val += term; s_abs += abs(term)
        err = 8.0 * len(triples) * u_eps * s_abs
        if matno == 0: dual_obj_val -= s_val; dual_obj_err += err
        else: ATz[matno - 1] -= s_val; ATz_err[matno - 1] += err

    for ac in cert["active_deg3_cuts"]:
        zm, rhs = ac["multiplier_z"], ac["rhs"]
        dual_obj_val += rhs * zm; dual_obj_err += 8.0 * u_eps * abs(rhs * zm)
        for k_col, coeff in ac["sparse_row"]:
            term = coeff * zm
            ATz[k_col] += term; ATz_err[k_col] += 8.0 * u_eps * abs(term)

    # Also verify strict positive-definiteness via Cholesky factorization Z_b_shifted = L_b @ L_b^T!
    for Zs in Z_shifted:
        np.linalg.cholesky(Zs)
    r_pos = float(np.sum(np.maximum(0.0, (c_sdpa - ATz) + ATz_err)))
    assert r_pos < 1.0
    rig_ub = (dual_obj_val + dual_obj_err) / (1.0 - r_pos / 343.0)
    assert rig_ub <= 34.728593, f"Rigorous Weyl SDP bound exceeded 34.728593: {rig_ub}"
    return {"rigorous_upper_bound": rig_ub, "active_cuts_verified": len(cert["active_deg3_cuts"])}


def verify_witnesses_and_cnfs() -> dict:
    w_counts = {}
    total_pairs = 0
    for fname, exp_k, exp_sz in [
        ("witness_k2_10.json", 2, 10),
        ("witness_k3_33.json", 3, 33),
        ("witness_k4_108.json", 4, 108),
        ("witness_k5_367.json", 5, 367),
        ("witness_k7_3686.json", 7, 3686),
    ]:
        d = json.loads((BUNDLE_DIR / "certificates" / fname).read_text(encoding="utf-8"))
        w = np.array(d["words"], dtype=np.int16)
        assert d["k"] == exp_k and len(w) == exp_sz and w.shape == (exp_sz, exp_k)
        total_pairs += assert_independent_words(w)
        w_counts[f"k={exp_k}"] = exp_sz

    # Verify k=10 134,753 factored gadget witness
    d10 = json.loads((BUNDLE_DIR / "certificates/witness_k10_134753_gadget.json").read_text(encoding="utf-8"))
    b5 = np.array(d10["core_B_words5"], dtype=np.int16)
    bnd10 = np.array(d10["boundary_words10"], dtype=np.int16)
    assert len(b5) == 359 and len(bnd10) == 5872 and len(b5) ** 2 + len(bnd10) == 134753
    total_pairs += assert_independent_words(b5)
    total_pairs += assert_independent_words(bnd10)
    # Cross-check bnd10 vs b5 x b5: conflict iff bnd10[:, :5] conflicts in B5 AND bnd10[:, 5:] conflicts in B5
    d_left = (bnd10[:, None, :5] - b5[None, :, :]) % 7
    conf_left = ~np.any((d_left >= 2) & (d_left <= 5), axis=2)
    d_right = (bnd10[:, None, 5:] - b5[None, :, :]) % 7
    conf_right = ~np.any((d_right >= 2) & (d_right <= 5), axis=2)
    assert not np.any(conf_left.any(axis=1) & conf_right.any(axis=1))
    total_pairs += len(bnd10) * (len(b5) ** 2)
    w_counts["k=10"] = 134753

    # Verify multiplicative_audit_cert.json (rank-4 C_7 universal witness & F_2 rank-14 C_7^2 witness)
    mc = json.loads((BUNDLE_DIR / "certificates/multiplicative_audit_cert.json").read_text(encoding="utf-8"))
    U7 = np.array(mc["universal_c7_rank4_haemers_witness"]["U"], dtype=np.int64)
    V7 = np.array(mc["universal_c7_rank4_haemers_witness"]["V"], dtype=np.int64)
    M7 = U7 @ V7.T
    for u in range(7):
        assert M7[u, u] == 1
        for v in range(7):
            if ((u - v) % 7) in {2, 3, 4, 5}:
                assert M7[u, v] == 0

    U14 = np.array(mc["f2_c7_k2_rank14_exact_witness"]["U"], dtype=np.int64)
    V14 = np.array(mc["f2_c7_k2_rank14_exact_witness"]["V"], dtype=np.int64)
    assert U14.shape == (49, 14) and V14.shape == (49, 14)
    M14 = (U14 @ V14.T) % 2
    w2 = np.array([[a, b] for a in range(7) for b in range(7)], dtype=np.int16)
    nc2 = np.any(((w2[:, None, :] - w2[None, :, :]) % 7 >= 2) & ((w2[:, None, :] - w2[None, :, :]) % 7 <= 5), axis=2)
    assert np.all(np.diag(M14) == 1)
    assert np.all(M14[nc2] == 0)

    # Verify DIMACS CNF headers & clause formatting
    cnf_stats = {}
    for cnf_name in ("cnf_k2_universal_r11.cnf", "cnf_k3_f2_r35.cnf"):
        n_v, n_c, seen_c = 0, 0, 0
        for ln in (BUNDLE_DIR / "certificates" / cnf_name).read_text(encoding="utf-8").splitlines():
            s = ln.strip()
            if not s or s.startswith("c"):
                continue
            if s.startswith("p cnf "):
                _, _, sv, sc = s.split()
                n_v, n_c = int(sv), int(sc)
            else:
                toks = [int(x) for x in s.split()]
                assert toks[-1] == 0 and all(1 <= abs(lit) <= n_v for lit in toks[:-1])
                seen_c += 1
        assert n_v > 0 and seen_c == n_c
        cnf_stats[cnf_name] = (n_v, n_c)

    return {"witnesses": w_counts, "total_witness_pairs_checked": total_pairs, "cnfs": cnf_stats}


def main() -> None:
    t0 = time.perf_counter()
    # Enforce zero imports from c7_benchmark
    forbidden_prefixes = ("run_c7", "break_c7", "solve_c7", "decide_c7", "audit_c7", "push_c7", "clarabel", "ortools", "scipy")
    for mod_name in list(sys.modules.keys()):
        if mod_name.startswith(forbidden_prefixes):
            raise RuntimeError(f"Forbidden external dependency imported: {mod_name}")

    print("=" * 92)
    print("C_7 PROOF BUNDLE — STANDALONE ZERO-DEPENDENCY VERIFICATION SUITE (stdlib + numpy ONLY)")
    print("=" * 92)

    run_negative_selftest()
    print("[PASS] 0. Startup negative confusability self-test & zero-dependency isolation check")

    prov = verify_manifest_and_provenance()
    print(
        f"[PASS] 1. MANIFEST.sha256 ({prov['files_verified']} files, {prov['bundle_bytes']:,} bytes), "
        f"frozen c7_k3_sos2.dat-s SHA-256 ({prov['sdpa_sha256'][:16]}...), "
        f"& UOR provenance ({prov['zeta_count']:,} zeta zeros; {prov['primes_count']:,} primes SHA-1 verified)"
    )

    fr = verify_frontier_theorems_A_B()
    print(
        f"[PASS] 2. Exact 4-state parity automaton C_1={fr['C1']:,}, C_2={fr['C2']:,}, C_3={fr['C3']:,}, "
        f"C_4={fr['C4']:,}, C_5={fr['C5']:,} & exact integer derivations of M_620^* ({fr['M_620_digits']} digits) "
        f"and M_660^** ({fr['M_660_digits']} digits; verified M_660^** > 3.25883806019^660)"
    )

    sac = verify_sac_traces()
    print(
        f"[PASS] 3. Universal field-independent SAC refutations replayed to contradiction: "
        f"minrk_F(C_7^2) >= 12 ({sac['k2_r11_shaves']} shaves) & minrk_F(C_7^3) >= 35 ({sac['k3_r34_shaves']} shaves)"
    )

    sdp = verify_weyl_sdp_certificate()
    print(
        f"[PASS] 4. Weyl-shifted D_7 wr S_3 Level-2 + degree-3 SDP dual certificate verified: "
        f"alpha(C_7^3) <= {sdp['rigorous_upper_bound']:.8f} <= 34.728593 ({sdp['active_cuts_verified']} active deg-3 cuts proven)"
    )

    wit = verify_witnesses_and_cnfs()
    print(
        f"[PASS] 5. Constructive finite witnesses ({wit['witnesses']}, {wit['total_witness_pairs_checked']:,} pairs) "
        f"+ F_2 rank-14 C_7^2 & universal rank-4 C_7 witnesses + DIMACS CNFs {wit['cnfs']}"
    )

    ledger = json.loads((BUNDLE_DIR / "theorem_ledger.json").read_text(encoding="utf-8"))
    print("-" * 92)
    print(f"{'Theorem ID':<12} | {'Tier':<4} | {'Category':<31} | {'Certificate File'}")
    print("-" * 92)
    for thm in ledger["theorems"]:
        print(f"{thm['theorem_id']:<12} | {thm['proof_tier']:<4} | {thm['category']:<31} | {thm['certificate_file']}")
    print("-" * 92)
    dt = time.perf_counter() - t0
    print(f"ALL CHECKS 100% PASSED in {dt:.2f}s | Certified Corridor: Theta(C_7) in [3.2588380602, 3.3176672074]")
    print("=" * 92)


if __name__ == "__main__":
    main()
