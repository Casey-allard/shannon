#!/usr/bin/env python3
"""Chunk 21 Beta: Splitting-Prime (p == +/-1 mod 7) Audit of C_7, Cbar_7, C_7^2, and Cbar_7^{*2}.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-20/).

  - Part A: For splitting primes p in {13, 29, 41, 43} (where cos(2*pi/7) in F_p),
            factor x^3 - x^2 - 2x + 1 and y^3 + y^2 - 2y - 1 over F_p, verify
            rank_{F_p}(I_7 + r_j^{-1} A(C_7)) = 5 and min_c rank_{F_p}(I_7 + c A(Cbar_7))
            (including p=13, c=3 -> 4 resonance), and sweep all p^2 symmetric circulants
            [1, 0, a, b, b, a, 0] on Cbar_7 over F_13 (169) and F_29 (841).
  - Part B: C_7^2 (49x49): verify rank_{F_p}((I+r_j^{-1}A) kron (I+r_k^{-1}A)) = 25 for p in {13, 29},
            sweep all 13^2 = 169 matrices I_49 + a A_1 + b A_2 mod 13, and check I_49 + c A(C_7^2) mod p.
            Cbar_7^{*2} (49x49): verify M_p kron M_p (using F_p rank-3 sym circulant if one exists, else
            universal clique-cover witness) fits with 0 non-edge violations and exact rank 9; sweep
            all 84 single-orbit perturbations + 126 same-coeff pair perturbations mod 13, plus
            I_49 + c A(Cbar_7^{*2}) mod p for p in {13, 29, 41, 43}.
  - Part C: Record Bukh-Cox floor minrk_F(C_7^2) >= ceil(3.5^2) = 13 > vartheta(C_7)^2 = 11.0069
            and whether any splitting prime drops C_7^2 < 16 or Cbar_7^{*2} < 9.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import time
from typing import Any

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085
SPLITTING_PRIMES = [13, 29, 41, 43]


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int64)
    IB = np.eye(B.shape[0], dtype=np.int64)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int64)
    return (P > 0).astype(np.int64)


def circulant(row: list[int], p: int) -> np.ndarray:
    n = len(row)
    return np.array([[row[(j - i) % n] % p for j in range(n)] for i in range(n)], dtype=np.int64)


def gf_rank(mat: np.ndarray, p: int) -> int:
    A = (mat.copy() % p).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        if inv != 1:
            A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def poly_roots_fp(coeffs: list[int], p: int) -> list[int]:
    """Find all distinct roots in F_p of sum_k coeffs[k] * x^(deg-k)."""
    roots = []
    for x in range(p):
        val = 0
        for cf in coeffs:
            val = (val * x + cf) % p
        if val == 0:
            roots.append(x)
    return roots


def verify_cubic_factorization(roots: list[int], coeffs: list[int], p: int) -> bool:
    assert len(roots) == 3, f"Expected 3 roots mod {p}, got {roots}"
    r0, r1, r2 = roots
    # (x - r0)(x - r1)(x - r2) = x^3 - (r0+r1+r2)x^2 + (r0r1+r0r2+r1r2)x - r0r1r2
    c0 = 1
    c1 = (-(r0 + r1 + r2)) % p
    c2 = (r0 * r1 + r0 * r2 + r1 * r2) % p
    c3 = (-(r0 * r1 * r2)) % p
    target = [cf % p for cf in coeffs]
    return [c0, c1, c2, c3] == target


def part_a_splitting_primes() -> dict[str, Any]:
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    I7 = np.eye(7, dtype=np.int64)

    prime_data: dict[str, Any] = {}
    circ_rank3_by_p: dict[int, list[list[int]]] = {}

    for p in SPLITTING_PRIMES:
        assert p % 7 in (1, 6), f"{p} is not a splitting prime mod 7"
        r_roots = poly_roots_fp([1, -1, -2, 1], p)   # x^3 - x^2 - 2x + 1 = 0 (x = -2 cos(2pi/7))
        y_roots = poly_roots_fp([1, 1, -2, -1], p)   # y^3 + y^2 - 2y - 1 = 0 (y =  2 cos(2pi/7))
        assert verify_cubic_factorization(r_roots, [1, -1, -2, 1], p)
        assert verify_cubic_factorization(y_roots, [1, 1, -2, -1], p)
        assert sorted((-y) % p for y in y_roots) == sorted(r_roots)

        c7_root_ranks = []
        for r in r_roots:
            rinv = pow(r, -1, p)
            rk = gf_rank((I7 + rinv * c7) % p, p)
            assert rk == 5, f"Expected rank 5 for p={p}, r={r}, got {rk}"
            c7_root_ranks.append({"r": r, "r_inv": rinv, "rank_I_plus_rinv_A": rk})

        # Also check all c in F_p for C_7 and Cbar_7
        c7_min_rk, c7_best_c = 7, []
        cb7_min_rk, cb7_best_c = 7, []
        for c in range(p):
            rk7 = gf_rank((I7 + c * c7) % p, p)
            if rk7 < c7_min_rk:
                c7_min_rk, c7_best_c = rk7, [c]
            elif rk7 == c7_min_rk:
                c7_best_c.append(c)

            rkc = gf_rank((I7 + c * cb7) % p, p)
            if rkc < cb7_min_rk:
                cb7_min_rk, cb7_best_c = rkc, [c]
            elif rkc == cb7_min_rk:
                cb7_best_c.append(c)

        entry: dict[str, Any] = {
            "p_mod_7": p % 7,
            "r_roots_x3_mx2_m2x_p1": r_roots,
            "y_roots_y3_py2_m2y_m1": y_roots,
            "C7_root_matrices": c7_root_ranks,
            "C7_min_rank_I_plus_cA": c7_min_rk,
            "C7_best_c": c7_best_c,
            "Cbar7_min_rank_I_plus_cA": cb7_min_rk,
            "Cbar7_best_c": cb7_best_c,
        }

        if p in (13, 29):
            hist: dict[int, int] = {}
            min_rk = 7
            rank3_rows: list[list[int]] = []
            for a in range(p):
                for b in range(p):
                    row = [1, 0, a, b, b, a, 0]
                    rk = gf_rank(circulant(row, p), p)
                    hist[rk] = hist.get(rk, 0) + 1
                    if rk < min_rk:
                        min_rk = rk
                    if rk == 3:
                        rank3_rows.append(row)
            assert min_rk >= 3, f"Impossible: minrk_F(Cbar_7)=3 violated at p={p}"
            circ_rank3_by_p[p] = rank3_rows
            entry["Cbar7_sym_circulant_sweep"] = {
                "total_matrices": p * p,
                "min_rank": min_rk,
                "n_rank3": len(rank3_rows),
                "sample_rank3_rows": rank3_rows[:5],
                "rank_histogram": {str(k): hist[k] for k in sorted(hist.keys())},
            }

        prime_data[str(p)] = entry

    # Explicitly assert the Chunk 20 p=13, c=3 -> 4 resonance
    assert prime_data["13"]["Cbar7_min_rank_I_plus_cA"] == 4
    assert 3 in prime_data["13"]["Cbar7_best_c"]
    return {"primes": prime_data, "_circ_rank3_by_p": circ_rank3_by_p}


def clique_cover_cb7() -> np.ndarray:
    w_cb7 = np.zeros((7, 7), dtype=np.int64)
    for cl in ((0, 2, 4), (1, 3, 5), (6,)):
        for i in cl:
            for j in cl:
                w_cb7[i, j] = 1
    return w_cb7


def part_b_products(circ_rank3_by_p: dict[int, list[list[int]]]) -> dict[str, Any]:
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    c7_sq = strong_product(c7, c7)
    cb7_or2 = comp_adj(c7_sq)
    I7 = np.eye(7, dtype=np.int64)
    I49 = np.eye(49, dtype=np.int64)

    # C_7^2 natural orbits: A_1 = A(C7) x I7 + I7 x A(C7), A_2 = A(C7) x A(C7)
    A1 = np.kron(c7, I7) + np.kron(I7, c7)
    A2 = np.kron(c7, c7)
    assert np.array_equal(A1 + A2, c7_sq)

    # C_7^2 Kronecker pairs of rank-5 root matrices over F_13 and F_29
    c7_sq_kron: dict[str, Any] = {}
    for p in (13, 29):
        r_roots = poly_roots_fp([1, -1, -2, 1], p)
        pair_ranks = []
        for r1 in r_roots:
            m1 = (I7 + pow(r1, -1, p) * c7) % p
            for r2 in r_roots:
                m2 = (I7 + pow(r2, -1, p) * c7) % p
                K = np.kron(m1, m2) % p
                assert np.all(np.diag(K) == 1)
                assert np.all(K[c7_sq == 0] == I49[c7_sq == 0])
                rk = gf_rank(K, p)
                assert rk == 25, f"Expected 25 for p={p}, got {rk}"
                pair_ranks.append({"r1": r1, "r2": r2, "rank": rk})
        c7_sq_kron[str(p)] = {"n_pairs": len(pair_ranks), "all_rank_25": True, "sample": pair_ranks[:3]}

    # Sweep all 13^2 = 169 matrices I_49 + a A_1 + b A_2 mod 13 on C_7^2
    c7_sq_f13_hist: dict[int, int] = {}
    c7_sq_f13_min = 49
    c7_sq_f13_best: list[list[int]] = []
    for a in range(13):
        for b in range(13):
            rk = gf_rank((I49 + a * A1 + b * A2) % 13, 13)
            c7_sq_f13_hist[rk] = c7_sq_f13_hist.get(rk, 0) + 1
            if rk < c7_sq_f13_min:
                c7_sq_f13_min = rk
                c7_sq_f13_best = [[a, b]]
            elif rk == c7_sq_f13_min and len(c7_sq_f13_best) < 5:
                c7_sq_f13_best.append([a, b])

    # I_49 + c A(C_7^2) mod p and I_49 + c A(Cbar_7^{*2}) mod p for p in {13, 29, 41, 43}
    c7_sq_I_plus_cA: dict[str, Any] = {}
    cb7_or2_I_plus_cA: dict[str, Any] = {}
    for p in SPLITTING_PRIMES:
        min7, bc7 = 49, []
        mincb, bccb = 49, []
        for c in range(p):
            r7 = gf_rank((I49 + c * c7_sq) % p, p)
            if r7 < min7:
                min7, bc7 = r7, [c]
            elif r7 == min7:
                bc7.append(c)
            rc = gf_rank((I49 + c * cb7_or2) % p, p)
            if rc < mincb:
                mincb, bccb = rc, [c]
            elif rc == mincb:
                bccb.append(c)
        c7_sq_I_plus_cA[str(p)] = {"min_rank": min7, "best_c": bc7}
        cb7_or2_I_plus_cA[str(p)] = {"min_rank": mincb, "best_c": bccb}

    # Cbar_7^{*2}: partition into 7 fine symmetric orbits
    fine_keys = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    fine_idx = {k: i for i, k in enumerate(fine_keys)}
    F_orbs = [np.zeros((49, 49), dtype=np.int64) for _ in range(7)]
    for i in range(49):
        x0, x1 = i // 7, i % 7
        for j in range(49):
            if cb7_or2[i, j] == 0:
                continue
            y0, y1 = j // 7, j % 7
            d0 = min(abs(x0 - y0), 7 - abs(x0 - y0))
            d1 = min(abs(x1 - y1), 7 - abs(x1 - y1))
            F_orbs[fine_idx[(min(d0, d1), max(d0, d1))]][i, j] = 1
    assert np.array_equal(sum(F_orbs), cb7_or2)

    # Verify M_p kron M_p for p in {13, 29}
    kron_cb7_info: dict[str, Any] = {}
    M13_base = None
    for p in (13, 29):
        if circ_rank3_by_p.get(p):
            row_p = circ_rank3_by_p[p][0]
            M_p = circulant(row_p, p)
            source = f"sym_circulant_{row_p}"
        else:
            M_p = clique_cover_cb7() % p
            source = "clique_cover_witness"
        assert gf_rank(M_p, p) == 3
        assert np.all(np.diag(M_p) == 1)
        assert np.all(M_p[(cb7 == 0) & (~np.eye(7, dtype=bool))] == 0)
        K49 = np.kron(M_p, M_p) % p
        violations = int(np.sum(K49[c7_sq == 1] != 0) + np.sum(np.diag(K49) != 1))
        assert violations == 0
        rk = gf_rank(K49, p)
        assert rk == 9
        kron_cb7_info[str(p)] = {
            "source": source,
            "base_rank": 3,
            "kron_rank": rk,
            "nonedge_and_diag_violations": violations,
        }
        if p == 13:
            M13_base = K49

    assert M13_base is not None
    # Sweep 7*12 = 84 single-orbit perturbations + 21*6 = 126 same-coeff pair perturbations mod 13
    single_hist: dict[int, int] = {}
    min_single_rk = 9
    best_single = None
    n_single = 0
    for k in range(7):
        for c_val in range(1, 13):
            rk = gf_rank((M13_base + c_val * F_orbs[k]) % 13, 13)
            single_hist[rk] = single_hist.get(rk, 0) + 1
            n_single += 1
            if rk < min_single_rk:
                min_single_rk = rk
                best_single = {"orbit": list(fine_keys[k]), "c": c_val, "rank": rk}

    pair_hist: dict[int, int] = {}
    min_pair_rk = 9
    best_pair = None
    n_pair = 0
    pair_cs = [1, 2, 3, 4, 10, 12]
    for k1 in range(7):
        for k2 in range(k1 + 1, 7):
            orb_sum = F_orbs[k1] + F_orbs[k2]
            for c_val in pair_cs:
                rk = gf_rank((M13_base + c_val * orb_sum) % 13, 13)
                pair_hist[rk] = pair_hist.get(rk, 0) + 1
                n_pair += 1
                if rk < min_pair_rk:
                    min_pair_rk = rk
                    best_pair = {"orbits": [list(fine_keys[k1]), list(fine_keys[k2])], "c": c_val, "rank": rk}

    assert n_single == 84 and n_pair == 126
    return {
        "C7_sq_kron_root_pairs": c7_sq_kron,
        "C7_sq_F13_2orb_sweep": {
            "total_matrices": 169,
            "min_rank": c7_sq_f13_min,
            "best_ab_samples": c7_sq_f13_best,
            "rank_histogram": {str(k): c7_sq_f13_hist[k] for k in sorted(c7_sq_f13_hist.keys())},
        },
        "C7_sq_I_plus_cA": c7_sq_I_plus_cA,
        "Cbar7_or2_I_plus_cA": cb7_or2_I_plus_cA,
        "Cbar7_or2_kron_Mp": kron_cb7_info,
        "Cbar7_or2_F13_perturbations": {
            "n_single_tested": n_single,
            "single_min_rank": min_single_rk,
            "single_best": best_single,
            "single_rank_histogram": {str(k): single_hist[k] for k in sorted(single_hist.keys())},
            "n_pair_tested": n_pair,
            "pair_coeffs": pair_cs,
            "pair_min_rank": min_pair_rk,
            "pair_best": best_pair,
            "pair_rank_histogram": {str(k): pair_hist[k] for k in sorted(pair_hist.keys())},
        },
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    pa_full = part_a_splitting_primes()
    circ_r3 = pa_full.pop("_circ_rank3_by_p")
    pb = part_b_products(circ_r3)
    dt = time.perf_counter() - t0

    c7_sq_min_all = min(
        [pb["C7_sq_F13_2orb_sweep"]["min_rank"]]
        + [pb["C7_sq_I_plus_cA"][str(p)]["min_rank"] for p in SPLITTING_PRIMES]
    )
    cb7_or2_min_all = min(
        [
            pb["Cbar7_or2_F13_perturbations"]["single_min_rank"],
            pb["Cbar7_or2_F13_perturbations"]["pair_min_rank"],
        ]
        + [pb["Cbar7_or2_I_plus_cA"][str(p)]["min_rank"] for p in SPLITTING_PRIMES]
    )
    return {
        "metadata": {
            "team": "Beta-F13-Splitting-Prime-Audit",
            "chunk": 21,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "splitting_primes": SPLITTING_PRIMES,
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_splitting_primes": pa_full["primes"],
        "part_b_products": pb,
        "part_c_bukh_cox_and_verdict": {
            "bukh_cox_minrk_C7_sq_floor": 13,
            "vartheta_C7_sq": float(VARTHETA_C7 ** 2),
            "vartheta_Cbar7_sq": float(VARTHETA_CBAR7 ** 2),
            "bukh_cox_exceeds_vartheta_C7_sq": bool(13 > VARTHETA_C7 ** 2),
            "min_rank_C7_sq_found": c7_sq_min_all,
            "min_rank_Cbar7_or2_found": cb7_or2_min_all,
            "any_C7_sq_below_16": bool(c7_sq_min_all < 16),
            "any_Cbar7_or2_below_9": bool(cb7_or2_min_all < 9),
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    vc = res["part_c_bukh_cox_and_verdict"]
    pb = res["part_b_products"]
    lines = [
        "# Chunk 21 — `Beta-F13-Splitting-Prime-Audit` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Splitting Primes `p in {13, 29, 41, 43}` (`p == +/-1 mod 7`)",
        "",
        "| `p` | `p mod 7` | `r` roots (`x^3-x^2-2x+1`) | `C_7` min rk (`I+cA`) | `Cbar_7` min rk (`I+cA`) | `best_c(Cbar_7)` | `Cbar_7` sym circ rk=3 |",
        "|---:|---:|---|---:|---:|---|---:|",
    ]
    for p in SPLITTING_PRIMES:
        d = res["part_a_splitting_primes"][str(p)]
        sc = d.get("Cbar7_sym_circulant_sweep")
        sc_str = f"{sc['n_rank3']}/{sc['total_matrices']}" if sc else "n/a"
        lines.append(
            f"| {p} | {d['p_mod_7']} | `{d['r_roots_x3_mx2_m2x_p1']}` | "
            f"{d['C7_min_rank_I_plus_cA']} | {d['Cbar7_min_rank_I_plus_cA']} | "
            f"`{d['Cbar7_best_c']}` | {sc_str} |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — `C_7^2` and `Cbar_7^{*2}` (`49x49`) Over Splitting Primes",
            "",
            f"- `C_7^2` `F_13` 2-orbit sweep (`I + a A_1 + b A_2`, 169 mats): min rank = `{pb['C7_sq_F13_2orb_sweep']['min_rank']}` at `{pb['C7_sq_F13_2orb_sweep']['best_ab_samples']}`",
            f"- `C_7^2` `I + c A(C_7^2)` min ranks: "
            + ", ".join(f"`p={p}:{pb['C7_sq_I_plus_cA'][str(p)]['min_rank']}`" for p in SPLITTING_PRIMES),
            f"- `Cbar_7^{{*2}}` `I + c A` min ranks: "
            + ", ".join(f"`p={p}:{pb['Cbar7_or2_I_plus_cA'][str(p)]['min_rank']}`" for p in SPLITTING_PRIMES),
            f"- `Cbar_7^{{*2}}` `M_13 kron M_13` (`{pb['Cbar7_or2_kron_Mp']['13']['source']}`): exact rank `{pb['Cbar7_or2_kron_Mp']['13']['kron_rank']}`",
            f"- `Cbar_7^{{*2}}` `M_29 kron M_29` (`{pb['Cbar7_or2_kron_Mp']['29']['source']}`): exact rank `{pb['Cbar7_or2_kron_Mp']['29']['kron_rank']}`",
            f"- `F_13` perturbations: single (`84`) min rank = `{pb['Cbar7_or2_F13_perturbations']['single_min_rank']}`; "
            f"pair (`126`) min rank = `{pb['Cbar7_or2_F13_perturbations']['pair_min_rank']}`",
            "",
            "## 3. Part C — Bukh–Cox Floor & Verdict",
            "",
            f"- Bukh–Cox floor: `minrk_F(C_7^2) >= ceil(3.5^2) = {vc['bukh_cox_minrk_C7_sq_floor']}` > `vartheta(C_7)^2 = {vc['vartheta_C7_sq']:.6f}`",
            f"- Min rank found on `C_7^2`: `{vc['min_rank_C7_sq_found']}` (`< 16`: `{vc['any_C7_sq_below_16']}`)",
            f"- Min rank found on `Cbar_7^{{*2}}`: `{vc['min_rank_Cbar7_or2_found']}` (`< 9`: `{vc['any_Cbar7_or2_below_9']}`)",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["part_c_bukh_cox_and_verdict"] == re_res["part_c_bukh_cox_and_verdict"]
        assert res["part_a_splitting_primes"] == re_res["part_a_splitting_primes"]
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | verdict={res['part_c_bukh_cox_and_verdict']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["part_c_bukh_cox_and_verdict"], indent=2))


if __name__ == "__main__":
    main()
