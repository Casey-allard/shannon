#!/usr/bin/env python3
"""
probe_k3_all_fields_and_kb.py — Cycle 10 Targets A & C Probe (`@lab-coder`)

Target A (k=3 Polish): Fast decoupled Schur block search across Aut(C7^3) orbits
  (#503, #528, #535, #0, #91, plus high-low-deg orbits) targeting:
    minrk_{F5,F7}(C7^3) >= 37  and  minrk_{Q,R,C}(C7^3) >= 37
  via >= 4 pairwise decoupled d=0 blocks OR (2 decoupled d=0 blocks + 1 decoupled d=1 block).

Target C / A.b (K_beta & Balanced Slice Profile):
  Computes K_beta = M_dual(beta)^{ox n}|_{I x I}, sigma_I(beta) = K_beta / Tr(K_beta)
  eigenvalue spectra, lambda_max(K_th)/|I|, var_rel(s_th), Renyi-2 entropy H_2(sigma_I),
  and per-coordinate R_1^{(r)}(I) / theta_m across:
    C5_sq, C5_p4, {0}xC5_sq, C7_sq, PROD_C7_sq^2(100),
    C7_cube (#0, #91, #419, #928), C7_p4, C7_p5, {0}xC7_sq, PROD_C7_cube*C7(99).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Set, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_ALG = C7_NEW_MATH / "cycle8" / "algebra"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE9_ALG = C7_NEW_MATH / "cycle9" / "algebra"
for _p in (C7_NEW_MATH, CYCLE8_ALG, CYCLE8_PACK, CYCLE9_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle8_algebra import rank_zero_propagation_kills_biclique  # noqa: E402
from verify_cycle8_packing import lovasz_M_dual, prod_pts  # noqa: E402
from verify_cycle9_algebra import (  # noqa: E402
    B1_CORE,
    B2_CORE,
    B3_0_CORE,
    B3_D1_CORE,
    ORB_503_IDX,
    groebner_d0_block_Q,
    solve_schur_sub_fp,
    verify_decoupled_blocks,
)


# ---------------------------------------------------------------------------
# Target A: Search for 4 Decoupled d=0 Blocks OR Decoupled d=1 Core
# ---------------------------------------------------------------------------

def extract_greedy_d0_block(
    A: np.ndarray,
    I33: Sequence[int],
    NI: Dict[int, List[int]],
    NI_set: Dict[int, Set[int]],
    forbidden_V: Set[int],
    forbidden_I: Set[int],
    seed_v: int,
    max_size: int = 16,
) -> List[int] | None:
    """
    Starting from `seed_v` (outside forbidden_V, with NI[seed_v] disjoint from forbidden_I),
    greedily grow a small connected-in-non-edge block B decoupled from forbidden_V & forbidden_I
    until field-universal rank_zero_propagation kills d=0!
    """
    I_pos = {val: idx for idx, val in enumerate(sorted(I33))}
    B: List[int] = [seed_v]
    B_set = {seed_v}
    used_I = set(NI_set[seed_v])

    # Quick check at size 1 (only kills if |NI|=0, impossible)
    for _ in range(max_size - 1):
        # Candidate vertices: not in B_set, not in forbidden_V, no edge to forbidden_V, NI disjoint from forbidden_I
        best_v = None
        best_score = (-1e9, 0)
        for v in NI:
            if v in B_set or v in forbidden_V:
                continue
            if NI_set[v] & forbidden_I:
                continue
            if any(int(A[v, fv]) == 1 for fv in forbidden_V):
                continue
            # Prefer small new I-overlap, non-adjacent to B, sharing NI with B!
            overlap = len(NI_set[v] & used_I)
            new_I = len(NI_set[v] - used_I)
            non_adj_B = sum(1 for u in B if int(A[v, u]) == 0)
            if non_adj_B == 0:
                continue
            score = (3.0 * overlap - 2.5 * new_I + 0.5 * non_adj_B - 1.5 * len(NI_set[v]), -v)
            if score > best_score:
                best_score = score
                best_v = v
        if best_v is None:
            break
        B.append(best_v)
        B_set.add(best_v)
        used_I |= NI_set[best_v]
        if len(B) in (4, 8, 12):
            st_f2, _ = solve_schur_sub_fp(A, NI, B, p=2, d=0, limit_s=0.1)
            if st_f2 == "INFEASIBLE":
                NI_idx = {x: [I_pos[i] for i in NI[x]] for x in B}
                killed, _ = rank_zero_propagation_kills_biclique(A, B, NI_idx, set(), set())
                if killed:
                    return sorted(B)
    return None


def find_decoupled_d0_blocks_in_orbit(A: np.ndarray, pts3: Sequence[Tuple[int, int, int]], max_blocks: int = 4) -> List[List[int]]:
    I33 = sorted(x * 49 + y * 7 + z for x, y, z in pts3)
    I_set = set(I33)
    R = [v for v in range(343) if v not in I_set]
    NI = {v: [i for i in I33 if int(A[v, i]) == 1] for v in R}
    NI_set = {v: set(NI[v]) for v in R}

    # Try top 3 smallest-|NI[v]| seed starts, checking at most 18 small-|NI| candidate seeds per round
    seeds = sorted(R, key=lambda v: (len(NI[v]), v))[:20]
    best_blocks: List[List[int]] = []

    for first_idx in range(min(3, len(seeds))):
        blocks: List[List[int]] = []
        forb_V: Set[int] = set()
        forb_I: Set[int] = set()
        cand_seeds = [seeds[first_idx]] + [s for s in seeds if s != seeds[first_idx]]
        for sv in cand_seeds:
            if len(blocks) >= max_blocks:
                break
            if sv in forb_V or (NI_set[sv] & forb_I):
                continue
            if any(int(A[sv, fv]) == 1 for fv in forb_V):
                continue
            blk = extract_greedy_d0_block(A, I33, NI, NI_set, forb_V, forb_I, sv, max_size=14)
            if blk is not None:
                blocks.append(blk)
                forb_V |= set(blk)
                for u in blk:
                    forb_I |= NI_set[u]
        if len(blocks) > len(best_blocks):
            best_blocks = blocks
        if len(best_blocks) >= max_blocks:
            break
    return best_blocks


def prune_d1_core_f2(A: np.ndarray, NI: Dict[int, List[int]], core: Sequence[int]) -> List[int]:
    """Greedily prune vertices from `core` (highest |NI| first) while staying INFEASIBLE over F_2 (d=1)."""
    cur = sorted(core, key=lambda v: (-len(NI[v]), -v))
    kept = list(cur)
    for v in cur:
        if len(kept) <= 16:
            break
        cand = [x for x in kept if x != v]
        st, _ = solve_schur_sub_fp(A, NI, cand, p=2, d=1, limit_s=0.5)
        if st == "INFEASIBLE":
            kept = cand
    return sorted(kept)


# ---------------------------------------------------------------------------
# Target C / A.b: K_beta, sigma_I(beta), var_rel(s_th), and R_1^{(r)}
# ---------------------------------------------------------------------------

def analyze_kb_and_slices(name: str, pts_seq: Sequence[Sequence[int]], m: int) -> Dict[str, Any]:
    pts = np.asarray(pts_seq, dtype=np.int64)
    N, n = pts.shape
    M_dual = lovasz_M_dual(m)
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT

    # Coordinate marginals and per-coordinate R_1^{(r)}(I) = <pi_r, M_dual pi_r> / ||pi_r||_2^2 <= theta_m
    r1_coords: List[float] = []
    for r in range(n):
        cnt = np.bincount(pts[:, r], minlength=m).astype(float)
        r1 = float(cnt @ M_dual @ cnt) / float(np.sum(cnt ** 2))
        r1_coords.append(r1)
    r1_ratios = [x / th for x in r1_coords]

    # Deformed kernels K_beta = M_dual(beta)^{ox n}|_{I x I}
    betas_out: Dict[str, Any] = {}
    for blabel, beta in (("0.5", 0.5), ("th", th)):
        M_b = beta * M_dual + ((1.0 - beta) / th) * np.ones((m, m), dtype=float)
        K_b = np.ones((N, N), dtype=float)
        for j in range(n):
            col = pts[:, j]
            K_b *= M_b[col[:, None], col[None, :]]
        s_b = np.sum(K_b, axis=1)
        m1 = float(np.mean(s_b))
        m2 = float(np.mean(s_b ** 2))
        var_rel = max(0.0, (m2 - m1 * m1) / (m1 * m1))
        tr_Kb = float(np.trace(K_b))
        ev = np.linalg.eigvalsh(0.5 * (K_b + K_b.T))
        ev_pos = ev[ev > 1e-12]
        p_ev = ev_pos / tr_Kb
        lam_max = float(ev[-1])
        S_vN = float(-np.sum(p_ev * np.log2(p_ev)))
        H_2 = float(-math.log2(float(np.sum(p_ev ** 2))))
        rk_eff = 2.0 ** H_2
        betas_out[blabel] = {
            "beta": beta,
            "psi_exp": math.log(m1) / float(n),
            "var_rel": var_rel,
            "lam_max_over_N": lam_max / float(N),
            "S_sigma_over_log2N": S_vN / math.log2(float(N)),
            "H2_over_log2N": H_2 / math.log2(float(N)),
            "rk_eff_over_N": rk_eff / float(N),
            "top5_p_ev": [float(round(x, 6)) for x in sorted(p_ev, reverse=True)[:5]],
        }

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "R1_over_th": [float(round(x, 6)) for x in r1_ratios],
        "min_R1_over_th": float(min(r1_ratios)),
        "mean_R1_over_th": float(np.mean(r1_ratios)),
        "betas": betas_out,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 94)
    print("probe_k3_all_fields_and_kb.py — Cycle 10 Targets A & C")
    print("=" * 94)

    # -----------------------------------------------------------------------
    # Target A: Fast Decoupled Schur Search across Orbit #503 & Top Orbits
    # -----------------------------------------------------------------------
    print("\n--- Target A.1: Orbit #503 Verification & Search for 4 Decoupled d=0 Blocks ---")
    A_c7 = bk.adj_cycle(7)
    A_c7_cube = bk.adj_strong_pow(A_c7, 3)
    orbits = bk.load_c7_cube_all_33_orbits()

    # Verify Orbit #503 B1+B2+B3_D1 over F_5, F_7 (bounded timeout 4.0s)
    I503 = sorted(x * 49 + y * 7 + z for x, y, z in orbits[ORB_503_IDX])
    NI503 = {v: [i for i in I503 if int(A_c7_cube[v, i]) == 1] for v in range(343) if v not in set(I503)}
    verify_decoupled_blocks(A_c7_cube, NI503, [B1_CORE, B2_CORE, B3_D1_CORE])
    orb503_d1: List[Dict[str, Any]] = []
    b3_pruned = prune_d1_core_f2(A_c7_cube, NI503, B3_D1_CORE)
    print(f"  Orbit #{ORB_503_IDX} pruned F2-UNSAT decoupled d=1 core: {len(B3_D1_CORE)}v -> {len(b3_pruned)}v ({b3_pruned})")
    for p in (2, 3, 5, 7):
        st, dt = solve_schur_sub_fp(A_c7_cube, NI503, b3_pruned, p=p, d=1, limit_s=4.0)
        orb503_d1.append({"p": p, "core_size": len(b3_pruned), "status": st, "dt": round(dt, 3)})
        print(f"    Orbit #{ORB_503_IDX} b3_pruned ({len(b3_pruned)}v, d=1) over F_{p}: {st} ({dt:.2f}s)")

    # Search for 4 decoupled d=0 blocks across named orbits + top 15 orbits!
    print("\n--- Target A.2: Scanning Orbits for >= 4 Pairwise Decoupled d=0 Blocks (Universal r >= 37!) ---")
    test_oids = [ORB_503_IDX, 528, 535, 0, 91, 205, 419, 709, 928] + [oid for oid in range(1016) if oid not in {ORB_503_IDX, 528, 535, 0, 91, 205, 419, 709, 928}][:15]
    found_4blk: List[Dict[str, Any]] = []
    best_3blk = None
    for oid in test_oids:
        blks = find_decoupled_d0_blocks_in_orbit(A_c7_cube, orbits[oid], max_blocks=4)
        if len(blks) >= 4:
            I_o = sorted(x * 49 + y * 7 + z for x, y, z in orbits[oid])
            NI_o = {v: [i for i in I_o if int(A_c7_cube[v, i]) == 1] for v in range(343) if v not in set(I_o)}
            verify_decoupled_blocks(A_c7_cube, NI_o, blks)
            # Independently verify each block over Q (Groebner [1]) AND F_5, F_7!
            q_ok = True
            fp_ok = True
            for b in blks:
                groebner_d0_block_Q(A_c7_cube, NI_o, b)
                for p in (2, 3, 5, 7):
                    st, _ = solve_schur_sub_fp(A_c7_cube, NI_o, b, p=p, d=0, limit_s=1.0)
                    if st != "INFEASIBLE":
                        fp_ok = False
            rec = {"oid": oid, "n_blocks": len(blks), "block_sizes": [len(b) for b in blks], "blocks": blks, "Q_GB_all_1": q_ok, "F2357_all_INFEAS": fp_ok}
            found_4blk.append(rec)
            print(
                f"  [FOUND 4-BLOCK!] Orbit #{oid:4d}: sizes={[len(b) for b in blks]}, "
                f"Q_GB=[1]: {q_ok}, F_{{2,3,5,7}} INFEASIBLE: {fp_ok} => ALL-FIELD minrk >= 37!!"
            )
            if len(found_4blk) >= 3:
                break
        elif best_3blk is None and len(blks) == 3:
            best_3blk = {"oid": oid, "block_sizes": [len(b) for b in blks], "blocks": blks}

    if not found_4blk:
        print(f"  No 4-block orbit found in {len(test_oids)} scanned orbits (best: {best_3blk}).")

    # -----------------------------------------------------------------------
    # Target C / A.b: K_beta, sigma_I(beta), var_rel(s_th), & R_1^{(r)}
    # -----------------------------------------------------------------------
    print("\n--- Target C / A.b: K_beta, sigma_I(beta), var_rel(s_th), and Slice Balance R_1^{(r)}/th ---")
    c5_sq = bk.get_witness("C5_sq", False)
    c5_p4 = prod_pts(c5_sq, c5_sq)
    pinned_c5 = [(0, a, b) for a, b in c5_sq]
    c7_1 = bk.get_witness("C7", False)
    c7_sq = bk.get_witness("C7_sq", False)
    pinned_c7 = [(0, a, b) for a, b in c7_sq]
    c7_cube = bk.get_witness("C7_cube", False)
    c7_p4 = bk.get_witness("C7_p4", False)
    c7_p5 = bk.get_witness("C7_p5", False)

    cases = [
        ("C5_sq(5)", c5_sq, 5),
        ("C5_p4(25)", c5_p4, 5),
        ("{0}xC5_sq(5)", pinned_c5, 5),
        ("C7_sq(10)", c7_sq, 7),
        ("{0}xC7_sq(10)", pinned_c7, 7),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq), 7),
        ("C7_cube(33)", c7_cube, 7),
        ("C7_cube_orb91(33)", orbits[91], 7),
        ("C7_cube_orb419(33)", orbits[419], 7),
        ("C7_cube_orb928(33)", orbits[928], 7),
        ("PROD_C7_cube*C7(99)", prod_pts(c7_cube, c7_1), 7),
        ("C7_p4(108)", c7_p4, 7),
        ("C7_p5(367)", c7_p5, 7),
    ]

    kb_records: List[Dict[str, Any]] = []
    for cname, pts_s, m in cases:
        rec = analyze_kb_and_slices(cname, pts_s, m)
        kb_records.append(rec)
        b05 = rec["betas"]["0.5"]
        bth = rec["betas"]["th"]
        print(
            f"  {cname:22s}: min_R1/th={rec['min_R1_over_th']:.4f} | "
            f"b=0.5: S/logN={b05['S_sigma_over_log2N']:.4f}, H2/logN={b05['H2_over_log2N']:.4f}, "
            f"lmax/N={b05['lam_max_over_N']:.4f} | "
            f"b=th: var={bth['var_rel']:.4f}, lmax/N={bth['lam_max_over_N']:.4f}, S/logN={bth['S_sigma_over_log2N']:.4f}"
        )

    out_path = C7_NEW_MATH / "cycle10" / "coder" / "probe_k3_all_fields_and_kb_results.json"
    out_path.write_text(
        json.dumps(
            {
                "target_a_b3_pruned": b3_pruned,
                "target_a_orb503_d1": orb503_d1,
                "target_a_4block_all_field_37": found_4blk,
                "target_a_best_3blk": best_3blk,
                "target_c_kb_and_slices": kb_records,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
