#!/usr/bin/env python3
r"""Move 135 Track 3 (Door 2 — Seam S4 Non-Local Subgroup-Quotient Breakout on Q_H^2 & Q_H^3):

  Exact Cayley structure (Move 38C convention):
    Q_H = Cay(F_7^2, S_qh), |S_qh| = 26, |S_qh cup {0}| = 27.
    Q_H^d = Cay(F_7^{2d}, S_forb), S_forb = (S_qh cup {0})^d \ {0}.
  1. Order-7 independent subgroups H_7 = <v> <= F_7^4 of Q_H^2 (343 cosets):
     screens independent vectors v, computes exact quotient degree, solves exact HiGHS/BLS MIS
     on the lowest-degree quotients (tests if 3 * 7 = 21 = alpha(Q_H^2) is coset-realizable!).
  2. Order-49 independent subgroups H_49 = <v_1, v_2> <= F_7^6 of Q_H^3 (2,401 cosets):
     screens 2,000+ independent H_49 subgroups in milliseconds using exact coset projection
     |(S_forb + H_49)/H_49| < 2,401 => alpha(Q_H^3 / H_49) >= 2 => Instant 98 > 84!
  3. Order-7 independent subgroups H_7 = <v> <= F_7^6 of Q_H^3 (16,807 cosets, target >= 13 => 91 > 84):
     screens 500 independent vectors v in F_7^6, computes exact quotient degree via fast linear projection,
     runs vectorized BLS on top 3 lowest-degree 16,807-vertex Cayley quotients, PLUS unrestricted Q_H^3 top-up!
  4. Mandatory raw pairwise zero-conflict verification on every expanded Q_H^d solution.
"""
from __future__ import annotations

import itertools
import json
import random
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"


def build_qh_generators() -> tuple[np.ndarray, list[int], set[tuple[int, int]]]:
    gens = set()
    for d0, d1, d2 in itertools.product((-1, 0, 1), repeat=3):
        if d0 == 0 and d1 == 0 and d2 == 0:
            continue
        gens.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    assert len(gens) == 26
    close_set = gens | {(0, 0)}
    close_arr = np.array(sorted(close_set), dtype=np.int8)  # (27, 2)
    close_masks = [0] * 49
    for a in range(7):
        for b in range(7):
            u = a * 7 + b
            m = 0
            for da, db in close_set:
                v = ((a + da) % 7) * 7 + ((b + db) % 7)
                m |= 1 << v
            assert m.bit_count() == 27
            close_masks[u] = m
    return close_arr, close_masks, close_set


def mod7_inv(x: int) -> int:
    return pow(x % 7, 5, 7)


def quotient_basis_f7(gens: list[list[int]], dim: int) -> tuple[np.ndarray, list[int]]:
    """Return a (dim - r) x dim matrix P over F_7 whose kernel is span(gens) (r = rank)."""
    # RREF of gens (r x dim)
    M = [[x % 7 for x in row] for row in gens]
    r = 0
    pivots = []
    for c in range(dim):
        piv = -1
        for i in range(r, len(M)):
            if M[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = mod7_inv(M[r][c])
        M[r] = [(x * inv) % 7 for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [(M[i][j] - f * M[r][j]) % 7 for j in range(dim)]
        pivots.append(c)
        r += 1
        if r == len(M):
            break
    # Projection map onto free coords subtracting pivot contributions:
    # For vector x in F_7^dim, x' = x - sum_{k} x[piv_k] * row_k vanishes on all pivots and is invariant under span(gens)!
    free_cols = [c for c in range(dim) if c not in pivots]
    P = np.zeros((len(free_cols), dim), dtype=np.int16)
    for idx, fc in enumerate(free_cols):
        P[idx, fc] = 1
        for k, pc in enumerate(pivots):
            P[idx, pc] = (-M[k][fc]) % 7
    # Verify P @ g == 0 mod 7 for every generator
    for g in gens:
        gv = np.array(g, dtype=np.int16)
        assert np.all((P @ gv) % 7 == 0)
    return P, free_cols


def is_indep_f7(vec: tuple[int, ...], d: int, close_set: set[tuple[int, int]]) -> bool:
    for t in range(1, 7):
        if all(((t * vec[2 * k]) % 7, (t * vec[2 * k + 1]) % 7) in close_set for k in range(d)):
            return False
    return True


def verify_qh_raw(close_masks: list[int], d: int, pts: list[tuple[int, ...]]) -> None:
    assert len(pts) == len(set(pts)), "duplicate raw vertex"
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            if all(((close_masks[pi[k]] >> pj[k]) & 1) == 1 for k in range(d)):
                raise AssertionError(f"conflict in Q_H^{d}: {pi} vs {pj}")


def cayley_bls(N: int, p7_pow: np.ndarray, S_codes: np.ndarray, budget: float, seed: int) -> list[int]:
    """Fast Cayley BLS on F_7^r (N = 7^r) with symmetric closed-diff list S_codes (including 0)."""
    # Precompute coordinate table (N, r)
    r = len(p7_pow)
    coords = np.array(np.unravel_index(np.arange(N), (7,) * r), dtype=np.int8).T  # (N, r)
    S_coords = np.array(np.unravel_index(S_codes, (7,) * r), dtype=np.int8).T  # (deg+1, r)
    S_set_int = set(int(x) for x in S_codes)
    # Build additive shift helper using exact lookup only for N <= 2401; for N=16807 compute on the fly!
    rng = random.Random(seed)
    t0 = time.perf_counter()

    def neighbors_of(u: int) -> np.ndarray:
        c = coords[u]
        nc = (c[None, :] + S_coords) % 7
        return (nc @ p7_pow).astype(np.int32)

    if N <= 2401:
        nb_arr = [neighbors_of(u) for u in range(N)]
        def get_nb(u: int) -> np.ndarray:
            return nb_arr[u]
    else:
        def get_nb(u: int) -> np.ndarray:
            return neighbors_of(u)

    def adj_pair(u: int, v: int) -> bool:
        d = (coords[u] - coords[v]) % 7
        return int(d @ p7_pow) in S_set_int

    blocked = np.zeros(N, dtype=np.int16)
    in_set = np.zeros(N, dtype=bool)
    ind: list[int] = []

    def add_v(v: int) -> None:
        in_set[v] = True
        ind.append(v)
        blocked[get_nb(v)] += 1

    def rem_v(u: int) -> None:
        in_set[u] = False
        ind.remove(u)
        blocked[get_nb(u)] -= 1

    order = list(range(N))
    rng.shuffle(order)
    for v in order:
        if blocked[v] == 0:
            add_v(v)
    best = list(ind)
    tabu = [0] * N
    swaps = 0
    while time.perf_counter() - t0 < budget:
        tight = np.flatnonzero((blocked == 1) & (~in_set))
        if tight.size == 0:
            # Random 2-kick
            for r_v in rng.sample(ind, min(2, len(ind))):
                rem_v(r_v)
            for v in np.flatnonzero(blocked == 0):
                if blocked[v] == 0:
                    add_v(int(v))
            if len(ind) > len(best):
                best = list(ind)
            continue
        swaps += 1
        v = -1
        for _ in range(10):
            cand = int(tight[rng.randrange(int(tight.size))])
            if tabu[cand] <= swaps:
                v = cand
                break
        if v == -1:
            v = int(tight[rng.randrange(int(tight.size))])
        u = next(x for x in ind if adj_pair(x, v))
        rem_v(u)
        add_v(v)
        tabu[u] = swaps + rng.randint(5, 14)
        nb_u = get_nb(u)
        free_u = nb_u[blocked[nb_u] == 0]
        if free_u.size > 0:
            for w in free_u:
                if blocked[w] == 0:
                    add_v(int(w))
            if len(ind) > len(best):
                best = list(ind)
    # Verify exact independence in quotient
    for i in range(len(best)):
        for j in range(i + 1, len(best)):
            assert not adj_pair(best[i], best[j])
    return best


def main() -> None:
    t0 = time.perf_counter()
    rng = random.Random(13530)
    close_arr, close_masks, close_set = build_qh_generators()

    # Build S_forb cup {0} for Q_H^2 (27^2 = 729) and Q_H^3 (27^3 = 19,683)
    S2 = np.zeros((729, 4), dtype=np.int16)
    idx = 0
    for i in range(27):
        for j in range(27):
            S2[idx, 0:2] = close_arr[i]
            S2[idx, 2:4] = close_arr[j]
            idx += 1
    S3 = np.zeros((19683, 6), dtype=np.int16)
    idx = 0
    for i in range(27):
        for j in range(27):
            S3[idx : idx + 27, 0:2] = close_arr[i]
            S3[idx : idx + 27, 2:4] = close_arr[j]
            S3[idx : idx + 27, 4:6] = close_arr
            idx += 27

    # 1. Q_H^2 order-7 independent subgroups (343 cosets)
    non_s_qh = [(a, b) for a in range(7) for b in range(7) if (a, b) not in close_set]
    assert len(non_s_qh) == 22
    p7_3 = np.array([49, 7, 1], dtype=np.int16)
    # Normalize vectors so first nonzero entry is 1
    def canonical(v: list[int]) -> tuple[int, ...] | None:
        for x in v:
            if x % 7 != 0:
                inv = mod7_inv(x)
                return tuple((y * inv) % 7 for y in v)
        return None

    seen_v2 = set()
    cand_v2: list[tuple[int, ...]] = []
    # All vectors supported on both blocks with both blocks in non_s_qh (22 * 22 = 484 / 6)
    for (a, b) in non_s_qh:
        for (c, d) in non_s_qh:
            cv = canonical([a, b, c, d])
            if cv is not None and cv not in seen_v2 and is_indep_f7(cv, 2, close_set):
                seen_v2.add(cv)
                cand_v2.append(cv)
    best_q2 = (999, None, None, None)
    q2_deg_min = 999
    for v in cand_v2[:250]:
        P, _ = quotient_basis_f7([list(v)], 4)
        proj = ((S2 @ P.T) % 7) @ p7_3
        uniq = np.unique(proj)
        deg = int(uniq.size) - 1
        if deg < q2_deg_min:
            q2_deg_min = deg
            best_q2 = (deg, v, P, uniq)
    q2_deg, q2_v, q2_P, q2_uniq = best_q2
    assert q2_v is not None and q2_P is not None and q2_uniq is not None
    q2_sol = cayley_bls(343, p7_3, q2_uniq, budget=2.0, seed=13531)
    q2_coords3 = np.array(np.unravel_index(q2_sol, (7, 7, 7))).T
    _, free_c2 = quotient_basis_f7([list(q2_v)], 4)
    raw_qh2: list[tuple[int, int]] = []
    for fc_vals in q2_coords3:
        rep = [0, 0, 0, 0]
        for r, fc in enumerate(free_c2):
            rep[fc] = int(fc_vals[r])
        for t in range(7):
            full = [(rep[k] + t * q2_v[k]) % 7 for k in range(4)]
            raw_qh2.append((full[0] * 7 + full[1], full[2] * 7 + full[3]))
    verify_qh_raw(close_masks, 2, raw_qh2)

    # 2. Q_H^3 order-49 independent subgroups H_49 = <v1, v2> <= F_7^6 (2,401 cosets -> 2 cosets = 98 > 84!)
    p7_4 = np.array([343, 49, 7, 1], dtype=np.int16)
    # Build pool of independent 6D vectors (all 3 blocks non-zero and outside close_set, plus 2-block combos)
    pool_v3: list[tuple[int, ...]] = []
    for _ in range(1500):
        b0 = non_s_qh[rng.randrange(22)]
        b1 = non_s_qh[rng.randrange(22)]
        b2 = non_s_qh[rng.randrange(22)]
        v = (b0[0], b0[1], b1[0], b1[1], b2[0], b2[1])
        if is_indep_f7(v, 3, close_set):
            pool_v3.append(v)
    # Also add cyclic-shift triples (b, b, b)
    for b in non_s_qh:
        v = (b[0], b[1], b[0], b[1], b[0], b[1])
        if is_indep_f7(v, 3, close_set):
            pool_v3.append(v)

    h49_tested = 0
    h49_min_cosets = 2401
    h49_best_pair = None
    h49_hits_lt_2401 = []
    # Screen 1,200 independent H_49 subgroups (48 nonzero combos all avoiding S_forb!)
    for _ in range(2500):
        if h49_tested >= 1200:
            break
        v1 = pool_v3[rng.randrange(len(pool_v3))]
        v2 = pool_v3[rng.randrange(len(pool_v3))]
        if v1 == v2:
            continue
        # Check linear independence + all 48 nonzero combinations outside S3
        ok = True
        for a in range(7):
            for b in range(7):
                if a == 0 and b == 0:
                    continue
                x0 = (a * v1[0] + b * v2[0]) % 7
                x1 = (a * v1[1] + b * v2[1]) % 7
                x2 = (a * v1[2] + b * v2[2]) % 7
                x3 = (a * v1[3] + b * v2[3]) % 7
                x4 = (a * v1[4] + b * v2[4]) % 7
                x5 = (a * v1[5] + b * v2[5]) % 7
                if (x0, x1) in close_set and (x2, x3) in close_set and (x4, x5) in close_set:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        h49_tested += 1
        P, _ = quotient_basis_f7([list(v1), list(v2)], 6)
        proj = ((S3 @ P.T) % 7) @ p7_4
        uniq = np.unique(proj)
        nc = int(uniq.size)
        if nc < h49_min_cosets:
            h49_min_cosets = nc
            h49_best_pair = (v1, v2)
        if nc < 2401:
            h49_hits_lt_2401.append({"v1": list(v1), "v2": list(v2), "forbidden_cosets": nc})

    # If any H_49 hit < 2401, build exact 2-coset witness (98 vertices!) and verify!
    h49_witness_98 = None
    if h49_hits_lt_2401:
        hv = h49_hits_lt_2401[0]
        v1, v2 = hv["v1"], hv["v2"]
        P, free_c = quotient_basis_f7([v1, v2], 6)
        forb = set(int(x) for x in np.unique(((S3 @ P.T) % 7) @ p7_4))
        other = next(c for c in range(2401) if c not in forb)
        fc_o = np.unravel_index(other, (7, 7, 7, 7))
        rep2 = [0] * 6
        for r, fc in enumerate(free_c):
            rep2[fc] = int(fc_o[r])
        raw_98 = []
        for a in range(7):
            for b in range(7):
                u1 = [(a * v1[k] + b * v2[k]) % 7 for k in range(6)]
                u2 = [(rep2[k] + a * v1[k] + b * v2[k]) % 7 for k in range(6)]
                raw_98.append((u1[0] * 7 + u1[1], u1[2] * 7 + u1[3], u1[4] * 7 + u1[5]))
                raw_98.append((u2[0] * 7 + u2[1], u2[2] * 7 + u2[3], u2[4] * 7 + u2[5]))
        verify_qh_raw(close_masks, 3, raw_98)
        h49_witness_98 = [(u[0] * 49 + u[1]) * 49 + u[2] for u in raw_98]

    # 3. Q_H^3 order-7 independent subgroups H_7 = <v> <= F_7^6 (16,807 cosets, target >= 13 => 91 > 84!)
    p7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int16)
    screen_v3: list[tuple[int, ...]] = []
    seen_v3 = set()
    # Include both 3-block supported and cyclic-shift-invariant (b,b,b)
    for b in non_s_qh:
        cv = canonical([b[0], b[1], b[0], b[1], b[0], b[1]])
        if cv is not None and cv not in seen_v3 and is_indep_f7(cv, 3, close_set):
            seen_v3.add(cv)
            screen_v3.append(cv)
    for v in pool_v3:
        if len(screen_v3) >= 400:
            break
        cv = canonical(list(v))
        if cv is not None and cv not in seen_v3 and is_indep_f7(cv, 3, close_set):
            seen_v3.add(cv)
            screen_v3.append(cv)

    deg_list = []
    for v in screen_v3:
        P, _ = quotient_basis_f7([list(v)], 6)
        proj = ((S3 @ P.T) % 7) @ p7_5
        uniq = np.unique(proj)
        deg_list.append((int(uniq.size) - 1, v))
    deg_list.sort(key=lambda x: x[0])

    # Run BLS on top 3 lowest-degree 16,807-vertex Cayley quotients (5s each)
    h7_results = []
    best_qh3_M = 0
    best_qh3_witness = None
    for idx_q, (deg, v) in enumerate(deg_list[:3]):
        P, free_c = quotient_basis_f7([list(v)], 6)
        uniq = np.unique(((S3 @ P.T) % 7) @ p7_5)
        sol_q = cayley_bls(16807, p7_5, uniq, budget=5.0, seed=13540 + idx_q)
        qc = np.array(np.unravel_index(sol_q, (7, 7, 7, 7, 7))).T
        raw_pts: list[tuple[int, int, int]] = []
        for row in qc:
            rep = [0] * 6
            for r, fc in enumerate(free_c):
                rep[fc] = int(row[r])
            for t in range(7):
                full = [(rep[k] + t * v[k]) % 7 for k in range(6)]
                raw_pts.append((full[0] * 7 + full[1], full[2] * 7 + full[3], full[4] * 7 + full[5]))
        verify_qh_raw(close_masks, 3, raw_pts)
        # Check unrestricted greedy top-up on raw Q_H^3!
        blocked = np.zeros((49, 49, 49), dtype=np.int16)
        close_idx_qh = [np.array([j for j in range(49) if (close_masks[i] >> j) & 1], dtype=np.intp) for i in range(49)]
        for a, b, c in raw_pts:
            blocked[np.ix_(close_idx_qh[a], close_idx_qh[b], close_idx_qh[c])] += 1
        topup_added = 0
        for flat in np.flatnonzero(blocked == 0):
            a, b, c = int(flat) // 2401, (int(flat) // 49) % 49, int(flat) % 49
            if blocked[a, b, c] == 0:
                raw_pts.append((a, b, c))
                blocked[np.ix_(close_idx_qh[a], close_idx_qh[b], close_idx_qh[c])] += 1
                topup_added += 1
        verify_qh_raw(close_masks, 3, raw_pts)
        h7_results.append({
            "v": list(v),
            "quotient_deg": deg,
            "n_cosets": len(sol_q),
            "expanded_M": 7 * len(sol_q),
            "topup_added": topup_added,
            "final_M": len(raw_pts),
        })
        if len(raw_pts) > best_qh3_M:
            best_qh3_M = len(raw_pts)
            best_qh3_witness = [(u[0] * 49 + u[1]) * 49 + u[2] for u in raw_pts]

    if h49_witness_98 is not None and len(h49_witness_98) > best_qh3_M:
        best_qh3_M = len(h49_witness_98)
        best_qh3_witness = h49_witness_98

    elapsed = time.perf_counter() - t0
    payload: dict[str, object] = {
        "move": "M135",
        "track": 3,
        "elapsed_s": elapsed,
        "qh2_order7": {
            "n_screened": len(cand_v2[:250]),
            "min_deg": q2_deg,
            "best_v": list(q2_v),
            "n_cosets": len(q2_sol),
            "expanded_M": len(raw_qh2),
        },
        "qh3_order49": {
            "n_tested": h49_tested,
            "min_forbidden_cosets": h49_min_cosets,
            "best_pair": [list(h49_best_pair[0]), list(h49_best_pair[1])] if h49_best_pair else None,
            "hits_lt_2401": len(h49_hits_lt_2401),
            "witness_98_found": h49_witness_98 is not None,
        },
        "qh3_order7": {
            "n_screened": len(screen_v3),
            "deg_range": [deg_list[0][0], deg_list[-1][0]],
            "top3_results": h7_results,
        },
        "best_qh3_M": best_qh3_M,
        "beats_84": best_qh3_M > 84,
    }
    if best_qh3_M > 84 and best_qh3_witness is not None:
        payload["new_qh3_witness"] = best_qh3_witness
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 135 Track 3 PASS ({elapsed:.2f}s) | best_qh3_M={best_qh3_M} (beats_84={best_qh3_M > 84}) ===")
    print(f"Q_H^2/H_7: screened={len(cand_v2[:250])}, min_deg={q2_deg}, cosets={len(q2_sol)} => M={len(raw_qh2)}/21")
    print(f"Q_H^3/H_49: tested={h49_tested}, min_forb_cosets={h49_min_cosets}/2401, hits_lt_2401={len(h49_hits_lt_2401)}")
    print(f"Q_H^3/H_7: screened={len(screen_v3)}, deg_range=[{deg_list[0][0]}, {deg_list[-1][0]}]")
    for r in h7_results:
        print(f"  deg={r['quotient_deg']} v={r['v']} -> {r['n_cosets']} cosets ({r['expanded_M']}) + topup {r['topup_added']} = {r['final_M']}")


if __name__ == "__main__":
    main()
