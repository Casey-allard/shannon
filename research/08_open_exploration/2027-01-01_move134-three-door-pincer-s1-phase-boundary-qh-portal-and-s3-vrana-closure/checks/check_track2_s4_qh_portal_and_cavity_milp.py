#!/usr/bin/env python3
"""Move 134 Track 2 verifier (Door 2 — Seam S4 Q_H One-Way Portal):

  1. Exact Q_H = C_7^3 / <(1,2,3)> (49v, deg 26, non-deg 22, vt=vt_7^3/7=5.21675544, alpha=4, omega=8):
     - Exact Bron-Kerbosch enumeration of ALL maximal cliques of Q_H.
     - Verify Move 38C's exact witnesses: C_7^2 x Q_H (48 -> lift 336 in C_7^5) and Q_H^3 (84).
     - Exact Q_H^2 optimal IS (21) extracted/verified.
  2. Attack 2A — C_7^2 x Q_H (2,401v; target > 48, milestone >= 53 -> 371 > 367 in C_7^5):
     - Move 133 Hybrid (neutral BLS + fault-line/knot-targeted exact HiGHS clique-cavity MILP)
       from Move 38C's 48-vertex witness (12s) + 3 cold random starts (4s each).
     - Exact symmetry-quotient MILP (HiGHS) under 3 automorphism subgroups (4s each).
     - Mandatory independent lift check to 7*|S*| distinct zero-conflict vertices in C_7^5.
  3. Attack 2B — Q_H^3 (117,649v; target > 84 = 21*4 trivial product):
     - Vectorized (49,49,49) int16 blocked tensor (235 KB L2-resident!) + exact HiGHS induced-conflict
       cavity-MILP (<= 120 candidates with greedy maximal clique tightening).
     - 20s from Move 38C's 84-vertex witness + 5s from cold start.
  4. Attack 2C — Exact Q_H Lovasz u_1-multiplicity & S1 audit:
     - L_{Q_H}(s)_{x,y} = sum_{h in H} (I + s A_{C_7})^{otimes 3}_{(x1,x2,0),(y1,y2,0)+h}
       verifies lam_min(L_{Q_H}(u_1)) = 0 and 1^T L_{Q_H}(u_1) 1 / 49 == 49 / vt(Q_H) to < 1e-12!
     - Exact u_1-multiplicity E_{u_1} on Q_H (4), Q_H^2 (21), and C_7^2 x Q_H (best).
     - Exact S1 Psi(Q_H; s), Delta(Q_H; s) and Psi(Q_H^2; s), Delta(Q_H^2; s) at s in {0.56, 0.58, 0.60}.
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track2_results.json"

U1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_QH = (VT7 ** 3) / 7.0
H_SUB = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]


def build_qh() -> tuple[np.ndarray, list[tuple[int, int]], list[int], list[np.ndarray]]:
    """Exact Q_H matching Move 38C: projection (d0,d1,d2) -> ((d1-2*d0)%7, (d2-3*d0)%7)."""
    verts = [(x, y) for x in range(7) for y in range(7)]
    S = set()
    for d0 in (-1, 0, 1):
        for d1 in (-1, 0, 1):
            for d2 in (-1, 0, 1):
                if d0 == 0 and d1 == 0 and d2 == 0:
                    continue
                S.add(((d1 - 2 * d0) % 7, (d2 - 3 * d0) % 7))
    assert len(S) == 26
    A = np.zeros((49, 49), dtype=np.int8)
    close_masks = [0] * 49
    close_idx = []
    for i, (x1, y1) in enumerate(verts):
        row = []
        m = 0
        for j, (x2, y2) in enumerate(verts):
            if i == j or ((x1 - x2) % 7, (y1 - y2) % 7) in S:
                m |= 1 << j
                row.append(j)
                if i != j:
                    A[i, j] = 1
        close_masks[i] = m
        close_idx.append(np.array(row, dtype=np.intp))
    assert bool(np.all(A.sum(axis=1) == 26))
    return A, verts, close_masks, close_idx


def bron_kerbosch_all_maximal_cliques(adj_masks: list[int]) -> list[list[int]]:
    n = len(adj_masks)
    cliques: list[list[int]] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            bits = R
            c = []
            while bits:
                lsb = bits & -bits
                c.append(lsb.bit_length() - 1)
                bits ^= lsb
            cliques.append(c)
            return
        # Pivot from P | X maximizing |P & N(u)|
        u_cand = P | X
        best_u = -1
        best_cnt = -1
        tmp = u_cand
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            cnt = (P & adj_masks[u]).bit_count()
            if cnt > best_cnt:
                best_cnt = cnt
                best_u = u
        branch = P & ~adj_masks[best_u]
        while branch:
            lsb = branch & -branch
            v = lsb.bit_length() - 1
            branch ^= lsb
            bk(R | lsb, P & adj_masks[v], X & adj_masks[v])
            P ^= lsb
            X |= lsb

    bk(0, (1 << n) - 1, 0)
    return cliques


def verify_c7sq_qh_and_lift(verts_qh: list[tuple[int, int]], A_qh: np.ndarray, witness: list[int]) -> tuple[bool, int]:
    assert len(set(witness)) == len(witness)
    # 1. Verify in C_7^2 x Q_H directly
    # Indexing: v = (a*7 + b)*49 + q (verify convention!)
    pts = [(v // 343, (v // 49) % 7, v % 49) for v in witness]
    for i in range(len(pts)):
        a1, b1, q1 = pts[i]
        for j in range(i + 1, len(pts)):
            a2, b2, q2 = pts[j]
            da = min((a1 - a2) % 7, (a2 - a1) % 7)
            db = min((b1 - b2) % 7, (b2 - b1) % 7)
            q_close = (q1 == q2) or (A_qh[q1, q2] == 1)
            assert not (da <= 1 and db <= 1 and q_close), f"conflict in C7^2 x Q_H: {pts[i]} vs {pts[j]}"
    # 2. Lift each (a, b, q=(qx,qy)) -> 7 vertices (t, qx+2t, qy+3t, a, b) mod 7 in C_7^5
    lifted = []
    for a, b, q in pts:
        qx, qy = verts_qh[q]
        for hx, hy, hz in H_SUB:
            lifted.append((hx % 7, (qx + hy) % 7, (qy + hz) % 7, a, b))
    assert len(set(lifted)) == 7 * len(witness)
    arr = np.array(lifted, dtype=np.int8)
    for i in range(len(arr)):
        diffs = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(diffs, 7 - diffs)
        if cd.shape[0] > 0:
            bad = np.all(cd <= 1, axis=1)
            assert not np.any(bad), f"lift conflict at row {i}"
    return True, len(lifted)


def verify_qh_power_is(A_qh: np.ndarray, d: int, witness: list[int]) -> bool:
    assert len(set(witness)) == len(witness)
    coords = []
    for v in witness:
        c = []
        x = v
        for _ in range(d):
            c.append(x % 49)
            x //= 49
        c.reverse()
        coords.append(tuple(c))
    for i in range(len(coords)):
        ci = coords[i]
        for j in range(i + 1, len(coords)):
            cj = coords[j]
            if all(ci[k] == cj[k] or A_qh[ci[k], cj[k]] == 1 for k in range(d)):
                raise AssertionError(f"conflict in Q_H^{d}: {ci} vs {cj}")
    return True


def solve_induced_cavity_milp(
    cands: list[int],
    conflict_adj: list[int],
    time_limit: float = 0.5,
) -> tuple[list[int], int]:
    """Exact MIS on <= 140 candidate vertices using HiGHS with greedy maximal-clique cuts."""
    m = len(cands)
    if m == 0:
        return [], -1
    # Build edge rows + greedy maximal cliques covering all edges
    rows: list[list[int]] = []
    uncovered = []
    for i in range(m):
        bits = conflict_adj[i] >> (i + 1)
        j = i + 1
        while bits:
            lsb = bits & -bits
            sh = lsb.bit_length() - 1
            uncovered.append((i, j + sh))
            bits >>= sh + 1
            j += sh + 1
    if not uncovered:
        return list(cands), 0
    edge_set = set(uncovered)
    # Build greedy cliques covering edges
    while edge_set and len(rows) < 600:
        u, v = next(iter(edge_set))
        clq = [u, v]
        common = conflict_adj[u] & conflict_adj[v]
        while common:
            lsb = common & -common
            w = lsb.bit_length() - 1
            clq.append(w)
            common &= conflict_adj[w] & ~lsb
        rows.append(clq)
        for a_i in range(len(clq)):
            ca = clq[a_i]
            for b_i in range(a_i + 1, len(clq)):
                cb = clq[b_i]
                edge_set.discard((ca, cb) if ca < cb else (cb, ca))
    # Any leftover edges
    for u, v in edge_set:
        rows.append([u, v])
    A = lil_matrix((len(rows), m), dtype=float)
    for r_i, clq in enumerate(rows):
        for v in clq:
            A[r_i, v] = 1.0
    res = milp(
        c=-np.ones(m),
        integrality=np.ones(m),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
        options={"time_limit": time_limit},
    )
    if res.x is None:
        return [], int(res.status)
    chosen = [i for i in range(m) if res.x[i] > 0.5]
    # Strict verification
    for a_i in range(len(chosen)):
        for b_i in range(a_i + 1, len(chosen)):
            assert not ((conflict_adj[chosen[a_i]] >> chosen[b_i]) & 1)
    return [cands[i] for i in chosen], int(res.status)


def attack_c7sq_qh(
    A_qh: np.ndarray,
    verts_qh: list[tuple[int, int]],
    close_masks_qh: list[int],
    cliques8_qh: list[list[int]],
    seed_48: list[int],
) -> dict[str, object]:
    """Hybrid neutral BLS + targeted exact HiGHS cavity-MILP + symmetry-quotient MILP on C_7^2 x Q_H (2,401v)."""
    N = 2401
    # Build neighbor lists once
    c2_close = []
    for a in range(7):
        for b in range(7):
            cl = []
            for da in (-1, 0, 1):
                for db in (-1, 0, 1):
                    cl.append(((a + da) % 7) * 7 + ((b + db) % 7))
            c2_close.append(cl)
    qh_close_list = [[] for _ in range(49)]
    for q in range(49):
        m = close_masks_qh[q]
        for r in range(49):
            if (m >> r) & 1:
                qh_close_list[q].append(r)

    nb: list[tuple[int, ...]] = []
    nb_sets: list[set[int]] = []
    for c_idx in range(49):
        cc = c2_close[c_idx]
        for q in range(49):
            v = c_idx * 49 + q
            lst = [ci * 49 + r for ci in cc for r in qh_close_list[q] if ci * 49 + r != v]
            nb.append(tuple(lst))
            nb_sets.append(set(lst))
    assert len(nb[0]) == 9 * 27 - 1

    # Also precompute all 2,401v coords for cavity targeting
    def run_hybrid(init_set: list[int] | None, time_budget: float, seed: int) -> tuple[list[int], dict[str, int]]:
        rng = random.Random(seed)
        t0 = time.perf_counter()
        in_set = [False] * N
        blocked = [0] * N
        ind: list[int] = []

        def add_v(v: int) -> None:
            in_set[v] = True
            ind.append(v)
            for w in nb[v]:
                blocked[w] += 1

        def rem_v(u: int) -> None:
            in_set[u] = False
            ind.remove(u)
            for w in nb[u]:
                blocked[w] -= 1

        if init_set is not None:
            for v in init_set:
                assert blocked[v] == 0
                add_v(v)
            # Greedy top-up
            for v in range(N):
                if not in_set[v] and blocked[v] == 0:
                    add_v(v)
        else:
            order = list(range(N))
            rng.shuffle(order)
            for v in order:
                if blocked[v] == 0:
                    add_v(v)

        best_ind = list(ind)
        tabu = [0] * N
        stats = {"swaps": 0, "milp_calls": 0, "milp_opt": 0, "bls_imp": 0, "milp_imp": 0}
        cycle = 0
        while time.perf_counter() - t0 < time_budget:
            # 60 neutral BLS swaps
            tight = [v for v in range(N) if not in_set[v] and blocked[v] == 1]
            for _ in range(60):
                if time.perf_counter() - t0 >= time_budget or not tight:
                    break
                stats["swaps"] += 1
                v = -1
                for _t in range(10):
                    cand = tight[rng.randrange(len(tight))]
                    if not in_set[cand] and blocked[cand] == 1 and tabu[cand] <= stats["swaps"]:
                        v = cand
                        break
                if v == -1:
                    valid_t = [c for c in tight if not in_set[c] and blocked[c] == 1]
                    if not valid_t:
                        break
                    v = valid_t[rng.randrange(len(valid_t))]
                u = next(w for w in nb[v] if in_set[w])
                rem_v(u)
                add_v(v)
                tabu[u] = stats["swaps"] + rng.randint(8, 20)
                free_cands = [w for w in nb[u] if not in_set[w] and blocked[w] == 0]
                if free_cands:
                    rng.shuffle(free_cands)
                    for w in free_cands:
                        if not in_set[w] and blocked[w] == 0:
                            add_v(w)
                    if len(ind) > len(best_ind):
                        best_ind = list(ind)
                        stats["bls_imp"] += 1
                    tight = [w for w in range(N) if not in_set[w] and blocked[w] == 1]
                else:
                    # Quick local tight update around u and v
                    tset = set(tight)
                    tset.discard(v)
                    for w in nb[u]:
                        if not in_set[w] and blocked[w] == 1:
                            tset.add(w)
                        else:
                            tset.discard(w)
                    for w in nb[v]:
                        if blocked[w] != 1:
                            tset.discard(w)
                    tight = list(tset)

            if time.perf_counter() - t0 >= time_budget:
                break
            # 1 targeted exact HiGHS cavity-MILP (alternate fault-line m==1 and knot max_m)
            cycle += 1
            if cycle % 2 == 1:
                m1 = [w for w in range(N) if not in_set[w] and blocked[w] == 1]
                center_w = m1[rng.randrange(len(m1))] if m1 else rng.randrange(N)
            else:
                max_m = max(blocked[w] for w in range(N) if not in_set[w])
                knots = [w for w in range(N) if not in_set[w] and blocked[w] >= max(1, max_m - 1)]
                center_w = knots[rng.randrange(len(knots))]
            # Score active vertices in S by shared neighborhood with center_w
            cw_nb = nb_sets[center_w]
            scored = [(1 if u in cw_nb else 0) * 10 + rng.random() for u in ind]
            # Pick top k_rem closest in graph distance (overlapping nb)
            pairs = sorted(zip(scored, ind), reverse=True)
            k_rem = min(len(ind), rng.randint(5, 8))
            removed = [u for _, u in pairs[:k_rem]]
            for r in removed:
                rem_v(r)
            free_pool = [w for w in range(N) if not in_set[w] and blocked[w] == 0]
            if len(free_pool) > 100:
                # Prioritize removed + vertices with fewest external conflicts / near center_w
                rem_set = set(removed)
                scored_f = sorted(
                    free_pool,
                    key=lambda w: (0 if w in rem_set else (1 if w in cw_nb else 2), rng.random()),
                )
                cands = scored_f[:100]
            else:
                cands = free_pool
            m_c = len(cands)
            c_adj = [0] * m_c
            for i in range(m_c):
                si = nb_sets[cands[i]]
                mask = 0
                for j in range(i + 1, m_c):
                    if cands[j] in si:
                        mask |= 1 << j
                c_adj[i] = mask
            for i in range(m_c):
                for j in range(i + 1, m_c):
                    if (c_adj[i] >> j) & 1:
                        c_adj[j] |= 1 << i
            sol_c, st = solve_induced_cavity_milp(cands, c_adj, time_limit=0.35)
            stats["milp_calls"] += 1
            if st == 0:
                stats["milp_opt"] += 1
            if len(sol_c) >= len(removed):
                for w in sol_c:
                    add_v(w)
                # Top up any remaining free vertices
                for w in free_pool:
                    if not in_set[w] and blocked[w] == 0:
                        add_v(w)
                if len(ind) > len(best_ind):
                    best_ind = list(ind)
                    stats["milp_imp"] += 1
            else:
                for r in removed:
                    add_v(r)
        return best_ind, stats

    best_warm, st_warm = run_hybrid(seed_48, time_budget=12.0, seed=13410)
    cold_results = []
    best_all = best_warm
    for idx, sd in enumerate([13411, 13412, 13413]):
        sol_c, st_c = run_hybrid(None, time_budget=4.0, seed=sd)
        cold_results.append({"seed": sd, "best_M": len(sol_c), **st_c})
        if len(sol_c) > len(best_all):
            best_all = sol_c

    # Exact symmetry-quotient MILP on 3 subgroups of Aut(C_7^2 x Q_H)
    def sym_milp(label: str, gen_fn, time_lim: float = 4.0) -> dict[str, object]:
        visited = [False] * N
        orbits: list[list[int]] = []
        v_to_orb = [-1] * N
        for v in range(N):
            if visited[v]:
                continue
            orb = []
            cur = v
            while not visited[cur]:
                visited[cur] = True
                orb.append(cur)
                cur = gen_fn(cur)
            # Check internal independence
            ok = True
            for i in range(len(orb)):
                si = nb_sets[orb[i]]
                for j in range(i + 1, len(orb)):
                    if orb[j] in si:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                oid = len(orbits)
                orbits.append(orb)
                for u in orb:
                    v_to_orb[u] = oid
        n_orb = len(orbits)
        weights = np.array([len(o) for o in orbits], dtype=float)
        # Maximal 32-clique constraints: {a,a+1} x {b,b+1} x clq8
        rows = []
        for a in range(7):
            for b in range(7):
                c_pts = [((a + da) % 7) * 7 + ((b + db) % 7) for da in (0, 1) for db in (0, 1)]
                for clq in cliques8_qh:
                    cnt: dict[int, float] = {}
                    for cp_i in c_pts:
                        for q in clq:
                            oid = v_to_orb[cp_i * 49 + q]
                            if oid >= 0:
                                cnt[oid] = cnt.get(oid, 0.0) + 1.0
                    if sum(cnt.values()) > 1.0:
                        rows.append(cnt)
        # Deduplicate rows
        seen_r = set()
        uniq_rows = []
        for r in rows:
            key = tuple(sorted(r.items()))
            if key not in seen_r:
                seen_r.add(key)
                uniq_rows.append(r)
        A = lil_matrix((len(uniq_rows), n_orb), dtype=float)
        for ri, r in enumerate(uniq_rows):
            for oid, val in r.items():
                A[ri, oid] = val
        res = milp(
            c=-weights,
            integrality=np.ones(n_orb),
            bounds=Bounds(0, 1),
            constraints=LinearConstraint(A.tocsc(), -np.inf, 1.0),
            options={"time_limit": time_lim},
        )
        if res.x is None:
            return {"label": label, "n_orbits": n_orb, "best_M": 0, "status": int(res.status)}
        chosen_orbs = [i for i in range(n_orb) if res.x[i] > 0.5]
        pts = [u for oid in chosen_orbs for u in orbits[oid]]
        verify_c7sq_qh_and_lift(verts_qh, A_qh, pts)
        return {
            "label": label,
            "n_orbits": n_orb,
            "n_rows": len(uniq_rows),
            "best_M": len(pts),
            "status": int(res.status),
            "mip_gap": float(getattr(res, "mip_gap", -1.0)) if getattr(res, "mip_gap", None) is not None else -1.0,
        }

    # Find Q_H linear stabilizer generator of order 6 (M * (x,y) mod 7 preserving S_qh)
    S_qh = {(verts_qh[q][0], verts_qh[q][1]) for q in range(49) if A_qh[0, q] == 1}
    # Check -I (order 2) and scalar 3*I (order 6)? Verify directly
    def make_gen_qh(mul: int):
        # Verify mul*(x,y) preserves S_qh
        ok = all(((mul * x) % 7, (mul * y) % 7) in S_qh for x, y in S_qh)
        assert ok, f"mul={mul} does not preserve Q_H"
        return mul

    # Check if multiplication by 3 preserves S_qh (since 3*S_qh == S_qh? Let's check exact GL_2(F_7)!)
    qh_order6_mat = None
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7 == 0:
                        continue
                    # Quick check order == 6
                    M1 = ((a, b), (c, d))
                    def mm(X, Y):
                        return (
                            ((X[0][0] * Y[0][0] + X[0][1] * Y[1][0]) % 7, (X[0][0] * Y[0][1] + X[0][1] * Y[1][1]) % 7),
                            ((X[1][0] * Y[0][0] + X[1][1] * Y[1][0]) % 7, (X[1][0] * Y[0][1] + X[1][1] * Y[1][1]) % 7),
                        )
                    M2 = mm(M1, M1)
                    M3 = mm(M2, M1)
                    M6 = mm(M3, M3)
                    I2 = ((1, 0), (0, 1))
                    if M6 == I2 and M2 != I2 and M3 != I2:
                        if all(((a * x + b * y) % 7, (c * x + d * y) % 7) in S_qh for x, y in S_qh):
                            qh_order6_mat = M1
                            break
                if qh_order6_mat:
                    break
            if qh_order6_mat:
                break
        if qh_order6_mat:
            break
    assert qh_order6_mat is not None, "no order-6 linear automorphism of Q_H found"
    (ma, mb), (mc, md) = qh_order6_mat
    qh_perm6 = [(((ma * x + mb * y) % 7) * 7 + ((mc * x + md * y) % 7)) for x, y in verts_qh]

    # Symmetry 1: Z_7 diagonal shift on C_7^2: (a, b, q) -> (a+1, b+2, q)
    sym1 = sym_milp("Z7_diag_1_2", lambda v: ((((v // 343) + 1) % 7) * 7 + (((v // 49) % 7 + 2) % 7)) * 49 + (v % 49))
    # Symmetry 2: C_6 linear stabilizer of Q_H: (a, b, q) -> (a, b, perm6[q])
    sym2 = sym_milp("C6_QH_stab", lambda v: (v // 49) * 49 + qh_perm6[v % 49])
    # Symmetry 3: Z_7 diagonal shift on Q_H itself: (a, b, x, y) -> (a+1, b+2, x+1, y+1)
    sym3 = sym_milp(
        "Z7_coupled_1_2_1_1",
        lambda v: ((((v // 343) + 1) % 7) * 7 + (((v // 49) % 7 + 2) % 7)) * 49
        + ((((v % 49) // 7 + 1) % 7) * 7 + (((v % 49) % 7 + 1) % 7)),
    )

    ok_lift, lift_sz = verify_c7sq_qh_and_lift(verts_qh, A_qh, best_all)
    assert ok_lift and lift_sz == 7 * len(best_all)
    out: dict[str, object] = {
        "warm_48_best_M": len(best_warm),
        "warm_48_stats": st_warm,
        "cold_results": cold_results,
        "sym_milp_results": [sym1, sym2, sym3],
        "qh_order6_mat": [[ma, mb], [mc, md]],
        "overall_best_M": len(best_all),
        "overall_c7_5_lift": lift_sz,
        "lift_verified": ok_lift,
    }
    if len(best_all) > 48:
        out["new_witness"] = best_all
    return out


def attack_qh3(
    A_qh: np.ndarray,
    close_masks_qh: list[int],
    close_idx_qh: list[np.ndarray],
    seed_84: list[int],
) -> dict[str, object]:
    """Vectorized (49,49,49) int16 blocked tensor BLS + exact HiGHS induced-conflict cavity-MILP on Q_H^3."""
    def decode(v: int) -> tuple[int, int, int]:
        return (v // 2401, (v // 49) % 49, v % 49)

    def encode(a: int, b: int, c: int) -> int:
        return (a * 49 + b) * 49 + c

    def conflict(u: tuple[int, int, int], w: tuple[int, int, int]) -> bool:
        return (
            ((close_masks_qh[u[0]] >> w[0]) & 1) == 1
            and ((close_masks_qh[u[1]] >> w[1]) & 1) == 1
            and ((close_masks_qh[u[2]] >> w[2]) & 1) == 1
        )

    def run_qh3_hybrid(init_pts: list[tuple[int, int, int]] | None, budget: float, seed: int) -> tuple[list[tuple[int, int, int]], dict[str, int]]:
        rng = random.Random(seed)
        t0 = time.perf_counter()
        # blocked tracks CLOSED coverage count (so in_set vertex has blocked == 1, free has blocked == 0!)
        blocked = np.zeros((49, 49, 49), dtype=np.int16)
        in_set = np.zeros((49, 49, 49), dtype=bool)
        ind: list[tuple[int, int, int]] = []

        def add_v(pt: tuple[int, int, int]) -> None:
            a, b, c = pt
            assert not in_set[a, b, c] and blocked[a, b, c] == 0
            in_set[a, b, c] = True
            ind.append(pt)
            blocked[np.ix_(close_idx_qh[a], close_idx_qh[b], close_idx_qh[c])] += 1

        def rem_v(pt: tuple[int, int, int]) -> None:
            a, b, c = pt
            assert in_set[a, b, c]
            in_set[a, b, c] = False
            ind.remove(pt)
            blocked[np.ix_(close_idx_qh[a], close_idx_qh[b], close_idx_qh[c])] -= 1

        if init_pts is not None:
            for pt in init_pts:
                add_v(pt)
            free_arr = np.flatnonzero(blocked == 0)
            for idx in free_arr:
                pt = decode(int(idx))
                if blocked[pt] == 0:
                    add_v(pt)
        else:
            order = list(range(117649))
            rng.shuffle(order)
            for idx in order:
                pt = decode(idx)
                if blocked[pt] == 0:
                    add_v(pt)

        best_ind = list(ind)
        stats = {"swaps": 0, "milp_calls": 0, "milp_opt": 0, "bls_imp": 0, "milp_imp": 0}
        tabu: dict[tuple[int, int, int], int] = {}
        while time.perf_counter() - t0 < budget:
            # 25 fast vectorized 1-1 swaps (find tight vertices with blocked == 1 & ~in_set)
            tight_flat = np.flatnonzero((blocked == 1) & (~in_set))
            for _ in range(25):
                if time.perf_counter() - t0 >= budget or tight_flat.size == 0:
                    break
                stats["swaps"] += 1
                v_pt = None
                for _t in range(12):
                    idx = int(tight_flat[rng.randrange(int(tight_flat.size))])
                    cand = decode(idx)
                    if (not in_set[cand]) and blocked[cand] == 1 and tabu.get(cand, 0) <= stats["swaps"]:
                        v_pt = cand
                        break
                if v_pt is None:
                    break
                # Find unique blocker u in ind
                u_pt = None
                for u in ind:
                    if conflict(u, v_pt):
                        u_pt = u
                        break
                assert u_pt is not None
                rem_v(u_pt)
                add_v(v_pt)
                tabu[u_pt] = stats["swaps"] + rng.randint(6, 16)
                # Check if removing u opened ANY free site inside u's closed neighborhood!
                ua, ub, uc = u_pt
                sub = blocked[np.ix_(close_idx_qh[ua], close_idx_qh[ub], close_idx_qh[uc])]
                if np.any(sub == 0):
                    # Exact greedy fill from all free sites in sub
                    zeros = np.argwhere(sub == 0)
                    na_l, nb_l, nc_l = close_idx_qh[ua], close_idx_qh[ub], close_idx_qh[uc]
                    cands_f = [(int(na_l[z[0]]), int(nb_l[z[1]]), int(nc_l[z[2]])) for z in zeros]
                    rng.shuffle(cands_f)
                    for w in cands_f:
                        if blocked[w] == 0:
                            add_v(w)
                    if len(ind) > len(best_ind):
                        best_ind = list(ind)
                        stats["bls_imp"] += 1
                    tight_flat = np.flatnonzero((blocked == 1) & (~in_set))

            if time.perf_counter() - t0 >= budget:
                break
            # 1 exact HiGHS induced-conflict cavity-MILP
            center_u = ind[rng.randrange(len(ind))]
            # Score other vertices in S by how many coordinates match center_u's closed neighborhood
            scored = []
            for u in ind:
                ov = (
                    ((close_masks_qh[center_u[0]] >> u[0]) & 1)
                    + ((close_masks_qh[center_u[1]] >> u[1]) & 1)
                    + ((close_masks_qh[center_u[2]] >> u[2]) & 1)
                )
                scored.append((ov + rng.uniform(0.0, 0.8), u))
            scored.sort(reverse=True)
            k_rem = min(len(ind), rng.randint(5, 8))
            removed = [u for _, u in scored[:k_rem]]
            for r in removed:
                rem_v(r)
            free_flat = np.flatnonzero(blocked == 0)
            if free_flat.size > 110:
                rem_set = set(removed)
                all_f = [decode(int(idx)) for idx in free_flat]
                rng.shuffle(all_f)
                # Always keep removed + sample up to 110
                cands = list(removed) + [w for w in all_f if w not in rem_set][: 110 - len(removed)]
            else:
                cands = [decode(int(idx)) for idx in free_flat]
            m_c = len(cands)
            c_adj = [0] * m_c
            for i in range(m_c):
                ci = cands[i]
                for j in range(i + 1, m_c):
                    if conflict(ci, cands[j]):
                        c_adj[i] |= 1 << j
                        c_adj[j] |= 1 << i
            c_ids = [encode(*w) for w in cands]
            sol_ids, st = solve_induced_cavity_milp(c_ids, c_adj, time_limit=0.4)
            stats["milp_calls"] += 1
            if st == 0:
                stats["milp_opt"] += 1
            if len(sol_ids) >= len(removed):
                for vid in sol_ids:
                    add_v(decode(vid))
                # Top up any remaining free site outside cap
                if free_flat.size > 110:
                    rem_free = np.flatnonzero(blocked == 0)
                    for idx in rem_free:
                        w = decode(int(idx))
                        if blocked[w] == 0:
                            add_v(w)
                if len(ind) > len(best_ind):
                    best_ind = list(ind)
                    stats["milp_imp"] += 1
            else:
                for r in removed:
                    add_v(r)
        return best_ind, stats

    init_pts = [decode(v) for v in seed_84]
    verify_qh_power_is(A_qh, 3, seed_84)
    best_warm, st_warm = run_qh3_hybrid(init_pts, budget=18.0, seed=13420)
    best_cold, st_cold = run_qh3_hybrid(None, budget=5.0, seed=13421)
    best_all = best_warm if len(best_warm) >= len(best_cold) else best_cold
    best_enc = [encode(*pt) for pt in best_all]
    verify_qh_power_is(A_qh, 3, best_enc)
    out: dict[str, object] = {
        "warm_84_best_M": len(best_warm),
        "warm_84_stats": st_warm,
        "cold_best_M": len(best_cold),
        "cold_stats": st_cold,
        "overall_best_M": len(best_all),
        "rate_cube_root": len(best_all) ** (1.0 / 3.0),
    }
    if len(best_all) > 84:
        out["new_witness"] = best_enc
    return out


def qh_s1_and_u1_audit(
    A_qh: np.ndarray,
    verts_qh: list[tuple[int, int]],
    seed_qh1: list[int],
    seed_qh2: list[int],
    seed_c7sq_qh: list[int],
) -> dict[str, object]:
    """Exact quotient Lovasz kernel L_{Q_H}(s) for u_1-multiplicity & S1 Delta on Q_H and Q_H^2."""
    # L_1D(s) on C_7
    def build_L_qh(s: float) -> np.ndarray:
        L7 = np.eye(7, dtype=np.float64)
        for i in range(7):
            L7[i, (i + 1) % 7] = s
            L7[i, (i - 1) % 7] = s
        L_qh = np.zeros((49, 49), dtype=np.float64)
        for i, (x1, y1) in enumerate(verts_qh):
            for j, (x2, y2) in enumerate(verts_qh):
                val = 0.0
                for hx, hy, hz in H_SUB:
                    val += L7[0, hx % 7] * L7[x1, (x2 + hy) % 7] * L7[y1, (y2 + hz) % 7]
                L_qh[i, j] = val
        return L_qh

    L_u1 = build_L_qh(U1_7)
    assert float(np.max(np.abs(L_u1 - L_u1.T))) < 1e-13
    eigs = np.linalg.eigvalsh(L_u1)
    assert float(eigs[0]) >= -1e-12
    # Check diagonal == 1.0 and non-edges == 0.0 and row sum == 49 / vt(Q_H)!
    diag_err = float(np.max(np.abs(np.diag(L_u1) - 1.0)))
    non_edges = (A_qh == 0) & (~np.eye(49, dtype=bool))
    ne_err = float(np.max(np.abs(L_u1[non_edges])))
    row_sum_err = abs(float(np.mean(L_u1.sum(axis=1))) - (49.0 / VT_QH))
    assert diag_err < 1e-12 and ne_err < 1e-12 and row_sum_err < 1e-12

    def u1_stats(name: str, L_mat_fn, M: int, N: int, vt_val: float, vec_idx: list[int]) -> dict[str, object]:
        p = np.zeros(N, dtype=np.float64)
        p[vec_idx] = 1.0
        mu1 = L_mat_fn(p)
        on_I = np.max(np.abs(mu1[vec_idx] - 1.0))
        assert float(on_I) < 1e-11, f"{name}: on_I err={on_I}"
        mask = np.ones(N, dtype=bool)
        mask[vec_idx] = False
        bmu1 = mu1[mask]
        E_u1 = float(np.sum((bmu1 - 1.0) ** 2)) / float(N)
        rhs = 1.0 - M / vt_val
        assert E_u1 <= rhs + 1e-12
        return {
            "name": name,
            "M": M,
            "vt": vt_val,
            "E_u1": E_u1,
            "gap_bound_rhs": rhs,
            "tightness": E_u1 / rhs,
            "min_abs_dev": float(np.min(np.abs(bmu1 - 1.0))),
            "zero_count": int(np.sum(np.abs(bmu1 - 1.0) < 1e-10)),
        }

    # Exact separable operators using 49x49 L_qh (note N=49 <= 500!)
    L7_u1 = np.eye(7, dtype=np.float64)
    for i in range(7):
        L7_u1[i, (i + 1) % 7] = U1_7
        L7_u1[i, (i - 1) % 7] = U1_7

    u1_rows = [
        u1_stats("QH_1", lambda p: L_u1 @ p, len(seed_qh1), 49, VT_QH, seed_qh1),
        u1_stats(
            "QH_2",
            lambda p: (L_u1 @ p.reshape(49, 49) @ L_u1).reshape(-1),
            len(seed_qh2),
            2401,
            VT_QH ** 2,
            seed_qh2,
        ),
        u1_stats(
            "C7sq_x_QH",
            lambda p: np.einsum("ai,bj,ck,ijk->abc", L7_u1, L7_u1, L_u1, p.reshape(7, 7, 49), optimize=True).reshape(-1),
            len(seed_c7sq_qh),
            2401,
            (VT7 ** 2) * VT_QH,
            seed_c7sq_qh,
        ),
    ]

    # S1 on Q_H (n=1, 49v) and Q_H^2 (n=2, 2401v) at s in {0.56, 0.58, 0.60}
    def polish_qh(Lmat: np.ndarray, d: int, p0: np.ndarray, max_iter: int = 1200) -> tuple[float, float, float, int, np.ndarray]:
        p = np.maximum(p0.astype(np.float64, copy=True), 0.0)
        p /= float(p.sum())
        for it in range(max_iter):
            if d == 1:
                g = Lmat @ p
            else:
                g = (Lmat @ p.reshape(49, 49) @ Lmat).reshape(-1)
            E = float(np.dot(p, g))
            gmin = float(np.min(g))
            if E - gmin < 1e-11:
                break
            if it % 25 == 0 and it > 0:
                j = int(np.argmin(g))
                num = E - g[j]
                den = E - 2.0 * g[j] + 1.0
                if num > 0.0 and den > 0.0:
                    t = min(1.0, num / den)
                    p *= 1.0 - t
                    p[j] += t
                    continue
            p *= E / np.maximum(g, 1e-15)
            p /= float(p.sum())
        g = (Lmat @ p) if d == 1 else (Lmat @ p.reshape(49, 49) @ Lmat).reshape(-1)
        E = float(np.dot(p, g))
        nz = p[p > 1e-9]
        H = -float(np.sum(nz * np.log(nz)))
        return 1.0 / E, (H + math.log(E)) / d, E - float(np.min(g)), int(nz.size), p

    rng = np.random.default_rng(13422)
    s1_rows = []
    for s in [0.56, 0.58, 0.60]:
        Ls = build_L_qh(s)
        # For s > u_1(C_7), L_qh(s) is expected to be non-PSD (indefinite kernel, S1 regime)
        min_eig = float(np.linalg.eigvalsh(Ls)[0])
        p_is1 = np.zeros(49, dtype=np.float64)
        p_is1[seed_qh1] = 1.0 / len(seed_qh1)
        best1 = None
        for p0 in [np.full(49, 1.0 / 49.0), p_is1, rng.dirichlet(np.ones(49))]:
            res = polish_qh(Ls, 1, p0)
            if best1 is None or res[0] > best1[0]:
                best1 = res
        assert best1 is not None
        p_is2 = np.zeros(2401, dtype=np.float64)
        p_is2[seed_qh2] = 1.0 / len(seed_qh2)
        best2 = None
        for p0 in [np.kron(best1[4], best1[4]), p_is2, np.full(2401, 1.0 / 2401.0), rng.dirichlet(np.ones(2401))]:
            res = polish_qh(Ls, 2, p0, max_iter=800)
            if best2 is None or res[0] > best2[0]:
                best2 = res
        assert best2 is not None
        s1_rows.append({
            "s": s,
            "L_qh_min_eig": min_eig,
            "psi_qh1": best1[0],
            "Delta_qh1": best1[1],
            "supp_qh1": best1[3],
            "psi_qh2": best2[0],
            "root_qh2": best2[0] ** 0.5,
            "Delta_qh2": best2[1],
            "supp_qh2": best2[3],
            "gain_over_prod": best2[0] - best1[0] ** 2,
            "kkt_qh2": best2[2],
        })

    return {
        "L_qh_u1_diag_err": diag_err,
        "L_qh_u1_nonedge_err": ne_err,
        "L_qh_u1_rowsum_err": row_sum_err,
        "L_qh_u1_min_eig": float(eigs[0]),
        "u1_multiplicity": u1_rows,
        "s1_qh": s1_rows,
    }


def main() -> None:
    t0 = time.perf_counter()
    A_qh, verts_qh, close_masks_qh, close_idx_qh = build_qh()
    vt_qh_sdp = cs.lovasz_vartheta_sdp(A_qh)
    assert abs(vt_qh_sdp - VT_QH) < 1e-6, f"vt_qh={vt_qh_sdp} vs {VT_QH}"

    # Exact Bron-Kerbosch maximal cliques of Q_H
    adj_masks = [close_masks_qh[i] & ~(1 << i) for i in range(49)]
    all_clq = bron_kerbosch_all_maximal_cliques(adj_masks)
    clq_hist = Counter(len(c) for c in all_clq)
    clq8 = [c for c in all_clq if len(c) == 8]
    assert max(clq_hist) == 8

    # Load Move 38C exact witnesses
    m38_path = REPO_ROOT / "research/08_open_exploration/2026-12-24_move38-zero-matmul-bitwise-trackm-trackw-qh-and-thetalin/move38c_qh_multivalued_and_qh3_bitwise_wick_out.json"
    with m38_path.open() as f:
        m38 = json.load(f)
    seed_qh1 = [int(v) for v in m38["qh1_witness"]]
    seed_48 = [int(v) for v in m38["c7sq_x_qh"]["witness"]]
    seed_84 = [int(v) for v in m38["qh3"]["witness"]]
    verify_qh_power_is(A_qh, 1, seed_qh1)
    assert len(seed_qh1) == 4
    ok48, lift48 = verify_c7sq_qh_and_lift(verts_qh, A_qh, seed_48)
    assert ok48 and lift48 == 336
    verify_qh_power_is(A_qh, 3, seed_84)
    assert len(seed_84) == 84

    # Extract exact 21-vertex Q_H^2 slice from seed_84 (grouped by first coordinate)
    by_a: dict[int, list[int]] = {}
    for v in seed_84:
        a = v // 2401
        bc = v % 2401
        by_a.setdefault(a, []).append(bc)
    seed_qh2 = max(by_a.values(), key=len)
    if len(seed_qh2) < 21:
        by_c: dict[int, list[int]] = {}
        for v in seed_84:
            ab = v // 49
            c = v % 49
            by_c.setdefault(c, []).append(ab)
        seed_qh2 = max(by_c.values(), key=len)
    verify_qh_power_is(A_qh, 2, seed_qh2)
    assert len(seed_qh2) == 21, f"expected 21 from qh3 witness, got {len(seed_qh2)}"

    # Attack 2A: C_7^2 x Q_H
    res_2a = attack_c7sq_qh(A_qh, verts_qh, close_masks_qh, clq8, seed_48)
    # Attack 2B: Q_H^3
    res_2b = attack_qh3(A_qh, close_masks_qh, close_idx_qh, seed_84)
    # Attack 2C: Q_H Lovasz u_1 & S1 audit
    best_c7sq_qh = res_2a.get("new_witness", seed_48)
    res_2c = qh_s1_and_u1_audit(A_qh, verts_qh, seed_qh1, seed_qh2, best_c7sq_qh)

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M134",
        "track": 2,
        "elapsed_s": elapsed,
        "qh_invariants": {
            "n_vertices": 49,
            "degree": 26,
            "vartheta_exact": VT_QH,
            "vartheta_sdp": vt_qh_sdp,
            "alpha_qh1": 4,
            "alpha_qh2": 21,
            "n_maximal_cliques": len(all_clq),
            "clique_size_histogram": {str(k): int(v) for k, v in sorted(clq_hist.items())},
            "n_8_cliques": len(clq8),
        },
        "attack_2a_c7sq_x_qh": res_2a,
        "attack_2b_qh3": res_2b,
        "attack_2c_qh_u1_and_s1": res_2c,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 134 Track 2 PASS ({elapsed:.2f}s) ===")
    print(f"Q_H: vt_sdp={vt_qh_sdp:.8f} (exact {VT_QH:.8f}), max_cliques={len(all_clq)}, hist={dict(sorted(clq_hist.items()))}")
    print(f"2A C_7^2 x Q_H: warm_48->{res_2a['warm_48_best_M']} (stats={res_2a['warm_48_stats']}) | cold={[r['best_M'] for r in res_2a['cold_results']]} | best={res_2a['overall_best_M']} (lift={res_2a['overall_c7_5_lift']})")
    for sr in res_2a["sym_milp_results"]:
        print(f"   sym_milp {sr['label']}: orbits={sr['n_orbits']} best={sr['best_M']} status={sr['status']}")
    print(f"2B Q_H^3: warm_84->{res_2b['warm_84_best_M']} (stats={res_2b['warm_84_stats']}) | cold={res_2b['cold_best_M']} | best={res_2b['overall_best_M']} (rt={res_2b['rate_cube_root']:.5f})")
    print("2C Q_H u_1 multiplicity:")
    for r in res_2c["u1_multiplicity"]:
        print(f"   {r['name']:10s} M={r['M']:2d} | E_u1={r['E_u1']:.5f} <= {r['gap_bound_rhs']:.5f} | min|m-1|={r['min_abs_dev']:.5f} zeros={r['zero_count']}")
    print("2C Q_H S1:")
    for r in res_2c["s1_qh"]:
        print(f"   s={r['s']:.2f}: Psi1={r['psi_qh1']:.4f} D1={r['Delta_qh1']:.5f} | Psi2={r['psi_qh2']:.4f} (rt={r['root_qh2']:.5f}) D2={r['Delta_qh2']:.5f} gain={r['gain_over_prod']:+.5f}")


if __name__ == "__main__":
    main()
