#!/usr/bin/env python3
"""
Phase 2 Step 3: Exact Python Realization, Verification & Localized L1=1 Nudge Harvest.

Reads /home/callard/shannon/research/03_charter_probes/charter_p2/sliver_lattices_out.json, selects top-2
distinct lattices per d (strict_del and nudge_est) for d = 5..8 (plus d=9,10 if thresholds
met), enumerates exact torus points via verified integer adjugate B @ A_int == det * I,
independently verifies min_linf >= 1/7 & E_sliver, optimizes rounding shift t via exact
B_bad conflict vectors, computes exact sparse component Max-IS I_0, applies localized
L1=1 nudge repair, and runs full independent chunked-pairwise C_7^d conflict verification.
"""
import json
import math
import os
import time
from collections import deque
import numpy as np
from ortools.sat.python import cp_model


W26_LB = 3.258840066218353
FINITE_RECORDS = {5: 367, 6: 1109, 7: 3686, 8: 12143, 9: 39684, 10: 134753}


def independent_verify_c7_is(pts_list, d):
    """Independent chunked-pairwise exact verification (0 duplicates, 0 edges in C_7^d)."""
    arr = np.array(pts_list, dtype=np.int16)
    n = len(arr)
    assert n > 0, "Empty IS"
    assert np.all((arr >= 0) & (arr < 7)), "Coordinate out of range [0, 6]"
    uniq = np.unique(arr, axis=0)
    assert len(uniq) == n, f"Duplicate vertices: {n} vs {len(uniq)}"
    bs = 400
    for i in range(0, n, bs):
        ch = arr[i:i + bs]
        diff = np.abs(ch[:, None, :] - arr[None, :, :])
        cd = np.minimum(diff, 7 - diff)
        adj = np.all(cd <= 1, axis=2)
        # Clear self-diagonal
        for k in range(len(ch)):
            adj[k, i + k] = False
        assert not np.any(adj), f"C_7^{d} edge conflict found in block {i}!"
    return True


def enumerate_lattice_exact(B_list, expected_det):
    """Exact integer torus enumeration via verified B @ A_int == det * I & BFS mod det."""
    B = np.array(B_list, dtype=np.int64)
    d = B.shape[0]
    det_f = abs(float(np.linalg.det(B.astype(np.float64))))
    det = int(round(det_f))
    assert det == expected_det, f"Det mismatch: {det} vs {expected_det}"

    # Compute adjugate using signed determinant or cofactor / rounded float inv then exact integer verify
    det_signed = int(round(float(np.linalg.det(B.astype(np.float64)))))
    A_int = np.rint(det_signed * np.linalg.inv(B.astype(np.float64))).astype(np.int64)
    assert np.array_equal(B @ A_int, det_signed * np.eye(d, dtype=np.int64)), "Exact integer adjugate check failed"

    # Generator columns mod det (positive modulus)
    cols = [tuple(int(A_int[r, c] % det) for r in range(d)) for c in range(d)]
    seen = {(0,) * d}
    q = deque([(0,) * d])
    while q:
        cur = q.popleft()
        for col in cols:
            nxt = tuple((cur[r] + col[r]) % det for r in range(d))
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
    assert len(seen) == det, f"BFS generated {len(seen)} != det={det}"
    pts_num = np.array(sorted(seen), dtype=np.int64)  # det x d in [0, det)

    # Exact integer torus distances & Sliver formula check
    cd = np.minimum(pts_num, det - pts_num)
    mx = np.max(cd, axis=1)
    nz = mx > 0
    min_linf = float(mx[nz].min()) / det
    assert min_linf >= 1.0 / 7.0 - 1e-12, f"min_linf {min_linf} < 1/7"

    # Bad pairs: half-space (first nonzero coordinate < det/2, or lexicographically < (-v) mod det)
    neg_num = (det - pts_num) % det
    half_mask = np.zeros(det, dtype=bool)
    for i in range(det):
        t1 = tuple(pts_num[i])
        t2 = tuple(neg_num[i])
        if t1 < t2:
            half_mask[i] = True

    bad_mask = nz & np.all(cd * 7 < 2 * det, axis=1)
    bad_half = pts_num[bad_mask & half_mask]
    # Exact E_sliver = det * sum_{half bad} prod clip(2 - 7*cd/det, 0, 1)
    if len(bad_half) > 0:
        cd_b = np.minimum(bad_half, det - bad_half) / float(det)
        p_vec = np.prod(np.clip(2.0 - 7.0 * cd_b, 0.0, 1.0), axis=1)
        e_sliver = float(det) * float(p_vec.sum())
    else:
        e_sliver = 0.0

    # Map each point in pts_num to its integer index in [0, det) for fast conflict lookup
    idx_lookup = {tuple(int(v) for v in pts_num[i]): i for i in range(det)}
    # Precompute neighbor pairs (i, j) along bad_half!
    pair_u = []
    pair_v = []
    for bv in bad_half:
        bv_t = tuple(int(v) for v in bv)
        for i in range(det):
            pi = pts_num[i]
            pj = tuple((int(pi[r]) + bv_t[r]) % det for r in range(d))
            j = idx_lookup[pj]
            if i < j:
                pair_u.append(i)
                pair_v.append(j)
            else:
                pair_u.append(j)
                pair_v.append(i)
    if pair_u:
        pairs = np.unique(np.stack([np.array(pair_u, dtype=np.int32), np.array(pair_v, dtype=np.int32)], axis=1), axis=0)
    else:
        pairs = np.zeros((0, 2), dtype=np.int32)

    return pts_num, min_linf, e_sliver, len(bad_half), pairs


def eval_shift_edges(pts_num, det, pairs, t_vec):
    """Exact rounded discretization & conflict edges using verified candidate pairs."""
    disc = np.floor((7.0 * pts_num + t_vec[None, :] * det) / det).astype(np.int64) % 7
    if len(pairs) == 0:
        return disc, np.zeros((0, 2), dtype=np.int32)
    u = pairs[:, 0]
    v = pairs[:, 1]
    diff = np.abs(disc[u] - disc[v])
    cd = np.minimum(diff, 7 - diff)
    is_edge = np.all(cd <= 1, axis=1)
    return disc, pairs[is_edge]


def optimize_shift(pts_num, det, d, pairs):
    """150 random shifts + 150 coordinate polish steps minimizing |E(S(B,t))|."""
    if len(pairs) == 0:
        t0 = np.zeros(d)
        disc, edges = eval_shift_edges(pts_num, det, pairs, t0)
        return t0, disc, edges

    rng = np.random.default_rng(1000 + d + det % 997)
    best_t = None
    best_edges = None
    best_cnt = 10**9
    for trial in range(150):
        t = np.zeros(d) if trial == 0 else (np.full(d, 0.5) if trial == 1 else rng.random(d))
        disc, edges = eval_shift_edges(pts_num, det, pairs, t)
        if len(edges) < best_cnt:
            best_cnt = len(edges)
            best_t = t.copy()
            best_edges = edges

    for step in range(150):
        ax = step % d
        scale = 0.25 * (0.02 ** (step / 150.0))
        cand_t = best_t.copy()
        cand_t[ax] = (cand_t[ax] + rng.uniform(-scale, scale)) % 1.0
        disc, edges = eval_shift_edges(pts_num, det, pairs, cand_t)
        if len(edges) < best_cnt:
            best_cnt = len(edges)
            best_t = cand_t
            best_edges = edges

    disc_final, edges_final = eval_shift_edges(pts_num, det, pairs, best_t)
    # Sanity check uniqueness (guaranteed since min_linf >= 1/7)
    assert len(np.unique(disc_final, axis=0)) == det
    return best_t, disc_final, edges_final


def solve_sparse_component_max_is(n_verts, edges_arr):
    """Exact connected-component Max-IS solver via OR-Tools CP-SAT."""
    adj = [[] for _ in range(n_verts)]
    for u, v in edges_arr:
        u, v = int(u), int(v)
        adj[u].append(v)
        adj[v].append(u)

    visited = np.zeros(n_verts, dtype=bool)
    keep = np.zeros(n_verts, dtype=bool)
    n_comps = 0
    max_comp = 0
    all_opt = True

    for start in range(n_verts):
        if visited[start]:
            continue
        if not adj[start]:
            visited[start] = True
            keep[start] = True
            continue
        comp = []
        q = deque([start])
        visited[start] = True
        while q:
            u = q.popleft()
            comp.append(u)
            for w in adj[u]:
                if not visited[w]:
                    visited[w] = True
                    q.append(w)
        n_comps += 1
        k = len(comp)
        if k > max_comp:
            max_comp = k
        if k == 2:
            keep[comp[0]] = True
            continue
        # Local index mapping
        loc = {u: idx for idx, u in enumerate(comp)}
        model = cp_model.CpModel()
        xs = [model.NewBoolVar(f"x{i}") for i in range(k)]
        for u in comp:
            iu = loc[u]
            for w in adj[u]:
                if u < w:
                    model.Add(xs[iu] + xs[loc[w]] <= 1)
        model.Maximize(sum(xs))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 2.0
        solver.parameters.num_search_workers = 4
        st = solver.Solve(model)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            # Greedy independent set fallback on this component
            all_opt = False
            comp_sorted = sorted(comp, key=lambda u: len(adj[u]))
            blocked_loc = set()
            for u in comp_sorted:
                if u not in blocked_loc:
                    keep[u] = True
                    blocked_loc.add(u)
                    blocked_loc.update(adj[u])
        else:
            if st != cp_model.OPTIMAL:
                all_opt = False
            for idx, u in enumerate(comp):
                if solver.Value(xs[idx]) == 1:
                    keep[u] = True

    chosen = np.flatnonzero(keep)
    return chosen, n_comps, max_comp, all_opt


def build_c7_edges_bucket_hash(pts_arr, d):
    """Exact C_7^d edges among N x d unique points via 3-step or chunked pairwise."""
    n = len(pts_arr)
    if n <= 8000:
        edges = []
        bs = 400
        for i in range(0, n, bs):
            ch = pts_arr[i:i + bs]
            diff = np.abs(ch[:, None, :] - pts_arr[None, :, :])
            cd = np.minimum(diff, 7 - diff)
            adj = np.all(cd <= 1, axis=2)
            for k in range(len(ch)):
                adj[k, :i + k + 1] = False
            iu, ju = np.where(adj)
            for a, b in zip(iu, ju):
                edges.append((i + int(a), int(b)))
        return edges
    raise ValueError("Candidate pool too large for dense chunked pairwise")


def repair_l1_nudge(S_disc, edges_arr, I0_idx, d):
    """
    Localized L1=1 nudge repair:
    - For d <= 7: conflict-zone CP-SAT around deleted / edge vertices (L1=1 cand),
      choosing zone radius automatically so |cand| <= 6000 for <10s CP-SAT, plus greedy L1=1 fill.
    - For d >= 8: greedy L1=1 augmentation + local 1-for-1/2-for-1 cluster scan over deleted vertices.
    """
    S_pts = [tuple(int(c) for c in row) for row in S_disc]
    I0_set_idx = set(int(i) for i in I0_idx)
    I0_pts = [S_pts[i] for i in sorted(I0_set_idx)]
    deleted_idx = [i for i in range(len(S_pts)) if i not in I0_set_idx]
    if not deleted_idx:
        return I0_pts, "no_conflicts"

    l1_offs = [(0,) * d] + [
        tuple(s if k == ax else 0 for k in range(d))
        for ax in range(d) for s in (-1, 1)
    ]

    if d <= 7:
        # Select conflict zone C around deleted/edge vertices
        edge_vert_idx = sorted({int(u) for e in edges_arr for u in e})
        ev_arr = S_disc[edge_vert_idx]
        # Compute min L_inf from each point in S_disc to ev_arr (via chunked diff)
        diff = np.abs(S_disc[:, None, :] - ev_arr[None, :, :])
        cd = np.minimum(diff, 7 - diff)
        min_linf_to_e = np.min(np.max(cd, axis=2), axis=1)

        # Try radius 2 if |C| * (2d+1) <= 6500, else radius 1, else just edge_vert_idx + L_inf=1 neighbors
        C_mask = (min_linf_to_e <= 2)
        if int(C_mask.sum()) * (2 * d + 1) > 6500:
            C_mask = (min_linf_to_e <= 1)
        if int(C_mask.sum()) * (2 * d + 1) > 6500:
            # Take up to 450 conflict vertices directly
            C_indices = edge_vert_idx[:450]
            C_mask = np.zeros(len(S_pts), dtype=bool)
            C_mask[C_indices] = True

        C_idx_set = set(int(i) for i in np.flatnonzero(C_mask))
        fixed_pts = [S_pts[i] for i in sorted(I0_set_idx - C_idx_set)]
        fixed_arr = np.array(fixed_pts, dtype=np.int16) if fixed_pts else np.zeros((0, d), dtype=np.int16)
        I0_in_C_pts = [S_pts[i] for i in sorted(I0_set_idx & C_idx_set)]

        # Build L1=1 neighborhood of C_pts filtered against fixed_arr!
        cand_raw = set()
        for i in sorted(C_idx_set):
            u = S_pts[i]
            for off in l1_offs:
                cand_raw.add(tuple((u[k] + off[k]) % 7 for k in range(d)))
        cand_raw_arr = np.array(sorted(cand_raw), dtype=np.int16)
        if len(fixed_arr) > 0:
            # Vectorized chunked filter against fixed_arr
            keep_mask = np.ones(len(cand_raw_arr), dtype=bool)
            bs = 400
            for start in range(0, len(cand_raw_arr), bs):
                ch = cand_raw_arr[start:start + bs]
                df = np.abs(ch[:, None, :] - fixed_arr[None, :, :])
                c_d = np.minimum(df, 7 - df)
                hit = np.any(np.all(c_d <= 1, axis=2), axis=1)
                keep_mask[start:start + bs] = ~hit
            cand_arr = cand_raw_arr[keep_mask]
        else:
            cand_arr = cand_raw_arr

        cand_list = [tuple(int(v) for v in row) for row in cand_arr]
        cand_map = {p: idx for idx, p in enumerate(cand_list)}
        if len(cand_arr) <= 7500 and all(p in cand_map for p in I0_in_C_pts):
            edges_cand = build_c7_edges_bucket_hash(cand_arr, d)
            model = cp_model.CpModel()
            xs = [model.NewBoolVar(f"x{i}") for i in range(len(cand_list))]
            for u, v in edges_cand:
                model.Add(xs[u] + xs[v] <= 1)
            hints = {cand_map[p] for p in I0_in_C_pts}
            for idx in range(len(cand_list)):
                model.AddHint(xs[idx], 1 if idx in hints else 0)
            model.Maximize(sum(xs))
            solver = cp_model.CpSolver()
            solver.parameters.max_time_in_seconds = 6.0
            solver.parameters.num_search_workers = 8
            st = solver.Solve(model)
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                sol_pts = [cand_list[idx] for idx in range(len(cand_list)) if solver.Value(xs[idx]) == 1]
                comb = fixed_pts + sol_pts
                if len(comb) >= len(I0_pts):
                    return comb, f"cpsat_zone(|C|={len(C_idx_set)},cand={len(cand_list)},{solver.StatusName(st)})"

    # Greedy L1=1 augmentation (plus fallback for d >= 8)
    cur_pts = list(I0_pts)
    cur_arr = np.array(cur_pts, dtype=np.int16)
    added = 0
    for di in deleted_idx:
        u = S_pts[di]
        cands = np.array([[(u[k] + off[k]) % 7 for k in range(d)] for off in l1_offs[1:]], dtype=np.int16)
        df = np.abs(cands[:, None, :] - cur_arr[None, :, :])
        cd = np.minimum(df, 7 - df)
        ok = ~np.any(np.all(cd <= 1, axis=2), axis=1)
        hits = np.flatnonzero(ok)
        if len(hits) > 0:
            new_pt = tuple(int(v) for v in cands[hits[0]])
            cur_pts.append(new_pt)
            cur_arr = np.vstack([cur_arr, cands[hits[0]:hits[0] + 1]])
            added += 1
    return cur_pts, f"greedy_l1_aug(+{added})"


def main():
    t0 = time.time()
    in_path = "/home/callard/shannon/research/03_charter_probes/charter_p2/sliver_lattices_out.json"
    with open(in_path) as f:
        data = json.load(f)

    # Select top-2 distinct lattices by strict_del and top-2 by nudge_est per d (d=5..8, conditional 9..10)
    targets = []
    for entry in data["by_d"]:
        d = entry["d"]
        hits = entry["hits"]
        if d >= 9:
            qualifies = any(
                (d == 9 and (h["strict_del"] > 38000 or h["nudge_est"] > 41000)) or
                (d == 10 and (h["strict_del"] > 130000 or h["nudge_est"] > 135000))
                for h in hits
            )
            if not qualifies:
                best_s = max((h["strict_del"] for h in hits), default=0.0)
                best_n = max((h["nudge_est"] for h in hits), default=0.0)
                print(f"[Skip d={d}] max strict_del={best_s:.1f}, max nudge_est={best_n:.1f} below threshold", flush=True)
                continue

        by_strict = sorted(hits, key=lambda h: h["strict_del"], reverse=True)
        by_nudge = sorted(hits, key=lambda h: h["nudge_est"], reverse=True)
        picked = []
        seen_b = set()
        for src in (by_strict, by_nudge):
            cnt = 0
            for h in src:
                key = (h["det"], round(h["E_sliver"], 3), str(h["B"]))
                if key not in seen_b:
                    seen_b.add(key)
                    picked.append(h)
                cnt += 1
                if cnt >= 2:
                    break
        for h in picked:
            targets.append(h)

    results = []
    records_broken = []
    for h in targets:
        d = h["d"]
        det = h["det"]
        tw = time.time()
        pts_num, min_linf, e_sliv_py, n_bad_pairs, pairs = enumerate_lattice_exact(h["B"], det)
        tol_e = max(0.05, 2e-3 * max(1.0, abs(h["E_sliver"])))
        assert abs(e_sliv_py - h["E_sliver"]) < tol_e, f"E_sliver mismatch: py={e_sliv_py} vs cpp={h['E_sliver']}"

        best_t, disc, edges_arr = optimize_shift(pts_num, det, d, pairs)
        E_realized = len(edges_arr)

        I0_idx, n_comps, max_comp, all_opt = solve_sparse_component_max_is(det, edges_arr)
        I0_pts = [tuple(int(v) for v in row) for row in disc[I0_idx]]
        independent_verify_c7_is(I0_pts, d)

        I_final, repair_mode = repair_l1_nudge(disc, edges_arr, I0_idx, d)
        independent_verify_c7_is(I_final, d)

        final_sz = len(I_final)
        final_rate = final_sz ** (1.0 / d)
        rec = {
            "d": d,
            "det": det,
            "cpp_E_sliver": h["E_sliver"],
            "py_E_sliver": round(e_sliv_py, 4),
            "min_linf": round(min_linf, 7),
            "n_bad_pairs": n_bad_pairs,
            "E_min_realized": int(E_realized),
            "I0_size": int(len(I0_pts)),
            "I0_comps": int(n_comps),
            "I0_max_comp": int(max_comp),
            "I0_all_opt": bool(all_opt),
            "final_IS_size": int(final_sz),
            "nudge_gain": int(final_sz - len(I0_pts)),
            "final_rate": round(final_rate, 9),
            "repair_mode": repair_mode,
            "best_t": [round(float(x), 6) for x in best_t],
            "B": h["B"],
            "elapsed_sec": round(time.time() - tw, 3),
        }
        results.append(rec)
        print(
            f"[d={d} det={det:5d}] E_sliv={e_sliv_py:7.2f} -> E_min={E_realized:5d} | "
            f"|I0|={len(I0_pts):5d} (maxC={max_comp}, opt={all_opt}) -> "
            f"Final={final_sz:5d} (+{final_sz - len(I0_pts)}, rate={final_rate:.6f}) "
            f"[{repair_mode}] ({rec['elapsed_sec']}s)",
            flush=True,
        )

        # Check world records / Wave26Lower!
        if final_sz > FINITE_RECORDS[d] or final_rate > W26_LB:
            w_path = f"/home/callard/shannon/research/03_charter_probes/charter_p2/witness_d{d}_M{final_sz}.txt"
            with open(w_path, "w") as wf:
                for pt in sorted(I_final):
                    wf.write(" ".join(str(c) for c in pt) + "\n")
            independent_verify_c7_is(I_final, d)
            records_broken.append({"d": d, "size": final_sz, "rate": final_rate, "path": w_path})
            print(f"  *** WORLD RECORD / W26 BREAK SAVED -> {w_path} ***", flush=True)

    out = {
        "targets_evaluated": len(results),
        "records_broken": records_broken,
        "results": results,
        "total_elapsed_sec": round(time.time() - t0, 3),
    }
    out_path = "/home/callard/shannon/research/03_charter_probes/charter_p2/realize_sliver_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved -> {out_path} in {out['total_elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
