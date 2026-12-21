#!/usr/bin/env python3
"""Exact 1-out/2-in and 2-out/3-in augmenting move census, frozen-core fractions,
and slice-balance histograms on top distinct d=6, 7, 8 independent sets in C_7^{boxtimes d}.

All computations are 100% exact (no sampling, no approximations).
Method:
  For each witness I in Z_7^d (coordinates 0..6):
  - Compute exact arrays on the full (7,)*d torus via 1D-separable circular width-3 operators:
      Deg[v]  = |N[v] cap I|  (addition over {-1,0,1}^d)
      Bmin[v] = min{id(u) : u in N[v] cap I}
      Bmax[v] = max{id(u) : u in N[v] cap I}
    Because (min, max) are associative/commutative and N[v] = v + {-1,0,1}^d is a Cartesian product:
      * Independence iff Deg[u] == 1 for every u in I.
      * 0-out/1-in free set F_0 = {v not in I : Deg[v] == 0}.
      * Private 1-blocker set F_1(u) = {v not in I : Deg[v] == 1 and Bmin[v] == Bmax[v] == u}.
      * Exact 2-blocker set F_2(u1, u2) = {v not in I : Deg[v] == 2 and Bmin[v] == u1 < u2 == Bmax[v]}.
  - Cross-verify every extracted v in F_1(u) and v in F_2(u1, u2) directly by coordinate distance.
  - Count exact non-adjacent pairs (1-out/2-in, coupled 2-out/2-in) and independent triples
    (1-out/3-in, coupled irreducible/reducible 2-out/3-in, decoupled 2-out/3-in).
  - Verify at least one explicit augmenting move (yielding exact size M+1, 0 conflicts) whenever found.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
R1_P4 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round1/pod4_witness"
)

WITNESSES: list[tuple[str, str, Path]] = [
    # d=6 (7^6 = 117,649)
    ("d6_1118_stage25", "staged", R1_P4 / "data/d6_stage25_1118.txt"),
    ("d6_1118_cycle2", "produced_r1_data", R1_P4 / "data/d6_stage25_1118_cycle2.txt"),
    ("d6_1109_func", "staged", REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("d6_1109_seed", "produced_r1_data", R1_P4 / "data/seed_d6_1109.txt"),
    # d=7 (7^7 = 823,543)
    ("d7_3686_record", "staged", REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
    ("d7_3686_flat", "produced_r1_p4w05", R1_P4 / "p4_w05/witness_best_flat_3686.txt"),
    ("d7_3670_func", "staged", REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("d7_3670_strike3", "produced_r1_data", R1_P4 / "data/d7_WIT_STRIKE3_3670_coords.txt"),
    # d=8 (7^8 = 5,764,801)
    ("d8_12143_stage21", "staged", R1_P4 / "data/d8_stage21_12143.txt"),
    ("d8_12127_p4w12", "produced_r1_p4w12", R1_P4 / "p4_w12/witness_d8_12127.txt"),
    ("d8_12127_p4w15", "produced_r1_p4w15", R1_P4 / "p4_w15/witness_d8_p4tail_12127.txt"),
    ("d8_12119_venn", "produced_r1_data", R1_P4 / "data/d8_venn_12119.txt"),
    ("d8_12112_p4w11", "produced_r1_p4w11", R1_P4 / "p4_w11/witness_d8_12112.json"),
    ("d8_12111_strike3", "produced_r1_data", R1_P4 / "data/d8_WIT_STRIKE3_12111_coords.txt"),
    ("d8_10633_quotient", "contrast_stab49", R1_P4 / "data/d8_quotient_10633.txt"),
]


def load_coords(path: Path) -> np.ndarray:
    if path.suffix == ".json":
        with path.open("r", encoding="utf-8") as f:
            data = json.load(f)
        if isinstance(data, dict):
            for k in ("coords", "vertices", "points", "witness", "I", "code"):
                if k in data and isinstance(data[k], list):
                    data = data[k]
                    break
        arr = np.asarray(data, dtype=np.int8)
    else:
        rows: list[list[int]] = []
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                rows.append([int(x) for x in s.replace(",", " ").split()])
        arr = np.asarray(rows, dtype=np.int8)
    if arr.ndim != 2 or arr.shape[0] == 0:
        raise ValueError(f"Bad coords array in {path}: shape={arr.shape}")
    if int(arr.min()) < 0 or int(arr.max()) > 6:
        raise ValueError(f"Coordinates out of 0..6 in {path}")
    return arr


def sha256_short(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def non_adj_matrix(coords: np.ndarray) -> np.ndarray:
    """Boolean matrix NA[i, j] = True iff i != j and coords[i] is non-adjacent to coords[j] in C_7^d."""
    diff = np.abs(coords[:, None, :].astype(np.int16) - coords[None, :, :].astype(np.int16))
    cyc = np.minimum(diff, 7 - diff)
    na = np.any(cyc >= 2, axis=-1)
    np.fill_diagonal(na, False)
    return na


def is_adj(a: np.ndarray, b: np.ndarray) -> bool:
    d = np.abs(a.astype(np.int16) - b.astype(np.int16))
    return bool(np.all(np.minimum(d, 7 - d) <= 1))


def verify_augmented_set(base: np.ndarray, out_idx: list[int], add_coords: np.ndarray) -> bool:
    """Independent exact check that (base \\ out_idx) union add_coords has size M+1 and 0 conflicts."""
    m = base.shape[0]
    keep = np.ones(m, dtype=bool)
    for idx in out_idx:
        keep[idx] = False
    new_set = np.vstack([base[keep], add_coords.astype(np.int8)])
    if new_set.shape[0] != m + len(add_coords) - len(out_idx):
        return False
    # Check uniqueness via base-7 hash
    d = new_set.shape[1]
    powers = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    ids = new_set.astype(np.int64) @ powers
    if len(np.unique(ids)) != new_set.shape[0]:
        return False
    # Only need to verify add_coords pairwise and add_coords vs kept base
    kept = base[keep]
    for i in range(len(add_coords)):
        diff_k = np.abs(kept.astype(np.int16) - add_coords[i : i + 1].astype(np.int16))
        if np.any(np.all(np.minimum(diff_k, 7 - diff_k) <= 1, axis=-1)):
            return False
        for j in range(i + 1, len(add_coords)):
            if is_adj(add_coords[i], add_coords[j]):
                return False
    return True


def slice_balance_stats(coords: np.ndarray) -> dict[str, Any]:
    m, d = coords.shape
    per_coord: list[dict[str, Any]] = []
    all_counts: list[int] = []
    empty_slices = 0
    for j in range(d):
        h = np.bincount(coords[:, j], minlength=7).astype(int)
        hl = h.tolist()
        all_counts.extend(hl)
        mn = int(h.min())
        mx = int(h.max())
        empty_slices += int(np.sum(h == 0))
        probs = h / m
        nz = probs[probs > 0]
        ent = float(-np.sum(nz * np.log2(nz)))
        slabs = [int(h[c] + h[(c + 1) % 7] + h[(c + 2) % 7]) for c in range(7)]
        max_slab = max(slabs)
        min_slab = min(slabs)
        per_coord.append({
            "coord": j,
            "hist": hl,
            "sorted_hist": sorted(hl),
            "min": mn,
            "max": mx,
            "max_over_min": None if mn == 0 else round(mx / mn, 6),
            "std": round(float(np.std(h)), 6),
            "cv": round(float(np.std(h) / (m / 7.0)), 6),
            "entropy_bits": round(ent, 6),
            "max_3coset_slab": max_slab,
            "max_3coset_slab_frac": round(max_slab / m, 6),
            "min_3coset_slab": min_slab,
            "min_3coset_slab_frac": round(min_slab / m, 6),
        })
    g_min = min(all_counts)
    g_max = max(all_counts)
    expected = m / 7.0
    chi2 = sum((c - expected) ** 2 / expected for c in all_counts)
    return {
        "expected_slice_size": round(expected, 4),
        "global_min": g_min,
        "global_max": g_max,
        "global_max_over_min": None if g_min == 0 else round(g_max / g_min, 6),
        "global_std": round(float(np.std(all_counts)), 6),
        "global_cv": round(float(np.std(all_counts) / expected), 6),
        "global_chi2": round(chi2, 4),
        "empty_slices": empty_slices,
        "max_3coset_slab_frac_overall": max(x["max_3coset_slab_frac"] for x in per_coord),
        "min_entropy_bits": min(x["entropy_bits"] for x in per_coord),
        "max_entropy_bits": max(x["entropy_bits"] for x in per_coord),
        "mean_entropy_bits": round(sum(x["entropy_bits"] for x in per_coord) / d, 6),
        "per_coord": per_coord,
    }


def analyze_witness(name: str, origin: str, path: Path) -> dict[str, Any]:
    t0 = time.perf_counter()
    coords = load_coords(path)
    m, d = coords.shape
    shape = (7,) * d
    n_total = 7 ** d

    # Check uniqueness
    powers = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    flat_ids = coords.astype(np.int64) @ powers
    if len(np.unique(flat_ids)) != m:
        raise ValueError(f"Duplicate vertices in {name}")

    idx_tuple = tuple(coords[:, j].astype(np.intp) for j in range(d))
    ids = np.arange(m, dtype=np.int32)

    # Exact 1D-separable degree map
    deg = np.zeros(shape, dtype=np.int32)
    deg[idx_tuple] = 1
    for j in range(d):
        deg = deg + np.roll(deg, 1, axis=j) + np.roll(deg, -1, axis=j)

    # Exact independence check
    if not bool(np.all(deg[idx_tuple] == 1)):
        bad = int(np.sum(deg[idx_tuple] != 1))
        raise ValueError(f"{name} is NOT independent: {bad} vertices have deg != 1")

    # Degree histogram (excluding I itself? Report both all V and V \ I!)
    deg_min_all = int(deg.min())
    deg_max = int(deg.max())
    deg_hist_all = np.bincount(deg.ravel(), minlength=deg_max + 1).astype(int)
    deg_hist_out = deg_hist_all.copy()
    deg_hist_out[1] -= m  # exact: all vertices in I have deg == 1
    deg_min_out = next(k for k, v in enumerate(deg_hist_out.tolist()) if v > 0)

    n_free_0 = int(deg_hist_out[0])
    n_deg1_out = int(deg_hist_out[1])
    n_deg2_out = int(deg_hist_out[2]) if len(deg_hist_out) > 2 else 0
    n_deg3_out = int(deg_hist_out[3]) if len(deg_hist_out) > 3 else 0

    # Exact 1D-separable Bmin and Bmax
    bmin = np.full(shape, m, dtype=np.int32)
    bmin[idx_tuple] = ids
    for j in range(d):
        bmin = np.minimum(bmin, np.minimum(np.roll(bmin, 1, axis=j), np.roll(bmin, -1, axis=j)))

    bmax = np.full(shape, -1, dtype=np.int32)
    bmax[idx_tuple] = ids
    for j in range(d):
        bmax = np.maximum(bmax, np.maximum(np.roll(bmax, 1, axis=j), np.roll(bmax, -1, axis=j)))

    # Mark I vertices temporarily to exclude them from F_1
    deg_flat = deg.ravel()
    bmin_flat = bmin.ravel()
    bmax_flat = bmax.ravel()
    deg_flat[flat_ids] = -1  # mark as in I

    f0_flat = np.flatnonzero(deg_flat == 0)
    f1_flat = np.flatnonzero(deg_flat == 1)
    f2_flat = np.flatnonzero(deg_flat == 2)

    assert len(f0_flat) == n_free_0
    assert len(f1_flat) == n_deg1_out
    assert len(f2_flat) == n_deg2_out

    def unflatten(fl: np.ndarray) -> np.ndarray:
        if len(fl) == 0:
            return np.empty((0, d), dtype=np.int8)
        cols = np.unravel_index(fl, shape)
        return np.stack(cols, axis=-1).astype(np.int8)

    f1_coords = unflatten(f1_flat)
    f1_owner = bmin_flat[f1_flat]
    f1_owner_max = bmax_flat[f1_flat]
    if not bool(np.all(f1_owner == f1_owner_max)):
        raise RuntimeError(f"Bmin != Bmax on deg==1 in {name}")

    f2_coords = unflatten(f2_flat)
    f2_u1 = bmin_flat[f2_flat]
    f2_u2 = bmax_flat[f2_flat]
    if not bool(np.all(f2_u1 < f2_u2)):
        raise RuntimeError(f"Bmin >= Bmax on deg==2 in {name}")

    # Cross-verify exact blocker membership directly against coordinates (100% check!)
    if len(f1_coords) > 0:
        d1 = np.abs(f1_coords.astype(np.int16) - coords[f1_owner].astype(np.int16))
        if not bool(np.all(np.minimum(d1, 7 - d1) <= 1)):
            raise RuntimeError(f"F_1 blocker verification failed in {name}")
    if len(f2_coords) > 0:
        d2a = np.abs(f2_coords.astype(np.int16) - coords[f2_u1].astype(np.int16))
        d2b = np.abs(f2_coords.astype(np.int16) - coords[f2_u2].astype(np.int16))
        if not bool(np.all(np.minimum(d2a, 7 - d2a) <= 1) and np.all(np.minimum(d2b, 7 - d2b) <= 1)):
            raise RuntimeError(f"F_2 blocker verification failed in {name}")

    # Group F_1 by owner u
    f1_groups: dict[int, list[int]] = defaultdict(list)
    for k, u in enumerate(f1_owner.tolist()):
        f1_groups[u].append(k)

    # Group F_2 by unordered pair (u1, u2)
    f2_groups: dict[tuple[int, int], list[int]] = defaultdict(list)
    f2_deg_per_vertex = np.zeros(m, dtype=np.int32)
    for k, (u1, u2) in enumerate(zip(f2_u1.tolist(), f2_u2.tolist())):
        f2_groups[(u1, u2)].append(k)
        f2_deg_per_vertex[u1] += 1
        f2_deg_per_vertex[u2] += 1

    f1_deg_per_vertex = np.zeros(m, dtype=np.int32)
    for u, idxs in f1_groups.items():
        f1_deg_per_vertex[u] = len(idxs)

    # ------------------------------------------------------------------
    # Exact 1-out/2-in and 1-out/3-in census
    # ------------------------------------------------------------------
    moves_1out_2in = 0
    moves_1out_3in = 0
    active_1out_2in: set[int] = set()
    active_1out_3in: set[int] = set()
    moves_1out_2in_per_u: list[tuple[int, int]] = []  # (u, count)
    verified_1out_2in_sample: dict[str, Any] | None = None
    f1_na_pairs_by_u: dict[int, list[tuple[int, int]]] = {}  # local indices into f1_groups[u]

    for u, gidxs in f1_groups.items():
        if len(gidxs) < 2:
            continue
        pts = f1_coords[gidxs]
        na = non_adj_matrix(pts)
        iu, ju = np.triu_indices(len(gidxs), 1)
        pair_mask = na[iu, ju]
        cnt2 = int(np.sum(pair_mask))
        if cnt2 > 0:
            moves_1out_2in += cnt2
            active_1out_2in.add(u)
            moves_1out_2in_per_u.append((u, cnt2))
            p_i = iu[pair_mask]
            p_j = ju[pair_mask]
            f1_na_pairs_by_u[u] = list(zip(p_i.tolist(), p_j.tolist()))
            if verified_1out_2in_sample is None:
                add = np.vstack([pts[p_i[0]], pts[p_j[0]]])
                ok = verify_augmented_set(coords, [u], add)
                verified_1out_2in_sample = {
                    "out": [int(u)],
                    "out_coords": [coords[u].tolist()],
                    "in_coords": add.tolist(),
                    "verified_size_M_plus_1_zero_conflicts": bool(ok),
                }
            # Exact 1-out/3-in triangles in na
            if len(gidxs) >= 3 and cnt2 >= 3:
                tri_cnt = 0
                for a in range(len(gidxs) - 2):
                    nbrs = np.flatnonzero(na[a, a + 1:]) + (a + 1)
                    if len(nbrs) >= 2:
                        sub = na[np.ix_(nbrs, nbrs)]
                        tri_cnt += int(np.sum(np.triu(sub, 1)))
                if tri_cnt > 0:
                    moves_1out_3in += tri_cnt
                    active_1out_3in.add(u)

    # ------------------------------------------------------------------
    # Exact coupled 2-out/2-in and coupled 2-out/3-in census
    # ------------------------------------------------------------------
    coupled_2out_2in = 0
    coupled_2out_2in_by_type = Counter()  # (2,2), (0or1, 2)
    active_2out_2in_pairs = 0
    active_2out_2in_verts: set[int] = set()

    coupled_2out_3in_total = 0
    coupled_2out_3in_irred = 0
    coupled_2out_3in_by_type = Counter()  # '222', '122', '112_same', '112_diff'
    active_2out_3in_pairs_total: set[tuple[int, int]] = set()
    active_2out_3in_pairs_irred: set[tuple[int, int]] = set()
    active_2out_3in_verts_total: set[int] = set()
    active_2out_3in_verts_irred: set[int] = set()
    verified_2out_3in_sample: dict[str, Any] | None = None

    for (u1, u2), c_idxs in f2_groups.items():
        a_idxs = f1_groups.get(u1, [])
        b_idxs = f1_groups.get(u2, [])
        n_c = len(c_idxs)
        n_a = len(a_idxs)
        n_b = len(b_idxs)
        n_tot = n_c + n_a + n_b
        if n_tot < 2:
            continue

        parts = [f2_coords[c_idxs]]
        types = np.full(n_tot, 2, dtype=np.int8)
        if n_a > 0:
            parts.append(f1_coords[a_idxs])
            types[n_c : n_c + n_a] = 0
        if n_b > 0:
            parts.append(f1_coords[b_idxs])
            types[n_c + n_a :] = 1
        pts = np.vstack(parts)
        na = non_adj_matrix(pts)

        # Coupled 2-out/2-in: pair with min index in C (0..n_c-1)
        pair_22 = 0
        for i in range(n_c):
            row_rest = na[i, i + 1:]
            if not np.any(row_rest):
                continue
            js = np.flatnonzero(row_rest) + (i + 1)
            cnt_cc = int(np.sum(js < n_c))
            cnt_cf = int(len(js) - cnt_cc)
            pair_22 += cnt_cc + cnt_cf
            coupled_2out_2in_by_type["(2,2)"] += cnt_cc
            coupled_2out_2in_by_type["(f1,2)"] += cnt_cf
        if pair_22 > 0:
            coupled_2out_2in += pair_22
            active_2out_2in_pairs += 1
            active_2out_2in_verts.add(u1)
            active_2out_2in_verts.add(u2)

        # Coupled 2-out/3-in: independent triple with min index i in C (0..n_c-1)
        if n_tot >= 3 and pair_22 >= 2:
            pair_t = 0
            pair_ir = 0
            for i in range(n_c):
                nbrs = np.flatnonzero(na[i, i + 1:]) + (i + 1)
                if len(nbrs) < 2:
                    continue
                sub = na[np.ix_(nbrs, nbrs)]
                iu, ju = np.triu_indices(len(nbrs), 1)
                mask = sub[iu, ju]
                if not np.any(mask):
                    continue
                ga = nbrs[iu[mask]]
                gb = nbrs[ju[mask]]
                ta = types[ga]
                tb = types[gb]
                # Since i has type 2, (ta, tb) classifies the triple completely:
                c_222 = int(np.sum((ta == 2) & (tb == 2)))
                c_122 = int(np.sum(((ta == 2) & (tb != 2)) | ((ta != 2) & (tb == 2))))
                c_diff = int(np.sum(((ta == 0) & (tb == 1)) | ((ta == 1) & (tb == 0))))
                c_same = int(np.sum(((ta == 0) & (tb == 0)) | ((ta == 1) & (tb == 1))))
                coupled_2out_3in_by_type["(2,2,2)"] += c_222
                coupled_2out_3in_by_type["(f1,2,2)"] += c_122
                coupled_2out_3in_by_type["(0,1,2)"] += c_diff
                coupled_2out_3in_by_type["(same_f1,2)_reducible"] += c_same
                k_ir = c_222 + c_122 + c_diff
                k_tot = k_ir + c_same
                pair_t += k_tot
                pair_ir += k_ir

                if verified_2out_3in_sample is None and k_ir > 0:
                    for pos in range(len(ga)):
                        if not ((ta[pos] == 0 and tb[pos] == 0) or (ta[pos] == 1 and tb[pos] == 1)):
                            add = np.vstack([pts[i], pts[ga[pos]], pts[gb[pos]]])
                            ok = verify_augmented_set(coords, [u1, u2], add)
                            verified_2out_3in_sample = {
                                "out": [int(u1), int(u2)],
                                "out_coords": [coords[u1].tolist(), coords[u2].tolist()],
                                "in_coords": add.tolist(),
                                "triple_types": [int(types[i]), int(ta[pos]), int(tb[pos])],
                                "verified_size_M_plus_1_zero_conflicts": bool(ok),
                            }
                            break
            if pair_t > 0:
                coupled_2out_3in_total += pair_t
                active_2out_3in_pairs_total.add((u1, u2))
                active_2out_3in_verts_total.add(u1)
                active_2out_3in_verts_total.add(u2)
            if pair_ir > 0:
                coupled_2out_3in_irred += pair_ir
                active_2out_3in_pairs_irred.add((u1, u2))
                active_2out_3in_verts_irred.add(u1)
                active_2out_3in_verts_irred.add(u2)

    # ------------------------------------------------------------------
    # Exact decoupled 2-out/3-in moves: (v1, v2 in F_1(u1) non-adj) + (v3 in F_1(u2) non-adj to both)
    # ------------------------------------------------------------------
    decoupled_2out_3in = 0
    decoupled_active_verts: set[int] = set()
    if f1_na_pairs_by_u and len(f1_groups) >= 2:
        # Precompute F_1 coordinates array is f1_coords with f1_owner
        for u1, pairs in f1_na_pairs_by_u.items():
            g1 = f1_groups[u1]
            pts1 = f1_coords[g1]
            other_mask = f1_owner != u1
            other_pts = f1_coords[other_mask]
            other_own = f1_owner[other_mask]
            if len(other_pts) == 0:
                continue
            # Build non-adj matrix between pts1 and other_pts
            diff = np.abs(pts1[:, None, :].astype(np.int16) - other_pts[None, :, :].astype(np.int16))
            na_1o = np.any(np.minimum(diff, 7 - diff) >= 2, axis=-1)  # (len(g1), len(other_pts))
            for pi, pj in pairs:
                both = na_1o[pi] & na_1o[pj]
                cnt = int(np.sum(both))
                if cnt > 0:
                    decoupled_2out_3in += cnt
                    decoupled_active_verts.add(u1)
                    decoupled_active_verts.update(int(x) for x in np.unique(other_own[both]).tolist())

    # ------------------------------------------------------------------
    # Frozen-core fractions (multiple exact definitions)
    # ------------------------------------------------------------------
    frozen_1_private_empty = int(np.sum(f1_deg_per_vertex == 0))
    frozen_1out_2in = m - len(active_1out_2in)
    frozen_2_pair_empty = int(np.sum((f1_deg_per_vertex == 0) & (f2_deg_per_vertex == 0)))
    frozen_2out_2in_coupled = m - len(active_2out_2in_verts)
    frozen_2out_3in_coupled = m - len(active_2out_3in_verts_total)
    frozen_2out_3in_irred = m - len(active_2out_3in_verts_irred)
    active_any_2out_3in = active_2out_3in_verts_total | decoupled_active_verts
    frozen_2out_3in_total = m - len(active_any_2out_3in)

    # F_1 and F_2 histograms
    f1_hist = {str(k): int(v) for k, v in sorted(Counter(f1_deg_per_vertex.tolist()).items())}
    f2_deg_hist = {str(k): int(v) for k, v in sorted(Counter(f2_deg_per_vertex.tolist()).items())}
    f2_pair_sizes = [len(v) for v in f2_groups.values()]
    f2_pair_size_hist = {str(k): int(v) for k, v in sorted(Counter(f2_pair_sizes).items())}

    # Slice-balance histograms
    slices = slice_balance_stats(coords)

    # Rate & stats
    rate = float(m ** (1.0 / d))
    elapsed = time.perf_counter() - t0
    try:
        src_str = str(path.resolve().relative_to(REPO_ROOT))
    except ValueError:
        src_str = str(path)

    return {
        "name": name,
        "origin": origin,
        "source_file": src_str,
        "sha256_16": sha256_short(path),
        "d": d,
        "M": m,
        "N_total": n_total,
        "rate": round(rate, 10),
        "conflicts": 0,
        "is_maximal": n_free_0 == 0,
        "elapsed_seconds": round(elapsed, 3),
        "degree_coverage": {
            "avg_deg_all": round(float(m * (3 ** d) / n_total), 6),
            "deg_min_all": deg_min_all,
            "deg_min_outside_I": deg_min_out,
            "deg_max_all": deg_max,
            "deg_0_free": n_free_0,
            "deg_1_outside_I": n_deg1_out,
            "deg_2_outside_I": n_deg2_out,
            "deg_3_outside_I": n_deg3_out,
            "deg_hist_outside_I_0_to_10": {str(k): int(deg_hist_out[k]) for k in range(min(11, len(deg_hist_out)))},
            "deg_hist_outside_I_full": {str(k): int(v) for k, v in enumerate(deg_hist_out.tolist()) if v > 0},
        },
        "augmenting_moves": {
            "0out_1in_free_vertices": n_free_0,
            "1out_1in_swap_moves": n_deg1_out,
            "1out_1in_active_vertices": m - frozen_1_private_empty,
            "1out_2in_moves": moves_1out_2in,
            "1out_2in_active_vertices": len(active_1out_2in),
            "1out_2in_moves_per_active_u": {str(u): c for u, c in sorted(moves_1out_2in_per_u)},
            "1out_3in_moves": moves_1out_3in,
            "1out_3in_active_vertices": len(active_1out_3in),
            "coupled_2out_2in_moves": coupled_2out_2in,
            "coupled_2out_2in_by_type": dict(coupled_2out_2in_by_type),
            "coupled_2out_2in_active_pairs": active_2out_2in_pairs,
            "coupled_2out_2in_active_vertices": len(active_2out_2in_verts),
            "coupled_2out_3in_total": coupled_2out_3in_total,
            "coupled_2out_3in_irreducible": coupled_2out_3in_irred,
            "coupled_2out_3in_by_type": dict(coupled_2out_3in_by_type),
            "coupled_2out_3in_active_pairs_total": len(active_2out_3in_pairs_total),
            "coupled_2out_3in_active_pairs_irred": len(active_2out_3in_pairs_irred),
            "coupled_2out_3in_active_vertices_total": len(active_2out_3in_verts_total),
            "coupled_2out_3in_active_vertices_irred": len(active_2out_3in_verts_irred),
            "decoupled_2out_3in_moves": decoupled_2out_3in,
            "decoupled_2out_3in_active_vertices": len(decoupled_active_verts),
            "total_2out_3in_all_types": coupled_2out_3in_total + decoupled_2out_3in,
            "verified_1out_2in_sample": verified_1out_2in_sample,
            "verified_2out_3in_sample": verified_2out_3in_sample,
        },
        "frozen_core": {
            "frozen_1_private_empty_count": frozen_1_private_empty,
            "frozen_1_private_empty_frac": round(frozen_1_private_empty / m, 6),
            "frozen_1out_2in_count": frozen_1out_2in,
            "frozen_1out_2in_frac": round(frozen_1out_2in / m, 6),
            "frozen_2_pair_empty_count": frozen_2_pair_empty,
            "frozen_2_pair_empty_frac": round(frozen_2_pair_empty / m, 6),
            "frozen_2out_2in_coupled_count": frozen_2out_2in_coupled,
            "frozen_2out_2in_coupled_frac": round(frozen_2out_2in_coupled / m, 6),
            "frozen_2out_3in_coupled_count": frozen_2out_3in_coupled,
            "frozen_2out_3in_coupled_frac": round(frozen_2out_3in_coupled / m, 6),
            "frozen_2out_3in_irred_count": frozen_2out_3in_irred,
            "frozen_2out_3in_irred_frac": round(frozen_2out_3in_irred / m, 6),
            "frozen_2out_3in_total_count": frozen_2out_3in_total,
            "frozen_2out_3in_total_frac": round(frozen_2out_3in_total / m, 6),
        },
        "blocker_distributions": {
            "f1_mean": round(float(np.mean(f1_deg_per_vertex)), 6),
            "f1_max": int(np.max(f1_deg_per_vertex)),
            "f1_deg_hist": f1_hist,
            "f2_pairs_total": len(f2_groups),
            "f2_pair_max_size": max(f2_pair_sizes) if f2_pair_sizes else 0,
            "f2_pair_size_hist": f2_pair_size_hist,
            "f2_deg_per_vertex_mean": round(float(np.mean(f2_deg_per_vertex)), 6),
            "f2_deg_per_vertex_max": int(np.max(f2_deg_per_vertex)),
            "f2_deg_per_vertex_nonzero_count": int(np.sum(f2_deg_per_vertex > 0)),
            "f2_deg_per_vertex_hist": f2_deg_hist,
        },
        "slice_balance": slices,
    }


def run_positive_controls(results: list[dict[str, Any]]) -> dict[str, Any]:
    """Verify exactness via small brute-force C_7^2 positive controls and d=8 cross-checks."""
    all_v = np.array([(x, y) for x in range(7) for y in range(7)], dtype=np.int8)
    nb = [0] * 49
    for i in range(49):
        for j in range(49):
            if is_adj(all_v[i], all_v[j]):
                nb[i] |= 1 << j
    sol: list[list[int]] = []

    def bt(avail: int, cur: list[int]) -> bool:
        if len(cur) == 10:
            sol.append(list(cur))
            return True
        if avail.bit_count() + len(cur) < 10:
            return False
        lsb = avail & -avail
        i = lsb.bit_length() - 1
        cur.append(i)
        if bt(avail & ~nb[i], cur):
            return True
        cur.pop()
        return bt(avail & ~lsb, cur)

    assert bt((1 << 49) - 1, [])
    c2 = all_v[sol[0]]
    hit_sets = [frozenset(i for i in range(10) if is_adj(c2[i], v)) for v in all_v]

    # Control A: 1-out/2-in on C_7^2 (replace 2 vertices with 1 common blocker)
    vi, hits = next((vi, sorted(hs)) for vi, hs in enumerate(hit_sets) if len(hs) == 2)
    c2_a = np.vstack([np.delete(c2, hits, axis=0), all_v[[vi]]])
    tmp_a = Path(__file__).resolve().parent / "_tmp_ctrl_a.txt"
    np.savetxt(tmp_a, c2_a, fmt="%d")
    try:
        res_a = analyze_witness("ctrl_1out_2in", "control", tmp_a)
    finally:
        if tmp_a.exists():
            tmp_a.unlink()
    ama = res_a["augmenting_moves"]
    assert ama["1out_2in_moves"] >= 1
    assert ama["verified_1out_2in_sample"]["verified_size_M_plus_1_zero_conflicts"]

    # Control B: coupled irreducible 2-out/3-in on C_7^2 + full brute-force count match
    found_b = None
    for i in range(49):
        for j in range(i + 1, 49):
            if is_adj(all_v[i], all_v[j]):
                continue
            hi, hj = hit_sets[i], hit_sets[j]
            if len(hi) == 2 and len(hj) == 2 and len(hi & hj) == 1 and len(hi | hj) == 3:
                found_b = (i, j, sorted(hi | hj))
                break
        if found_b is not None:
            break
    assert found_b is not None
    bi, bj, brem = found_b
    c2_b = np.vstack([np.delete(c2, brem, axis=0), all_v[[bi, bj]]])
    tmp_b = Path(__file__).resolve().parent / "_tmp_ctrl_b.txt"
    np.savetxt(tmp_b, c2_b, fmt="%d")
    try:
        res_b = analyze_witness("ctrl_2out_3in", "control", tmp_b)
    finally:
        if tmp_b.exists():
            tmp_b.unlink()
    amb = res_b["augmenting_moves"]
    assert amb["coupled_2out_3in_irreducible"] >= 1
    assert amb["verified_2out_3in_sample"]["verified_size_M_plus_1_zero_conflicts"]

    # Brute-force independent verification of 1->2, coupled 2->3, irred 2->3, decoupled 2->3
    c2b_list = [tuple(x) for x in c2_b.tolist()]
    c2b_set = set(c2b_list)
    bf_12 = 0
    for u in range(len(c2b_list)):
        rem_set = [c2b_list[k] for k in range(len(c2b_list)) if k != u]
        free = [
            all_v[idx]
            for idx in range(49)
            if tuple(all_v[idx].tolist()) not in c2b_set
            and is_adj(all_v[idx], np.array(c2b_list[u], dtype=np.int8))
            and all(not is_adj(all_v[idx], np.array(r, dtype=np.int8)) for r in rem_set)
        ]
        for a in range(len(free)):
            for b in range(a + 1, len(free)):
                if not is_adj(free[a], free[b]):
                    bf_12 += 1
    assert bf_12 == amb["1out_2in_moves"]

    bf_23_cpl = 0
    bf_23_irred = 0
    bf_23_dec = 0
    for u1 in range(len(c2b_list)):
        for u2 in range(u1 + 1, len(c2b_list)):
            rem_set = [c2b_list[k] for k in range(len(c2b_list)) if k not in (u1, u2)]
            free_u = []
            for idx in range(49):
                v = all_v[idx]
                if tuple(v.tolist()) in c2b_set:
                    continue
                if all(not is_adj(v, np.array(r, dtype=np.int8)) for r in rem_set):
                    h1 = is_adj(v, np.array(c2b_list[u1], dtype=np.int8))
                    h2 = is_adj(v, np.array(c2b_list[u2], dtype=np.int8))
                    t = 2 if (h1 and h2) else (0 if h1 else (1 if h2 else -1))
                    free_u.append((v, t))
            for a in range(len(free_u)):
                for b in range(a + 1, len(free_u)):
                    if is_adj(free_u[a][0], free_u[b][0]):
                        continue
                    for c in range(b + 1, len(free_u)):
                        if is_adj(free_u[a][0], free_u[c][0]) or is_adj(free_u[b][0], free_u[c][0]):
                            continue
                        ts = tuple(sorted([free_u[a][1], free_u[b][1], free_u[c][1]]))
                        if -1 in ts:
                            continue
                        if 2 in ts:
                            bf_23_cpl += 1
                            if ts not in ((0, 0, 2), (1, 1, 2)):
                                bf_23_irred += 1
                        elif ts in ((0, 0, 1), (0, 1, 1)):
                            bf_23_dec += 1
    assert bf_23_cpl == amb["coupled_2out_3in_total"]
    assert bf_23_irred == amb["coupled_2out_3in_irreducible"]
    assert bf_23_dec == amb["decoupled_2out_3in_moves"]

    # Control C: 200-vertex brute-force Deg/Bmin/Bmax check on d8_12143_stage21
    rng = np.random.default_rng(20261220)
    I8 = load_coords(R1_P4 / "data/d8_stage21_12143.txt")
    shape = (7,) * 8
    idx_t = tuple(I8[:, k].astype(np.intp) for k in range(8))
    deg = np.zeros(shape, dtype=np.int32)
    deg[idx_t] = 1
    bmin = np.full(shape, len(I8), dtype=np.int32)
    bmin[idx_t] = np.arange(len(I8), dtype=np.int32)
    bmax = np.full(shape, -1, dtype=np.int32)
    bmax[idx_t] = np.arange(len(I8), dtype=np.int32)
    for k in range(8):
        deg = deg + np.roll(deg, 1, axis=k) + np.roll(deg, -1, axis=k)
        bmin = np.minimum(bmin, np.minimum(np.roll(bmin, 1, axis=k), np.roll(bmin, -1, axis=k)))
        bmax = np.maximum(bmax, np.maximum(np.roll(bmax, 1, axis=k), np.roll(bmax, -1, axis=k)))
    pts = rng.integers(0, 7, size=(200, 8), dtype=np.int16)
    for p in pts:
        diff = np.abs(I8.astype(np.int16) - p[None, :])
        hits_arr = np.flatnonzero(np.all(np.minimum(diff, 7 - diff) <= 1, axis=-1))
        t = tuple(p)
        assert int(deg[t]) == len(hits_arr)
        if len(hits_arr) > 0:
            assert int(bmin[t]) == int(hits_arr.min())
            assert int(bmax[t]) == int(hits_arr.max())

    # Control D: exact stabilizer-order 49 divisibility check on d8_10633_quotient
    w106 = next(w for w in results if w["name"] == "d8_10633_quotient")
    mod49_checks = {
        "M": w106["M"],
        "deg_1_outside_I": w106["degree_coverage"]["deg_1_outside_I"],
        "deg_2_outside_I": w106["degree_coverage"]["deg_2_outside_I"],
        "deg_3_outside_I": w106["degree_coverage"]["deg_3_outside_I"],
        "coupled_2out_2in_moves": w106["augmenting_moves"]["coupled_2out_2in_moves"],
        "frozen_1_private_empty_count": w106["frozen_core"]["frozen_1_private_empty_count"],
        "frozen_2_pair_empty_count": w106["frozen_core"]["frozen_2_pair_empty_count"],
        "slice_min": w106["slice_balance"]["global_min"],
        "slice_max": w106["slice_balance"]["global_max"],
    }
    assert all(v % 49 == 0 for v in mod49_checks.values())

    return {
        "control_a_c7sq_1out_2in": {
            "M": res_a["M"],
            "moves_1out_2in": ama["1out_2in_moves"],
            "sample_verified_size_M_plus_1": True,
        },
        "control_b_c7sq_coupled_2out_3in_vs_bruteforce": {
            "M": res_b["M"],
            "moves_1out_2in": bf_12,
            "coupled_2out_3in_total": bf_23_cpl,
            "coupled_2out_3in_irreducible": bf_23_irred,
            "decoupled_2out_3in_moves": bf_23_dec,
            "exact_match_fast_vs_bruteforce": True,
            "sample_verified_size_M_plus_1": True,
        },
        "control_c_d8_12143_200_random_vertices_bruteforce": {
            "vertices_checked": 200,
            "exact_match_deg_bmin_bmax": True,
        },
        "control_d_d8_10633_mod49_orbit_invariance": {
            "all_divisible_by_49": True,
            "checked_values": mod49_checks,
        },
    }


def main() -> None:
    t_all = time.perf_counter()
    results: list[dict[str, Any]] = []
    for name, origin, path in WITNESSES:
        if not path.exists():
            raise FileNotFoundError(f"Missing witness file: {path}")
        print(f"Analyzing {name} ({path.name}) ...", flush=True)
        res = analyze_witness(name, origin, path)
        am = res["augmenting_moves"]
        fc = res["frozen_core"]
        dc = res["degree_coverage"]
        sb = res["slice_balance"]
        print(
            f"  d={res['d']} M={res['M']} maximal={res['is_maximal']} "
            f"deg0={dc['deg_0_free']} deg1={dc['deg_1_outside_I']} deg2={dc['deg_2_outside_I']} | "
            f"1->2={am['1out_2in_moves']} 2->2(cpl)={am['coupled_2out_2in_moves']} "
            f"2->3(irred)={am['coupled_2out_3in_irreducible']} 2->3(cpl)={am['coupled_2out_3in_total']} "
            f"2->3(dec)={am['decoupled_2out_3in_moves']} | "
            f"froz1={fc['frozen_1_private_empty_frac']:.4f} froz2={fc['frozen_2_pair_empty_frac']:.4f} | "
            f"slice=[{sb['global_min']},{sb['global_max']}] ({sb['global_max_over_min']}x) "
            f"({res['elapsed_seconds']:.2f}s)",
            flush=True,
        )
        results.append(res)

    # Also build compact cross-dimension summary
    summary_rows = []
    for r in results:
        am = r["augmenting_moves"]
        fc = r["frozen_core"]
        dc = r["degree_coverage"]
        sb = r["slice_balance"]
        bd = r["blocker_distributions"]
        summary_rows.append({
            "name": r["name"],
            "d": r["d"],
            "M": r["M"],
            "rate": r["rate"],
            "avg_deg": dc["avg_deg_all"],
            "deg_min_all": dc["deg_min_all"],
            "deg_min_out": dc["deg_min_outside_I"],
            "deg_max": dc["deg_max_all"],
            "deg_0_free": dc["deg_0_free"],
            "deg_1_out": dc["deg_1_outside_I"],
            "deg_2_out": dc["deg_2_outside_I"],
            "deg_3_out": dc["deg_3_outside_I"],
            "f2_pairs": bd["f2_pairs_total"],
            "moves_1out_1in": am["1out_1in_swap_moves"],
            "moves_1out_2in": am["1out_2in_moves"],
            "moves_1out_3in": am["1out_3in_moves"],
            "moves_2out_2in_coupled": am["coupled_2out_2in_moves"],
            "moves_2out_3in_irred": am["coupled_2out_3in_irreducible"],
            "moves_2out_3in_coupled": am["coupled_2out_3in_total"],
            "moves_2out_3in_decoupled": am["decoupled_2out_3in_moves"],
            "frozen_1_private_empty_frac": fc["frozen_1_private_empty_frac"],
            "frozen_1out_2in_frac": fc["frozen_1out_2in_frac"],
            "frozen_2_pair_empty_frac": fc["frozen_2_pair_empty_frac"],
            "frozen_2out_2in_coupled_frac": fc["frozen_2out_2in_coupled_frac"],
            "frozen_2out_3in_irred_frac": fc["frozen_2out_3in_irred_frac"],
            "slice_min": sb["global_min"],
            "slice_max": sb["global_max"],
            "slice_max_over_min": sb["global_max_over_min"],
            "slice_cv": sb["global_cv"],
            "max_3coset_slab_frac": sb["max_3coset_slab_frac_overall"],
        })

    # Verify pairwise distinctness within each dimension
    distinct_checks = {}
    for d in (6, 7, 8):
        sub = [(r["name"], Path(REPO_ROOT / r["source_file"])) for r in results if r["d"] == d]
        powers = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
        sets = {n: set((load_coords(p).astype(np.int64) @ powers).tolist()) for n, p in sub}
        overlaps = {}
        names = [n for n, _ in sub]
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                inter = len(sets[names[i]] & sets[names[j]])
                overlaps[f"{names[i]}__VS__{names[j]}"] = inter
        distinct_checks[f"d{d}"] = overlaps

    print("Running positive controls & independent cross-checks ...", flush=True)
    controls = run_positive_controls(results)
    print("  All 4 positive controls PASSED.", flush=True)

    out_path = Path(__file__).resolve().parent / "output.json"
    payload = {
        "agent": "r2_p4_w16",
        "pod": "pod4_witness",
        "method": "exact 1D-separable circular width-3 (Deg, Bmin, Bmax) + direct coordinate cross-verification + exact non-adjacency pair/triple enumeration",
        "total_witnesses": len(results),
        "total_elapsed_seconds": round(time.perf_counter() - t_all, 3),
        "python_version": sys.version.split()[0],
        "numpy_version": np.__version__,
        "positive_controls": controls,
        "summary_table": summary_rows,
        "pairwise_overlaps": distinct_checks,
        "witnesses": results,
    }
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"\nWrote {out_path} in {payload['total_elapsed_seconds']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
