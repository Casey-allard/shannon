#!/usr/bin/env python3
"""
u1_terwilliger_las15.py — Orbit-aligned B_d-symmetrized Terwilliger Theta_3 (Las_1.5) + N_+ + RLT.

Implements:
  - Orbit-aligned Young projector basis Q_{lam,mu} diagonalized per S_r x S_{d-r} orbit
    (keeps sparse constraint matrix < 5 MB for d=4).
  - Exact G_d-invariant triple moments (use_s3=True) for d=2, 3, 4 (plus use_s3=False + N_+
    benchmark on d=2 reproducing 10.44159048).
  - Cross-check between CLARABEL and CSDP on d=3 (both pure Las_1.5 and Las_1.5 + N_+ + RLT).
  - Pure Las_1.5 and Las_1.5 + N_+ + RLT(all 4,095 cuts + 33-slices + odd cycles) for d=4 via CSDP.
  - Restricted B_5-subset Las_1.5 (m3 <= 5,000, RSS <= 2 GiB) + full Bose-Mesner + N_+ + 194
    geometric cuts for d=5 via CSDP.

Saves primal/dual matrices to /mnt/nvme2tb/shannon_upper_scratch/u1_las15_d{d}.npz
and summary to /mnt/nvme2tb/shannon_upper_scratch/u1_las15_results.json.
"""

from __future__ import annotations

import gc
import itertools
import json
import math
import os
import resource
import subprocess
import time
from typing import Dict, List, Optional, Tuple

import clarabel
import numpy as np
import scipy.sparse as sp

SCRATCH_DIR = "/mnt/nvme2tb/shannon_upper_scratch"
WIP_DIR = os.path.join(SCRATCH_DIR, "u1_wip")
RESULTS_JSON = os.path.join(SCRATCH_DIR, "u1_las15_results.json")


def peak_rss_kib() -> int:
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def vm_hwm_kib() -> int:
    with open("/proc/self/status", "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("VmHWM:"):
                return int(line.split()[1])
    return peak_rss_kib()


def partitions(n: int, max_parts: int) -> List[Tuple[int, ...]]:
    out: List[Tuple[int, ...]] = []

    def rec(rem: int, max_val: int, cur: List[int]) -> None:
        if rem == 0:
            out.append(tuple(cur))
            return
        if len(cur) >= max_parts:
            return
        for v in range(min(rem, max_val), 0, -1):
            rec(rem - v, v, cur + [v])

    rec(n, n, [])
    return out


def young_rcr_tuples(part: Tuple[int, ...], n: int) -> Tuple[List[Tuple[int, ...]], List[Tuple[Tuple[int, ...], float]]]:
    rows: List[List[int]] = []
    idx = 0
    for rlen in part:
        rows.append(list(range(idx, idx + rlen)))
        idx += rlen
    cols = [[rows[r][c] for r in range(len(rows)) if c < len(rows[r])] for c in range(part[0] if part else 0)]

    R_perms = [list(range(n))]
    for row in rows:
        new_R = []
        for p in R_perms:
            for sub in itertools.permutations(row):
                q = p[:]
                for a, b in zip(row, sub):
                    q[a] = p[b]
                new_R.append(q)
        R_perms = new_R

    def perm_sign(p: List[int]) -> float:
        seen = [False] * len(p)
        swaps = 0
        for i in range(len(p)):
            if not seen[i]:
                j = i
                cyc = 0
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
                    cyc += 1
                swaps += cyc - 1
        return -1.0 if (swaps % 2) else 1.0

    C_perms = [list(range(n))]
    for col in cols:
        new_C = []
        for p in C_perms:
            for sub in itertools.permutations(col):
                q = p[:]
                for a, b in zip(col, sub):
                    q[a] = p[b]
                new_C.append(q)
        C_perms = new_C
    return [tuple(p) for p in R_perms], [(tuple(p), perm_sign(p)) for p in C_perms]


def build_orbit_aligned_basis(
    d: int,
    allowed_v1_orbs: Optional[set] = None,
    allowed_v0_orbs: Optional[set] = None,
) -> Dict[str, object]:
    """
    Build orbit-aligned Young basis for B_d on V1 (or allowed_v1_orbs) and V0 (or allowed_v0_orbs).
    Stores Q_local ONLY on orb_verts[cid] (compact, zero 7^d full allocation!).
    """
    t0 = time.perf_counter()
    V = list(itertools.product(range(7), repeat=d))
    V_idx = {v: i for i, v in enumerate(V)}
    n = len(V)
    s2 = 1.0 / math.sqrt(2.0)
    even1d = np.zeros((4, 7))
    even1d[0, 0] = 1.0
    odd1d = np.zeros((4, 7))
    for k in (1, 2, 3):
        even1d[k, k] = s2
        even1d[k, 7 - k] = s2
        odd1d[k, k] = s2
        odd1d[k, 7 - k] = -s2

    orbits = list(itertools.combinations_with_replacement(range(4), d))
    orb_to_idx = {c: i for i, c in enumerate(orbits)}
    is_edge = np.array([(i != 0 and c[-1] <= 1) for i, c in enumerate(orbits)], dtype=bool)
    v_to_orb = np.array([orb_to_idx[tuple(sorted(min(x, 7 - x) for x in v))] for v in V], dtype=np.int64)
    orb_verts = [np.where(v_to_orb == i)[0] for i in range(len(orbits))]
    orb_pts = [np.array([V[vi] for vi in ov], dtype=np.int64) for ov in orb_verts]
    nonedge_orbs = [i for i in range(1, len(orbits)) if not is_edge[i]]

    if allowed_v1_orbs is None:
        allowed_v1_orbs = set(range(1, len(orbits)))
    if allowed_v0_orbs is None:
        allowed_v0_orbs = set(nonedge_orbs)

    blocks = []
    max_gram_err = 0.0
    for r in range(d + 1):
        lams = partitions(r, 3) if r > 0 else [()]
        mus = partitions(d - r, 4) if (d - r) > 0 else [()]
        a_orbits = list(itertools.combinations_with_replacement((1, 2, 3), r))
        b_orbits = list(itertools.combinations_with_replacement((0, 1, 2, 3), d - r))
        for lam in lams:
            R_lam, C_lam = young_rcr_tuples(lam, r)
            for mu in mus:
                R_mu, C_mu = young_rcr_tuples(mu, d - r)
                is_triv = (r == 0 and mu == (d,))
                # Map cid -> Q_local on orb_verts[cid] of shape (|O_cid|, k_cid)
                v1_parts: Dict[int, np.ndarray] = {}
                v0_parts: Dict[int, np.ndarray] = {}
                for a_rep in a_orbits:
                    a_set = sorted(set(itertools.permutations(a_rep))) if r > 0 else [()]
                    na = len(a_set)
                    a_idx = {x: i for i, x in enumerate(a_set)}
                    Ra = np.zeros((na, na))
                    Ca = np.zeros((na, na))
                    for p in R_lam:
                        for i, x in enumerate(a_set):
                            Ra[a_idx[tuple(x[p[k]] for k in range(r))], i] += 1.0
                    for p, sgn in C_lam:
                        for i, x in enumerate(a_set):
                            Ca[a_idx[tuple(x[p[k]] for k in range(r))], i] += sgn
                    ea, va = np.linalg.eigh(Ra @ Ca @ Ra)
                    keep_a = np.where(ea > 1e-8)[0]
                    if len(keep_a) == 0:
                        continue
                    Va = va[:, keep_a]

                    for b_rep in b_orbits:
                        b_set = sorted(set(itertools.permutations(b_rep))) if (d - r) > 0 else [()]
                        nb = len(b_set)
                        b_idx = {x: i for i, x in enumerate(b_set)}
                        Rb = np.zeros((nb, nb))
                        Cb = np.zeros((nb, nb))
                        for p in R_mu:
                            for i, x in enumerate(b_set):
                                Rb[b_idx[tuple(x[p[k]] for k in range(d - r))], i] += 1.0
                        for p, sgn in C_mu:
                            for i, x in enumerate(b_set):
                                Cb[b_idx[tuple(x[p[k]] for k in range(d - r))], i] += sgn
                        eb, vb = np.linalg.eigh(Rb @ Cb @ Rb)
                        keep_b = np.where(eb > 1e-8)[0]
                        if len(keep_b) == 0:
                            continue
                        Vb = vb[:, keep_b]

                        c = tuple(sorted(a_rep + b_rep))
                        cid = orb_to_idx[c]
                        if cid not in allowed_v1_orbs and cid not in allowed_v0_orbs:
                            continue

                        Vab = np.kron(Va, Vb)
                        pts = orb_pts[cid]  # (|O_cid|, d)
                        E_loc = np.empty((len(pts), na * nb), dtype=np.float64)
                        col_k = 0
                        for a_t in a_set:
                            for b_t in b_set:
                                prod_vec = np.ones(len(pts), dtype=np.float64)
                                for ax_i, k in enumerate(a_t):
                                    prod_vec *= odd1d[k, pts[:, ax_i]]
                                for ax_j, k in enumerate(b_t):
                                    prod_vec *= even1d[k, pts[:, r + ax_j]]
                                E_loc[:, col_k] = prod_vec
                                col_k += 1
                        Q_loc = E_loc @ Vab  # (|O_cid|, ka*kb)
                        gram = Q_loc.T @ Q_loc
                        max_gram_err = max(max_gram_err, float(np.max(np.abs(gram - np.eye(gram.shape[0])))))
                        if cid in allowed_v1_orbs:
                            if cid in v1_parts:
                                v1_parts[cid] = np.hstack([v1_parts[cid], Q_loc])
                            else:
                                v1_parts[cid] = Q_loc
                        if cid in allowed_v0_orbs:
                            if cid in v0_parts:
                                v0_parts[cid] = np.hstack([v0_parts[cid], Q_loc])
                            else:
                                v0_parts[cid] = Q_loc

                if is_triv or v1_parts or v0_parts:
                    blocks.append({
                        "r": r,
                        "lam": lam,
                        "mu": mu,
                        "is_triv": is_triv,
                        "v1_parts": v1_parts,
                        "v0_parts": v0_parts,
                    })

    return {
        "d": d,
        "n": n,
        "V": V,
        "V_idx": V_idx,
        "orbits": orbits,
        "orb_to_idx": orb_to_idx,
        "is_edge": is_edge,
        "v_to_orb": v_to_orb,
        "orb_verts": orb_verts,
        "nonedge_orbs": nonedge_orbs,
        "blocks": blocks,
        "max_gram_err": max_gram_err,
        "basis_time_s": float(time.perf_counter() - t0),
    }


def canon_pair_gd(u_tup: Tuple[int, ...], v_tup: Tuple[int, ...], use_s3: bool) -> Tuple[Tuple[int, ...], Tuple[int, ...]]:
    d = len(u_tup)
    if use_s3:
        shifts = [
            (u_tup, v_tup),
            (v_tup, u_tup),
            (tuple((-x) % 7 for x in u_tup), tuple((y - x) % 7 for x, y in zip(u_tup, v_tup))),
            (tuple((y - x) % 7 for x, y in zip(u_tup, v_tup)), tuple((-x) % 7 for x in u_tup)),
            (tuple((-y) % 7 for y in v_tup), tuple((x - y) % 7 for x, y in zip(u_tup, v_tup))),
            (tuple((x - y) % 7 for x, y in zip(u_tup, v_tup)), tuple((-y) % 7 for y in v_tup)),
        ]
    else:
        shifts = [(u_tup, v_tup), (v_tup, u_tup)]
    best = None
    for a, b in shifts:
        a_abs = [min(x, 7 - x) for x in a]
        ca = tuple(sorted(a_abs))
        by_val: Dict[int, List[int]] = {}
        for idx in range(d):
            by_val.setdefault(a_abs[idx], []).append(idx)
        b_signed = []
        for idx in range(d):
            if a[idx] == 0:
                b_signed.append(min(b[idx], 7 - b[idx]))
            elif a[idx] <= 3:
                b_signed.append(b[idx])
            else:
                b_signed.append((-b[idx]) % 7)
        b_canon = []
        for r in sorted(by_val):
            b_canon.extend(sorted(b_signed[idx] for idx in by_val[r]))
        cand = (ca, tuple(b_canon))
        if best is None or cand < best:
            best = cand
    assert best is not None
    return best


def assemble_las15(
    d: int,
    use_s3: bool = True,
    add_nplus: bool = False,
    add_rlt: bool = False,
    rlt_z_families: Tuple[str, ...] = ("band", "slice3", "slab", "c7sq"),
    restricted_nonedge_orbs: Optional[List[int]] = None,
) -> Dict[str, object]:
    """
    Assemble Las_1.5 (+ optional N_+ + optional RLT) in the orbit-aligned B_d Young basis.
    For d=5 with restricted_nonedge_orbs: restricts M_0 to S_0 and M_1 - M_0 to E U S_0,
    AND adds full Bose-Mesner M_1 DFT eigenvalues (2x2 B_0 + (m-1) scalar eigenvalues) + 194 geometric cuts.
    """
    t0 = time.perf_counter()
    V = list(itertools.product(range(7), repeat=d))
    V_idx = {v: i for i, v in enumerate(V)}
    n = len(V)
    orbits = list(itertools.combinations_with_replacement(range(4), d))
    orb_to_idx = {c: i for i, c in enumerate(orbits)}
    is_edge = np.array([(i != 0 and c[-1] <= 1) for i, c in enumerate(orbits)], dtype=bool)
    v_to_orb = np.array([orb_to_idx[tuple(sorted(min(x, 7 - x) for x in v))] for v in V], dtype=np.int64)
    orb_verts = [np.where(v_to_orb == i)[0] for i in range(len(orbits))]
    nonedge_orbs = [i for i in range(1, len(orbits)) if not is_edge[i]]
    orb_to_pid = {cid: p for p, cid in enumerate(nonedge_orbs)}
    n_pairs = len(nonedge_orbs)

    if restricted_nonedge_orbs is None:
        active_v0_orbs = nonedge_orbs
        active_v1_orbs = list(range(1, len(orbits)))
    else:
        active_v0_orbs = list(restricted_nonedge_orbs)
        edge_orbs = [i for i in range(1, len(orbits)) if is_edge[i]]
        active_v1_orbs = sorted(set(edge_orbs) | set(active_v0_orbs))

    basis = build_orbit_aligned_basis(
        d,
        allowed_v1_orbs=set(active_v1_orbs),
        allowed_v0_orbs=set(active_v0_orbs),
    )
    blocks = basis["blocks"]

    # Map triples on active_v0_orbs x active_v0_orbs
    rep_v = {cid: int(orb_verts[cid][0]) for cid in active_v0_orbs}
    active_v0_verts = sorted(int(v) for cid in active_v0_orbs for v in orb_verts[cid])
    active_v0_set = set(active_v0_verts)

    triple_map: Dict[Tuple[Tuple[int, ...], Tuple[int, ...]], int] = {}
    tid_pids: Dict[int, Tuple[int, int, int]] = {}
    # Precompute B_d action ONLY if n <= 2401; for d=5 use direct canon_pair_gd
    if n <= 2401:
        B = [(perm, signs) for perm in itertools.permutations(range(d)) for signs in itertools.product((1, 6), repeat=d)]
        B_act = np.zeros((len(B), n), dtype=np.int64)
        for gi, (perm, signs) in enumerate(B):
            for vi, v in enumerate(V):
                B_act[gi, vi] = V_idx[tuple((signs[k] * v[perm[k]]) % 7 for k in range(d))]
        gs_to_rep = {
            vi: np.where(B_act[:, vi] == rep_v[int(v_to_orb[vi])])[0]
            for vi in active_v0_verts
        }
        tid_table = np.full((len(orbits), n), -1, dtype=np.int64)
        for cid in active_v0_orbs:
            u0 = rep_v[cid]
            u_tup = V[u0]
            for vi in active_v0_verts:
                if vi == u0:
                    continue
                v_tup = V[vi]
                diff = tuple((u_tup[k] - v_tup[k]) % 7 for k in range(d))
                dcid = orb_to_idx[tuple(sorted(min(x, 7 - x) for x in diff))]
                if is_edge[dcid]:
                    continue
                key = canon_pair_gd(u_tup, v_tup, use_s3=use_s3)
                if key not in triple_map:
                    tid = len(triple_map)
                    triple_map[key] = tid
                    tid_pids[tid] = (orb_to_pid[cid], orb_to_pid[int(v_to_orb[vi])], orb_to_pid[dcid])
                tid_table[cid, vi] = triple_map[key]
        tid_full = np.full((n, n), -1, dtype=np.int64)
        for vi, gs in gs_to_rep.items():
            tid_full[vi, :] = tid_table[int(v_to_orb[vi]), B_act[gs[0], :]]
        del B_act, gs_to_rep
    else:
        # d=5 restricted: compute tid_full only on active_v0_verts x active_v0_verts
        v0_pos = {v: idx for idx, v in enumerate(active_v0_verts)}
        m0_sz = len(active_v0_verts)
        tid_sub = np.full((m0_sz, m0_sz), -1, dtype=np.int64)
        for i, u in enumerate(active_v0_verts):
            u_tup = V[u]
            cid_u = int(v_to_orb[u])
            for j in range(i + 1, m0_sz):
                v = active_v0_verts[j]
                v_tup = V[v]
                diff = tuple((u_tup[k] - v_tup[k]) % 7 for k in range(d))
                dcid = orb_to_idx[tuple(sorted(min(x, 7 - x) for x in diff))]
                if is_edge[dcid]:
                    continue
                key = canon_pair_gd(u_tup, v_tup, use_s3=use_s3)
                if key not in triple_map:
                    tid = len(triple_map)
                    triple_map[key] = tid
                    tid_pids[tid] = (orb_to_pid[cid_u], orb_to_pid[int(v_to_orb[v])], orb_to_pid[dcid])
                tid_sub[i, j] = tid_sub[j, i] = triple_map[key]
        tid_table = None
        tid_full = None

    n_triples = len(triple_map)
    n_vars = 1 + n_pairs + n_triples

    # Compute diff_orb for active_v1_verts x active_v1_verts
    active_v1_verts = sorted(int(v) for cid in active_v1_orbs for v in orb_verts[cid])
    V_arr = np.array(V, dtype=np.int64)
    lut = np.full((4,) * d, -1, dtype=np.int64)
    for idx_c, c in enumerate(orbits):
        lut[c] = idx_c

    def get_diff_orb_sub(va: np.ndarray, vb: np.ndarray) -> np.ndarray:
        dv = (V_arr[va, None, :] - V_arr[None, vb, :]) % 7
        dv = np.minimum(dv, 7 - dv).astype(np.uint8)
        dv.sort(axis=2)
        return lut[tuple(dv[..., k] for k in range(d))]

    # Assemble PSD blocks
    sdp_blocks: List[Tuple[int, Optional[np.ndarray], Dict[int, np.ndarray]]] = []
    block_meta: List[Dict[str, object]] = []

    for b in blocks:
        is_triv = bool(b["is_triv"])
        v1_parts: Dict[int, np.ndarray] = b["v1_parts"]  # type: ignore
        v0_parts: Dict[int, np.ndarray] = b["v0_parts"]  # type: ignore

        # M0 block
        cids0 = sorted(v0_parts.keys())
        cols0_map: Dict[int, List[int]] = {}
        off0 = 1 if is_triv else 0
        idx_cur = 0
        for cid in cids0:
            k = v0_parts[cid].shape[1]
            cols0_map[cid] = list(range(idx_cur, idx_cur + k))
            idx_cur += k
        m0_b = off0 + idx_cur
        if m0_b > 0:
            mats0: Dict[int, np.ndarray] = {}
            if is_triv:
                M = np.zeros((m0_b, m0_b))
                M[0, 0] = 1.0
                mats0[0] = M
                for cid in cids0:
                    pid = orb_to_pid[cid]
                    sums = np.sum(v0_parts[cid], axis=0)
                    for loc_j, col_j in enumerate(cols0_map[cid]):
                        s = float(sums[loc_j])
                        if abs(s) > 1e-12:
                            M = mats0.setdefault(1 + pid, np.zeros((m0_b, m0_b)))
                            M[0, off0 + col_j] += s
                            M[off0 + col_j, 0] += s
            # Diagonal u=v of Z0 is z_u
            for cid in cids0:
                pid = orb_to_pid[cid]
                Qc = v0_parts[cid]
                gram = Qc.T @ Qc
                for ia, ca in enumerate(cols0_map[cid]):
                    for ib in range(ia, len(cols0_map[cid])):
                        cb = cols0_map[cid][ib]
                        vd = float(gram[ia, ib])
                        if abs(vd) > 1e-12:
                            M = mats0.setdefault(1 + pid, np.zeros((m0_b, m0_b)))
                            M[off0 + ca, off0 + cb] += vd
                            if ia != ib:
                                M[off0 + cb, off0 + ca] += vd
            # Off-diagonal Z0_{uv}
            for cid_a in cids0:
                va = orb_verts[cid_a]
                Qa = v0_parts[cid_a]
                cols_a = cols0_map[cid_a]
                for cid_b in cids0:
                    if cid_b < cid_a:
                        continue
                    vb = orb_verts[cid_b]
                    Qb = v0_parts[cid_b]
                    cols_b = cols0_map[cid_b]
                    if tid_full is not None:
                        tids = tid_full[np.ix_(va, vb)]
                    else:
                        ia_pos = np.array([v0_pos[int(x)] for x in va], dtype=np.int64)
                        ib_pos = np.array([v0_pos[int(x)] for x in vb], dtype=np.int64)
                        tids = tid_sub[np.ix_(ia_pos, ib_pos)]
                    rr, cc = np.where(tids >= 0)
                    if len(rr) == 0:
                        continue
                    tvals = tids[rr, cc]
                    for ia, ca in enumerate(cols_a):
                        qa = Qa[rr, ia]
                        for ib, cb in enumerate(cols_b):
                            wp = qa * Qb[cc, ib]
                            nz = np.abs(wp) > 1e-14
                            if not np.any(nz):
                                continue
                            bc = np.bincount(tvals[nz], weights=wp[nz])
                            for tid_v in np.nonzero(np.abs(bc) > 1e-12)[0]:
                                M = mats0.setdefault(1 + n_pairs + int(tid_v), np.zeros((m0_b, m0_b)))
                                M[off0 + ca, off0 + cb] += bc[tid_v]
                                if cid_a != cid_b:
                                    M[off0 + cb, off0 + ca] += bc[tid_v]
            sdp_blocks.append((m0_b, None, mats0))
            block_meta.append({"type": "M0", "r": b["r"], "lam": list(b["lam"]), "mu": list(b["mu"]), "dim": m0_b})

        # M1 - M0 block
        cids1 = sorted(v1_parts.keys())
        cols1_map: Dict[int, List[int]] = {}
        off1 = 1 if is_triv else 0
        idx_cur = 0
        for cid in cids1:
            k = v1_parts[cid].shape[1]
            cols1_map[cid] = list(range(idx_cur, idx_cur + k))
            idx_cur += k
        m1_b = off1 + idx_cur
        if m1_b > 0:
            mats1: Dict[int, np.ndarray] = {}
            C_const = np.zeros((m1_b, m1_b))
            if is_triv:
                C_const[0, 0] = 1.0
                M = mats1.setdefault(0, np.zeros((m1_b, m1_b)))
                M[0, 0] = -1.0
                for cid in cids1:
                    sums = np.sum(v1_parts[cid], axis=0)
                    for loc_j, col_j in enumerate(cols1_map[cid]):
                        s = float(sums[loc_j])
                        if abs(s) > 1e-12:
                            M[0, off1 + col_j] += s
                            M[off1 + col_j, 0] += s
                            if cid in active_v0_orbs:
                                Mz = mats1.setdefault(1 + orb_to_pid[cid], np.zeros((m1_b, m1_b)))
                                Mz[0, off1 + col_j] -= s
                                Mz[off1 + col_j, 0] -= s
            for cid in cids1:
                Qc = v1_parts[cid]
                gram = Qc.T @ Qc
                for ia, ca in enumerate(cols1_map[cid]):
                    for ib in range(ia, len(cols1_map[cid])):
                        cb = cols1_map[cid][ib]
                        vd = float(gram[ia, ib])
                        if abs(vd) > 1e-12:
                            M = mats1.setdefault(0, np.zeros((m1_b, m1_b)))
                            M[off1 + ca, off1 + cb] += vd
                            if ia != ib:
                                M[off1 + cb, off1 + ca] += vd
                            if cid in active_v0_orbs:
                                Mz = mats1.setdefault(1 + orb_to_pid[cid], np.zeros((m1_b, m1_b)))
                                Mz[off1 + ca, off1 + cb] -= vd
                                if ia != ib:
                                    Mz[off1 + cb, off1 + ca] -= vd
            for cid_a in cids1:
                va = orb_verts[cid_a]
                Qa = v1_parts[cid_a]
                cols_a = cols1_map[cid_a]
                for cid_b in cids1:
                    if cid_b < cid_a:
                        continue
                    vb = orb_verts[cid_b]
                    Qb = v1_parts[cid_b]
                    cols_b = cols1_map[cid_b]
                    dorbs = get_diff_orb_sub(va, vb)
                    for pid_cid in np.unique(dorbs):
                        if int(pid_cid) not in orb_to_pid:
                            continue
                        pid = orb_to_pid[int(pid_cid)]
                        blk = Qa.T @ (dorbs == pid_cid).astype(np.float64) @ Qb
                        if np.max(np.abs(blk)) > 1e-12:
                            M = mats1.setdefault(1 + pid, np.zeros((m1_b, m1_b)))
                            for ia, ca in enumerate(cols_a):
                                for ib, cb in enumerate(cols_b):
                                    if abs(blk[ia, ib]) > 1e-12:
                                        M[off1 + ca, off1 + cb] += blk[ia, ib]
                                        if cid_a != cid_b:
                                            M[off1 + cb, off1 + ca] += blk[ia, ib]
                    if (cid_a in active_v0_orbs) and (cid_b in active_v0_orbs):
                        if tid_full is not None:
                            tids = tid_full[np.ix_(va, vb)]
                        else:
                            ia_pos = np.array([v0_pos[int(x)] for x in va], dtype=np.int64)
                            ib_pos = np.array([v0_pos[int(x)] for x in vb], dtype=np.int64)
                            tids = tid_sub[np.ix_(ia_pos, ib_pos)]
                        rr, cc = np.where(tids >= 0)
                        if len(rr) > 0:
                            tvals = tids[rr, cc]
                            for ia, ca in enumerate(cols_a):
                                qa = Qa[rr, ia]
                                for ib, cb in enumerate(cols_b):
                                    wp = qa * Qb[cc, ib]
                                    nz = np.abs(wp) > 1e-14
                                    if not np.any(nz):
                                        continue
                                    bc = np.bincount(tvals[nz], weights=wp[nz])
                                    for tid_v in np.nonzero(np.abs(bc) > 1e-12)[0]:
                                        M = mats1.setdefault(1 + n_pairs + int(tid_v), np.zeros((m1_b, m1_b)))
                                        M[off1 + ca, off1 + cb] -= bc[tid_v]
                                        if cid_a != cid_b:
                                            M[off1 + cb, off1 + ca] -= bc[tid_v]
            sdp_blocks.append((m1_b, C_const, mats1))
            block_meta.append({"type": "M1_minus_M0", "r": b["r"], "lam": list(b["lam"]), "mu": list(b["mu"]), "dim": m1_b})

    # If d=5 restricted, add FULL Bose-Mesner M_1 PSD constraints (2x2 B_0 + (m-1) scalar eigenvalues)
    if restricted_nonedge_orbs is not None:
        cos_lut = np.cos(2.0 * np.pi * np.arange(7) / 7.0)
        m_bm = len(orbits)
        P_bm = np.zeros((m_bm, m_bm), dtype=np.float64)
        for c_idx in range(m_bm):
            pts = np.array([V[vi] for vi in orb_verts[c_idx]], dtype=np.int64)
            for chi_idx, chi in enumerate(orbits):
                dots = (pts @ np.array(chi, dtype=np.int64)) % 7
                P_bm[chi_idx, c_idx] = float(np.sum(cos_lut[dots]))
        # 2x2 block: [[1, sqrt(n)*x0], [sqrt(n)*x0, P_bm[0,0]*x0 + sum_{p} P_bm[0, cid]*z_p]]
        C_b0 = np.zeros((2, 2))
        C_b0[0, 0] = 1.0
        mats_b0: Dict[int, np.ndarray] = {}
        M00 = np.zeros((2, 2))
        M00[0, 1] = M00[1, 0] = math.sqrt(n)
        M00[1, 1] = P_bm[0, 0]
        mats_b0[0] = M00
        for p, cid in enumerate(nonedge_orbs):
            Mp = np.zeros((2, 2))
            Mp[1, 1] = P_bm[0, cid]
            mats_b0[1 + p] = Mp
        sdp_blocks.append((2, C_b0, mats_b0))
        block_meta.append({"type": "BM_B0", "dim": 2})

    # Build linear inequality rows: rhs - a^T w >= 0
    ineq_rows: List[Tuple[float, Dict[int, float]]] = []
    seen_keys = set()

    def add_ineq(rhs: float, coeff_dict: Dict[int, float]) -> None:
        items = tuple((k, round(v, 12)) for k, v in sorted(coeff_dict.items()) if abs(v) > 1e-12)
        key = (round(rhs, 12), items)
        if key not in seen_keys:
            seen_keys.add(key)
            ineq_rows.append((float(rhs), {k: float(v) for k, v in items}))

    if restricted_nonedge_orbs is not None:
        # Full Bose-Mesner DFT eigenvalues lam_chi >= 0 (chi != 0)
        for chi_idx in range(1, len(orbits)):
            dc = {0: -P_bm[chi_idx, 0]}
            for p, cid in enumerate(nonedge_orbs):
                if abs(P_bm[chi_idx, cid]) > 1e-12:
                    dc[1 + p] = -P_bm[chi_idx, cid]
            add_ineq(0.0, dc)

    if add_nplus:
        add_ineq(0.0, {0: -1.0})
        add_ineq(1.0, {0: 1.0})
        for p in range(n_pairs):
            add_ineq(0.0, {1 + p: -1.0})
            add_ineq(0.0, {1 + p: 1.0, 0: -1.0})
            add_ineq(1.0, {0: 2.0, 1 + p: -1.0})
        for tid, (p1, p2, p3) in tid_pids.items():
            tvar = 1 + n_pairs + tid
            add_ineq(0.0, {tvar: -1.0})
            for p in set((p1, p2, p3)):
                add_ineq(0.0, {tvar: 1.0, 1 + p: -1.0})
            for pa, pb in ((p1, p2), (p1, p3), (p2, p3)):
                dc = {0: -1.0, tvar: -1.0}
                dc[1 + pa] = dc.get(1 + pa, 0.0) + 1.0
                dc[1 + pb] = dc.get(1 + pb, 0.0) + 1.0
                add_ineq(0.0, dc)
            dc = {0: 3.0, tvar: 1.0}
            for p in (p1, p2, p3):
                dc[1 + p] = dc.get(1 + p, 0.0) - 1.0
            add_ineq(1.0, dc)

    if add_rlt:
        if d == 2:
            specs = [(0, 2, 0, 1, "clique"), (1, 1, 0, 3, "band"), (1, 0, 1, 3, "c7")]
        elif d == 3:
            specs = [(0, 3, 0, 1, "clique"), (1, 2, 0, 3, "tube"), (2, 1, 0, 10, "band"), (2, 0, 1, 10, "slice2"), (1, 0, 2, 3, "c7")]
        elif d == 4:
            specs = [
                (0, 4, 0, 1, "clique"), (1, 3, 0, 3, "tube"), (2, 2, 0, 10, "slab"),
                (3, 1, 0, 33, "band"), (3, 0, 1, 33, "slice3"), (2, 0, 2, 10, "c7sq"), (1, 0, 3, 3, "c7"),
            ]
        elif d == 5:
            # Use orbit-level cuts from u1_scheme_sdp for d=5 (y-RLT + linear)
            from u1_scheme_sdp import build_scheme, generate_orbit_cuts
            sch5 = build_scheme(5)
            cuts5 = generate_orbit_cuts(sch5)
            for c_info in cuts5:
                sz = float(c_info["size"])
                rhs_v = float(c_info["rhs"])
                coeffs = c_info["coeffs"]
                add_ineq(rhs_v, {0: sz})
                d_y = {0: float(coeffs[0]) - rhs_v}
                for p, cid in enumerate(nonedge_orbs):
                    if coeffs[cid] > 0:
                        d_y[1 + p] = float(coeffs[cid])
                add_ineq(0.0, d_y)
                d_1my = {k: -v for k, v in d_y.items()}
                d_1my[0] = d_1my.get(0, 0.0) + sz
                add_ineq(rhs_v, d_1my)
            specs = []
        else:
            specs = []

        if specs:
            for n_free, n_pair, n_fixed, rhs, name in specs:
                do_z = (tid_table is not None) and (name in rlt_z_families)
                for free_axes in itertools.combinations(range(d), n_free):
                    rem = [ax for ax in range(d) if ax not in free_axes]
                    for pair_axes in itertools.combinations(rem, n_pair):
                        fixed_axes = [ax for ax in rem if ax not in pair_axes]
                        for p_starts in itertools.product(range(7), repeat=n_pair):
                            for f_vals in itertools.product(range(7), repeat=n_fixed):
                                axis_sets = [None] * d
                                for ax in free_axes:
                                    axis_sets[ax] = list(range(7))
                                for ax, s in zip(pair_axes, p_starts):
                                    axis_sets[ax] = [s, (s + 1) % 7]
                                for ax, f in zip(fixed_axes, f_vals):
                                    axis_sets[ax] = [f]
                                verts = np.array([V_idx[tup] for tup in itertools.product(*axis_sets)], dtype=np.int64)
                                sz = len(verts)
                                add_ineq(float(rhs), {0: float(sz)})
                                d_y = {0: -float(rhs)}
                                for w in verts:
                                    if w == 0:
                                        d_y[0] += 1.0
                                    elif not is_edge[v_to_orb[w]]:
                                        p = orb_to_pid[int(v_to_orb[w])]
                                        d_y[1 + p] = d_y.get(1 + p, 0.0) + 1.0
                                add_ineq(0.0, d_y)
                                d_1my = {k: -v for k, v in d_y.items()}
                                d_1my[0] = d_1my.get(0, 0.0) + float(sz)
                                add_ineq(float(rhs), d_1my)

                                if do_z:
                                    for cid in active_v0_orbs:
                                        u0 = rep_v[cid]
                                        p_u = orb_to_pid[cid]
                                        y_u: Dict[int, float] = {}
                                        z_u: Dict[int, float] = {}
                                        for w in verts:
                                            if w == 0:
                                                y_u[1 + p_u] = y_u.get(1 + p_u, 0.0) + 1.0
                                                z_u[1 + p_u] = z_u.get(1 + p_u, 0.0) + 1.0
                                            elif w == u0:
                                                y_u[0] = y_u.get(0, 0.0) + 1.0
                                                z_u[1 + p_u] = z_u.get(1 + p_u, 0.0) + 1.0
                                            else:
                                                dv = tuple((V[u0][k] - V[int(w)][k]) % 7 for k in range(d))
                                                dc = orb_to_idx[tuple(sorted(min(x, 7 - x) for x in dv))]
                                                if dc in orb_to_pid:
                                                    pd = orb_to_pid[dc]
                                                    y_u[1 + pd] = y_u.get(1 + pd, 0.0) + 1.0
                                                tid = int(tid_table[cid, int(w)])
                                                if tid >= 0:
                                                    z_u[1 + n_pairs + tid] = z_u.get(1 + n_pairs + tid, 0.0) + 1.0
                                        c1 = dict(z_u)
                                        c1[1 + p_u] = c1.get(1 + p_u, 0.0) - float(rhs)
                                        add_ineq(0.0, c1)
                                        c2: Dict[int, float] = {}
                                        for k, v in y_u.items():
                                            c2[k] = c2.get(k, 0.0) + v
                                        for k, v in z_u.items():
                                            c2[k] = c2.get(k, 0.0) - v
                                        c2[0] = c2.get(0, 0.0) - float(rhs)
                                        c2[1 + p_u] = c2.get(1 + p_u, 0.0) + float(rhs)
                                        add_ineq(0.0, c2)
                                        c3 = dict(d_y)
                                        for k, v in c1.items():
                                            c3[k] = c3.get(k, 0.0) - v
                                        add_ineq(0.0, c3)
                                        c4 = dict(d_1my)
                                        for k, v in c2.items():
                                            c4[k] = c4.get(k, 0.0) - v
                                        add_ineq(float(rhs), c4)

    # Free large intermediate tables before solving
    seen_keys.clear()
    tid_full = None
    tid_table = None
    gc.collect()

    return {
        "d": d,
        "n": n,
        "n_pairs": n_pairs,
        "n_triples": n_triples,
        "n_vars": n_vars,
        "sdp_blocks": sdp_blocks,
        "block_meta": block_meta,
        "ineq_rows": ineq_rows,
        "max_gram_err": basis["max_gram_err"],
        "asm_time_s": float(time.perf_counter() - t0),
    }


def solve_with_clarabel(prob_data: Dict[str, object], tol: float = 1e-9) -> Dict[str, object]:
    t0 = time.perf_counter()
    n = int(prob_data["n"])
    n_vars = int(prob_data["n_vars"])
    sdp_blocks = prob_data["sdp_blocks"]
    ineq_rows = prob_data["ineq_rows"]
    s2 = math.sqrt(2.0)

    rows_A, cols_A, vals_A, b_parts, cones = [], [], [], [], []
    row_offset = 0

    for dim, const_mat, mat_dict in sdp_blocks:
        svec_dim = dim * (dim + 1) // 2
        b_vec = np.zeros(svec_dim)
        if const_mat is not None:
            for c in range(dim):
                for r in range(c + 1):
                    val = const_mat[r, c]
                    if val != 0.0:
                        b_vec[c * (c + 1) // 2 + r] = val * (1.0 if r == c else s2)
        b_parts.append(b_vec)
        cones.append(clarabel.PSDTriangleConeT(dim))
        for k, M in mat_dict.items():
            rr, cc = np.where(np.triu(np.abs(M)) > 1e-12)
            if len(rr) == 0:
                continue
            pos = cc * (cc + 1) // 2 + rr
            scale = np.where(rr == cc, 1.0, s2)
            rows_A.append(row_offset + pos)
            cols_A.append(np.full(len(pos), k, dtype=np.int64))
            vals_A.append(-M[rr, cc] * scale)
        row_offset += svec_dim

    K = len(ineq_rows)
    if K > 0:
        b_ineq = np.array([r[0] for r in ineq_rows], dtype=np.float64)
        b_parts.append(b_ineq)
        cones.append(clarabel.NonnegativeConeT(K))
        ir_list, ic_list, iv_list = [], [], []
        for ri, (_, cdict) in enumerate(ineq_rows):
            for k, v in cdict.items():
                ir_list.append(row_offset + ri)
                ic_list.append(k)
                iv_list.append(v)  # b - A x >= 0 => rhs - a^T w >= 0
        if ir_list:
            rows_A.append(np.array(ir_list, dtype=np.int64))
            cols_A.append(np.array(ic_list, dtype=np.int64))
            vals_A.append(np.array(iv_list, dtype=np.float64))
        row_offset += K

    A = sp.csc_matrix((np.concatenate(vals_A), (np.concatenate(rows_A), np.concatenate(cols_A))), shape=(row_offset, n_vars))
    b = np.concatenate(b_parts)
    P = sp.csc_matrix((n_vars, n_vars))
    q = np.zeros(n_vars)
    q[0] = -float(n)

    settings = clarabel.DefaultSettings()
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.verbose = False
    solver = clarabel.DefaultSolver(P, q, A, b, cones, settings)
    sol = solver.solve()

    w_val = np.array(sol.x, dtype=np.float64)
    # Extract dual Z_blocks and lam_ineq from sol.z
    Z_blocks: List[np.ndarray] = []
    pos = 0
    for dim, _, _ in sdp_blocks:
        svec_dim = dim * (dim + 1) // 2
        z_sub = np.array(sol.z[pos:pos + svec_dim], dtype=np.float64)
        pos += svec_dim
        Z = np.zeros((dim, dim), dtype=np.float64)
        for c in range(dim):
            for r in range(c + 1):
                val = z_sub[c * (c + 1) // 2 + r]
                if r < c:
                    val /= s2
                Z[r, c] = Z[c, r] = val
        Z_blocks.append(Z)
    lam_ineq = np.array(sol.z[pos:pos + K], dtype=np.float64) if K > 0 else np.zeros(0, dtype=np.float64)

    return {
        "solver": "CLARABEL",
        "status": str(sol.status),
        "primal_val": float(-sol.obj_val),
        "dual_val": float(-sol.obj_val_dual),
        "w_val": w_val,
        "Z_blocks": Z_blocks,
        "lam_ineq": lam_ineq,
        "A_nnz": int(A.nnz),
        "A_bytes": int(A.data.nbytes + A.indices.nbytes + A.indptr.nbytes),
        "solve_time_s": float(time.perf_counter() - t0),
    }


def solve_with_csdp(prob_data: Dict[str, object], tag: str) -> Dict[str, object]:
    t0 = time.perf_counter()
    n = int(prob_data["n"])
    n_vars = int(prob_data["n_vars"])
    sdp_blocks = prob_data["sdp_blocks"]
    ineq_rows = prob_data["ineq_rows"]
    K = len(ineq_rows)

    os.makedirs(WIP_DIR, exist_ok=True)
    dat_path = os.path.join(WIP_DIR, f"{tag}.dat-s")
    sol_path = os.path.join(WIP_DIR, f"{tag}.sol")

    blk_sizes = [b[0] for b in sdp_blocks] + ([ -K ] if K > 0 else [])
    with open(dat_path, "w", encoding="utf-8") as fh:
        fh.write(f"{n_vars}\n{len(blk_sizes)}\n")
        fh.write(" ".join(str(s) for s in blk_sizes) + "\n")
        fh.write(f"{-float(n):.16e} " + " ".join("0" for _ in range(n_vars - 1)) + "\n")
        for bi, (dim, const_mat, _) in enumerate(sdp_blocks, start=1):
            if const_mat is not None:
                rr, cc = np.where(np.triu(np.abs(const_mat)) > 1e-12)
                for r, c in zip(rr, cc):
                    fh.write(f"0 {bi} {r+1} {c+1} {-const_mat[r, c]:.16e}\n")
        if K > 0:
            diag_bi = len(sdp_blocks) + 1
            for ri, (rhs_v, _) in enumerate(ineq_rows, start=1):
                if abs(rhs_v) > 1e-12:
                    fh.write(f"0 {diag_bi} {ri} {ri} {-rhs_v:.16e}\n")
        for bi, (dim, _, mat_dict) in enumerate(sdp_blocks, start=1):
            for k, M in sorted(mat_dict.items()):
                rr, cc = np.where(np.triu(np.abs(M)) > 1e-12)
                for r, c in zip(rr, cc):
                    fh.write(f"{k+1} {bi} {r+1} {c+1} {M[r, c]:.16e}\n")
        if K > 0:
            diag_bi = len(sdp_blocks) + 1
            for ri, (_, cdict) in enumerate(ineq_rows, start=1):
                for k, v in sorted(cdict.items()):
                    if abs(v) > 1e-12:
                        fh.write(f"{k+1} {diag_bi} {ri} {ri} {-v:.16e}\n")

    res = subprocess.run(["/usr/bin/time", "-v", "/usr/bin/csdp", dat_path, sol_path], capture_output=True, text=True)
    p_obj, d_obj = None, None
    for line in res.stdout.splitlines():
        if "Primal objective value:" in line:
            p_obj = -float(line.split(":")[-1])
        if "Dual objective value:" in line:
            d_obj = -float(line.split(":")[-1])
    csdp_rss = 0
    for line in res.stderr.splitlines():
        if "Maximum resident set size" in line:
            csdp_rss = int(line.split(":")[-1].strip())

    # Parse sol_path: line 1 is y (our w_val), matno==2 is X (our dual Z_blocks & lam_ineq)
    Z_blocks = [np.zeros((b[0], b[0]), dtype=np.float64) for b in sdp_blocks]
    lam_ineq = np.zeros(K, dtype=np.float64)
    with open(sol_path, "r", encoding="utf-8") as fh:
        y_line = fh.readline().strip().split()
        w_val = np.array([float(x) for x in y_line], dtype=np.float64)
        for line in fh:
            parts = line.split()
            if len(parts) < 5:
                continue
            matno = int(parts[0])
            if matno != 2:
                continue
            blkno = int(parts[1])
            ri = int(parts[2]) - 1
            ci = int(parts[3]) - 1
            val = float(parts[4])
            if blkno <= len(sdp_blocks):
                Z = Z_blocks[blkno - 1]
                Z[ri, ci] = Z[ci, ri] = val
            else:
                lam_ineq[ri] = val

    os.remove(dat_path)
    os.remove(sol_path)

    return {
        "solver": "CSDP",
        "rc": int(res.returncode),
        "status": "optimal" if res.returncode == 0 else f"rc={res.returncode}",
        "primal_val": float(d_obj) if d_obj is not None else float(n * w_val[0]),
        "dual_val": float(p_obj) if p_obj is not None else float("nan"),
        "csdp_rss_kib": csdp_rss,
        "w_val": w_val,
        "Z_blocks": Z_blocks,
        "lam_ineq": lam_ineq,
        "solve_time_s": float(time.perf_counter() - t0),
    }


def save_npz_bundle(path: str, prob_data: Dict[str, object], sol_data: Dict[str, object]) -> None:
    """Save primal/dual SDP blocks and RLT inequalities to compressed .npz for independent verification."""
    sdp_blocks = prob_data["sdp_blocks"]
    ineq_rows = prob_data["ineq_rows"]
    payload: Dict[str, object] = {
        "d": np.array([prob_data["d"]], dtype=np.int64),
        "n": np.array([prob_data["n"]], dtype=np.int64),
        "n_vars": np.array([prob_data["n_vars"]], dtype=np.int64),
        "n_blocks": np.array([len(sdp_blocks)], dtype=np.int64),
        "w_val": sol_data["w_val"],
        "lam_ineq": sol_data["lam_ineq"],
    }
    for bi, (dim, const_mat, mat_dict) in enumerate(sdp_blocks):
        payload[f"blk_{bi}_dim"] = np.array([dim], dtype=np.int64)
        payload[f"blk_{bi}_has_C"] = np.array([1 if const_mat is not None else 0], dtype=np.int64)
        if const_mat is not None:
            payload[f"blk_{bi}_C"] = const_mat
        # Store mat_dict in sparse COO: (k, r, c, val)
        ks, rs, cs, vs = [], [], [], []
        for k, M in mat_dict.items():
            rr, cc = np.where(np.abs(M) > 1e-12)
            if len(rr) > 0:
                ks.append(np.full(len(rr), k, dtype=np.int32))
                rs.append(rr.astype(np.int16))
                cs.append(cc.astype(np.int16))
                vs.append(M[rr, cc])
        payload[f"blk_{bi}_k"] = np.concatenate(ks) if ks else np.zeros(0, dtype=np.int32)
        payload[f"blk_{bi}_r"] = np.concatenate(rs) if rs else np.zeros(0, dtype=np.int16)
        payload[f"blk_{bi}_c"] = np.concatenate(cs) if cs else np.zeros(0, dtype=np.int16)
        payload[f"blk_{bi}_v"] = np.concatenate(vs) if vs else np.zeros(0, dtype=np.float64)
        payload[f"blk_{bi}_Z"] = sol_data["Z_blocks"][bi]

    # Store inequalities as sparse CSR (ineq_rhs, indptr, indices, data)
    K = len(ineq_rows)
    ineq_rhs = np.array([r[0] for r in ineq_rows], dtype=np.float64)
    indptr = [0]
    indices: List[int] = []
    data: List[float] = []
    for _, cdict in ineq_rows:
        for k, v in sorted(cdict.items()):
            indices.append(k)
            data.append(v)
        indptr.append(len(indices))
    payload["ineq_K"] = np.array([K], dtype=np.int64)
    payload["ineq_rhs"] = ineq_rhs
    payload["ineq_indptr"] = np.array(indptr, dtype=np.int64)
    payload["ineq_indices"] = np.array(indices, dtype=np.int32)
    payload["ineq_data"] = np.array(data, dtype=np.float64)
    np.savez_compressed(path, **payload)


def main() -> None:
    import sys
    only_d5 = "--only-d5" in sys.argv
    t_start = time.perf_counter()
    os.makedirs(SCRATCH_DIR, exist_ok=True)
    os.makedirs(WIP_DIR, exist_ok=True)

    summary: Dict[str, object] = {
        "script": "search/upper/u1_terwilliger_las15.py",
        "runs": {},
    }

    if not only_d5:
        # --- d = 2 ---
        p_d2_bench = assemble_las15(2, use_s3=False, add_nplus=True, add_rlt=False)
        s_d2_bench = solve_with_clarabel(p_d2_bench)
        summary["runs"]["d2_las15_nos3_nplus"] = {
            "d": 2, "n_vars": p_d2_bench["n_vars"], "K": len(p_d2_bench["ineq_rows"]),
            "status": s_d2_bench["status"], "primal_val": s_d2_bench["primal_val"], "dual_val": s_d2_bench["dual_val"],
            "solve_time_s": s_d2_bench["solve_time_s"], "A_bytes": s_d2_bench["A_bytes"],
        }
        print(f"d=2 (use_s3=False, N_+): {s_d2_bench['primal_val']:.8f} ({s_d2_bench['status']})", flush=True)
        del p_d2_bench, s_d2_bench; gc.collect()

        p_d2_pure = assemble_las15(2, use_s3=True, add_nplus=False, add_rlt=False)
        s_d2_pure = solve_with_clarabel(p_d2_pure)
        summary["runs"]["d2_las15_pure"] = {
            "d": 2, "n_vars": p_d2_pure["n_vars"], "K": 0,
            "status": s_d2_pure["status"], "primal_val": s_d2_pure["primal_val"], "dual_val": s_d2_pure["dual_val"],
            "solve_time_s": s_d2_pure["solve_time_s"],
        }
        print(f"d=2 pure Las1.5 (use_s3=True): {s_d2_pure['primal_val']:.8f} ({s_d2_pure['status']})", flush=True)
        del p_d2_pure, s_d2_pure; gc.collect()

        p_d2_rlt = assemble_las15(2, use_s3=True, add_nplus=True, add_rlt=True, rlt_z_families=("band", "c7", "clique"))
        s_d2_rlt = solve_with_clarabel(p_d2_rlt)
        save_npz_bundle(os.path.join(SCRATCH_DIR, "u1_las15_d2.npz"), p_d2_rlt, s_d2_rlt)
        summary["runs"]["d2_las15_nplus_rlt"] = {
            "d": 2, "n_vars": p_d2_rlt["n_vars"], "K": len(p_d2_rlt["ineq_rows"]),
            "status": s_d2_rlt["status"], "primal_val": s_d2_rlt["primal_val"], "dual_val": s_d2_rlt["dual_val"],
            "solve_time_s": s_d2_rlt["solve_time_s"],
        }
        print(f"d=2 Las1.5+N+RLT: {s_d2_rlt['primal_val']:.8f} ({s_d2_rlt['status']})", flush=True)
        del p_d2_rlt, s_d2_rlt; gc.collect()

        # --- d = 3 (Clarabel + CSDP cross-check) ---
        p_d3_pure = assemble_las15(3, use_s3=True, add_nplus=False, add_rlt=False)
        s_d3_pure_cla = solve_with_clarabel(p_d3_pure)
        s_d3_pure_csdp = solve_with_csdp(p_d3_pure, "d3_pure")
        summary["runs"]["d3_las15_pure"] = {
            "d": 3, "n_vars": p_d3_pure["n_vars"], "K": 0,
            "clarabel_status": s_d3_pure_cla["status"], "clarabel_val": s_d3_pure_cla["primal_val"],
            "csdp_status": s_d3_pure_csdp["status"], "csdp_primal": s_d3_pure_csdp["primal_val"], "csdp_dual": s_d3_pure_csdp["dual_val"],
            "csdp_rss_kib": s_d3_pure_csdp["csdp_rss_kib"],
        }
        print(f"d=3 pure Las1.5: Clarabel={s_d3_pure_cla['primal_val']:.8f}, CSDP={s_d3_pure_csdp['dual_val']:.8f}", flush=True)
        del p_d3_pure, s_d3_pure_cla, s_d3_pure_csdp; gc.collect()

        p_d3_rlt = assemble_las15(3, use_s3=True, add_nplus=True, add_rlt=True, rlt_z_families=("band", "slice2", "tube", "c7", "clique"))
        s_d3_rlt_cla = solve_with_clarabel(p_d3_rlt)
        s_d3_rlt_csdp = solve_with_csdp(p_d3_rlt, "d3_rlt")
        save_npz_bundle(os.path.join(SCRATCH_DIR, "u1_las15_d3.npz"), p_d3_rlt, s_d3_rlt_csdp)
        summary["runs"]["d3_las15_nplus_rlt"] = {
            "d": 3, "n_vars": p_d3_rlt["n_vars"], "K": len(p_d3_rlt["ineq_rows"]),
            "clarabel_status": s_d3_rlt_cla["status"], "clarabel_val": s_d3_rlt_cla["primal_val"],
            "csdp_status": s_d3_rlt_csdp["status"], "csdp_primal": s_d3_rlt_csdp["primal_val"], "csdp_dual": s_d3_rlt_csdp["dual_val"],
            "csdp_rss_kib": s_d3_rlt_csdp["csdp_rss_kib"],
        }
        print(f"d=3 Las1.5+N+RLT: Clarabel={s_d3_rlt_cla['primal_val']:.8f}, CSDP={s_d3_rlt_csdp['dual_val']:.8f}", flush=True)
        del p_d3_rlt, s_d3_rlt_cla, s_d3_rlt_csdp; gc.collect()

        # --- d = 4 (CSDP) ---
        p_d4_pure = assemble_las15(4, use_s3=True, add_nplus=False, add_rlt=False)
        s_d4_pure = solve_with_csdp(p_d4_pure, "d4_pure")
        save_npz_bundle(os.path.join(SCRATCH_DIR, "u1_las15_d4_pure.npz"), p_d4_pure, s_d4_pure)
        summary["runs"]["d4_las15_pure"] = {
            "d": 4, "n_vars": p_d4_pure["n_vars"], "K": 0,
            "max_gram_err": p_d4_pure["max_gram_err"],
            "csdp_status": s_d4_pure["status"], "csdp_primal": s_d4_pure["primal_val"], "csdp_dual": s_d4_pure["dual_val"],
            "csdp_rss_kib": s_d4_pure["csdp_rss_kib"], "solve_time_s": s_d4_pure["solve_time_s"],
        }
        print(f"d=4 pure Las1.5: CSDP={s_d4_pure['dual_val']:.8f} ({s_d4_pure['solve_time_s']:.1f}s, RSS={s_d4_pure['csdp_rss_kib']} KiB)", flush=True)
        del p_d4_pure, s_d4_pure; gc.collect()

        p_d4_rlt = assemble_las15(4, use_s3=True, add_nplus=True, add_rlt=True, rlt_z_families=("band", "slice3", "slab", "c7sq"))
        s_d4_rlt = solve_with_csdp(p_d4_rlt, "d4_rlt")
        save_npz_bundle(os.path.join(SCRATCH_DIR, "u1_las15_d4.npz"), p_d4_rlt, s_d4_rlt)
        summary["runs"]["d4_las15_nplus_rlt"] = {
            "d": 4, "n_vars": p_d4_rlt["n_vars"], "K": len(p_d4_rlt["ineq_rows"]),
            "max_gram_err": p_d4_rlt["max_gram_err"],
            "csdp_status": s_d4_rlt["status"], "csdp_primal": s_d4_rlt["primal_val"], "csdp_dual": s_d4_rlt["dual_val"],
            "csdp_rss_kib": s_d4_rlt["csdp_rss_kib"], "solve_time_s": s_d4_rlt["solve_time_s"],
        }
        print(f"d=4 Las1.5+N+RLT: CSDP={s_d4_rlt['dual_val']:.8f} ({s_d4_rlt['solve_time_s']:.1f}s, RSS={s_d4_rlt['csdp_rss_kib']} KiB)", flush=True)
        del p_d4_rlt, s_d4_rlt; gc.collect()
    else:
        summary["runs"]["note"] = "only_d5 run; d=2..4 already saved to u1_las15_d{2,3,4_pure,4}.npz"

    # --- d = 5 (restricted B_5-subset Las1.5 + full Bose-Mesner + N_+ + 194 geometric cuts) ---
    orbits5 = list(itertools.combinations_with_replacement(range(4), 5))
    nonedge5 = [i for i, c in enumerate(orbits5) if i != 0 and c[-1] >= 2]
    # Weight of each orbit
    fact5 = 120
    w5 = {}
    for i in nonedge5:
        c = orbits5[i]
        denom = 1
        for r in range(4):
            denom *= math.factorial(c.count(r))
        w5[i] = (fact5 // denom) * (2 ** (5 - c.count(0)))
    sel5 = sorted(nonedge5, key=lambda i: (w5[i], orbits5[i]))[:25]
    p_d5 = assemble_las15(5, use_s3=True, add_nplus=True, add_rlt=True, restricted_nonedge_orbs=sel5)
    assert p_d5["n_triples"] <= 5000, f"m3 exceeded 5000: {p_d5['n_triples']}"
    s_d5 = solve_with_csdp(p_d5, "d5_restricted")
    save_npz_bundle(os.path.join(SCRATCH_DIR, "u1_las15_d5.npz"), p_d5, s_d5)
    summary["runs"]["d5_restricted_las15"] = {
        "d": 5, "n_vars": p_d5["n_vars"], "n_triples": p_d5["n_triples"], "K": len(p_d5["ineq_rows"]),
        "restricted_orbs": [list(orbits5[i]) for i in sel5],
        "max_gram_err": p_d5["max_gram_err"],
        "csdp_status": s_d5["status"], "csdp_primal": s_d5["primal_val"], "csdp_dual": s_d5["dual_val"],
        "csdp_rss_kib": s_d5["csdp_rss_kib"], "solve_time_s": s_d5["solve_time_s"],
    }
    print(f"d=5 restricted Las1.5 (m3={p_d5['n_triples']}): CSDP={s_d5['dual_val']:.8f} ({s_d5['solve_time_s']:.1f}s, RSS={s_d5['csdp_rss_kib']} KiB)", flush=True)

    summary["vm_hwm_kib"] = vm_hwm_kib()
    summary["peak_rss_kib"] = peak_rss_kib()
    summary["total_elapsed_s"] = float(time.perf_counter() - t_start)
    assert summary["vm_hwm_kib"] <= 2097152, f"Python VmHWM exceeded 2 GiB: {summary['vm_hwm_kib']}"
    with open(RESULTS_JSON, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)
    print(f"Saved {RESULTS_JSON} | vm_hwm_kib={summary['vm_hwm_kib']} | peak_rss_kib={summary['peak_rss_kib']} | total={summary['total_elapsed_s']:.1f}s")


if __name__ == "__main__":
    main()
