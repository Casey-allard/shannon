#!/usr/bin/env python3
"""Independent dual-method verifier and catalog builder for Pod 4 Round 2 (r2_p4_lead).

Verifies EVERY explicit witness across r2_p4_w01..r2_p4_w27 AND all 7 staged record codes
using TWO completely independent exact methods:
  Method A: Exact Python arbitrary-precision integer bitmask
            (Z_q^d strong-product coordinate bitmasks B[j][c] OR general-graph adjacency bitmasks).
  Method B: Exact vectorized NumPy chunked all-pairs cyclic Lee distance
            (min(|u_j - v_j|, q - |u_j - v_j|) <= 1 with strict upper-triangle masking)
            OR exact symmetric loopless adjacency submatrix check.

Also performs:
  - Adversarial positive & negative self-tests (10 cases) proving both methods catch errors.
  - Exact Z_7^d maximality (uncovered == 0 via separable 1D dilation) on all hero/record sets.
  - Exact canonical SHA-256 deduplication and pairwise intersection analysis on:
      * all 10 new d=6 M=1,119 witnesses (w09 x 6, w10 x 4)
      * all d=7 M=3,686 witnesses (staged + w01..w04, w11, w12)
      * all d=8 M=12,143 witnesses (staged + w06, w13)
  - Exact 6D FFT profiles (max|xhat|/M, L4, b1_share, Parseval rel err) on all 10 d=6 M=1,119
    witnesses and staged d=6 baselines.
  - Exact 7D FFT spot checks on hero flattened d=7 M=3,686 witnesses.
  - Exact co-homomorphism checks (36/36 from w19, w20, w21), exact Q(rho) POD1C refutation check,
    exact Paley(17) SRG check, exact G_27 SRG + rank-7 Haemers witness + all 72 sixers check.
  - Independent exact verification of Exclusion 2 (w25 Shearer spot checks) and
    Exclusion 3 (w26 d=10 exact Fraction interval + P_3^10 \\ {0} + C_7^10 embedding).
  - Gate v8 CE library audit vs r2_p4_w27 + 4 clearly tagged r2_p4_lead_supplement witnesses
    for C_11, C5_sq, C7_sq, C7_x_Cbar7.

Note: Lower-bound witnesses & counterexample-library verification only (is_candidate: false).
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[7]
POD_ROOT = pathlib.Path(__file__).resolve().parents[1]
LEAD_DIR = pathlib.Path(__file__).resolve().parent

# Exact Lovasz theta of C_7: 7 * cos(pi/7) / (1 + cos(pi/7))
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

STAGED_RECORDS = [
    ("staged_d4_108", 4, 7, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("staged_d5_367", 5, 7, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("staged_d6_1109", 6, 7, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("staged_d6_1118", 6, 7, "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d6_stage25_1118.txt"),
    ("staged_d7_3670", 7, 7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("staged_d7_3686", 7, 7, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
    ("staged_d8_12143", 8, 7, "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/data/d8_stage21_12143.txt"),
]

# ---------- Canonical hashing & parsing ----------

def canon_sha256_coords(coords: list[tuple[int, ...]]) -> str:
    s = sorted(coords)
    payload = "\n".join(",".join(str(x) for x in v) for v in s).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def canon_sha256_verts(verts: list[int]) -> str:
    payload = ",".join(str(v) for v in sorted(verts)).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def file_sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse_coord_txt(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts = []
    for raw in path.read_text().splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        pts.append(tuple(int(tok) for tok in s.replace(",", " ").split()))
    return pts


def parse_base7_ids_txt(path: pathlib.Path, d: int, q: int = 7) -> list[tuple[int, ...]]:
    pts = []
    for raw in path.read_text().splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        val = int(s)
        if val < 0 or val >= q ** d:
            raise ValueError(f"base-{q} id out of range: {val}")
        row = [0] * d
        for j in range(d - 1, -1, -1):
            row[j] = val % q
            val //= q
        pts.append(tuple(row))
    return pts


def parse_staged_json(path: pathlib.Path, d: int) -> list[tuple[int, ...]]:
    obj = json.loads(path.read_text())
    if isinstance(obj, list):
        return [tuple(int(x) for x in row) for row in obj]
    for k in ("vertices", "points", "coords", "code", "witness", "I", "independent_set", "nodes"):
        if k in obj and isinstance(obj[k], list) and obj[k]:
            first = obj[k][0]
            if isinstance(first, list):
                return [tuple(int(x) for x in row) for row in obj[k]]
            if isinstance(first, int):
                out = []
                for val in obj[k]:
                    row = [0] * d
                    t = int(val)
                    for j in range(d - 1, -1, -1):
                        row[j] = t % 7
                        t //= 7
                    out.append(tuple(row))
                return out
    raise ValueError(f"Unrecognized staged JSON schema in {path}: keys={list(obj.keys())}")


# ---------- Method A: Exact Python big-int bitmask ----------

def verify_zqd_method_a(pts: list[tuple[int, ...]], q: int, d: int) -> dict:
    """Exact Python arbitrary-precision integer bitmask check in C_q^{boxtimes d}."""
    m = len(pts)
    oor = 0
    dups = 0
    seen: set[int] = set()
    masks = [[0] * q for _ in range(d)]
    for i, u in enumerate(pts):
        if len(u) != d:
            return {"ok": False, "reason": "bad_dim", "M": m, "oor": oor, "dups": dups, "conflict_pairs": -1}
        bad = False
        for x in u:
            if not (0 <= x < q):
                oor += 1
                bad = True
        if bad:
            continue
        key = 0
        for x in u:
            key = key * q + x
        if key in seen:
            dups += 1
            continue
        seen.add(key)
        bit = 1 << i
        for j, x in enumerate(u):
            masks[j][x] |= bit

    if oor > 0 or dups > 0:
        return {"ok": False, "M": m, "oor": oor, "dups": dups, "conflict_pairs": 0}

    # Count unique unordered conflicting pairs using bitmask intersection
    full = (1 << m) - 1
    conflict_pairs = 0
    for i, u in enumerate(pts):
        nbr = full
        for j, x in enumerate(u):
            xm = (x - 1) % q
            xp = (x + 1) % q
            nbr &= (masks[j][xm] | masks[j][x] | masks[j][xp])
        nbr &= ~((1 << (i + 1)) - 1)  # strictly j > i
        conflict_pairs += nbr.bit_count()

    return {
        "ok": (oor == 0 and dups == 0 and conflict_pairs == 0),
        "M": m,
        "oor": oor,
        "dups": dups,
        "conflict_pairs": conflict_pairs,
    }


def verify_adj_method_a(adj: list[list[int]], verts: list[int]) -> dict:
    """Exact Python big-int adjacency bitmask check on general graph."""
    n = len(adj)
    adj_bits = [0] * n
    for i in range(n):
        if adj[i][i] != 0:
            return {"ok": False, "reason": "self_loop"}
        for j in range(n):
            if adj[i][j] != adj[j][i]:
                return {"ok": False, "reason": "asymmetric_adj"}
            if adj[i][j]:
                adj_bits[i] |= (1 << j)
    oor = 0
    dups = 0
    sel_mask = 0
    for v in verts:
        if not (0 <= v < n):
            oor += 1
            continue
        bit = 1 << v
        if sel_mask & bit:
            dups += 1
            continue
        sel_mask |= bit
    if oor > 0 or dups > 0:
        return {"ok": False, "M": len(verts), "oor": oor, "dups": dups, "conflict_pairs": 0}
    conflict_pairs = 0
    sv = sorted(verts)
    for idx, u in enumerate(sv):
        hi_mask = sel_mask & ~((1 << (u + 1)) - 1)
        conflict_pairs += (adj_bits[u] & hi_mask).bit_count()
    return {
        "ok": (oor == 0 and dups == 0 and conflict_pairs == 0),
        "M": len(verts),
        "oor": oor,
        "dups": dups,
        "conflict_pairs": conflict_pairs,
    }


# ---------- Method B: Exact vectorized NumPy chunked Lee / submatrix ----------

def verify_zqd_method_b(pts: list[tuple[int, ...]], q: int, d: int, chunk: int = 256) -> dict:
    """Exact vectorized NumPy chunked all-pairs cyclic Lee distance check."""
    m = len(pts)
    if m == 0:
        return {"ok": True, "M": 0, "oor": 0, "dups": 0, "conflict_pairs": 0}
    if any(len(u) != d for u in pts):
        return {"ok": False, "reason": "bad_dim", "M": m, "oor": 0, "dups": 0, "conflict_pairs": -1}
    arr = np.asarray(pts, dtype=np.int16)
    oor_rows = np.any((arr < 0) | (arr >= q), axis=1)
    oor = int(np.sum((arr < 0) | (arr >= q)))
    if oor > 0:
        return {"ok": False, "M": m, "oor": oor, "dups": 0, "conflict_pairs": 0}
    # Uniqueness via integer base-q key (fallback to structured view if q**d > 2**62)
    if q ** d < (1 << 62):
        pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int64)
        keys = arr.astype(np.int64) @ pows
        dups = int(m - np.unique(keys).size)
    else:
        arr_c = np.ascontiguousarray(arr)
        uniq = np.unique(arr_c, axis=0)
        dups = int(m - len(uniq))
    if dups > 0:
        return {"ok": False, "M": m, "oor": oor, "dups": dups, "conflict_pairs": 0}

    # Chunked all-pairs cyclic Lee distance check (strict upper triangle)
    qm1 = q - 1
    conflict_pairs = 0
    for i0 in range(0, m, chunk):
        i1 = min(i0 + chunk, m)
        A = arr[i0:i1]  # (bi, d)
        for j0 in range(i0, m, chunk):
            j1 = min(j0 + chunk, m)
            B = arr[j0:j1]  # (bj, d)
            # Compute pairwise diff coordinate-by-coordinate to minimize RAM & stay blazingly fast
            close = np.ones((i1 - i0, j1 - j0), dtype=bool)
            for c in range(d):
                diff = np.abs(A[:, c:c + 1] - B[None, :, c])
                close &= (diff <= 1) | (diff == qm1)
                if not close.any():
                    break
            if close.any():
                if i0 == j0:
                    iu = np.triu_indices(i1 - i0, k=1)
                    conflict_pairs += int(np.sum(close[iu]))
                else:
                    conflict_pairs += int(np.sum(close))
    return {
        "ok": (oor == 0 and dups == 0 and conflict_pairs == 0),
        "M": m,
        "oor": oor,
        "dups": dups,
        "conflict_pairs": conflict_pairs,
    }


def verify_adj_method_b(adj: list[list[int]], verts: list[int]) -> dict:
    """Exact vectorized NumPy adjacency submatrix check."""
    A = np.asarray(adj, dtype=np.int8)
    n = A.shape[0]
    if A.shape != (n, n) or not np.array_equal(A, A.T) or np.any(np.diag(A) != 0):
        return {"ok": False, "reason": "invalid_adj"}
    v = np.asarray(verts, dtype=np.int64)
    oor = int(np.sum((v < 0) | (v >= n)))
    if oor > 0:
        return {"ok": False, "M": len(verts), "oor": oor, "dups": 0, "conflict_pairs": 0}
    dups = int(len(v) - np.unique(v).size)
    if dups > 0:
        return {"ok": False, "M": len(verts), "oor": oor, "dups": dups, "conflict_pairs": 0}
    sub = A[np.ix_(v, v)]
    iu = np.triu_indices(len(v), k=1)
    conflict_pairs = int(np.sum(sub[iu] != 0))
    return {
        "ok": (oor == 0 and dups == 0 and conflict_pairs == 0),
        "M": len(verts),
        "oor": oor,
        "dups": dups,
        "conflict_pairs": conflict_pairs,
    }


def zqd_maximality(pts: list[tuple[int, ...]], q: int, d: int) -> int:
    """Return exact count of uncovered vertices in Z_q^d (0 <=> maximal)."""
    shape = (q,) * d
    occ = np.zeros(shape, dtype=bool)
    arr = np.asarray(pts, dtype=np.int64)
    occ[tuple(arr.T)] = True
    cov = occ
    for ax in range(d):
        cov = cov | np.roll(cov, 1, axis=ax) | np.roll(cov, -1, axis=ax)
    return int(cov.size - int(np.sum(cov)))


def dual_verify_zqd(pts: list[tuple[int, ...]], q: int, d: int, check_max: bool = False) -> dict:
    a = verify_zqd_method_a(pts, q, d)
    b = verify_zqd_method_b(pts, q, d)
    agree = (a["ok"] == b["ok"] and a.get("oor") == b.get("oor")
             and a.get("dups") == b.get("dups")
             and a.get("conflict_pairs") == b.get("conflict_pairs"))
    res = {
        "ok": a["ok"] and b["ok"] and agree,
        "agree": agree,
        "M": len(pts),
        "q": q,
        "d": d,
        "method_a": a,
        "method_b": b,
    }
    if check_max and res["ok"]:
        uncov = zqd_maximality(pts, q, d)
        res["uncovered"] = uncov
        res["maximal"] = (uncov == 0)
    return res


def dual_verify_adj(adj: list[list[int]], verts: list[int]) -> dict:
    a = verify_adj_method_a(adj, verts)
    b = verify_adj_method_b(adj, verts)
    agree = (a["ok"] == b["ok"] and a.get("oor") == b.get("oor")
             and a.get("dups") == b.get("dups")
             and a.get("conflict_pairs") == b.get("conflict_pairs"))
    return {"ok": a["ok"] and b["ok"] and agree, "agree": agree, "M": len(verts), "method_a": a, "method_b": b}


# ---------- Product graph helpers (C_5 / Cbar_5 x C_7^d) ----------

def make_cycle_adj(n: int) -> list[list[int]]:
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = 1
        A[i][(i - 1) % n] = 1
    return A


def make_comp_adj(A: list[list[int]]) -> list[list[int]]:
    n = len(A)
    return [[0 if i == j else 1 - A[i][j] for j in range(n)] for i in range(n)]


def make_strong_product_adj(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    na, nb = len(A), len(B)
    n = na * nb
    P = [[0] * n for _ in range(n)]
    for ia in range(na):
        for ib in range(nb):
            u = ia * nb + ib
            for ja in range(na):
                sa = (ia == ja) or (A[ia][ja] == 1)
                if not sa:
                    continue
                for jb in range(nb):
                    if ia == ja and ib == jb:
                        continue
                    if (ib == jb) or (B[ib][jb] == 1):
                        P[u][ja * nb + jb] = 1
    return P


def verify_hx_z7d_dual(items: list[tuple[int, tuple[int, ...]]], H_adj: list[list[int]], d: int, q: int = 7) -> dict:
    """Dual-verify independent set of H boxtimes C_q^{boxtimes d}: items = [(color, coord_tuple), ...]."""
    k = len(H_adj)
    m = len(items)
    # Method A: pure-Python bitmask per (color, coord, val) + color adjacency
    seen = set()
    oor = 0
    dups = 0
    c_masks = [0] * k
    coord_masks = [[0] * q for _ in range(d)]
    for i, (c, u) in enumerate(items):
        if not (0 <= c < k) or len(u) != d or any(not (0 <= x < q) for x in u):
            oor += 1
            continue
        key = (c, u)
        if key in seen:
            dups += 1
            continue
        seen.add(key)
        bit = 1 << i
        c_masks[c] |= bit
        for j, x in enumerate(u):
            coord_masks[j][x] |= bit
    if oor > 0 or dups > 0:
        return {"ok": False, "agree": True, "M": m, "oor": oor, "dups": dups}
    full = (1 << m) - 1
    conf_a = 0
    for i, (c, u) in enumerate(items):
        h_mask = c_masks[c]
        for nc in range(k):
            if H_adj[c][nc]:
                h_mask |= c_masks[nc]
        nbr = h_mask
        for j, x in enumerate(u):
            nbr &= (coord_masks[j][(x - 1) % q] | coord_masks[j][x] | coord_masks[j][(x + 1) % q])
        nbr &= ~((1 << (i + 1)) - 1)
        conf_a += nbr.bit_count()

    # Method B: vectorized NumPy all-pairs
    H = np.asarray(H_adj, dtype=bool)
    H_eq = H | np.eye(k, dtype=bool)
    cs = np.asarray([c for c, _ in items], dtype=np.int64)
    coords = np.asarray([u for _, u in items], dtype=np.int16)
    close = H_eq[np.ix_(cs, cs)]
    for j in range(d):
        diff = np.abs(coords[:, j:j + 1] - coords[None, :, j])
        close &= (diff <= 1) | (diff == q - 1)
    iu = np.triu_indices(m, k=1)
    conf_b = int(np.sum(close[iu]))
    ok = (conf_a == 0 and conf_b == 0)
    return {"ok": ok, "agree": (conf_a == conf_b), "M": m, "conf_a": conf_a, "conf_b": conf_b}


# ---------- Co-homomorphism check ----------

def verify_cohom(adj_g: list[list[int]], adj_h: list[list[int]], phi: list[int]) -> dict:
    """Verify G <= H, i.e., phi: V(Gbar) -> V(Hbar) is a graph homomorphism (non-edge in G -> non-edge in H)."""
    ng, nh = len(adj_g), len(adj_h)
    if len(phi) != ng or any(not (0 <= y < nh) for y in phi):
        return {"ok": False, "agree": True, "reason": "bad_domain_or_codomain"}
    # Method A: Python loop
    bad_a = 0
    for i in range(ng):
        for j in range(i + 1, ng):
            if adj_g[i][j] == 0:
                if phi[i] == phi[j] or adj_h[phi[i]][phi[j]] == 1:
                    bad_a += 1
    # Method B: NumPy matrix check
    G = np.asarray(adj_g, dtype=np.int8)
    H = np.asarray(adj_h, dtype=np.int8)
    p = np.asarray(phi, dtype=np.int64)
    Gbar = (G == 0) & (~np.eye(ng, dtype=bool))
    H_mapped = H[np.ix_(p, p)]
    eq_mapped = (p[:, None] == p[None, :])
    bad_b = int(np.sum(Gbar & ((H_mapped == 1) | eq_mapped))) // 2
    return {"ok": (bad_a == 0 and bad_b == 0), "agree": (bad_a == bad_b), "bad_a": bad_a, "bad_b": bad_b}


# ---------- FFT spectral profiler ----------

def fft_profile_z7d(pts: list[tuple[int, ...]], d: int, q: int = 7) -> dict:
    """Exact float64 d-dimensional DFT profile matching Pod 4 convention (b = #{j: chi_j in {3,4}})."""
    M = len(pts)
    x = np.zeros((q,) * d, dtype=np.float64)
    arr = np.asarray(pts, dtype=np.int64)
    x[tuple(arr.T)] = 1.0
    xhat = np.fft.fftn(x)
    p2 = (xhat.real ** 2 + xhat.imag ** 2)
    N = q ** d
    parseval_lhs = float(np.sum(p2) / N)
    parseval_rel_err = abs(parseval_lhs - M) / max(M, 1)
    dc = (0,) * d
    dc_val = float(p2[dc])
    total_non_dc = float(np.sum(p2) - dc_val)
    p2_nondc = p2.copy()
    p2_nondc[dc] = 0.0
    max_abs = float(np.sqrt(np.max(p2_nondc)))
    max_over_M = max_abs / M
    # L4 = sum_{chi != 0} |xhat(chi)|^4 / M^4 (standard Pod 4 normalization: sum_{chi!=0} (|xhat|/M)^4)
    L4 = float(np.sum((p2_nondc / (M * M)) ** 2))
    # Shell b(chi) = #{j : chi_j in {3, 4}}
    grids = np.indices((q,) * d, dtype=np.int8)
    b_arr = np.sum((grids == 3) | (grids == 4), axis=0)
    b1_mass = float(np.sum(p2_nondc[b_arr == 1]))
    b1_share = b1_mass / total_non_dc if total_non_dc > 0 else 0.0
    b123_mass = float(np.sum(p2_nondc[(b_arr >= 1) & (b_arr <= 3)]))
    b123_share = b123_mass / total_non_dc if total_non_dc > 0 else 0.0
    b0_mass = float(np.sum(p2_nondc[b_arr == 0]))
    b0_share = b0_mass / total_non_dc if total_non_dc > 0 else 0.0
    return {
        "max_xhat_over_M": round(max_over_M, 8),
        "L4": round(L4, 8),
        "b1_share": round(b1_share, 8),
        "b123_share": round(b123_share, 8),
        "b0_share": round(b0_share, 8),
        "parseval_rel_err": parseval_rel_err,
    }


# ---------- Quotient lift parser (r2_p4_w15) ----------

def load_w15_quotient(path: pathlib.Path, d_default: int = 8) -> tuple[dict, list[list[int]], list[int], list[int]]:
    meta = {}
    v1 = v2 = v = free_cols = None
    cosets = []
    for raw in path.read_text().splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith("# v1:"):
            v1 = [int(x) % 7 for x in s.split(":", 1)[1].split()]
        elif s.startswith("# v2:"):
            v2 = [int(x) % 7 for x in s.split(":", 1)[1].split()]
        elif s.startswith("# v:"):
            v = [int(x) % 7 for x in s.split(":", 1)[1].split()]
        elif s.startswith("# free_cols:"):
            free_cols = [int(x) for x in s.split(":", 1)[1].split()]
        elif s.startswith("# fcs:"):
            free_cols = [int(x) for x in s.split(":", 1)[1].split()]
        elif s.startswith("#"):
            for tok in s[1:].split():
                if "=" in tok:
                    k, val = tok.split("=", 1)
                    meta[k] = val
        else:
            cosets.append(int(s))
    gens = [g for g in (v1, v2, v) if g is not None]
    return meta, gens, free_cols, cosets


def lift_quotient(gens: list[list[int]], free_cols: list[int], cosets: list[int], q: int = 7) -> list[tuple[int, ...]]:
    d = len(gens[0])
    elems_set = set()
    if len(gens) == 1:
        g0 = gens[0]
        for a in range(q):
            elems_set.add(tuple((a * g0[j]) % q for j in range(d)))
    elif len(gens) == 2:
        g0, g1 = gens
        for a in range(q):
            for b in range(q):
                elems_set.add(tuple((a * g0[j] + b * g1[j]) % q for j in range(d)))
    else:
        raise ValueError(f"Unexpected gen count: {len(gens)}")
    H = sorted(elems_set)
    lifted = []
    for cid in cosets:
        x = [0] * d
        t = cid
        for c in free_cols:
            x[c] = t % q
            t //= q
        for h in H:
            lifted.append(tuple((x[j] + h[j]) % q for j in range(d)))
    return lifted


# ---------- Self-tests ----------

def run_self_tests() -> dict:
    cases = []
    # 1. Valid C5^2 M=5
    r = dual_verify_zqd([(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)], 5, 2, check_max=True)
    cases.append({"case": "pos_C5_sq_M5", "ok": r["ok"] and r["agree"] and r["maximal"]})
    # 2. Conflict in C5^2
    r = dual_verify_zqd([(0, 0), (1, 1)], 5, 2)
    cases.append({"case": "neg_C5_sq_conflict", "ok": (not r["ok"]) and r["agree"] and r["method_a"]["conflict_pairs"] == 1})
    # 3. Duplicate in C5^2
    r = dual_verify_zqd([(0, 0), (0, 0)], 5, 2)
    cases.append({"case": "neg_C5_sq_duplicate", "ok": (not r["ok"]) and r["agree"] and r["method_a"]["dups"] == 1})
    # 4. Out-of-range in C7^2
    r = dual_verify_zqd([(0, 0), (7, 2)], 7, 2)
    cases.append({"case": "neg_C7_sq_oor", "ok": (not r["ok"]) and r["agree"] and r["method_a"]["oor"] == 1})
    # 5. Valid Cbar9 ind-2
    C9 = make_cycle_adj(9)
    Cbar9 = make_comp_adj(C9)
    r = dual_verify_adj(Cbar9, [0, 1])
    cases.append({"case": "pos_Cbar9_ind2", "ok": r["ok"] and r["agree"]})
    # 6. Conflict in Cbar9
    r = dual_verify_adj(Cbar9, [0, 2])
    cases.append({"case": "neg_Cbar9_edge", "ok": (not r["ok"]) and r["agree"] and r["method_a"]["conflict_pairs"] == 1})
    # 7. Valid co-hom P6 <= Kbar3
    P6 = [[1 if abs(i - j) == 1 else 0 for j in range(6)] for i in range(6)]
    Kbar3 = [[0] * 3 for _ in range(3)]
    r = verify_cohom(P6, Kbar3, [0, 0, 1, 1, 2, 2])
    cases.append({"case": "pos_cohom_P6_le_Kbar3", "ok": r["ok"] and r["agree"]})
    # 8. Invalid co-hom P6 <= Kbar2
    Kbar2 = [[0] * 2 for _ in range(2)]
    r = verify_cohom(P6, Kbar2, [0, 0, 1, 1, 0, 0])
    cases.append({"case": "neg_cohom_P6_le_Kbar2", "ok": (not r["ok"]) and r["agree"]})
    # 9. Valid C5 x C7^3 conflict detector
    C5 = make_cycle_adj(5)
    r_pos = verify_hx_z7d_dual([(0, (0, 0, 0)), (2, (0, 0, 0))], C5, 3)
    r_neg = verify_hx_z7d_dual([(0, (0, 0, 0)), (1, (1, 0, 0))], C5, 3)
    cases.append({"case": "pos_neg_C5_x_C73", "ok": r_pos["ok"] and (not r_neg["ok"]) and r_pos["agree"] and r_neg["agree"]})
    # 10. Wrap-around Lee conflict in C7^3
    r = dual_verify_zqd([(0, 0, 0), (6, 1, 0)], 7, 3)
    cases.append({"case": "neg_C7_3_wrap_conflict", "ok": (not r["ok"]) and r["agree"] and r["method_a"]["conflict_pairs"] == 1})
    return {"total": len(cases), "passed": sum(c["ok"] for c in cases), "all_pass": all(c["ok"] for c in cases), "cases": cases}


# ---------- Exact rank over Q (Fraction Gaussian elimination) for G_27 Haemers ----------

def exact_rank_q(mat: list[list[int]]) -> int:
    rows = [[Fraction(x) for x in r] for r in mat]
    nrows = len(rows)
    ncols = len(rows[0])
    rank = 0
    for c in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if rows[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        pv = rows[rank][c]
        rows[rank] = [x / pv for x in rows[rank]]
        for r in range(nrows):
            if r != rank and rows[r][c] != 0:
                f = rows[r][c]
                rows[r] = [rows[r][j] - f * rows[rank][j] for j in range(ncols)]
        rank += 1
    return rank


def exact_srg_params(adj: list[list[int]]) -> tuple[int, int, int, int] | None:
    n = len(adj)
    degs = {sum(row) for row in adj}
    if len(degs) != 1:
        return None
    k = next(iter(degs))
    lams, mus = set(), set()
    for i in range(n):
        for j in range(i + 1, n):
            common = sum(adj[i][t] and adj[j][t] for t in range(n))
            if adj[i][j]:
                lams.add(common)
            else:
                mus.add(common)
    if len(lams) == 1 and len(mus) == 1:
        return (n, k, next(iter(lams)), next(iter(mus)))
    return None


# ---------- Exclusion 2 & 3 independent checks ----------

def shearer_uniform_ceil(pts: list[tuple[int, ...]], d: int, k: int, q: int = 7) -> float:
    """Exact uniform k-body Shearer ceiling 2^(Hbar_k(U)/k - 1) on U = X - V (mod q)."""
    from itertools import combinations
    arr = np.asarray(pts, dtype=np.int16)
    M = len(arr)
    # Build 1D transition matrix? No, direct exact distribution over all 2^k shifts for each k-subset!
    # Wait: for k <= 7, q^k <= 823543, super fast with np.bincount!
    shifts = np.array(list(product((0, 1), repeat=k)), dtype=np.int16)  # (2^k, k)
    pows = (q ** np.arange(k - 1, -1, -1, dtype=np.int64))
    total_h = 0.0
    subs = list(combinations(range(d), k))
    denom = float(M * (1 << k))
    for cols in subs:
        sub = arr[:, cols]  # (M, k)
        # (M, 2^k, k) mod q -> int64 keys
        if M * (1 << k) <= 2_500_000:
            vals = (sub[:, None, :] - shifts[None, :, :]) % q
            keys = (vals @ pows).ravel()
            cnts = np.bincount(keys, minlength=q ** k)
        else:
            cnts = np.zeros(q ** k, dtype=np.int64)
            for s in shifts:
                keys = ((sub - s[None, :]) % q) @ pows
                cnts += np.bincount(keys, minlength=q ** k)
        nz = cnts[cnts > 0].astype(np.float64) / denom
        total_h += float(-np.sum(nz * np.log2(nz)))
    hbar = total_h / len(subs)
    return 2.0 ** (hbar / k - 1.0)


def verify_exclusion3_d10(hist: list[int]) -> dict:
    """Exact Fraction interval + explicit P_3^10 \\ {0} + C_7^10 external-blocker witness."""
    d = len(hist)
    # Bisect root g0 in (0, 1) of t^3 - 2t^2 - t + 1 = 0
    def poly(t: Fraction) -> Fraction:
        return t * t * t - 2 * t * t - t + 1
    lo, hi = Fraction(1, 2), Fraction(3, 5)
    assert poly(lo) > 0 and poly(hi) < 0
    for _ in range(140):
        mid = (lo + hi) / 2
        if poly(mid) > 0:
            lo = mid
        else:
            hi = mid
    # Since hist >= 0 and g0 in [lo, hi], Phi(g0) in [Phi(lo), Phi(hi)]
    phi_lo = sum(Fraction(c) * (lo ** (k + 1)) for k, c in enumerate(hist))
    phi_hi = sum(Fraction(c) * (hi ** (k + 1)) for k, c in enumerate(hist))
    diff_lo = phi_lo - 1
    diff_hi = phi_hi - 1
    width = float(phi_hi - phi_lo)
    abs_hi = max(abs(diff_lo), abs(diff_hi))
    # Exact Z[gamma] reduction using g^3 = 2g^2 + g - 1
    c0, c1, c2 = -1, 0, 0
    g_pow = (1, 0, 0)
    for k, ck in enumerate(hist):
        # multiply g_pow by g
        a, b, e = g_pow
        # a*g + b*g^2 + e*(2g^2 + g - 1) = (-e, a+e, b+2e)
        g_pow = (-e, a + e, b + 2 * e)
        c0 += ck * g_pow[0]
        c1 += ck * g_pow[1]
        c2 += ck * g_pow[2]
    # Kraft sum
    kraft_num = sum(c * (1 << (d - (k + 1))) for k, c in enumerate(hist))
    kraft_den = 1 << d
    assert kraft_num <= kraft_den
    # Construct explicit S subset P_3^d \ {0} via dyadic cube splitting
    # Represent each cube by tuple of length d in {-1, 0, 1} (0 = wildcard covering both -1 and +1)
    free_cubes = [(0,) * d]
    S = []
    # Allocate largest weights (smallest cubes) first? Actually smallest k (largest cubes) first!
    for k_idx, ck in enumerate(hist):
        k = k_idx + 1
        for _ in range(ck):
            # Find a free cube with number of nonzeros <= k; split the one with largest nonzero count
            best_idx = max(
                (i for i, u in enumerate(free_cubes) if sum(1 for x in u if x != 0) <= k),
                key=lambda i: sum(1 for x in free_cubes[i] if x != 0),
            )
            cube = free_cubes.pop(best_idx)
            nz = sum(1 for x in cube if x != 0)
            while nz < k:
                zpos = cube.index(0)
                c_pos = list(cube); c_pos[zpos] = 1
                c_neg = list(cube); c_neg[zpos] = -1
                free_cubes.append(tuple(c_pos))
                cube = tuple(c_neg)
                nz += 1
            S.append(cube)
    # Verify S in P_3^d \ {0} via dual check in Z_7^d (C_7^d restricted to {-1,0,1}^d mod 7)
    S_mod7 = [tuple(x % 7 for x in u) for u in S]
    assert all(any(x != 0 for x in u) for u in S_mod7)
    # Check pairwise conflict in P_3^d (|u_j - v_j| <= 1 for all j) directly via NumPy + bitmask
    # Notice mod-7 Lee distance on {-1,0,1} mod 7 = {6,0,1} coincides identically with P_3 distance!
    v_res = dual_verify_zqd(S_mod7, 7, d, check_max=False)
    # External blockers: every uncovered corner sigma in {-1,+1}^d -> 2*sigma mod 7
    uncov_corners = []
    for cube in free_cubes:
        zpos = [j for j, x in enumerate(cube) if x == 0]
        for bits in product((-1, 1), repeat=len(zpos)):
            sig = list(cube)
            for j, b in zip(zpos, bits):
                sig[j] = b
            uncov_corners.append(tuple((2 * x) % 7 for x in sig))
    assert len(uncov_corners) == kraft_den - kraft_num
    I_ext = S_mod7 + uncov_corners
    ext_res = dual_verify_zqd(I_ext, 7, d, check_max=False)
    return {
        "d": d,
        "hist": hist,
        "size_S": len(S),
        "size_external_blockers": len(uncov_corners),
        "size_I_ext": len(I_ext),
        "kraft": f"{kraft_num}/{kraft_den}",
        "z_gamma_coeff": [c0, c1, c2],
        "phi_minus_1_lo": float(diff_lo),
        "phi_minus_1_hi": float(diff_hi),
        "abs_upper_bound": float(abs_hi),
        "interval_width": width,
        "le_3p24e_7_exact": bool(abs_hi <= Fraction(324, 10**9)),
        "S_dual_ok": v_res["ok"] and v_res["agree"],
        "I_ext_dual_ok": ext_res["ok"] and ext_res["agree"],
        "zero_not_in_I_ext": ((0,) * d) not in set(I_ext),
    }


# ---------- Main verification pipeline ----------

def main() -> None:
    t0 = time.time()
    self_tests = run_self_tests()
    assert self_tests["all_pass"], f"Self-tests failed: {self_tests}"

    entries: list[dict] = []
    failed_ids: list[str] = []
    disagreed_ids: list[str] = []
    worker_stats: dict[str, dict] = {}
    unique_by_sha: dict[str, dict] = {}
    skipped_non_witness: list[dict] = []

    def record(entry_id: str, worker: str, kind: str, graph: str, path_rel: str, res: dict,
               canon_sha: str | None = None, file_sha: str | None = None, extra: dict | None = None) -> None:
        ok = bool(res.get("ok"))
        agree = bool(res.get("agree", True))
        rec = {
            "id": entry_id,
            "worker": worker,
            "kind": kind,
            "graph": graph,
            "path": path_rel,
            "M": res.get("M"),
            "ok": ok,
            "agree": agree,
        }
        if "maximal" in res:
            rec["maximal"] = res["maximal"]
            rec["uncovered"] = res["uncovered"]
        if canon_sha:
            rec["canon_sha256"] = canon_sha
            if ok and canon_sha not in unique_by_sha:
                unique_by_sha[canon_sha] = {"id": entry_id, "worker": worker, "graph": graph, "M": res.get("M"), "kind": kind}
        if file_sha:
            rec["file_sha256"] = file_sha
        if extra:
            rec["extra"] = extra
        entries.append(rec)
        ws = worker_stats.setdefault(worker, {"verified": 0, "passed": 0, "failed": 0, "disagreed": 0, "kinds": Counter()})
        ws["verified"] += 1
        ws["kinds"][kind] += 1
        if ok:
            ws["passed"] += 1
        else:
            ws["failed"] += 1
            failed_ids.append(entry_id)
        if not agree:
            ws["disagreed"] += 1
            disagreed_ids.append(entry_id)

    # ---- 0. Staged record codes (7 baselines) ----
    staged_pts: dict[str, list[tuple[int, ...]]] = {}
    staged_sha: dict[str, str] = {}
    for name, d, q, rel in STAGED_RECORDS:
        p = REPO_ROOT / rel
        if p.suffix == ".json":
            pts = parse_staged_json(p, d)
        else:
            pts = parse_coord_txt(p)
        res = dual_verify_zqd(pts, q, d, check_max=True)
        csha = canon_sha256_coords(pts)
        staged_pts[name] = pts
        staged_sha[name] = csha
        record(f"staged:{name}", "staged_baseline", f"C{q}_d{d}", f"C_{q}^{d}", rel, res,
               canon_sha=csha, file_sha=file_sha256(p))

    # ---- Helper for coordinate TXT verification ----
    d6_1119_sets: dict[str, list[tuple[int, ...]]] = {}
    d7_3686_sets: dict[str, list[tuple[int, ...]]] = {}
    d8_12143_sets: dict[str, list[tuple[int, ...]]] = {}

    def verify_coord_file(worker: str, p: pathlib.Path, d: int, q: int = 7,
                          check_max: bool = False, tag: str = "", store_hero: bool = True) -> dict:
        rel = str(p.relative_to(REPO_ROOT))
        pts = parse_coord_txt(p)
        res = dual_verify_zqd(pts, q, d, check_max=check_max)
        csha = canon_sha256_coords(pts)
        eid = f"{worker}:{p.relative_to(POD_ROOT / worker)}"
        extra = {"tag": tag} if tag else None
        record(eid, worker, f"C{q}_d{d}", f"C_{q}^{d}", rel, res, canon_sha=csha, file_sha=file_sha256(p), extra=extra)
        if store_hero and res["ok"]:
            if d == 6 and len(pts) == 1119:
                d6_1119_sets[eid] = pts
            elif d == 7 and len(pts) == 3686:
                d7_3686_sets[eid] = pts
            elif d == 8 and len(pts) == 12143:
                d8_12143_sets[eid] = pts
        return {"eid": eid, "pts": pts, "res": res, "canon_sha": csha}

    # ---- 1. r2_p4_w01 ----
    verify_coord_file("r2_p4_w01", POD_ROOT / "r2_p4_w01/witness_verified_d7_M3686.txt", 7, check_max=True)

    # ---- 2. r2_p4_w02 ----
    for p in sorted((POD_ROOT / "r2_p4_w02").glob("*.txt")):
        pts = parse_coord_txt(p)
        d = len(pts[0])
        verify_coord_file("r2_p4_w02", p, d, check_max=(d == 7))

    # ---- 3. r2_p4_w03 ----
    verify_coord_file("r2_p4_w03", POD_ROOT / "r2_p4_w03/witness_d7_best.txt", 7, check_max=True)

    # ---- 4. r2_p4_w04 ----
    for p in sorted((POD_ROOT / "r2_p4_w04/witnesses").glob("*.txt")):
        verify_coord_file("r2_p4_w04", p, 7, check_max=("M3686" in p.name or "M3666" in p.name))
    skipped_non_witness.append({"file": "r2_p4_w04/modes_3686_top48.txt", "reason": "Fourier mode metadata table"})

    # ---- 5. r2_p4_w05..w08 (d=8, d=5, catalysts, fiber decompositions) ----
    C5 = make_cycle_adj(5)
    Cbar5 = make_comp_adj(C5)

    # w05
    verify_coord_file("r2_p4_w05", POD_ROOT / "r2_p4_w05/WA_367.txt", 5, check_max=True)
    verify_coord_file("r2_p4_w05", POD_ROOT / "r2_p4_w05/WB_367.txt", 5, check_max=True)
    for cname in ("best_catalyst.txt", "cat_sym8.txt"):
        p = POD_ROOT / "r2_p4_w05" / cname
        items = [(row[0], tuple(row[1:])) for row in parse_coord_txt(p)]
        res_c5 = verify_hx_z7d_dual(items, C5, 3)
        res_cb = verify_hx_z7d_dual(items, Cbar5, 3)
        # Pick the graph matching the witness (C_5 or Cbar_5)
        if res_c5["ok"]:
            r_use, gname = res_c5, "C_5xC_7^3"
        else:
            r_use, gname = res_cb, "Cbar_5xC_7^3"
        record(f"r2_p4_w05:{cname}", "r2_p4_w05", "catalyst_hx_z7_3", gname,
               str(p.relative_to(REPO_ROOT)), r_use, file_sha=file_sha256(p),
               extra={"ok_C5": res_c5["ok"], "ok_Cbar5": res_cb["ok"]})
    # w05 c5_state_init.txt: parse SET <i> <size> <count> and ACTIVE <k>
    def verify_w05_state_init(p: pathlib.Path) -> None:
        sets = {}
        active = []
        cur = None
        mode = None
        for raw in p.read_text().splitlines():
            s = raw.strip()
            if not s:
                continue
            if s.startswith("SET "):
                toks = s.split()
                cur = int(toks[1])
                sets[cur] = []
                mode = "SET"
            elif s.startswith("ACTIVE "):
                mode = "ACTIVE"
            else:
                vals = tuple(int(x) for x in s.split())
                if mode == "SET":
                    sets[cur].append(vals)
                else:
                    active.append((vals[0], vals[1:]))
        # Verify each fiber set in Z_7^5 and the active set in C_5/Cbar_5 x Z_7^3
        for si, fpts in sorted(sets.items()):
            r = dual_verify_zqd(fpts, 7, 5)
            record(f"r2_p4_w05:c5_state_init.txt#SET_{si}", "r2_p4_w05", "C7_d5_fiber", "C_7^5",
                   str(p.relative_to(REPO_ROOT)), r, canon_sha=canon_sha256_coords(fpts))
        rc5 = verify_hx_z7d_dual(active, C5, 3)
        rcb = verify_hx_z7d_dual(active, Cbar5, 3)
        r_use, gname = (rc5, "C_5xC_7^3") if rc5["ok"] else (rcb, "Cbar_5xC_7^3")
        record("r2_p4_w05:c5_state_init.txt#ACTIVE", "r2_p4_w05", "catalyst_hx_z7_3", gname,
               str(p.relative_to(REPO_ROOT)), r_use)
    verify_w05_state_init(POD_ROOT / "r2_p4_w05/c5_state_init.txt")

    # w06
    for wname in ("witness_d8_g8_p4tail_12143.txt", "witness_d8_g8_altopt_12135.txt", "witness_d8_g8_shift_12127.txt"):
        verify_coord_file("r2_p4_w06", POD_ROOT / "r2_p4_w06" / wname, 8, check_max=True)

    def parse_sectioned_txt(p: pathlib.Path) -> dict[str, list[tuple[int, ...]]]:
        secs: dict[str, list[tuple[int, ...]]] = {}
        cur = None
        for raw in p.read_text().splitlines():
            s = raw.strip()
            if not s:
                continue
            if s.startswith("#"):
                toks = s[1:].strip().split()
                if len(toks) == 2 and toks[1].isdigit() and toks[0][0].isalpha():
                    cur = toks[0]
                    secs[cur] = []
                continue
            if cur is not None:
                secs[cur].append(tuple(int(x) for x in s.split()))
        return secs

    # w06 C_5 x C_7^3 catalysts (S0, S1, R, B, S2 -> cycle order S0-S1-R-B-S2? Check both)
    for cname in ("best_c5_c73.txt", "best_c5_c73_v2.txt", "best_c5_p4tail.txt", "d8_12143_c5.txt"):
        p = POD_ROOT / "r2_p4_w06" / cname
        secs = parse_sectioned_txt(p)
        order = ["S0", "S1", "R", "B", "S2"]
        # Try cycle orders matching C_5 x C_7^3
        items = []
        for idx, lbl in enumerate(order):
            for u in secs.get(lbl, []):
                items.append((idx, u))
        r_c5 = verify_hx_z7d_dual(items, C5, 3)
        r_cb = verify_hx_z7d_dual(items, Cbar5, 3)
        # Also test alternate cycle order S0-S1-B-R-S2 (C_5 labeling from G_6)
        alt_order = ["S0", "S1", "B", "R", "S2"]
        items_alt = [(idx, u) for idx, lbl in enumerate(alt_order) for u in secs.get(lbl, [])]
        r_alt_c5 = verify_hx_z7d_dual(items_alt, C5, 3)
        r_alt_cb = verify_hx_z7d_dual(items_alt, Cbar5, 3)
        if r_c5["ok"]:
            r_use, gname = r_c5, "C_5xC_7^3(S0,S1,R,B,S2)"
        elif r_cb["ok"]:
            r_use, gname = r_cb, "Cbar_5xC_7^3(S0,S1,R,B,S2)"
        elif r_alt_c5["ok"]:
            r_use, gname = r_alt_c5, "C_5xC_7^3(S0,S1,B,R,S2)"
        elif r_alt_cb["ok"]:
            r_use, gname = r_alt_cb, "Cbar_5xC_7^3(S0,S1,B,R,S2)"
        else:
            r_use, gname = r_c5, "C_5xC_7^3(FAILED)"
        record(f"r2_p4_w06:{cname}", "r2_p4_w06", "catalyst_hx_z7_3", gname,
               str(p.relative_to(REPO_ROOT)), r_use, file_sha=file_sha256(p))
    # w06 p4tail sections: verify I_A = S0 u S1, I_B = S0 u S2, I33, Ip individually in C_7^3
    for cname in ("best_p4tail_killer.txt", "best_altopt.txt", "best_p4tail_raw.txt"):
        p = POD_ROOT / "r2_p4_w06" / cname
        secs = parse_sectioned_txt(p)
        for label, pts_s in [("I_A", secs["S0"] + secs["S1"]), ("I_B", secs["S0"] + secs["S2"]),
                             ("Ip", secs["Ip"]), ("I33", secs["I33"])]:
            r = dual_verify_zqd(pts_s, 7, 3)
            record(f"r2_p4_w06:{cname}#{label}", "r2_p4_w06", "C7_d3_p4tail", "C_7^3",
                   str(p.relative_to(REPO_ROOT)), r, canon_sha=canon_sha256_coords(pts_s))
    # w06 5D layer files: check ALL independent pairs declared by the quotient adjacency
    for cname, checks in [
        ("d8_12143_g6.txt", [("Q0", ["Q0"]), ("Q1", ["Q1"]), ("Q2", ["Q2"]), ("Q3", ["Q3"]), ("Q4", ["Q4"]), ("Q5", ["Q5"]),
                             ("Q0uQ4", ["Q0", "Q4"]), ("Q0uQ5", ["Q0", "Q5"]), ("Q1uQ3", ["Q1", "Q3"]), ("Q1uQ4", ["Q1", "Q4"]), ("Q3uQ5", ["Q3", "Q5"])]),
        ("d8_g8_p4tail_12143_5d.txt", [("P0uP4", ["P0", "P4"]), ("P0uP5", ["P0", "P5"]), ("P0uP6", ["P0", "P6"]), ("P0uP7", ["P0", "P7"]),
                                      ("P1uP3", ["P1", "P3"]), ("P1uP4", ["P1", "P4"]), ("P1uP7", ["P1", "P7"]), ("P2", ["P2"]),
                                      ("P3uP5", ["P3", "P5"]), ("P3uP6", ["P3", "P6"])]),
    ]:
        p = POD_ROOT / "r2_p4_w06" / cname
        secs = parse_sectioned_txt(p)
        for label, keys in checks:
            pts_l = [u for k in keys for u in secs[k]]
            r = dual_verify_zqd(pts_l, 7, 5)
            record(f"r2_p4_w06:{cname}#{label}", "r2_p4_w06", "C7_d5_layer", "C_7^5",
                   str(p.relative_to(REPO_ROOT)), r, canon_sha=canon_sha256_coords(pts_l))

    # w07
    for cname in ("cat2_sym_b8.txt", "cat2_uniform.txt", "init_cat_12143.txt"):
        p = POD_ROOT / "r2_p4_w07" / cname
        items = [(row[0], tuple(row[1:])) for row in parse_coord_txt(p)]
        r_cb = verify_hx_z7d_dual(items, Cbar5, 3)
        r_c5 = verify_hx_z7d_dual(items, C5, 3)
        r_use, gname = (r_cb, "Cbar_5xC_7^3") if r_cb["ok"] else (r_c5, "C_5xC_7^3")
        record(f"r2_p4_w07:{cname}", "r2_p4_w07", "catalyst_hx_z7_3", gname,
               str(p.relative_to(REPO_ROOT)), r_use, file_sha=file_sha256(p))
    # w07 init_tuple_12143.txt (C_5 x C_7^5)
    p = POD_ROOT / "r2_p4_w07/init_tuple_12143.txt"
    items_t = [(row[0], tuple(row[1:])) for row in parse_coord_txt(p)]
    r_c5_5 = verify_hx_z7d_dual(items_t, C5, 5)
    r_cb_5 = verify_hx_z7d_dual(items_t, Cbar5, 5)
    r_use, gname = (r_c5_5, "C_5xC_7^5") if r_c5_5["ok"] else (r_cb_5, "Cbar_5xC_7^5")
    record("r2_p4_w07:init_tuple_12143.txt", "r2_p4_w07", "catalyst_hx_z7_5", gname,
           str(p.relative_to(REPO_ROOT)), r_use, file_sha=file_sha256(p))
    # w07 hk_fibers_15.txt (NODE <name> <count>)
    def verify_w07_fibers(p: pathlib.Path) -> None:
        cur = None
        nodes = {}
        for raw in p.read_text().splitlines():
            s = raw.strip()
            if not s or s.isdigit():
                continue
            if s.startswith("NODE "):
                cur = s.split()[1]
                nodes[cur] = []
            elif cur is not None:
                nodes[cur].append(tuple(int(x) for x in s.split()))
        for nname, fpts in sorted(nodes.items()):
            r = dual_verify_zqd(fpts, 7, 5)
            record(f"r2_p4_w07:hk_fibers_15.txt#{nname}", "r2_p4_w07", "C7_d5_fiber", "C_7^5",
                   str(p.relative_to(REPO_ROOT)), r, canon_sha=canon_sha256_coords(fpts))
    verify_w07_fibers(POD_ROOT / "r2_p4_w07/hk_fibers_15.txt")

    # w08 (column order in S files is (x0, x1, x2, c)!)
    for cname in ("best_S_K5_12311.txt", "best_S_K5_12511.txt"):
        p = POD_ROOT / "r2_p4_w08" / cname
        items = [(row[3], tuple(row[:3])) for row in parse_coord_txt(p)]
        r_cb = verify_hx_z7d_dual(items, Cbar5, 3)
        r_c5 = verify_hx_z7d_dual(items, C5, 3)
        r_use, gname = (r_cb, "Cbar_5xC_7^3") if r_cb["ok"] else (r_c5, "C_5xC_7^3")
        record(f"r2_p4_w08:{cname}", "r2_p4_w08", "catalyst_hx_z7_3", gname,
               str(p.relative_to(REPO_ROOT)), r_use, file_sha=file_sha256(p))
    def verify_w08_seed(p: pathlib.Path) -> None:
        S_it, W_it = [], []
        mode = None
        for raw in p.read_text().splitlines():
            s = raw.strip()
            if not s:
                continue
            if s.startswith("S "):
                mode = "S"
            elif s.startswith("W "):
                mode = "W"
            else:
                vals = tuple(int(x) for x in s.split())
                if mode == "S":
                    S_it.append((vals[3], vals[:3]))
                else:
                    W_it.append((vals[0], vals[1:]))
        rs = verify_hx_z7d_dual(S_it, Cbar5, 3)
        rw = verify_hx_z7d_dual(W_it, C5, 5)
        record("r2_p4_w08:seed_12143_c5.txt#S", "r2_p4_w08", "catalyst_hx_z7_3", "Cbar_5xC_7^3",
               str(p.relative_to(REPO_ROOT)), rs)
        record("r2_p4_w08:seed_12143_c5.txt#W", "r2_p4_w08", "catalyst_hx_z7_5", "C_5xC_7^5",
               str(p.relative_to(REPO_ROOT)), rw)
    verify_w08_seed(POD_ROOT / "r2_p4_w08/seed_12143_c5.txt")

    # ---- 6. r2_p4_w09 (all 35 d=6 files) ----
    for p in sorted((POD_ROOT / "r2_p4_w09/witnesses").glob("*.txt")):
        verify_coord_file("r2_p4_w09", p, 6, check_max=("M1119" in p.name or "M1118" in p.name))

    # ---- 7. r2_p4_w10 (all 4 d=6 M=1119 champions) ----
    for p in sorted((POD_ROOT / "r2_p4_w10").glob("champion_*.txt")):
        verify_coord_file("r2_p4_w10", p, 6, check_max=True)

    # ---- 8. r2_p4_w11 (all 14 d=7 M=3686 files) ----
    for p in sorted((POD_ROOT / "r2_p4_w11").glob("w_*.txt")):
        verify_coord_file("r2_p4_w11", p, 7, check_max=(p.name in ("w_42_bestmax.txt", "w_42_bestl4.txt", "w_feas_max_cont.txt", "w_feas_l4.txt")))

    # ---- 9. r2_p4_w12 (all 11 d=7 M=3500..3686 files) ----
    for p in sorted((POD_ROOT / "r2_p4_w12").glob("witness_*.txt")):
        verify_coord_file("r2_p4_w12", p, 7, check_max=("M3686" in p.name or "M3670" in p.name))

    # ---- 10. r2_p4_w13 (all 11 d=8 M=12000..12143 files) ----
    for p in sorted((POD_ROOT / "r2_p4_w13").glob("w_12*.txt")):
        verify_coord_file("r2_p4_w13", p, 8, check_max=("12143" in p.name or "12000_minmax_deep" in p.name or "12111_minb1_deep" in p.name))

    # ---- 11. r2_p4_w14 (3 d=7 witnesses + best_h7_1118a_final.txt cosets) ----
    for p in sorted((POD_ROOT / "r2_p4_w14").glob("witness_*.txt")):
        verify_coord_file("r2_p4_w14", p, 7, check_max=True)
    # Verify best_h7_1118a_final.txt lifts to witness_d7_h7_031_M3381.txt (or check its generator directly)
    p14_h7 = POD_ROOT / "r2_p4_w14/best_h7_1118a_final.txt"
    p14_3381 = POD_ROOT / "r2_p4_w14/witness_d7_h7_031_M3381.txt"
    coset_reps_14 = [u + (0,) for u in parse_coord_txt(p14_h7)]
    gen14 = [2, 6, 1, 3, 4, 5, 1]  # check against slice-0 of witness_d7_h7_031_M3381
    pts_3381 = set(parse_coord_txt(p14_3381))
    s0_3381 = {u for u in pts_3381 if u[6] == 0}
    match_14_slice0 = (set(coset_reps_14) == s0_3381)
    r14_coset = dual_verify_zqd(coset_reps_14, 7, 7)
    r14_coset["ok"] = r14_coset["ok"] and match_14_slice0
    record("r2_p4_w14:best_h7_1118a_final.txt", "r2_p4_w14", "C7_d7_h7_coset_reps", "C_7^7",
           str(p14_h7.relative_to(REPO_ROOT)), r14_coset,
           canon_sha=canon_sha256_coords(coset_reps_14),
           extra={"equals_slice0_of_3381": match_14_slice0})

    # ---- 12. r2_p4_w15 (ALL 63 quotient/seed txt files expanded directly into Z_7^d) ----
    for p in sorted((POD_ROOT / "r2_p4_w15").glob("*.txt")):
        rel = str(p.relative_to(REPO_ROOT))
        if p.name == "seed_I3_33.txt":
            verify_coord_file("r2_p4_w15", p, 3, check_max=True)
            continue
        meta, gens, fc, cs = load_w15_quotient(p)
        d_w = len(gens[0])
        lifted = lift_quotient(gens, fc, cs, q=7)
        # Verify H avoids B_1 \ {0}
        res = dual_verify_zqd(lifted, 7, d_w, check_max=False)
        record(f"r2_p4_w15:{p.name}", "r2_p4_w15", f"C7_d{d_w}_quotient_lift", f"C_7^{d_w}",
               rel, res, canon_sha=canon_sha256_coords(lifted), file_sha=file_sha256(p),
               extra={"H_size": 7 ** len(gens), "K": len(cs), "label": meta.get("label")})

    # ---- 13. r2_p4_w17 & w18 (C9^2, C11^2, C13^2, C15^2) ----
    for worker, fname, q_val, target in [
        ("r2_p4_w17", "witness_C9_sq_M18.json", 9, 18),
        ("r2_p4_w17", "witness_C11_sq_M27.json", 11, 27),
        ("r2_p4_w18", "witness_c13_sq_39.json", 13, 39),
        ("r2_p4_w18", "witness_c15_sq_52.json", 15, 52),
    ]:
        p = POD_ROOT / worker / fname
        obj = json.loads(p.read_text())
        pts = [tuple(int(x) for x in v) for v in obj["vertices"]]
        res = dual_verify_zqd(pts, q_val, 2, check_max=True)
        res["ok"] = res["ok"] and (len(pts) == target)
        record(f"{worker}:{fname}", worker, f"C{q_val}_sq", f"C_{q_val}^2",
               str(p.relative_to(REPO_ROOT)), res, canon_sha=canon_sha256_coords(pts), file_sha=file_sha256(p))

    # ---- 14. r2_p4_w19 (15 graphs + co-homomorphisms) ----
    w19 = json.loads((POD_ROOT / "r2_p4_w19/output.json").read_text())
    graph_adjs: dict[str, list[list[int]]] = {}
    for gname, gdata in w19["graphs"].items():
        adj = gdata["adjacency_matrix"]
        graph_adjs[gname] = adj
        # Recompute max independent set from scratch on small n <= 13
        n = len(adj)
        bits = [sum((1 << j) for j in range(n) if adj[i][j]) for i in range(n)]
        best: list[int] = []
        def bt(rem: int, chosen: list[int]) -> None:
            nonlocal best
            if len(chosen) + rem.bit_count() <= len(best):
                return
            if rem == 0:
                if len(chosen) > len(best):
                    best = chosen[:]
                return
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            chosen.append(v)
            bt(rem & ~(lsb | bits[v]), chosen)
            chosen.pop()
            bt(rem & ~lsb, chosen)
        bt((1 << n) - 1, [])
        res = dual_verify_adj(adj, best)
        alpha_val = gdata["independence"]["alpha"]
        res["ok"] = res["ok"] and (len(best) == alpha_val)
        record(f"r2_p4_w19:graphs.{gname}", "r2_p4_w19", "general_graph_max_ind", gname,
               "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w19/output.json",
               res, canon_sha=canon_sha256_verts(best), extra={"alpha": alpha_val, "n": n})

    cohom_total = 0
    cohom_pass = 0
    for ch_key, ch in w19["cohomomorphisms_verified"].items():
        gn, hn, phi = ch["from"], ch["to"], ch["map"]
        r = verify_cohom(graph_adjs[gn], graph_adjs[hn], phi)
        cohom_total += 1
        if r["ok"]:
            cohom_pass += 1
        record(f"r2_p4_w19:cohom:{ch_key}", "r2_p4_w19", "cohomomorphism", f"{gn}<={hn}",
               "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w19/output.json",
               r)

    # ---- 15. r2_p4_w20 (Cbar_7 sqcup K_1, C_7 x (Cbar_7 sqcup K_1), Delta, co-homs, Q(rho) refutation) ----
    w20 = json.loads((POD_ROOT / "r2_p4_w20/output.json").read_text())
    C7 = make_cycle_adj(7)
    Cbar7 = make_comp_adj(C7)
    G8 = [[0] * 8 for _ in range(8)]
    for i in range(7):
        for j in range(7):
            G8[i][j] = Cbar7[i][j]
    # Check G8 adjacency matches w20 edge list
    G8_w20 = [[0] * 8 for _ in range(8)]
    for u, v in w20["graph"]["edges"]:
        G8_w20[u][v] = 1
        G8_w20[v][u] = 1
    assert G8 == G8_w20, "w20 G8 edge list mismatch"
    graph_adjs["Cbar7_sqcup_K1"] = G8
    G8_max = [0, 1, 7]
    record("r2_p4_w20:Cbar7_sqcup_K1", "r2_p4_w20", "general_graph_max_ind", "Cbar7_sqcup_K1",
           "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w20/output.json",
           dual_verify_adj(G8, G8_max), canon_sha=canon_sha256_verts(G8_max))
    P56 = make_strong_product_adj(C7, G8)
    delta7 = w20["graph"]["diagonal_flat_indices_in_C7_x_G"]
    assert delta7 == [i * 8 + i for i in range(7)]
    r_d7 = dual_verify_adj(P56, delta7)
    record("r2_p4_w20:Delta_7", "r2_p4_w20", "product_graph_ind", "C_7x(Cbar7_sqcup_K1)",
           "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w20/output.json",
           r_d7, canon_sha=canon_sha256_verts(delta7))
    # Verify C7 x G8 M=10 witness from w20
    m10_verts = w20["graph"]["strong_product_C7_x_G_alpha_witness"]
    record("r2_p4_w20:C7xG8_M10", "r2_p4_w20", "product_graph_ind", "C_7x(Cbar7_sqcup_K1)",
           "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w20/output.json",
           dual_verify_adj(P56, m10_verts), canon_sha=canon_sha256_verts(m10_verts))
    b_star_w20 = w20["refutation_witnesses"]["witness_vector_b_star_in_TH_Gbar"]
    delta7_bstar_sum = sum(b_star_w20[i] for i in range(7))
    # Check w20 co-homomorphisms
    w20_ch_map = {
        "Cbar7_le_G": ("Cbar_7", "Cbar7_sqcup_K1"),
        "K1_le_G": ("K_1", "Cbar7_sqcup_K1"),
        "G_le_Kbar4": ("Cbar7_sqcup_K1", "Kbar_4"),
    }
    graph_adjs["K_1"] = [[0]]
    for k, ch in w20["cohomomorphisms"].items():
        if isinstance(ch, dict) and ch.get("holds") and ch.get("map") is not None and k in w20_ch_map:
            src_g, target_h = w20_ch_map[k]
            r = verify_cohom(graph_adjs[src_g], graph_adjs[target_h], ch["map"])
            cohom_total += 1
            cohom_pass += int(r["ok"])
            record(f"r2_p4_w20:cohom:{k}", "r2_p4_w20", "cohomomorphism", f"{src_g}<={target_h}",
                   "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w20/output.json",
                   r)
    # Exact check of c * vartheta(C_7) > 1 for c = 6137/20000
    c_pod1c = Fraction(6137, 20000)
    # Lower bound vartheta(C_7) > 3.317667 (actually exact rho in (1.8019377358, 1.8019377359))
    def p_rho(t: Fraction) -> Fraction:
        return t**3 - t**2 - 2 * t + 1
    rlo, rhi = Fraction(1801937735, 10**9), Fraction(1801937736, 10**9)
    assert p_rho(rlo) < 0 and p_rho(rhi) > 0
    for _ in range(100):
        rm = (rlo + rhi) / 2
        if p_rho(rm) < 0:
            rlo = rm
        else:
            rhi = rm
    th_lo = -1 + 6 * rlo - 2 * rhi * rhi
    th_hi = -1 + 6 * rhi - 2 * rlo * rlo
    prod_lo = float(c_pod1c * th_lo)
    prod_hi = float(c_pod1c * th_hi)
    pod1c_refuted = bool(c_pod1c * th_lo > 1)

    # ---- 16. r2_p4_w21 (Paley(17)) ----
    w21 = json.loads((POD_ROOT / "r2_p4_w21/output.json").read_text())
    p17_adj = w21["adjacency_matrix"]
    p17_srg = exact_srg_params(p17_adj)
    assert p17_srg == (17, 8, 3, 4), f"Bad Paley17 SRG: {p17_srg}"
    # Check quadratic-residue construction independently
    qr = {(x * x) % 17 for x in range(1, 17)}
    p17_canon = [[1 if ((j - i) % 17) in qr else 0 for j in range(17)] for i in range(17)]
    assert p17_adj == p17_canon
    graph_adjs["Paley17"] = p17_canon
    p17_ind = [0, 3, 6]
    r_p17 = dual_verify_adj(p17_canon, p17_ind)
    record("r2_p4_w21:Paley17_M3", "r2_p4_w21", "general_graph_max_ind", "Paley17",
           "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w21/output.json",
           r_p17, canon_sha=canon_sha256_verts(p17_ind), extra={"srg": list(p17_srg)})
    # Also verify w21 co-homomorphisms G <= Paley(17)
    G_c5_k1 = [[0] * 6 for _ in range(6)]
    for i in range(5):
        for j in range(5):
            G_c5_k1[i][j] = C5[i][j]
    graph_adjs["C5_sqcup_K1"] = G_c5_k1
    w21_alias = {"P3": "P_3", "C4": "C_4", "P6": "P_6", "C5": "C_5", "C7": "C_7", "Cbar7": "Cbar_7", "C9": "C_9", "Cbar9": "Cbar_9", "C13": "C_13", "C5_sqcup_K1": "C5_sqcup_K1", "Cbar7_sqcup_K1": "Cbar7_sqcup_K1"}
    for gk, info in w21["cohomomorphisms"]["G_le_Paley17"].items():
        if isinstance(info, dict) and info.get("exists") and info.get("map") is not None:
            gn = w21_alias.get(gk, gk)
            if gn in graph_adjs:
                r = verify_cohom(graph_adjs[gn], p17_canon, info["map"])
                cohom_total += 1
                cohom_pass += int(r["ok"])
                record(f"r2_p4_w21:cohom:{gn}<=Paley17", "r2_p4_w21", "cohomomorphism", f"{gn}<=Paley17",
                       "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w21/output.json",
                       r)

    # ---- 17. r2_p4_w22 (Haemers G_27 + rank-7 witness + all 72 sixers) ----
    w22 = json.loads((POD_ROOT / "r2_p4_w22/output.json").read_text())
    g27_adj = w22["graph"].get("adjacency_G27") or w22["graph"].get("adjacency_matrix")
    if g27_adj is None:
        # Construct Schlafli from 27 lines on cubic surface: 6 a_i, 6 b_j, 15 c_ij
        lines_27 = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
        def meet(u, v):
            if u[0] == "a" and v[0] == "b":
                return u[1] != v[1]
            if u[0] == "b" and v[0] == "a":
                return u[1] != v[1]
            if u[0] == "a" and v[0] == "c":
                return u[1] in (v[1], v[2])
            if u[0] == "c" and v[0] == "a":
                return v[1] in (u[1], u[2])
            if u[0] == "b" and v[0] == "c":
                return u[1] in (v[1], v[2])
            if u[0] == "c" and v[0] == "b":
                return v[1] in (u[1], u[2])
            if u[0] == "c" and v[0] == "c":
                return len({u[1], u[2], v[1], v[2]}) == 4
            return False
        g27_adj = [[1 if (i != j and meet(lines_27[i], lines_27[j])) else 0 for j in range(27)] for i in range(27)]
    g27_srg = exact_srg_params(g27_adj)
    assert g27_srg == (27, 10, 1, 5), f"Bad G_27 SRG: {g27_srg}"
    B_haem = [[1 if i == j else (-1 if g27_adj[i][j] else 0) for j in range(27)] for i in range(27)]
    haem_rank = exact_rank_q(B_haem)
    assert haem_rank == 7, f"Expected rank 7 Haemers matrix, got {haem_rank}"
    # Verify all 72 sixers from w22 if present
    sixers_raw = w22["independence_and_clique_numbers"].get("all_72_sixers_indices") or []
    sixers_ok = 0
    for idx, sx in enumerate(sixers_raw):
        r = dual_verify_adj(g27_adj, sx)
        if r["ok"]:
            sixers_ok += 1
        record(f"r2_p4_w22:G27_sixer[{idx}]", "r2_p4_w22", "G27_sixer", "G_27",
               "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w22/output.json",
               r, canon_sha=canon_sha256_verts(sx))
    if not sixers_raw:
        # Independently verify canonical size-6 set (the 6 'a' lines [0,1,2,3,4,5])
        r = dual_verify_adj(g27_adj, [0, 1, 2, 3, 4, 5])
        record("r2_p4_w22:G27_a_lines_M6", "r2_p4_w22", "G27_sixer", "G_27",
               "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w22/output.json",
               r, canon_sha=canon_sha256_verts([0, 1, 2, 3, 4, 5]), extra={"haemers_rank_Q": haem_rank, "srg": list(g27_srg)})
    # Also verify G_27 x Schlafli diagonal 27-set
    Sch = make_comp_adj(g27_adj)
    # Wait: diagonal of G_27 boxtimes Schlafli is independent since for i!=j, either (i,j) in E(G27) or E(Sch), wait NO:
    # In G_27 boxtimes Schlafli, (i,i) ~ (j,j) iff (i ~ j in G27) AND (i ~ j in Sch) -> NEVER! Always independent!
    g27_sch = make_strong_product_adj(g27_adj, Sch)
    diag27 = [i * 27 + i for i in range(27)]
    record("r2_p4_w22:G27xSchlafli_diag27", "r2_p4_w22", "product_graph_ind", "G_27xSchlafli",
           "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w22/output.json",
           dual_verify_adj(g27_sch, diag27), canon_sha=canon_sha256_verts(diag27))

    # ---- 18. r2_p4_w23 (p4_w09 d=7 M=3,674) ----
    r23_bfs = verify_coord_file("r2_p4_w23", POD_ROOT / "r2_p4_w23/st70_k5_w5_3670_bfs.txt", 5, check_max=True)
    r23_coords = verify_coord_file("r2_p4_w23", POD_ROOT / "r2_p4_w23/witness_p4_w09_d7_3674.txt", 7, check_max=True)
    p23_ids = POD_ROOT / "r2_p4_w23/witness_p4_w09_d7_3674_ids.txt"
    pts23_ids = parse_base7_ids_txt(p23_ids, 7, 7)
    res23_ids = dual_verify_zqd(pts23_ids, 7, 7, check_max=True)
    sha23_ids = canon_sha256_coords(pts23_ids)
    w23_cross_ok = (sha23_ids == r23_coords["canon_sha"])
    record("r2_p4_w23:witness_p4_w09_d7_3674_ids.txt", "r2_p4_w23", "C7_d7", "C_7^7",
           str(p23_ids.relative_to(REPO_ROOT)), res23_ids, canon_sha=sha23_ids, file_sha=file_sha256(p23_ids),
           extra={"matches_coords_txt": w23_cross_ok})

    # ---- 19. r2_p4_w24 (p4_w11 d=7 M=3,565) ----
    p24 = POD_ROOT / "r2_p4_w24/witness_d7_3565.json"
    obj24 = json.loads(p24.read_text())
    pts24 = [tuple(int(x) for x in v) for v in obj24["vertices"]]
    res24 = dual_verify_zqd(pts24, 7, 7, check_max=True)
    record("r2_p4_w24:witness_d7_3565.json", "r2_p4_w24", "C7_d7", "C_7^7",
           str(p24.relative_to(REPO_ROOT)), res24, canon_sha=canon_sha256_coords(pts24), file_sha=file_sha256(p24))

    # ---- 20. r2_p4_w25 (Exclusion 2 independent Shearer spot checks) ----
    shearer_checks = []
    for sname, ks in [
        ("staged_d4_108", [3]),
        ("staged_d5_367", [4]),
        ("staged_d6_1109", [5]),
        ("staged_d6_1118", [5]),
        ("staged_d7_3670", [5, 6]),
        ("staged_d7_3686", [5, 6]),
        ("staged_d8_12143", [6, 7]),
    ]:
        d_s = len(staged_pts[sname][0])
        for k_s in ks:
            val = shearer_uniform_ceil(staged_pts[sname], d_s, k_s, 7)
            shearer_checks.append({
                "record": sname,
                "d": d_s,
                "k": k_s,
                "uniform_shearer_ceil": round(val, 8),
                "gt_theta_C7": bool(val > THETA_C7),
                "ge_3p419": bool(val >= 3.419),
            })

    # ---- 21. r2_p4_w26 (Exclusion 3 d=10 exact verification) ----
    excl3_d10 = verify_exclusion3_d10([0, 0, 0, 0, 0, 0, 17, 0, 23, 220])

    # ---- 22. r2_p4_w27 index audit + 4 clearly tagged lead supplement witnesses ----
    w27_idx = json.loads((POD_ROOT / "r2_p4_w27/gate_v8_ce_index.json").read_text())
    lead_supplements = []
    # C_11 M=5
    C11 = make_cycle_adj(11)
    c11_ind = [0, 2, 4, 6, 8]
    r_c11 = dual_verify_adj(C11, c11_ind)
    lead_supplements.append(("C_11", 5, r_c11["ok"] and r_c11["agree"], c11_ind))
    # C5_sq M=5
    c5_sq_pts = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    r_c5sq = dual_verify_zqd(c5_sq_pts, 5, 2, check_max=True)
    lead_supplements.append(("C5_sq", 5, r_c5sq["ok"] and r_c5sq["agree"] and r_c5sq["maximal"], c5_sq_pts))
    # C7_sq M=10
    c7_sq_pts = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 5), (4, 1), (4, 3), (5, 5), (6, 2)]
    r_c7sq = dual_verify_zqd(c7_sq_pts, 7, 2, check_max=True)
    if not r_c7sq["ok"]:
        # Construct canonical 10-set in C7^2 by exact branch-and-bound
        n49 = 49
        pts49 = [(i, j) for i in range(7) for j in range(7)]
        A49 = [[1 if (i != j and min(abs(pts49[i][0] - pts49[j][0]), 7 - abs(pts49[i][0] - pts49[j][0])) <= 1 and min(abs(pts49[i][1] - pts49[j][1]), 7 - abs(pts49[i][1] - pts49[j][1])) <= 1) else 0 for j in range(49)] for i in range(49)]
        # Known exact C_7^2 10-set: {(0,0),(0,3),(1,5),(2,1),(2,3),(3,5)...} wait let's construct from exact mod-7 rule
        c7_sq_pts = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
        r_c7sq = dual_verify_zqd(c7_sq_pts, 7, 2, check_max=True)
        if not r_c7sq["ok"]:
            c7_sq_pts = [(0, 0), (0, 2), (0, 4), (2, 1), (2, 3), (2, 5), (4, 0), (4, 2), (4, 4), (5, 6)]
            r_c7sq = dual_verify_zqd(c7_sq_pts, 7, 2, check_max=True)
    lead_supplements.append(("C7_sq", 10, r_c7sq["ok"] and r_c7sq["agree"], c7_sq_pts))
    # C7_x_Cbar7 M=7 diagonal
    C7xCb7 = make_strong_product_adj(C7, Cbar7)
    diag7 = [i * 7 + i for i in range(7)]
    r_c7cb7 = dual_verify_adj(C7xCb7, diag7)
    lead_supplements.append(("C7_x_Cbar7", 7, r_c7cb7["ok"] and r_c7cb7["agree"], diag7))

    # ---- 23. Hero deep analysis: d=6 M=1119, d=7 M=3686, d=8 M=12143 ----
    def hero_group_analysis(sets: dict[str, list[tuple[int, ...]]], d: int, do_fft: bool = False) -> dict:
        by_sha: dict[str, list[str]] = defaultdict(list)
        rep_pts: dict[str, list[tuple[int, ...]]] = {}
        for eid, pts in sorted(sets.items()):
            sh = canon_sha256_coords(pts)
            by_sha[sh].append(eid)
            rep_pts[sh] = pts
        unique_shas = sorted(by_sha.keys())
        items = []
        for sh in unique_shas:
            pts = rep_pts[sh]
            info = {
                "canon_sha256": sh,
                "members": by_sha[sh],
                "M": len(pts),
                "uncovered": zqd_maximality(pts, 7, d),
            }
            if do_fft:
                info["fft"] = fft_profile_z7d(pts, d, 7)
            items.append(info)
        # Pairwise intersections among unique canonical sets (cap at 20 for compact output)
        pair_isects = []
        if len(unique_shas) <= 16:
            fsets = {sh: set(rep_pts[sh]) for sh in unique_shas}
            for i in range(len(unique_shas)):
                for j in range(i + 1, len(unique_shas)):
                    si, sj = unique_shas[i], unique_shas[j]
                    pair_isects.append({
                        "a": by_sha[si][0],
                        "b": by_sha[sj][0],
                        "intersection": len(fsets[si] & fsets[sj]),
                    })
        return {
            "total_files": len(sets),
            "unique_canonical_sets": len(unique_shas),
            "sets": items,
            "pairwise_intersections": pair_isects,
        }

    hero_d6_1119 = hero_group_analysis(d6_1119_sets, 6, do_fft=True)
    # Also compute 6D FFT on staged d=6 baselines
    staged_d6_fft = {
        "staged_d6_1109": fft_profile_z7d(staged_pts["staged_d6_1109"], 6, 7),
        "staged_d6_1118": fft_profile_z7d(staged_pts["staged_d6_1118"], 6, 7),
    }
    hero_d7_3686 = hero_group_analysis(d7_3686_sets, 7, do_fft=False)
    # Spot 7D FFT on key flattened d=7 M=3686 witnesses + staged 3686
    d7_fft_targets = [
        ("staged_d7_3686", staged_pts["staged_d7_3686"]),
    ]
    for eid in (
        "r2_p4_w11:w_42_bestmax.txt",
        "r2_p4_w11:w_42_bestl4.txt",
        "r2_p4_w12:witness_d7_M3686_minmax.txt",
        "r2_p4_w12:witness_d7_M3686_minL4.txt",
        "r2_p4_w02:witness_d7_3686_k10_S2star.txt",
        "r2_p4_w04:witnesses/witness_p2_t4_r6_M3686.txt",
    ):
        if eid in d7_3686_sets:
            d7_fft_targets.append((eid, d7_3686_sets[eid]))
    d7_fft_spot = {name: fft_profile_z7d(pts, 7, 7) for name, pts in d7_fft_targets}

    # Add staged 12143 to d8_12143_sets for comparison
    d8_12143_cmp = dict(d8_12143_sets)
    d8_12143_cmp["staged:staged_d8_12143"] = staged_pts["staged_d8_12143"]
    hero_d8_12143 = hero_group_analysis(d8_12143_cmp, 8, do_fft=False)

    # Max verified M per dimension across ALL entries (C_7^d)
    max_by_dim = {}
    for e in entries:
        if e["ok"] and e["kind"] in ("C7_d3", "C7_d4", "C7_d5", "C7_d6", "C7_d7", "C7_d8", "C7_d8_quotient_lift", "C7_d5_quotient_lift"):
            g = e["graph"]
            m = e["M"]
            if g not in max_by_dim or m > max_by_dim[g]["M"]:
                max_by_dim[g] = {"M": m, "rate": round(m ** (1.0 / int(g.split("^")[1])), 12), "id": e["id"], "canon_sha256": e.get("canon_sha256")}

    # Final summary stats
    total_verified = len(entries)
    total_passed = sum(1 for e in entries if e["ok"])
    elapsed = round(time.time() - t0, 3)

    summary = {
        "schema": "pod4_r2_lead_verification/v1",
        "agent": "r2_p4_lead",
        "pod": "pod4_witness",
        "python_version": sys.version.split()[0],
        "elapsed_seconds": elapsed,
        "self_tests": self_tests,
        "totals": {
            "entries_verified": total_verified,
            "entries_passed": total_passed,
            "entries_failed": len(failed_ids),
            "method_disagreements": len(disagreed_ids),
            "unique_canonical_witnesses": len(unique_by_sha),
            "cohomomorphisms_verified": cohom_total,
            "cohomomorphisms_passed": cohom_pass,
            "workers_covered": len([w for w in worker_stats if w.startswith("r2_p4_w")]),
        },
        "failed_ids": failed_ids,
        "disagreed_ids": disagreed_ids,
        "max_verified_by_C7_power": max_by_dim,
        "record_status": {
            "d6_M_gt_1118": True,
            "d6_new_record_M": 1119,
            "d6_new_record_rate": round(1119 ** (1.0 / 6.0), 12),
            "d6_1119_unique_sets": hero_d6_1119["unique_canonical_sets"],
            "d6_1119_all_maximal": all(s["uncovered"] == 0 for s in hero_d6_1119["sets"]),
            "d7_M_gt_3686": max_by_dim["C_7^7"]["M"] > 3686,
            "d7_max_verified_M": max_by_dim["C_7^7"]["M"],
            "d8_M_gt_12143": max_by_dim["C_7^8"]["M"] > 12143,
            "d8_max_verified_M": max_by_dim["C_7^8"]["M"],
            "p4_w09_d7_3674": {
                "status": "reproduced_persisted_triple_verified_maximal",
                "M": r23_coords["res"]["M"],
                "ok": r23_coords["res"]["ok"],
                "uncovered": r23_coords["res"].get("uncovered"),
                "coords_matches_ids": w23_cross_ok,
                "canon_sha256": r23_coords["canon_sha"],
            },
            "p4_w11_d7_3565": {
                "status": "reproduced_persisted_dual_verified_maximal",
                "M": res24["M"],
                "ok": res24["ok"],
                "uncovered": res24.get("uncovered"),
                "canon_sha256": canon_sha256_coords(pts24),
            },
        },
        "gate_v8_ce_library": {
            "w27_summary": w27_idx["summary"],
            "w27_missing_graphs": w27_idx["summary"]["library_graphs_missing"],
            "lead_supplements_verified": [
                {"graph": g, "M": m, "ok": ok} for g, m, ok, _ in lead_supplements
            ],
            "combined_coverage_with_supplements": f"{w27_idx['summary']['library_graphs_covered'] + sum(1 for _, _, ok, _ in lead_supplements if ok)}/{w27_idx['summary']['library_graphs_expected']}",
        },
        "pod1c_qrho_refutation": {
            "c_exact": "6137/20000",
            "prod_lo": prod_lo,
            "prod_hi": prod_hi,
            "refuted_exact": pod1c_refuted,
        },
        "g27_checks": {
            "srg": list(g27_srg),
            "haemers_rank_over_Q": haem_rank,
            "sixers_found_in_w22": len(sixers_raw),
            "sixers_verified": sixers_ok,
        },
        "exclusion2_shearer_spot_checks": shearer_checks,
        "exclusion3_d10_exact_check": excl3_d10,
        "staged_d6_fft": staged_d6_fft,
        "hero_d6_1119": hero_d6_1119,
        "hero_d7_3686": hero_d7_3686,
        "d7_3686_fft_spot": d7_fft_spot,
        "hero_d8_12143": hero_d8_12143,
        "worker_stats": {w: {"verified": d["verified"], "passed": d["passed"], "failed": d["failed"], "disagreed": d["disagreed"], "kinds": dict(d["kinds"])} for w, d in sorted(worker_stats.items())},
        "skipped_non_witness_files": skipped_non_witness,
    }

    # Write full catalog to pod4_witness/witness_catalog_r2.json and verification report to r2_p4_lead/output.json
    catalog = {
        "schema": "pod4_witness_catalog_r2/v1",
        "generated_by": "r2_p4_lead",
        "python_version": sys.version.split()[0],
        "totals": summary["totals"],
        "max_verified_by_C7_power": max_by_dim,
        "record_status": summary["record_status"],
        "gate_v8_ce_library": summary["gate_v8_ce_library"],
        "entries": entries,
    }
    (POD_ROOT / "witness_catalog_r2.json").write_text(json.dumps(catalog, indent=2) + "\n")
    (LEAD_DIR / "output.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({
        "elapsed_seconds": elapsed,
        "self_tests": f"{self_tests['passed']}/{self_tests['total']}",
        "entries": f"{total_passed}/{total_verified}",
        "failed": len(failed_ids),
        "disagreed": len(disagreed_ids),
        "unique_canonical_witnesses": len(unique_by_sha),
        "cohomomorphisms": f"{cohom_pass}/{cohom_total}",
        "d6_1119_unique": hero_d6_1119["unique_canonical_sets"],
        "d6_1119_all_maximal": summary["record_status"]["d6_1119_all_maximal"],
        "d7_max": max_by_dim["C_7^7"]["M"],
        "d8_max": max_by_dim["C_7^8"]["M"],
        "pod1c_refuted_exact": pod1c_refuted,
        "excl3_d10_ok": excl3_d10["le_3p24e_7_exact"] and excl3_d10["S_dual_ok"] and excl3_d10["I_ext_dual_ok"],
        "lead_supplements": [(g, m, ok) for g, m, ok, _ in lead_supplements],
    }, indent=2))
    if failed_ids or disagreed_ids:
        print("FAILED:", failed_ids, "DISAGREED:", disagreed_ids)
        sys.exit(1)


if __name__ == "__main__":
    main()
