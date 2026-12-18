"""
track3_driver.py — CSR Graph Builders, C++20 Parallel Engine Wrapper, OR-Tools CP-SAT Hybrid Polisher,
and Independent Exact Zero-Edge Verifiers for Stage 4 Track 3 (K5, K6, AC-10, plus AC-8 assist).
"""

from __future__ import annotations

import ctypes
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

TRACK_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim")
LIB_PATH = TRACK_DIR / "libtrack3.so"
LOG_PATH = TRACK_DIR / "track3.log"
REF367_PATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d5_N367.npz")
THRESH_RATE = 3.258839180620259


def log(msg: str) -> None:
    ts = time.strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a", encoding="utf-8") as f:
        f.write(line + "\n")
        f.flush()


def load_lib(n_threads: int = 6) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(LIB_PATH))
    c_i32p = ctypes.POINTER(ctypes.c_int32)
    c_i64p = ctypes.POINTER(ctypes.c_int64)

    lib.set_num_threads.argtypes = [ctypes.c_int]
    lib.set_num_threads.restype = None

    lib.verify_independent_set_csr.argtypes = [c_i32p, c_i32p, c_i32p, ctypes.c_int32]
    lib.verify_independent_set_csr.restype = ctypes.c_int64

    lib.solve_unweighted_mis_parallel.argtypes = [
        ctypes.c_int32, c_i32p, c_i32p,
        ctypes.c_int32, ctypes.c_int32, ctypes.c_int32,
        c_i32p, ctypes.c_int32, ctypes.c_uint64, c_i32p,
    ]
    lib.solve_unweighted_mis_parallel.restype = ctypes.c_int32

    lib.solve_tripartite_paley_parallel.argtypes = [
        ctypes.c_int32, c_i32p, c_i32p,
        c_i32p, c_i32p, ctypes.c_int64,
        ctypes.c_int32, ctypes.c_int32, ctypes.c_int64,
        c_i32p, ctypes.c_int32, ctypes.c_double, ctypes.c_double,
        ctypes.c_uint64, c_i32p, c_i32p, c_i64p,
    ]
    lib.solve_tripartite_paley_parallel.restype = ctypes.c_int64

    lib.solve_fixed_tuple_sa_parallel.argtypes = [
        ctypes.c_int32, ctypes.c_int32,
        c_i32p, c_i32p,
        c_i32p, c_i32p, c_i32p, c_i32p,
        ctypes.c_int32, ctypes.c_int64,
        ctypes.c_double, ctypes.c_double, ctypes.c_int32,
        ctypes.c_double, ctypes.c_double,
        c_i32p, ctypes.c_int32,
        c_i32p, ctypes.c_int32,
        ctypes.c_uint64,
        c_i32p, c_i32p,
    ]
    lib.solve_fixed_tuple_sa_parallel.restype = ctypes.c_int64

    lib.solve_fixed_tuple_tabu_parallel.argtypes = [
        ctypes.c_int32, ctypes.c_int32,
        c_i32p, c_i32p,
        c_i32p, c_i32p, c_i32p, c_i32p,
        ctypes.c_int32, ctypes.c_int64,
        ctypes.c_int32, ctypes.c_int32,
        c_i32p, ctypes.c_int32,
        c_i32p, ctypes.c_int32,
        ctypes.c_uint64,
        c_i32p, c_i32p,
    ]
    lib.solve_fixed_tuple_tabu_parallel.restype = ctypes.c_int64

    lib.set_num_threads(n_threads)
    return lib


def i32p(arr: np.ndarray):
    return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))


def c7_dist(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    d = np.abs(a - b) % 7
    return np.minimum(d, 7 - d)


def verify_c7_indset_coords(coords: np.ndarray) -> Tuple[int, int]:
    """Independent exact O(M^2 d) verifier in pure NumPy on Z_7^d. Returns (n_edges, n_unique)."""
    V = np.ascontiguousarray(coords, dtype=np.int32) % 7
    M = len(V)
    uniq = len(set(map(tuple, V.tolist())))
    edges = 0
    for i in range(M):
        diff = np.abs(V[i + 1:] - V[i])
        cd = np.minimum(diff, 7 - diff)
        edges += int(np.sum(np.all(cd <= 1, axis=1)))
    return edges, uniq


def verify_sep_coords(A: np.ndarray, B: np.ndarray) -> int:
    """Verify A and B are disjoint AND have zero edges between them in C_7^d. Returns conflict count."""
    A = np.ascontiguousarray(A, dtype=np.int32) % 7
    B = np.ascontiguousarray(B, dtype=np.int32) % 7
    bad = 0
    for i in range(len(A)):
        diff = np.abs(B - A[i])
        cd = np.minimum(diff, 7 - diff)
        bad += int(np.sum(np.all(cd <= 1, axis=1)))
    return bad


# -------------------------------------------------------------------------
# CSR Graph Builder 1: Cayley graph on Z_7^5 (plain C_7^5 or K5 G_v^{(5)})
# -------------------------------------------------------------------------
def build_cayley_z7_5_csr(v_shift: Optional[List[int]] = None) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    If v_shift is None: builds plain C_7^5 (16807 verts, deg 242).
    If v_shift is a length-5 vector: builds K5 Cayley graph G_v^{(5)} with S_v = (box + {0, +-2v, +-3v}) \\ {0}.
    Returns (row_ptr, col_idx, coords_16807).
    """
    powers = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    coords = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)
    box = np.indices((3, 3, 3, 3, 3)).reshape(5, -1).T.astype(np.int32) - 1

    if v_shift is None:
        offsets_coords = box
    else:
        v = np.array(v_shift, dtype=np.int32) % 7
        seen = set()
        rows = []
        for mult in (0, 2, 5, 3, 4):
            sh = (box + mult * v[None, :]) % 7
            ids = (sh @ powers).tolist()
            for idx_i, vid in enumerate(ids):
                if vid != 0 and vid not in seen:
                    seen.add(vid)
                    rows.append(sh[idx_i])
        offsets_coords = np.array(rows, dtype=np.int32)

    if v_shift is None:
        # Remove (0,0,0,0,0)
        nz = np.any(offsets_coords != 0, axis=1)
        offsets_coords = offsets_coords[nz] % 7

    deg = len(offsets_coords)
    N = 16807
    # Vectorized neighbor table: (N, deg)
    nb_coords = (coords[:, None, :] + offsets_coords[None, :, :]) % 7
    nb_ids = np.sum(nb_coords * powers[None, None, :], axis=2, dtype=np.int32)
    nb_ids.sort(axis=1)
    row_ptr = (np.arange(N + 1, dtype=np.int32) * deg)
    col_idx = np.ascontiguousarray(nb_ids.ravel(), dtype=np.int32)
    return row_ptr, col_idx, coords


# -------------------------------------------------------------------------
# CSR Graph Builder 2: K6 Graph G_{sigma^2}^{(5)} (16,450 valid vertices)
# -------------------------------------------------------------------------
def build_k6_sigma2_csr() -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Builds K6 graph G_{sigma^2}^{(5)} on valid_ids (removing u with u ~_clos sigma^2(u)).
    Edge u ~ w iff u ~ w OR u ~_clos sigma^2(w) OR u ~_clos sigma^3(w).
    Returns (row_ptr, col_idx, valid_coords, orig_to_compact).
    """
    powers = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    coords = np.indices((7, 7, 7, 7, 7)).reshape(5, -1).T.astype(np.int32)
    box = np.indices((3, 3, 3, 3, 3)).reshape(5, -1).T.astype(np.int32) - 1

    sig2 = coords[:, [2, 3, 4, 0, 1]]
    sig3 = coords[:, [3, 4, 0, 1, 2]]
    bad = np.all(c7_dist(coords, sig2) <= 1, axis=1)
    valid_orig = np.nonzero(~bad)[0].astype(np.int32)
    Nv = len(valid_orig)
    orig_to_c = np.full(16807, -1, dtype=np.int32)
    orig_to_c[valid_orig] = np.arange(Nv, dtype=np.int32)

    # For each valid vertex u: neighbors in orig space are:
    # (u + box), (sigma^2(u) + box), (sigma^3(u) + box) — all symmetric!
    # Check symmetry: w in sigma^2(u)+box <=> sigma^3(w) in u+box <=> u in sigma^3(w)+box! EXACT!
    vc = coords[valid_orig]
    vs2 = sig2[valid_orig]
    vs3 = sig3[valid_orig]

    n0 = np.sum(((vc[:, None, :] + box[None, :, :]) % 7) * powers[None, None, :], axis=2, dtype=np.int32)
    n2 = np.sum(((vs2[:, None, :] + box[None, :, :]) % 7) * powers[None, None, :], axis=2, dtype=np.int32)
    n3 = np.sum(((vs3[:, None, :] + box[None, :, :]) % 7) * powers[None, None, :], axis=2, dtype=np.int32)
    nall = np.concatenate([n0, n2, n3], axis=1)  # (Nv, 729)
    # Map to compact indices, drop -1 and self, sort & unique per row
    c_all = orig_to_c[nall]
    row_ptr = np.zeros(Nv + 1, dtype=np.int32)
    cols_list = []
    for i in range(Nv):
        row = c_all[i]
        row = row[(row >= 0) & (row != i)]
        row = np.unique(row)
        cols_list.append(row)
        row_ptr[i + 1] = row_ptr[i] + len(row)
    col_idx = np.ascontiguousarray(np.concatenate(cols_list).astype(np.int32))
    return row_ptr, col_idx, vc, orig_to_c


# -------------------------------------------------------------------------
# CSR Graph Builder 3: 3-Partite P_17 Equivariant Graph for AC-10 (d=5) AND AC-8 (d=4)!
# -------------------------------------------------------------------------
def build_p17_equivariant_csr(d: int = 5) -> Dict:
    """
    Builds exact 3-partite P_17 equivariant graph:
      d=5: tau'(x0,x1,x2,x3,x4) = (x1,x2,x3,-x0,-x4) mod 7  (AC-10, 34,095 active vars)
      d=4: tau(x0,x1,x2,x3)     = (x1,x2,x3,-x0)     mod 7  (AC-8, ~4,700 active vars)
    Exact separation clauses (verified in #115):
      - A0, A1, A3 independent in C_7^d
      - Sep(A0, A3)
      - Sep(A1, tau^k A1) for k in {2, 3}  (symmetrically {2, 3, 5, 6})
      - Sep(A3, tau^k A3) for k in {1, 4}  (symmetrically {1, 4, 7})
      - Sep(A1, tau^k A3) for k in {1, 2, 3, 5}
    """
    t0 = time.time()
    powers = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    V_all = 7 ** d
    coords = np.indices((7,) * d).reshape(d, -1).T.astype(np.int32)
    box = np.indices((3,) * d).reshape(d, -1).T.astype(np.int32) - 1  # 3^d x d

    def apply_tau(arr: np.ndarray) -> np.ndarray:
        out = np.empty_like(arr)
        out[:, 0] = arr[:, 1]
        out[:, 1] = arr[:, 2]
        out[:, 2] = arr[:, 3]
        out[:, 3] = (-arr[:, 0]) % 7
        if d == 5:
            out[:, 4] = (-arr[:, 4]) % 7
        return out

    tp = [coords.copy()]
    for _ in range(7):
        tp.append(apply_tau(tp[-1]))
    assert np.array_equal(apply_tau(tp[7]), coords)
    tp_ids = [(t @ powers).astype(np.int32) for t in tp]
    # Note inverse of tau^k is tau^{(8-k)%8}!

    # Closed neighborhood of every u in Z_7^d: (V_all, 3^d)
    cnb = np.sum(((coords[:, None, :] + box[None, :, :]) % 7) * powers[None, None, :], axis=2, dtype=np.int32)

    # 1. Part 0: conflict-free tau-orbits for A0
    seen = np.zeros(V_all, dtype=np.bool_)
    orbits_ok: List[List[int]] = []
    for u in range(V_all):
        if seen[u]:
            continue
        orb = sorted(set(int(tp_ids[k][u]) for k in range(8)))
        for x in orb:
            seen[x] = True
        # Check internal edges
        oc = coords[orb]
        ok = True
        for i in range(len(orb)):
            for j in range(i + 1, len(orb)):
                if np.all(c7_dist(oc[i], oc[j]) <= 1):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            orbits_ok.append(orb)

    # Sort orbits by (size, min_vert) so origin (size 1) is index 0, small orbits come first,
    # and [n_small, n0) are ALL uniform weight-8 orbits!
    orbits_ok.sort(key=lambda o: (len(o), o[0]))
    n_small = sum(1 for o in orbits_ok if len(o) < 8)
    n0 = len(orbits_ok)
    vert_to_orb = np.full(V_all, -1, dtype=np.int32)
    for oi, orb in enumerate(orbits_ok):
        for x in orb:
            vert_to_orb[x] = oi

    # 2. Part 1 (A1): prune self-loops u ~_clos tau^k(u) for k in {2, 3}
    sl1 = np.all(c7_dist(coords, tp[2]) <= 1, axis=1) | np.all(c7_dist(coords, tp[3]) <= 1, axis=1)
    a1_orig = np.nonzero(~sl1)[0].astype(np.int32)
    n1 = len(a1_orig)
    orig_to_a1 = np.full(V_all, -1, dtype=np.int32)
    orig_to_a1[a1_orig] = np.arange(n1, dtype=np.int32)

    # 3. Part 2 (A3): prune self-loops u ~_clos tau^k(u) for k in {1, 4}
    sl3 = np.all(c7_dist(coords, tp[1]) <= 1, axis=1) | np.all(c7_dist(coords, tp[4]) <= 1, axis=1)
    a3_orig = np.nonzero(~sl3)[0].astype(np.int32)
    n3 = len(a3_orig)
    orig_to_a3 = np.full(V_all, -1, dtype=np.int32)
    orig_to_a3[a3_orig] = np.arange(n3, dtype=np.int32)

    off0 = 0
    off1 = n0
    off3 = n0 + n1
    N_tot = n0 + n1 + n3

    part_id = np.empty(N_tot, dtype=np.int32)
    weight = np.empty(N_tot, dtype=np.int32)
    part_id[:n0] = 0
    for oi, orb in enumerate(orbits_ok):
        weight[oi] = len(orb)
    part_id[off1:off3] = 1; weight[off1:off3] = 1
    part_id[off3:] = 2;     weight[off3:] = 1

    # Build exact symmetric CSR adjacency lists!
    row_ptr = np.zeros(N_tot + 1, dtype=np.int32)
    cols_list = []

    # (a) Neighbors of each A0 orbit oi in [0, n0):
    #     - other A0 orbits oj where some x in orb_i is adjacent to some y in orb_j (equivalently rep_i adjacent to orb_j!)
    #     - A3 vertices w where some x in orb_i is in closed neighborhood of w!
    for oi, orb in enumerate(orbits_ok):
        # All closed neighbors of all vertices in orb
        nb_verts = np.unique(cnb[orb].ravel())
        # A0 conflicts:
        o_hits = vert_to_orb[nb_verts]
        o_hits = np.unique(o_hits[(o_hits >= 0) & (o_hits != oi)])
        # A3 conflicts:
        a3_hits = orig_to_a3[nb_verts]
        a3_hits = np.unique(a3_hits[a3_hits >= 0]) + off3
        row = np.concatenate([o_hits, a3_hits]).astype(np.int32)
        cols_list.append(row)
        row_ptr[oi + 1] = row_ptr[oi] + len(row)

    # (b) Neighbors of each A1 vertex idx in [0, n1) (global id off1 + idx, orig u = a1_orig[idx]):
    #     - A1-A1: w in cnb[u] (w != u) OR w in cnb[tau^k(u)] for k in {2, 3, 5, 6}
    #       Check symmetry: w ~_clos tau^k(u) <=> tau^{-k}(w) ~_clos u <=> u ~_clos tau^{8-k}(w)!
    #       Since {2,3,5,6} is closed under k -> 8-k, 100% symmetric!
    #     - A1-A3: Sep(A1, tau^k A3) for k in {1, 2, 3, 5}:
    #       u in A1 conflicts with w in A3 iff u ~_clos tau^k(w) <=> tau^{-k}(u) ~_clos w <=> w in cnb[tau^{(8-k)%8}(u)]!
    #       Here k in {1, 2, 3, 5} => inv_k = (8-k)%8 in {7, 6, 5, 3}!
    inv_k_13 = (7, 6, 5, 3)  # w in cnb[tau^{inv_k}(u)] <=> u ~_clos tau^k(w)!
    k_13 = (1, 2, 3, 5)      # u in cnb[tau^k(w)] <=> u ~_clos tau^k(w)!

    for idx, u in enumerate(a1_orig):
        # A1-A1
        cand1 = np.concatenate([cnb[u], cnb[tp_ids[2][u]], cnb[tp_ids[3][u]], cnb[tp_ids[5][u]], cnb[tp_ids[6][u]]])
        h1 = orig_to_a1[cand1]
        h1 = np.unique(h1[(h1 >= 0) & (h1 != idx)]) + off1
        # A1-A3
        cand3 = np.concatenate([cnb[tp_ids[ik][u]] for ik in inv_k_13])
        h3 = orig_to_a3[cand3]
        h3 = np.unique(h3[h3 >= 0]) + off3
        row = np.concatenate([h1, h3]).astype(np.int32)
        cols_list.append(row)
        row_ptr[off1 + idx + 1] = row_ptr[off1 + idx] + len(row)

    # (c) Neighbors of each A3 vertex idx in [0, n3) (global id off3 + idx, orig w = a3_orig[idx]):
    #     - A3-A0: orbit oi containing any vertex in cnb[w]
    #     - A3-A1: u in cnb[tau^k(w)] for k in {1, 2, 3, 5}
    #     - A3-A3: v in cnb[w] (v != w) OR v in cnb[tau^k(w)] for k in {1, 4, 7}
    for idx, w in enumerate(a3_orig):
        # A3-A0
        h0 = vert_to_orb[cnb[w]]
        h0 = np.unique(h0[h0 >= 0])
        # A3-A1
        cand1 = np.concatenate([cnb[tp_ids[k][w]] for k in k_13])
        h1 = orig_to_a1[cand1]
        h1 = np.unique(h1[h1 >= 0]) + off1
        # A3-A3
        cand3 = np.concatenate([cnb[w], cnb[tp_ids[1][w]], cnb[tp_ids[4][w]], cnb[tp_ids[7][w]]])
        h3 = orig_to_a3[cand3]
        h3 = np.unique(h3[(h3 >= 0) & (h3 != idx)]) + off3
        row = np.concatenate([h0, h1, h3]).astype(np.int32)
        cols_list.append(row)
        row_ptr[off3 + idx + 1] = row_ptr[off3 + idx] + len(row)

    col_idx = np.ascontiguousarray(np.concatenate(cols_list).astype(np.int32))
    n_edges_dir = int(len(col_idx))
    log(
        f"[Build P_17+tau d={d}] N_tot={N_tot} (A0={n0}, A1={n1}, A3={n3}) | "
        f"directed_edges={n_edges_dir:,} (avg_deg={n_edges_dir/N_tot:.1f}) built in {time.time()-t0:.2f}s"
    )
    return {
        "d": d, "N_tot": N_tot, "n0": n0, "n_small": n_small, "n1": n1, "n3": n3,
        "off0": off0, "off1": off1, "off3": off3,
        "row_ptr": row_ptr, "col_idx": col_idx,
        "part_id": part_id, "weight": weight,
        "orbits_ok": orbits_ok, "a1_orig": a1_orig, "a3_orig": a3_orig,
        "coords": coords, "tp_ids": tp_ids,
        "vert_to_orb": vert_to_orb, "orig_to_a1": orig_to_a1, "orig_to_a3": orig_to_a3,
    }


def verify_p17_witness_from_scratch(gdata: Dict, S_compact: np.ndarray) -> Dict:
    """
    100% independent verification directly on Z_7^d (NOT using the CSR graph!):
    Constructs all 17 sets A_0, A_{2^k}, A_{3*2^k} in Z_7^d and checks EVERY non-edge of P_17!
    """
    d = gdata["d"]
    coords = gdata["coords"]
    tp_ids = gdata["tp_ids"]
    n0, n1 = gdata["n0"], gdata["n1"]
    off1, off3 = gdata["off1"], gdata["off3"]

    A0_ids = []
    A1_ids = []
    A3_ids = []
    for v in S_compact.tolist():
        if v < n0:
            A0_ids.extend(gdata["orbits_ok"][v])
        elif v < off3:
            A1_ids.append(int(gdata["a1_orig"][v - off1]))
        else:
            A3_ids.append(int(gdata["a3_orig"][v - off3]))

    # Construct all 17 vertex sets A_r for r in F_17
    Q = {pow(2, k, 17) for k in range(8)}
    A_sets: Dict[int, np.ndarray] = {}
    A_sets[0] = coords[A0_ids] if A0_ids else np.zeros((0, d), dtype=np.int32)
    for k in range(8):
        r_q = pow(2, k, 17)
        r_n = (3 * r_q) % 17
        q_ids = [int(tp_ids[k][u]) for u in A1_ids]
        n_ids = [int(tp_ids[k][u]) for u in A3_ids]
        A_sets[r_q] = coords[q_ids] if q_ids else np.zeros((0, d), dtype=np.int32)
        A_sets[r_n] = coords[n_ids] if n_ids else np.zeros((0, d), dtype=np.int32)

    # Check internal independence of every A_r AND Sep(A_r, A_s) for every non-edge r - s not in Q!
    internal_bad = 0
    sep_bad = 0
    for r in range(17):
        e_r, u_r = verify_c7_indset_coords(A_sets[r])
        internal_bad += e_r + (len(A_sets[r]) - u_r)
    for r in range(17):
        for s in range(r + 1, 17):
            diff17 = (r - s) % 17
            if diff17 not in Q:
                sep_bad += verify_sep_coords(A_sets[r], A_sets[s])

    a0, aQ, aN = len(A0_ids), len(A1_ids), len(A3_ids)
    yield_2d = a0 * a0 + 16 * aQ * aN
    rate = yield_2d ** (1.0 / (2 * d))
    return {
        "valid": (internal_bad == 0 and sep_bad == 0),
        "internal_bad": internal_bad,
        "sep_bad": sep_bad,
        "a0": a0, "aQ": aQ, "aN": aN,
        "yield_2d": yield_2d,
        "rate": rate,
        "A0_coords": A_sets[0].tolist(),
        "A1_coords": A_sets[1].tolist(),
        "A3_coords": A_sets[3].tolist(),
    }


def run_fixed_tuple_sa(
    lib: ctypes.CDLL,
    N: int,
    row_ptr: np.ndarray,
    col_idx: np.ndarray,
    part_id: np.ndarray,
    part_lo: List[int],
    part_hi: List[int],
    target_k: List[int],
    n_restarts: int = 12,
    steps_per_restart: int = 4_000_000,
    T_start: float = 0.90,
    T_end: float = 0.04,
    n_cycles: int = 2,
    local_slide_prob: float = 0.45,
    bucket_prob: float = 0.35,
    fixed_S: Optional[np.ndarray] = None,
    init_S: Optional[np.ndarray] = None,
    base_seed: int = 202601,
) -> Tuple[int, np.ndarray]:
    n_parts = len(target_k)
    plo = np.ascontiguousarray(part_lo, dtype=np.int32)
    phi = np.ascontiguousarray(part_hi, dtype=np.int32)
    tk = np.ascontiguousarray(target_k, dtype=np.int32)
    f_arr = np.ascontiguousarray(fixed_S, dtype=np.int32) if (fixed_S is not None and len(fixed_S) > 0) else None
    i_arr = np.ascontiguousarray(init_S, dtype=np.int32) if (init_S is not None and len(init_S) > 0) else None
    max_len = int(sum(target_k)) + (len(f_arr) if f_arr is not None else 0) + 16
    out_S = np.zeros(max_len, dtype=np.int32)
    out_len = ctypes.c_int32(0)

    best_e = int(lib.solve_fixed_tuple_sa_parallel(
        N, n_parts, i32p(row_ptr), i32p(col_idx),
        i32p(part_id), i32p(plo), i32p(phi), i32p(tk),
        n_restarts, int(steps_per_restart),
        float(T_start), float(T_end), int(n_cycles),
        float(local_slide_prob), float(bucket_prob),
        i32p(f_arr) if f_arr is not None else None, len(f_arr) if f_arr is not None else 0,
        i32p(i_arr) if i_arr is not None else None, len(i_arr) if i_arr is not None else 0,
        int(base_seed), i32p(out_S), ctypes.byref(out_len),
    ))
    return best_e, out_S[: out_len.value].copy()


def run_fixed_tuple_tabu(
    lib: ctypes.CDLL,
    N: int,
    row_ptr: np.ndarray,
    col_idx: np.ndarray,
    part_id: np.ndarray,
    part_lo: List[int],
    part_hi: List[int],
    target_k: List[int],
    n_restarts: int = 12,
    iters_per_restart: int = 200_000,
    tabu_base: int = 12,
    kick_patience: int = 25_000,
    fixed_S: Optional[np.ndarray] = None,
    init_S: Optional[np.ndarray] = None,
    base_seed: int = 202601,
) -> Tuple[int, np.ndarray]:
    n_parts = len(target_k)
    plo = np.ascontiguousarray(part_lo, dtype=np.int32)
    phi = np.ascontiguousarray(part_hi, dtype=np.int32)
    tk = np.ascontiguousarray(target_k, dtype=np.int32)
    f_arr = np.ascontiguousarray(fixed_S, dtype=np.int32) if (fixed_S is not None and len(fixed_S) > 0) else None
    i_arr = np.ascontiguousarray(init_S, dtype=np.int32) if (init_S is not None and len(init_S) > 0) else None
    max_len = int(sum(target_k)) + (len(f_arr) if f_arr is not None else 0) + 16
    out_S = np.zeros(max_len, dtype=np.int32)
    out_len = ctypes.c_int32(0)

    best_e = int(lib.solve_fixed_tuple_tabu_parallel(
        N, n_parts, i32p(row_ptr), i32p(col_idx),
        i32p(part_id), i32p(plo), i32p(phi), i32p(tk),
        n_restarts, int(iters_per_restart),
        int(tabu_base), int(kick_patience),
        i32p(f_arr) if f_arr is not None else None, len(f_arr) if f_arr is not None else 0,
        i32p(i_arr) if i_arr is not None else None, len(i_arr) if i_arr is not None else 0,
        int(base_seed), i32p(out_S), ctypes.byref(out_len),
    ))
    return best_e, out_S[: out_len.value].copy()


def cpsat_lns_polish(
    N: int,
    row_ptr: np.ndarray,
    col_idx: np.ndarray,
    S_init: np.ndarray,
    part_id: Optional[np.ndarray] = None,
    weights: Optional[np.ndarray] = None,
    part_lo: Optional[List[int]] = None,
    part_hi: Optional[List[int]] = None,
    fixed_verts: Optional[List[int]] = None,
    n_free_extra: int = 35,
    n_rounds: int = 6,
    time_per_round: float = 4.0,
    seed: int = 42,
    linearization_level: int = 0,
    min_targets: Optional[List[int]] = None,
) -> Tuple[int, np.ndarray]:
    """
    Hybrid OR-Tools CP-SAT Large Neighborhood Search Polisher!
    Given a (possibly slightly conflicting) state S_init, unfixes all conflicting vertices in S_init
    plus a neighborhood of n_free_extra vertices, computes the exact free residual graph
    V_free = {v not blocked by S_keep}, and solves EXACT zero-edge Max-Weight-IS (or exact target feasibility)
    on V_free using OR-Tools CP-SAT!
    """
    from ortools.sat.python import cp_model

    rng = np.random.default_rng(seed)
    S_cur = np.unique(np.ascontiguousarray(S_init, dtype=np.int32))
    fixed_set = set(int(x) for x in (fixed_verts or []))
    if part_id is None:
        part_id = np.zeros(N, dtype=np.int32)
    if weights is None:
        weights = np.ones(N, dtype=np.int32)
    n_parts = int(np.max(part_id)) + 1
    if part_lo is None:
        part_lo = [0] * n_parts
    if part_hi is None:
        part_hi = [N] * n_parts

    # Compute initial conflict edges
    def count_conflicts(S_arr: np.ndarray) -> Tuple[int, np.ndarray]:
        in_s = np.zeros(N, dtype=np.bool_)
        in_s[S_arr] = True
        deg_in = np.zeros(len(S_arr), dtype=np.int32)
        for idx, u in enumerate(S_arr):
            nbs = col_idx[row_ptr[u] : row_ptr[u + 1]]
            deg_in[idx] = int(np.sum(in_s[nbs]))
        return int(np.sum(deg_in) // 2), deg_in

    cur_e, deg_in = count_conflicts(S_cur)
    # First make S_cur feasible only in S_keep by dropping conflicting vertices into unfixed pool
    for rd in range(n_rounds):
        cur_e, deg_in = count_conflicts(S_cur)
        confl_idx = np.nonzero(deg_in > 0)[0]
        # Build unfixed pool: all conflicting vertices in S_cur (except fixed_set) + n_free_extra neighbors/randoms
        unfix_set = set(int(S_cur[i]) for i in confl_idx if int(S_cur[i]) not in fixed_set)
        # Prefer unfixing vertices in S_cur that share neighbors (2-hop!) with conflicting vertices, or random
        clean_S = [int(v) for v in S_cur if int(v) not in unfix_set and int(v) not in fixed_set]
        if clean_S and n_free_extra > 0:
            k_pick = min(n_free_extra, len(clean_S))
            picks = rng.choice(clean_S, size=k_pick, replace=False)
            for v in picks:
                unfix_set.add(int(v))

        S_keep = np.array([int(v) for v in S_cur if int(v) not in unfix_set], dtype=np.int32)
        # Make sure S_keep itself has zero conflicts (safety check if fixed_set had any)
        e_keep, _ = count_conflicts(S_keep)
        if e_keep > 0:
            continue

        # Blocked mask: S_keep and all neighbors of S_keep
        blocked = np.zeros(N, dtype=np.bool_)
        blocked[S_keep] = True
        for u in S_keep:
            blocked[col_idx[row_ptr[u] : row_ptr[u + 1]]] = True

        # Active residual candidates in [part_lo[p], part_hi[p])
        cand_list = []
        for p in range(n_parts):
            lo, hi = part_lo[p], part_hi[p]
            free_p = np.nonzero(~blocked[lo:hi])[0] + lo
            cand_list.append(free_p.astype(np.int32))
        cands = np.concatenate(cand_list) if cand_list else np.zeros(0, dtype=np.int32)
        if len(cands) == 0:
            continue
        if len(cands) > 4000:
            # Cap subproblem size if too large
            cands = rng.choice(cands, size=4000, replace=False)
            cands.sort()

        # Map candidates -> 0..M-1 and build CP-SAT model
        M = len(cands)
        g2l = np.full(N, -1, dtype=np.int32)
        g2l[cands] = np.arange(M, dtype=np.int32)

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x{i}") for i in range(M)]
        # Add edges inside cands
        n_sub_edges = 0
        for i, u in enumerate(cands):
            nbs = col_idx[row_ptr[u] : row_ptr[u + 1]]
            loc = g2l[nbs]
            loc = loc[loc > i]
            for j in loc:
                model.Add(x[i] + x[int(j)] <= 1)
                n_sub_edges += 1

        # Partition counts already in S_keep
        keep_w = [0] * n_parts
        for u in S_keep:
            keep_w[int(part_id[u])] += int(weights[u])

        if min_targets is not None:
            for p in range(n_parts):
                need = int(min_targets[p]) - keep_w[p]
                if need > 0:
                    p_vars = [x[i] * int(weights[cands[i]]) for i in range(M) if int(part_id[cands[i]]) == p]
                    if p_vars:
                        model.Add(sum(p_vars) >= need)
                    else:
                        model.Add(0 >= need)

        model.Maximize(sum(x[i] * int(weights[cands[i]]) for i in range(M)))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = float(time_per_round)
        solver.parameters.num_search_workers = 4
        solver.parameters.linearization_level = int(linearization_level)
        solver.parameters.random_seed = int(seed + rd * 131)
        status = solver.Solve(model)
        if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            chosen = [int(cands[i]) for i in range(M) if solver.Value(x[i]) == 1]
            S_new = np.concatenate([S_keep, np.array(chosen, dtype=np.int32)])
            # Accept if strictly fewer conflicts OR zero-conflict with larger total weight!
            new_w = int(np.sum(weights[S_new]))
            old_w = int(np.sum(weights[S_cur]))
            if cur_e > 0 or new_w >= old_w:
                S_cur = np.unique(S_new)
                cur_e = 0
    final_e, _ = count_conflicts(S_cur)
    return final_e, S_cur


def calibrate_on_c7_5() -> None:
    log("\n=== Calibrating Exact Detailed-Balance SA vs Tabu Dislocation-Glide on Plain C_7^5 ===")
    lib = load_lib(n_threads=6)
    rp, ci, coords = build_cayley_z7_5_csr(None)
    part_id = np.zeros(16807, dtype=np.int32)

    for target_k, steps in [(350, 8_000_000), (360, 12_000_000), (367, 15_000_000)]:
        t0 = time.time()
        best_e, S_found = run_fixed_tuple_sa(
            lib, 16807, rp, ci, part_id, [0], [16807], [target_k],
            n_restarts=6, steps_per_restart=steps,
            T_start=0.80, T_end=0.05, n_cycles=1,
            local_slide_prob=0.65, bucket_prob=0.35,
            base_seed=302600 + target_k,
        )
        dt = time.time() - t0
        bad_csr = lib.verify_independent_set_csr(i32p(rp), i32p(ci), i32p(S_found), len(S_found))
        log(f"[Calib Detailed-Balance SA C_7^5 K={target_k}] best_E={best_e} (K-E={target_k-best_e}) in {dt:.2f}s | verify={bad_csr}")

    for target_k, iters in [(350, 150_000), (360, 250_000), (367, 400_000)]:
        t0 = time.time()
        best_e, S_found = run_fixed_tuple_tabu(
            lib, 16807, rp, ci, part_id, [0], [16807], [target_k],
            n_restarts=6, iters_per_restart=iters,
            tabu_base=14, kick_patience=25_000,
            base_seed=402600 + target_k,
        )
        dt = time.time() - t0
        bad_csr = lib.verify_independent_set_csr(i32p(rp), i32p(ci), i32p(S_found), len(S_found))
        log(f"[Calib TabuMIS C_7^5 K={target_k}] best_E={best_e} (K-E={target_k-best_e}) in {dt:.2f}s | verify={bad_csr}")


if __name__ == "__main__":
    calibrate_on_c7_5()
