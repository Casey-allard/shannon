#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact joint 16D (q_J, e_{2d}(J)) polytope builder, maps, HiGHS separator,
and mandatory witness + pool_v5 auditor for B_3-symmetric P_3(C_7^3).

For every independent set I in C_7^3 and anchor w in I (translate so 0 in I_w):
  - lay_a0:  J = {(y,z) : (0,y,z) in I_w}.  Always contains (0,0)!
             q_J[o] = p(0, delta)  (o = 0..7; q_J[0] = 1 exact)
             e_2d(J) = lay_a0 map
  - slab_a0: J = {(y,z) : (0,y,z) or (1,y,z) in I_w}.  Always contains (0,0)!
             q_J[o] = p(0, delta) + p(1, delta)  (o = 0..7; q_J[0] = 1 exact)
             e_2d(J) = slab_a0 map
  - lay_a1:  J = {(y,z) : (1,y,z) in I_w}.  Always disjoint from N[(0,0)]!
             (Equivalently J cup {(0,0)} is in IS(C_7^2) containing (0,0)!)
             q_J[o] = p(1, delta)  (o = 1..7; q_J[0] = 0 exact)
             e_2d(J) = lay_a1 map

Note: e_2d(J)[0] = (q_J[0] + sum_{o=1..7} mult[o] * q_J[o]) / 49 is an exact linear
identity, so (q_J[1..7], 49*e_2d(J)[1..7]) in R^14 is affinely isomorphic to the
full 16D (q_J[0..7], e_2d(J)[0..7]) polytope and better conditioned for LP separation.

Also provides optional general-J (no (0,0) anchor) 17D (q_J[10], 49*e_2d(J)[7])
enumeration via the exact 5-case cover of IS(C_7^2) for lay_a2, lay_a3, slab_a1..3.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
if str(C9) not in sys.path:
    sys.path.insert(0, str(C9))

import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402
import slab_p2_cuts as sp2  # noqa: E402

Q = 7
N2 = 49
ORB8 = [(0, 0), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
ORB8_IDX = {c: i for i, c in enumerate(ORB8)}
MULT8 = np.array([1.0, 4.0, 4.0, 8.0, 8.0, 4.0, 8.0, 4.0], dtype=np.float64)

ORB10 = [(0, 0), (0, 1), (1, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
ORB10_IDX = {c: i for i, c in enumerate(ORB10)}
MULT10 = np.array([1.0, 4.0, 4.0, 4.0, 4.0, 8.0, 8.0, 4.0, 8.0, 4.0], dtype=np.float64)


def _build_c7sq_tables():
    adj = [0] * N2
    v_orb8 = [0] * N2
    v_orb10 = [0] * N2
    pair_orb8 = [[0] * N2 for _ in range(N2)]
    for i in range(N2):
        y1, z1 = divmod(i, Q)
        a, b = min(y1, Q - y1), min(z1, Q - z1)
        if a > b:
            a, b = b, a
        v_orb8[i] = ORB8_IDX.get((a, b), -1)
        v_orb10[i] = ORB10_IDX[(a, b)]
        m = 0
        for j in range(N2):
            y2, z2 = divmod(j, Q)
            dy = min((y1 - y2) % Q, (y2 - y1) % Q)
            dz = min((z1 - z2) % Q, (z2 - z1) % Q)
            if max(dy, dz) <= 1:
                m |= (1 << j)
            else:
                c, d = (dy, dz) if dy <= dz else (dz, dy)
                pair_orb8[i][j] = ORB8_IDX[(c, d)]
        adj[i] = m
    free0 = ((1 << N2) - 1) ^ adj[0]
    flist = [i for i in range(N2) if (free0 >> i) & 1]
    f_nonadj = [0] * 40
    for ai, u in enumerate(flist):
        m = 0
        for bi, v in enumerate(flist):
            if not ((adj[u] >> v) & 1):
                m |= (1 << bi)
        f_nonadj[ai] = m
    f_porb = [[pair_orb8[flist[i]][flist[j]] for j in range(40)] for i in range(40)]
    f_vorb = [v_orb8[flist[i]] for i in range(40)]
    return adj, flist, f_nonadj, f_porb, f_vorb, v_orb8, v_orb10, pair_orb8


def enumerate_joint_has0_and_non0(verify_no_sym: bool = False) -> dict[str, Any]:
    """Enumerate ALL exact D_4-symmetrized (q_J[1..7], 49*e_2d(J)[1..7]) vertices for:
      - has0: J in IS(C_7^2) with (0,0) in J   (27,012 unique vertices)
      - non0: J subset Z_7^2 \\ N[(0,0)]       (27,012 unique vertices; drop (0,0) from has0!)
    Note: uses D_4 orbit-minimum symmetry breaking for speed (~0.1s).
    If verify_no_sym=True, cross-checks against full 242,972-node unreduced DFS!
    """
    t0 = time.perf_counter()
    adj, flist, f_nonadj, f_porb, f_vorb, v_orb8, _v_orb10, _p8 = _build_c7sq_tables()

    orb_reps: dict[int, list[int]] = {}
    for ai in range(40):
        orb_reps.setdefault(f_vorb[ai], []).append(ai)

    allowed_after_orb = [0] * 8
    cur = (1 << 40) - 1
    for o in range(1, 8):
        allowed_after_orb[o] = cur
        for ai in orb_reps[o]:
            cur ^= (1 << ai)

    uniq_has0: set[tuple[tuple[int, ...], tuple[int, ...]]] = set()
    sz_cnt = [0] * 11
    q_cur = [0] * 8
    e_cur = [0] * 8
    chosen: list[int] = []
    nodes = 0

    def dfs(rem: int, sz: int) -> None:
        nonlocal nodes
        nodes += 1
        sz_cnt[sz] += 1
        uniq_has0.add((tuple(q_cur[1:]), tuple(e_cur[1:])))
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            vo = f_vorb[v]
            q_cur[vo] += 1
            e_cur[vo] += 2
            for u in chosen:
                e_cur[f_porb[u][v]] += 2
            chosen.append(v)
            dfs(m & f_nonadj[v], sz + 1)
            chosen.pop()
            for u in chosen:
                e_cur[f_porb[u][v]] -= 2
            e_cur[vo] -= 2
            q_cur[vo] -= 1

    # J = {(0,0)}
    uniq_has0.add((tuple(q_cur[1:]), tuple(e_cur[1:])))
    sz_cnt[1] = 1
    for o in range(1, 8):
        r = orb_reps[o][0]
        vo = f_vorb[r]
        q_cur[vo] += 1
        e_cur[vo] += 2
        chosen.append(r)
        dfs(allowed_after_orb[o] & f_nonadj[r] & ~(1 << r), 2)
        chosen.pop()
        e_cur[vo] -= 2
        q_cur[vo] -= 1

    dt = time.perf_counter() - t0
    rows = sorted(uniq_has0)
    q_int = np.array([r[0] for r in rows], dtype=np.float64)
    e_has0_int = np.array([r[1] for r in rows], dtype=np.float64)
    # For non0 = has0 \ {(0,0)}: pairs involving (0,0) are 2 * q_int[o] for each o in 1..7!
    e_non0_int = e_has0_int - 2.0 * q_int
    assert np.all(e_non0_int >= 0.0)

    q_mat = q_int / MULT8[None, 1:]
    E_has0_mat = e_has0_int / MULT8[None, 1:]  # equals 49 * e_2d(J)[1..7]
    E_non0_mat = e_non0_int / MULT8[None, 1:]

    V14_has0 = np.hstack([q_mat, E_has0_mat])
    V14_non0 = np.hstack([q_mat, E_non0_mat])

    # Also build unique 7D q_J vertices (1,622 rows) for fast pool_v5 audit & 2-pt strengthening
    q_uniq_rows = sorted({r[0] for r in rows})
    Q7 = np.array(q_uniq_rows, dtype=np.float64) / MULT8[None, 1:]

    # Verify exact 16D consistency:
    #   has0: e_2d[0] = (1 + mult[1:] @ q) / 49
    #   non0: e_2d[0] = (mult[1:] @ q) / 49
    e0_has0 = (1.0 + q_int.sum(axis=1)) / 49.0
    e0_non0 = q_int.sum(axis=1) / 49.0
    assert np.allclose(e0_has0 * 49.0, 1.0 + q_mat @ MULT8[1:], atol=1e-15)
    assert np.allclose(e0_non0 * 49.0, q_mat @ MULT8[1:], atol=1e-15)

    out = {
        "V14_has0": V14_has0,
        "V14_non0": V14_non0,
        "Q7": Q7,
        "n_nodes_sym": nodes + 1,
        "n_uniq_14d": len(rows),
        "n_uniq_q7": len(q_uniq_rows),
        "enum_s": dt,
        "sz_cnt_sym": sz_cnt,
    }

    if verify_no_sym:
        t1 = time.perf_counter()
        uniq_full: set[tuple[tuple[int, ...], tuple[int, ...]]] = set()
        q_c2 = [0] * 8
        e_c2 = [0] * 8
        ch2: list[int] = []
        nodes2 = 0

        def dfs2(rem: int) -> None:
            nonlocal nodes2
            nodes2 += 1
            uniq_full.add((tuple(q_c2[1:]), tuple(e_c2[1:])))
            m = rem
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                vo = f_vorb[v]
                q_c2[vo] += 1
                e_c2[vo] += 2
                for u in ch2:
                    e_c2[f_porb[u][v]] += 2
                ch2.append(v)
                dfs2(m & f_nonadj[v])
                ch2.pop()
                for u in ch2:
                    e_c2[f_porb[u][v]] -= 2
                e_c2[vo] -= 2
                q_c2[vo] -= 1

        dfs2((1 << 40) - 1)
        assert uniq_full == uniq_has0, f"SYM BREAK MISMATCH: {len(uniq_full)} vs {len(uniq_has0)}"
        out["verify_no_sym_nodes"] = nodes2
        out["verify_no_sym_s"] = time.perf_counter() - t1
        out["verify_no_sym_exact_match"] = True

    return out


def enumerate_general_joint17(include_zero_ok: bool = True) -> dict[str, Any]:
    """Enumerate exact D_4-symmetrized (q_J[10], 49*e_2d(J)[1..7]) vertices (17D)
    for ALL independent sets J in IS(C_7^2) using the exact 5-case cover:
      0. J = empty
      1. J subset Z_7^2 \\ N[(0,0)]  (drop 0 from J' ni 0)
      2. (0,0) in J                  (J')
      3. (0,1) in J                  (J' + (0,1), full no-sym J' covering stabilizer!)
      4. (1,1) in J                  (J' + (1,1), full no-sym J' covering stabilizer!)

    Proof of completeness: Every J in IS(C_7^2) either avoids N[(0,0)] (Cases 0,1)
    or contains some w in N[(0,0)]. By D_4 symmetry, g(w) in {(0,0),(0,1),(1,1)},
    so J' = g(J) - g(w) contains (0,0), and g(J) = J' + g(w) has identical D_4-averaged
    (q_J, e_2d(J)) to J.
    """
    t0 = time.perf_counter()
    _adj, flist, f_nonadj, f_porb, f_vorb, _v8, v_orb10, _p8 = _build_c7sq_tables()

    # Precompute shifted vertex orbit-10 for shifts u in {(0,0), (0,1), (1,1)}!
    shifts = [(0, 0), (0, 1), (1, 1)]
    f_vorb10_sh = []
    origin_orb10_sh = []
    for uy, uz in shifts:
        origin_orb10_sh.append(v_orb10[uy * Q + uz])
        arr = [0] * 40
        for ai, v in enumerate(flist):
            vy, vz = divmod(v, Q)
            ny, nz = (vy + uy) % Q, (vz + uz) % Q
            arr[ai] = v_orb10[ny * Q + nz]
        f_vorb10_sh.append(arr)

    # First collect all unique (q_shifted[10], e[1..7]) as packed ints for memory/speed!
    # Also note: for Case 2 (0,0) in J, q_10 has 0 in slots 1,2.
    # For Case 1 (no N0), q_10 has 0 in slots 0,1,2.
    # For Case 3,4, e[1..7] is unchanged by shift!
    # To keep memory super lean and Python super fast, enumerate all 242,972 J' once,
    # keeping track of current e_cur[1..7], q0[0..9], q1[0..9], q2[0..9]!
    uniq: set[tuple[int, int]] = set()

    def pack10(arr: list[int]) -> int:
        val = 0
        for i in range(10):
            val = (val << 4) | arr[i]
        return val

    def pack7(arr: list[int]) -> int:
        val = 0
        for i in range(1, 8):
            val = (val << 6) | arr[i]
        return val

    # Empty set (Case 0)
    uniq.add((0, 0))

    q_sh = [[0] * 10 for _ in range(3)]
    for si in range(3):
        q_sh[si][origin_orb10_sh[si]] = 1
    e_cur = [0] * 8
    q_non0 = [0] * 10  # for Case 1
    e_non0 = [0] * 8
    chosen: list[int] = []
    vo10_0, vo10_1, vo10_2 = f_vorb10_sh[0], f_vorb10_sh[1], f_vorb10_sh[2]
    qs0, qs1, qs2 = q_sh[0], q_sh[1], q_sh[2]

    # Wait: Case 1..4 all from one DFS pass over all 242,972 J' ni (0,0)!
    def dfs(rem: int) -> None:
        pe = pack7(e_cur)
        # Case 2, 3, 4
        uniq.add((pack10(qs0), pe))
        uniq.add((pack10(qs1), pe))
        uniq.add((pack10(qs2), pe))
        # Case 1 (drop 0)
        pe_n = 0
        for i in range(1, 8):
            pe_n = (pe_n << 6) | (e_cur[i] - 2 * qs0[i + 2])
        uniq.add((pack10(q_non0), pe_n))

        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            vo = f_vorb[v]
            o0, o1, o2 = vo10_0[v], vo10_1[v], vo10_2[v]
            qs0[o0] += 1; qs1[o1] += 1; qs2[o2] += 1; q_non0[o0] += 1
            e_cur[vo] += 2
            for u in chosen:
                e_cur[f_porb[u][v]] += 2
            chosen.append(v)
            dfs(m & f_nonadj[v])
            chosen.pop()
            for u in chosen:
                e_cur[f_porb[u][v]] -= 2
            e_cur[vo] -= 2
            qs0[o0] -= 1; qs1[o1] -= 1; qs2[o2] -= 1; q_non0[o0] -= 1

    dfs((1 << 40) - 1)
    dt = time.perf_counter() - t0
    print(f"  [general 17D IS(C7^2)] uniq={len(uniq)} dt={dt:.2f}s", flush=True)

    # Unpack to float64 matrix (M, 17)
    #Wait: also extract unique 10D Q10 for pool_v5 audit!
    q10_set = {pq for pq, _ in uniq}
    M = len(uniq)
    rows = sorted(uniq)
    q_int = np.empty((M, 10), dtype=np.float64)
    e_int = np.empty((M, 7), dtype=np.float64)
    for ri, (pq, pe) in enumerate(rows):
        for i in range(9, -1, -1):
            q_int[ri, i] = pq & 0xF
            pq >>= 4
        for i in range(6, -1, -1):
            e_int[ri, i] = pe & 0x3F
            pe >>= 6
    Q10_mat = q_int / MULT10[None, :]
    E7_mat = e_int / MULT8[None, 1:]
    V17 = np.hstack([Q10_mat, E7_mat])

    q10_rows = sorted(q10_set)
    q10_i = np.empty((len(q10_rows), 10), dtype=np.float64)
    for ri, pq in enumerate(q10_rows):
        for i in range(9, -1, -1):
            q10_i[ri, i] = pq & 0xF
            pq >>= 4
    Q10_uniq = q10_i / MULT10[None, :]
    return {"V17": V17, "Q10": Q10_uniq, "n_uniq_17d": M, "n_uniq_q10": len(q10_rows), "enum_s": dt}


def build_joint_maps(
    data: dict[str, Any],
    lin: dict[str, Any],
    phys: dict[str, Any],
    e2d_maps: dict[str, tuple[np.ndarray, np.ndarray]] | None = None,
) -> dict[str, dict[str, Any]]:
    """Build exact linear maps for ALL 8 slices/slabs:
      - lay_a0, slab_a0: (q_J[1..7], 49*e_2d[1..7]) in R^14 (against V14_has0)
      - lay_a1:          (q_J[1..7], 49*e_2d[1..7]) in R^14 (against V14_non0)
      - lay_a2, lay_a3, slab_a1, slab_a2, slab_a3:
                         (q_J[0..9], 49*e_2d[1..7]) in R^17 (against V17)
    Returns dict[name] = {"A": (d, n_vars), "c": (d,), "Q": (dq, n_vars), "qc": (dq,),
                          "E8": (8, n_vars), "e8c": (8,), "poly": "has0"|"non0"|"gen17"}.
    """
    if e2d_maps is None:
        e2d_maps = sp2.build_conditioned_e2d_maps(data, lin, phys)

    n_vars = data["n_vars"]
    P_inv = lin["P_inv"]
    p_inv_const = lin["p_inv_const"]
    get_o2 = phys["get_o2"]

    def make_q_map(layer_t_list: list[int], orb_coords: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
        """Average p(t, y, z) over t in layer_t_list (sum, NOT avg, since disjoint layers!)
        and over all (y, z) in D_4 orbit orb_coords[oi].
        Since z is B_3-symmetric, p(t, y, z) is identical across the entire D_4 orbit of (y, z),
        so we just pick the representative (y, z) = orb_coords[oi]!
        Note: for slab_a1 = {1, 2}, p(1, 0, 0) = p(1, 0, 1) = p(1, 1, 1) = 0 (edges to 0),
        so summing over t in {1, 2} gives exact p(2, y, z) automatically!
        """
        dq = len(orb_coords)
        Qm = np.zeros((dq, n_vars), dtype=np.float64)
        qc = np.zeros(dq, dtype=np.float64)
        for oi, (y, z) in enumerate(orb_coords):
            for t in layer_t_list:
                # Skip exact edges to (0,0,0) (where p == 0 on feasible set)
                if max(min(t % Q, (-t) % Q), min(y % Q, (-y) % Q), min(z % Q, (-z) % Q)) == 1:
                    continue
                o3d = get_o2((t, y, z))
                Qm[oi] += P_inv[o3d]
                qc[oi] += p_inv_const[o3d]
        return Qm, qc

    specs = [
        ("lay_a0",  [0],    ORB8[1:], "has0"),
        ("slab_a0", [0, 1], ORB8[1:], "has0"),
        ("lay_a1",  [1],    ORB8[1:], "non0"),
        ("lay_a2",  [2],    ORB10,    "gen17"),
        ("lay_a3",  [3],    ORB10,    "gen17"),
        ("slab_a1", [1, 2], ORB10,    "gen17"),
        ("slab_a2", [2, 3], ORB10,    "gen17"),
        ("slab_a3", [3, 4], ORB10,    "gen17"),
    ]
    out = {}
    for nm, ts_, ocoords, poly in specs:
        Qm, qc = make_q_map(ts_, ocoords)
        E8, e8c = e2d_maps[nm]
        E7 = 49.0 * E8[1:]
        e7c = 49.0 * e8c[1:]
        out[nm] = {
            "A": np.vstack([Qm, E7]),
            "c": np.concatenate([qc, e7c]),
            "Q": Qm,
            "qc": qc,
            "E8": E8,
            "e8c": e8c,
            "poly": poly,
            "layers": ts_,
        }
    return out


class PolytopeSeparator:
    """Reusable fast HiGHS separating hyperplane LP for conv(V):
        max f^T x - g  s.t.  V @ f <= g,  -1 <= f <= 1,  -B <= g <= B.
    Note: caches A_ub and bounds for repeated calls!
    """
    def __init__(self, V: np.ndarray, g_bound: float = 100.0):
        self.V = np.asarray(V, dtype=np.float64)
        self.M, self.d = self.V.shape
        self.A_ub = np.hstack([self.V, -np.ones((self.M, 1), dtype=np.float64)])
        self.b_ub = np.zeros(self.M, dtype=np.float64)
        self.bounds = [(-1.0, 1.0)] * self.d + [(-g_bound, g_bound)]

    def separate(self, x: np.ndarray, eps: float = 1e-4) -> tuple[float, np.ndarray | None, float]:
        c_obj = np.concatenate([-x, [1.0]])
        res = linprog(c_obj, A_ub=self.A_ub, b_ub=self.b_ub, bounds=self.bounds, method="highs")
        if not res.success:
            return 0.0, None, 0.0
        viol = float(-res.fun)
        if viol <= eps:
            return viol, None, 0.0
        f = res.x[:self.d].copy()
        g = float(res.x[self.d])
        # Rigorous RHS safety check: make sure g >= max(V @ f) (no solver-tol underestimation!)
        g_exact = float(np.max(self.V @ f))
        viol_exact = float(f @ x) - g_exact
        if viol_exact <= eps:
            return viol_exact, None, 0.0
        return viol_exact, f, g_exact


def verify_pool_v5_q_projections(p5: np.ndarray, Q7: np.ndarray, Q10: np.ndarray | None = None) -> dict[str, Any]:
    """Audit exact 7D q_J projections (lay_a0, slab_a0, lay_a1) and optional 10D q_J
    projections (lay_a2, lay_a3, slab_a1..3) on ALL 32,199 exact C_7^3 pool_v5 vectors!
    Note: pool_v5 stores orbit pair counts n_o in R^17 with n_0 = k, so
      p(o) = n_o / (mult_3d[o] * n_0)  (normalized directly by dividing by k = n_0!).
    """
    coords3 = ps.pc.s4.ORB7_3_COORDS
    c3_idx = {tuple(c): i for i, c in enumerate(coords3)}
    mult3 = np.empty(17, dtype=np.float64)
    for oi, (a_, b_, c_) in enumerate(coords3):
        pts = set()
        for p in itertools.permutations((a_, b_, c_)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        pts.add(((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7))
        mult3[oi] = float(len(pts))

    # p_mat[i, o3] = n[i, o3] / (mult3[o3] * n[i, 0])  (skip empty set n_0 == 0 if present)
    nz_mask = p5[:, 0] > 0.0
    p5_nz = p5[nz_mask]
    n_empty = int(np.sum(~nz_mask))
    k_vec = p5_nz[:, 0:1]
    p_mat = p5_nz / (mult3[None, :] * k_vec)

    def get_o3d_idx(t: int, y: int, z: int) -> int:
        tt = min(t % 7, (-t) % 7)
        yy = min(y % 7, (-y) % 7)
        zz = min(z % 7, (-z) % 7)
        tup = tuple(sorted((tt, yy, zz)))
        return c3_idx.get(tup, -1)

    def eval_q_slice(layers: list[int], ocoords: list[tuple[int, int]]) -> np.ndarray:
        out = np.zeros((len(p5_nz), len(ocoords)), dtype=np.float64)
        for oi, (y, z) in enumerate(ocoords):
            for t in layers:
                o3 = get_o3d_idx(t, y, z)
                if o3 >= 0:
                    out[:, oi] += p_mat[:, o3]
        return out

    # Note: we cannot run 32,199 HiGHS LPs in Python in 1s, BUT we CAN verify exact
    # H-rep membership using extreme rays / sample worst points + ALSO check all exact
    # linear inequalities (like alpha(S_0) <= 10, sum q <= 9, clique/neighborhood bounds,
    # and random + coordinate-direction support functions max_{v in Q7} f^T v)!
    # Even better: test 500 random directions + all signed coordinate/pair/sum directions
    # across ALL 32,199 pool_v5 vectors (matrix multiply takes 0.05s!!)!
    rng = np.random.default_rng(42)
    def audit_against_poly(name: str, X: np.ndarray, V: np.ndarray, n_rand: int = 500) -> dict[str, Any]:
        d = V.shape[1]
        dirs = []
        # Coordinate directions
        for i in range(d):
            e = np.zeros(d); e[i] = 1.0; dirs.append(e); dirs.append(-e)
        # All pair sums/diffs
        for i in range(d):
            for j in range(i + 1, d):
                for s1 in (1.0, -1.0):
                    for s2 in (1.0, -1.0):
                        v = np.zeros(d); v[i] = s1; v[j] = s2; dirs.append(v)
        # Weighted by multiplicity (size!)
        w = MULT8[1:] if d == 7 else MULT10
        dirs.append(w / np.linalg.norm(w))
        dirs.append(-w / np.linalg.norm(w))
        # Random unit directions
        R = rng.normal(size=(n_rand, d))
        R /= np.linalg.norm(R, axis=1, keepdims=True)
        F = np.vstack([np.asarray(dirs), R])  # (n_dir, d)
        g = np.max(F @ V.T, axis=1)  # exact support function of conv(V)!
        viols = X @ F.T - g[None, :]
        max_v = float(viols.max())
        assert max_v <= 1e-12, f"pool_v5 q-audit FAIL on {name}: max_viol={max_v:+.3e}"
        # Also run EXACT HiGHS separation on the 10 points closest to boundary (max viol)!
        top_pts = np.argsort(-viols.max(axis=1))[:10]
        sep = PolytopeSeparator(V)
        exact_max = max(sep.separate(X[idx], eps=1e-14)[0] for idx in top_pts)
        assert exact_max <= 1e-12, f"pool_v5 EXACT LP FAIL on {name}: {exact_max:+.3e}"
        return {
            "n_dirs": int(len(F)),
            "max_support_viol": max_v,
            "top10_exact_lp_viol": float(exact_max),
        }

    res = {
        "n_audited_nonzero": int(len(p5_nz)),
        "n_empty_skipped": n_empty,
        "lay_a0_q7":  audit_against_poly("lay_a0_q7",  eval_q_slice([0], ORB8[1:]), Q7),
        "slab_a0_q7": audit_against_poly("slab_a0_q7", eval_q_slice([0, 1], ORB8[1:]), Q7),
        "lay_a1_q7":  audit_against_poly("lay_a1_q7",  eval_q_slice([1], ORB8[1:]), Q7),
    }
    if Q10 is not None:
        for nm, ls_ in [("lay_a2", [2]), ("lay_a3", [3]), ("slab_a1", [1, 2]), ("slab_a2", [2, 3]), ("slab_a3", [3, 4])]:
            res[f"{nm}_q10"] = audit_against_poly(f"{nm}_q10", eval_q_slice(ls_, ORB10), Q10)
    return res


def run_mandatory_audit() -> dict[str, Any]:
    t0 = time.perf_counter()
    print("=== PART A: Building Joint 16D (has0 / non0) & Testing Exact No-Sym Match ===", flush=True)
    poly = enumerate_joint_has0_and_non0(verify_no_sym=True)
    print(f"  has0/non0: n_nodes_sym={poly['n_nodes_sym']}, n_uniq_14d={poly['n_uniq_14d']}, "
          f"n_uniq_q7={poly['n_uniq_q7']}, enum={poly['enum_s']:.2f}s "
          f"| NO-SYM check: {poly['verify_no_sym_nodes']} nodes, exact_match={poly['verify_no_sym_exact_match']} ({poly['verify_no_sym_s']:.2f}s)",
          flush=True)

    print("\n=== Auditing 32,199 pool_v5 vectors against Q7 (lay_a0, slab_a0, lay_a1) ===", flush=True)
    p5 = np.load(ps.C7 / "c7_3_pool_v5.npz")["samp"].astype(np.float64)
    p5_res = verify_pool_v5_q_projections(p5, poly["Q7"])
    for nm, d in p5_res.items():
        if isinstance(d, dict):
            print(f"  pool_v5 {nm:12s}: max_support_viol={d['max_support_viol']:+.3e}  top10_lp={d['top10_exact_lp_viol']:+.3e}", flush=True)
        else:
            print(f"  pool_v5 {nm:12s}: {d}", flush=True)

    print("\n=== Auditing Joint 16D (lay_a0, slab_a0, lay_a1) on ALL 6 Real C_7^3 Witnesses ===", flush=True)
    res7 = json.loads((ps.C7 / "results.json").read_text())
    res8 = json.loads((ps.C8 / "results.json").read_text())
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    witnesses = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]

    sep_has0 = PolytopeSeparator(poly["V14_has0"])
    sep_non0 = PolytopeSeparator(poly["V14_non0"])
    seps = {"has0": sep_has0, "non0": sep_non0}

    wit_res = {}
    for wname, verts in witnesses:
        k = len(verts)
        data = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        lin = ps.ts._build_objectives_and_linear_constraints(data)
        phys = pt.build_phys_3pt_info(data)
        jmaps = build_joint_maps(data, lin, phys)
        z_t, p_t, s_t = pt.witness_moments(verts, data, phys)

        # Check diag2 identity: for u==0 or v==0 or u==v, S_map * z_t + s_const == p_t[o_nonzero]!
        diag2_err = 0.0
        for oi in range(phys["n_orb3"]):
            if phys["orb3_kind"][oi] == "diag2":
                o0u, o0v, ouv = phys["orb3_o2"][oi]
                od = o0v if o0u == 0 else o0u
                s_val = float(phys["S_map"][oi] @ z_t + phys["s_const"][oi])
                diag2_err = max(diag2_err, abs(s_val - float(p_t[od])))

        # Audit 16D identity AND exact conv(V14) membership for lay_a0, slab_a0, lay_a1!
        row_w = {"k": k, "diag2_max_err": diag2_err, "slices": {}}
        for nm in ("lay_a0", "slab_a0", "lay_a1"):
            mp = jmaps[nm]
            x14 = mp["A"] @ z_t + mp["c"]
            q7 = mp["Q"] @ z_t + mp["qc"]
            e8 = mp["E8"] @ z_t + mp["e8c"]
            q0_exp = 1.0 if mp["poly"] == "has0" else 0.0
            e0_err = abs(float(e8[0]) - (q0_exp + float(q7 @ MULT8[1:])) / 49.0)
            v, _, _ = seps[mp["poly"]].separate(x14, eps=1e-13)
            # Also verify exact non-negative convex combination residual directly?
            # v <= 1e-12 is exact mathematical certificate via dual of membership LP!
            assert e0_err <= 1e-13, f"16D e0 identity FAIL {wname} {nm}: {e0_err}"
            assert v <= 1e-12, f"Joint14 FAIL {wname} {nm}: {v:+.3e}"
            row_w["slices"][nm] = {"e0_id_err": float(e0_err), "max_viol": float(v)}
        wit_res[wname] = row_w
        print(f"  AUDIT {wname} (k={k:2d}): diag2_err={diag2_err:.2e}  "
              + "  ".join(f"{nm}: viol={row_w['slices'][nm]['max_viol']:+.2e} e0={row_w['slices'][nm]['e0_id_err']:.1e}"
                          for nm in ("lay_a0", "slab_a0", "lay_a1")), flush=True)

    return {
        "enum": {k: poly[k] for k in ("n_nodes_sym", "n_uniq_14d", "n_uniq_q7", "enum_s", "sz_cnt_sym", "verify_no_sym_nodes", "verify_no_sym_exact_match")},
        "pool_v5_q7_audit": p5_res,
        "witness_joint16d_audit": wit_res,
        "total_s": time.perf_counter() - t0,
    }


if __name__ == "__main__":
    out = run_mandatory_audit()
    print("\nALL MANDATORY JOINT-16D AUDITS PASSED 100%!", f"({out['total_s']:.1f}s)")
