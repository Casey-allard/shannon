#!/usr/bin/env python3
r"""
Gen 23 Phase B Oracle Probe — Track Spectrum Part 1 (`gen23/oracle/probe_spectrum_g23_s1.py`)

Target `G23-S1` (`#405`, `gen23/spectrum/gen23_spectrum_report.md` §4):
  1. `117,649`-Vert G_4^{\boxtimes 2} Retention Law (`cn=1` vs `cn=3`):
     - `oid=16` (`(2,2,5,5)`, `cn=1`, `sz=6`): symmetric both-axes `K2=7` (`210` symmetric `7x7` blocks, ZST dual!),
       verifying exploratory `3055.2040` (`75.9%` retention over theta'=3056.7256).
     - `oid=2` (`(0,0,2,5)`, `cn=3`, `sz=12`): 1-copy `K1=7` -> 2-copy pure-axis `K2=7` (`400` `7x7` blocks, ZST dual!)
       mapping exact 1-copy -> 2-copy `Las_2^+`-over-theta' retention as `cn` increases from `1` to `3`.
  2. Mixed Edge-Nonedge Rows `{(0,0), (r, e)}` on `G_3^{\boxtimes 2}` (`N = 2,401` verts, `0%` Schrijver drop!):
     - 100% exact Clarabel + ZST dual certificate comparing:
       (a) 1-copy `Las_2^+(G_3)` (`K1=4`, `oid=4`),
       (b) 2-copy pure-axis `{(0,0), (r, 0)}` (`K2=4`),
       (c) 2-copy both-axes `{(0,0), (r, 0), (0, r)}` (`K2=7`),
       (d) 2-copy pure-mixed `{(0,0), (r, e) : e in E(G_3)}` (`K2=19`, `3*6=18` mixed pairs!),
       (e) 2-copy `axis + mixed` `{(0,0), (r, 0), (r, e)}` (`K2=22`)!
  3. Exact Mixed-Edge Cross-Term Structure on `5,764,801`-Vert `G_5^{\boxtimes 2}`:
     - Exact edge-adjacency graph `G_5[E(G_5)]` across all `34` edges (`9` orbits): counts non-adjacent edge pairs
       `e' !~ e` allowing `y_3({(0,0), (r, e), (r, e')}) > 0` and max independent set of edges `alpha(G_5[E(G_5)])`,
       compared directly against `G_3[E(G_3)]` (`6` edges)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s1.py
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import clarabel
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_spectrum_g23_s1_results.json"
SQRT2 = math.sqrt(2.0)


def solve_las2_clarabel(nv: int, w: np.ndarray, K: int, M_blocks: List[sp.csc_matrix], tol: float = 1e-7):
    """Exact direct Clarabel conic solver + independent PSD-projected Zero-Solver-Trust (ZST) dual UB!"""
    nb = len(M_blocks)
    n_tri = K * (K + 1) // 2
    P = sp.csc_matrix((nv, nv))
    q = -w.astype(float)
    A_eq = sp.csc_matrix(([1.0], ([0], [0])), shape=(1, nv))
    A_nn = -sp.eye(nv, format="csc")
    A_psd = sp.vstack([-M for M in M_blocks], format="csc")
    A_all = sp.vstack([A_eq, A_nn, A_psd], format="csc")
    b_all = np.zeros(1 + nv + nb * n_tri, dtype=float)
    b_all[0] = 1.0
    cones = [clarabel.ZeroConeT(1), clarabel.NonnegativeConeT(nv)] + [clarabel.PSDTriangleConeT(K) for _ in range(nb)]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = 200
    solver = clarabel.DefaultSolver(P, q, A_all, b_all, cones, settings)
    sol = solver.solve()
    x = np.array(sol.x, dtype=float)
    z = np.array(sol.z, dtype=float)
    val = float(w @ x)

    # Independent ZST dual certificate: project each K x K dual block onto PSD cone and check slack!
    y_psd = z[1 + nv:]
    s_acc = np.zeros(nv, dtype=float)
    for bi in range(nb):
        zv = y_psd[bi * n_tri:(bi + 1) * n_tri]
        Z = np.zeros((K, K), dtype=float)
        idx = 0
        for j in range(K):
            for i in range(j + 1):
                Z[i, j] = Z[j, i] = zv[idx] if i == j else zv[idx] / SQRT2
                idx += 1
        ev, U = np.linalg.eigh(Z)
        ev = np.maximum(ev, 0.0)
        Zp = (U * ev[None, :]) @ U.T
        zv_p = np.empty(n_tri, dtype=float)
        idx = 0
        for j in range(K):
            for i in range(j + 1):
                zv_p[idx] = Zp[i, j] if i == j else Zp[i, j] * SQRT2
                idx += 1
        s_acc += np.asarray(M_blocks[bi].T @ zv_p).ravel()
    # Exact dual: z_0 e_0 - z_nn - sum_b M_b^T Z_b - w = 0 (Z_b >= 0, z_nn >= 0)
    # => for all x >= 0 with x_0 = 1 and M_b x >= 0:
    #    w^T x <= (w_0 + s_acc[0]) + sum_{i>=1} max(0, w_i + s_acc[i]) * x_i!
    slack_other = w[1:] + s_acc[1:]
    max_slack = float(np.max(np.maximum(slack_other, 0.0)))
    # Safe ZST upper bound using sum_{i>=1} w_i x_i <= N_total (bound each x_i <= 1 since y_S <= y_0 = 1!)
    ub_zst = float(w[0] + s_acc[0]) + float(np.sum(np.maximum(slack_other, 0.0)))
    return val, ub_zst, max_slack, str(sol.status)


# ==============================================================================
# PART 1: G_3^{x2} (N = 2,401) Exact Mixed-Pair {(0,0), (r, e)} Survival Test
# ==============================================================================

def run_g3_mixed_rows() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [G23-S1 Part 1] G_3^{x2} (2,401 verts, 0% Schrijver drop): Axis vs Mixed (r, e) Las_2^+ ===")
    pts3 = [(a, b) for a in range(7) for b in range(7)]
    V3 = np.array([(a, b, (-a - b) % 7) for a, b in pts3], dtype=np.int32)
    N1 = 49
    is_e1 = np.any(V3 != 0, axis=1) & np.all((V3 == 0) | (V3 == 1) | (V3 == 6), axis=1)
    is_e1_or_0 = is_e1.copy(); is_e1_or_0[0] = True
    p3_arr = np.array(pts3, dtype=np.int32)
    v3_to_i = {tuple(int(x) for x in V3[i]): i for i in range(N1)}
    auts3 = [(pm, sg) for pm in itertools.permutations(range(3)) for sg in (1, -1)]
    grp3 = np.empty((12, N1), dtype=np.int32)
    for gi, (pm, sg) in enumerate(auts3):
        for i in range(N1):
            grp3[gi, i] = v3_to_i[tuple((sg * int(V3[i, pm[k]])) % 7 for k in range(3))]

    o1_id = np.full(N1, -1, dtype=np.int32); o1_list: List[List[int]] = []
    for i in range(N1):
        if o1_id[i] >= 0:
            continue
        oid = len(o1_list)
        orb = sorted(set(int(grp3[gi, i]) for gi in range(12)))
        for j in orb:
            o1_id[j] = oid
        o1_list.append(orb)
    C1 = len(o1_list)
    assert C1 == 8
    e1_verts = [i for i in range(N1) if is_e1[i]]
    assert len(e1_verts) == 6
    e1_orbs = {int(o1_id[i]) for i in range(N1) if is_e1_or_0[i]}

    diff1 = np.empty((N1, N1), dtype=np.int32)
    sum1 = np.empty((N1, N1), dtype=np.int32)
    for i in range(N1):
        d = (p3_arr[i] - p3_arr) % 7; diff1[i] = d[:, 0] * 7 + d[:, 1]
        s = (p3_arr[i] + p3_arr) % 7; sum1[i] = s[:, 0] * 7 + s[:, 1]

    # Characters chi1_reps (8 dual orbits)
    chi1_reps = []; seen_c = set()
    for a, b in pts3:
        if (a, b) in seen_c:
            continue
        cv = np.array([a, b, 0], dtype=int)
        oc = set()
        for pm, sg in auts3:
            cp_v = np.zeros(3, dtype=int)
            for k in range(3):
                cp_v[pm[k]] = (sg * cv[k]) % 7
            cp_v = (cp_v - cp_v[2]) % 7
            oc.add((int(cp_v[0]), int(cp_v[1])))
        chi1_reps.append(cv); seen_c |= oc
    chi1_arr = np.array(chi1_reps, dtype=np.int32)
    assert len(chi1_arr) == 8
    ph1 = np.exp(2j * math.pi * ((chi1_arr @ V3.T) % 7) / 7.0)
    F1 = np.zeros((8, 8))
    for oi, orb in enumerate(o1_list):
        F1[:, oi] = np.sum(ph1[:, orb].real, axis=1)
    sz1 = np.array([len(o) for o in o1_list], dtype=float)
    free1 = [o for o in range(1, 8) if o not in e1_orbs]
    th1 = 1.0 - float(opt.linprog(-sz1[free1], A_ub=-F1[1:, free1], b_ub=F1[1:, 0], bounds=(None, None), method="highs").fun)
    thp1 = 1.0 - float(opt.linprog(-sz1[free1], A_ub=-F1[1:, free1], b_ub=F1[1:, 0], bounds=(0, None), method="highs").fun)
    assert abs(th1 - thp1) < 1e-7

    # Canonicalizer for G_3^{x2} under Z_7^4 + (Aut(G_3) x Aut(G_3)) [no swap if asymmetric rows, or WITH swap if symmetric!]
    _c1_cache: Dict[Tuple[int, ...], Tuple[int, ...]] = {}
    def min_grp3_tuple(t: Tuple[int, ...]) -> Tuple[int, ...]:
        res = _c1_cache.get(t)
        if res is not None:
            return res
        if len(t) == 0:
            res = ()
        elif len(t) == 1:
            res = (int(o1_list[o1_id[t[0]]][0]),)
        else:
            res = min(map(tuple, grp3[:, list(t)].tolist()))
        _c1_cache[t] = res
        return res

    def canon2_swap(S):
        sl = list(S); best = None
        for anc_a, anc_b in sl:
            nz = [(int(diff1[x[0], anc_a]), int(diff1[x[1], anc_b])) for x in sl if (x[0], x[1]) != (anc_a, anc_b)]
            if not nz:
                return ((), ())
            for rp in itertools.permutations(nz):
                ba = min_grp3_tuple(tuple(x[0] for x in rp))
                bb = min_grp3_tuple(tuple(x[1] for x in rp))
                key = (ba, bb) if ba <= bb else (bb, ba)
                if best is None or key < best:
                    best = key
        return best

    def is_edge2(a: int, b: int) -> bool:
        return (a != 0 or b != 0) and bool(is_e1_or_0[a] and is_e1_or_0[b])

    mids1 = {v: int(v3_to_i[tuple((4 * int(V3[v, k])) % 7 for k in range(3))]) for v in range(N1)}

    # Tight non-edge orbit oid=4 (size 6 -> 3 half-pairs)
    chosen1 = []; seen1 = set()
    for r in o1_list[4]:
        if r in seen1:
            continue
        chosen1.append(r); seen1.add(r); seen1.add(int(diff1[0, r]))
    assert len(chosen1) == 3

    # Also build exact Stab(r_0) character reps (17 reps covering ALL 49 chars of G_3 up to Stab(r_0)!)
    r0 = chosen1[0]
    stab_r0 = [gi for gi in range(12) if int(grp3[gi, r0]) in (r0, int(diff1[0, r0]))]
    chi_r0_reps = []; seen_r0 = set()
    for a, b in pts3:
        if (a, b) in seen_r0:
            continue
        cv = np.array([a, b, 0], dtype=int)
        oc = set()
        for gi in stab_r0:
            pm, sg = auts3[gi]
            cp_v = np.zeros(3, dtype=int)
            for k in range(3):
                cp_v[pm[k]] = (sg * cv[k]) % 7
            cp_v = (cp_v - cp_v[2]) % 7
            oc.add((int(cp_v[0]), int(cp_v[1])))
        chi_r0_reps.append(cv); seen_r0 |= oc
    chi_r0_arr = np.array(chi_r0_reps, dtype=np.int32)
    ph1_r0 = np.exp(2j * math.pi * ((chi_r0_arr @ V3.T) % 7) / 7.0)
    F1_r0 = np.zeros((len(chi_r0_arr), 8))
    for oi, orb in enumerate(o1_list):
        F1_r0[:, oi] = np.sum(ph1_r0[:, orb].real, axis=1)

    # 1-copy G_3 Las_2^+ (K1=4)
    def solve_g3_1copy() -> Tuple[float, float]:
        row_s = [(0,)] + [(0, r) for r in chosen1]
        vm = {(): 0}
        vo = [0] * C1
        for oi in range(1, C1):
            vo[oi] = -1 if is_e1[o1_list[oi][0]] else vm.setdefault((int(o1_list[oi][0]),), len(vm))
        def c1(S):
            sl = list(S); best = None
            for anc in sl:
                nz = [int(diff1[x, anc]) for x in sl if x != anc]
                k = min(map(tuple, np.sort(grp3[:, nz], axis=1).tolist())) if nz else ()
                if best is None or k < best:
                    best = k
            return best
        et = {}
        for i in range(4):
            for j in range(i, 4):
                if i == 0 and j == 0:
                    continue
                t = {}
                for g in range(N1):
                    U = tuple(sorted(set(row_s[i]) | {int(sum1[x, g]) for x in row_s[j]}))
                    if any(is_e1[diff1[U[a], U[b]]] for a in range(len(U)) for b in range(a + 1, len(U))):
                        continue
                    t[g] = vm.setdefault(c1(U), len(vm))
                et[(i, j)] = t
        nv = len(vm); ml = [0] + [mids1[r] for r in chosen1]; nt = 10
        Mb = []
        for ci in range(8):
            rr, cc, vv = [], [], []
            for oi in range(C1):
                if vo[oi] >= 0:
                    rr.append(0); cc.append(vo[oi]); vv.append(F1[ci, oi])
            for i in range(4):
                for j in range(i, 4):
                    if i == 0 and j == 0:
                        continue
                    rot = ph1[ci, ml[j]] * np.conj(ph1[ci, ml[i]])
                    acc = {}
                    for g, vid in et[(i, j)].items():
                        acc[vid] = acc.get(vid, 0.0j) + ph1[ci, g] * rot
                    tidx = j * (j + 1) // 2 + i; fac = 1.0 if i == j else SQRT2
                    for vid, val in acc.items():
                        assert abs(val.imag) < 1e-11
                        if abs(val.real) > 1e-12:
                            rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
            Mb.append(sp.csc_matrix((vv, (rr, cc)), shape=(nt, nv)))
        w = np.zeros(nv)
        for oi in range(C1):
            if vo[oi] >= 0:
                w[vo[oi]] += sz1[oi]
        v, ub, _, st = solve_las2_clarabel(nv, w, 4, Mb, tol=1e-8)
        assert "Solved" in st
        return v, ub

    v1_g3, ub1_g3 = solve_g3_1copy()
    drop1_g3 = (v1_g3 / th1 - 1.0) * 100.0
    print(f"  [G_3 1-copy (49 verts)] theta=theta'={th1:.6f}, Las_2^+(K1=4)={v1_g3:.6f} (ZST={ub1_g3:.6f}, {drop1_g3:+.4f}%)")

    # 2-copy G_3^{x2} solver with exact swap symmetry (Aut(G_3) wr S_2) & exact Fourier block set!
    # If full_aut1=True: row set is Aut(G_3)-invariant on copy 1 (8 chi1 reps x 8 chi2 reps = 64 blocks).
    # If full_aut1=False: row set is Stab(r0)-invariant on copy 1 (len(chi_r0_arr) reps x 8 chi2 reps)!
    pair_o3 = [(a, b) for a in range(C1) for b in range(a, C1)]
    w2_3 = np.array([sz1[a] * sz1[a] if a == b else 2.0 * sz1[a] * sz1[b] for a, b in pair_o3])

    def solve_g3_2copy(chosen2: List[Tuple[int, int]], label: str, full_aut1: bool = True) -> Dict[str, Any]:
        ts = time.perf_counter()
        K2 = 1 + len(chosen2)
        row_s = [((0, 0),)] + [((0, 0), p) for p in chosen2]
        mids2 = [(0, 0)] + [(mids1[p[0]], mids1[p[1]]) for p in chosen2]
        vm = {canon2_swap(((0, 0),)): 0}
        vo2 = [0] * len(pair_o3)
        for vi, (oa, ob) in enumerate(pair_o3):
            if vi == 0:
                continue
            vo2[vi] = -1 if (oa in e1_orbs and ob in e1_orbs) else vm.setdefault(
                canon2_swap(((0, 0), (o1_list[oa][0], o1_list[ob][0]))), len(vm)
            )

        ph_a = ph1 if full_aut1 else ph1_r0
        F_a = F1 if full_aut1 else F1_r0
        na = ph_a.shape[0]
        entry_mats = {}
        for i in range(K2):
            for j in range(i, K2):
                if i == 0 and j == 0:
                    continue
                mv = {}
                for g1 in range(N1):
                    for g2 in range(N1):
                        U = tuple(sorted(set(row_s[i]) | {(int(sum1[x[0], g1]), int(sum1[x[1], g2])) for x in row_s[j]}))
                        if any(is_edge2(int(diff1[U[a][0], U[b][0]]), int(diff1[U[a][1], U[b][1]])) for a in range(len(U)) for b in range(a + 1, len(U))):
                            continue
                        vid = vm.setdefault(canon2_swap(U), len(vm))
                        if vid not in mv:
                            mv[vid] = np.zeros((na, 8), dtype=complex)
                        mv[vid] += np.outer(ph_a[:, g1], ph1[:, g2])
                entry_mats[(i, j)] = mv
        nv = len(vm)
        nt = K2 * (K2 + 1) // 2
        Mb = []
        max_im = 0.0
        for ca in range(na):
            for cb in range(8):
                rr, cc, vv = [], [], []
                for vi, (oa, ob) in enumerate(pair_o3):
                    vid = vo2[vi]
                    if vid >= 0:
                        val = F_a[ca, oa] * F1[cb, oa] if oa == ob else (F_a[ca, oa] * F1[cb, ob] + F_a[ca, ob] * F1[cb, oa])
                        if abs(val) > 1e-12:
                            rr.append(0); cc.append(vid); vv.append(val)
                for i in range(K2):
                    for j in range(i, K2):
                        if i == 0 and j == 0:
                            continue
                        rot = (ph_a[ca, mids2[j][0]] * np.conj(ph_a[ca, mids2[i][0]])
                               * ph1[cb, mids2[j][1]] * np.conj(ph1[cb, mids2[i][1]]))
                        tidx = j * (j + 1) // 2 + i
                        fac = 1.0 if i == j else SQRT2
                        for vid, mat in entry_mats[(i, j)].items():
                            val = mat[ca, cb] * rot
                            max_im = max(max_im, abs(val.imag))
                            if abs(val.real) > 1e-12:
                                rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
                Mb.append(sp.csc_matrix((vv, (rr, cc)), shape=(nt, nv)))
        assert max_im < 1e-9, f"max_im={max_im}"
        del entry_mats
        gc.collect()
        w = np.zeros(nv)
        for vi in range(len(pair_o3)):
            if vo2[vi] >= 0:
                w[vo2[vi]] += w2_3[vi]
        v, ub, sl, st = solve_las2_clarabel(nv, w, K2, Mb, tol=1e-7)
        assert "Solved" in st
        rt = math.sqrt(v)
        drop_blk = (rt / th1 - 1.0) * 100.0
        ret = (drop_blk / drop1_g3) * 100.0
        print(
            f"  [G_3^2 {label:24s} K2={K2:2d} blk={na*8:3d} nv={nv:4d} ({time.perf_counter()-ts:4.1f}s)] "
            f"val={v:.6f} (ZST={ub:.6f}, sl={sl:.1e}) | sqrt={rt:.6f} ({drop_blk:+.4f}%/blk, {ret:.1f}% ret)"
        )
        del Mb
        gc.collect()
        return {
            "label": label, "K2": K2, "n_blocks": na * 8, "nv": nv, "val": round(v, 6), "ZST_UB": round(ub, 6),
            "max_slack": float(sl), "sqrt": round(rt, 6), "drop_per_blk_pct": round(drop_blk, 4),
            "retention_pct": round(ret, 2), "elapsed_s": round(time.perf_counter() - ts, 2),
        }

    # Test 4 exact configurations on G_3^{x2} (all <= 250 MB RAM, < 5s each!):
    #   (a) pure-axis (r, 0) [K=4, swap-symm]
    #   (b) both-axes (r, 0) + (0, r) [K=7, swap-symm]
    #   (c) pure-mixed (r0, e) for ALL 6 edges e in E(G_3) [K=7, Stab(r0) x Aut(G_3)]
    #   (d) axis + mixed: (r0, 0) + (r0, e) for ALL 6 edges e in E(G_3) [K=8, Stab(r0) x Aut(G_3)]!
    rows_g3 = []
    rows_g3.append(solve_g3_2copy([(r, 0) for r in chosen1], "pure-axis (r,0)", full_aut1=True))
    rows_g3.append(solve_g3_2copy([(r, 0) for r in chosen1] + [(0, r) for r in chosen1], "both-axes (r,0)+(0,r)", full_aut1=True))
    rows_g3.append(solve_g3_2copy([(r0, e) for e in e1_verts], "pure-mixed (r0, E)", full_aut1=False))
    rows_g3.append(solve_g3_2copy([(r0, 0)] + [(r0, e) for e in e1_verts], "axis (r0,0) + mixed", full_aut1=False))
    _c1_cache.clear()
    gc.collect()
    return {
        "G3_theta": round(th1, 6), "G3_1copy_Las2_K4": round(v1_g3, 6), "G3_1copy_drop_pct": round(drop1_g3, 4),
        "runs": rows_g3, "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# PART 2: G_4^{x2} (117,649 verts) K2=7 Both-Axes (oid=16) & cn=3 (oid=2)
# ==============================================================================

def run_g4_k2_7(mode: str = "both") -> Dict[str, Any]:
    t0 = time.perf_counter()
    print(f"\n=== [G23-S1 Part 2 ({mode})] G_4^{{x2}} (117,649 verts) ===")
    pts4 = list(itertools.product(range(7), repeat=3))
    V4 = np.array([(a, b, c, (-a - b - c) % 7) for a, b, c in pts4], dtype=np.int32)
    N1 = 343
    is_e1 = np.any(V4 != 0, axis=1) & np.all((V4 == 0) | (V4 == 1) | (V4 == 6), axis=1)
    is_e1_or_0 = is_e1.copy(); is_e1_or_0[0] = True
    p4_arr = np.array(pts4, dtype=np.int32)
    v4_to_i = {tuple(int(x) for x in V4[i]): i for i in range(N1)}
    auts4 = [(pm, sg) for pm in itertools.permutations(range(4)) for sg in (1, -1)]
    grp4 = np.empty((48, N1), dtype=np.int32)
    for gi, (pm, sg) in enumerate(auts4):
        for i in range(N1):
            grp4[gi, i] = v4_to_i[tuple((sg * int(V4[i, pm[k]])) % 7 for k in range(4))]

    o1_id = np.full(N1, -1, dtype=np.int32); o1_list: List[List[int]] = []
    for i in range(N1):
        if o1_id[i] >= 0:
            continue
        oid = len(o1_list)
        orb = sorted(set(int(grp4[gi, i]) for gi in range(48)))
        for j in orb:
            o1_id[j] = oid
        o1_list.append(orb)
    C1 = len(o1_list)
    assert C1 == 20

    chi1_reps = []; seen_c = set()
    for a, b, c in pts4:
        if (a, b, c) in seen_c:
            continue
        cv = np.array([a, b, c, 0], dtype=int)
        oc = set()
        for pm, sg in auts4:
            cp_v = np.zeros(4, dtype=int)
            for k in range(4):
                cp_v[pm[k]] = (sg * cv[k]) % 7
            cp_v = (cp_v - cp_v[3]) % 7
            oc.add((int(cp_v[0]), int(cp_v[1]), int(cp_v[2])))
        chi1_reps.append(cv); seen_c |= oc
    chi1_arr = np.array(chi1_reps, dtype=np.int32)
    ph1 = np.exp(2j * math.pi * ((chi1_arr @ V4.T) % 7) / 7.0)
    F1 = np.zeros((20, 20))
    for oi, orb in enumerate(o1_list):
        F1[:, oi] = np.sum(ph1[:, orb].real, axis=1)
    diff1 = np.empty((N1, N1), dtype=np.int32)
    sum1 = np.empty((N1, N1), dtype=np.int32)
    for i in range(N1):
        d = (p4_arr[i] - p4_arr) % 7; diff1[i] = d[:, 0] * 49 + d[:, 1] * 7 + d[:, 2]
        s = (p4_arr[i] + p4_arr) % 7; sum1[i] = s[:, 0] * 49 + s[:, 1] * 7 + s[:, 2]
    e1_orbs = {int(o1_id[i]) for i in range(N1) if is_e1_or_0[i]}
    sz1 = np.array([len(o) for o in o1_list], dtype=float)
    free1 = [o for o in range(1, C1) if o not in e1_orbs]
    thp1 = 1.0 - float(opt.linprog(-sz1[free1], A_ub=-F1[1:, free1], b_ub=F1[1:, 0], bounds=(0, None), method="highs").fun)
    pair_o = [(a, b) for a in range(C1) for b in range(a, C1)]
    F2 = np.zeros((210, 210))
    for ci, (ca, cb) in enumerate(pair_o):
        for vi, (oa, ob) in enumerate(pair_o):
            F2[ci, vi] = F1[ca, oa] * F1[cb, oa] if oa == ob else (F1[ca, oa] * F1[cb, ob] + F1[ca, ob] * F1[cb, oa])
    e2_orbs = {vi for vi, (oa, ob) in enumerate(pair_o) if vi != 0 and (oa in e1_orbs and ob in e1_orbs)}
    free2 = [vi for vi in range(1, 210) if vi not in e2_orbs]
    w2_orb = F2[0]
    thp2 = 1.0 - float(opt.linprog(-w2_orb[free2], A_ub=-F2[1:, free2], b_ub=F2[1:, 0], bounds=(0, None), method="highs").fun)

    _c1_cache: Dict[Tuple[int, ...], Tuple[int, ...]] = {}
    def min_grp4_tuple(t: Tuple[int, ...]) -> Tuple[int, ...]:
        res = _c1_cache.get(t)
        if res is not None:
            return res
        if len(t) == 0:
            res = ()
        elif len(t) == 1:
            res = (int(o1_list[o1_id[t[0]]][0]),)
        else:
            res = min(map(tuple, grp4[:, list(t)].tolist()))
        _c1_cache[t] = res
        return res

    def canon1(S):
        sl = list(S); best = None
        for anc in sl:
            nz = [int(diff1[x, anc]) for x in sl if x != anc]
            k = min(map(tuple, np.sort(grp4[:, nz], axis=1).tolist())) if nz else ()
            if best is None or k < best:
                best = k
        return best

    def canon2(S):
        sl = list(S); best = None
        for anc_a, anc_b in sl:
            nz = [(int(diff1[x[0], anc_a]), int(diff1[x[1], anc_b])) for x in sl if (x[0], x[1]) != (anc_a, anc_b)]
            if not nz:
                return ((), ())
            for rp in itertools.permutations(nz):
                ba = min_grp4_tuple(tuple(x[0] for x in rp))
                bb = min_grp4_tuple(tuple(x[1] for x in rp))
                key = (ba, bb) if ba <= bb else (bb, ba)
                if best is None or key < best:
                    best = key
        return best

    def is_edge2(a: int, b: int) -> bool:
        return (a != 0 or b != 0) and bool(is_e1_or_0[a] and is_e1_or_0[b])

    mids1 = {v: int(v4_to_i[tuple((4 * int(V4[v, k])) % 7 for k in range(4))]) for v in range(N1)}

    def half_orb(oid: int) -> List[int]:
        ch = []; sn = set()
        for r in o1_list[oid]:
            if r in sn:
                continue
            ch.append(r); sn.add(r); sn.add(int(diff1[0, r]))
        return ch

    # Helper: 1-copy G_4 Las_2^+
    def solve_g4_1copy(chosen1: List[int]) -> Tuple[float, float]:
        K1 = 1 + len(chosen1)
        row_s = [(0,)] + [(0, r) for r in chosen1]
        vm = {canon1((0,)): 0}
        vo = [0] * C1
        for oi in range(1, C1):
            vo[oi] = -1 if is_e1[o1_list[oi][0]] else vm.setdefault(canon1((0, o1_list[oi][0])), len(vm))
        et = {}
        for i in range(K1):
            for j in range(i, K1):
                if i == 0 and j == 0:
                    continue
                t = {}
                for g in range(N1):
                    U = tuple(sorted(set(row_s[i]) | {int(sum1[x, g]) for x in row_s[j]}))
                    if any(is_e1[diff1[U[a], U[b]]] for a in range(len(U)) for b in range(a + 1, len(U))):
                        continue
                    t[g] = vm.setdefault(canon1(U), len(vm))
                et[(i, j)] = t
        nv = len(vm); ml = [0] + [mids1[r] for r in chosen1]; nt = K1 * (K1 + 1) // 2
        Mb = []
        for ci in range(20):
            rr, cc, vv = [], [], []
            for oi in range(C1):
                if vo[oi] >= 0:
                    rr.append(0); cc.append(vo[oi]); vv.append(F1[ci, oi])
            for i in range(K1):
                for j in range(i, K1):
                    if i == 0 and j == 0:
                        continue
                    rot = ph1[ci, ml[j]] * np.conj(ph1[ci, ml[i]])
                    acc = {}
                    for g, vid in et[(i, j)].items():
                        acc[vid] = acc.get(vid, 0.0j) + ph1[ci, g] * rot
                    tidx = j * (j + 1) // 2 + i; fac = 1.0 if i == j else SQRT2
                    for vid, val in acc.items():
                        if abs(val.real) > 1e-12:
                            rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
            Mb.append(sp.csc_matrix((vv, (rr, cc)), shape=(nt, nv)))
        w = np.zeros(nv)
        for oi in range(C1):
            if vo[oi] >= 0:
                w[vo[oi]] += sz1[oi]
        v, ub, _, st = solve_las2_clarabel(nv, w, K1, Mb, tol=1e-8)
        assert "Solved" in st
        return v, ub

    # Helper: 2-copy G_4^{x2} (uses 210 symmetric blocks if both_axes, or 400 blocks if pure_axis!)
    def solve_g4_2copy(chosen1: List[int], both_axes: bool, label: str, v1_ref: float) -> Dict[str, Any]:
        ts = time.perf_counter()
        chosen2 = ([(r, 0) for r in chosen1] + [(0, r) for r in chosen1]) if both_axes else [(r, 0) for r in chosen1]
        K2 = 1 + len(chosen2)
        row_s = [((0, 0),)] + [((0, 0), p) for p in chosen2]
        mids2 = [(0, 0)] + [(mids1[p[0]], mids1[p[1]]) for p in chosen2]
        vm = {canon2(((0, 0),)): 0}
        vo2 = [0] * 210
        for vi, (oa, ob) in enumerate(pair_o):
            if vi == 0:
                continue
            vo2[vi] = -1 if vi in e2_orbs else vm.setdefault(canon2(((0, 0), (o1_list[oa][0], o1_list[ob][0]))), len(vm))

        entry_mats = {}
        for i in range(K2):
            for j in range(i, K2):
                if i == 0 and j == 0:
                    continue
                mv = {}
                # Check if row i & row j are both on axis 1 (ob can be summed by orbit!)
                # Both on axis 1: row_s[i] & row_s[j] have second coord == 0 -> g2 only matters up to orbit ob!
                # Both on axis 2: g1 only matters up to orbit oa!
                # Cross-axis (axis 1 x axis 2): g1 in N1, g2 in N1 -> WAIT: for (0,0),(r1,0) vs (g1,g2),(g1,g2+r2),
                # g1 only shifts r1 (N1) and g2 only shifts r2 (N1) — STILL separable by Aut_0 if we loop N1 x N1?
                # Wait: for K2=7 both-axes (3 on axis 1, 3 on axis 2), cross pairs are 3*3=9 pairs!
                # Even better: for (r1, 0) vs (0, r2): U = {(0,0), (r1,0), (g1,g2), (g1,g2+r2)},
                # notice N1 x N1 = 117,649 is slow in Python UNLESS we exploit orbit equivalence on g1 or g2?
                # Actually for cross-pair i=(r1,0) and j=(0,r2): check if g1 is independent of 0 and r1?
                # Wait: (g1, g2) and (g1, g2+r2) MUST be non-adjacent to (0,0) and (r1,0)!
                # If g1 != 0 and g1 != r1 and not is_e1[g1] and not is_e1[diff1[g1,r1]], then g2 is COMPLETELY FREE!
                # No — g2 still affects canon2((0,0), (r1,0), (g1,g2), (g1,g2+r2))!
                # Let's check exact fast trick: if i on axis1 & j on axis1 -> loop g1 in N1 (343), ob in C1 (20) = 6,860!
                # If i on axis2 & j on axis2 -> loop oa in C1 (20), g2 in N1 (343) = 6,860!
                # If i on axis1 & j on axis2 -> WAIT: how many (g1, g2) are distinct? Use `g1` orbits under Stab(r1) (order 8 -> ~55 reps!)
                # and `g2` orbits under Stab(r2) (order 8 -> ~55 reps!) -> ONLY 55 * 55 = 3,025 iterations per cross-pair!!
                i_ax = 0 if i == 0 else (1 if chosen2[i - 1][1] == 0 else 2)
                j_ax = 0 if j == 0 else (1 if chosen2[j - 1][1] == 0 else 2)
                if i_ax != 2 and j_ax != 2:
                    for g1 in range(N1):
                        for ob in range(C1):
                            g2 = o1_list[ob][0]
                            U = tuple(sorted(set(row_s[i]) | {(int(sum1[x[0], g1]), int(sum1[x[1], g2])) for x in row_s[j]}))
                            if any(is_edge2(int(diff1[U[a][0], U[b][0]]), int(diff1[U[a][1], U[b][1]])) for a in range(len(U)) for b in range(a + 1, len(U))):
                                continue
                            vid = vm.setdefault(canon2(U), len(vm))
                            if vid not in mv:
                                mv[vid] = np.zeros((20, 20), dtype=complex)
                            mv[vid] += np.outer(ph1[:, g1], F1[:, ob])
                elif i_ax != 1 and j_ax != 1:
                    for oa in range(C1):
                        g1 = o1_list[oa][0]
                        for g2 in range(N1):
                            U = tuple(sorted(set(row_s[i]) | {(int(sum1[x[0], g1]), int(sum1[x[1], g2])) for x in row_s[j]}))
                            if any(is_edge2(int(diff1[U[a][0], U[b][0]]), int(diff1[U[a][1], U[b][1]])) for a in range(len(U)) for b in range(a + 1, len(U))):
                                continue
                            vid = vm.setdefault(canon2(U), len(vm))
                            if vid not in mv:
                                mv[vid] = np.zeros((20, 20), dtype=complex)
                            mv[vid] += np.outer(F1[:, oa], ph1[:, g2])
                else:
                    # Cross-axis (i_ax=1, j_ax=2): use Stab(r1) on g1 and Stab(r2) on g2!
                    r1_v = chosen2[i - 1][0]
                    r2_v = chosen2[j - 1][1]
                    # Compute orbits of N1 under Stab({0, r1_v}) (elements of grp4 fixing r1_v -> fixes {0, r1_v}!)
                    stab1 = [gi for gi in range(48) if int(grp4[gi, r1_v]) == r1_v]
                    stab2 = [gi for gi in range(48) if int(grp4[gi, r2_v]) == r2_v]
                    def stab_orbs(stab):
                        seen_s = set(); orbs_s = []
                        for v in range(N1):
                            if v in seen_s:
                                continue
                            ob_v = sorted(set(int(grp4[gi, v]) for gi in stab))
                            seen_s.update(ob_v)
                            orbs_s.append((ob_v[0], np.sum(ph1[:, ob_v], axis=1)))
                        return orbs_s
                    orbs1 = stab_orbs(stab1)
                    orbs2 = stab_orbs(stab2)
                    for g1, ph_g1 in orbs1:
                        for g2, ph_g2 in orbs2:
                            U = tuple(sorted(set(row_s[i]) | {(int(sum1[x[0], g1]), int(sum1[x[1], g2])) for x in row_s[j]}))
                            if any(is_edge2(int(diff1[U[a][0], U[b][0]]), int(diff1[U[a][1], U[b][1]])) for a in range(len(U)) for b in range(a + 1, len(U))):
                                continue
                            vid = vm.setdefault(canon2(U), len(vm))
                            if vid not in mv:
                                mv[vid] = np.zeros((20, 20), dtype=complex)
                            mv[vid] += np.outer(ph_g1, ph_g2)
                entry_mats[(i, j)] = mv
        nv = len(vm)
        nt = K2 * (K2 + 1) // 2
        # If both_axes, swap symmetry means ca <= cb (210 blocks) suffices! Otherwise 400 blocks.
        chi_pairs = pair_o if both_axes else [(ca, cb) for ca in range(20) for cb in range(20)]
        Mb = []
        max_im = 0.0
        for ca, cb in chi_pairs:
            rr, cc, vv = [], [], []
            for vi, (oa, ob) in enumerate(pair_o):
                vid = vo2[vi]
                if vid >= 0:
                    val = F1[ca, oa] * F1[cb, oa] if oa == ob else (F1[ca, oa] * F1[cb, ob] + F1[ca, ob] * F1[cb, oa])
                    if abs(val) > 1e-12:
                        rr.append(0); cc.append(vid); vv.append(val)
            for i in range(K2):
                for j in range(i, K2):
                    if i == 0 and j == 0:
                        continue
                    rot = (ph1[ca, mids2[j][0]] * np.conj(ph1[ca, mids2[i][0]])
                           * ph1[cb, mids2[j][1]] * np.conj(ph1[cb, mids2[i][1]]))
                    tidx = j * (j + 1) // 2 + i
                    fac = 1.0 if i == j else SQRT2
                    for vid, mat in entry_mats[(i, j)].items():
                        val = mat[ca, cb] * rot
                        max_im = max(max_im, abs(val.imag))
                        if abs(val.real) > 1e-12:
                            rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
            Mb.append(sp.csc_matrix((vv, (rr, cc)), shape=(nt, nv)))
        assert max_im < 1e-9, f"max_im={max_im}"
        del entry_mats
        gc.collect()
        w = np.zeros(nv)
        for vi in range(210):
            if vo2[vi] >= 0:
                w[vo2[vi]] += w2_orb[vi]
        v2, ub2, sl2, st2 = solve_las2_clarabel(nv, w, K2, Mb, tol=1e-7)
        assert "Solved" in st2
        drop1_thp = (v1_ref / thp1 - 1.0) * 100.0
        drop2_thp = (math.sqrt(v2) / math.sqrt(thp2) - 1.0) * 100.0
        ret = (drop2_thp / drop1_thp) * 100.0
        print(
            f"  [G_4^2 {label:22s} K2={K2:2d} blk={len(chi_pairs):3d} nv={nv:4d} ({time.perf_counter()-ts:4.1f}s)] "
            f"val={v2:.6f} (ZST={ub2:.6f}, sl={sl2:.1e}) | drop/th'={drop2_thp:+.4f}% ({ret:.1f}% ret)"
        )
        del Mb
        gc.collect()
        return {
            "label": label, "K2": K2, "n_blocks": len(chi_pairs), "nv": nv,
            "1copy_val": round(v1_ref, 6), "1copy_drop_over_thp_pct": round(drop1_thp, 4),
            "2copy_val": round(v2, 6), "ZST_UB": round(ub2, 6), "max_slack": float(sl2),
            "2copy_sqrt": round(math.sqrt(v2), 6), "2copy_drop_over_thp_pct": round(drop2_thp, 4),
            "retention_pct": round(ret, 2), "elapsed_s": round(time.perf_counter() - ts, 2),
        }

    res_out: Dict[str, Any] = {"G4_thp1": round(thp1, 6), "G4_thp2": round(thp2, 6)}
    if mode in ("both", "oid16"):
        ch16 = half_orb(16)
        assert len(ch16) == 3
        v1_16, ub1_16 = solve_g4_1copy(ch16)
        r_16_both = solve_g4_2copy(ch16, both_axes=True, label="oid=16 cn=1 both-axes", v1_ref=v1_16)
        res_out["oid16_both_axes_K7"] = r_16_both
    if mode == "oid16":
        _c1_cache.clear()
        gc.collect()
        res_out["elapsed_s"] = round(time.perf_counter() - t0, 2)
        return res_out

    # Identify exact oid of (0,0,2,5) (cn=3, sz=12): exact 1-copy K1=7 + exact Stab(r) 1-copy K1=2 -> 2-copy K2=2!
    oid_cn3 = int(o1_id[v4_to_i[(0, 0, 2, 5)]])
    ch_cn3 = half_orb(oid_cn3)
    assert len(ch_cn3) == 6
    v1_cn3_full, ub1_cn3_full = solve_g4_1copy(ch_cn3)
    print(f"  [G_4 1-copy oid={oid_cn3} (0,0,2,5) cn=3 K1=7]: val={v1_cn3_full:.6f} (ZST={ub1_cn3_full:.6f}, {(v1_cn3_full/thp1-1)*100:+.4f}% over th')")

    # Exact Stab(r0) characters for r0 = (0,0,2,5) (|Stab({0, r0})| = 8 -> 62 chi orbits covering all 343 chars!)
    r0_cn3 = ch_cn3[0]
    stab_r0 = [gi for gi in range(48) if int(grp4[gi, r0_cn3]) in (r0_cn3, int(diff1[0, r0_cn3]))]
    chi_s_reps = []; seen_s = set()
    for a, b, c in pts4:
        if (a, b, c) in seen_s:
            continue
        cv = np.array([a, b, c, 0], dtype=int)
        oc = set()
        for gi in stab_r0:
            pm, sg = auts4[gi]
            cp_v = np.zeros(4, dtype=int)
            for k in range(4):
                cp_v[pm[k]] = (sg * cv[k]) % 7
            cp_v = (cp_v - cp_v[3]) % 7
            oc.add((int(cp_v[0]), int(cp_v[1]), int(cp_v[2])))
        chi_s_reps.append(cv); seen_s |= oc
    chi_s_arr = np.array(chi_s_reps, dtype=np.int32)
    ph1_s = np.exp(2j * math.pi * ((chi_s_arr @ V4.T) % 7) / 7.0)
    F1_s = np.zeros((len(chi_s_arr), 20))
    for oi, orb in enumerate(o1_list):
        F1_s[:, oi] = np.sum(ph1_s[:, orb].real, axis=1)

    # 1-copy K1=2 on r0=(0,0,2,5) (exact across all 62 Stab(r0) blocks!)
    def solve_g4_1copy_r0() -> Tuple[float, float]:
        row_s = [(0,), (0, r0_cn3)]
        vm = {canon1((0,)): 0}
        vo = [0] * C1
        for oi in range(1, C1):
            vo[oi] = -1 if is_e1[o1_list[oi][0]] else vm.setdefault(canon1((0, o1_list[oi][0])), len(vm))
        et = {}
        for i in range(2):
            for j in range(i, 2):
                if i == 0 and j == 0:
                    continue
                t = {}
                for g in range(N1):
                    U = tuple(sorted(set(row_s[i]) | {int(sum1[x, g]) for x in row_s[j]}))
                    if any(is_e1[diff1[U[a], U[b]]] for a in range(len(U)) for b in range(a + 1, len(U))):
                        continue
                    t[g] = vm.setdefault(canon1(U), len(vm))
                et[(i, j)] = t
        nv = len(vm); ml = [0, mids1[r0_cn3]]; nt = 3
        Mb = []
        for ci in range(len(chi_s_arr)):
            rr, cc, vv = [], [], []
            for oi in range(C1):
                if vo[oi] >= 0 and abs(F1_s[ci, oi]) > 1e-12:
                    rr.append(0); cc.append(vo[oi]); vv.append(F1_s[ci, oi])
            for i in range(2):
                for j in range(i, 2):
                    if i == 0 and j == 0:
                        continue
                    rot = ph1_s[ci, ml[j]] * np.conj(ph1_s[ci, ml[i]])
                    acc = {}
                    for g, vid in et[(i, j)].items():
                        acc[vid] = acc.get(vid, 0.0j) + ph1_s[ci, g] * rot
                    tidx = j * (j + 1) // 2 + i; fac = 1.0 if i == j else SQRT2
                    for vid, val in acc.items():
                        if abs(val.real) > 1e-12:
                            rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
            Mb.append(sp.csc_matrix((vv, (rr, cc)), shape=(nt, nv)))
        w = np.zeros(nv)
        for oi in range(C1):
            if vo[oi] >= 0:
                w[vo[oi]] += sz1[oi]
        v, ub, _, st = solve_las2_clarabel(nv, w, 2, Mb, tol=1e-8)
        assert "Solved" in st
        return v, ub

    v1_cn3_r0, ub1_cn3_r0 = solve_g4_1copy_r0()
    d1_cn3_r0 = (v1_cn3_r0 / thp1 - 1.0) * 100.0
    print(f"  [G_4 1-copy oid={oid_cn3} r0=(0,0,2,5) cn=3 K1=2]: val={v1_cn3_r0:.6f} (ZST={ub1_cn3_r0:.6f}, {d1_cn3_r0:+.4f}% over th')")

    # 2-copy pure-axis K2=2 on r0=(0,0,2,5) (len(chi_s_arr) x 20 blocks of size 2x2 -> tiny RAM, < 3s!)
    ts2 = time.perf_counter()
    row_s2 = [((0, 0),), ((0, 0), (r0_cn3, 0))]
    mids2 = [(0, 0), (mids1[r0_cn3], 0)]
    vm2 = {canon2(((0, 0),)): 0}
    vo2 = [0] * 210
    for vi, (oa, ob) in enumerate(pair_o):
        if vi == 0:
            continue
        vo2[vi] = -1 if vi in e2_orbs else vm2.setdefault(canon2(((0, 0), (o1_list[oa][0], o1_list[ob][0]))), len(vm2))
    em2 = {}
    for i, j in ((0, 1), (1, 1)):
        mv = {}
        for g1 in range(N1):
            for ob in range(C1):
                g2 = o1_list[ob][0]
                U = tuple(sorted(set(row_s2[i]) | {(int(sum1[x[0], g1]), int(sum1[x[1], g2])) for x in row_s2[j]}))
                if any(is_edge2(int(diff1[U[a][0], U[b][0]]), int(diff1[U[a][1], U[b][1]])) for a in range(len(U)) for b in range(a + 1, len(U))):
                    continue
                vid = vm2.setdefault(canon2(U), len(vm2))
                if vid not in mv:
                    mv[vid] = np.zeros((len(chi_s_arr), 20), dtype=complex)
                mv[vid] += np.outer(ph1_s[:, g1], F1[:, ob])
        em2[(i, j)] = mv
    nv2 = len(vm2)
    Mb2 = []
    for ca in range(len(chi_s_arr)):
        for cb in range(20):
            rr, cc, vv = [], [], []
            for vi, (oa, ob) in enumerate(pair_o):
                vid = vo2[vi]
                if vid >= 0:
                    val = F1_s[ca, oa] * F1[cb, oa] if oa == ob else (F1_s[ca, oa] * F1[cb, ob] + F1_s[ca, ob] * F1[cb, oa])
                    if abs(val) > 1e-12:
                        rr.append(0); cc.append(vid); vv.append(val)
            for i, j in ((0, 1), (1, 1)):
                rot = ph1_s[ca, mids2[j][0]] * np.conj(ph1_s[ca, mids2[i][0]])
                tidx = j * (j + 1) // 2 + i; fac = 1.0 if i == j else SQRT2
                for vid, mat in em2[(i, j)].items():
                    val = mat[ca, cb] * rot
                    if abs(val.real) > 1e-12:
                        rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
            Mb2.append(sp.csc_matrix((vv, (rr, cc)), shape=(3, nv2)))
    w2 = np.zeros(nv2)
    for vi in range(210):
        if vo2[vi] >= 0:
            w2[vo2[vi]] += w2_orb[vi]
    v2_cn3, ub2_cn3, sl2_cn3, st2_cn3 = solve_las2_clarabel(nv2, w2, 2, Mb2, tol=1e-7)
    assert "Solved" in st2_cn3
    d2_cn3 = (math.sqrt(v2_cn3) / math.sqrt(thp2) - 1.0) * 100.0
    ret_cn3 = (d2_cn3 / d1_cn3_r0) * 100.0
    print(
        f"  [G_4^2 oid={oid_cn3} r0 cn=3 pure-axis K2=2 blk={len(Mb2)} nv={nv2} ({time.perf_counter()-ts2:.1f}s)] "
        f"val={v2_cn3:.6f} (ZST={ub2_cn3:.6f}, sl={sl2_cn3:.1e}) | drop/th'={d2_cn3:+.4f}% ({ret_cn3:.1f}% ret)"
    )
    r_cn3_axis = {
        "label": f"oid={oid_cn3} r0 cn=3 pure-axis K2=2", "K1_full": 7, "1copy_K1_7_val": round(v1_cn3_full, 6),
        "1copy_K1_2_val": round(v1_cn3_r0, 6), "1copy_K1_2_drop_over_thp_pct": round(d1_cn3_r0, 4),
        "K2": 2, "n_blocks": len(Mb2), "nv": nv2, "2copy_val": round(v2_cn3, 6), "ZST_UB": round(ub2_cn3, 6),
        "max_slack": float(sl2_cn3), "2copy_sqrt": round(math.sqrt(v2_cn3), 6),
        "2copy_drop_over_thp_pct": round(d2_cn3, 4), "retention_pct": round(ret_cn3, 2),
        "elapsed_s": round(time.perf_counter() - ts2, 2),
    }

    _c1_cache.clear()
    gc.collect()
    res_out["oid_cn3_r0_pure_axis_K2"] = r_cn3_axis
    res_out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return res_out


# ==============================================================================
# PART 3: Exact Edge-Adjacency Graph G_5[E(G_5)] vs G_3[E(G_3)] Diagnostic
# ==============================================================================

def run_edge_cross_term_diagnostic() -> Dict[str, Any]:
    print("\n=== [G23-S1 Part 3] Mixed-Edge Cross-Term Structure: G_3[E(G_3)] vs G_5[E(G_5)] ===")
    # G_3 edges (6 edges):
    V3 = np.array([(a, b, (-a - b) % 7) for a in range(7) for b in range(7)], dtype=np.int32)
    E3 = V3[np.any(V3 != 0, axis=1) & np.all((V3 == 0) | (V3 == 1) | (V3 == 6), axis=1)]
    n3 = len(E3)
    nonadj3 = 0
    for i in range(n3):
        for j in range(n3):
            if i == j:
                continue
            d = (E3[i] - E3[j]) % 7
            if not np.all((d == 0) | (d == 1) | (d == 6)):
                nonadj3 += 1
    # G_5 edges (34 edges):
    inv3 = 5
    V5 = np.array([(a, b, c, d, (-(a + b + 2 * c + 2 * d) * inv3) % 7) for a, b, c, d in itertools.product(range(7), repeat=4)], dtype=np.int32)
    E5 = V5[np.any(V5 != 0, axis=1) & np.all((V5 == 0) | (V5 == 1) | (V5 == 6), axis=1)]
    n5 = len(E5)
    assert n5 == 34
    adj5 = np.zeros((n5, n5), dtype=bool)
    for i in range(n5):
        for j in range(n5):
            if i != j:
                d = (E5[i] - E5[j]) % 7
                if np.all((d == 0) | (d == 1) | (d == 6)):
                    adj5[i, j] = True
    nonadj_deg5 = (n5 - 1) - np.sum(adj5, axis=1)
    # Exact clique / IS of G_5[E(G_5)] by simple branch-and-bound on 34 verts!
    best_is5 = [0]
    def bnb_is(cands: List[int], cur: int):
        if cur + len(cands) <= best_is5[0]:
            return
        if not cands:
            best_is5[0] = max(best_is5[0], cur)
            return
        v = cands[0]
        bnb_is([u for u in cands[1:] if not adj5[v, u]], cur + 1)
        bnb_is(cands[1:], cur)
    bnb_is(list(range(n5)), 0)
    print(
        f"  G_3[E]: |E|={n3}, non-adj e'!~e per e = {nonadj3//n3}/{n3-1} ({100.0*nonadj3/(n3*(n3-1)):.1f}%) | "
        f"G_5[E]: |E|={n5}, non-adj e'!~e per e = [{int(nonadj_deg5.min())}, {int(nonadj_deg5.max())}]/{n5-1} "
        f"(mean={float(nonadj_deg5.mean()):.1f}, {100.0*float(nonadj_deg5.mean())/(n5-1):.1f}%), alpha(G_5[E])={best_is5[0]}"
    )
    return {
        "G3_E_size": n3, "G3_nonadj_per_edge": nonadj3 // n3, "G3_nonadj_frac": round(nonadj3 / (n3 * (n3 - 1)), 4),
        "G5_E_size": n5, "G5_nonadj_min": int(nonadj_deg5.min()), "G5_nonadj_max": int(nonadj_deg5.max()),
        "G5_nonadj_mean": round(float(nonadj_deg5.mean()), 2),
        "G5_nonadj_frac": round(float(nonadj_deg5.mean()) / (n5 - 1), 4),
        "alpha_G5_E": int(best_is5[0]),
    }


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "G23_S1_G3_mixed_rows": run_g3_mixed_rows(),
        "G23_S1_edge_cross_term_diag": run_edge_cross_term_diagnostic(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 23 Spectrum S1 (G3 mixed + G5[E] diag) results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
