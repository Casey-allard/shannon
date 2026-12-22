#!/usr/bin/env python3
"""Chunk 9 exact proof runner for C_7^3 ⊠ C_5, m = [9,9,24,9,24], on c5 (1,1,1) sw=1 (n=686).

Adds three exact valid cut families beyond Chunk 8 (948 -> 1,585 rows, +637 distinct quotient rows):
  1. c5cube (196 rows): 2x2x2 x C_5 <= alpha(C_5) = 2
  2. c7k2   (364 rows): 2x2x7 x K_2 <= alpha(C_7) = 3   (all 3 axis orientations)
  3. c7c5   ( 77 rows): 2x2x7 x C_5 <= alpha(C_7 ⊠ C_5) = 7 (all 3 axis orientations)

Reads Chunk 8 receipts read-only (never modifies chunk8/), writes every new receipt atomically
to chunk9/beta_f1c_c5_sw1/receipts_c5_111_sw1/ with allow_nan=False.

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error solve_c5_111_sw1_v2.py [tl] [workers]
"""
from __future__ import annotations

import concurrent.futures
import json
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix, vstack

OUT_DIR = Path(__file__).resolve().parent
REC_DIR = OUT_DIR / "receipts_c5_111_sw1"
CHUNK6_DIR = OUT_DIR.parents[1] / "chunk6" / "beta_f1c_k4_exact"
CHUNK8_DIR = OUT_DIR.parents[1] / "chunk8" / "beta_f1c_unconstrained_c5"
CHUNK8_REC_DIR = CHUNK8_DIR / "receipts_c5_111_sw1"

# Import Chunk 6 first, then Chunk 8 helper module (avoid Chunk 8 script.py shadowing Chunk 6 script.py)
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

M_TARGET = np.array([9.0, 9.0, 24.0, 9.0, 24.0], dtype=float)
CUTS_VERSION = "v2_c5cube_c7k2_c7c5"


def canon_stab(i10: tuple[int, ...]) -> tuple[int, ...]:
    best: tuple[int, ...] | None = None
    for d in range(7):
        for neg in (False, True):
            for sw in (False, True):
                t = []
                for v in i10:
                    a, b = divmod(v, 7)
                    a, b = (a + d) % 7, (b + d) % 7
                    if neg:
                        a, b = (-a) % 7, (-b) % 7
                    if sw:
                        a, b = b, a
                    t.append(a * 7 + b)
                tt = tuple(sorted(t))
                if best is None or tt < best:
                    best = tt
    assert best is not None
    return best


def get_stab_orbits() -> list[tuple[int, ...]]:
    all_i10: set[tuple[int, ...]] = set()
    for base in s6.I10_ORBITS_CANON:
        pts = [(v // 7, v % 7) for v in base]
        for ta in range(7):
            for tb in range(7):
                for sa in (1, -1):
                    for sb in (1, -1):
                        for sw in (False, True):
                            t = []
                            for a, b in pts:
                                na, nb = (sa * a + ta) % 7, (sb * b + tb) % 7
                                if sw:
                                    na, nb = nb, na
                                t.append(na * 7 + nb)
                            all_i10.add(tuple(sorted(t)))
    assert len(all_i10) == 980
    orbs = sorted({canon_stab(s) for s in all_i10})
    assert len(orbs) == 36
    return orbs


def get_w_units(s: tuple[int, ...]) -> tuple[list[int], list[tuple[int, ...]]]:
    ss = set(s)
    used: set[int] = set()
    forced_2: list[int] = []
    units: list[tuple[int, ...]] = []
    for v in s:
        if v in used:
            continue
        a, b = divmod(v, 7)
        mir = b * 7 + a
        if a == b:
            units.append((v,))
            used.add(v)
        elif mir in ss and (a - b) % 7 not in (1, 6):
            units.append((v, mir))
            used.add(v)
            used.add(mir)
        else:
            forced_2.append(v)
            used.add(v)
    return forced_2, units


def make_c_units_and_masks(
    s: tuple[int, ...], wmask: int
) -> tuple[list[tuple[int, tuple[int, ...]]], list[int], int, int]:
    forced_2, units = get_w_units(s)
    w3_pts: set[int] = set()
    w2_pts: set[int] = set(forced_2)
    for ui, u in enumerate(units):
        if (wmask >> ui) & 1:
            w3_pts.update(u)
        else:
            w2_pts.update(u)
    c_units: list[tuple[int, tuple[int, ...]]] = []
    for ab in sorted(w3_pts):
        a, b = divmod(ab, 7)
        if a <= b:
            c_units.append((3, (ab,) if a == b else (ab, b * 7 + a)))
    for ab in sorted(w2_pts):
        c_units.append((2, (ab,)))

    c_pos = {u: i for i, (_, u) in enumerate(c_units)}
    w_of_u = [w for w, _ in c_units]
    perms: list[tuple[int, ...]] = []
    for d in range(7):
        for neg in (False, True):
            for sw in (False, True):
                p = []
                ok = True
                for w, u in c_units:
                    nu = []
                    for ab in u:
                        a, b = divmod(ab, 7)
                        a, b = (a + d) % 7, (b + d) % 7
                        if neg:
                            a, b = (-a) % 7, (-b) % 7
                        if sw:
                            a, b = b, a
                        nu.append(a * 7 + b)
                    nu_t = tuple(sorted(nu))
                    if nu_t not in c_pos or w_of_u[c_pos[nu_t]] != w:
                        ok = False
                        break
                    p.append(c_pos[nu_t])
                if ok:
                    perms.append(tuple(p))

    full_mask = (1 << len(c_units)) - 1

    def canon_cmask(cm: int, allow_comp: bool) -> int:
        best = cm
        for p in perms:
            nm = 0
            for i in range(len(c_units)):
                if (cm >> i) & 1:
                    nm |= 1 << p[i]
            if nm < best:
                best = nm
            if allow_comp:
                inv = full_mask ^ nm
                if inv < best:
                    best = inv
        return best

    masks: set[int] = set()
    for cm in range(1 << len(c_units)):
        t0_sz = sum(len(u) for ui, (_, u) in enumerate(c_units) if (cm >> ui) & 1)
        if t0_sz < 5 or t0_sz > 7:
            continue
        masks.add(canon_cmask(cm, allow_comp=(t0_sz == 5)))
    return c_units, sorted(masks), len(w3_pts), len(perms)


def build_c5_system_v2() -> dict[str, Any]:
    qc = s6.build_z2_quotient("c5", (1, 1, 1), True, add_fiber_cuts=True)
    n, pt_to_orb, orbs, mw = qc["n_orbits"], qc["pt_to_orb"], qc["orbs"], qc["mw"]
    assert n == 686

    extra_ub: dict[tuple[tuple[int, int], ...], float] = {}
    cut_counts = {"c5_2x7x7": 0, "c5cube": 0, "c7k2": 0, "c7c5": 0}

    def add_reg(pts: list[tuple[int, int, int, int]], rhs: float, tag: str) -> None:
        cnt: dict[int, int] = {}
        for p in pts:
            oid = pt_to_orb.get(p)
            if oid is not None:
                cnt[oid] = cnt.get(oid, 0) + 1
        if not cnt or sum(cnt.values()) <= rhs:
            return
        k = tuple(sorted(cnt.items()))
        if k not in extra_ub:
            extra_ub[k] = rhs
            cut_counts[tag] += 1
        elif rhs < extra_ub[k]:
            extra_ub[k] = rhs

    # Base Chunk 8 extra cut: (2x7x7) x C_5 <= alpha(C_7^2 ⊠ C_5) = 23
    for i in range(7):
        add_reg([((i + di) % 7, j, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)], 23.0, "c5_2x7x7")
        add_reg([(j, (i + di) % 7, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)], 23.0, "c5_2x7x7")
        add_reg([(j, k, (i + di) % 7, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)], 23.0, "c5_2x7x7")

    # New cut 1: (2x2x2) x C_5 <= alpha(C_5) = 2
    for a in range(7):
        for b in range(7):
            for c in range(7):
                add_reg([((a + da) % 7, (b + db) % 7, (c + dc) % 7, w) for da in (0, 1) for db in (0, 1) for dc in (0, 1) for w in range(5)], 2.0, "c5cube")

    # New cut 2: (2x2x7) x K_2 <= alpha(C_7) = 3 (all 3 axis orientations)
    for i in range(7):
        for j in range(7):
            for w0 in range(5):
                ws = (w0, (w0 + 1) % 5)
                add_reg([((i + di) % 7, (j + dj) % 7, k, w) for di in (0, 1) for dj in (0, 1) for k in range(7) for w in ws], 3.0, "c7k2")
                add_reg([((i + di) % 7, k, (j + dj) % 7, w) for di in (0, 1) for dj in (0, 1) for k in range(7) for w in ws], 3.0, "c7k2")
                add_reg([(k, (i + di) % 7, (j + dj) % 7, w) for di in (0, 1) for dj in (0, 1) for k in range(7) for w in ws], 3.0, "c7k2")

    # New cut 3: (2x2x7) x C_5 <= alpha(C_7 ⊠ C_5) = 7 (all 3 axis orientations)
    for i in range(7):
        for j in range(7):
            add_reg([((i + di) % 7, (j + dj) % 7, k, w) for di in (0, 1) for dj in (0, 1) for k in range(7) for w in range(5)], 7.0, "c7c5")
            add_reg([((i + di) % 7, k, (j + dj) % 7, w) for di in (0, 1) for dj in (0, 1) for k in range(7) for w in range(5)], 7.0, "c7c5")
            add_reg([(k, (i + di) % 7, (j + dj) % 7, w) for di in (0, 1) for dj in (0, 1) for k in range(7) for w in range(5)], 7.0, "c7c5")

    # Valid lower-bound cuts: t(ax, i) >= 3 and u(ax, i) >= 3 (m_2+m_3=33, m_1+m_2=33)
    t_cuts: list[dict[int, int]] = []
    for ax in range(3):
        for i in range(7):
            for wpair in ((2, 3), (1, 2)):
                cnt_t: dict[int, int] = {}
                for oi, o in enumerate(orbs):
                    c = sum(1 for p in o if p[ax] == i and p[3] in wpair)
                    if c:
                        cnt_t[oi] = -c
                t_cuts.append(cnt_t)

    keys = list(extra_ub.keys())
    M2 = lil_matrix((len(keys) + len(t_cuts), n), dtype=float)
    ub2 = np.zeros(len(keys) + len(t_cuts), dtype=float)
    for r, k in enumerate(keys):
        ub2[r] = extra_ub[k]
        for idx, c in k:
            M2[r, idx] = float(c)
    for r, cnt_t in enumerate(t_cuts):
        ub2[len(keys) + r] = -3.0
        for idx, c in cnt_t.items():
            M2[len(keys) + r, idx] = float(c)

    Ms = vstack([qc["M"], M2.tocsc()]).tocsc()
    ubs = np.concatenate([qc["ub"], ub2])

    # Exact quotient adjacency lists
    adj: list[set[int]] = [set() for _ in range(n)]
    P = np.array([p for o in orbs for p in o], dtype=np.int8)
    O = np.array([i for i, o in enumerate(orbs) for _ in o], dtype=np.int32)
    da = (P[:, 0:1] - P[None, :, 0]) % 7
    db = (P[:, 1:2] - P[None, :, 1]) % 7
    dc = (P[:, 2:3] - P[None, :, 2]) % 7
    dw = (P[:, 3:4] - P[None, :, 3]) % 5
    A_sub = (
        ((da == 0) | (da == 1) | (da == 6))
        & ((db == 0) | (db == 1) | (db == 6))
        & ((dc == 0) | (dc == 1) | (dc == 6))
        & ((dw == 0) | (dw == 1) | (dw == 4))
    )
    np.fill_diagonal(A_sub, False)
    iu, iv = np.nonzero(A_sub)
    for u_i, v_i in zip(O[iu].tolist(), O[iv].tolist()):
        if u_i != v_i:
            adj[u_i].add(v_i)

    in_c01_w23 = [i for i, o in enumerate(orbs) if any(p[2] in (0, 1) and p[3] in (2, 3) for p in o)]
    return {
        "n": n,
        "orbs": orbs,
        "pt_to_orb": pt_to_orb,
        "mw": mw,
        "Ms_csr": Ms.tocsr(),
        "Ms_csc": Ms.tocsc(),
        "ubs": ubs,
        "adj": adj,
        "in_c01_w23": in_c01_w23,
        "cut_counts": cut_counts,
        "n_rows_base": int(qc["M"].shape[0]),
        "n_rows_t": len(t_cuts),
        "n_rows_total": int(Ms.shape[0]),
    }


def verify_full_is_zero_edges(verts: list[int]) -> None:
    assert len(verts) == len(set(verts)), "Duplicate vertex!"
    coords = []
    for v in verts:
        w = v % 5
        t = v // 5
        c = t % 7
        t //= 7
        b = t % 7
        a = t // 7
        coords.append((a, b, c, w))
    for i in range(len(coords)):
        a1, b1, c1, w1 = coords[i]
        for j in range(i + 1, len(coords)):
            a2, b2, c2, w2 = coords[j]
            if (
                (a1 - a2) % 7 in (0, 1, 6)
                and (b1 - b2) % 7 in (0, 1, 6)
                and (c1 - c2) % 7 in (0, 1, 6)
                and (w1 - w2) % 5 in (0, 1, 4)
            ):
                raise AssertionError(f"Edge found between {coords[i]} and {coords[j]}!")


def atomic_write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + f".tmp.{os.getpid()}")
    payload = json.dumps(obj, allow_nan=False)
    tmp.write_text(payload)
    os.replace(tmp, path)


_G: dict[str, Any] = {}


def _init_worker(stab_orbs: list[tuple[int, ...]]) -> None:
    _G["sys"] = build_c5_system_v2()
    _G["stab_orbs"] = stab_orbs


def solve_case(args: tuple[int, int, float, list[int] | None, str]) -> dict[str, Any]:
    oi, wmask, tl, only_masks, tag = args
    sys_d = _G["sys"]
    n, pt_to_orb, orbs, mw = sys_d["n"], sys_d["pt_to_orb"], sys_d["orbs"], sys_d["mw"]
    Ms_csr, Ms_csc, ubs, adj, in_c01_w23 = (
        sys_d["Ms_csr"],
        sys_d["Ms_csc"],
        sys_d["ubs"],
        sys_d["adj"],
        sys_d["in_c01_w23"],
    )

    c_units, all_masks, n_w3, n_perms = make_c_units_and_masks(_G["stab_orbs"][oi], wmask)
    masks = all_masks if only_masks is None else only_masks

    t0 = time.perf_counter()
    lp_inf = milp_inf = feas = to = 0
    to_masks: list[int] = []
    feas_records: list[dict[str, Any]] = []
    mask_receipts: list[list[Any]] = []

    for cm in masks:
        pinned: set[int] = set()
        zeroed: set[int] = set(in_c01_w23)
        bad_pin = False
        for ui, (w, u) in enumerate(c_units):
            c = 0 if ((cm >> ui) & 1) else 1
            a, b = divmod(u[0], 7)
            oid = pt_to_orb[(a, b, c, w)]
            if oid in pinned:
                bad_pin = True
                break
            pinned.add(oid)
            zeroed.update(adj[oid])
        if bad_pin:
            lp_inf += 1
            mask_receipts.append([cm, 2, "PIN"])
            continue
        conflict_set: set[int] = set()
        for p in pinned:
            conflict_set.update(adj[p])
        if any(p in conflict_set for p in pinned):
            lp_inf += 1
            mask_receipts.append([cm, 2, "PIN_CONFLICT"])
            continue
        zeroed -= pinned
        free = [i for i in range(n) if i not in pinned and i not in zeroed]
        x_pin = np.zeros(n)
        for p in pinned:
            x_pin[p] = 1.0
        rhs_eq = M_TARGET - mw @ x_pin
        if np.any(rhs_eq < -1e-9):
            lp_inf += 1
            mask_receipts.append([cm, 2, "RHS_EQ"])
            continue
        rhs_ub = ubs - Ms_csr @ x_pin
        M_f = Ms_csc[:, free]
        mw_f = mw[:, free]
        row_nnz = np.diff(M_f.tocsr().indptr)
        if np.any(rhs_ub[row_nnz == 0] < -1e-9):
            lp_inf += 1
            mask_receipts.append([cm, 2, "RHS_ZERO_ROW"])
            continue
        keep_r = np.nonzero(row_nnz > 0)[0]
        M_f2 = M_f.tocsr()[keep_r, :].tocsc()
        ub_f2 = rhs_ub[keep_r]

        rlp = linprog(
            np.zeros(len(free)),
            A_ub=M_f2,
            b_ub=ub_f2,
            A_eq=mw_f,
            b_eq=rhs_eq,
            bounds=(0, 1),
            method="highs",
        )
        if rlp.status == 2:
            lp_inf += 1
            mask_receipts.append([cm, 2, "LP"])
            continue
        res = milp(
            np.zeros(len(free)),
            integrality=np.ones(len(free), int),
            bounds=Bounds(0, 1),
            constraints=[
                LinearConstraint(M_f2, -np.inf, ub_f2),
                LinearConstraint(mw_f, rhs_eq, rhs_eq),
            ],
            options={"time_limit": tl},
        )
        st = int(res.status)
        if st == 2:
            milp_inf += 1
            mask_receipts.append([cm, 2, "MILP"])
        elif st == 0 and res.x is not None:
            feas += 1
            sel = set(pinned)
            for idx_f, xv in enumerate(res.x):
                if xv > 0.5:
                    sel.add(free[idx_f])
            verts = sorted(
                ((a * 7 + b) * 7 + c) * 5 + w
                for idx in sel
                for (a, b, c, w) in orbs[idx]
            )
            verify_full_is_zero_edges(verts)
            assert len(verts) == 75
            mask_receipts.append([cm, 0, "FEAS"])
            feas_records.append({"oi": oi, "wmask": wmask, "cmask": cm, "verts": verts})
        else:
            to += 1
            to_masks.append(cm)
            mask_receipts.append([cm, st, "TO"])

    rec = {
        "oi": oi,
        "wmask": wmask,
        "n_w3": n_w3,
        "n_perms": n_perms,
        "n_masks": len(masks),
        "n_all_masks": len(all_masks),
        "tl": tl,
        "cuts_version": CUTS_VERSION,
        "is_retry": only_masks is not None,
        "lp_inf": lp_inf,
        "milp_inf": milp_inf,
        "feas": feas,
        "timeout": to,
        "to_masks": to_masks,
        "feas_records": feas_records,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "mask_receipts": mask_receipts,
    }
    atomic_write_json(REC_DIR / f"{tag}.json", rec)
    return {k: v for k, v in rec.items() if k != "mask_receipts"}


def main() -> int:
    tl = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 7

    stab_orbs = get_stab_orbits()
    all_cases: list[tuple[int, int, int]] = []
    for oi, s in enumerate(stab_orbs):
        _, units = get_w_units(s)
        for wm in range(1 << len(units)):
            _, all_m, _, _ = make_c_units_and_masks(s, wm)
            all_cases.append((oi, wm, len(all_m)))
    assert len(all_cases) == 154

    REC_DIR.mkdir(parents=True, exist_ok=True)
    retry_jobs: list[tuple[int, int, float, list[int] | None, str]] = []
    new_jobs: list[tuple[int, int, float, list[int] | None, str]] = []

    for oi, wm, n_all_m in all_cases:
        stem = f"oi{oi:02d}_wm{wm:02d}"
        p8 = CHUNK8_REC_DIR / f"{stem}.json"
        p9 = REC_DIR / f"{stem}.json"
        p9r = REC_DIR / f"{stem}_retry.json"

        if p8.exists():
            d8 = json.loads(p8.read_text())
            if d8["timeout"] == 0:
                continue  # Already closed 0-TO in Chunk 8 (read-only)
            if p9r.exists():
                d9r = json.loads(p9r.read_text())
                if d9r["timeout"] == 0:
                    continue  # Already closed retry in Chunk 9
                retry_jobs.append((oi, wm, tl, d9r["to_masks"], f"{stem}_retry"))
            else:
                retry_jobs.append((oi, wm, tl, d8["to_masks"], f"{stem}_retry"))
        elif p9.exists():
            d9 = json.loads(p9.read_text())
            if d9["timeout"] == 0:
                continue
            if p9r.exists():
                d9r = json.loads(p9r.read_text())
                if d9r["timeout"] == 0:
                    continue
                retry_jobs.append((oi, wm, tl, d9r["to_masks"], f"{stem}_retry"))
            else:
                retry_jobs.append((oi, wm, tl, d9["to_masks"], f"{stem}_retry"))
        else:
            new_jobs.append((oi, wm, tl, None, stem))

    # Schedule retry jobs first, then new jobs largest-first for balanced parallel tail
    new_jobs.sort(key=lambda x: -len(make_c_units_and_masks(stab_orbs[x[0]], x[1])[1]))
    jobs = retry_jobs + new_jobs
    print(
        f"Chunk 9 c5 (1,1,1) sw=1 [{CUTS_VERSION}]: {len(jobs)} jobs "
        f"(retry={len(retry_jobs)}, new={len(new_jobs)}, tl={tl}s, workers={workers})",
        flush=True,
    )

    t_all = time.perf_counter()
    done = 0
    tot_lp = tot_milp = tot_feas = tot_to = 0
    if jobs:
        with concurrent.futures.ProcessPoolExecutor(
            max_workers=workers, initializer=_init_worker, initargs=(stab_orbs,)
        ) as pool:
            for rec in pool.map(solve_case, jobs):
                done += 1
                tot_lp += rec["lp_inf"]
                tot_milp += rec["milp_inf"]
                tot_feas += rec["feas"]
                tot_to += rec["timeout"]
                if (
                    done % 10 == 0
                    or rec["is_retry"]
                    or rec["feas"] > 0
                    or rec["timeout"] > 0
                    or done == len(jobs)
                ):
                    rtag = "R" if rec["is_retry"] else "N"
                    print(
                        f"  [{done:3d}/{len(jobs)}] {rtag} oi={rec['oi']:02d} wm={rec['wmask']:02d} "
                        f"w3={rec['n_w3']} m={rec['n_masks']:3d} | LP={rec['lp_inf']:3d} MILP={rec['milp_inf']:3d} "
                        f"F={rec['feas']} TO={rec['timeout']:2d} | {rec['elapsed_sec']:5.1f}s "
                        f"(cum: LP={tot_lp} M={tot_milp} F={tot_feas} TO={tot_to})",
                        flush=True,
                    )
                if rec["feas"] > 0:
                    print(
                        f"  *** FEASIBLE WITNESS FOUND in oi={rec['oi']:02d} wm={rec['wmask']:02d}!! ***",
                        flush=True,
                    )

    elapsed = time.perf_counter() - t_all
    print(
        f"RUN DONE: {done} jobs in {elapsed:.1f}s | LP={tot_lp} MILP={tot_milp} FEAS={tot_feas} TO={tot_to}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
