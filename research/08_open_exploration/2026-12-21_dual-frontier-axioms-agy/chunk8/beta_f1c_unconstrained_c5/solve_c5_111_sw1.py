#!/usr/bin/env python3
"""Exact proof runner for C_7^3 ⊠ C_5 m = [9,9,24,9,24] on c5 (1,1,1) sw=1 (n=686).

Exact theorem chain:
  1. K_2 = {2,3} is a clique in C_5, so S_{2,3} = S_2 ∪ S_3 is an IS of C_7^3 of size 24+9 = 33 = alpha(C_7^3).
  2. For every axis in {a,b,c}, let t(i) = |S_{2,3} ∩ {coord=i}|. Since every pair t(i)+t(i+1) <= alpha(C_7^2) = 10
     and sum_{i=0}^6 t(i) = 33, we have:
       - t(i) >= 33 - 3*10 = 3 and t(i) <= 10 - 3 = 7 for all i;
       - sum_i (10 - (t(i)+t(i+1))) = 70 - 66 = 4, so at least 3 cyclic c-pairs satisfy t(c)+t(c+1) = 10.
     Same holds for S_{1,2} (m_1 + m_2 = 33 = alpha(C_7^3)): u(i) >= 3, u(i) <= 7 for all 3 axes.
  3. Since c-translations commute with sigma(a,b,c,w) = (b,a,c,(1-w)%5), WLOG t(0) + t(1) = 10,
     so S_{2,3}(c in {0,1}) is a 10-IS of C_7^2.
  4. Modulo G = <diag-trans, neg, swap> (order 28, commuting with sigma), there are EXACTLY 36 orbits of I_10(C_7^2).
  5. Under sigma, (a,b,c,3) is self-conflicting if a-b in {1,6} mod 7, and requires (b,a,c,3) in S_{2,3}(0,1) otherwise.
     Hence every point of I_10 either is forced to w=2, or belongs to a diagonal/mirror unit assigned jointly to w=2 or w=3.
     Across all 36 orbits this gives EXACTLY 154 (oi, wmask) cases.
  6. For each (oi, wmask), splitting c in {0,1} modulo Stab_G(w2, w3) and tau(c=0 <-> c=1) (so t(0) in {5,6,7})
     gives a finite exhaustive disjunction of column-reduced LP/MILP subproblems.
     Every single HiGHS status=2 receipt (or TO / FEAS) is saved to JSON on disk!

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error solve_c5_111_sw1.py [tl] [case_start] [case_end]
"""
from __future__ import annotations

import concurrent.futures
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix, lil_matrix, vstack

OUT_DIR = Path(__file__).resolve().parent
REC_DIR = OUT_DIR / "receipts_c5_111_sw1"
CHUNK6_DIR = OUT_DIR.parents[1] / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402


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


def build_c5_system() -> dict[str, Any]:
    qc = s6.build_z2_quotient("c5", (1, 1, 1), True, add_fiber_cuts=True)
    n, pt_to_orb, orbs, mw = qc["n_orbits"], qc["pt_to_orb"], qc["orbs"], qc["mw"]
    assert n == 686

    # Extra (2x7x7) x C_5 <= alpha(C_7^2 ⊠ C_5) = 23 cuts
    extra_ub: dict[tuple[tuple[int, int], ...], float] = {}
    for i in range(7):
        for pts in [
            [((i + di) % 7, j, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
            [(j, (i + di) % 7, k, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
            [(j, k, (i + di) % 7, w) for di in (0, 1) for j in range(7) for k in range(7) for w in range(5)],
        ]:
            cnt: dict[int, int] = {}
            for p in pts:
                oid = pt_to_orb.get(p)
                if oid is not None:
                    cnt[oid] = cnt.get(oid, 0) + 1
            if sum(cnt.values()) > 23:
                extra_ub[tuple(sorted(cnt.items()))] = 23.0

    # Valid lower-bound cuts: t(ax, i) >= 3 and u(ax, i) >= 3 (from m_2+m_3=33, m_1+m_2=33, pairs<=10)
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
    for r, k in enumerate(keys):
        for idx, c in k:
            M2[r, idx] = float(c)
    for r, cnt_t in enumerate(t_cuts):
        for idx, c in cnt_t.items():
            M2[len(keys) + r, idx] = float(c)

    Ms = vstack([qc["M"], M2.tocsc()]).tocsc()
    ubs = np.concatenate([qc["ub"], np.full(len(keys), 23.0), np.full(len(t_cuts), -3.0)])

    # Exact quotient adjacency lists for O(1) variable fixing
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
    }


def make_c_units_and_masks(s: tuple[int, ...], wmask: int) -> tuple[list[tuple[int, tuple[int, ...]]], list[int], int, int]:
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


_G: dict[str, Any] = {}


def _init_worker(stab_orbs: list[tuple[int, ...]]) -> None:
    _G["sys"] = build_c5_system()
    _G["stab_orbs"] = stab_orbs
    _G["m_tgt"] = np.array([9.0, 9.0, 24.0, 9.0, 24.0])


def solve_case(args: tuple[int, int, float, list[int] | None]) -> dict[str, Any]:
    oi, wmask, tl, only_masks = args
    sys_d = _G["sys"]
    n, pt_to_orb, orbs, mw = sys_d["n"], sys_d["pt_to_orb"], sys_d["orbs"], sys_d["mw"]
    Ms_csr, Ms_csc, ubs, adj, in_c01_w23 = sys_d["Ms_csr"], sys_d["Ms_csc"], sys_d["ubs"], sys_d["adj"], sys_d["in_c01_w23"]
    m_tgt = _G["m_tgt"]

    c_units, all_masks, n_w3, n_perms = make_c_units_and_masks(_G["stab_orbs"][oi], wmask)
    masks = all_masks if only_masks is None else only_masks

    t0 = time.perf_counter()
    lp_inf = milp_inf = feas = to = 0
    to_masks: list[int] = []
    feas_records: list[dict[str, Any]] = []
    # Store compact per-mask status code: 20 = LP status 2, 21 = MILP status 2, 0 = FEAS, other = MILP status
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
        # Remove in_c01_w23 items that are pinned, THEN check if any pinned vertex conflicts with another pinned vertex!
        conflict_set = set()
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
        rhs_eq = m_tgt - mw @ x_pin
        if np.any(rhs_eq < -1e-9):
            lp_inf += 1
            mask_receipts.append([cm, 2, "RHS_EQ"])
            continue
        rhs_ub = ubs - Ms_csr @ x_pin
        M_f = Ms_csc[:, free]
        mw_f = mw[:, free]
        row_nnz = np.diff(M_f.tocsr().indptr)
        # Only rows with NO remaining free variables and violated rhs are trivially infeasible!
        if np.any(rhs_ub[row_nnz == 0] < -1e-9):
            lp_inf += 1
            mask_receipts.append([cm, 2, "RHS_ZERO_ROW"])
            continue
        keep_r = np.nonzero(row_nnz > 0)[0]
        M_f2 = M_f.tocsr()[keep_r, :].tocsc()
        ub_f2 = rhs_ub[keep_r]

        rlp = linprog(np.zeros(len(free)), A_ub=M_f2, b_ub=ub_f2, A_eq=mw_f, b_eq=rhs_eq, bounds=(0, 1), method="highs")
        if rlp.status == 2:
            lp_inf += 1
            mask_receipts.append([cm, 2, "LP"])
            continue
        res = milp(
            np.zeros(len(free)),
            integrality=np.ones(len(free), int),
            bounds=Bounds(0, 1),
            constraints=[LinearConstraint(M_f2, -np.inf, ub_f2), LinearConstraint(mw_f, rhs_eq, rhs_eq)],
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
        "lp_inf": lp_inf,
        "milp_inf": milp_inf,
        "feas": feas,
        "timeout": to,
        "to_masks": to_masks,
        "feas_records": feas_records,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "mask_receipts": mask_receipts,
    }
    REC_DIR.mkdir(parents=True, exist_ok=True)
    tag = f"oi{oi:02d}_wm{wmask:02d}" + ("_retry" if only_masks is not None else "")
    with open(REC_DIR / f"{tag}.json", "w") as f:
        json.dump(rec, f)
    return {k: v for k, v in rec.items() if k != "mask_receipts"}


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "pass1"
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 8.0
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 7

    stab_orbs = get_stab_orbits()
    all_cases: list[tuple[int, int]] = []
    for oi, s in enumerate(stab_orbs):
        _, units = get_w_units(s)
        for wm in range(1 << len(units)):
            all_cases.append((oi, wm))
    assert len(all_cases) == 154

    REC_DIR.mkdir(parents=True, exist_ok=True)
    jobs: list[tuple[int, int, float, list[int] | None]] = []
    if mode == "pass1":
        for oi, wm in all_cases:
            p = REC_DIR / f"oi{oi:02d}_wm{wm:02d}.json"
            if p.exists():
                continue
            jobs.append((oi, wm, tl, None))
    elif mode == "retry":
        for oi, wm in all_cases:
            p = REC_DIR / f"oi{oi:02d}_wm{wm:02d}.json"
            if not p.exists():
                continue
            d = json.loads(p.read_text())
            if d["timeout"] > 0:
                jobs.append((oi, wm, tl, d["to_masks"]))

    print(f"c5 (1,1,1) sw=1 mode={mode}: {len(jobs)} jobs (tl={tl}s, workers={workers})", flush=True)
    t_all = time.perf_counter()
    done = 0
    tot_lp = tot_milp = tot_feas = tot_to = 0
    if jobs:
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(stab_orbs,)) as pool:
            for rec in pool.map(solve_case, jobs):
                done += 1
                tot_lp += rec["lp_inf"]
                tot_milp += rec["milp_inf"]
                tot_feas += rec["feas"]
                tot_to += rec["timeout"]
                if done % 10 == 0 or rec["feas"] > 0 or rec["timeout"] > 0 or done == len(jobs):
                    print(
                        f"  [{done:3d}/{len(jobs)}] oi={rec['oi']:02d} wm={rec['wmask']:02d} w3={rec['n_w3']} m={rec['n_masks']:3d} "
                        f"| LP={rec['lp_inf']:3d} MILP={rec['milp_inf']:3d} F={rec['feas']} TO={rec['timeout']:2d} "
                        f"| {rec['elapsed_sec']:5.1f}s (cum: LP={tot_lp} M={tot_milp} F={tot_feas} TO={tot_to})",
                        flush=True,
                    )
                if rec["feas"] > 0:
                    print(f"  *** FEASIBLE WITNESS FOUND in oi={rec['oi']} wm={rec['wmask']}!! ***", flush=True)
    print(f"DONE mode={mode}: {done} jobs in {time.perf_counter()-t_all:.1f}s | LP={tot_lp} MILP={tot_milp} FEAS={tot_feas} TO={tot_to}", flush=True)

    # Aggregate global status from ALL files in REC_DIR
    s_lp = s_milp = s_feas = s_to = s_done = 0
    rem_to = []
    feas_all = []
    for oi, wm in all_cases:
        p = REC_DIR / f"oi{oi:02d}_wm{wm:02d}.json"
        if not p.exists():
            continue
        s_done += 1
        d = json.loads(p.read_text())
        pr = REC_DIR / f"oi{oi:02d}_wm{wm:02d}_retry.json"
        lp_c, m_c, f_c, t_c = d["lp_inf"], d["milp_inf"], d["feas"], d["timeout"]
        if pr.exists():
            dr = json.loads(pr.read_text())
            lp_c += dr["lp_inf"]
            m_c += dr["milp_inf"]
            f_c += dr["feas"]
            t_c = dr["timeout"]
            if dr["feas_records"]:
                feas_all.extend(dr["feas_records"])
            if t_c > 0:
                rem_to.append({"oi": oi, "wmask": wm, "to_masks": dr["to_masks"]})
        elif t_c > 0:
            rem_to.append({"oi": oi, "wmask": wm, "to_masks": d["to_masks"]})
        if d["feas_records"]:
            feas_all.extend(d["feas_records"])
        s_lp += lp_c
        s_milp += m_c
        s_feas += f_c
        s_to += t_c

    summary = {
        "cases_completed": s_done,
        "cases_total": 154,
        "lp_inf": s_lp,
        "milp_inf": s_milp,
        "status2_total": s_lp + s_milp,
        "feas": s_feas,
        "timeout": s_to,
        "remaining_to_cases": rem_to,
        "feas_records": feas_all,
    }
    with open(OUT_DIR / "c5_111_sw1_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"GLOBAL: {s_done}/154 cases | status=2: {s_lp+s_milp} (LP={s_lp}, MILP={s_milp}) | FEAS={s_feas} | TO={s_to}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
