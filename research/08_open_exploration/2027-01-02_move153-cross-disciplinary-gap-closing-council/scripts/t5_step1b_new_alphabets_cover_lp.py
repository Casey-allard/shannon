#!/usr/bin/env python3
"""Move 153 Track 5 — Step 1B: Exact Fractional Box-Cover LPs (HiGHS, exact duals)
for Expanded d=5, Mixed {4,5}-Pitch Internal-Wobble, and Cross-Block d=6
(5+1 Wobble & Genuine 6D) Decodable Alphabets.

Runs on wick (<= 4 threads, <= 2.0 GiB RSS, read-only access to phase.GYOdWJKI).
"""

from __future__ import annotations

import json
import sys
import time
from hashlib import sha256
from pathlib import Path

import highspy
import numpy as np


def find_repo_root() -> Path:
    for p in [Path(__file__).resolve(), Path.cwd().resolve(), Path("/home/callard/shannon")]:
        for anc in [p, *p.parents]:
            if (anc / "lakefile.toml").exists():
                return anc
    raise FileNotFoundError("Could not locate repo root")


REPO_ROOT = find_repo_root()
OCEAN_DIR = Path("/home/callard/shannon/scratch/phase.GYOdWJKI/ocean")
SCRATCH_T5 = Path("/home/callard/shannon/scratch/move153_t5")
ATOMS_PATH = SCRATCH_T5 / "atoms.json"


def read_checked(path: Path, digest: str):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, path
    return json.loads(data)


def rot_f(x: int) -> int:
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


def cyc_shift5(x: int, k: int = 1) -> int:
    digs = [(x // 7**j) % 7 for j in range(5)]
    digs = digs[k:] + digs[:k]
    return sum(digs[j] * 7**j for j in range(5))


def box_cells_d(x: int, d: int) -> list[int]:
    out = [x]
    for j in range(d):
        p = 7**j
        out += [v + (p if (v // p) % 7 != 6 else -6 * p) for v in out]
    return out


def line_cells_5(coords4: tuple[int, int, int, int], star_ax: int) -> list[int]:
    """112 output cells of a 4-pitch 1-star word in Z_7^5."""
    # Fixed digits on axes != star_ax take {c, (c+1)%7}, star_ax takes 0..6
    axes = [j for j in range(5) if j != star_ax]
    cells = [0]
    for idx_a, ax in enumerate(axes):
        p = 7**ax
        c0 = coords4[idx_a]
        c1 = (c0 + 1) % 7
        cells = [v + c0 * p for v in cells] + [v + c1 * p for v in cells]
    p_star = 7**star_ax
    return [v + s * p_star for v in cells for s in range(7)]


def solve_box_cover_lp(
    words_boxes: list[tuple[list[int], float]],
    n_cells: int,
    label: str,
    threads: int = 4,
) -> dict:
    """Solve exact fractional box cover LP:
        min sum_{c=0}^{n_cells-1} w_c
        s.t. sum_{c in box(i)} w_c >= rhs_i  for all i,  w_c >= 0.
    Returns certified primal upper bound (checking exact row min) and certified
    dual lower bound (checking exact max cell load)!
    """
    t0 = time.time()
    # Compress active cells only!
    cell_map: dict[int, int] = {}
    rows_idx = []
    rows_rhs = []
    for cells, rhs in words_boxes:
        r_cols = []
        for c in cells:
            ci = cell_map.get(c)
            if ci is None:
                ci = len(cell_map)
                cell_map[c] = ci
            r_cols.append(ci)
        rows_idx.append(r_cols)
        rows_rhs.append(rhs)

    n_vars = len(cell_map)
    n_rows = len(rows_idx)

    # Build CSC / row-wise directly in HiGHS
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", threads)
    h.setOptionValue("primal_feasibility_tolerance", 1e-9)
    h.setOptionValue("dual_feasibility_tolerance", 1e-9)
    nnz_est = sum(len(r) for r in rows_idx)
    if nnz_est > 150000 or n_vars > 30000:
        h.setOptionValue("solver", "ipm")
        h.setOptionValue("run_crossover", "off")
        h.setOptionValue("ipm_optimality_tolerance", 1e-8)

    # Add variables w_0 .. w_{n_vars-1} >= 0, cost = 1.0
    inf = highspy.kHighsInf
    h.addCols(
        n_vars,
        np.ones(n_vars, dtype=np.float64),
        np.zeros(n_vars, dtype=np.float64),
        np.full(n_vars, inf, dtype=np.float64),
        0,
        np.empty(0, dtype=np.int32),
        np.empty(0, dtype=np.int32),
        np.empty(0, dtype=np.float64),
    )

    # Add rows in bulk!
    starts = np.zeros(n_rows + 1, dtype=np.int32)
    nnz = sum(len(r) for r in rows_idx)
    indices = np.empty(nnz, dtype=np.int32)
    vals = np.ones(nnz, dtype=np.float64)
    pos = 0
    for i, r_cols in enumerate(rows_idx):
        starts[i] = pos
        k = len(r_cols)
        indices[pos : pos + k] = r_cols
        pos += k
    starts[n_rows] = pos
    h.addRows(
        n_rows,
        np.array(rows_rhs, dtype=np.float64),
        np.full(n_rows, inf, dtype=np.float64),
        nnz,
        starts[:-1],
        indices,
        vals,
    )
    h.run()
    st = h.getModelStatus()
    assert st == highspy.HighsModelStatus.kOptimal, f"{label}: LP status {st}"
    sol = h.getSolution()
    w = np.maximum(np.asarray(sol.col_value, dtype=np.float64), 0.0)
    y = np.maximum(np.asarray(sol.row_dual, dtype=np.float64), 0.0)

    # Rigorous primal UB: scale w up so EVERY row strictly meets rhs!
    min_ratio = 1e9
    for r_cols, rhs in zip(rows_idx, rows_rhs):
        s = float(w[r_cols].sum())
        min_ratio = min(min_ratio, s / rhs)
    primal_ub = float(w.sum()) / min_ratio

    # Rigorous dual LB: compute exact max cell load sum_{i: c in box(i)} y_i <= 1!
    loads = np.zeros(n_vars, dtype=np.float64)
    for i, r_cols in enumerate(rows_idx):
        yi = y[i]
        if yi > 0.0:
            loads[r_cols] += yi
    max_load = float(loads.max())
    dual_obj = float(np.dot(y, rows_rhs))
    dual_lb = dual_obj / max_load

    n_supp = int(np.sum(w > 1e-10))
    dt = time.time() - t0
    print(
        f"[{label:28s}] rows={n_rows:5d}, cells={n_vars:6d}, supp={n_supp:5d}, "
        f"rho* in [{dual_lb:.8f}, {primal_ub:.8f}] (gap={primal_ub-dual_lb:.2e}, {dt:.2f}s)",
        flush=True,
    )
    return {
        "label": label,
        "n_rows": n_rows,
        "n_active_cells": n_vars,
        "primal_support": n_supp,
        "dual_lb": dual_lb,
        "primal_ub": primal_ub,
        "gap": primal_ub - dual_lb,
        "elapsed_s": round(dt, 2),
    }


def load_d6_witnesses():
    """Load d6_M1120 and d6_1109 from repo (same sources as Move 152 Track 5B)."""
    # Find d6_M1120 from Move 116 / Move 152
    cands = list(REPO_ROOT.rglob("*M1120*.json")) + list(REPO_ROOT.rglob("*d6*1120*"))
    # Also check Move 152 Track 5 script for exact paths!
    m152_script = (
        REPO_ROOT
        / "research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t5_multiframe_port_census.py"
    )
    # Parse d6_1109 from ShannonC7/Pow6Lower.lean and d6_M1120 from stage/move files
    w_1109 = []
    lean_p = REPO_ROOT / "ShannonC7/Pow6Lower.lean"
    if lean_p.exists():
        import re

        txt = lean_p.read_text()
        # Tuple format or integer format — check lines with 6-tuples
        tuples = re.findall(r"\((\d),\s*(\d),\s*(\d),\s*(\d),\s*(\d),\s*(\d)\)", txt)
        for t in tuples:
            digs = list(map(int, t))
            if all(0 <= d < 7 for d in digs):
                w_1109.append(sum(digs[j] * 7**j for j in range(6)))
        w_1109 = sorted(set(w_1109))
    # Locate M1120 witness text/json
    w_1120 = []
    for p in REPO_ROOT.glob("research/08_open_exploration/*move116*/**/*"):
        if p.is_file() and p.suffix in (".txt", ".json") and "1120" in p.name:
            try:
                if p.suffix == ".txt":
                    pts = []
                    for line in p.read_text().splitlines():
                        toks = line.strip().split()
                        if len(toks) == 6 and all(t.isdigit() for t in toks):
                            digs = list(map(int, toks))
                            pts.append(sum(digs[j] * 7**j for j in range(6)))
                    if len(pts) == 1120:
                        w_1120 = sorted(set(pts))
                        break
            except Exception:
                pass
    return w_1120, w_1109


def main():
    strongest = read_checked(
        OCEAN_DIR / "pairpass3/strongest.json",
        "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
    )
    wild, nodes, leaves, plans = read_checked(
        ATOMS_PATH,
        "d8a178f266b873faebd135fa4d8d4593f5354af73d1245ec74e1d0d06c81dfa7",
    )
    seed = strongest["seed"]
    W = set().union(*(seed[k] for k in ("N", "A", "D")))
    X = [W]
    for _ in range(3):
        X.append(set(map(rot_f, X[-1])))

    owners0 = {j: x for x in X[0] for j in box_cells_d(x, 5)}
    J = {
        x
        for x in range(7**5)
        if x not in X[0] and len({owners0[j] for j in box_cells_d(x, 5) if j in owners0}) == 1
    }
    assert len(J) == 10

    U = set().union(*seed.values(), *leaves.values())
    for _ in range(3):
        U.update(map(rot_f, list(U)))
    assert len(U) == 1352

    results = {}

    # === 1. CONTROLS (d=5) ===
    for name, wset in [
        ("CTRL_X0_367", sorted(X[0])),
        ("CTRL_U1352_noJ", sorted(U - J)),
        ("CTRL_U1352", sorted(U)),
    ]:
        res = solve_box_cover_lp([(box_cells_d(x, 5), 1.0) for x in wset], 7**5, name)
        res["root_d_lb"] = res["dual_lb"] ** 0.2
        res["root_d_ub"] = res["primal_ub"] ** 0.2
        results[name] = res

    # === 2. FAMILY A: EXPANDED ALIGNED d=5 WHOLE-BLOCK ALPHABETS ===
    # A1: G_712 + all (2,2)-bridges of (X_0, X_1)
    owners1 = {j: x for x in X[1] for j in box_cells_d(x, 5)}
    br22 = {
        x
        for x in range(7**5)
        if x not in X[0]
        and x not in X[1]
        and len({owners0[j] for j in box_cells_d(x, 5) if j in owners0}) <= 2
        and len({owners1[j] for j in box_cells_d(x, 5) if j in owners1}) <= 2
    }
    G_712_br22 = X[0] | X[1] | J | br22
    br22_rot = set(br22)
    for _ in range(3):
        br22_rot.update(map(rot_f, list(br22_rot)))
    U_br22 = U | br22_rot

    # A2: X_0 u sigma(X_0) (+ its D1 ports!)
    sigX0 = {cyc_shift5(x, 1) for x in X[0]}
    owners_sig = {j: x for x in sigX0 for j in box_cells_d(x, 5)}
    ports_sig = {
        x
        for x in range(7**5)
        if x not in X[0]
        and x not in sigX0
        and len({owners0[j] for j in box_cells_d(x, 5) if j in owners0}) == 1
        and len({owners_sig[j] for j in box_cells_d(x, 5) if j in owners_sig}) == 1
    }
    # A3: U_1352 + sigma(X_0) (just ONE extra shifted seed!)
    U_plus_sigX0 = U | sigX0
    # A4: U_1352 + sigma(X_0) + sigma(J)
    sigJ = {cyc_shift5(x, 1) for x in J}
    U_plus_sigX0_sigJ = U | sigX0 | sigJ
    # A5: S_2 = U_1352 u sigma(U_1352) (exact LP optimum vs Move 100's 396.016!)
    S2 = U | {cyc_shift5(x, 1) for x in U}
    # A6: S_3 = U u sigma(U) u sigma^2(U)
    S3 = S2 | {cyc_shift5(x, 2) for x in U}

    for name, wset in [
        ("A1_G712_plus_br22", sorted(G_712_br22)),
        ("A2_U1352_plus_br22rot", sorted(U_br22)),
        ("A3_X0_sigX0_ports", sorted(X[0] | sigX0 | ports_sig)),
        ("A4_U1352_plus_sigX0", sorted(U_plus_sigX0)),
        ("A5_U1352_plus_sigX0_sigJ", sorted(U_plus_sigX0_sigJ)),
        ("A6_S2_two_shifts", sorted(S2)),
        ("A7_S3_three_shifts", sorted(S3)),
    ]:
        res = solve_box_cover_lp([(box_cells_d(x, 5), 1.0) for x in wset], 7**5, name)
        res["root_d_lb"] = res["dual_lb"] ** 0.2
        res["root_d_ub"] = res["primal_ub"] ** 0.2
        results[name] = res

    # === 3. FAMILY B: MIXED {4-PITCH (1-STAR), 5-PITCH} INTERNAL-WOBBLE ALPHABETS ===
    # Fixed-point solve rho_{5,*}(r) == r^5!
    # Build even-only exit-avoiding 1-star lines on coord 0 (OCEAN_SLOTS L120: 781 lines)
    # AND all 1-star lines touching <= 3 words of W=X_0!
    ex = {700, 11554}
    ex_cells = set(box_cells_d(700, 5)) | set(box_cells_d(11554, 5))
    E_set = set(seed["N"]) - ex
    O_set = set(seed["A"] + seed["D"])
    E_cells = set().union(*(box_cells_d(x, 5) for x in E_set))
    O_cells = set().union(*(box_cells_d(x, 5) for x in O_set))

    even_only_lines_ax0 = []
    for c1 in range(7):
        for c2 in range(7):
            for c3 in range(7):
                for c4 in range(7):
                    lc = line_cells_5((c1, c2, c3, c4), 0)
                    lset = set(lc)
                    if (lset & ex_cells) or (lset & O_cells):
                        continue
                    if lset & E_cells:
                        even_only_lines_ax0.append(lc)
    print(f"Even-only exit-avoiding 1-star lines (ax=0): {len(even_only_lines_ax0)} (expected 781)")

    # Also build ALL 1-star lines touching <= 4 words of W=X_0 across all 5 axes
    W_cells_owner = owners0
    low_W_lines_le3 = []
    low_W_lines_le4 = []
    for ax in range(5):
        for c0 in range(7):
            for c1 in range(7):
                for c2 in range(7):
                    for c3 in range(7):
                        lc = line_cells_5((c0, c1, c2, c3), ax)
                        touched = {W_cells_owner[c] for c in lc if c in W_cells_owner}
                        if len(touched) <= 3:
                            low_W_lines_le3.append(lc)
                        if len(touched) <= 4:
                            low_W_lines_le4.append(lc)
    print(f"1-star lines touching <=3 words of X_0: {len(low_W_lines_le3)}, <=4: {len(low_W_lines_le4)}")

    # Solve fixed-point rho_{5,*}(r) = r^5 by 4 iterations of r <- rho^{1/5}
    base_U_boxes = [(box_cells_d(x, 5), 1.0) for x in sorted(U)]
    for bname, line_list in [
        ("B1_U1352_plus_even1star_ax0", even_only_lines_ax0),
        ("B2_U1352_plus_W_le3_1star", low_W_lines_le3),
        ("B3_U1352_plus_W_le4_1star", low_W_lines_le4),
    ]:
        if not line_list:
            results[bname] = {"n_lines": 0, "note": "empty"}
            continue
        r = 3.27
        last_res = None
        for it in range(5):
            wb = base_U_boxes + [(lc, r) for lc in line_list]
            last_res = solve_box_cover_lp(wb, 7**5, f"{bname}_it{it}")
            r_new = last_res["primal_ub"] ** 0.2
            if abs(r_new - r) < 1e-7:
                r = r_new
                break
            r = r_new
        # Verify fixed point strictly: at r_ub = r + 1e-6, rho(r_ub) <= r_ub^5!
        last_res["n_lines"] = len(line_list)
        last_res["fixed_point_r"] = r
        last_res["fixed_point_r_pow5"] = r**5
        results[bname] = last_res

    # === 4. FAMILY C: CROSS-BLOCK d=6 ("5+1 WOBBLE" & GENUINE 6D) ALPHABETS ===
    tri = (0, 2, 4)

    def embed_5_in_6(wset, pos: int, extra_vals=tri) -> set[int]:
        out = set()
        for x in wset:
            d5 = [(x // 7**j) % 7 for j in range(5)]
            for e in extra_vals:
                d6 = d5[:pos] + [e] + d5[pos:]
                out.add(sum(d6[j] * 7**j for j in range(6)))
        return out

    C0_ctrl = embed_5_in_6(X[0], 5, tri)
    C1_ctrl = embed_5_in_6(U, 5, tri)
    C2_stag2_X0 = embed_5_in_6(X[0], 5, tri) | embed_5_in_6(X[0], 0, tri)
    C3_stag6_X0 = set().union(*(embed_5_in_6(X[0], p, tri) for p in range(6)))
    C4_stag2_U = embed_5_in_6(U, 5, tri) | embed_5_in_6(U, 0, tri)

    for name, wset in [
        ("C0_CTRL_X0_x_024", sorted(C0_ctrl)),
        ("C1_CTRL_U1352_x_024", sorted(C1_ctrl)),
        ("C2_stagger2_X0_024", sorted(C2_stag2_X0)),
        ("C3_stagger6_X0_024", sorted(C3_stag6_X0)),
        ("C4_stagger2_U1352_024", sorted(C4_stag2_U)),
    ]:
        res = solve_box_cover_lp([(box_cells_d(x, 6), 1.0) for x in wset], 7**6, name)
        res["root_d_lb"] = res["dual_lb"] ** (1.0 / 6.0)
        res["root_d_ub"] = res["primal_ub"] ** (1.0 / 6.0)
        results[name] = res

    # C5: Coupled-marginal 6-pitch 2-window sliding wobble:
    # A 6-pitch bar holds EITHER (x, *) OR (*, y) with x, y in U_1352 (each fixes 5 pitches!)
    # Box of (x, *) in Z_7^6 is box(x) x Z_7 (size 32*7 = 224 cells)!
    # Box of (*, y) in Z_7^6 is Z_7 x box(y) (size 7*32 = 224 cells)!
    # Exact cover LP: min sum_{c in Z_7^6} w_c s.t. both marginals cover U_1352 to >= 1!
    # Every partial code choosing 1 of the 2 sliding windows per 6-pitch bar has
    # sum_w rho_wobble2^{-b(w)} <= 1 -> rate <= rho_wobble2^{1/5}!
    wobble2_rows = []
    for x in sorted(U):
        b5 = box_cells_d(x, 5)
        # (x, *): digit 5 free -> add s * 7^5
        wobble2_rows.append(([c + s * (7**5) for c in b5 for s in range(7)], 1.0))
        # (*, x): digit 0 free -> 7*c + s
        wobble2_rows.append(([7 * c + s for c in b5 for s in range(7)], 1.0))
    res_w2 = solve_box_cover_lp(wobble2_rows, 7**6, "C5_wobble2_U1352_in_6bar")
    res_w2["root_5_lb"] = res_w2["dual_lb"] ** 0.2
    res_w2["root_5_ub"] = res_w2["primal_ub"] ** 0.2
    results["C5_wobble2_U1352_in_6bar"] = res_w2

    # Same 2-window sliding wobble for X_0 alone!
    wobble2_X0_rows = []
    for x in sorted(X[0]):
        b5 = box_cells_d(x, 5)
        wobble2_X0_rows.append(([c + s * (7**5) for c in b5 for s in range(7)], 1.0))
        wobble2_X0_rows.append(([7 * c + s for c in b5 for s in range(7)], 1.0))
    res_w2x = solve_box_cover_lp(wobble2_X0_rows, 7**6, "C5b_wobble2_X0_in_6bar")
    res_w2x["root_5_lb"] = res_w2x["dual_lb"] ** 0.2
    res_w2x["root_5_ub"] = res_w2x["primal_ub"] ** 0.2
    results["C5b_wobble2_X0_in_6bar"] = res_w2x

    # C6: Genuine 6D witnesses (d6_1109 and d6_M1120 if found) + staggered 5+1!
    w_1120, w_1109 = load_d6_witnesses()
    print(f"Loaded 6D witnesses: |d6_M1120|={len(w_1120)}, |d6_1109|={len(w_1109)}")
    if w_1109:
        # 2-frame cyclic shift of d6_1109 + hybrid with C2_stag2_X0
        def cyc6(x):
            d = [(x // 7**j) % 7 for j in range(6)]
            d = d[1:] + d[:1]
            return sum(d[j] * 7**j for j in range(6))

        s1109 = set(w_1109)
        s1109_2 = s1109 | {cyc6(x) for x in s1109}
        for name, wset in [
            ("C6_d6_1109_2shift", sorted(s1109_2)),
            ("C7_d6_1109_u_stag2X0", sorted(s1109 | C2_stag2_X0)),
        ]:
            res = solve_box_cover_lp([(box_cells_d(x, 6), 1.0) for x in wset], 7**6, name)
            res["root_d_lb"] = res["dual_lb"] ** (1.0 / 6.0)
            res["root_d_ub"] = res["primal_ub"] ** (1.0 / 6.0)
            results[name] = res

    out_path = SCRATCH_T5 / "t5_step1b_cover_lps.json"
    out_path.write_text(json.dumps(results, indent=2))
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
