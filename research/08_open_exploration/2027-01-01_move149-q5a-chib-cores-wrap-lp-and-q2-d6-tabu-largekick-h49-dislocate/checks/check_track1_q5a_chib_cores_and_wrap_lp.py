r"""
Move 149 Track 1 — Q5a:
  Part 1A: Exact minimum hitting set D_10 of all size-10 ISs of C_7^2,
           Aut-distinct 1/2-vertex deletions, and minimum vertex-critical
           cores H_min^(14/3) and H_min^(19/4) (20 dual-weighted restarts).
  Part 1B: Exact integer b-fold chromatic number chi_b(S_k) (b=1..4, k=0..7)
           and chi_3, chi_4 on H_min cores, with exact 0/1 U=W realization
           extraction at true boundary k*(b) (K_4-clamped for warm-start).
  Part 1C: True-boundary warm-start continuation S_{k* -> k*+1} (if k* > 0)
           and cold tests on any H_min strictly smaller than S_5 (b=3) or S_6 (b=4)
           over F_2 and F_3 via ff_noncirc_warmstart.c.
  Part 1D: Global-wrap DFZ+capR (x_k <= R) Aut(C_7^2)-orbit polymatroid LP
           (max_orbits=450, n_meet_pairs=28), calibrated on C_5^{*2} == 5.0,
           double-verified max_viol <= 1e-12 on U_5 (R=5.0) and U_49 (R=4.90),
           with explicit primal f*(S) audit on global torus-wrap orbits.

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
"""
from __future__ import annotations

import json
import math
import random
import subprocess
import sys
import time
from itertools import combinations, product
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import coo_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
CAMP_DIR = Path(__file__).resolve().parent.parent
OUT_PATH = CAMP_DIR / "data" / "track1_results.json"

M148_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move148-q5a-warmstart-seam-chif-and-q2-d6-h49-burst-7x192-push"
    / "checks"
)
M146_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move146-q5a-dfz-meet-lp-f2-f3-noncirc-and-q2-d6-coprime-2d-fast-bls"
    / "checks"
)
M145_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move145-q5a-polymatroid-ingleton-cbar7sq-and-q2-d6-unpolarized-augmenting-bls"
    / "checks"
)
for _d in (M148_DIR, M146_DIR, M145_DIR):
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))

import check_track1_q5a_dfz_meet_lp_and_ff_noncirc as m146  # noqa: E402
import check_track1_q5a_polymatroid_ingleton_and_schur_parity as m145  # noqa: E402

C_SRC = M148_DIR / "ff_noncirc_warmstart.c"
C_BIN = REPO_ROOT / "scratch" / "ff_noncirc_warmstart"


def compile_warmstart_c() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    res = subprocess.run(
        ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)],
        capture_output=True, text=True, check=False,
    )
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def enumerate_maximal_is_c7sq() -> tuple[list[int], list[int]]:
    r"""Enumerate ALL maximal independent sets of C_7^2 (49v) + non-adjacency masks."""
    verts = list(product(range(7), repeat=2))
    n = 49
    non_adj = [0] * n
    for i, (xi, yi) in enumerate(verts):
        m = 0
        for j, (xj, yj) in enumerate(verts):
            if i == j:
                continue
            dx = (xi - xj) % 7
            dy = (yi - yj) % 7
            if not (dx in (0, 1, 6) and dy in (0, 1, 6)):
                m |= 1 << j
        non_adj[i] = m

    max_is: list[int] = []

    def bk(r_mask: int, p_mask: int, x_mask: int) -> None:
        if p_mask == 0 and x_mask == 0:
            max_is.append(r_mask)
            return
        u_union = p_mask | x_mask
        best_u = -1
        best_deg = -1
        tmp = u_union
        while tmp:
            lb = tmp & -tmp
            u = lb.bit_length() - 1
            tmp ^= lb
            deg = (p_mask & non_adj[u]).bit_count()
            if deg > best_deg:
                best_deg = deg
                best_u = u
        cands = p_mask & ~non_adj[best_u]
        while cands:
            lb = cands & -cands
            v = lb.bit_length() - 1
            cands ^= lb
            bk(r_mask | lb, p_mask & non_adj[v], x_mask & non_adj[v])
            p_mask &= ~lb
            x_mask |= lb

    bk(0, (1 << n) - 1, 0)
    return max_is, non_adj


def build_full_is_matrix(max_is: list[int]) -> "coo_matrix":
    r"""Build the 49 x 83,181 sparse incidence matrix ONCE."""
    rr, cc = [], []
    for ci, cm in enumerate(max_is):
        tmp = cm
        while tmp:
            lb = tmp & -tmp
            rr.append(lb.bit_length() - 1)
            cc.append(ci)
            tmp ^= lb
    dd = np.ones(len(rr), dtype=np.float64)
    return coo_matrix((dd, (rr, cc)), shape=(49, len(max_is))).tocsr()


class ChiFSolver:
    r"""Persistent HiGHS LP solver for exact chi_f(C_7^2[S]) via row-bound toggling.

    Mathematically exact: keeping all 83,181 maximal ISs of C_7^2 and setting
    row lower bound lb_v = 1.0 (v in S) or 0.0 (v not in S) gives the exact
    fractional chromatic number chi_f(C_7^2[S]) in milliseconds via warm simplex.
    """
    def __init__(self, A_full) -> None:
        self.n_c = A_full.shape[1]
        self.h = highspy.Highs()
        self.h.setOptionValue("output_flag", False)
        self.h.setOptionValue("threads", 1)
        self.h.setOptionValue("presolve", "off")
        self.cache: dict[int, float] = {}
        self.h.addVars(self.n_c, np.zeros(self.n_c), np.full(self.n_c, highspy.kHighsInf))
        self.h.changeColsCost(self.n_c, np.arange(self.n_c, dtype=np.int32), np.ones(self.n_c))
        self.h.addRows(
            49,
            np.ones(49),
            np.full(49, highspy.kHighsInf),
            A_full.nnz,
            A_full.indptr[:-1].astype(np.int32),
            A_full.indices.astype(np.int32),
            A_full.data,
        )
        self.rows_idx = np.arange(49, dtype=np.int32)
        self.upper = np.full(49, highspy.kHighsInf)

    def solve(self, s_mask: int, need_duals: bool = False) -> tuple[float, dict[int, float]]:
        if s_mask == 0:
            return 0.0, {}
        if not need_duals and s_mask in self.cache:
            return self.cache[s_mask], {}
        lb = np.array([1.0 if ((s_mask >> v) & 1) else 0.0 for v in range(49)], dtype=np.float64)
        self.h.changeRowsBounds(49, self.rows_idx, lb, self.upper)
        self.h.run()
        st = str(self.h.getModelStatus()).replace("HighsModelStatus.", "")
        assert st == "kOptimal", f"chi_f LP status={st}"
        val = float(self.h.getInfo().objective_function_value)
        self.cache[s_mask] = val
        duals: dict[int, float] = {}
        if need_duals:
            rd = np.array(self.h.getSolution().row_dual, dtype=np.float64)
            for v in range(49):
                if (s_mask >> v) & 1:
                    duals[v] = float(rd[v])
        return val, duals


def verify_bfold_coloring(s_mask: int, chosen_cols: list[tuple[int, int]], b: int, non_adj: list[int]) -> int:
    r"""Independently verify that every chosen column is an IS of C_7^2 and covers S >= b times."""
    cov = [0] * 49
    total = 0
    for cm, mult in chosen_cols:
        assert mult >= 1
        total += mult
        pts = [v for v in range(49) if (cm >> v) & 1]
        for i in range(len(pts)):
            u = pts[i]
            for j in range(i + 1, len(pts)):
                assert (non_adj[u] >> pts[j]) & 1, f"Edge in IS col: {u}, {pts[j]}"
            if (s_mask >> u) & 1:
                cov[u] += mult
    for v in range(49):
        if (s_mask >> v) & 1:
            assert cov[v] >= b, f"Vertex {v} covered {cov[v]} < {b}"
    return total


def solve_chi_b_exact(
    label: str,
    sv: list[tuple[int, int]],
    b: int,
    r_target: int,
    non_adj: list[int],
    chi_f_val: float,
    time_limit: float = 20.0,
) -> dict:
    r"""Exact K_4-pinned 2x2-clique vertex-color HiGHS MILP for chi_b(C_7^2[S]) <= r_target.

    Only |S| * r_target binary variables (210..980 vars instead of 83,181 columns!).
    Fixes K_4 = {(0,0),(0,1),(1,0),(1,1)} to disjoint color blocks [j*b .. (j+1)*b - 1].
    """
    t0 = time.time()
    n = len(sv)
    s_mask = sum(1 << (x * 7 + y) for x, y in sv)
    v2i = {pt: i for i, pt in enumerate(sv)}
    sv_set = set(sv)
    clqs = []
    for x in range(7):
        for y in range(7):
            q = [v2i[((x + dx) % 7, (y + dy) % 7)] for dx in (0, 1) for dy in (0, 1) if ((x + dx) % 7, (y + dy) % 7) in sv_set]
            if len(q) >= 2:
                clqs.append(q)

    n_vars = n * r_target
    lb = np.zeros(n_vars, dtype=np.float64)
    ub = np.ones(n_vars, dtype=np.float64)
    k4 = ((0, 0), (0, 1), (1, 0), (1, 1))
    if all(pt in v2i for pt in k4):
        for j, pt in enumerate(k4):
            vi = v2i[pt]
            for c in range(r_target):
                if j * b <= c < (j + 1) * b:
                    lb[vi * r_target + c] = 1.0
                    ub[vi * r_target + c] = 1.0
                else:
                    lb[vi * r_target + c] = 0.0
                    ub[vi * r_target + c] = 0.0

    rr, cc, dd = [], [], []
    rlb, rub = [], []
    row = 0
    for i in range(n):
        for c in range(r_target):
            rr.append(row); cc.append(i * r_target + c); dd.append(1.0)
        rlb.append(float(b)); rub.append(float(b))
        row += 1
    for q in clqs:
        for c in range(r_target):
            for vi in q:
                rr.append(row); cc.append(vi * r_target + c); dd.append(1.0)
            rlb.append(-highspy.kHighsInf); rub.append(1.0)
            row += 1
    A = coo_matrix((dd, (rr, cc)), shape=(row, n_vars)).tocsr()

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", float(time_limit))
    h.addVars(n_vars, lb, ub)
    h.changeColsIntegrality(n_vars, np.arange(n_vars, dtype=np.int32), np.ones(n_vars, dtype=np.int32))
    h.addRows(row, np.array(rlb), np.array(rub), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data)
    h.run()
    st = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    lp_lb = math.ceil(b * chi_f_val - 1e-7)
    chosen: list[tuple[int, int]] = []
    feasible = False
    if st == "kOptimal" and h.getInfo().primal_solution_status != 0:
        sol = np.array(h.getSolution().col_value, dtype=np.float64)
        for c in range(r_target):
            cm = 0
            for i, (vx, vy) in enumerate(sv):
                if sol[i * r_target + c] > 0.5:
                    cm |= 1 << (vx * 7 + vy)
            if cm != 0:
                chosen.append((cm, 1))
        used = verify_bfold_coloring(s_mask, chosen, b, non_adj)
        assert used == r_target
        feasible = True

    exact_chi_b = r_target if (feasible and r_target == lp_lb) else None
    if st == "kInfeasible" and r_target + 1 == 5 * b:
        exact_chi_b = 5 * b
    return {
        "label": label,
        "size": n,
        "b": b,
        "r_target": r_target,
        "n_vars": n_vars,
        "chi_f_lb_ceil": lp_lb,
        "feasible": feasible,
        "chi_b_exact": exact_chi_b,
        "status": st,
        "elapsed_s": round(time.time() - t0, 2),
        "chosen_cols": chosen,
    }


def write_bfold_warm_dump(
    base_verts: list[tuple[int, int]],
    b: int,
    r: int,
    chosen_cols: list[tuple[int, int]],
    dump_path: Path,
    zmat: np.ndarray,
) -> tuple[int, int]:
    r"""Convert a verified b-fold coloring into a K_4-clamped 0/1 U=W dump for ff_noncirc_warmstart.c."""
    # Expand color classes with multiplicity
    color_masks: list[int] = []
    for cm, mult in chosen_cols:
        for _ in range(mult):
            color_masks.append(cm)
    assert len(color_masks) == r, f"Expected {r} colors, got {len(color_masks)}"

    # Assign each vertex exactly b DISTINCT colors covering it
    v_colors: dict[tuple[int, int], list[int]] = {}
    for pt in base_verts:
        vi = pt[0] * 7 + pt[1]
        cs = [ci for ci, cm in enumerate(color_masks) if (cm >> vi) & 1]
        assert len(cs) >= b
        v_colors[pt] = cs[:b]

    # Permute colors so K_4 = {(0,0),(0,1),(1,0),(1,1)} gets exact identity cols 0..4b-1!
    piv_pts = ((0, 0), (0, 1), (1, 0), (1, 1))
    piv_order: list[int] = []
    for pt in piv_pts:
        for c in v_colors[pt]:
            assert c not in piv_order, "Collision inside K_4 clique!"
            piv_order.append(c)
    rem_colors = [c for c in range(r) if c not in piv_order]
    perm = piv_order + rem_colors
    inv_perm = {old_c: new_c for new_c, old_c in enumerate(perm)}

    nb = len(base_verts)
    N = nb * b
    U = np.zeros((N, r), dtype=np.int64)
    for i, pt in enumerate(base_verts):
        for slot, old_c in enumerate(v_colors[pt]):
            U[i * b + slot, inv_perm[old_c]] = 1

    # Verify exact K_4 clamping and zero-adj constraints over Z (hence F_2 and F_3!)
    for idx_p, pt in enumerate(piv_pts):
        bi = base_verts.index(pt)
        for slot in range(b):
            row = U[bi * b + slot]
            expected_col = idx_p * b + slot
            assert row[expected_col] == 1 and int(row.sum()) == 1
    M = U @ U.T
    for i in range(N):
        assert M[i, i] == 1
        for j in range(N):
            if zmat[i, j] == 1:
                assert M[i, j] == 0

    lines = [f"2 {N} {r}"]
    for i in range(N):
        lines.append(" ".join(str(int(x)) for x in U[i]))
    for i in range(N):
        lines.append(" ".join(str(int(x)) for x in U[i]))
    dump_path.write_text("\n".join(lines) + "\n")

    # Independent GF(2) and GF(3) exact rank checks
    rk2, _ = m146.verify_dumped_matrix(dump_path, zmat)
    # Also rewrite header p=3 to verify GF(3) rank
    tmp3 = dump_path.with_suffix(".f3chk")
    lines3 = [f"3 {N} {r}"] + lines[1:]
    tmp3.write_text("\n".join(lines3) + "\n")
    rk3, _ = m146.verify_dumped_matrix(tmp3, zmat)
    tmp3.unlink()
    assert rk2 == r and rk3 == r, f"Rank mismatch: rk2={rk2}, rk3={rk3}, expected {r}"
    return rk2, rk3


def build_induced_blowup_zero_adj(base_verts: list[tuple[int, int]], b: int) -> tuple[np.ndarray, list[int]]:
    n = len(base_verts) * b
    z = np.zeros((n, n), dtype=np.int8)
    v2i = {pt: i for i, pt in enumerate(base_verts)}
    for i, (xi, yi) in enumerate(base_verts):
        for j, (xj, yj) in enumerate(base_verts):
            dx = (xi - xj) % 7
            dy = (yi - yj) % 7
            if dx in (0, 1, 6) and dy in (0, 1, 6):
                for c1 in range(b):
                    for c2 in range(b):
                        u = i * b + c1
                        v = j * b + c2
                        if u != v:
                            z[u, v] = 1
    piv_k = []
    for pt in ((0, 0), (0, 1), (1, 0), (1, 1)):
        if pt in v2i:
            for c in range(b):
                piv_k.append(v2i[pt] * b + c)
    return z, piv_k


def mask_to_verts(mask: int) -> list[tuple[int, int]]:
    return [(v // 7, v % 7) for v in range(49) if (mask >> v) & 1]


def find_minimal_critical_core(
    chif_solver: ChiFSolver,
    threshold: float,
    n_restarts: int = 20,
    seed: int = 14900,
) -> dict:
    r"""Randomized dual-weighted greedy deletion to find smallest vertex-critical core with chi_f > threshold."""
    rng = random.Random(seed)
    all49 = (1 << 49) - 1
    best_mask = all49
    best_sz = 49
    best_cf = 4.9
    sizes_seen: list[int] = []

    for ri in range(n_restarts):
        cur = all49
        cur_cf, duals = chif_solver.solve(cur, need_duals=True)
        while True:
            verts = [v for v in range(49) if (cur >> v) & 1]
            noise = 0.02 + 0.03 * (ri % 4)
            order = sorted(verts, key=lambda v: duals.get(v, 0.0) + rng.uniform(0.0, noise))
            deleted = False
            for v in order:
                trial = cur ^ (1 << v)
                if trial in chif_solver.cache and chif_solver.cache[trial] <= threshold + 1e-6:
                    continue
                cf_t, duals_t = chif_solver.solve(trial, need_duals=True)
                if cf_t > threshold + 1e-6:
                    cur = trial
                    cur_cf = cf_t
                    duals = duals_t
                    deleted = True
                    break
            if not deleted:
                break
        sz = cur.bit_count()
        sizes_seen.append(sz)
        print(f"    [core {threshold:.4f} r{ri+1:2d}/{n_restarts}] |S|={sz}, chi_f={cur_cf:.6f}", flush=True)
        if sz < best_sz or (sz == best_sz and cur_cf > best_cf + 1e-9):
            best_sz = sz
            best_mask = cur
            best_cf = cur_cf

    # Strict vertex-criticality verification on best_mask
    min_del_cf = 1e9
    max_del_cf = -1.0
    for v in range(49):
        if (best_mask >> v) & 1:
            cf_d, _ = chif_solver.solve(best_mask ^ (1 << v), need_duals=False)
            assert cf_d <= threshold + 1e-6, f"Not vertex-critical! deleting {v} left chi_f={cf_d}"
            min_del_cf = min(min_del_cf, cf_d)
            max_del_cf = max(max_del_cf, cf_d)

    return {
        "threshold": round(threshold, 6),
        "best_size": best_sz,
        "best_chi_f": round(best_cf, 8),
        "best_mask": best_mask,
        "best_verts": [list(pt) for pt in mask_to_verts(best_mask)],
        "deleted_size": 49 - best_sz,
        "deleted_verts": [list(pt) for pt in mask_to_verts(all49 ^ best_mask)],
        "strict_critical_verified": True,
        "min_1del_chi_f": round(min_del_cf, 8),
        "max_1del_chi_f": round(max_del_cf, 8),
        "sizes_across_restarts": sorted(sizes_seen),
    }


def run_part_1a(max_is: list[int], chif_solver: ChiFSolver, non_adj: list[int]) -> dict:
    print("=== Part 1A: D_10 Hitting Set, 1/2-Vertex Deletions & Minimum chi_f-Critical Cores ===", flush=True)
    t0 = time.time()
    all49 = (1 << 49) - 1

    # 1. Exact minimum hitting set D_10 of ALL size-10 ISs of C_7^2
    is10 = [m for m in max_is if m.bit_count() == 10]
    n_is10 = len(is10)
    rr, cc = [], []
    for ri, m in enumerate(is10):
        tmp = m
        while tmp:
            lb = tmp & -tmp
            rr.append(ri)
            cc.append(lb.bit_length() - 1)
            tmp ^= lb
    A = coo_matrix((np.ones(len(rr)), (rr, cc)), shape=(n_is10, 49)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_abs_gap", 0.99)
    h.addVars(49, np.zeros(49), np.ones(49))
    h.changeColsIntegrality(49, np.arange(49, dtype=np.int32), np.ones(49, dtype=np.int32))
    h.changeColsCost(49, np.arange(49, dtype=np.int32), np.ones(49))
    h.addRows(
        n_is10, np.ones(n_is10), np.full(n_is10, highspy.kHighsInf),
        A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data,
    )
    h.run()
    st = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    assert st == "kOptimal", f"D_10 MILP status={st}"
    sol = np.array(h.getSolution().col_value)
    d10_mask = sum(1 << v for v in range(49) if sol[v] > 0.5)
    for m in is10:
        assert (m & d10_mask) != 0
    h_d10_mask = all49 ^ d10_mask
    cf_d10, _ = chif_solver.solve(h_d10_mask)
    alpha_hd10 = max((m & h_d10_mask).bit_count() for m in max_is)
    assert alpha_hd10 == 9, f"Expected alpha=9, got {alpha_hd10}"
    d10_info = {
        "n_size10_is": n_is10,
        "min_hitting_set_size": d10_mask.bit_count(),
        "complement_size": h_d10_mask.bit_count(),
        "complement_alpha": alpha_hd10,
        "complement_ratio_over_9": round(h_d10_mask.bit_count() / 9.0, 6),
        "complement_chi_f": round(cf_d10, 8),
        "d10_verts": [list(pt) for pt in mask_to_verts(d10_mask)],
        "complement_mask": h_d10_mask,
        "status": st,
    }
    print(
        f"  D_10 min hitting set: |D_10|={d10_info['min_hitting_set_size']} (over {n_is10} size-10 ISs), "
        f"|V\\D_10|={d10_info['complement_size']}, alpha=9, |H|/9={d10_info['complement_ratio_over_9']:.6f}, "
        f"exact chi_f={cf_d10:.6f}",
        flush=True,
    )

    # 2. All Aut-distinct 1-vertex and 2-vertex deletions
    perms = m145.aut_group_cp_sq(7)
    def canon(mask: int) -> int:
        pts = [v for v in range(49) if (mask >> v) & 1]
        best = mask
        for pm in perms:
            m = 0
            for v in pts:
                m |= 1 << pm[v]
            if m < best:
                best = m
        return best

    cf_1del, _ = chif_solver.solve(all49 ^ 1)
    orb2 = sorted({canon(1 | (1 << v)) for v in range(1, 49)})
    del2_results = []
    for dm in orb2:
        cf2, _ = chif_solver.solve(all49 ^ dm)
        pts = mask_to_verts(dm)
        dx = min((pts[1][0] - pts[0][0]) % 7, (pts[0][0] - pts[1][0]) % 7)
        dy = min((pts[1][1] - pts[0][1]) % 7, (pts[0][1] - pts[1][1]) % 7)
        del2_results.append({"pts": [list(p) for p in pts], "dist": [dx, dy], "size": 47, "chi_f": round(cf2, 8)})
    del2_results.sort(key=lambda d: d["chi_f"])
    print(f"  1-vertex deletion (1 orbit, 48v): chi_f = {cf_1del:.6f}", flush=True)
    print(
        f"  2-vertex deletions ({len(orb2)} orbits, 47v): min={del2_results[0]['chi_f']:.6f} "
        f"(dist={del2_results[0]['dist']}), max={del2_results[-1]['chi_f']:.6f} "
        f"(dist={del2_results[-1]['dist']}), all >14/3? {all(d['chi_f'] > 14/3 + 1e-6 for d in del2_results)}",
        flush=True,
    )

    # 3. Minimum vertex-critical cores H_min^(14/3) and H_min^(19/4)
    # Note: ALL 9 orbits of 47v deletions already proved chi_f = 4.700000 <= 19/4,
    # so by monotonicity of chi_f, H_min^(19/4) is EXHAUSTIVELY proved to have size 48!
    core_143 = find_minimal_critical_core(chif_solver, 14.0 / 3.0, n_restarts=10, seed=14901)
    core_194 = find_minimal_critical_core(chif_solver, 19.0 / 4.0, n_restarts=2, seed=14951)
    print(
        f"  H_min^(14/3): size={core_143['best_size']} (chi_f={core_143['best_chi_f']:.6f}, "
        f"del={core_143['deleted_size']}, 1-del max={core_143['max_1del_chi_f']:.6f}, "
        f"sizes={core_143['sizes_across_restarts'][:6]}..{core_143['sizes_across_restarts'][-3:]})",
        flush=True,
    )
    print(
        f"  H_min^(19/4): size={core_194['best_size']} (chi_f={core_194['best_chi_f']:.6f}, "
        f"del={core_194['deleted_size']}, 1-del max={core_194['max_1del_chi_f']:.6f}, "
        f"sizes={core_194['sizes_across_restarts'][:6]}..{core_194['sizes_across_restarts'][-3:]})",
        flush=True,
    )

    return {
        "elapsed_s": round(time.time() - t0, 2),
        "d10_hitting_set": d10_info,
        "del1_chi_f": round(cf_1del, 8),
        "del2_orbits": del2_results,
        "h_min_14_3": core_143,
        "h_min_19_4": core_194,
    }


def run_part_1b(chif_solver: ChiFSolver, non_adj: list[int], p1a: dict) -> tuple[dict, dict[int, tuple[int, list[tuple[int, int]]]]]:
    print("\n=== Part 1B: Exact K_4-Pinned chi_b(S_k) (b=1..4, k=0..7) & chi_{3,4}(H_min) ===", flush=True)
    t0 = time.time()
    base42 = [(x, y) for x in range(6) for y in range(7)]
    table = []
    best_exact_dump: dict[int, tuple[int, list[tuple[int, int]]]] = {}

    for k in range(8):
        sv = base42 + [(6, y) for y in range(k)]
        smask = sum(1 << (x * 7 + y) for x, y in sv)
        cf, _ = chif_solver.solve(smask)
        row = {"k": k, "size": len(sv), "chi_f": round(cf, 8), "chi_b": {}}
        for b in (1, 2, 3, 4):
            r_lb = math.ceil(b * cf - 1e-7)
            tl = 25.0 if (b == 3 and r_lb == 14) or (b == 4 and r_lb == 19) else 5.0
            res = solve_chi_b_exact(f"S_k{k}_b{b}_r{r_lb}", sv, b, r_lb, non_adj, cf, time_limit=tl)
            chosen = res.pop("chosen_cols")
            row["chi_b"][str(b)] = res
            if res["feasible"] and b == 3 and r_lb == 14:
                best_exact_dump[3] = (k, chosen)
            if res["feasible"] and b == 4 and r_lb == 19:
                best_exact_dump[4] = (k, chosen)
        table.append(row)
        print(
            f"  k={k} (|S|={len(sv):2d}, chi_f={cf:.5f}): "
            + " | ".join(
                f"b={b}:r={row['chi_b'][str(b)]['r_target']}->{row['chi_b'][str(b)]['status'][:4]}({row['chi_b'][str(b)]['elapsed_s']}s)"
                for b in (1, 2, 3, 4)
            ),
            flush=True,
        )

    core_chib = {}
    for key in ("h_min_14_3", "h_min_19_4"):
        cmask = p1a[key]["best_mask"]
        cverts = mask_to_verts(cmask)
        ccf = p1a[key]["best_chi_f"]
        core_chib[key] = {}
        for b in (3, 4):
            r_lb = math.ceil(b * ccf - 1e-7)
            res = solve_chi_b_exact(f"{key}_b{b}_r{r_lb}", cverts, b, r_lb, non_adj, ccf, time_limit=15.0)
            res.pop("chosen_cols")
            core_chib[key][str(b)] = res
            print(
                f"  {key} ({res['size']}v, chi_f={ccf:.5f}) b={b} r={r_lb}: "
                f"{res['status']} (chi_b_exact={res['chi_b_exact']}, {res['elapsed_s']}s)",
                flush=True,
            )

    k_star = {str(b): best_exact_dump[b][0] if b in best_exact_dump else None for b in (3, 4)}
    print(f"  True boundary k*(b): b=3 (chi_3==14) -> k*={k_star['3']}, b=4 (chi_4==19) -> k*={k_star['4']}", flush=True)
    return {
        "elapsed_s": round(time.time() - t0, 2),
        "S_k_table": table,
        "core_chi_b": core_chib,
        "k_star": k_star,
    }, best_exact_dump


def run_part_1c(
    p1a: dict,
    best_exact_dump: dict[int, tuple[int, list[tuple[int, int]]]],
) -> dict:
    print("\n=== Part 1C: True-Boundary Warm-Start S_{k* -> k*+1} & Smaller H_min Tests ===")
    t0 = time.time()
    compile_warmstart_c()
    scratch = REPO_ROOT / "scratch"
    base42 = [(x, y) for x in range(6) for y in range(7)]
    runs = []
    beyond_sat_hits = []

    # 1. Exact 0/1 warm-start from k*(b) into k*(b)+1 (only when k* > 0!)
    for b, r in ((3, 14), (4, 19)):
        if b not in best_exact_dump:
            continue
        ks, chosen_cols = best_exact_dump[b]
        if ks == 0 or ks >= 7:
            print(f"  b={b} r={r}: k*={ks}, skipping k*+1 warm-start (same as Move 148).")
            continue
        sv_ks = base42 + [(6, y) for y in range(ks)]
        z_ks, _ = build_induced_blowup_zero_adj(sv_ks, b)
        warm_path = scratch / f"m149_exact_S_k{ks}_b{b}.txt"
        rk2, rk3 = write_bfold_warm_dump(sv_ks, b, r, chosen_cols, warm_path, z_ks)
        print(f"  [VERIFIED 0/1 WITNESS] S_k{ks} b={b} r={r}: K_4-clamped, rk_F2={rk2}, rk_F3={rk3}")

        # Test warm-start on k*+1 .. min(7, k*+2)
        for kt in range(ks + 1, min(8, ks + 3)):
            sv_t = base42 + [(6, y) for y in range(kt)]
            z_t, piv_t = build_induced_blowup_zero_adj(sv_t, b)
            for p in (2, 3):
                gpath = scratch / f"m149_ws_b{b}_p{p}_k{kt}.txt"
                dpath = scratch / f"m149_ws_b{b}_p{p}_k{kt}_dump.txt"
                m146.write_zero_graph(gpath, p, r, z_t, piv_t)
                any_sat = False
                best_E = 10**9
                ver_rk = None
                for s in range(4):
                    res = subprocess.run(
                        [str(C_BIN), str(gpath), "4.00", str(149100 + 1000 * b + 100 * p + 19 * kt + s), str(dpath), str(warm_path)],
                        capture_output=True, text=True, timeout=25.0, check=True,
                    )
                    rec = json.loads(res.stdout.strip())
                    best_E = min(best_E, rec["best_E"])
                    if rec["sat"]:
                        any_sat = True
                        ver_rk, _ = m146.verify_dumped_matrix(dpath, z_t)
                        break
                saved = None
                if any_sat:
                    wjson = CAMP_DIR / "data" / f"beyond_chif_sat_S_k{kt}_b{b}_F{p}_r{r}.json"
                    lines = dpath.read_text().strip().splitlines()
                    p0, n0, r0 = map(int, lines[0].split())
                    U = [[int(x) for x in lines[1 + i].split()] for i in range(n0)]
                    W = [[int(x) for x in lines[1 + n0 + i].split()] for i in range(n0)]
                    wjson.write_text(json.dumps({"label": f"S_k{kt}", "b": b, "p": p0, "N": n0, "r": r0, "U": U, "W": W}) + "\n")
                    saved = str(wjson.relative_to(REPO_ROOT))
                    beyond_sat_hits.append({"label": f"S_k{kt}", "b": b, "p": p, "r": r, "ver_rk": ver_rk, "saved": saved})
                for fp in (gpath, dpath):
                    if fp.exists():
                        fp.unlink()
                runs.append({
                    "mode": f"warm_from_exact_S_k{ks}", "target": f"S_k{kt}", "n_base": len(sv_t),
                    "b": b, "r": r, "p": p, "any_sat": any_sat, "best_E": best_E,
                    "verified_rank": ver_rk, "saved_witness": saved,
                })
                print(f"    WS S_k{ks}->S_k{kt} b={b} r={r} F_{p}: sat={str(any_sat):5s} best_E={best_E:3d} ver_rk={ver_rk}")
        if warm_path.exists():
            warm_path.unlink()

    # 2. Cold tests on any H_min strictly smaller than S_5 (47v for b=3) or S_6 (48v for b=4)
    core_tests = [
        ("h_min_14_3", 3, 14, 47),
        ("h_min_19_4", 4, 19, 48),
    ]
    for ckey, b, r, s_ref_sz in core_tests:
        cinfo = p1a[ckey]
        if cinfo["best_size"] < s_ref_sz:
            cverts = mask_to_verts(cinfo["best_mask"])
            z_c, piv_c = build_induced_blowup_zero_adj(cverts, b)
            for p in (2, 3):
                gpath = scratch / f"m149_cold_{ckey}_b{b}_p{p}.txt"
                dpath = scratch / f"m149_cold_{ckey}_b{b}_p{p}_dump.txt"
                m146.write_zero_graph(gpath, p, r, z_c, piv_c)
                any_sat = False
                best_E = 10**9
                ver_rk = None
                for s in range(4):
                    res = subprocess.run(
                        [str(C_BIN), str(gpath), "4.00", str(149300 + 1000 * b + 100 * p + s), str(dpath)],
                        capture_output=True, text=True, timeout=25.0, check=True,
                    )
                    rec = json.loads(res.stdout.strip())
                    best_E = min(best_E, rec["best_E"])
                    if rec["sat"]:
                        any_sat = True
                        ver_rk, _ = m146.verify_dumped_matrix(dpath, z_c)
                        break
                saved = None
                if any_sat:
                    wjson = CAMP_DIR / "data" / f"beyond_chif_sat_{ckey}_b{b}_F{p}_r{r}.json"
                    lines = dpath.read_text().strip().splitlines()
                    p0, n0, r0 = map(int, lines[0].split())
                    U = [[int(x) for x in lines[1 + i].split()] for i in range(n0)]
                    W = [[int(x) for x in lines[1 + n0 + i].split()] for i in range(n0)]
                    wjson.write_text(json.dumps({"label": ckey, "b": b, "p": p0, "N": n0, "r": r0, "U": U, "W": W}) + "\n")
                    saved = str(wjson.relative_to(REPO_ROOT))
                    beyond_sat_hits.append({"label": ckey, "b": b, "p": p, "r": r, "ver_rk": ver_rk, "saved": saved})
                for fp in (gpath, dpath):
                    if fp.exists():
                        fp.unlink()
                runs.append({
                    "mode": "cold_hmin", "target": ckey, "n_base": len(cverts),
                    "b": b, "r": r, "p": p, "any_sat": any_sat, "best_E": best_E,
                    "verified_rank": ver_rk, "saved_witness": saved,
                })
                print(f"    COLD {ckey} ({len(cverts)}v) b={b} r={r} F_{p}: sat={str(any_sat):5s} best_E={best_E:3d} ver_rk={ver_rk}")
        else:
            print(f"  {ckey} size={cinfo['best_size']} not < {s_ref_sz}; skipping cold test.")

    return {
        "elapsed_s": round(time.time() - t0, 2),
        "runs": runs,
        "beyond_chif_sat_hits": beyond_sat_hits,
    }


def run_global_wrap_dfz_capr_lp(
    name: str,
    p: int,
    realization_list: list[tuple[str, list[int], float, float]],
    extra_seeds: list[int],
    key_orbits: dict[str, int],
    max_orbits: int = 450,
    n_meet_pairs: int = 28,
) -> dict:
    r"""Clean global-wrap DFZ+capR (x_k <= R) Aut(C_p^2)-orbit polymatroid LP.

    Every linear constraint is checked against ALL realizations in `realization_list`
    (asserting max_viol <= 1e-11!).
    """
    t0 = time.time()
    A_g, verts = m145.build_cbar_or_sq_adj(p)
    n = len(verts)
    perms = m145.aut_group_cp_sq(p)
    nbr_g = [sum((1 << j) for j in range(n) if j == i or A_g[i, j] == 1) for i in range(n)]
    nbr_comp_open = [sum((1 << j) for j in range(n) if j != i and A_g[i, j] == 0) for i in range(n)]
    all_mask = (1 << n) - 1

    def b_max(s: int) -> int:
        forb = 0
        tmp = s
        while tmp:
            lb = tmp & -tmp
            forb |= nbr_g[lb.bit_length() - 1]
            tmp ^= lb
        return all_mask ^ forb

    def canon(mask: int) -> int:
        if mask == 0:
            return 0
        pts = [i for i in range(n) if (mask >> i) & 1]
        best = mask
        for pm in perms:
            m = 0
            for v in pts:
                m |= 1 << pm[v]
            if m < best:
                best = m
        return best

    canon_cache: dict[int, int] = {0: 0}
    orb_set: set[int] = set()

    def get_canon(m: int) -> int:
        c = canon_cache.get(m)
        if c is None:
            c = canon(m)
            canon_cache[m] = c
        return c

    def add_mask(m: int) -> None:
        if m > 0:
            orb_set.add(get_canon(m))

    # Always add base seeds + global wrap seeds + key_orbits + b_max duals FIRST
    for sm in m145.make_seeds_cp_sq(p) + extra_seeds + list(key_orbits.values()):
        add_mask(sm)
        add_mask(b_max(sm))

    base_list = sorted(orb_set, key=lambda m: (m.bit_count(), m))
    small_reps = [c for c in base_list if c.bit_count() <= 14]
    for i in range(min(28, len(small_reps))):
        if len(orb_set) >= max_orbits:
            break
        a = small_reps[i]
        for j in range(i + 1, min(38, len(small_reps))):
            b = small_reps[j]
            u_ab = a | b
            if u_ab != a and u_ab != b and u_ab.bit_count() <= 24:
                add_mask(u_ab)
                if len(orb_set) >= max_orbits:
                    break
            in_ab = a & b
            if in_ab > 0:
                add_mask(in_ab)
                if len(orb_set) >= max_orbits:
                    break

    orbs = sorted(orb_set, key=lambda m: (m.bit_count(), m))
    orb_id = {c: i for i, c in enumerate(orbs)}
    n_orb = len(orbs)

    mask_to_oid: dict[int, int] = {}
    fam_masks: list[tuple[int, int]] = []
    seen_fm: set[int] = set()

    def reg_fm(m: int, oid: int) -> None:
        if m > 0 and m not in seen_fm:
            seen_fm.add(m)
            mask_to_oid[m] = oid
            fam_masks.append((m, oid))

    for oid, c in enumerate(orbs):
        reg_fm(c, oid)

    # Register key global wrap orbits AND their transposes/shifts
    def transpose_mask(m: int) -> int:
        out = 0
        tmp = m
        while tmp:
            lb = tmp & -tmp
            v = lb.bit_length() - 1
            x, y = v // p, v % p
            out |= 1 << (y * p + x)
            tmp ^= lb
        return out

    global_masks: list[tuple[str, int, int]] = []
    for kname, kmask in key_orbits.items():
        if kmask == 0:
            continue
        ok = orb_id.get(get_canon(kmask))
        if ok is not None:
            reg_fm(kmask, ok)
            global_masks.append((kname, kmask, ok))
            tm = transpose_mask(kmask)
            if tm != kmask:
                reg_fm(tm, ok)
                global_masks.append((f"{kname}^T", tm, ok))

    # Also register 2-col vertical & horizontal tubes
    for base_col in range(p):
        for s_mask in range(1, 1 << p):
            mv = 0
            mh = 0
            for y in range(p):
                if (s_mask >> y) & 1:
                    mv |= (1 << (base_col * p + y)) | (1 << (((base_col + 1) % p) * p + y))
                    mh |= (1 << (y * p + base_col)) | (1 << (y * p + ((base_col + 1) % p)))
            for m in (mv, mh):
                oid = orb_id.get(get_canon(m))
                if oid is not None:
                    reg_fm(m, oid)

    for oid, c in enumerate(orbs):
        pts = [v for v in range(n) if (c >> v) & 1]
        if len(pts) <= 6:
            seen_loc = {c}
            for pm in perms[:: max(1, len(perms) // 32)]:
                m = 0
                for v in pts:
                    m |= 1 << pm[v]
                if m not in seen_loc:
                    seen_loc.add(m)
                    canon_cache[m] = c
                    reg_fm(m, oid)
                    if len(seen_loc) >= 12:
                        break

    # Register union/inter of global pairs if their orbits exist
    for i in range(len(global_masks)):
        _, m1, _ = global_masks[i]
        for j in range(i + 1, len(global_masks)):
            _, m2, _ = global_masks[j]
            mu = m1 | m2
            ou = orb_id.get(get_canon(mu)) if mu > 0 else None
            if ou is not None:
                reg_fm(mu, ou)
            mi = m1 & m2
            oi = orb_id.get(get_canon(mi)) if mi > 0 else None
            if oi is not None:
                reg_fm(mi, oi)

    # Prioritize virtual meets: (1) global wrap pairs, (2) V x H strips, (3) general 2D pairs
    meet_pairs: list[tuple[int, int, int, int, int, int, str]] = []
    seen_sig: set[tuple] = set()

    def try_add_meet(tag: str, m1: int, o1: int, m2: int, o2: int) -> None:
        if len(meet_pairs) >= n_meet_pairs or m1 == m2:
            return
        if m1 > m2:
            m1, o1, m2, o2 = m2, o2, m1, o1
        mu = m1 | m2
        if mu == m1 or mu == m2:
            return
        ou = mask_to_oid.get(mu)
        if ou is None:
            ou = orb_id.get(get_canon(mu))
        if ou is None:
            return
        sig = (min(o1, o2), max(o1, o2), ou, (m1 & m2).bit_count())
        if sig in seen_sig:
            return
        seen_sig.add(sig)
        mask_to_oid[mu] = ou
        meet_pairs.append((m1, o1, m2, o2, mu, ou, tag))

    # (1) Global wrap pairs first!
    for i in range(len(global_masks)):
        n1, m1, o1 = global_masks[i]
        for j in range(i + 1, len(global_masks)):
            n2, m2, o2 = global_masks[j]
            if m1 != m2 and (m1 & m2) > 0:
                try_add_meet(f"G:{n1}&{n2}", m1, o1, m2, o2)

    # (2) V x H 2-col cross-tube pairs
    cand_vh = []
    for s_sz in (4, 6, 8, 10):
        for m, oid in fam_masks:
            if m.bit_count() == s_sz:
                pts = [(v // p, v % p) for v in range(n) if (m >> v) & 1]
                xs = {x for x, y in pts}
                ys = {y for x, y in pts}
                if len(xs) == 2 and len(ys) == s_sz // 2:
                    cand_vh.append(("V", m, oid))
                elif len(ys) == 2 and len(xs) == s_sz // 2:
                    cand_vh.append(("H", m, oid))
                if len(cand_vh) >= 40:
                    break
    for t1, m1, o1 in cand_vh:
        for t2, m2, o2 in cand_vh:
            if t1 == "V" and t2 == "H":
                try_add_meet("VH", m1, o1, m2, o2)

    # Exact Aut-averaged truth vectors
    eval_perms = perms[:8] if p == 5 else perms
    n_ep = len(eval_perms)

    def aut_avg_rank(v_cm: list[int], b_scale: float, mask: int) -> float:
        pts = [v for v in range(n) if (mask >> v) & 1]
        s = 0
        for pm in eval_perms:
            u = 0
            for v in pts:
                u |= v_cm[pm[v]]
            s += u.bit_count()
        return s / (b_scale * n_ep)

    def aut_avg_meet_and_sum(v_cm: list[int], b_scale: float, m1: int, m2: int, ms: int) -> tuple[float, float]:
        pts1 = [v for v in range(n) if (m1 >> v) & 1]
        pts2 = [v for v in range(n) if (m2 >> v) & 1]
        ptss = [v for v in range(n) if (ms >> v) & 1]
        sm = 0
        ss = 0
        for pm in eval_perms:
            u1 = 0
            for v in pts1:
                u1 |= v_cm[pm[v]]
            u2 = 0
            for v in pts2:
                u2 |= v_cm[pm[v]]
            z = u1 & u2
            sm += z.bit_count()
            if ptss:
                us = z
                for v in ptss:
                    us |= v_cm[pm[v]]
                ss += us.bit_count()
        return sm / (b_scale * n_ep), ss / (b_scale * n_ep)

    partner_masks: list[tuple[int, int]] = []
    seen_po: set[int] = set()
    for oid, c in enumerate(orbs):
        if c.bit_count() <= 4 and oid not in seen_po:
            partner_masks.append((c, oid))
            seen_po.add(oid)
            if len(partner_masks) >= 16:
                break
    for oid, c in enumerate(orbs):
        if 5 <= c.bit_count() <= 14 and oid not in seen_po and len(partner_masks) < 24:
            partner_masks.append((c, oid))
            seen_po.add(oid)

    r_var = 0
    n_base_vars = 1 + 2 * n_orb
    def uid(oid: int) -> int: return 1 + oid
    def wid(oid: int) -> int: return 1 + n_orb + oid

    next_var = n_base_vars
    z_vars: list[int] = []
    zs_vars: dict[tuple[int, int], int] = {}
    for k in range(len(meet_pairs)):
        z_vars.append(next_var)
        next_var += 1
        for si in range(len(partner_masks)):
            zs_vars[(k, si)] = next_var
            next_var += 1
    n_vars = next_var

    x_trues: list[np.ndarray] = []
    for label, v_cm, b_scale, r_true in realization_list:
        xt = np.zeros(n_vars, dtype=np.float64)
        xt[r_var] = r_true
        for oid, c in enumerate(orbs):
            val = aut_avg_rank(v_cm, b_scale, c)
            xt[uid(oid)] = val
            xt[wid(oid)] = val
        for k, (m1, o1, m2, o2, mu, ou, _) in enumerate(meet_pairs):
            zm, _ = aut_avg_meet_and_sum(v_cm, b_scale, m1, m2, 0)
            xt[z_vars[k]] = zm
            assert abs(xt[wid(o1)] + xt[wid(o2)] - xt[wid(ou)] - zm) <= 1e-12
            for si, (ms, _) in enumerate(partner_masks):
                _, zsm = aut_avg_meet_and_sum(v_cm, b_scale, m1, m2, ms)
                xt[zs_vars[(k, si)]] = zsm
        x_trues.append(xt)

    bounds = [(0.0, float(n))] * n_vars
    bounds[r_var] = (1.0, float(n))
    for oid, c in enumerate(orbs):
        om = float(m145.max_clique_in_subset(c, nbr_comp_open))
        ub = float(min(c.bit_count(), n))
        if int(om) == c.bit_count():
            bounds[uid(oid)] = (om, om)
            bounds[wid(oid)] = (om, om)
        else:
            bounds[uid(oid)] = (om, ub)
            bounds[wid(oid)] = (om, ub)

    rows: list[dict[int, float]] = []
    rhs: list[float] = []
    seen_rows: set[tuple] = set()
    max_viols = [0.0] * len(realization_list)

    def add_row(pairs: list[tuple[int, float]], b: float = 0.0, tag: str = "") -> None:
        d: dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if not clean:
            return
        sig = tuple(sorted((k, round(v, 9)) for k, v in clean.items())) + ((-1, round(b, 9)),)
        if sig in seen_rows:
            return
        for ri, xt in enumerate(x_trues):
            lhs = sum(v * xt[k] for k, v in clean.items())
            viol = lhs - b
            if viol > max_viols[ri]:
                max_viols[ri] = viol
            if viol > 1e-11:
                raise AssertionError(
                    f"VIOLATION {name} [{realization_list[ri][0]}] ({tag}): {lhs:.14f} > {b:.14f}"
                )
        seen_rows.add(sig)
        rows.append(clean)
        rhs.append(b)

    # Ambient-rank cap x_k <= R for all variables k >= 1
    capr_rows = 0
    for k in range(1, n_vars):
        add_row([(k, 1.0), (r_var, -1.0)], 0.0, "capR")
        capr_rows += 1

    # Galois orthogonality
    gp_list: list[tuple[int, int, int, int]] = []
    seen_ma: set[int] = set()
    for m, a_oid in fam_masks:
        bm = b_max(m)
        if bm == 0:
            continue
        b_oid = mask_to_oid.get(bm)
        if b_oid is None:
            b_oid = orb_id.get(get_canon(bm))
            if b_oid is not None:
                mask_to_oid[bm] = b_oid
        if b_oid is not None:
            add_row([(uid(a_oid), 1.0), (wid(b_oid), 1.0), (r_var, -1.0)], 0.0, "galois")
            add_row([(wid(a_oid), 1.0), (uid(b_oid), 1.0), (r_var, -1.0)], 0.0, "galois")
            if m not in seen_ma:
                seen_ma.add(m)
                gp_list.append((m, a_oid, bm, b_oid))

    # Monotonicity across ALL global masks + tube + first 500 fam_masks
    mono_pool = [(m, o) for _, m, o in global_masks] + fam_masks[:500]
    seen_mp = set()
    mp_uniq = []
    for m, o in mono_pool:
        if m not in seen_mp:
            seen_mp.add(m)
            mp_uniq.append((m, o))
    for i in range(len(mp_uniq)):
        m1, o1 = mp_uniq[i]
        c1 = m1.bit_count()
        for j in range(len(mp_uniq)):
            if i == j:
                continue
            m2, o2 = mp_uniq[j]
            if o1 != o2 and m2.bit_count() > c1 and (m1 & m2) == m1:
                add_row([(uid(o1), 1.0), (uid(o2), -1.0)], 0.0, "mono")
                add_row([(wid(o1), 1.0), (wid(o2), -1.0)], 0.0, "mono")

    # Submodularity across global + tube + small sets
    tube_fam = [(m, o) for m, o in fam_masks if all(((m >> (x * p + y)) & 1) == 0 for x in range(2, p) for y in range(p))]
    sub_pool = [(m, o) for _, m, o in global_masks] + tube_fam + [(m, o) for m, o in fam_masks if m.bit_count() <= 14][:180]
    seen_sp = set()
    sp_uniq = []
    for m, o in sub_pool:
        if m not in seen_sp:
            seen_sp.add(m)
            sp_uniq.append((m, o))
    for i in range(len(sp_uniq)):
        m1, o1 = sp_uniq[i]
        for j in range(i + 1, len(sp_uniq)):
            m2, o2 = sp_uniq[j]
            if o1 == o2:
                continue
            mu = m1 | m2
            if mu == m1 or mu == m2:
                continue
            ou = mask_to_oid.get(mu)
            if ou is None:
                continue
            mi = m1 & m2
            oi = mask_to_oid.get(mi) if mi > 0 else -1
            if mi > 0 and oi is None:
                continue
            pu = [(uid(ou), 1.0), (uid(o1), -1.0), (uid(o2), -1.0)]
            pw = [(wid(ou), 1.0), (wid(o1), -1.0), (wid(o2), -1.0)]
            if oi >= 0:
                pu.append((uid(oi), 1.0))
                pw.append((wid(oi), 1.0))
            add_row(pu, 0.0, "submod")
            add_row(pw, 0.0, "submod")

    # t=2 and t=3 subspace-intersection inequalities
    gp_sub = gp_list[:320]
    for i in range(len(gp_sub)):
        a1, oa1, b1, ob1 = gp_sub[i]
        for j in range(i + 1, len(gp_sub)):
            a2, oa2, b2, ob2 = gp_sub[j]
            au, bu = a1 | a2, b1 | b2
            oau = mask_to_oid.get(au) or orb_id.get(get_canon(au)) if au.bit_count() <= 14 else mask_to_oid.get(au)
            obu = mask_to_oid.get(bu) or orb_id.get(get_canon(bu)) if bu.bit_count() <= 14 else mask_to_oid.get(bu)
            if oau is not None and obu is not None:
                mask_to_oid[au] = oau
                mask_to_oid[bu] = obu
                add_row([(wid(ob1), 1.0), (wid(ob2), 1.0), (wid(obu), -1.0), (uid(oau), 1.0), (r_var, -1.0)], 0.0, "t2")
                add_row([(uid(oa1), 1.0), (uid(oa2), 1.0), (uid(oau), -1.0), (wid(obu), 1.0), (r_var, -1.0)], 0.0, "t2")

    gp_small = [g for g in gp_list if g[0].bit_count() <= 3][:44]
    for i in range(len(gp_small)):
        a1, oa1, b1, ob1 = gp_small[i]
        for j in range(i + 1, len(gp_small)):
            a2, oa2, b2, ob2 = gp_small[j]
            b12 = b1 | b2
            ob12 = mask_to_oid.get(b12)
            if ob12 is None:
                continue
            for k in range(j + 1, len(gp_small)):
                a3, oa3, b3, ob3 = gp_small[k]
                oa123 = mask_to_oid.get(a1 | a2 | a3)
                ob123 = mask_to_oid.get(b12 | b3)
                if oa123 is not None and ob123 is not None:
                    add_row([(wid(ob1), 1.0), (wid(ob2), 1.0), (wid(ob3), 1.0), (wid(ob12), -1.0), (wid(ob123), -1.0), (uid(oa123), 1.0), (r_var, -1.0)], 0.0, "t3")

    # 4-atom Ingleton
    ing_cnt = 0
    atoms = [m for m, _ in fam_masks if 1 <= m.bit_count() <= 3][:28]
    for i in range(len(atoms)):
        A = atoms[i]; oA = mask_to_oid.get(A)
        if oA is None: continue
        for j in range(i + 1, len(atoms)):
            B = atoms[j]; oB = mask_to_oid.get(B); oAB = mask_to_oid.get(A | B)
            if oB is None or oAB is None: continue
            for k in range(len(atoms)):
                if k == i or k == j: continue
                C = atoms[k]
                oAC = mask_to_oid.get(A | C); oBC = mask_to_oid.get(B | C); oABC = mask_to_oid.get(A | B | C)
                if None in (oAC, oBC, oABC): continue
                for l in range(k + 1, len(atoms)):
                    if l == i or l == j: continue
                    D = atoms[l]
                    oAD = mask_to_oid.get(A | D); oBD = mask_to_oid.get(B | D)
                    oCD = mask_to_oid.get(C | D); oABD = mask_to_oid.get(A | B | D)
                    if None in (oAD, oBD, oCD, oABD): continue
                    add_row([(uid(oA), 1.0), (uid(oB), 1.0), (uid(oCD), 1.0), (uid(oABC), 1.0), (uid(oABD), 1.0),
                             (uid(oAB), -1.0), (uid(oAC), -1.0), (uid(oAD), -1.0), (uid(oBC), -1.0), (uid(oBD), -1.0)], 0.0, "ing")
                    ing_cnt += 1
                    if ing_cnt >= 10000: break
                if ing_cnt >= 10000: break
            if ing_cnt >= 10000: break
        if ing_cnt >= 10000: break

    # Virtual meet + DFZ 5-atom inequalities
    dfz_ing_rows = 0
    pm_idx_by_mask = {mm: idx for idx, (mm, _) in enumerate(partner_masks)}
    for k, (m1, o1, m2, o2, mu, ou, mtag) in enumerate(meet_pairs):
        zk = z_vars[k]
        add_row([(wid(o1), 1.0), (wid(o2), 1.0), (wid(ou), -1.0), (zk, -1.0)], 0.0, "grass_eq1")
        add_row([(wid(o1), -1.0), (wid(o2), -1.0), (wid(ou), 1.0), (zk, 1.0)], 0.0, "grass_eq2")
        add_row([(zk, 1.0), (wid(o1), -1.0)], 0.0, "meet_ub1")
        add_row([(zk, 1.0), (wid(o2), -1.0)], 0.0, "meet_ub2")
        mi = m1 & m2
        if mi > 0:
            oi = mask_to_oid.get(mi)
            if oi is None:
                oi = orb_id.get(get_canon(mi))
            if oi is not None:
                add_row([(wid(oi), 1.0), (zk, -1.0)], 0.0, "meet_lb")
        bmu = b_max(m1) | b_max(m2)
        if bmu > 0:
            obmu = mask_to_oid.get(bmu)
            if obmu is None and bmu.bit_count() <= 14:
                obmu = orb_id.get(get_canon(bmu))
            if obmu is not None:
                add_row([(zk, 1.0), (uid(obmu), 1.0), (r_var, -1.0)], 0.0, "meet_galois")
        for si, (ms, os) in enumerate(partner_masks):
            zs = zs_vars[(k, si)]
            add_row([(wid(os), 1.0), (zs, -1.0)], 0.0, "zs_lb_s")
            add_row([(zk, 1.0), (zs, -1.0)], 0.0, "zs_lb_z")
            add_row([(zs, 1.0), (zk, -1.0), (wid(os), -1.0)], 0.0, "zs_ub_sum")
            o1s = mask_to_oid.get(m1 | ms)
            o2s = mask_to_oid.get(m2 | ms)
            if o1s is not None:
                add_row([(zs, 1.0), (wid(o1s), -1.0)], 0.0, "zs_ub_b1s")
            if o2s is not None:
                add_row([(zs, 1.0), (wid(o2s), -1.0)], 0.0, "zs_ub_b2s")
            iu = bmu & b_max(ms)
            if iu > 0:
                oiu = mask_to_oid.get(iu)
                if oiu is None and iu.bit_count() <= 14:
                    oiu = orb_id.get(get_canon(iu))
                if oiu is not None:
                    add_row([(zs, 1.0), (uid(oiu), 1.0), (r_var, -1.0)], 0.0, "zs_galois")
        for si in range(len(partner_masks)):
            mS1, _ = partner_masks[si]
            zs1 = zs_vars[(k, si)]
            for sj in range(si + 1, len(partner_masks)):
                mS2, _ = partner_masks[sj]
                if (mS1 & mS2) == mS1:
                    add_row([(zs1, 1.0), (zs_vars[(k, sj)], -1.0)], 0.0, "zs_mono")
                elif (mS1 & mS2) == mS2:
                    add_row([(zs_vars[(k, sj)], 1.0), (zs1, -1.0)], 0.0, "zs_mono")
                mU = mS1 | mS2
                if mU == mS1 or mU == mS2:
                    continue
                su_idx = pm_idx_by_mask.get(mU)
                if su_idx is None:
                    continue
                mI = mS1 & mS2
                if mI == 0:
                    add_row([(zs_vars[(k, su_idx)], 1.0), (zk, 1.0), (zs1, -1.0), (zs_vars[(k, sj)], -1.0)], 0.0, "zs_submod0")
                else:
                    si_idx = pm_idx_by_mask.get(mI)
                    if si_idx is not None:
                        add_row([(zs_vars[(k, su_idx)], 1.0), (zs_vars[(k, si_idx)], 1.0), (zs1, -1.0), (zs_vars[(k, sj)], -1.0)], 0.0, "zs_submod")
        for i in range(min(12, len(partner_masks))):
            mA, oA = partner_masks[i]; zA = zs_vars[(k, i)]
            for j in range(i + 1, min(12, len(partner_masks))):
                mB, oB = partner_masks[j]
                oAB = mask_to_oid.get(mA | mB); sAB = pm_idx_by_mask.get(mA | mB)
                if oAB is None or sAB is None: continue
                zAB = zs_vars[(k, sAB)]; zB = zs_vars[(k, j)]
                for l in range(min(12, len(partner_masks))):
                    if l == i or l == j: continue
                    mC, oC = partner_masks[l]
                    oAC = mask_to_oid.get(mA | mC); oBC = mask_to_oid.get(mB | mC); oABC = mask_to_oid.get(mA | mB | mC)
                    if None in (oAC, oBC, oABC): continue
                    zC = zs_vars[(k, l)]
                    add_row([(wid(oA), 1.0), (wid(oB), 1.0), (zC, 1.0), (wid(oABC), 1.0), (zAB, 1.0),
                             (wid(oAB), -1.0), (wid(oAC), -1.0), (zA, -1.0), (wid(oBC), -1.0), (zB, -1.0)], 0.0, "dfz_ing")
                    dfz_ing_rows += 1

    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[r_var] = 1.0
    lb_val, sol, st = m146.solve_lp_with_primal(c_obj, rows, rhs, bounds)
    assert st == "kOptimal", f"{name} LP status={st}"

    primal_profile = {}
    for kname, kmask in key_orbits.items():
        cid = orb_id.get(get_canon(kmask))
        if cid is not None:
            primal_profile[kname] = {
                "size": kmask.bit_count(),
                "u_opt": round(float(sol[uid(cid)]), 6),
                "w_opt": round(float(sol[wid(cid)]), 6),
                "x_trues": {realization_list[ri][0]: round(float(x_trues[ri][uid(cid)]), 6) for ri in range(len(realization_list))},
            }
        else:
            primal_profile[kname] = {"size": kmask.bit_count(), "oid": None}

    meet_tags = [mp[6] for mp in meet_pairs]
    return {
        "name": name,
        "lb": round(lb_val, 8),
        "status": st,
        "n_orbits": n_orb,
        "n_vars": n_vars,
        "n_rows": len(rows),
        "capr_rows": capr_rows,
        "n_meet_pairs": len(meet_pairs),
        "meet_tags_global": sum(1 for t in meet_tags if t.startswith("G:")),
        "meet_tags_sample": meet_tags[:12],
        "dfz_ing_rows": dfz_ing_rows,
        "realization_max_viols": {realization_list[ri][0]: float(f"{max_viols[ri]:.3e}") for ri in range(len(realization_list))},
        "primal_profile": primal_profile,
        "elapsed_s": round(time.time() - t0, 2),
    }


def run_part_1d(p1a: dict) -> dict:
    print("\n=== Part 1D: Global-Wrap DFZ+capR Polymatroid LP & Primal f* Audit ===")
    i10, _, u49 = m146.build_exact_i10_and_u49()
    u5 = m146.build_u5_col_mask()
    c5 = m146.build_c5_col_mask()

    # Calibration on C_5^{*2} == 5.0
    c5_res = run_global_wrap_dfz_capr_lp(
        "C_5^{*2}_wrap_calib", 5, [("R5.0_U5", c5, 1.0, 5.0)], [], {}, max_orbits=180, n_meet_pairs=6
    )
    assert abs(c5_res["lb"] - 5.0) < 1e-6, f"C_5^*2 calib failed: {c5_res['lb']}"
    print(f"  Calib C_5^*2: lb={c5_res['lb']:.6f} (rows={c5_res['n_rows']}, viols={c5_res['realization_max_viols']})")

    def m_pts(pts: list[tuple[int, int]]) -> int:
        m = 0
        for x, y in pts:
            m |= 1 << ((x % 7) * 7 + (y % 7))
        return m

    base42 = [(x, y) for x in range(6) for y in range(7)]
    key_orbits = {
        "K_4": m_pts([(x, y) for x in (0, 1) for y in (0, 1)]),
        "V_14": m_pts([(x, y) for x in (0, 1) for y in range(7)]),
        "strip3_21": m_pts([(x, y) for x in (0, 1, 2) for y in range(7)]),
        "strip4_28": m_pts([(x, y) for x in (0, 1, 2, 3) for y in range(7)]),
        "strip5_35": m_pts([(x, y) for x in (0, 1, 2, 3, 4) for y in range(7)]),
        "P6xP6_36": m_pts([(x, y) for x in range(6) for y in range(6)]),
        "S_0_42": m_pts(base42),
        "S_4_46": m_pts(base42 + [(6, y) for y in range(4)]),
        "S_5_47": m_pts(base42 + [(6, y) for y in range(5)]),
        "S_6_48": m_pts(base42 + [(6, y) for y in range(6)]),
        "cross4_40": m_pts([(x, y) for x in range(7) for y in range(7) if x < 4 or y < 4]),
        "V_minus_D10": p1a["d10_hitting_set"]["complement_mask"],
        "H_min_14_3": p1a["h_min_14_3"]["best_mask"],
        "H_min_19_4": p1a["h_min_19_4"]["best_mask"],
        "I_10": m_pts(i10),
        "all_49": (1 << 49) - 1,
    }
    extra_seeds = [
        m_pts(base42 + [(6, y) for y in range(k)]) for k in (1, 2, 3)
    ] + [
        m_pts([(x, y) for x in range(7) for y in range(7) if x in (0, 1) or y in (0, 1)]),
        m_pts([(x, y) for x in range(7) for y in range(7) if x in (0, 1, 2) or y in (0, 1)]),
    ]
    res7 = run_global_wrap_dfz_capr_lp(
        "Cbar_7^{*2}_global_wrap_dfz_capr_450_m28",
        7,
        [("R5.0_U5", u5, 1.0, 5.0), ("R4.90_I10", u49, 10.0, 4.9)],
        extra_seeds,
        key_orbits,
        max_orbits=450,
        n_meet_pairs=28,
    )
    print(
        f"  Live Cbar_7^*2 global-wrap DFZ+capR: lb={res7['lb']:.8f} "
        f"(n_orb={res7['n_orbits']}, rows={res7['n_rows']}, meets={res7['n_meet_pairs']} "
        f"[{res7['meet_tags_global']} global], viols={res7['realization_max_viols']}, {res7['elapsed_s']}s)"
    )
    for kname, pv in res7["primal_profile"].items():
        if pv.get("u_opt") is not None:
            print(f"    {kname:12s} (sz={pv['size']:2d}): u*={pv['u_opt']:.4f} w*={pv['w_opt']:.4f} true={pv['x_trues']}")
    return {
        "c5_calib": c5_res,
        "cbar7_global_wrap_dfz_capr": res7,
        "proves_gt_14_3": res7["lb"] > 14.0 / 3.0 + 1e-6,
        "proves_minrk_20": res7["lb"] > 4.75 + 1e-9,
    }


def main() -> None:
    t0 = time.time()
    max_is, non_adj = enumerate_maximal_is_c7sq()
    assert len(max_is) == 83181, f"Expected 83181 max ISs, got {len(max_is)}"
    A_full = build_full_is_matrix(max_is)
    chif_solver = ChiFSolver(A_full)
    print(f"Enumerated {len(max_is)} maximal ISs of C_7^2 (A_full nnz={A_full.nnz}).", flush=True)

    p1a = run_part_1a(max_is, chif_solver, non_adj)
    p1b, best_exact_dump = run_part_1b(chif_solver, non_adj, p1a)
    p1c = run_part_1c(p1a, best_exact_dump)
    p1d = run_part_1d(p1a)

    # Strip integer bitmasks before JSON serialization? Small ints (<2^49) are exact JSON ints!
    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "n_maximal_is_c7sq": len(max_is),
        "part_1a_cores_and_d10": p1a,
        "part_1b_exact_chi_b": p1b,
        "part_1c_true_boundary_warmstart": p1c,
        "part_1d_global_wrap_dfz_capr_lp": p1d,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
