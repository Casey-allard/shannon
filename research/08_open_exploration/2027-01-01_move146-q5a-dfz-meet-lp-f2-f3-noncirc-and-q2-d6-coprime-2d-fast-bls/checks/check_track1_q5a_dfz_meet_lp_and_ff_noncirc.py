r"""
Move 146 Track 1 — Proof-Level Q5a:
  Part 1A: Exact R = 49/10 = 4.900000 I_10 realization U_49 of Cbar_7^{*2}[K_10bar]
           (valid over EVERY field and division ring D!).
  Part 1B: 14/3 optimal primal polymatroid anatomy (comparing Move 145's 246-orbit
           LP primal optimum x* vs. true x_5 (R=5.0) and x_49 (R=4.90) realizations).
  Part 1C: Auxiliary Subspace-Meet (DFZ 5-atom) LP extension on Cbar_7^{*2} with
           explicit virtual-meet variables Z_k = W_{B1^(k)} ∩ W_{B2^(k)} and joint
           sums dim(Z_k + W_S), double-verified to max_viol <= 1e-12 on BOTH
           R = 5.0 (U_5) and R = 4.90 (U_49) realizations, plus C_5^{*2} == 5.000000
           calibration!
  Part 1D: Discrete C99 non-circulant F_2 vs F_3 Haemers fitting-matrix solver
           (ff_noncirc_minrk.c) with mandatory calibrations (G_27, G_min, Cbar_7^{*2})
           and live 5 seeds x 2.0s sweeps on Cbar_7^{*2}[K_3] (147v, r=15,14,13)
           and Cbar_7^{*2}[K_4] (196v, r=20,19,18).

Strict constraints:
  - Single-threaded local macOS only (HiGHS threads=1, single-threaded C99).
  - PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - C99 binary compiled transiently into repo/scratch/ and deleted before commit.
"""
from __future__ import annotations

import json
import math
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
C_SRC = Path(__file__).resolve().parent / "ff_noncirc_minrk.c"
C_BIN = REPO_ROOT / "scratch" / "ff_noncirc_minrk"

M145_DIR = (
    REPO_ROOT
    / "research"
    / "08_open_exploration"
    / "2027-01-01_move145-q5a-polymatroid-ingleton-cbar7sq-and-q2-d6-unpolarized-augmenting-bls"
    / "checks"
)
if str(M145_DIR) not in sys.path:
    sys.path.insert(0, str(M145_DIR))
import check_track1_q5a_polymatroid_ingleton_and_schur_parity as m145  # noqa: E402

THETA_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_BAR_7 = 7.0 / THETA_7


def build_exact_i10_and_u49() -> tuple[list[tuple[int, int]], np.ndarray, list[int]]:
    r"""Build exact I_10 in C_7^2 and the 490 x 49 0/1 indicator realization U_49.

    Returns (I_10, U_49, v_col_mask) where v_col_mask[v] is the 49-bit int mask of
    the 10 columns occupied by the 10 clones of vertex v in Z_7^2.
    """
    verts = list(product(range(7), repeat=2))
    v2i = {v: i for i, v in enumerate(verts)}
    # Solve exact 2x2 clique MILP for I_10 (verified unique up to Aut)
    rr, cc, dd = [], [], []
    for ri, (x, y) in enumerate(verts):
        for dx in (0, 1):
            for dy in (0, 1):
                rr.append(ri)
                cc.append(v2i[((x + dx) % 7, (y + dy) % 7)])
                dd.append(1.0)
    A = coo_matrix((dd, (rr, cc)), shape=(49, 49)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.addVars(49, np.zeros(49), np.ones(49))
    h.changeColsIntegrality(49, np.arange(49, dtype=np.int32), np.ones(49, dtype=highspy.HighsVarType))
    h.changeColsCost(49, np.arange(49, dtype=np.int32), -np.ones(49))
    h.addRows(49, np.full(49, -highspy.kHighsInf), np.ones(49), A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data)
    h.run()
    sol = np.array(h.getSolution().col_value)
    i10 = [verts[i] for i in range(49) if sol[i] > 0.5]
    assert len(i10) == 10, f"Expected I_10, got {len(i10)}"
    # Verify strict independence in C_7^2
    for a in range(10):
        for b in range(a + 1, 10):
            dx = (i10[a][0] - i10[b][0]) % 7
            dy = (i10[a][1] - i10[b][1]) % 7
            assert not (dx in (0, 1, 6) and dy in (0, 1, 6))

    # Build 490 x 49 indicator matrix U_49 using all 49 translates S_t = I_10 + t
    U49 = np.zeros((490, 49), dtype=np.float64)
    v_col_mask = [0] * 49
    for vi, (vx, vy) in enumerate(verts):
        cols = []
        for ti, (tx, ty) in enumerate(verts):
            if ((vx - tx) % 7, (vy - ty) % 7) in i10:
                cols.append(ti)
        assert len(cols) == 10, f"Vertex {vi} hit {len(cols)} translates"
        mask = 0
        for ci, ti in enumerate(cols):
            U49[vi * 10 + ci, ti] = 1.0
            mask |= 1 << ti
        v_col_mask[vi] = mask

    # Exhaustive verification of M = U_49 @ U_49^T (490 x 490 float64 is within N<=500!)
    M = U49 @ U49.T
    # ALL 49 diagonal 10x10 blocks == I_10
    eye10 = np.eye(10)
    for vi in range(49):
        blk = M[vi * 10 : (vi + 1) * 10, vi * 10 : (vi + 1) * 10]
        assert np.array_equal(blk, eye10), f"Diag block {vi} != I_10!"
    # ALL 49 * 8 adjacent off-diagonal 10x10 blocks == 0
    zero10 = np.zeros((10, 10))
    adj_checked = 0
    for u, (ux, uy) in enumerate(verts):
        for v, (vx, vy) in enumerate(verts):
            if u == v:
                continue
            dx = (ux - vx) % 7
            dy = (uy - vy) % 7
            if dx in (0, 1, 6) and dy in (0, 1, 6):
                blk = M[u * 10 : (u + 1) * 10, v * 10 : (v + 1) * 10]
                assert np.array_equal(blk, zero10), f"Adj block ({u},{v}) != 0!"
                adj_checked += 1
    assert adj_checked == 49 * 8
    # Exact rank check over R (<= 49)
    rk = int(np.linalg.matrix_rank(M))
    assert rk == 49, f"Expected rank 49, got {rk}"
    print(f"  [VERIFIED] Exact I_10={i10}")
    print(f"  [VERIFIED] U_49 (490x49) 0/1: 49/49 diag==I_10, {adj_checked}/{49*8} adj==0, rank={rk} -> H_f^D(Cbar_7^*2) <= 49/10 = 4.900000")
    return i10, U49, v_col_mask


def build_u5_col_mask() -> list[int]:
    r"""5-bit column mask per vertex for exact R=5.0 C_7 -> C_5 pullback realization."""
    hom = (0, 1, 2, 3, 4, 0, 1)
    masks = [0] * 49
    for x in range(7):
        for y in range(7):
            c = (hom[x] + 2 * hom[y]) % 5
            masks[x * 7 + y] = 1 << c
    return masks


def build_c5_col_mask() -> list[int]:
    masks = [0] * 25
    for x in range(5):
        for y in range(5):
            masks[x * 5 + y] = 1 << ((x + 2 * y) % 5)
    return masks


def solve_lp_with_primal(
    c_obj: np.ndarray,
    rows: list[dict[int, float]],
    rhs: list[float],
    bounds: list[tuple[float, float]],
) -> tuple[float, np.ndarray, str]:
    n_vars = len(c_obj)
    n_rows = len(rows)
    rr, cc, vv = [], [], []
    for ri, d in enumerate(rows):
        for cj, val in d.items():
            rr.append(ri)
            cc.append(cj)
            vv.append(val)
    A = coo_matrix((vv, (rr, cc)), shape=(n_rows, n_vars)).tocsr()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("presolve", "on")
    inf = highspy.kHighsInf
    lb = np.array([b[0] for b in bounds], dtype=np.float64)
    ub = np.array([b[1] for b in bounds], dtype=np.float64)
    h.addVars(n_vars, lb, ub)
    h.changeColsCost(n_vars, np.arange(n_vars, dtype=np.int32), c_obj.astype(np.float64))
    h.addRows(
        n_rows,
        np.full(n_rows, -inf),
        np.array(rhs, dtype=np.float64),
        A.nnz,
        A.indptr[:-1].astype(np.int32),
        A.indices.astype(np.int32),
        A.data.astype(np.float64),
    )
    h.run()
    status = str(h.getModelStatus()).replace("HighsModelStatus.", "")
    info = h.getInfo()
    sol = np.array(h.getSolution().col_value, dtype=np.float64)
    return float(info.objective_function_value), sol, status


def run_dfz_meet_orbit_lp(
    name: str,
    p: int,
    realization_list: list[tuple[str, list[int], float, float]],  # (label, v_col_mask, b, R_true)
    extra_seeds: list[int],
    max_orbits: int = 320,
    n_meet_pairs: int = 12,
    inspect_anatomy: bool = False,
) -> dict:
    r"""Aut-orbit Pair-Polymatroid + t=2,3 + Ingleton + Auxiliary Subspace-Meet (DFZ 5-atom) LP.

    Every single linear constraint is checked against ALL realizations in `realization_list`
    (asserting max_viol <= 1e-12 on every realization!).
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
            v = lb.bit_length() - 1
            forb |= nbr_g[v]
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
        if m == 0:
            return
        c = get_canon(m)
        orb_set.add(c)

    seeds = m145.make_seeds_cp_sq(p) + extra_seeds
    for sm in seeds:
        add_mask(sm)
        bm = b_max(sm)
        if bm > 0:
            add_mask(bm)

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

    mask_to_oid: dict[int, int] = {c: i for i, c in enumerate(orbs)}
    fam_masks: list[tuple[int, int]] = []
    seen_fm: set[int] = set()

    def reg_fm(m: int, oid: int) -> None:
        if m not in seen_fm:
            seen_fm.add(m)
            mask_to_oid[m] = oid
            fam_masks.append((m, oid))

    for oid, c in enumerate(orbs):
        reg_fm(c, oid)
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

    # Precompute Aut-averaged indicator union sizes for ALL realizations!
    # For p == 5, U_5 is translation-invariant -> average over perms[:8] (D_4).
    # For p == 7, average over ALL 392 perms (exact Aut(C_7^2)-orbit average)!
    eval_perms = perms[:8] if p == 5 else perms
    n_ep = len(eval_perms)

    def mask_col_union(v_cm: list[int], mask: int) -> int:
        u = 0
        tmp = mask
        while tmp:
            lb = tmp & -tmp
            u |= v_cm[lb.bit_length() - 1]
            tmp ^= lb
        return u

    def aut_avg_rank(v_cm: list[int], b_scale: float, mask: int) -> float:
        pts = [v for v in range(n) if (mask >> v) & 1]
        s = 0
        for pm in eval_perms:
            u = 0
            for v in pts:
                u |= v_cm[pm[v]]
            s += u.bit_count()
        return s / (b_scale * n_ep)

    def aut_avg_meet_and_sum(
        v_cm: list[int], b_scale: float, m1: int, m2: int, ms: int
    ) -> tuple[float, float]:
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

    # First build baseline variables (R, u(orb), w(orb))
    r_var = 0
    n_base_vars = 1 + 2 * n_orb

    def uid(oid: int) -> int:
        return 1 + oid

    def wid(oid: int) -> int:
        return 1 + n_orb + oid

    # First choose auxiliary subspace-meet pairs Z_k = W_{B1^(k)} ∩ W_{B2^(k)}
    # Require that B1, B2, and B1|B2 are ALL in our orbit family so exact Grassmann links Z_k!
    meet_pairs: list[tuple[int, int, int, int, int, int]] = []  # (b1, ob1, b2, ob2, bu, obu)
    if n_meet_pairs > 0:
        # Prioritize vertical x horizontal cross-strip pairs and non-trivial 2D pairs
        cand_b = []
        # 1. Vertical 2xS and Horizontal Sx2 strips of size 4..10
        for s_sz in (4, 6, 8, 10):
            for m, oid in fam_masks:
                if m.bit_count() == s_sz:
                    pts = [(v // p, v % p) for v in range(n) if (m >> v) & 1]
                    xs = {x for x, y in pts}
                    ys = {y for x, y in pts}
                    if len(xs) == 2 and len(ys) == s_sz // 2:
                        cand_b.append(("V", m, oid))
                    elif len(ys) == 2 and len(xs) == s_sz // 2:
                        cand_b.append(("H", m, oid))
                    if len(cand_b) >= 40:
                        break
        # 2. Small distinct non-tube 2D sets (size 2..6)
        for m, oid in fam_masks:
            if 2 <= m.bit_count() <= 6 and len(cand_b) < 70:
                cand_b.append(("G", m, oid))
        # Deduplicate pairs by canonical (min_size, max_size, union_size, inter_size, tags)
        seen_sig = set()
        # First pass: V x H cross-pairs with non-empty intersection and union in orb_id
        for t1, m1, o1 in cand_b:
            if len(meet_pairs) >= n_meet_pairs:
                break
            for t2, m2, o2 in cand_b:
                if m1 >= m2:
                    continue
                if t1 == "V" and t2 != "H":
                    continue
                if t1 == "H" and t2 != "V":
                    continue
                mu = m1 | m2
                if mu == m1 or mu == m2:
                    continue
                ou = mask_to_oid.get(mu)
                if ou is None:
                    ou = orb_id.get(get_canon(mu))
                if ou is None:
                    continue
                sig = (t1, t2, o1, o2, ou, (m1 & m2).bit_count())
                if sig in seen_sig:
                    continue
                seen_sig.add(sig)
                mask_to_oid[mu] = ou
                meet_pairs.append((m1, o1, m2, o2, mu, ou))
                if len(meet_pairs) >= n_meet_pairs:
                    break
        # Fallback pass: any pair (m1, m2) with union in orbit family
        if len(meet_pairs) < n_meet_pairs:
            for _, m1, o1 in cand_b:
                if len(meet_pairs) >= n_meet_pairs:
                    break
                for _, m2, o2 in cand_b:
                    if m1 >= m2:
                        continue
                    mu = m1 | m2
                    if mu == m1 or mu == m2:
                        continue
                    ou = mask_to_oid.get(mu)
                    if ou is None:
                        ou = orb_id.get(get_canon(mu))
                    if ou is None:
                        continue
                    sig = ("ANY", min(o1, o2), max(o1, o2), ou, (m1 & m2).bit_count())
                    if sig in seen_sig:
                        continue
                    seen_sig.add(sig)
                    mask_to_oid[mu] = ou
                    meet_pairs.append((m1, o1, m2, o2, mu, ou))
                    if len(meet_pairs) >= n_meet_pairs:
                        break

    # Select representative partner sets S for each Z_k: singletons, pairs, triples, K_4, 2xS strips
    partner_masks: list[tuple[int, int]] = []
    seen_po: set[int] = set()
    # Always include small canonical sets + vertical/horizontal strips
    for c, oid in [(c, i) for i, c in enumerate(orbs)]:
        if c.bit_count() <= 4 and oid not in seen_po:
            partner_masks.append((c, oid))
            seen_po.add(oid)
            if len(partner_masks) >= 18:
                break
    for c, oid in [(c, i) for i, c in enumerate(orbs)]:
        if 5 <= c.bit_count() <= 14 and oid not in seen_po and len(partner_masks) < 28:
            partner_masks.append((c, oid))
            seen_po.add(oid)

    # Create variable indices for z_k and sum(Z_k, S_idx)
    next_var = n_base_vars
    z_vars: list[int] = []
    zs_vars: dict[tuple[int, int], int] = {}  # (k, s_local_idx) -> var_id
    for k in range(len(meet_pairs)):
        z_vars.append(next_var)
        next_var += 1
        for si in range(len(partner_masks)):
            zs_vars[(k, si)] = next_var
            next_var += 1
    n_vars = next_var

    # Build exact truth vectors for EVERY realization in realization_list!
    x_trues: list[np.ndarray] = []
    for label, v_cm, b_scale, r_true in realization_list:
        xt = np.zeros(n_vars, dtype=np.float64)
        xt[r_var] = r_true
        for oid, c in enumerate(orbs):
            val = aut_avg_rank(v_cm, b_scale, c)
            xt[uid(oid)] = val
            xt[wid(oid)] = val
        for k, (m1, o1, m2, o2, mu, ou) in enumerate(meet_pairs):
            zm, _ = aut_avg_meet_and_sum(v_cm, b_scale, m1, m2, 0)
            xt[z_vars[k]] = zm
            # Sanity check Grassmann equality on truth vector!
            g_err = abs(xt[wid(o1)] + xt[wid(o2)] - xt[wid(ou)] - zm)
            assert g_err <= 1e-12, f"Grassmann err on {label} k={k}: {g_err}"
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
            if viol > 1e-9:
                raise AssertionError(
                    f"REALIZATION VIOLATION on {name} [{realization_list[ri][0]}] ({tag}): "
                    f"lhs={lhs:.12f} > rhs={b:.12f} (row={clean})"
                )
        seen_rows.add(sig)
        rows.append(clean)
        rhs.append(b)

    # ---- Baseline Move 145 inequalities ----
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

    tube_fam = [(m, o) for m, o in fam_masks if all(((m >> (x * p + y)) & 1) == 0 for x in range(2, p) for y in range(p))]
    for m1, o1 in tube_fam:
        c1 = m1.bit_count()
        for m2, o2 in tube_fam:
            if o1 != o2 and m2.bit_count() > c1 and (m1 & m2) == m1:
                add_row([(uid(o1), 1.0), (uid(o2), -1.0)], 0.0, "mono_tube")
                add_row([(wid(o1), 1.0), (wid(o2), -1.0)], 0.0, "mono_tube")
    for m1, o1 in fam_masks[:500]:
        c1 = m1.bit_count()
        for m2, o2 in fam_masks[:500]:
            if o1 != o2 and m2.bit_count() > c1 and (m1 & m2) == m1:
                add_row([(uid(o1), 1.0), (uid(o2), -1.0)], 0.0, "mono")
                add_row([(wid(o1), 1.0), (wid(o2), -1.0)], 0.0, "mono")

    small_fam = tube_fam + [(m, o) for m, o in fam_masks if m.bit_count() <= 14][:180]
    n_sm = len(small_fam)
    for i in range(n_sm):
        m1, o1 = small_fam[i]
        for j in range(i + 1, n_sm):
            m2, o2 = small_fam[j]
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
            ps_u = [(uid(ou), 1.0), (uid(o1), -1.0), (uid(o2), -1.0)]
            ps_w = [(wid(ou), 1.0), (wid(o1), -1.0), (wid(o2), -1.0)]
            if oi >= 0:
                ps_u.append((uid(oi), 1.0))
                ps_w.append((wid(oi), 1.0))
            add_row(ps_u, 0.0, "submod")
            add_row(ps_w, 0.0, "submod")

    gp_list = gp_list[:320]
    t2_cnt = 0
    for i in range(len(gp_list)):
        a1, oa1, b1, ob1 = gp_list[i]
        for j in range(i + 1, len(gp_list)):
            a2, oa2, b2, ob2 = gp_list[j]
            au = a1 | a2
            bu = b1 | b2
            oau = mask_to_oid.get(au)
            if oau is None and au.bit_count() <= 14:
                oau = orb_id.get(get_canon(au))
            obu = mask_to_oid.get(bu)
            if obu is None and bu.bit_count() <= 14:
                obu = orb_id.get(get_canon(bu))
            if oau is not None and obu is not None:
                mask_to_oid[au] = oau
                mask_to_oid[bu] = obu
                add_row([(wid(ob1), 1.0), (wid(ob2), 1.0), (wid(obu), -1.0), (uid(oau), 1.0), (r_var, -1.0)], 0.0, "t2")
                add_row([(uid(oa1), 1.0), (uid(oa2), 1.0), (uid(oau), -1.0), (wid(obu), 1.0), (r_var, -1.0)], 0.0, "t2")
                t2_cnt += 1

    t3_cnt = 0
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
                    t3_cnt += 1

    ing_cnt = 0
    atoms = [m for m, o in fam_masks if 1 <= m.bit_count() <= 3][:28]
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

    # ---- NEW: Auxiliary Subspace-Meet (DFZ 5-atom) Inequalities! ----
    meet_rows = 0
    dfz_ing_rows = 0
    for k, (m1, o1, m2, o2, mu, ou) in enumerate(meet_pairs):
        zk = z_vars[k]
        # Exact Grassmann equality: w(B1) + w(B2) - w(B1 U B2) == z_k
        add_row([(wid(o1), 1.0), (wid(o2), 1.0), (wid(ou), -1.0), (zk, -1.0)], 0.0, "grass_eq1")
        add_row([(wid(o1), -1.0), (wid(o2), -1.0), (wid(ou), 1.0), (zk, 1.0)], 0.0, "grass_eq2")
        # Meet bounds: z_k <= w(B1), z_k <= w(B2), w(B1 ∩ B2) <= z_k
        add_row([(zk, 1.0), (wid(o1), -1.0)], 0.0, "meet_ub1")
        add_row([(zk, 1.0), (wid(o2), -1.0)], 0.0, "meet_ub2")
        mi = m1 & m2
        if mi > 0:
            oi = mask_to_oid.get(mi)
            if oi is None:
                oi = orb_id.get(get_canon(mi))
            if oi is not None:
                add_row([(wid(oi), 1.0), (zk, -1.0)], 0.0, "meet_lb")
        # Meet Galois orthogonality: if (m1, o1) and (m2, o2) have b_max, Z_k perp U_{b_max(m1) U b_max(m2)}!
        bm1 = b_max(m1)
        bm2 = b_max(m2)
        bmu = bm1 | bm2
        if bmu > 0:
            obmu = mask_to_oid.get(bmu)
            if obmu is None and bmu.bit_count() <= 14:
                obmu = orb_id.get(get_canon(bmu))
            if obmu is not None:
                add_row([(zk, 1.0), (uid(obmu), 1.0), (r_var, -1.0)], 0.0, "meet_galois")
        meet_rows += 5

        # Partner sums dim(Z_k + W_S)
        for si, (ms, os) in enumerate(partner_masks):
            zs = zs_vars[(k, si)]
            add_row([(wid(os), 1.0), (zs, -1.0)], 0.0, "zs_lb_s")
            add_row([(zk, 1.0), (zs, -1.0)], 0.0, "zs_lb_z")
            add_row([(zs, 1.0), (zk, -1.0), (wid(os), -1.0)], 0.0, "zs_ub_sum")
            # Since Z_k <= W_{B1} and Z_k <= W_{B2}, Z_k + W_S <= W_{B1 U S} and W_{B2 U S}
            o1s = mask_to_oid.get(m1 | ms)
            o2s = mask_to_oid.get(m2 | ms)
            if o1s is not None:
                add_row([(zs, 1.0), (wid(o1s), -1.0)], 0.0, "zs_ub_b1s")
            if o2s is not None:
                add_row([(zs, 1.0), (wid(o2s), -1.0)], 0.0, "zs_ub_b2s")
            # Subspace orthogonality for Z_k + W_S:
            # Z_k perp U_{bm1 U bm2}, W_S perp U_{b_max(ms)} -> (Z_k + W_S) perp U_{(bm1 U bm2) ∩ b_max(ms)}
            inter_u = bmu & b_max(ms)
            if inter_u > 0:
                oiu = mask_to_oid.get(inter_u)
                if oiu is None and inter_u.bit_count() <= 14:
                    oiu = orb_id.get(get_canon(inter_u))
                if oiu is not None:
                    add_row([(zs, 1.0), (uid(oiu), 1.0), (r_var, -1.0)], 0.0, "zs_galois")
            meet_rows += 3

        # Submodularity between Z_k + S1 and S2 / Z_k + S2
        for si in range(len(partner_masks)):
            mS1, oS1 = partner_masks[si]
            zs1 = zs_vars[(k, si)]
            for sj in range(si + 1, len(partner_masks)):
                mS2, oS2 = partner_masks[sj]
                # If mS1 subset mS2: Z_k + S1 <= Z_k + S2
                if (mS1 & mS2) == mS1:
                    add_row([(zs1, 1.0), (zs_vars[(k, sj)], -1.0)], 0.0, "zs_mono")
                elif (mS1 & mS2) == mS2:
                    add_row([(zs_vars[(k, sj)], 1.0), (zs1, -1.0)], 0.0, "zs_mono")
                # Check if union exists in partner_masks
                mU = mS1 | mS2
                if mU == mS1 or mU == mS2:
                    continue
                su_idx = next((idx for idx, (mm, _) in enumerate(partner_masks) if mm == mU), None)
                if su_idx is None:
                    continue
                mI = mS1 & mS2
                if mI == 0:
                    # dim(Z+S1) + dim(Z+S2) >= dim(Z+S1+S2) + dim(Z)
                    add_row([(zs_vars[(k, su_idx)], 1.0), (zk, 1.0), (zs1, -1.0), (zs_vars[(k, sj)], -1.0)], 0.0, "zs_submod0")
                else:
                    si_idx = next((idx for idx, (mm, _) in enumerate(partner_masks) if mm == mI), None)
                    if si_idx is not None:
                        add_row([(zs_vars[(k, su_idx)], 1.0), (zs_vars[(k, si_idx)], 1.0), (zs1, -1.0), (zs_vars[(k, sj)], -1.0)], 0.0, "zs_submod")
                meet_rows += 1

        # 5-atom DFZ / Ingleton with virtual atom Z_k:
        # For (A=S_i, B=S_j, C=S_l, D=Z_k):
        #   w(A) + w(B) + dim(C+Z) + w(A+B+C) + dim(A+B+Z)
        #   <= w(A+B) + w(A+C) + dim(A+Z) + w(B+C) + dim(B+Z)
        # (and symmetrically with D=S_l, C=Z_k!)
        pm_idx_by_mask = {mm: idx for idx, (mm, _) in enumerate(partner_masks)}
        for i in range(min(14, len(partner_masks))):
            mA, oA = partner_masks[i]
            zA = zs_vars[(k, i)]
            for j in range(i + 1, min(14, len(partner_masks))):
                mB, oB = partner_masks[j]
                oAB = mask_to_oid.get(mA | mB)
                sAB = pm_idx_by_mask.get(mA | mB)
                if oAB is None or sAB is None:
                    continue
                zAB = zs_vars[(k, sAB)]
                zB = zs_vars[(k, j)]
                for l in range(min(14, len(partner_masks))):
                    if l == i or l == j:
                        continue
                    mC, oC = partner_masks[l]
                    oAC = mask_to_oid.get(mA | mC)
                    oBC = mask_to_oid.get(mB | mC)
                    oABC = mask_to_oid.get(mA | mB | mC)
                    if None in (oAC, oBC, oABC):
                        continue
                    zC = zs_vars[(k, l)]
                    add_row(
                        [
                            (wid(oA), 1.0), (wid(oB), 1.0), (zC, 1.0), (wid(oABC), 1.0), (zAB, 1.0),
                            (wid(oAB), -1.0), (wid(oAC), -1.0), (zA, -1.0), (wid(oBC), -1.0), (zB, -1.0),
                        ],
                        0.0,
                        "dfz_ing_zk",
                    )
                    dfz_ing_rows += 1
                    if dfz_ing_rows >= 8000:
                        break
                if dfz_ing_rows >= 8000:
                    break
            if dfz_ing_rows >= 8000:
                break

    c_obj = np.zeros(n_vars)
    c_obj[r_var] = 1.0
    val, sol, st = solve_lp_with_primal(c_obj, rows, rhs, bounds)
    assert st == "kOptimal", f"{name} LP status={st}"
    for ri, mv in enumerate(max_viols):
        assert mv <= 1e-12, f"{name} real[{ri}] max_viol={mv}"

    anatomy = None
    if inspect_anatomy:
        # Compare primal optimum x* vs R=5.0 and R=4.90 truth vectors!
        diffs = []
        for oid, c in enumerate(orbs):
            pts = [(v // p, v % p) for v in range(n) if (c >> v) & 1]
            u_opt = float(sol[uid(oid)])
            w_opt = float(sol[wid(oid)])
            avg_opt = 0.5 * (u_opt + w_opt)
            vals_real = {label: round(float(x_trues[ri][uid(oid)]), 4) for ri, (label, _, _, _) in enumerate(realization_list)}
            r49_val = vals_real.get("R4.90_I10", vals_real[realization_list[0][0]])
            gap_to_r49 = r49_val - avg_opt
            diffs.append({
                "oid": oid,
                "size": c.bit_count(),
                "sample_pts": pts[:6],
                "u_opt": round(u_opt, 4),
                "w_opt": round(w_opt, 4),
                "avg_opt": round(avg_opt, 4),
                "real_vals": vals_real,
                "gap_r49_minus_opt": round(gap_to_r49, 4),
            })
        diffs.sort(key=lambda d: -d["gap_r49_minus_opt"])
        tight_galois = 0
        for m, a_oid, bm, b_oid in gp_list:
            slack = val - (sol[uid(a_oid)] + sol[wid(b_oid)])
            if slack <= 1e-6:
                tight_galois += 1
        anatomy = {
            "tight_galois_pairs": tight_galois,
            "total_galois_pairs": len(gp_list),
            "top10_largest_gap_orbits": diffs[:10],
            "top5_saturated_orbits": sorted(diffs, key=lambda d: d["gap_r49_minus_opt"])[:5],
        }

    return {
        "graph": name,
        "p": p,
        "n_orbits": n_orb,
        "n_meet_pairs": len(meet_pairs),
        "n_partner_masks": len(partner_masks),
        "n_vars": n_vars,
        "n_rows": len(rows),
        "t2_rows": t2_cnt,
        "t3_rows": t3_cnt,
        "ingleton_rows": ing_cnt,
        "meet_rows": meet_rows,
        "dfz_ing_rows": dfz_ing_rows,
        "realization_max_viols": {realization_list[i][0]: float(max_viols[i]) for i in range(len(realization_list))},
        "lb": round(val, 8),
        "status": st,
        "runtime_sec": round(time.time() - t0, 2),
        "anatomy": anatomy,
    }


def compile_ff_c() -> None:
    C_BIN.parent.mkdir(parents=True, exist_ok=True)
    cmd = ["clang", "-O3", "-std=c99", "-Wall", "-Wextra", "-Werror", str(C_SRC), "-lm", "-o", str(C_BIN)]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"clang compile failed:\n{res.stderr}")


def write_zero_graph(path: Path, p: int, r: int, zero_adj: np.ndarray, piv_clique: list[int]) -> None:
    n = zero_adj.shape[0]
    assert len(piv_clique) <= r, f"Pivot clique size {len(piv_clique)} > r={r}"
    assert len(set(piv_clique)) == len(piv_clique), "Duplicate pivot vertices!"
    for i in range(len(piv_clique)):
        for j in range(i + 1, len(piv_clique)):
            assert zero_adj[piv_clique[i], piv_clique[j]] == 1, f"Pivot pair ({piv_clique[i]}, {piv_clique[j]}) not a zero-edge!"
    with path.open("w") as f:
        f.write(f"{p} {n} {r}\n")
        f.write(f"{len(piv_clique)}" + "".join(f" {v}" for v in piv_clique) + "\n")
        for i in range(n):
            nbrs = [j for j in range(n) if j != i and zero_adj[i, j] == 1]
            f.write(f"{len(nbrs)}")
            for j in nbrs:
                f.write(f" {j}")
            f.write("\n")


def verify_dumped_matrix(dump_path: Path, zero_adj: np.ndarray) -> tuple[int, int]:
    lines = dump_path.read_text().strip().splitlines()
    p, n, r = map(int, lines[0].split())
    U = np.array([[int(x) for x in lines[1 + i].split()] for i in range(n)], dtype=np.int64)
    W = np.array([[int(x) for x in lines[1 + n + i].split()] for i in range(n)], dtype=np.int64)
    M = (U @ W.T) % p
    diag_err = int(np.sum(np.diag(M) == 0))
    off_err = int(np.sum(M[zero_adj == 1] != 0))
    assert diag_err == 0 and off_err == 0, f"Dumped matrix verification FAILED: diag={diag_err}, off={off_err}"
    # Verify exact rank over F_p
    A = M.copy()
    rk = 0
    for c in range(n):
        piv = next((i for i in range(rk, n) if A[i, c] != 0), None)
        if piv is None:
            continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, c]), -1, p)
        A[rk] = (A[rk] * inv) % p
        for i in range(n):
            if i != rk and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[rk]) % p
        rk += 1
    assert rk <= r, f"Rank {rk} exceeds target {r}!"
    return rk, r


def build_g27_zero_adj() -> np.ndarray:
    r"""Non-edges of 10-regular G_27 complement (= 16-regular skew graph of 27 lines)."""
    lines = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    n = 27
    inter = np.zeros((n, n), dtype=np.int8)
    for u in range(n):
        for v in range(u + 1, n):
            lu, lv = lines[u], lines[v]
            hit = False
            if lu[0] == "a" and lv[0] == "b" and lu[1] != lv[1]: hit = True
            elif lu[0] == "a" and lv[0] == "c" and lu[1] in (lv[1], lv[2]): hit = True
            elif lu[0] == "b" and lv[0] == "c" and lu[1] in (lv[1], lv[2]): hit = True
            elif lu[0] == "c" and lv[0] == "c" and len({lu[1], lu[2], lv[1], lv[2]}) == 4: hit = True
            if hit:
                inter[u, v] = inter[v, u] = 1
    skew = 1 - inter
    np.fill_diagonal(skew, 0)
    return skew


def build_gmin_zero_adj() -> np.ndarray:
    r"""Step 16 G_min (15v) zero-edges = even support intersection."""
    triples = [
        (0, 3, 5), (0, 4, 5), (1, 3, 4), (1, 3, 5), (1, 4, 5),
        (2, 3, 4), (2, 3, 5), (2, 4, 5), (3, 4, 5),
    ]
    U = np.zeros((15, 6), dtype=np.int64)
    for k in range(6):
        U[k, k] = 1
    for i, t in enumerate(triples):
        for k in t:
            U[6 + i, k] = 1
    M = (U @ U.T) % 2
    zero = (M == 0).astype(np.int8)
    np.fill_diagonal(zero, 0)
    return zero


def build_cbar7sq_blowup_zero_adj(b: int) -> np.ndarray:
    r"""Zero-edges of Cbar_7^{*2}[K_bbar] (49*b verts)."""
    n = 49 * b
    z = np.zeros((n, n), dtype=np.int8)
    verts = list(product(range(7), repeat=2))
    for i, (xi, yi) in enumerate(verts):
        for j, (xj, yj) in enumerate(verts):
            dx = (xi - xj) % 7
            dy = (yi - yj) % 7
            if dx in (0, 1, 6) and dy in (0, 1, 6):
                for c1 in range(b):
                    for c2 in range(b):
                        u = i * b + c1
                        v = j * b + c2
                        if u != v:
                            z[u, v] = 1
    return z


def run_ff_sweep(label: str, zero_adj: np.ndarray, piv_clique: list[int], p: int, r: int, n_seeds: int, tl: float, dump_sat: bool = False) -> dict:
    gpath = REPO_ROOT / "scratch" / f"ff_{label}_p{p}_r{r}.txt"
    dpath = REPO_ROOT / "scratch" / f"ff_{label}_p{p}_r{r}_dump.txt"
    write_zero_graph(gpath, p, r, zero_adj, piv_clique)
    runs = []
    any_sat = False
    verified_rk = None
    best_E = 10**9
    for s in range(n_seeds):
        args = [str(C_BIN), str(gpath), f"{tl:.2f}", str(1000 * r + 97 * p + s)]
        if dump_sat:
            args.append(str(dpath))
        res = subprocess.run(args, capture_output=True, text=True, timeout=tl + 15.0, check=True)
        rec = json.loads(res.stdout.strip())
        runs.append(rec)
        if rec["best_E"] < best_E:
            best_E = rec["best_E"]
        if rec["sat"]:
            any_sat = True
            if dump_sat and dpath.exists():
                verified_rk, _ = verify_dumped_matrix(dpath, zero_adj)
            break
    if gpath.exists():
        gpath.unlink()
    if dpath.exists():
        dpath.unlink()
    return {
        "label": label,
        "p": p,
        "N": int(zero_adj.shape[0]),
        "r": r,
        "n_seeds": n_seeds,
        "tl_per_seed": tl,
        "any_sat": any_sat,
        "best_E": best_E,
        "verified_rank": verified_rk,
        "runs": runs,
    }


def main() -> None:
    t0 = time.time()
    print("=== Part 1A: Exact I_10 R=4.900000 Realization U_49 ===")
    i10, _, u49_mask = build_exact_i10_and_u49()
    u5_mask = build_u5_col_mask()
    c5_mask = build_c5_col_mask()
    # Add I_10 itself as an extra seed mask!
    i10_mask = sum(1 << (x * 7 + y) for x, y in i10)
    all49_mask = (1 << 49) - 1
    k4_mask = sum(1 << (x * 7 + y) for x in (0, 1) for y in (0, 1))
    extra7 = [i10_mask, all49_mask, all49_mask ^ k4_mask]

    print("\n=== Part 1B: 14/3 Primal Anatomy & Baseline Check ===")
    c5_lp = run_dfz_meet_orbit_lp(
        "C_5^{*2}_calib", 5, [("R5.0_U5", c5_mask, 1.0, 5.0)], [], max_orbits=180, n_meet_pairs=4
    )
    assert abs(c5_lp["lb"] - 5.0) < 1e-6, f"C_5^*2 calib failed: {c5_lp['lb']}"
    print(f"  Calib C_5^*2 (DFZ-meet): lb={c5_lp['lb']:.6f} (rows={c5_lp['n_rows']}, meet={c5_lp['meet_rows']}, dfz_ing={c5_lp['dfz_ing_rows']}, viols={c5_lp['realization_max_viols']})")

    cb7_base = run_dfz_meet_orbit_lp(
        "Cbar_7^{*2}_base_anatomy", 7,
        [("R5.0_U5", u5_mask, 1.0, 5.0), ("R4.90_I10", u49_mask, 10.0, 4.9)],
        extra7, max_orbits=320, n_meet_pairs=0, inspect_anatomy=True,
    )
    print(f"  Base+I10 Cbar_7^*2: lb={cb7_base['lb']:.6f} (n_orb={cb7_base['n_orbits']}, rows={cb7_base['n_rows']}, viols={cb7_base['realization_max_viols']})")
    print(f"    tight Galois pairs: {cb7_base['anatomy']['tight_galois_pairs']} / {cb7_base['anatomy']['total_galois_pairs']}")
    for row in cb7_base["anatomy"]["top10_largest_gap_orbits"][:5]:
        print(f"    gap orbit sz={row['size']:2d}: opt={row['avg_opt']:.4f} vs {row['real_vals']} (gap={row['gap_r49_minus_opt']:+.4f})")

    print("\n=== Part 1C: Auxiliary Subspace-Meet (DFZ 5-atom) LP on Cbar_7^{*2} ===")
    cb7_dfz = run_dfz_meet_orbit_lp(
        "Cbar_7^{*2}_dfz_meet", 7,
        [("R5.0_U5", u5_mask, 1.0, 5.0), ("R4.90_I10", u49_mask, 10.0, 4.9)],
        extra7, max_orbits=320, n_meet_pairs=12, inspect_anatomy=True,
    )
    print(f"  DFZ-MEET Cbar_7^*2: lb={cb7_dfz['lb']:.6f} (n_orb={cb7_dfz['n_orbits']}, meets={cb7_dfz['n_meet_pairs']}, rows={cb7_dfz['n_rows']}, meet_r={cb7_dfz['meet_rows']}, dfz_ing={cb7_dfz['dfz_ing_rows']}, viols={cb7_dfz['realization_max_viols']})")
    print(f"    vs threshold 4.750000 (theta_bar_7^2={THETA_BAR_7**2:.6f}, U49 upper={4.9:.6f})")

    print("\n=== Part 1D: Discrete C99 Non-Circulant F_2 vs F_3 Fitting-Matrix Search ===")
    compile_ff_c()
    g27_z = build_g27_zero_adj()
    gmin_z = build_gmin_zero_adj()
    cb7_1_z = build_cbar7sq_blowup_zero_adj(1)
    cb7_3_z = build_cbar7sq_blowup_zero_adj(3)
    cb7_4_z = build_cbar7sq_blowup_zero_adj(4)

    piv_g27 = [0, 1, 2, 3, 4, 5]
    piv_gmin = [0, 1, 2, 3, 4, 5]
    piv_cb7_1 = [0, 1, 7, 8]
    piv_cb7_3 = [v * 3 + c for v in (0, 1, 7, 8) for c in range(3)]
    piv_cb7_4 = [v * 4 + c for v in (0, 1, 7, 8) for c in range(4)]

    calibs = [
        run_ff_sweep("calib_G27", g27_z, piv_g27, 2, 7, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_G27", g27_z, piv_g27, 2, 6, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_G27", g27_z, piv_g27, 3, 7, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_G27", g27_z, piv_g27, 3, 6, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_Gmin", gmin_z, piv_gmin, 2, 6, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_Gmin", gmin_z, piv_gmin, 3, 6, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_Cbar7sq", cb7_1_z, piv_cb7_1, 2, 5, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_Cbar7sq", cb7_1_z, piv_cb7_1, 2, 4, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_Cbar7sq", cb7_1_z, piv_cb7_1, 3, 5, 3, 1.0, dump_sat=True),
        run_ff_sweep("calib_Cbar7sq", cb7_1_z, piv_cb7_1, 3, 4, 3, 1.0, dump_sat=True),
    ]
    for c in calibs:
        print(f"  Calib {c['label']:13s} F_{c['p']} r={c['r']}: sat={str(c['any_sat']):5s} best_E={c['best_E']:3d} ver_rk={c['verified_rank']}")
    # Assert mandatory calibrations!
    cmap = {(c["label"], c["p"], c["r"]): c["any_sat"] for c in calibs}
    assert cmap[("calib_G27", 2, 7)] and not cmap[("calib_G27", 2, 6)], "G_27 F2 calib failed"
    assert cmap[("calib_G27", 3, 7)] and not cmap[("calib_G27", 3, 6)], "G_27 F3 calib failed"
    assert cmap[("calib_Gmin", 2, 6)] and not cmap[("calib_Gmin", 3, 6)], "G_min parity calib failed"
    assert cmap[("calib_Cbar7sq", 2, 5)] and not cmap[("calib_Cbar7sq", 2, 4)], "Cbar7^2 F2 calib failed"
    assert cmap[("calib_Cbar7sq", 3, 5)] and not cmap[("calib_Cbar7sq", 3, 4)], "Cbar7^2 F3 calib failed"

    # Live sweeps: 5 seeds x 2.0s on Cbar_7^{*2}[K_3] (147v, r=15,14,13) and [K_4] (196v, r=20,19,18)
    live = []
    for lbl, zmat, piv_k, ranks in [("Cbar7sq_K3", cb7_3_z, piv_cb7_3, (15, 14, 13)), ("Cbar7sq_K4", cb7_4_z, piv_cb7_4, (20, 19, 18))]:
        for p in (2, 3):
            for r in ranks:
                rec = run_ff_sweep(lbl, zmat, piv_k, p, r, 5, 2.0, dump_sat=True)
                live.append(rec)
                print(f"  LIVE {lbl:10s} ({rec['N']}v) F_{p} r={r:2d}: sat={str(rec['any_sat']):5s} best_E={rec['best_E']:4d} ver_rk={rec['verified_rank']}")

    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "part_1a_u49_realization": {
            "I_10": i10,
            "matrix_shape": [490, 49],
            "rank_all_fields": 49,
            "H_f_D_upper": 4.9,
            "diag_blocks_I10": 49,
            "adj_blocks_zero": 49 * 8,
        },
        "part_1b_c5_calib": c5_lp,
        "part_1b_base_anatomy": cb7_base,
        "part_1c_dfz_meet_lp": cb7_dfz,
        "proves_minrk_20": cb7_dfz["lb"] > 4.75 + 1e-9,
        "part_1d_ff_noncirc": {
            "calibrations": calibs,
            "live": live,
            "found_r14_or_r19": any(
                r["any_sat"] and ((r["label"] == "Cbar7sq_K3" and r["r"] <= 14) or (r["label"] == "Cbar7sq_K4" and r["r"] <= 19))
                for r in live
            ),
        },
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
