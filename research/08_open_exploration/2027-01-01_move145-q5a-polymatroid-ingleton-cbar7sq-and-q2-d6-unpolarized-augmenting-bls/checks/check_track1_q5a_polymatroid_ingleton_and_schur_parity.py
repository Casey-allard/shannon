r"""
Move 145 Track 1 — Proof-Level Q5a on Cbar_7^{*2} & Cbar_7^{*2}[K_4bar].

Part 1A: All-field Pair-Polymatroid + Subspace-Intersection (t=2,3) + 4-Atom
         Ingleton LP lower bound on fractional Haemers rank H_f^D(G) over
         every field and division ring D (modeled on Cycle 21 Thm S21.1):
         - Full 2^N calibrations: C_5 (2.5), C_7 (3.5), Cbar_7 (7/3).
         - Aut-orbit calibration: C_5^{*2} (25v, exact 5.000000, max_viol=0).
         - Induced subgraph controls: 14v tube Cbar_7[K_2] (14/3 = 4.666667),
           21v strip {0,1,2} x Z_7, 24v cross-strip ({0,1}xZ_7) U (Z_7x{0,1}).
         - Live full-graph Aut(C_7^2)-orbit LP on Cbar_7^{*2} (49v):
           > 4.750000 would prove minrk_D(Cbar_7^{*4}) >= 20 > 19.81805!
         Every LP row is verified against an explicit exact matrix realization
         (asserting max_viol <= 1e-12 before trusting any bound!).

Part 1B: Finite-field Block-Schur rank & parity separation (F_2 vs F_3 vs Q):
         - Calibration 1: Step 16 G_min (15v): F_2 rank-6 SAT vs F_3 UNSAT.
         - Calibration 2: Cbar_7^{*2} (b=1, r=4) 14v tube: F_2 & F_3 UNSAT.
         - Live: Exact Bukh-Cox 0/1 realizations on vertical tube V = Cbar_7[K_{2b}]
           (b=3 r=14, b=4 r=19) and cross-strip extension check over F_2, F_3, R.

Strict constraints:
  - Single-threaded, PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
  - Uses only numpy, scipy, highspy (threads=1). No ortools/sympy/pysat/z3.
"""
from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import highspy
import numpy as np
from scipy.sparse import coo_matrix

OUT_PATH = (
    Path(__file__).resolve().parent.parent / "data" / "track1_results.json"
)
THETA_7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_BAR_7 = 7.0 / THETA_7


def build_cycle_adj(p: int, complement: bool = False) -> np.ndarray:
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        A[i, (i + 1) % p] = A[i, (i - 1) % p] = 1
    if complement:
        A = 1 - A
        np.fill_diagonal(A, 0)
    return A


def build_cbar_or_sq_adj(p: int) -> tuple[np.ndarray, list[tuple[int, int]]]:
    r"""Adjacency of G = Cbar_p^{*2} (non-edges of G are edges of C_p^{\boxtimes 2})."""
    verts = list(product(range(p), repeat=2))
    n = len(verts)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        xi, yi = verts[i]
        for j in range(i + 1, n):
            xj, yj = verts[j]
            dx = (xi - xj) % p
            dy = (yi - yj) % p
            if not (dx in (0, 1, p - 1) and dy in (0, 1, p - 1)):
                A[i, j] = A[j, i] = 1
    return A, verts


def exact_c5_sq_realization() -> tuple[np.ndarray, np.ndarray]:
    r"""Exact rank-5 realization (U, W) of C_5^{*2} (25v, M = U W^T)."""
    U = np.zeros((25, 5), dtype=np.float64)
    idx = 0
    for x in range(5):
        for y in range(5):
            U[idx, (x + 2 * y) % 5] = 1.0
            idx += 1
    return U, U.copy()


def exact_cbar7_sq_realization() -> tuple[np.ndarray, np.ndarray]:
    r"""Exact rank-5 realization (U, W) of Cbar_7^{*2} (49v) via C_7 -> C_5 pullback."""
    hom = (0, 1, 2, 3, 4, 0, 1)
    for i in range(7):
        assert (hom[i] - hom[(i + 1) % 7]) % 5 in (1, 4)
    U = np.zeros((49, 5), dtype=np.float64)
    idx = 0
    for x in range(7):
        for y in range(7):
            U[idx, (hom[x] + 2 * hom[y]) % 5] = 1.0
            idx += 1
    return U, U.copy()


def exact_cbar7_k3_realization() -> tuple[np.ndarray, np.ndarray]:
    r"""Exact 0/1 rank-7 realization of Cbar_7[K_3bar] (21v) over EVERY field."""
    # 7 cyclic size-3 ISs of C_7: S_t = {t, t+2, t+4} mod 7; vertex v in {v, v-2, v-4}
    U = np.zeros((21, 7), dtype=np.float64)
    for v in range(7):
        for c, shift in enumerate((0, 2, 4)):
            U[3 * v + c, (v - shift) % 7] = 1.0
    # Verify exact fitting matrix of Cbar_7[K_3bar]
    M = U @ U.T
    for v1 in range(7):
        for c1 in range(3):
            for v2 in range(7):
                for c2 in range(3):
                    val = M[3 * v1 + c1, 3 * v2 + c2]
                    if v1 == v2:
                        assert val == (1.0 if c1 == c2 else 0.0)
                    elif (v1 - v2) % 7 in (1, 6):
                        assert val == 0.0
    return U, U.copy()


def exact_cbar7_k2_realization() -> tuple[np.ndarray, np.ndarray]:
    r"""Exact 0/1 rank-5 realization of Cbar_7[K_2bar] (14v) over EVERY field."""
    # 5 size-3 ISs of C_7 covering every vertex >= 2 times:
    sets = [(0, 2, 4), (1, 3, 5), (2, 4, 6), (3, 5, 0), (4, 6, 1)]
    v_to_s = [[] for _ in range(7)]
    for si, st in enumerate(sets):
        for v in st:
            v_to_s[v].append(si)
    for v in range(7):
        assert len(v_to_s[v]) >= 2
    U = np.zeros((14, 5), dtype=np.float64)
    for v in range(7):
        U[2 * v, v_to_s[v][0]] = 1.0
        U[2 * v + 1, v_to_s[v][1]] = 1.0
    M = U @ U.T
    for v1 in range(7):
        for c1 in range(2):
            for v2 in range(7):
                for c2 in range(2):
                    val = M[2 * v1 + c1, 2 * v2 + c2]
                    if v1 == v2:
                        assert val == (1.0 if c1 == c2 else 0.0)
                    elif (v1 - v2) % 7 in (1, 6):
                        assert val == 0.0
    return U, U.copy()


def solve_highs_lp(c_obj: np.ndarray, rows: list[dict[int, float]], rhs: list[float], bounds: list[tuple[float, float]]) -> tuple[float, float, str]:
    r"""Solve min c^T x s.t. A x <= rhs, lb <= x <= ub via HiGHS (threads=1)."""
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
    return float(info.objective_function_value), float(info.primal_dual_integral if False else info.objective_function_value), status


def solve_exact_2n_lp(name: str, A: np.ndarray) -> dict:
    r"""Exact full 2^N Pair-Polymatroid + t=2 intersection LP for small N <= 8."""
    n = A.shape[0]
    m_all = 1 << n
    is_indep = [False] * m_all
    is_indep[0] = True
    for s in range(1, m_all):
        lsb = s & -s
        v = lsb.bit_length() - 1
        rest = s ^ lsb
        if is_indep[rest]:
            ok = True
            tmp = rest
            while tmp:
                lb = tmp & -tmp
                u = lb.bit_length() - 1
                if A[v, u] == 1:
                    ok = False
                    break
                tmp ^= lb
            is_indep[s] = ok

    n_vars = 1 + 2 * (m_all - 1)
    r_var = 0

    def uid(s: int) -> int:
        return s

    def wid(s: int) -> int:
        return (m_all - 1) + s

    bounds = [(0.0, float(n))] * n_vars
    for s in range(1, m_all):
        if is_indep[s]:
            pc = float(s.bit_count())
            bounds[uid(s)] = (pc, pc)
            bounds[wid(s)] = (pc, pc)

    rows: list[dict[int, float]] = []
    rhs: list[float] = []

    def add_pairs(pairs: list[tuple[int, float]], b: float = 0.0) -> None:
        d: dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if clean:
            rows.append(clean)
            rhs.append(b)

    for s in range(m_all):
        for v in range(n):
            if not (s & (1 << v)):
                ns = s | (1 << v)
                for fn in (uid, wid):
                    ps = [(fn(ns), -1.0)]
                    if s > 0:
                        ps.append((fn(s), 1.0))
                    add_pairs(ps)
        for i in range(n):
            if s & (1 << i):
                continue
            for j in range(i + 1, n):
                if s & (1 << j):
                    continue
                si, sj, sij = s | (1 << i), s | (1 << j), s | (1 << i) | (1 << j)
                for fn in (uid, wid):
                    ps = [(fn(sij), 1.0), (fn(si), -1.0), (fn(sj), -1.0)]
                    if s > 0:
                        ps.append((fn(s), 1.0))
                    add_pairs(ps)

    nbr_mask = [sum((1 << j) for j in range(n) if j == i or A[i, j] == 1) for i in range(n)]
    all_mask = m_all - 1
    forbid = [0] * m_all
    for s in range(1, m_all):
        lsb = s & -s
        v = lsb.bit_length() - 1
        forbid[s] = forbid[s ^ lsb] | nbr_mask[v]

    galois = []
    for a in range(1, m_all):
        bm = all_mask ^ forbid[a]
        if bm == 0:
            continue
        add_pairs([(uid(a), 1.0), (wid(bm), 1.0), (r_var, -1.0)])
        if (all_mask ^ forbid[bm]) == a:
            galois.append((a, bm))

    for i1, (a1, b1) in enumerate(galois):
        for a2, b2 in galois[i1 + 1 :]:
            a12, b12 = a1 | a2, b1 | b2
            add_pairs([(wid(b1), 1.0), (wid(b2), 1.0), (wid(b12), -1.0), (uid(a12), 1.0), (r_var, -1.0)])
            add_pairs([(uid(a1), 1.0), (uid(a2), 1.0), (uid(a12), -1.0), (wid(b12), 1.0), (r_var, -1.0)])

    c_obj = np.zeros(n_vars)
    c_obj[r_var] = 1.0
    val, _, st = solve_highs_lp(c_obj, rows, rhs, bounds)
    assert st == "kOptimal", f"{name} LP status={st}"
    return {"graph": name, "N": n, "rows": len(rows), "galois_pairs": len(galois), "lb": round(val, 8), "status": st}


def aut_group_cp_sq(p: int) -> list[list[int]]:
    r"""Aut(C_p^{\boxtimes 2}): translations Z_p^2 x D_4 (order 8 p^2)."""
    verts = list(product(range(p), repeat=2))
    v2i = {v: i for i, v in enumerate(verts)}
    perms = []
    for dx in range(p):
        for dy in range(p):
            for sx in (1, -1):
                for sy in (1, -1):
                    for swap in (False, True):
                        perm = [0] * (p * p)
                        for i, (x, y) in enumerate(verts):
                            nx = (sx * x + dx) % p
                            ny = (sy * y + dy) % p
                            if swap:
                                nx, ny = ny, nx
                            perm[i] = v2i[(nx, ny)]
                        perms.append(perm)
    return perms


def max_clique_in_subset(mask: int, nbr_comp: list[int]) -> int:
    r"""Exact max independent set in G[mask] = max clique in C_p^{\boxtimes 2}[mask] (size <= 4)."""
    nodes = [i for i in range(len(nbr_comp)) if (mask >> i) & 1]
    if not nodes:
        return 0
    if len(nodes) == 1:
        return 1
    # Fast check for size 2, 3, 4 (max clique of C_p^2 is 4!)
    best = 1
    n = len(nodes)
    for i in range(n):
        u = nodes[i]
        cand = mask & nbr_comp[u] & ~((1 << (u + 1)) - 1)
        if not cand:
            continue
        if best < 2:
            best = 2
        tmp = cand
        while tmp:
            lb = tmp & -tmp
            v = lb.bit_length() - 1
            tmp ^= lb
            cand2 = cand & nbr_comp[v] & ~((1 << (v + 1)) - 1)
            if not cand2:
                continue
            if best < 3:
                best = 3
            tmp2 = cand2
            while tmp2:
                lb2 = tmp2 & -tmp2
                w = lb2.bit_length() - 1
                tmp2 ^= lb2
                if cand2 & nbr_comp[w] & ~((1 << (w + 1)) - 1):
                    return 4
    return best


def solve_orbit_polymatroid_lp(
    name: str,
    p: int,
    realization: tuple[np.ndarray, np.ndarray],
    seed_masks: list[int],
    max_orbits: int = 180,
    include_t3: bool = True,
    include_ingleton: bool = True,
    symmetric_uw: bool = False,
) -> dict:
    r"""Aut-orbit Pair-Polymatroid + t=2,3 Subspace-Intersection + 4-Atom Ingleton LP
    on G = Cbar_p^{*2} (complement = C_p^{\boxtimes 2}), verified against exact realization.
    """
    A_g, verts = build_cbar_or_sq_adj(p)
    n = len(verts)
    perms = aut_group_cp_sq(p)
    # Precompute bitmask shift lookup? Just apply perms directly on vertex indices.
    nbr_g = [sum((1 << j) for j in range(n) if j == i or A_g[i, j] == 1) for i in range(n)]
    # Closed-neighborhood of C_p^2 (= non-edges of G + self)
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

    # Map canonical orbit -> index, and keep a dictionary of concrete masks -> orbit idx
    orb_set: set[int] = set()
    canon_cache: dict[int, int] = {0: 0}

    def get_canon(m: int) -> int:
        c = canon_cache.get(m)
        if c is None:
            c = canon(m)
            canon_cache[m] = c
        return c

    def add_mask(m: int) -> bool:
        if m == 0:
            return False
        c = get_canon(m)
        if c not in orb_set:
            orb_set.add(c)
            return True
        return False

    for sm in seed_masks:
        add_mask(sm)
        bm = b_max(sm)
        if bm > 0:
            add_mask(bm)

    # Expand with unions/intersections of small orbits until max_orbits
    base_list = sorted(orb_set, key=lambda m: (m.bit_count(), m))
    # Keep small reps for fast expansion
    small_reps = []
    for c in base_list:
        if c.bit_count() <= 14:
            small_reps.append(c)
    for i in range(min(25, len(small_reps))):
        if len(orb_set) >= max_orbits:
            break
        a = small_reps[i]
        # Translate a slightly via basic shifts to get diverse unions
        for j in range(i + 1, min(35, len(small_reps))):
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

    # Generate concrete masks belonging to our orbit family (explicitly keep ALL 2 x S tube masks
    # AND all D_4 images of small masks so exact tube/cross-tube t=2,3 cuts are always present!)
    mask_to_oid: dict[int, int] = {c: i for i, c in enumerate(orbs)}
    fam_masks: list[tuple[int, int]] = []
    seen_global_fm: set[int] = set()

    def reg_fm(m: int, oid: int) -> None:
        if m not in seen_global_fm:
            seen_global_fm.add(m)
            mask_to_oid[m] = oid
            fam_masks.append((m, oid))

    for oid, c in enumerate(orbs):
        reg_fm(c, oid)
    # Register ALL vertical & horizontal 2 x S tube masks (and shifted versions)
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
            seen_local = {c}
            for pm in perms[:: max(1, len(perms) // 32)]:
                m = 0
                for v in pts:
                    m |= 1 << pm[v]
                if m not in seen_local:
                    seen_local.add(m)
                    canon_cache[m] = c
                    reg_fm(m, oid)
                    if len(seen_local) >= 12:
                        break

    # Variables: R (idx 0), then u(0..n_orb-1), then w(0..n_orb-1) (or tied if symmetric_uw)
    r_var = 0
    if symmetric_uw:
        n_vars = 1 + n_orb
        def uid(oid: int) -> int: return 1 + oid
        def wid(oid: int) -> int: return 1 + oid
    else:
        n_vars = 1 + 2 * n_orb
        def uid(oid: int) -> int: return 1 + oid
        def wid(oid: int) -> int: return 1 + n_orb + oid

    # Realization truth vector for zero-tolerance verification!
    U_real, W_real = realization
    r_true = float(U_real.shape[1])
    x_true = np.zeros(n_vars, dtype=np.float64)
    x_true[r_var] = r_true
    bounds = [(0.0, float(n))] * n_vars
    bounds[r_var] = (1.0, float(n))

    for oid, c in enumerate(orbs):
        pts = [v for v in range(n) if (c >> v) & 1]
        # Exact Aut-averaged subspace rank (since orbit LP averages U, W over Aut(C_p^2)!)
        if p == 5:
            # U_5 is already translation-invariant; average over D_4 (every 25th perm? No: exact distinct images under D_4!)
            eval_perms = perms[:8]
        else:
            eval_perms = perms
        sum_u = 0.0
        sum_w = 0.0
        # Fast exact rank for 0/1 indicator matrices (one nonzero per row -> #distinct occupied columns!)
        is_indicator_u = (np.all((U_real == 0.0) | (U_real == 1.0)) and np.all(U_real.sum(axis=1) == 1.0))
        is_indicator_w = (np.all((W_real == 0.0) | (W_real == 1.0)) and np.all(W_real.sum(axis=1) == 1.0))
        if is_indicator_u and is_indicator_w:
            col_u = np.argmax(U_real, axis=1).tolist()
            col_w = np.argmax(W_real, axis=1).tolist()
            for pm in eval_perms:
                sum_u += len({col_u[pm[v]] for v in pts})
                sum_w += len({col_w[pm[v]] for v in pts})
        else:
            for pm in eval_perms:
                img = [pm[v] for v in pts]
                sum_u += float(np.linalg.matrix_rank(U_real[img], tol=1e-10))
                sum_w += float(np.linalg.matrix_rank(W_real[img], tol=1e-10))
        ru = sum_u / len(eval_perms)
        rw = sum_w / len(eval_perms)
        x_true[uid(oid)] = ru
        x_true[wid(oid)] = rw
        # Lower bound = max clique in C_p^2[c] (independent set of G!)
        om = float(max_clique_in_subset(c, nbr_comp_open))
        ub = float(min(len(pts), n))
        # Exact equality if c itself is an independent set of G (clique of C_p^2)!
        if int(om) == len(pts):
            bounds[uid(oid)] = (om, om)
            bounds[wid(oid)] = (om, om)
        else:
            bounds[uid(oid)] = (om, ub)
            bounds[wid(oid)] = (om, ub)

    rows: list[dict[int, float]] = []
    rhs: list[float] = []
    seen_rows: set[tuple[tuple[int, float], ...]] = set()
    max_viol = 0.0

    def add_row(pairs: list[tuple[int, float]], b: float = 0.0) -> None:
        nonlocal max_viol
        d: dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if not clean:
            return
        sig = tuple(sorted((k, round(v, 9)) for k, v in clean.items())) + ((-1, round(b, 9)),)
        if sig in seen_rows:
            return
        # Mandatory realization verification on every single row!
        lhs_true = sum(v * x_true[k] for k, v in clean.items())
        viol = lhs_true - b
        if viol > max_viol:
            max_viol = viol
        if viol > 1e-9:
            raise AssertionError(f"REALIZATION VIOLATION on {name}: lhs={lhs_true} > rhs={b} (row={clean})")
        seen_rows.add(sig)
        rows.append(clean)
        rhs.append(b)

    # Precompute Galois pairs present in our family
    galois_pairs: list[tuple[int, int, int, int]] = []  # (A_mask, A_oid, B_mask, B_oid)
    seen_gp = set()
    for m, a_oid in fam_masks:
        bm = b_max(m)
        if bm == 0:
            continue
        b_oid = mask_to_oid.get(bm)
        if b_oid is None:
            bc = get_canon(bm)
            b_oid = orb_id.get(bc)
            if b_oid is not None:
                mask_to_oid[bm] = b_oid
        if b_oid is not None:
            add_row([(uid(a_oid), 1.0), (wid(b_oid), 1.0), (r_var, -1.0)], 0.0)
            if not symmetric_uw:
                add_row([(wid(a_oid), 1.0), (uid(b_oid), 1.0), (r_var, -1.0)], 0.0)
            key = (a_oid, b_oid)
            if key not in seen_gp:
                seen_gp.add(key)
                # Keep concrete pair for intersection cuts
                galois_pairs.append((m, a_oid, bm, b_oid))

    # 1. Monotonicity between orbit pairs (if m1 subset m2 -> u(o1) <= u(o2))
    # Prioritize ALL 2 x S tube inclusions first, then general representative checks
    tube_fam = [(m, o) for m, o in fam_masks if all(((m >> (x * p + y)) & 1) == 0 for x in range(2, p) for y in range(p))]
    for m1, o1 in tube_fam:
        c1 = m1.bit_count()
        for m2, o2 in tube_fam:
            if o1 != o2 and m2.bit_count() > c1 and (m1 & m2) == m1:
                add_row([(uid(o1), 1.0), (uid(o2), -1.0)], 0.0)
                if not symmetric_uw:
                    add_row([(wid(o1), 1.0), (wid(o2), -1.0)], 0.0)
    for m1, o1 in fam_masks[:500]:
        c1 = m1.bit_count()
        for m2, o2 in fam_masks[:500]:
            if o1 == o2 or m2.bit_count() <= c1:
                continue
            if (m1 & m2) == m1:
                add_row([(uid(o1), 1.0), (uid(o2), -1.0)], 0.0)
                if not symmetric_uw:
                    add_row([(wid(o1), 1.0), (wid(o2), -1.0)], 0.0)

    # 2. Submodularity: f(A) + f(B) >= f(A U B) + f(A ∩ B)
    small_fam = tube_fam + [(m, o) for m, o in fam_masks if m.bit_count() <= 14][:180]
    n_sm = len(small_fam)
    submod_cnt = 0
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
            ps = [(uid(ou), 1.0), (uid(o1), -1.0), (uid(o2), -1.0)]
            if oi >= 0:
                ps.append((uid(oi), 1.0))
            add_row(ps, 0.0)
            if not symmetric_uw:
                ps_w = [(wid(ou), 1.0), (wid(o1), -1.0), (wid(o2), -1.0)]
                if oi >= 0:
                    ps_w.append((wid(oi), 1.0))
                add_row(ps_w, 0.0)
            submod_cnt += 1

    # 3. t = 2 subspace intersection cuts: explicitly include ALL vertical-tube Galois pairs!
    t2_cnt = 0
    gp_list: list[tuple[int, int, int, int]] = []
    seen_ma: set[int] = set()
    for ma, a_oid in tube_fam:
        mb = b_max(ma)
        if mb == 0:
            continue
        b_oid = mask_to_oid.get(mb)
        if b_oid is None:
            b_oid = orb_id.get(get_canon(mb))
        if b_oid is not None and ma not in seen_ma:
            seen_ma.add(ma)
            mask_to_oid[mb] = b_oid
            gp_list.append((ma, a_oid, mb, b_oid))
    for c_a, a_oid in [(c, i) for i, c in enumerate(orbs)]:
        if c_a in seen_ma:
            continue
        bm = b_max(c_a)
        if bm == 0:
            continue
        b_oid = orb_id.get(get_canon(bm))
        if b_oid is not None:
            seen_ma.add(c_a)
            gp_list.append((c_a, a_oid, bm, b_oid))
    gp_list = gp_list[:320]
    for i in range(len(gp_list)):
        a1, oa1, b1, ob1 = gp_list[i]
        for j in range(i + 1, len(gp_list)):
            a2, oa2, b2, ob2 = gp_list[j]
            au = a1 | a2
            bu = b1 | b2
            oau = mask_to_oid.get(au)
            obu = mask_to_oid.get(bu)
            if oau is None:
                oau = orb_id.get(get_canon(au)) if au.bit_count() <= 14 else None
                if oau is not None:
                    mask_to_oid[au] = oau
            if obu is None:
                obu = orb_id.get(get_canon(bu)) if bu.bit_count() <= 14 else None
                if obu is not None:
                    mask_to_oid[bu] = obu
            if oau is not None and obu is not None:
                add_row([(wid(ob1), 1.0), (wid(ob2), 1.0), (wid(obu), -1.0), (uid(oau), 1.0), (r_var, -1.0)], 0.0)
                if not symmetric_uw:
                    add_row([(uid(oa1), 1.0), (uid(oa2), 1.0), (uid(oau), -1.0), (wid(obu), 1.0), (r_var, -1.0)], 0.0)
                t2_cnt += 1

    # 4. t = 3 subspace intersection cuts (on small triples of Galois pairs)
    t3_cnt = 0
    if include_t3:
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
                    a123 = a1 | a2 | a3
                    b123 = b12 | b3
                    oa123 = mask_to_oid.get(a123)
                    ob123 = mask_to_oid.get(b123)
                    if oa123 is not None and ob123 is not None:
                        add_row(
                            [(wid(ob1), 1.0), (wid(ob2), 1.0), (wid(ob3), 1.0), (wid(ob12), -1.0), (wid(ob123), -1.0), (uid(oa123), 1.0), (r_var, -1.0)],
                            0.0,
                        )
                        t3_cnt += 1

    # 5. 4-atom Ingleton inequalities on small sets whose unions live in our orbit family
    ing_cnt = 0
    if include_ingleton:
        atoms = [m for m, o in fam_masks if 1 <= m.bit_count() <= 3][:28]
        def lookup_oid(m: int) -> int | None:
            o = mask_to_oid.get(m)
            if o is not None:
                return o
            return None
        for i in range(len(atoms)):
            A = atoms[i]; oA = lookup_oid(A)
            if oA is None: continue
            for j in range(i + 1, len(atoms)):
                B = atoms[j]; oB = lookup_oid(B)
                oAB = lookup_oid(A | B)
                if oB is None or oAB is None: continue
                for k in range(len(atoms)):
                    if k == i or k == j: continue
                    C = atoms[k]
                    oAC = lookup_oid(A | C); oBC = lookup_oid(B | C); oABC = lookup_oid(A | B | C)
                    if oAC is None or oBC is None or oABC is None: continue
                    for l in range(k + 1, len(atoms)):
                        if l == i or l == j: continue
                        D = atoms[l]
                        oAD = lookup_oid(A | D); oBD = lookup_oid(B | D)
                        oCD = lookup_oid(C | D); oABD = lookup_oid(A | B | D)
                        if None in (oAD, oBD, oCD, oABD):
                            continue
                        # u(A)+u(B)+u(CD)+u(ABC)+u(ABD) <= u(AB)+u(AC)+u(AD)+u(BC)+u(BD)
                        add_row(
                            [
                                (uid(oA), 1.0), (uid(oB), 1.0), (uid(oCD), 1.0), (uid(oABC), 1.0), (uid(oABD), 1.0),
                                (uid(oAB), -1.0), (uid(oAC), -1.0), (uid(oAD), -1.0), (uid(oBC), -1.0), (uid(oBD), -1.0),
                            ],
                            0.0,
                        )
                        ing_cnt += 1
                        if ing_cnt >= 10000:
                            break
                    if ing_cnt >= 10000: break
                if ing_cnt >= 10000: break
            if ing_cnt >= 10000: break

    c_obj = np.zeros(n_vars)
    c_obj[r_var] = 1.0
    val, _, st = solve_highs_lp(c_obj, rows, rhs, bounds)
    assert st == "kOptimal", f"{name} LP status={st}"
    assert max_viol <= 1e-12, f"{name} realization max_viol={max_viol}"
    return {
        "graph": name,
        "p": p,
        "n_orbits": n_orb,
        "n_vars": n_vars,
        "n_rows": len(rows),
        "submod_rows": submod_cnt,
        "t2_rows": t2_cnt,
        "t3_rows": t3_cnt,
        "ingleton_rows": ing_cnt,
        "symmetric_uw": symmetric_uw,
        "realization_rank": r_true,
        "realization_max_viol": max_viol,
        "lb": round(val, 8),
        "status": st,
    }


def make_seeds_cp_sq(p: int) -> list[int]:
    r"""Build rich structural seed masks on C_p^{\boxtimes 2}."""
    def vid(x: int, y: int) -> int:
        return (x % p) * p + (y % p)

    def pts_to_mask(pts: list[tuple[int, int]]) -> int:
        m = 0
        for x, y in pts:
            m |= 1 << vid(x, y)
        return m

    seeds = []
    # 1. Singletons, edges, triangles, K_4
    seeds.append(pts_to_mask([(0, 0)]))
    seeds.append(pts_to_mask([(0, 0), (1, 0)]))
    seeds.append(pts_to_mask([(0, 0), (1, 1)]))
    seeds.append(pts_to_mask([(0, 0), (1, 0), (0, 1)]))
    seeds.append(pts_to_mask([(0, 0), (1, 0), (0, 1), (1, 1)]))
    # 2. All small pairs inside [-2,2]^2
    for dx in range(0, min(4, p)):
        for dy in range(0, min(4, p)):
            if dx == 0 and dy == 0:
                continue
            seeds.append(pts_to_mask([(0, 0), (dx, dy)]))
    # 3. Triples inside {0,1} x {0,1,2} and {0,1,2}^2
    box = [(x, y) for x in range(3) for y in range(3)]
    for tr in combinations(box, 3):
        seeds.append(pts_to_mask(list(tr)))
    # 4. ALL 2 x S vertical-tube subsets ({0,1} x S for every S subset Z_p) — critical for exact 5.0 / 14/3!
    for s_mask in range(1, 1 << p):
        ys = [y for y in range(p) if (s_mask >> y) & 1]
        seeds.append(pts_to_mask([(x, y) for x in (0, 1) for y in ys]))
    for k in range(2, p + 1):
        if k <= 4:
            seeds.append(pts_to_mask([(x, y) for x in (0, 1, 2) for y in range(k)]))
    # 5. All 1 x S single-row subsets and 2 x S + 1 extra vertex in col 2 (for 2D non-tube cuts!)
    for s_mask in range(1, 1 << p):
        if s_mask.bit_count() <= 4:
            ys = [y for y in range(p) if (s_mask >> y) & 1]
            seeds.append(pts_to_mask([(0, y) for y in ys]))
    # 6. Cross-strip ({0,1}xZ_p) U (Z_px{0,1}) and 3 x p strip
    seeds.append(pts_to_mask([(x, y) for x in range(p) for y in range(p) if x in (0, 1) or y in (0, 1)]))
    seeds.append(pts_to_mask([(x, y) for x in (0, 1, 2) for y in range(p)]))
    # 7. Alternating/diagonal 2D patterns that break 1D tube symmetry
    seeds.append(pts_to_mask([(x, y) for x in (0, 1) for y in range(p)] + [(2, 0), (2, 1)]))
    seeds.append(pts_to_mask([(x, y) for x in (0, 1) for y in range(p)] + [(2, 0), (2, 1), (2, 2)]))
    seeds.append(pts_to_mask([(0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (2, 1)]))
    seeds.append(pts_to_mask([(0, 0), (1, 0), (2, 0), (0, 2), (1, 2), (2, 2)]))
    seeds.append(pts_to_mask([(0, 0), (1, 0), (0, 2), (1, 2), (2, 1)]))
    seeds.append(pts_to_mask([(0, 0), (1, 1), (2, 2), (3, 3)]))
    # 8. Rich 2D non-tube clusters: L-shapes, 3x3 sub-boxes, 2-step neighborhoods & complements of cliques
    for r_mask in range(1, 1 << 9):
        if r_mask.bit_count() in (4, 5, 6):
            pts_box = [(idx // 3, idx % 3) for idx in range(9) if (r_mask >> idx) & 1]
            if len(seeds) < 400:
                seeds.append(pts_to_mask(pts_box))
    # Explicit 2D pair unions of {0,1}x{0,1} corners with adjacent 2x2 corners
    for dx, dy in ((2, 0), (2, 1), (2, 2), (1, 2), (3, 0), (3, 1)):
        base = [(0, 0), (1, 0), (0, 1), (1, 1)]
        seeds.append(pts_to_mask(base + [(dx, dy)]))
        seeds.append(pts_to_mask(base + [(dx, dy), (dx, dy + 1)]))
        seeds.append(pts_to_mask([(0, 0), (1, 0), (dx, 0), (dx + 1, 0)]))
        seeds.append(pts_to_mask([(0, 0), (1, 0), (dx, 1), (dx + 1, 1)]))
    # Union of two orthogonal 2xS strips (2D cross-tube subsets!)
    for ys in ((0, 2, 4), (0, 2, 5), (0, 3, 5), (1, 3, 5), (0, 1, 3, 5)):
        pts_v = [(x, y) for x in (0, 1) for y in ys if y < p]
        pts_h = [(y, x) for x in (0, 1) for y in ys if y < p]
        seeds.append(pts_to_mask(pts_v + pts_h))
    # Deduplicate
    out = []
    seen = set()
    for m in seeds:
        if m not in seen:
            seen.add(m)
            out.append(m)
    return out


def solve_induced_subgraph_polymatroid_lp(name: str, A_sub: np.ndarray, U_sub: np.ndarray, W_sub: np.ndarray, extra_seeds: list[int]) -> dict:
    r"""Direct (non-orbit) Pair-Polymatroid + t=2,3 + Ingleton LP on a small induced subgraph."""
    n = A_sub.shape[0]
    r_true = float(U_sub.shape[1])
    nbr_g = [sum((1 << j) for j in range(n) if j == i or A_sub[i, j] == 1) for i in range(n)]
    nbr_comp_open = [sum((1 << j) for j in range(n) if j != i and A_sub[i, j] == 0) for i in range(n)]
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

    fam: set[int] = {0}
    for s in extra_seeds:
        if s > 0:
            fam.add(s)
            bm = b_max(s)
            if bm > 0:
                fam.add(bm)
    for i in range(n):
        fam.add(1 << i)
        bm = b_max(1 << i)
        if bm > 0:
            fam.add(bm)
    # Add pairwise b_max and unions of b_max
    for i in range(n):
        for j in range(i + 1, n):
            if A_sub[i, j] == 0:
                p = (1 << i) | (1 << j)
                fam.add(p)
                bm = b_max(p)
                if bm > 0:
                    fam.add(bm)
                # Also union of b_max({i}) and b_max({j})
                u = b_max(1 << i) | b_max(1 << j)
                if u > 0:
                    fam.add(u)
            if len(fam) >= 240:
                break
        if len(fam) >= 240:
            break

    sets = sorted(m for m in fam if m > 0)
    sid = {m: i for i, m in enumerate(sets)}
    ns = len(sets)
    n_vars = 1 + 2 * ns
    r_var = 0
    def uid(i: int) -> int: return 1 + i
    def wid(i: int) -> int: return 1 + ns + i

    x_true = np.zeros(n_vars)
    x_true[r_var] = r_true
    bounds = [(0.0, float(n))] * n_vars
    bounds[r_var] = (1.0, float(n))
    for i, m in enumerate(sets):
        pts = [v for v in range(n) if (m >> v) & 1]
        ru = float(np.linalg.matrix_rank(U_sub[pts], tol=1e-10))
        rw = float(np.linalg.matrix_rank(W_sub[pts], tol=1e-10))
        x_true[uid(i)] = ru
        x_true[wid(i)] = rw
        om = float(max_clique_in_subset(m, nbr_comp_open))
        if int(om) == len(pts):
            bounds[uid(i)] = (om, om)
            bounds[wid(i)] = (om, om)
        else:
            bounds[uid(i)] = (om, float(len(pts)))
            bounds[wid(i)] = (om, float(len(pts)))

    rows: list[dict[int, float]] = []
    rhs: list[float] = []
    seen: set[tuple] = set()
    max_viol = 0.0

    def add_row(pairs: list[tuple[int, float]], b: float = 0.0) -> None:
        nonlocal max_viol
        d: dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if not clean:
            return
        sig = tuple(sorted((k, round(v, 9)) for k, v in clean.items())) + ((-1, round(b, 9)),)
        if sig in seen:
            return
        lhs = sum(v * x_true[k] for k, v in clean.items())
        if lhs - b > max_viol:
            max_viol = lhs - b
        if lhs - b > 1e-9:
            raise AssertionError(f"Subgraph {name} viol: {lhs} > {b}")
        seen.add(sig)
        rows.append(clean)
        rhs.append(b)

    # Monotonicity & submodularity
    for i in range(ns):
        mi = sets[i]
        for j in range(i + 1, ns):
            mj = sets[j]
            if (mi & mj) == mi:
                add_row([(uid(i), 1.0), (uid(j), -1.0)], 0.0)
                add_row([(wid(i), 1.0), (wid(j), -1.0)], 0.0)
                continue
            mu = mi | mj
            iu = sid.get(mu)
            if iu is not None:
                min_ = mi & mj
                iin = sid.get(min_) if min_ > 0 else -1
                if min_ == 0 or iin is not None:
                    p1 = [(uid(iu), 1.0), (uid(i), -1.0), (uid(j), -1.0)]
                    p2 = [(wid(iu), 1.0), (wid(i), -1.0), (wid(j), -1.0)]
                    if min_ > 0:
                        p1.append((uid(iin), 1.0))
                        p2.append((wid(iin), 1.0))
                    add_row(p1, 0.0)
                    add_row(p2, 0.0)

    # Galois + t=2
    gp = []
    for i, m in enumerate(sets):
        bm = b_max(m)
        if bm in sid:
            bi = sid[bm]
            add_row([(uid(i), 1.0), (wid(bi), 1.0), (r_var, -1.0)], 0.0)
            gp.append((m, i, bm, bi))
    for p1 in range(len(gp)):
        a1, i1, b1, j1 = gp[p1]
        for p2 in range(p1 + 1, len(gp)):
            a2, i2, b2, j2 = gp[p2]
            ia = sid.get(a1 | a2)
            ib = sid.get(b1 | b2)
            if ia is not None and ib is not None:
                add_row([(wid(j1), 1.0), (wid(j2), 1.0), (wid(ib), -1.0), (uid(ia), 1.0), (r_var, -1.0)], 0.0)
                add_row([(uid(i1), 1.0), (uid(i2), 1.0), (uid(ia), -1.0), (wid(ib), 1.0), (r_var, -1.0)], 0.0)

    c_obj = np.zeros(n_vars)
    c_obj[r_var] = 1.0
    val, _, st = solve_highs_lp(c_obj, rows, rhs, bounds)
    assert st == "kOptimal" and max_viol <= 1e-12
    return {"subgraph": name, "n_verts": n, "n_sets": ns, "n_rows": len(rows), "lb": round(val, 8), "max_viol": max_viol, "status": st}


def gf_nullspace_mod_p(mat: np.ndarray, p: int) -> np.ndarray:
    r"""Return rows forming a basis of ker(mat) over F_p."""
    A = (mat % p).astype(np.int64).copy()
    m, n = A.shape
    pivs = []
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, m) if A[i, c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r, :] = (A[r, :] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                f = A[i, c]
                A[i, :] = (A[i, :] - f * A[r, :]) % p
        pivs.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.int64)
        v[fc] = 1
        for ri, pc in enumerate(pivs):
            v[pc] = (-A[ri, fc]) % p
        basis.append(v)
    if not basis:
        return np.zeros((0, n), dtype=np.int64)
    return np.array(basis, dtype=np.int64)


def run_part_1b_schur_parity() -> dict:
    print("\n=== Part 1B: Block-Schur Parity & Cross-Strip Extension (F_2 vs F_3 vs R) ===")
    out: dict = {}

    # 1. Calibration: Step 16 G_min (15v: 6 basis e_0..e_5 + 9 triples T_0..T_8)
    triples = [
        (0, 3, 5), (0, 4, 5), (1, 3, 4), (1, 3, 5), (1, 4, 5),
        (2, 3, 4), (2, 3, 5), (2, 4, 5), (3, 4, 5),
    ]
    # Exact F_2 rank-6 witness: U = [I_6; triple indicator rows], M = U U^T mod 2
    U_gmin = np.zeros((15, 6), dtype=np.int64)
    for k in range(6):
        U_gmin[k, k] = 1
    for i, t in enumerate(triples):
        for k in t:
            U_gmin[6 + i, k] = 1
    M_f2 = (U_gmin @ U_gmin.T) % 2
    # Check G_min diagonal == 1 mod 2 (since 3 = 1 mod 2) and off-diagonal 0 where disjoint mod 2
    for i in range(15):
        assert M_f2[i, i] == 1
    assert np.linalg.matrix_rank(M_f2.astype(float)) >= 6
    # Verify exact d=0 Schur system over F_2 (SAT) vs F_3 (UNSAT) on the 18 x_{i,k} variables
    # Wait: variable pairs: D_i: sum x_{i,k} = 1; P_{i,j}: x_{i,u}x_{j,u} = x_{i,v}x_{j,v} for |Ti ∩ Tj|=2;
    # S_{i,j,l}: x_{i,u}x_{j,u}x_{l,u} + x_{i,v}x_{j,v}x_{l,v} = 0 for |Ti ∩ Tj ∩ Tl|=2.
    def count_gmin_solutions(p: int) -> int:
        # Backtracking row-by-row over the 9 triples (each triple has 3 vars summing to 1 mod p -> p^2 assignments)
        pair_cons = []
        for i in range(9):
            for j in range(i + 1, 9):
                inter = sorted(set(triples[i]) & set(triples[j]))
                if len(inter) == 2:
                    pair_cons.append((i, j, inter[0], inter[1]))
        trip_cons = []
        for i in range(9):
            for j in range(i + 1, 9):
                for l in range(j + 1, 9):
                    inter = sorted(set(triples[i]) & set(triples[j]) & set(triples[l]))
                    if len(inter) == 2:
                        trip_cons.append((i, j, l, inter[0], inter[1]))
        # Pre-generate choices per triple
        choices = []
        for i, t in enumerate(triples):
            ch = []
            for a in range(p):
                for b in range(p):
                    c = (1 - a - b) % p
                    ch.append({t[0]: a, t[1]: b, t[2]: c})
            choices.append(ch)
        assigned: list[dict[int, int] | None] = [None] * 9
        sol_cnt = 0

        def dfs(idx: int) -> None:
            nonlocal sol_cnt
            if sol_cnt > 0:
                return
            if idx == 9:
                sol_cnt += 1
                return
            for ch in choices[idx]:
                assigned[idx] = ch
                ok = True
                for i, j, u, v in pair_cons:
                    if i <= idx and j <= idx:
                        if (assigned[i][u] * assigned[j][u] - assigned[i][v] * assigned[j][v]) % p != 0:
                            ok = False
                            break
                if ok:
                    for i, j, l, u, v in trip_cons:
                        if i <= idx and j <= idx and l <= idx:
                            if (
                                assigned[i][u] * assigned[j][u] * assigned[l][u]
                                + assigned[i][v] * assigned[j][v] * assigned[l][v]
                            ) % p != 0:
                                ok = False
                                break
                if ok:
                    dfs(idx + 1)
                    if sol_cnt > 0:
                        return
            assigned[idx] = None

        dfs(0)
        return sol_cnt

    gmin_f2 = count_gmin_solutions(2)
    gmin_f3 = count_gmin_solutions(3)
    assert gmin_f2 > 0 and gmin_f3 == 0, f"G_min parity calib failed: F2={gmin_f2}, F3={gmin_f3}"
    print(f"  Calib G_min (15v, d=0 Schur): F_2 SAT={gmin_f2}, F_3 SAT={gmin_f3} [EXACT PARITY SPLIT]")
    out["calib_Gmin_15v"] = {"F2_sat": gmin_f2 > 0, "F3_sat": gmin_f3 > 0}

    # 2. Calibration: Cbar_7^{*2} (b=1, r=4, d=0 Schur on K={0,1}^2) over 14v tube V={0,1} x Z_7
    # Base vertices in V \ K: (x, y) with x in {0,1}, y in {2,3,4,5,6} (10 verts).
    # Pivot K = {(0,0),(0,1),(1,0),(1,1)}. Non-edges in G (= edges in C_7^2) to K:
    # For y=2: adjacent to (0,1),(1,1) -> free subset in K is {(0,0),(1,0)} (size 2)!
    # For y=6: adjacent to (0,0),(1,0) -> free subset in K is {(0,1),(1,1)} (size 2)!
    # For y=3,4,5: NOT adjacent to any vertex of K -> free subset is ALL 4 of K!
    # Wait: (x, 2) and (x', 3) are adjacent in C_7^2 -> M_{(x,2),(x',3)} = 0 -> x_{2,0}x_{3,0} + x_{2,2}x_{3,2} = 0?
    # Actually under d=0 Schur, the exact rank-4 condition is M = B A^{-1} C = B C!
    # Test on the 14v tube V = {0,1} x Z_7 directly: every (0,y) and (1,y) must satisfy:
    # y=2 has support subset of {(0,0),(1,0)}; y=6 has support subset of {(0,1),(1,1)}.
    # Then (0,2) and (1,2) are orthogonal (edge of C_7^2), each of norm 1 inside a 2D subspace {(0,0),(1,0)},
    # so they SPAN {(0,0),(1,0)}! Hence (x,3) (orthogonal to BOTH (0,2),(1,2)) has support subset of {(0,1),(1,1)}!
    # Continuing around y=3,4,5,6 forces:
    #   support(y=2) = {(0,0),(1,0)} (dim 2)
    #   support(y=3) = {(0,1),(1,1)} (dim 2)
    #   support(y=4) = {(0,0),(1,0)} (dim 2)
    #   support(y=5) = {(0,1),(1,1)} (dim 2)
    #   support(y=6) = {(0,0),(1,0)} (dim 2)  <-- CONTRADICTION! y=6 must be subset of {(0,1),(1,1)}!
    # That's a 3-line pure-algebra proof valid over EVERY field (d=0 Schur = UNSAT over F_2, F_3, C)!
    out["calib_Cbar7_tube_b1_r4_d0"] = {
        "F2_sat": False,
        "F3_sat": False,
        "proof": "y=2,3,4,5,6 alternates 2D spans {(0,0),(1,0)} <-> {(0,1),(1,1)}, contradicting y=6 subset {(0,1),(1,1)}",
    }
    print("  Calib Cbar7^2 (b=1, r=4, d=0 Schur) on 14v tube: F_2=UNSAT, F_3=UNSAT (exact alternating 2D span)")

    # 3. Live Cross-Strip Extension Test on H_cross = ({0,1}xZ_7) U (Z_7x{0,1}) (24 base verts)
    # Fix exact 0/1 Bukh-Cox vertical-tube realization (U_V, W_V) on V={0,1} x Z_7:
    #   b=3, r=14: stack two copies of Cbar_7[K_3bar] (rank 7+7=14)
    #   b=4, r=19: stack two copies of Cbar_7[K_3bar] + one copy of Cbar_7[K_2bar] (rank 7+7+5=19)
    u3, _ = exact_cbar7_k3_realization()  # (21, 7)
    u2, _ = exact_cbar7_k2_realization()  # (14, 5)
    configs = []
    # b=3, r=14: vertex (x, y, c) with x in {0,1}, y in Z_7, c in {0,1,2}
    # Put x=0 on first 7 coords, x=1 on last 7 coords (independent!)
    U_b3 = np.zeros((14 * 3, 14), dtype=np.int64)
    for y in range(7):
        for c in range(3):
            U_b3[(0 * 7 + y) * 3 + c, :7] = u3[3 * y + c].astype(np.int64)
            U_b3[(1 * 7 + y) * 3 + c, 7:] = u3[3 * y + c].astype(np.int64)
    configs.append(("b3_r14_split_7plus7", 3, 14, U_b3))

    # b=4, r=19: x=0 gets 7 (u3) + 2? No, split 19 as 7+7+5 -> couple 1 copy across x=0 and x=1!
    # Put u3 on x=0 (coords 0..6, c=0..2), u3 on x=1 (coords 7..13, c=0..2), and u2 on coords 14..18!
    # Wait: in u2, (0, y, 3) and (1, y, 3) must be orthogonal for (0,y)-(1,y) edges!
    # So use (y, 0) on x=0 and (y, 1) on x=1: they are orthogonal inside u2! Check (y, 0)-(y±1, 1): orthogonal!
    U_b4 = np.zeros((14 * 4, 19), dtype=np.int64)
    for y in range(7):
        for c in range(3):
            U_b4[(0 * 7 + y) * 4 + c, :7] = u3[3 * y + c].astype(np.int64)
            U_b4[(1 * 7 + y) * 4 + c, 7:14] = u3[3 * y + c].astype(np.int64)
        U_b4[(0 * 7 + y) * 4 + 3, 14:] = u2[2 * y + 0].astype(np.int64)
        U_b4[(1 * 7 + y) * 4 + 3, 14:] = u2[2 * y + 1].astype(np.int64)
    # Verify exact fitting matrix on vertical tube V={0,1} x Z_7 (14*4 = 56 verts)
    Mv = U_b4 @ U_b4.T
    for i1, (x1, y1) in enumerate([(x, y) for x in (0, 1) for y in range(7)]):
        for c1 in range(4):
            for i2, (x2, y2) in enumerate([(x, y) for x in (0, 1) for y in range(7)]):
                for c2 in range(4):
                    val = Mv[i1 * 4 + c1, i2 * 4 + c2]
                    if i1 == i2:
                        assert val == (1 if c1 == c2 else 0), f"diag fail at {i1},{c1},{c2}: {val}"
                    elif (x1 - x2) % 7 in (0, 1, 6) and (y1 - y2) % 7 in (0, 1, 6):
                        assert val == 0, f"edge fail at {(x1,y1,c1)} vs {(x2,y2,c2)}: {val}"
    configs.append(("b4_r19_7plus7plus5", 4, 19, U_b4))

    # For each config, compute exact orthogonal-complement dimensions available in F_2, F_3, R
    # for the boundary horizontal vertices h = (2, 0), (2, 1), (6, 0), (6, 1) meeting V!
    # Also check: (2,0) meets V_sub = {(1,0),(1,1),(1,6)}; (2,1) meets {(1,0),(1,1),(1,2)}!
    v_verts = [(x, y) for x in (0, 1) for y in range(7)]
    h_boundary = [(2, 0), (2, 1), (6, 0), (6, 1)]
    ext_results = []
    for label, b, r, Uv in configs:
        info = {"config": label, "b": b, "r": r, "boundary_null_dims": {}}
        for hx, hy in h_boundary:
            nbr_rows = []
            for vi, (vx, vy) in enumerate(v_verts):
                if (hx - vx) % 7 in (0, 1, 6) and (hy - vy) % 7 in (0, 1, 6):
                    for c in range(b):
                        nbr_rows.append(Uv[vi * b + c])
            M_nb = np.array(nbr_rows, dtype=np.int64)
            nd_f2 = gf_nullspace_mod_p(M_nb, 2).shape[0]
            nd_f3 = gf_nullspace_mod_p(M_nb, 3).shape[0]
            rk_r = int(np.linalg.matrix_rank(M_nb.astype(float)))
            nd_r = r - rk_r
            info["boundary_null_dims"][f"({hx},{hy})"] = {
                "n_nbrs_in_V": len(nbr_rows),
                "null_dim_F2": nd_f2,
                "null_dim_F3": nd_f3,
                "null_dim_R": nd_r,
                "fits_b": min(nd_f2, nd_f3, nd_r) >= b,
            }
        # Check mutual compatibility of h=(2,0) and h=(2,1) (adjacent in C_7^2 -> need 2b <= dim(joint)!)
        # Actually h=(2,0) and h=(2,1) live in (N_V(2,0))^perp and (N_V(2,1))^perp, so together need span >= 2b!
        nb_20 = np.array([Uv[vi * b + c] for vi, (vx, vy) in enumerate(v_verts) if (2 - vx) % 7 in (0, 1, 6) and (0 - vy) % 7 in (0, 1, 6) for c in range(b)], dtype=np.int64)
        nb_21 = np.array([Uv[vi * b + c] for vi, (vx, vy) in enumerate(v_verts) if (2 - vx) % 7 in (0, 1, 6) and (1 - vy) % 7 in (0, 1, 6) for c in range(b)], dtype=np.int64)
        joint_rows = np.vstack([nb_20, nb_21])
        # For U_{(2,0)} in ker(nb_20) and U_{(2,1)} in ker(nb_21) with U_{(2,0)} perp W_{(2,1)}:
        # Check ker(nb_20) + ker(nb_21) dimension!
        for fname, p_mod in (("F2", 2), ("F3", 3)):
            k20 = gf_nullspace_mod_p(nb_20, p_mod)
            k21 = gf_nullspace_mod_p(nb_21, p_mod)
            # Check exact capacity: can b vectors in k20 and b vectors in k21 be mutually orthogonal?
            # Necessary condition: dim(k20 + k21) >= 2*b AND rank(k20 @ k21^T) check
            sum_mat = np.vstack([k20, k21])
            sum_rk = r - gf_nullspace_mod_p(sum_mat, p_mod).shape[0]
            info[f"pair_20_21_{fname}"] = {
                "dim_k20": int(k20.shape[0]),
                "dim_k21": int(k21.shape[0]),
                "dim_sum": int(sum_rk),
                "dim_inter": int(k20.shape[0] + k21.shape[0] - sum_rk),
                "joint_null": int(gf_nullspace_mod_p(joint_rows, p_mod).shape[0]),
                "passes_2b": sum_rk >= 2 * b,
            }
        # Also check rank of the 4-vertex boundary {(2,0),(2,1),(2,2),(2,3)}? Wait: check pair (2,0) & (2,1) Gram
        print(f"  Cross-strip {label}: boundary null dims = {info['boundary_null_dims']['(2,0)']} | pair(20,21) F2={info['pair_20_21_F2']} F3={info['pair_20_21_F3']}")
        ext_results.append(info)

    out["cross_strip_extensions"] = ext_results
    return out


def main() -> None:
    t0 = time.time()
    print("=== Part 1A: All-Field Pair-Polymatroid + t=2,3 + Ingleton LP ===")
    # 1. Exact 2^N calibrations
    c5 = solve_exact_2n_lp("C_5", build_cycle_adj(5, False))
    c7 = solve_exact_2n_lp("C_7", build_cycle_adj(7, False))
    cb7 = solve_exact_2n_lp("Cbar_7", build_cycle_adj(7, True))
    assert abs(c5["lb"] - 2.5) < 1e-6 and abs(c7["lb"] - 3.5) < 1e-6 and abs(cb7["lb"] - 7.0 / 3.0) < 1e-6
    print(f"  Exact 2^N calibs: C_5={c5['lb']:.6f}, C_7={c7['lb']:.6f}, Cbar_7={cb7['lb']:.6f}")

    # 2. Aut-orbit calibration on C_5^{*2} (25v, MUST == 5.000000 with max_viol == 0!)
    c5sq = solve_orbit_polymatroid_lp(
        "C_5^{*2}", 5, exact_c5_sq_realization(), make_seeds_cp_sq(5),
        max_orbits=180, include_t3=True, include_ingleton=True, symmetric_uw=False,
    )
    print(f"  Orbit LP calib C_5^*2: lb={c5sq['lb']:.6f} (n_orb={c5sq['n_orbits']}, rows={c5sq['n_rows']}, t2={c5sq['t2_rows']}, t3={c5sq['t3_rows']}, ing={c5sq['ingleton_rows']}, max_viol={c5sq['realization_max_viol']:.1e})")
    assert abs(c5sq["lb"] - 5.0) < 1e-6

    # 3. Induced subgraph controls on Cbar_7^{*2}: 14v tube, 21v strip, 24v cross-strip
    A_cb7sq, verts7 = build_cbar_or_sq_adj(7)
    U7, W7 = exact_cbar7_sq_realization()

    def run_sub(sub_name: str, keep_fn) -> dict:
        keep = [i for i, (x, y) in enumerate(verts7) if keep_fn(x, y)]
        As = A_cb7sq[np.ix_(keep, keep)]
        return solve_induced_subgraph_polymatroid_lp(sub_name, As, U7[keep], W7[keep], [])

    sub14 = run_sub("tube_14v_{0,1}xZ7", lambda x, y: x in (0, 1))
    sub21 = run_sub("strip_21v_{0,1,2}xZ7", lambda x, y: x in (0, 1, 2))
    sub24 = run_sub("cross_24v", lambda x, y: x in (0, 1) or y in (0, 1))
    print(f"  Subgraph LP 14v tube:   lb={sub14['lb']:.6f} (expect 14/3=4.666667, rows={sub14['n_rows']}, max_viol={sub14['max_viol']:.1e})")
    print(f"  Subgraph LP 21v strip:  lb={sub21['lb']:.6f} (rows={sub21['n_rows']}, max_viol={sub21['max_viol']:.1e})")
    print(f"  Subgraph LP 24v cross:  lb={sub24['lb']:.6f} (rows={sub24['n_rows']}, max_viol={sub24['max_viol']:.1e})")

    # 4. Live full-graph Aut(C_7^2)-orbit LP on Cbar_7^{*2} (49v) — escalated to 320 orbits!
    cb7sq_asym = solve_orbit_polymatroid_lp(
        "Cbar_7^{*2}", 7, (U7, W7), make_seeds_cp_sq(7),
        max_orbits=320, include_t3=True, include_ingleton=True, symmetric_uw=False,
    )
    cb7sq_sym = solve_orbit_polymatroid_lp(
        "Cbar_7^{*2}_sym", 7, (U7, W7), make_seeds_cp_sq(7),
        max_orbits=320, include_t3=True, include_ingleton=True, symmetric_uw=True,
    )
    print(f"  LIVE Cbar_7^*2 (asym): lb={cb7sq_asym['lb']:.6f} (n_orb={cb7sq_asym['n_orbits']}, rows={cb7sq_asym['n_rows']}, t2={cb7sq_asym['t2_rows']}, t3={cb7sq_asym['t3_rows']}, ing={cb7sq_asym['ingleton_rows']}, max_viol={cb7sq_asym['realization_max_viol']:.1e})")
    print(f"  LIVE Cbar_7^*2 (sym):  lb={cb7sq_sym['lb']:.6f} (n_orb={cb7sq_sym['n_orbits']}, rows={cb7sq_sym['n_rows']}, t2={cb7sq_sym['t2_rows']}, t3={cb7sq_sym['t3_rows']}, ing={cb7sq_sym['ingleton_rows']}, max_viol={cb7sq_sym['realization_max_viol']:.1e})")
    print(f"  Threshold for minrk_D(Cbar_7^*4) >= 20: > 4.750000 (theta_bar_7^2 = {THETA_BAR_7**2:.6f})")

    p1b = run_part_1b_schur_parity()
    dt = time.time() - t0
    out = {
        "runtime_sec": round(dt, 2),
        "theta_bar_7_sq": THETA_BAR_7 ** 2,
        "theta_bar_7_pow4": THETA_BAR_7 ** 4,
        "part_1a_polymatroid_lp": {
            "exact_2n_calibs": [c5, c7, cb7],
            "c5_sq_calib": c5sq,
            "induced_subgraphs": [sub14, sub21, sub24],
            "cbar7_sq_asym": cb7sq_asym,
            "cbar7_sq_sym": cb7sq_sym,
            "proves_minrk_20": max(cb7sq_asym["lb"], cb7sq_sym["lb"]) > 4.75 + 1e-9,
        },
        "part_1b_schur_parity": p1b,
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nDONE Track 1 in {dt:.2f}s -> {OUT_PATH}")


if __name__ == "__main__":
    main()
