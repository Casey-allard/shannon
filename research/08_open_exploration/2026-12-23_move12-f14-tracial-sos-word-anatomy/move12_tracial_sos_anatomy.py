#!/usr/bin/env python3
"""Move 12 (F14-C1 / F14-C2): Symmetry-Reduced Tracial SOS Word-Class Anatomy
(T_1^tr -> T_2^tr -> T_{2+pal}^tr -> T_{2+3word}^tr) & Dual Commutator Decomposition.

Graphs tested:
  - C_5 (5v, alpha=2, vt=sqrt(5))
  - C_7 (7v, alpha=3, vt=3.317667)
  - Cbar_7 (7v, alpha=2, vt=2.109916)
  - C_5^2 (25v, Gate G1 control: alpha=5, vt=5.0)
  - Cbar_7^2 (49v, alpha=4, vt=4.451747)
  - C_7^2 (49v, alpha=10, vt=11.006916)
  - Q_H = C_7^3 / <(1,2,3)> (49v, alpha=4, vt=5.216755)
  - G_24 (24v orthogonality rays in R^4, non-classical control: alpha=5 < alpha_fd=alpha_tr=6)

Hygiene: single-threaded, CUDA_VISIBLE_DEVICES="", python -B -W error, zero dense > 343x343.
"""

from __future__ import annotations

import json
import math
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

OUT_PATH = Path(__file__).resolve().parent / "move12_tracial_sos_anatomy_out.json"


# ---------------------------------------------------------------------------
# Graph builders (abelian Cayley graphs + G_24)
# ---------------------------------------------------------------------------

def make_abelian_graph(name: str, mods: tuple[int, ...], edge_fn, stab_fn):
    pts = [tuple(x) for x in np.ndindex(*mods)]
    idx = {p: i for i, p in enumerate(pts)}
    N = len(pts)
    A = np.zeros((N, N), dtype=bool)
    for i, p in enumerate(pts):
        for j, q in enumerate(pts):
            if i != j:
                d = tuple((q[k] - p[k]) % mods[k] for k in range(len(mods)))
                if edge_fn(d):
                    A[i, j] = True

    # Precompute translation table T[a, v] = a + v
    T = np.empty((N, N), dtype=np.int32)
    for a in range(N):
        pa = pts[a]
        for v in range(N):
            pv = pts[v]
            T[a, v] = idx[tuple((pa[k] + pv[k]) % mods[k] for k in range(len(mods)))]

    # Precompute inverse translation table: shift[v] = -v
    neg = np.array([idx[tuple((-p[k]) % mods[k] for k in range(len(mods)))] for p in pts], dtype=np.int32)

    # Precompute point-stabilizer permutations on vertices (must fix 0 and preserve A)
    stab_perms: list[tuple[int, ...]] = []
    seen_p = set()
    for perm in stab_fn(pts, idx, mods, A):
        pt = tuple(perm)
        if pt not in seen_p:
            seen_p.add(pt)
            assert pt[0] == 0
            # Verify automorphism
            for i in range(N):
                for j in range(N):
                    assert A[i, j] == A[pt[i], pt[j]], f"{name}: bad stabilizer perm"
            stab_perms.append(pt)

    # Precompute dual character orbits chi_k(a) = exp(2*pi*i * sum(k_j*a_j/m_j))
    # Dual group action of stab g on freq k: (g^T k) where <g^T k, a> = <k, g a>
    chi_table = np.empty((N, N), dtype=np.complex128)
    for k_i, pk in enumerate(pts):
        for a_i, pa in enumerate(pts):
            ang = 2.0 * math.pi * sum((pk[d] * pa[d]) / mods[d] for d in range(len(mods)))
            chi_table[k_i, a_i] = complex(math.cos(ang), math.sin(ang))

    # Build character orbits using exact permutation of character table
    # (g acts on characters by (g . chi)(a) = chi(g^{-1} a))
    # First invert each stab perm
    inv_perms = []
    for pt in stab_perms:
        inv = [0] * N
        for i, j in enumerate(pt):
            inv[j] = i
        inv_perms.append(tuple(inv))

    chi_seen = set()
    chi_orbs = []
    for c in range(N):
        if c in chi_seen:
            continue
        orb = set()
        for inv_p in inv_perms:
            vals = chi_table[c, list(inv_p)]
            # Match to a character index
            dots = np.abs(chi_table @ vals.conj())
            j = int(np.argmax(dots))
            assert dots[j] > N - 1e-9, f"{name}: char action mismatch"
            orb.add(j)
        # Also include complex conjugate character (since real tracial state satisfies M^{(-chi)} = conj(M^{(chi)}))
        conj_orb = set()
        for j in orb:
            vals_c = chi_table[j].conj()
            dots = np.abs(chi_table @ vals_c.conj())
            jc = int(np.argmax(dots))
            assert dots[jc] > N - 1e-9
            conj_orb.add(jc)
        full_orb = sorted(orb | conj_orb)
        for j in full_orb:
            chi_seen.add(j)
        chi_orbs.append((c, len(full_orb), full_orb))

    return {
        "name": name,
        "mods": mods,
        "N": N,
        "pts": pts,
        "idx": idx,
        "A": A,
        "T": T,
        "neg": neg,
        "stab_perms": stab_perms,
        "chi_table": chi_table,
        "chi_orbs": chi_orbs,
    }


def stab_cyclic(pts, idx, mods, A):
    m = mods[0]
    for sgn in (1, -1):
        yield [idx[((sgn * p[0]) % m,)] for p in pts]


def stab_d4(pts, idx, mods, A):
    mx, my = mods
    for sx in (1, -1):
        for sy in (1, -1):
            yield [idx[((sx * p[0]) % mx, (sy * p[1]) % my)] for p in pts]
            yield [idx[((sx * p[1]) % mx, (sy * p[0]) % my)] for p in pts]


def stab_qh(pts, idx, mods, A):
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7 == 0:
                        continue
                    perm = [idx[((a * p[0] + b * p[1]) % 7, (c * p[0] + d * p[1]) % 7)] for p in pts]
                    ok = True
                    for i in range(1, 49):
                        if A[0, i] != A[0, perm[i]]:
                            ok = False
                            break
                    if ok:
                        yield perm


def qh_edge(d: tuple[int, int]) -> bool:
    x, y = d
    for t in range(7):
        if ((x + t) % 7 in (0, 1, 6)) and ((y + 2 * t) % 7 in (0, 1, 6)) and ((3 * t) % 7 in (0, 1, 6)):
            return True
    return False


def build_g24():
    """24 unit rays in R^4 from the 24-cell / Peres-Mermin orthogonality graph."""
    vecs = []
    # 4 coordinate axes
    for i in range(4):
        v = np.zeros(4)
        v[i] = 1.0
        vecs.append(v)
    # 12 face diagonals (first nonzero coord positive)
    for i in range(4):
        for j in range(i + 1, 4):
            for s in (1.0, -1.0):
                v = np.zeros(4)
                v[i] = 1.0
                v[j] = s
                v /= np.linalg.norm(v)
                vecs.append(v)
    # 8 main diagonals (first coord +1)
    for s1 in (1.0, -1.0):
        for s2 in (1.0, -1.0):
            for s3 in (1.0, -1.0):
                v = np.array([1.0, s1, s2, s3], dtype=float) / 2.0
                vecs.append(v)
    V = np.array(vecs)
    assert V.shape == (24, 4)
    G_gram = V @ V.T
    A = (np.abs(G_gram) < 1e-12)
    np.fill_diagonal(A, False)
    return V, A


def exact_alpha_milp(A: np.ndarray) -> int:
    N = A.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(N):
        for j in range(i + 1, N):
            if A[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                r += 1
    M = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, N))
    res = milp(
        c=-np.ones(N),
        integrality=np.ones(N),
        bounds=Bounds(np.zeros(N), np.ones(N)),
        constraints=LinearConstraint(M, -np.inf, np.ones(r)),
    )
    assert res.success, f"MILP failed: {res.message}"
    return int(round(-res.fun))


# ---------------------------------------------------------------------------
# Exact canonical cyclic tracial & commutative reduction
# ---------------------------------------------------------------------------

def reduce_cyclic_word(w: tuple[int, ...], A: np.ndarray) -> tuple[int, ...] | None:
    """Contract adjacent equal letters (including cyclic wrap-around) and zero out edge-adjacent pairs."""
    if not w:
        return ()
    lst = []
    for x in w:
        if not lst or lst[-1] != x:
            lst.append(x)
    while len(lst) > 1 and lst[-1] == lst[0]:
        lst.pop()
    L = len(lst)
    if L >= 2:
        for i in range(L):
            if A[lst[i], lst[(i + 1) % L]]:
                return None
    return tuple(lst)


def make_canon_tracial(G: dict):
    A = G["A"]
    T = G["T"]
    neg = G["neg"]
    stab_perms = G["stab_perms"]
    cache: dict[tuple[int, ...], tuple[int, ...] | None] = {}

    def canon(w: tuple[int, ...]) -> tuple[int, ...] | None:
        if w in cache:
            return cache[w]
        rw = reduce_cyclic_word(w, A)
        if rw is None:
            cache[w] = None
            return None
        if len(rw) == 0:
            cache[w] = ()
            return ()
        if len(rw) == 1:
            cache[w] = (0,)
            return (0,)
        L = len(rw)
        best = None
        for seq in (rw, rw[::-1]):
            for start in range(L):
                sh = int(neg[seq[start]])
                rot = tuple(int(T[sh, seq[(start + k) % L]]) for k in range(L))
                for p in stab_perms:
                    cand = tuple(p[x] for x in rot)
                    if best is None or cand < best:
                        best = cand
        cache[w] = best
        return best

    return canon


def make_canon_comm(G: dict):
    A = G["A"]
    T = G["T"]
    neg = G["neg"]
    stab_perms = G["stab_perms"]
    cache: dict[frozenset[int], tuple[int, ...] | None] = {}

    def canon(w: tuple[int, ...]) -> tuple[int, ...] | None:
        fs = frozenset(w)
        if fs in cache:
            return cache[fs]
        if not fs:
            cache[fs] = ()
            return ()
        elems = sorted(fs)
        L = len(elems)
        for i in range(L):
            for j in range(i + 1, L):
                if A[elems[i], elems[j]]:
                    cache[fs] = None
                    return None
        if L == 1:
            cache[fs] = (0,)
            return (0,)
        best = None
        for anchor in elems:
            sh = int(neg[anchor])
            rot = [int(T[sh, x]) for x in elems]
            for p in stab_perms:
                cand = tuple(sorted(p[x] for x in rot))
                if best is None or cand < best:
                    best = cand
        cache[fs] = best
        return best

    return canon


def classify_word_key(k: tuple[int, ...], A: np.ndarray) -> str:
    L = len(k)
    if L == 0:
        return "const_1"
    if L == 1:
        return "deg1_X0"
    if L == 2:
        return "deg2_pair"
    if L == 3:
        # Check if 3-IS or loop (in cyclic word, all pairs are non-edges anyway!)
        return "deg3_3IS"
    if L == 4:
        # Check if palindrome of 2 vertices: (0, a, 0, a)
        if len(set(k)) == 2:
            return "deg2_comm_pair"
        return "deg4_mixed"
    return f"deg{L}_higher"


def classify_basis_word(w: tuple[int, ...], A: np.ndarray) -> str:
    L = len(w)
    if L == 1:
        return "deg1_X0"
    if L == 2:
        return "deg2_X0Xa"
    if L == 3:
        if w[0] == w[2]:
            return "pal_X0XaX0"
        if A[w[0], w[2]]:
            return "loop_X0XaXb"
        return "3IS_X0XaXb"
    return f"len{L}"


# ---------------------------------------------------------------------------
# Symmetry-reduced abelian Fourier block SDP builder + dual SOS extractor
# ---------------------------------------------------------------------------

def non_edge_orbits(G: dict) -> list[list[int]]:
    A = G["A"]
    N = G["N"]
    stab = G["stab_perms"]
    non0 = [i for i in range(1, N) if not A[0, i]]
    seen = set()
    orbs = []
    for i in non0:
        if i in seen:
            continue
        orb = sorted({p[i] for p in stab})
        for j in orb:
            seen.add(j)
        orbs.append(orb)
    return orbs


def length3_word_orbits(G: dict) -> tuple[list[list[tuple[int, int, int]]], list[list[tuple[int, int, int]]]]:
    """Partition 3-IS and loop words (0, a, b) into exact Stab_0(G) orbits, sorted by size."""
    A = G["A"]
    N = G["N"]
    stab = G["stab_perms"]
    non0 = [i for i in range(1, N) if not A[0, i]]

    def orbits_of(words: list[tuple[int, int, int]]) -> list[list[tuple[int, int, int]]]:
        seen = set()
        orbs = []
        for w in words:
            if w in seen:
                continue
            orb = sorted({(0, p[w[1]], p[w[2]]) for p in stab})
            for u in orb:
                seen.add(u)
            orbs.append(orb)
        orbs.sort(key=lambda o: (len(o), o[0]))
        return orbs

    w_3is = []
    w_loop = []
    for a in non0:
        for b in range(1, N):
            if b == a or A[a, b]:
                continue
            if not A[0, b]:
                w_3is.append((0, a, b))
            else:
                w_loop.append((0, a, b))
    return orbits_of(w_3is), orbits_of(w_loop)


def build_basis(G: dict, mode: str) -> list[tuple[int, ...]]:
    """Construct word basis starting at 0 for T_1, T_2, T_{2+pal}, or single Stab_0-orbit degree-3."""
    A = G["A"]
    N = G["N"]
    non0 = [i for i in range(1, N) if not A[0, i]]
    orbs = non_edge_orbits(G)

    W: list[tuple[int, ...]] = [(0,)]
    if mode == "T1":
        return W
    if mode in ("T2", "Las2"):
        for a in non0:
            W.append((0, a))
        return W
    if mode == "T2_pal":
        for a in non0:
            W.append((0, a))
        for a in non0:
            W.append((0, a, 0))
        return W
    if mode == "T3_full":
        for a in non0:
            W.append((0, a))
        for a in non0:
            for b in range(N):
                if b != a and not A[a, b]:
                    W.append((0, a, b))
        return W
    if mode == "T4_full":
        for a in non0:
            W.append((0, a))
        for a in non0:
            for b in range(N):
                if b != a and not A[a, b]:
                    W.append((0, a, b))
                    for c in range(N):
                        if c != b and not A[b, c]:
                            W.append((0, a, b, c))
        return W

    # Single-orbit additions on top of T2
    for a in non0:
        W.append((0, a))
    if mode.startswith("T2_pal_O"):
        o_tok = mode.split("_")[-1]
        for ch in o_tok[1:]:
            for a in orbs[int(ch)]:
                W.append((0, a, 0))
        return W
    if mode in ("T2_3IS_orb0", "T2_3IS_top2", "T2_loop_orb0", "T2_loop_top2"):
        o_3is, o_loop = length3_word_orbits(G)
        src = o_3is if "3IS" in mode else o_loop
        n_orbs = 1 if mode.endswith("orb0") else 2
        for o in src[:n_orbs]:
            for w in o:
                W.append(w)
        return W
    raise ValueError(f"Unknown mode: {mode}")


def solve_abelian_tracial_sdp(
    G: dict,
    basis_words: list[tuple[int, ...]],
    mode: str,
    commutative: bool = False,
    run_scs: bool = False,
    export_dual: bool = False,
    scs_max_iters: int = 15000,
) -> dict:
    t0 = time.perf_counter()
    N = G["N"]
    T = G["T"]
    chi_table = G["chi_table"]
    chi_orbs = G["chi_orbs"]
    m = len(basis_words)
    canon = make_canon_comm(G) if commutative else make_canon_tracial(G)

    # First pass: collect all canonical moment keys appearing in M^{(chi)}
    # For each (s, t, a) compute key = canon(w_s^* . T_a(w_t))
    # Optimization: store sparse list of (s, t, a) per key!
    key_to_idx: dict[tuple[int, ...], int] = {(): -1, (0,): 0}
    entries_by_pair: list[tuple[int, int, int, int]] = []  # (s, t, a, key_idx)
    rev_words = [w[::-1] for w in basis_words]

    # Single-word keys for chi=0 border row/col (loop words have cyclic trace 0 -> key None -> -2)
    border_keys = []
    for t_i, wt in enumerate(basis_words):
        k = canon(wt)
        if k is None:
            border_keys.append(-2)
            continue
        if k not in key_to_idx:
            key_to_idx[k] = len(key_to_idx) - 1
        border_keys.append(key_to_idx[k])

    for s_i, ws_rev in enumerate(rev_words):
        for t_i, wt in enumerate(basis_words):
            for a in range(N):
                # Shift wt by a
                wt_sh = tuple(int(T[a, x]) for x in wt)
                k = canon(ws_rev + wt_sh)
                if k is None:
                    continue
                if k not in key_to_idx:
                    key_to_idx[k] = len(key_to_idx) - 1
                entries_by_pair.append((s_i, t_i, a, key_to_idx[k]))

    n_vars = len(key_to_idx) - 1  # excluding () -> -1
    idx_to_key = [None] * n_vars
    for k, ki in key_to_idx.items():
        if ki >= 0:
            idx_to_key[ki] = k

    # Group coefficients per (chi_orb_idx, s, t, key_idx)
    # Build coefficient matrices cleanly in numpy for exact symmetry verification and fast CVXPY compilation
    max_herm_err = 0.0
    block_specs = []
    for c_rep, mult, _orb in chi_orbs:
        chi = chi_table[c_rep]
        is_chi0 = (c_rep == 0)
        # Sparse accumulator: (key_idx, s, t) -> complex sum of chi(a)
        acc = defaultdict(complex)
        for s_i, t_i, a, ki in entries_by_pair:
            acc[(ki, s_i, t_i)] += chi[a]

        # Build coordinate lists for real part R and imag part I (only non-zero coeffs!)
        if is_chi0:
            # Real symmetric (m+1) x (m+1)
            dim = m + 1
            rows_r, cols_r, vars_r, vals_r = [], [], [], []
            const_r = np.zeros((dim, dim), dtype=float)
            const_r[0, 0] = 1.0
            sqN = math.sqrt(N)
            # Border row/col
            for t_i, ki in enumerate(border_keys):
                if ki == -2:
                    continue
                if ki == -1:
                    const_r[0, t_i + 1] += sqN
                    const_r[t_i + 1, 0] += sqN
                else:
                    rows_r.extend([0, t_i + 1])
                    cols_r.extend([t_i + 1, 0])
                    vars_r.extend([ki, ki])
                    vals_r.extend([sqN, sqN])
            # Body
            sym_check = defaultdict(float)
            for (ki, s_i, t_i), val in acc.items():
                rv = float(val.real)
                if abs(val.imag) > max_herm_err:
                    max_herm_err = abs(val.imag)
                if abs(rv) < 1e-13:
                    continue
                if ki == -1:
                    const_r[s_i + 1, t_i + 1] += rv
                else:
                    rows_r.append(s_i + 1)
                    cols_r.append(t_i + 1)
                    vars_r.append(ki)
                    vals_r.append(rv)
                    sym_check[(ki, s_i, t_i)] += rv
            # Check symmetry of every variable slice
            for (ki, s_i, t_i), v in sym_check.items():
                vt = sym_check.get((ki, t_i, s_i), 0.0)
                max_herm_err = max(max_herm_err, abs(v - vt))
            block_specs.append({
                "chi_rep": c_rep,
                "mult": mult,
                "is_chi0": True,
                "dim": dim,
                "const": const_r,
                "rows": np.array(rows_r, dtype=np.int32),
                "cols": np.array(cols_r, dtype=np.int32),
                "vars": np.array(vars_r, dtype=np.int32),
                "vals": np.array(vals_r, dtype=float),
            })
        else:
            # Check whether this character is purely real (all imaginary parts vanish)
            max_im = max((abs(v.imag) for v in acc.values()), default=0.0)
            pure_real = max_im < 1e-12
            dim = m if pure_real else 2 * m
            const_mat = np.zeros((dim, dim), dtype=float)
            rows_b, cols_b, vars_b, vals_b = [], [], [], []
            sym_r = defaultdict(float)
            sym_i = defaultdict(float)
            for (ki, s_i, t_i), val in acc.items():
                rv = float(val.real)
                iv = float(val.imag)
                if abs(rv) >= 1e-13:
                    if ki == -1:
                        if pure_real:
                            const_mat[s_i, t_i] += rv
                        else:
                            const_mat[s_i, t_i] += rv
                            const_mat[m + s_i, m + t_i] += rv
                    else:
                        if pure_real:
                            rows_b.append(s_i)
                            cols_b.append(t_i)
                            vars_b.append(ki)
                            vals_b.append(rv)
                        else:
                            rows_b.extend([s_i, m + s_i])
                            cols_b.extend([t_i, m + t_i])
                            vars_b.extend([ki, ki])
                            vals_b.extend([rv, rv])
                        sym_r[(ki, s_i, t_i)] += rv
                if (not pure_real) and abs(iv) >= 1e-13:
                    if ki == -1:
                        const_mat[s_i, m + t_i] -= iv
                        const_mat[m + s_i, t_i] += iv
                    else:
                        rows_b.extend([s_i, m + s_i])
                        cols_b.extend([m + t_i, t_i])
                        vars_b.extend([ki, ki])
                        vals_b.extend([-iv, iv])
                        sym_i[(ki, s_i, t_i)] += iv
            for (ki, s_i, t_i), v in sym_r.items():
                max_herm_err = max(max_herm_err, abs(v - sym_r.get((ki, t_i, s_i), 0.0)))
            for (ki, s_i, t_i), v in sym_i.items():
                max_herm_err = max(max_herm_err, abs(v + sym_i.get((ki, t_i, s_i), 0.0)))
            block_specs.append({
                "chi_rep": c_rep,
                "mult": mult,
                "is_chi0": False,
                "pure_real": pure_real,
                "dim": dim,
                "const": const_mat,
                "rows": np.array(rows_b, dtype=np.int32),
                "cols": np.array(cols_b, dtype=np.int32),
                "vars": np.array(vars_b, dtype=np.int32),
                "vals": np.array(vals_b, dtype=float),
            })

    assert max_herm_err < 1e-10, f"Hermitian check failed: {max_herm_err}"
    max_blk = max(b["dim"] for b in block_specs)
    assert max_blk <= 343, f"Block {max_blk} > 343 safety cap!"

    # Choose solver cleanly: CLARABEL (interior-point) for n_vars <= 100, SCS (ADMM) for larger n_vars
    use_clarabel = (n_vars <= 100)
    primary_name = "CLARABEL" if use_clarabel else "SCS"
    print(f"    -> solving [{G['name']:7s} | {mode:16s}] m={m:3d}, max_blk={max_blk:3d}, n_vars={n_vars:4d}, n_blks={len(block_specs)} ({primary_name}) ...", flush=True)
    y = cp.Variable(n_vars)
    constraints = []
    block_exprs = []
    for b in block_specs:
        d = b["dim"]
        if len(b["vars"]) == 0:
            M_expr = b["const"]
            constraints.append(cp.Constant(M_expr) >> 0)
            block_exprs.append(None)
            continue
        flat_idx = b["cols"] * d + b["rows"]  # Fortran order for cp.reshape(..., order='F')
        A_sp = csc_matrix((b["vals"], (flat_idx, b["vars"])), shape=(d * d, n_vars))
        vec_M = b["const"].ravel(order="F") + A_sp @ y
        M_expr = cp.reshape(vec_M, (d, d), order="F")
        constraints.append(M_expr >> 0)
        block_exprs.append(M_expr)

    prob = cp.Problem(cp.Maximize(N * y[0]), constraints)
    t_solve = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        if use_clarabel:
            try:
                prob.solve(
                    solver=cp.CLARABEL,
                    max_threads=1,
                    tol_gap_abs=1e-7,
                    tol_gap_rel=1e-7,
                    tol_feas=1e-7,
                    max_iter=150,
                )
            except cp.error.SolverError:
                use_clarabel = False
                primary_name = "SCS"
                prob.solve(solver=cp.SCS, eps=1e-5, max_iters=8000, acceleration_lookback=20)
        else:
            prob.solve(solver=cp.SCS, eps=1e-5, max_iters=8000, acceleration_lookback=20)
    cl_time = time.perf_counter() - t_solve
    cl_val = float(prob.value) if prob.value is not None else None
    cl_status = str(prob.status)

    # Extract dual tracial SOS certificate & word-class trace energy
    dual_info = None
    dual_export = None
    if cl_status in ("optimal", "optimal_inaccurate") and all(c.dual_value is not None for c in constraints):
        # Compute exact dual functional coeffs for every variable key k
        coeff_sum = np.zeros(n_vars, dtype=float)
        const_dual = 0.0
        min_dual_eig = float("inf")
        total_tr = 0.0
        word_class_energy = defaultdict(float)

        exported_blocks = []
        for b, con in zip(block_specs, constraints):
            Z = np.array(con.dual_value, dtype=float)
            Z = 0.5 * (Z + Z.T)
            evs = np.linalg.eigvalsh(Z)
            min_dual_eig = min(min_dual_eig, float(evs[0]))
            const_dual += float(np.sum(Z * b["const"]))
            if len(b["vars"]) > 0:
                np.add.at(coeff_sum, b["vars"], Z[b["rows"], b["cols"]] * b["vals"])

            # Diagonal word-class trace energy: Z is PSD, diagonal entries give exact basis-word energy!
            if b["is_chi0"]:
                word_class_energy["const_1"] += float(Z[0, 0])
                total_tr += float(Z[0, 0])
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi + 1, wi + 1])
                    word_class_energy[classify_basis_word(w, G["A"])] += e
                    total_tr += e
            elif b.get("pure_real", False):
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi])
                    word_class_energy[classify_basis_word(w, G["A"])] += e
                    total_tr += e
            else:
                for wi, w in enumerate(basis_words):
                    e = float(Z[wi, wi] + Z[m + wi, m + wi])
                    word_class_energy[classify_basis_word(w, G["A"])] += e
                    total_tr += e

            if export_dual:
                # Reconstruct exact Hermitian block H (m x m for chi != 0, (m+1)x(m+1) for chi=0)
                if b["is_chi0"] or b.get("pure_real", False):
                    exported_blocks.append({
                        "chi_rep": b["chi_rep"],
                        "mult": b["mult"],
                        "is_chi0": b["is_chi0"],
                        "pure_real": True,
                        "H_re": Z.tolist(),
                        "H_im": None,
                    })
                else:
                    Z11 = Z[:m, :m]
                    Z12 = Z[:m, m:]
                    Z21 = Z[m:, :m]
                    Z22 = Z[m:, m:]
                    H_re = Z11 + Z22
                    H_im = Z21 - Z12
                    exported_blocks.append({
                        "chi_rep": b["chi_rep"],
                        "mult": b["mult"],
                        "is_chi0": False,
                        "pure_real": False,
                        "H_re": H_re.tolist(),
                        "H_im": H_im.tolist(),
                    })

        target = np.zeros(n_vars, dtype=float)
        target[0] = -float(N)
        max_dual_coeff_err = float(np.max(np.abs(coeff_sum - target)))
        dual_gap = abs(const_dual - cl_val) if cl_val is not None else float("inf")
        dual_info = {
            "const_dual_M": const_dual,
            "dual_gap": dual_gap,
            "min_dual_eig": min_dual_eig,
            "max_dual_coeff_err": max_dual_coeff_err,
            "total_dual_trace": total_tr,
            "word_class_trace_abs": {k: float(v) for k, v in sorted(word_class_energy.items())},
            "word_class_trace_share": {k: float(v / total_tr) for k, v in sorted(word_class_energy.items())},
        }
        if export_dual:
            dual_export = {
                "basis_words": [list(w) for w in basis_words],
                "blocks": exported_blocks,
            }

    # Optional SCS cross-check (only when primary was CLARABEL)
    scs_val = None
    scs_status = None
    scs_diff = None
    if run_scs and use_clarabel:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=scs_max_iters)
        scs_val = float(prob.value) if prob.value is not None else None
        scs_status = str(prob.status)
        if scs_val is not None and cl_val is not None:
            scs_diff = abs(cl_val - scs_val)
    elif not use_clarabel:
        scs_val = cl_val
        scs_status = cl_status
        scs_diff = 0.0

    # Basis word-class counts
    bw_counts = defaultdict(int)
    for w in basis_words:
        bw_counts[classify_basis_word(w, G["A"])] += 1

    elapsed = time.perf_counter() - t0
    print(
        f"  [{G['name']:7s} | {mode:16s}] m={m:3d}, max_blk={max_blk:3d}, n_vars={n_vars:4d} | "
        f"{primary_name}={cl_val:.7f} ({cl_status}, {cl_time:.2f}s)"
        + (f", SCS={scs_val:.7f} (diff={scs_diff:.2e})" if (use_clarabel and scs_val is not None) else "")
        + (f", d_err={dual_info['max_dual_coeff_err']:.2e}" if dual_info else ""),
        flush=True,
    )

    out = {
        "graph": G["name"],
        "mode": mode,
        "commutative": commutative,
        "primary_solver": primary_name,
        "m_basis": m,
        "basis_class_counts": dict(sorted(bw_counts.items())),
        "n_blocks": len(block_specs),
        "max_block_dim": max_blk,
        "n_vars": n_vars,
        "max_herm_err": max_herm_err,
        "clarabel_val": cl_val if use_clarabel else None,
        "clarabel_status": cl_status if use_clarabel else None,
        "clarabel_time_s": cl_time if use_clarabel else None,
        "primary_val": cl_val,
        "primary_status": cl_status,
        "primary_time_s": cl_time,
        "scs_val": scs_val,
        "scs_status": scs_status,
        "scs_diff": scs_diff,
        "dual_info": dual_info,
        "elapsed_s": elapsed,
    }
    if dual_export is not None:
        out["dual_cert"] = dual_export
    return out


# ---------------------------------------------------------------------------
# G_24 non-classical quantum positive control (alpha = 5 < alpha_fd = alpha_tr = 6)
# ---------------------------------------------------------------------------

def verify_g24_control() -> dict:
    t0 = time.perf_counter()
    V, A = build_g24()
    N = 24
    alpha = exact_alpha_milp(A)
    n_edges = int(A.sum()) // 2
    assert alpha == 5, f"Expected alpha(G_24)=5, got {alpha}"

    # Construct 24 rank-1 projections P_v = |v><v| in M_4(R)
    projs = np.array([np.outer(V[i], V[i]) for i in range(N)], dtype=float)
    max_ortho_err = 0.0
    max_idem_err = 0.0
    max_comm = 0.0
    for i in range(N):
        max_idem_err = max(max_idem_err, float(np.linalg.norm(projs[i] @ projs[i] - projs[i])))
        for j in range(i + 1, N):
            if A[i, j]:
                max_ortho_err = max(max_ortho_err, float(np.linalg.norm(projs[i] @ projs[j])))
            else:
                max_comm = max(max_comm, float(np.linalg.norm(projs[i] @ projs[j] - projs[j] @ projs[i])))

    tr_sum = float(sum(np.trace(P) / 4.0 for P in projs))
    assert abs(tr_sum - 6.0) < 1e-12
    assert max_ortho_err < 1e-12 and max_idem_err < 1e-12 and max_comm > 0.1

    # Verify Gram PSD certificate for T_2^tr (361 words -> factored in 16-dim operator space M_4(R)!)
    # Every moment matrix entry is <vec(W_s), vec(W_t)> / 4, so rank <= 16 and PSD identically!
    words2 = [np.eye(4)]
    for i in range(N):
        words2.append(projs[i])
    for i in range(N):
        for j in range(N):
            if j != i and not A[i, j]:
                words2.append(projs[i] @ projs[j])
    F2 = np.array([W.ravel() / 2.0 for W in words2])  # (len(words2), 16)
    gram_eig16 = np.linalg.eigvalsh(F2.T @ F2)  # exact nonzero spectrum of M_2(tau)!
    # Check palindromic words too (P_i P_j P_i)
    words_pal = list(words2)
    for i in range(N):
        for j in range(N):
            if j != i and not A[i, j]:
                words_pal.append(projs[i] @ projs[j] @ projs[i])
    Fp = np.array([W.ravel() / 2.0 for W in words_pal])
    gram_eig16_pal = np.linalg.eigvalsh(Fp.T @ Fp)

    # Lovasz vartheta(G_24) SDP (24x24, fast!)
    t_var = cp.Variable()
    X = cp.Variable((N, N), symmetric=True)
    cons_vt = [X >> 0, X[0, 0] == 1.0]
    for i in range(N):
        for j in range(i, N):
            pass
    # Standard dual: min t s.t. B = t I + Z - J >> 0, Z_ij = 0 on non-edges & diag
    Z = cp.Variable((N, N), symmetric=True)
    cons_vt = [t_var * np.eye(N) + Z - np.ones((N, N)) >> 0]
    for i in range(N):
        cons_vt.append(Z[i, i] == 0)
        for j in range(i + 1, N):
            if not A[i, j]:
                cons_vt.append(Z[i, j] == 0)
    p_vt = cp.Problem(cp.Minimize(t_var), cons_vt)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p_vt.solve(solver=cp.CLARABEL, max_threads=1)
    vt_val = float(p_vt.value)

    # Commutative Las_2(G_24): independent-set basis {(), (i), (i, j) for non-edge i<j}
    # Use 24+168 = 192 -> check exact size! Wait: non-edges = 24*14/2 = 168, so 1 + 24 + 168 = 193!
    non_edges = [(i, j) for i in range(N) for j in range(i + 1, N) if not A[i, j]]
    assert len(non_edges) == 168
    comm_sets = [()] + [(i,) for i in range(N)] + non_edges
    m_c = len(comm_sets)  # 193 <= 343!
    # Map sorted tuples <= 4 to variable indices (if independent set)
    var_map: dict[tuple[int, ...], int] = {(): -1}
    rows_c, cols_c, vars_c = [], [], []
    const_c = np.zeros((m_c, m_c), dtype=float)
    for si, s in enumerate(comm_sets):
        for ti in range(si, m_c):
            t = comm_sets[ti]
            u = tuple(sorted(set(s) | set(t)))
            ok = True
            for a_i in range(len(u)):
                for b_i in range(a_i + 1, len(u)):
                    if A[u[a_i], u[b_i]]:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                continue
            if u not in var_map:
                var_map[u] = len(var_map) - 1
            vi = var_map[u]
            if vi == -1:
                const_c[si, ti] = 1.0
                if si != ti:
                    const_c[ti, si] = 1.0
            else:
                rows_c.append(si)
                cols_c.append(ti)
                vars_c.append(vi)
                if si != ti:
                    rows_c.append(ti)
                    cols_c.append(si)
                    vars_c.append(vi)
    # Use SCS for 193x193 Las_2 (fast, ~3-5 s) — check with CLARABEL or SCS!
    y_c = cp.Variable(len(var_map) - 1)
    flat_c = np.array(cols_c, dtype=np.int32) * m_c + np.array(rows_c, dtype=np.int32)
    A_c = csc_matrix((np.ones(len(vars_c)), (flat_c, np.array(vars_c, dtype=np.int32))), shape=(m_c * m_c, len(var_map) - 1))
    M_c = cp.reshape(const_c.ravel(order="F") + A_c @ y_c, (m_c, m_c), order="F")
    obj_idx = [var_map[(i,)] for i in range(N)]
    p_las2 = cp.Problem(cp.Maximize(cp.sum(y_c[obj_idx])), [M_c >> 0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        p_las2.solve(solver=cp.SCS, eps=1e-5, max_iters=15000)
    las2_val = float(p_las2.value)
    las2_status = str(p_las2.status)

    elapsed = time.perf_counter() - t0
    print(
        f"  [G_24   | control         ] N=24, E={n_edges}, alpha={alpha}, vt={vt_val:.7f}, "
        f"Las2(SCS)={las2_val:.6f} ({las2_status}), tr_sum={tr_sum:.7f}, "
        f"comm={max_comm:.4f}, rank(M2)={int(np.sum(gram_eig16 > 1e-10))}, ({elapsed:.2f}s)",
        flush=True,
    )
    return {
        "N": N,
        "n_edges": n_edges,
        "non_deg": int((~A[0]).sum() - 1),
        "alpha_milp": alpha,
        "vartheta_clarabel": vt_val,
        "las2_scs": las2_val,
        "las2_status": las2_status,
        "las2_dim": m_c,
        "las2_n_vars": len(var_map) - 1,
        "quantum_tr_sum": tr_sum,
        "max_ortho_err": max_ortho_err,
        "max_idem_err": max_idem_err,
        "max_comm_frob": max_comm,
        "M2_n_words": len(words2),
        "M2_gram16_min_eig": float(gram_eig16[0]),
        "M2_gram16_rank": int(np.sum(gram_eig16 > 1e-10)),
        "M2_pal_n_words": len(words_pal),
        "M2_pal_gram16_min_eig": float(gram_eig16_pal[0]),
        "M2_pal_gram16_rank": int(np.sum(gram_eig16_pal > 1e-10)),
        "rays": V.tolist(),
        "elapsed_s": elapsed,
    }


def main():
    t_start = time.perf_counter()
    print("=== Move 12 (F14-C1 / F14-C2): Tracial SOS Word-Class Anatomy ===", flush=True)

    G_c5 = make_abelian_graph("C_5", (5,), lambda d: d[0] in (1, 4), stab_cyclic)
    G_c7 = make_abelian_graph("C_7", (7,), lambda d: d[0] in (1, 6), stab_cyclic)
    G_cb7 = make_abelian_graph("Cbar_7", (7,), lambda d: d[0] in (2, 3, 4, 5), stab_cyclic)
    G_c5_2 = make_abelian_graph("C_5^2", (5, 5), lambda d: d[0] in (0, 1, 4) and d[1] in (0, 1, 4), stab_d4)
    G_cb7_2 = make_abelian_graph("Cbar_7^2", (7, 7), lambda d: d[0] in (0, 2, 3, 4, 5) and d[1] in (0, 2, 3, 4, 5), stab_d4)
    G_c7_2 = make_abelian_graph("C_7^2", (7, 7), lambda d: d[0] in (0, 1, 6) and d[1] in (0, 1, 6), stab_d4)
    G_qh = make_abelian_graph("Q_H", (7, 7), qh_edge, stab_qh)

    graph_meta = {}
    for G in (G_c5, G_c7, G_cb7, G_c5_2, G_cb7_2, G_c7_2, G_qh):
        alp = 10 if G["name"] == "C_7^2" else exact_alpha_milp(G["A"])
        graph_meta[G["name"]] = {
            "N": G["N"],
            "deg": int(G["A"][0].sum()),
            "non_deg": int((~G["A"][0]).sum() - 1),
            "alpha": alp,
            "stab_order": len(G["stab_perms"]),
            "n_chi_orbs": len(G["chi_orbs"]),
            "non_edge_orbs": [[list(G["pts"][i]) for i in o] for o in non_edge_orbits(G)],
        }
        print(
            f"Graph {G['name']:8s}: N={G['N']:2d}, deg={graph_meta[G['name']]['deg']:2d}, "
            f"non_deg={graph_meta[G['name']]['non_deg']:2d}, alpha={alp:2d}, "
            f"|Stab_0|={len(G['stab_perms'])}, chi_orbs={len(G['chi_orbs'])}",
            flush=True,
        )

    runs = []

    # 1. Small cycles: C_5, C_7, Cbar_7
    for G in (G_c5, G_c7, G_cb7):
        for mode in ("T1", "T2", "T2_pal", "T3_full"):
            W = build_basis(G, mode)
            runs.append(solve_abelian_tracial_sdp(
                G, W, mode, run_scs=True,
                export_dual=(G["name"] in ("C_7", "Cbar_7") and mode == "T2"),
            ))
        if G["name"] == "Cbar_7":
            W4 = build_basis(G, "T4_full")
            runs.append(solve_abelian_tracial_sdp(G, W4, "T4_full", run_scs=True))
        W_las = build_basis(G, "Las2")
        runs.append(solve_abelian_tracial_sdp(G, W_las, "Las2", commutative=True, run_scs=True))

    # 2. Gate G1 control: C_5^2
    for mode in ("T1", "T2", "T2_pal"):
        W = build_basis(G_c5_2, mode)
        runs.append(solve_abelian_tracial_sdp(G_c5_2, W, mode, run_scs=True))
    runs.append(solve_abelian_tracial_sdp(G_c5_2, build_basis(G_c5_2, "Las2"), "Las2", commutative=True, run_scs=True))

    # 3. Cbar_7^2 (49v, alpha=4, vt=4.451747) — single Stab_0-orbit degree-3 additions
    for mode, do_scs, do_exp in (
        ("T1", True, False),
        ("T2", False, True),
        ("T2_pal_O0", False, False),
        ("T2_pal_O1", False, False),
        ("T2_pal_O01", False, True),
        ("T2_3IS_orb0", False, True),
        ("T2_loop_orb0", False, True),
        ("T2_3IS_top2", False, False),
        ("T2_loop_top2", False, False),
    ):
        W = build_basis(G_cb7_2, mode)
        runs.append(solve_abelian_tracial_sdp(G_cb7_2, W, mode, run_scs=do_scs, export_dual=do_exp))
    runs.append(solve_abelian_tracial_sdp(G_cb7_2, build_basis(G_cb7_2, "Las2"), "Las2", commutative=True, run_scs=True))

    # 4. Q_H (49v, alpha=4, vt=5.216755) — single Stab_0-orbit degree-3 additions
    for mode, do_scs, do_exp in (
        ("T1", True, False),
        ("T2", False, True),
        ("T2_pal_O34", False, True),
        ("T2_3IS_orb0", False, False),
        ("T2_loop_orb0", False, False),
    ):
        W = build_basis(G_qh, mode)
        runs.append(solve_abelian_tracial_sdp(G_qh, W, mode, run_scs=do_scs, export_dual=do_exp))
    runs.append(solve_abelian_tracial_sdp(G_qh, build_basis(G_qh, "Las2"), "Las2", commutative=True, run_scs=True))

    # 5. C_7^2 (49v, alpha=10, vt=11.006916) — single Stab_0-orbit degree-3 additions
    for mode, do_scs, do_exp in (
        ("T1", True, False),
        ("T2", False, True),
        ("T2_pal_O0", False, False),
        ("T2_3IS_orb0", False, False),
        ("T2_loop_orb0", False, False),
    ):
        W = build_basis(G_c7_2, mode)
        runs.append(solve_abelian_tracial_sdp(G_c7_2, W, mode, run_scs=do_scs, export_dual=do_exp))
    runs.append(solve_abelian_tracial_sdp(G_c7_2, build_basis(G_c7_2, "Las2"), "Las2", commutative=True, run_scs=True))

    # 6. G_24 non-classical positive control
    g24_info = verify_g24_control()

    # Product-lifting ratios T_2^tr(G^2) / T_2^tr(G)^2
    val_map = {(r["graph"], r["mode"]): r["primary_val"] for r in runs}
    product_ratios = {
        "C_5^2_over_C_5_sq": val_map[("C_5^2", "T2")] / (val_map[("C_5", "T2")] ** 2),
        "Cbar_7^2_over_Cbar_7_sq": val_map[("Cbar_7^2", "T2")] / (val_map[("Cbar_7", "T2")] ** 2),
        "C_7^2_over_C_7_sq": val_map[("C_7^2", "T2")] / (val_map[("C_7", "T2")] ** 2),
    }
    print(f"\nProduct-lifting ratios T_2^tr(G^2)/T_2^tr(G)^2: {product_ratios}", flush=True)

    total_s = time.perf_counter() - t_start
    payload = {
        "total_elapsed_s": total_s,
        "graph_meta": graph_meta,
        "product_ratios": product_ratios,
        "g24_control": g24_info,
        "runs": runs,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved {OUT_PATH} ({OUT_PATH.stat().st_size / 1e6:.2f} MB) in {total_s:.2f}s", flush=True)


if __name__ == "__main__":
    main()
