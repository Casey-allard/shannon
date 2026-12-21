#!/usr/bin/env python3
"""
r2_p3_w15: Exact empirical 3-point Terwilliger moment matrices M^(0) and
SDP constraint tightness/slack audit for flat-spectrum and record d=4 codes
in C_7^{boxtimes 4} (plus tight C_5^{boxtimes 4} control).

Usage:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]  # .../shannon
R1_P4 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament"
    / "runs/round1/pod4_witness"
)
STAGED_D4_108 = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
)

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


# ---------------------------------------------------------------------------
# Exact code loading & verification
# ---------------------------------------------------------------------------
def load_json_verts(path: Path, key: str | None = None) -> list[tuple[int, int, int, int]]:
    with path.open("r", encoding="utf-8") as fh:
        data = json.load(fh)
    if key is not None:
        raw = data[key]
    elif isinstance(data, dict):
        for k in ("vertices", "points", "code", "set"):
            if k in data:
                raw = data[k]
                break
        else:
            raise KeyError(f"No vertex list key found in {path}")
    else:
        raw = data
    return [tuple(int(c) for c in p) for p in raw]


def load_txt_verts(path: Path) -> list[tuple[int, int, int, int]]:
    pts: list[tuple[int, int, int, int]] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.replace(",", " ").split()))
    return pts


def verify_and_fourier(
    pts: list[tuple[int, ...]], n: int = 7, d: int = 4
) -> dict:
    M = len(pts)
    assert len(set(pts)) == M, "duplicate vertices"
    assert all(len(p) == d and all(0 <= c < n for c in p) for p in pts), "bad coords"
    N = n**d
    x = np.zeros((n,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    k = np.zeros((n,) * d, dtype=np.float64)
    for off in itertools.product((0, 1, n - 1), repeat=d):
        k[off] = 1.0
    fx = np.fft.fftn(x)
    fk = np.fft.fftn(k)
    conv = np.rint(np.fft.ifftn(fx * fk).real).astype(np.int64)
    conflicts = int(np.sum(conv[x > 0.5] != 1))
    assert conflicts == 0, f"{conflicts} conflicts detected"
    holes = int(np.sum(conv == 0))

    # Parseval check
    parseval_err = abs(float(np.sum(np.abs(fx) ** 2)) - N * M) / (N * M)
    assert parseval_err < 1e-12

    absx = np.abs(fx) / M
    absx_nz = absx.copy()
    absx_nz[(0,) * d] = 0.0
    max_xhat = float(absx_nz.max())
    l2_nz = float(np.sum(absx_nz**2))
    l4_nz = float(np.sum(absx_nz**4))
    # Exact additive energy E_add = (1/N) sum |xhat|^4
    e_add_f = float(np.sum(np.abs(fx) ** 4) / N)
    e_add = int(round(e_add_f))
    assert abs(e_add_f - e_add) < 1e-6

    out = {
        "M": M,
        "N": N,
        "c": M / N,
        "rho": M ** (1.0 / d),
        "conflicts": conflicts,
        "holes": holes,
        "parseval_err": parseval_err,
        "max_abs_xhat_over_M": max_xhat,
        "L2_non_dc": l2_nz,
        "L4_non_dc": l4_nz,
        "E_add": e_add,
        "E_add_over_M3": e_add / (M**3),
    }
    if n == 7:
        idx = np.indices((7,) * d)
        b = np.sum((idx == 3) | (idx == 4), axis=0)
        p2 = absx_nz**2
        tot = float(p2.sum())
        out["b_mass_shares"] = {
            f"b{j}": float(p2[b == j].sum() / tot) for j in range(d + 1)
        }
    return out


# ---------------------------------------------------------------------------
# Exact B_4 = Z_2^4 semidirect S_4 group & character table
# ---------------------------------------------------------------------------
def _s_n_partitions(n: int) -> list[tuple[int, ...]]:
    if n == 0:
        return [()]
    res: list[tuple[int, ...]] = []

    def rec(rem: int, max_p: int, cur: list[int]) -> None:
        if rem == 0:
            res.append(tuple(cur))
            return
        for p in range(min(rem, max_p), 0, -1):
            rec(rem - p, p, cur + [p])

    rec(n, n, [])
    return res


def _sn_char(lam: tuple[int, ...], mu: tuple[int, ...]) -> int:
    """Exact Murnaghan-Nakayama rule for symmetric group S_n character chi_lam(mu)."""
    if sum(lam) == 0 and sum(mu) == 0:
        return 1
    if not mu:
        return 0
    k = mu[0]
    rest = mu[1:]
    # Represent partition via beta-numbers (rim hooks)
    m = len(lam) + k
    padded = list(lam) + [0] * (m - len(lam))
    beta = [padded[i] + m - 1 - i for i in range(m)]
    beta_set = set(beta)
    total = 0
    for i, b in enumerate(beta):
        nb = b - k
        if nb >= 0 and nb not in beta_set:
            # Count elements strictly between nb and b (height of rim hook)
            ht = sum(1 for x in beta if nb < x < b)
            new_beta = sorted([nb if j == i else beta[j] for j in range(m)], reverse=True)
            new_lam = [new_beta[j] - (m - 1 - j) for j in range(m)]
            while new_lam and new_lam[-1] == 0:
                new_lam.pop()
            total += ((-1) ** ht) * _sn_char(tuple(new_lam), rest)
    return total


def build_bn_character_table(d: int = 4) -> dict:
    """Build B_d = Z_2^d semidirect S_d elements, conjugacy classes, and exact char table."""
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    cc_keys: dict[tuple, int] = {}
    cc_list: list[tuple] = []
    elem_cc: list[int] = []
    elem_ps: list[tuple[tuple[int, ...], tuple[int, ...]]] = []

    for p in perms:
        for s in signs:
            vis = [False] * d
            pos_cyc: list[int] = []
            neg_cyc: list[int] = []
            for i in range(d):
                if not vis[i]:
                    cur, length, prod_s = i, 0, 1
                    while not vis[cur]:
                        vis[cur] = True
                        prod_s *= s[cur]
                        cur = p[cur]
                        length += 1
                    (pos_cyc if prod_s == 1 else neg_cyc).append(length)
            key = (tuple(sorted(pos_cyc, reverse=True)), tuple(sorted(neg_cyc, reverse=True)))
            if key not in cc_keys:
                cc_keys[key] = len(cc_list)
                cc_list.append(key)
            elem_cc.append(cc_keys[key])
            elem_ps.append((p, s))

    n_cc = len(cc_list)
    cc_sizes = np.zeros(n_cc, dtype=np.int64)
    for c in elem_cc:
        cc_sizes[c] += 1
    G_order = len(elem_ps)

    # Irreps indexed by bipartitions (lam, mu) with |lam| + |mu| = d
    irreps: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
    for a in range(d, -1, -1):
        b = d - a
        for lam in _s_n_partitions(a):
            for mu in _s_n_partitions(b):
                irreps.append((lam, mu))
    assert len(irreps) == n_cc

    # Compute exact integer character table chi[irrep_idx, cc_idx]
    chi = np.zeros((n_cc, n_cc), dtype=np.int64)
    for ic, (pos_c, neg_c) in enumerate(cc_list):
        cycles = [(l, 1) for l in pos_c] + [(l, -1) for l in neg_c]
        k = len(cycles)
        # Precompute subset partitions
        sub_list = []
        for mask in range(1 << k):
            P, Q = [], []
            neg_q = 0
            for j in range(k):
                l, eps = cycles[j]
                if (mask >> j) & 1:
                    P.append(l)
                else:
                    Q.append(l)
                    if eps == -1:
                        neg_q += 1
            P_t = tuple(sorted(P, reverse=True))
            Q_t = tuple(sorted(Q, reverse=True))
            sub_list.append((sum(P_t), P_t, Q_t, -1 if (neg_q & 1) else 1))

        for ia, (lam, mu) in enumerate(irreps):
            a = sum(lam)
            val = 0
            for sp, P_t, Q_t, sgn in sub_list:
                if sp == a:
                    val += sgn * _sn_char(lam, P_t) * _sn_char(mu, Q_t)
            chi[ia, ic] = val

    # Verify exact row orthogonality
    gram = (chi * cc_sizes[None, :]) @ chi.T
    assert np.array_equal(gram, G_order * np.eye(n_cc, dtype=np.int64)), "char table orthogonality failed!"
    dims = chi[:, cc_keys[(tuple([1] * d), ())]]
    assert int(np.sum(dims**2)) == G_order

    return {
        "d": d,
        "G_order": G_order,
        "elem_ps": elem_ps,
        "elem_cc": np.array(elem_cc, dtype=np.int32),
        "cc_list": cc_list,
        "cc_sizes": cc_sizes,
        "irreps": irreps,
        "irrep_names": [f"{lam}|{mu}" for lam, mu in irreps],
        "dims": dims,
        "chi": chi,
    }


# ---------------------------------------------------------------------------
# Graph geometry & H_0 orbit structures for C_n^{boxtimes d}
# ---------------------------------------------------------------------------
def build_graph_data(n: int = 7, d: int = 4) -> dict:
    verts = np.array(list(itertools.product(range(n), repeat=d)), dtype=np.int32)
    N = len(verts)
    pows = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    idx_of = lambda arr: arr @ pows

    is_nb = np.all((verts == 0) | (verts == 1) | (verts == n - 1), axis=1)
    nb_idx = np.where(is_nb)[0]
    nbar_idx = np.where(~is_nb)[0]
    nbar_pos = np.full(N, -1, dtype=np.int32)
    nbar_pos[nbar_idx] = np.arange(len(nbar_idx), dtype=np.int32)

    # Full N x N adjacency (including diagonal as False) & closed nbhd
    # Fast modular subtraction via lookup
    nb_set_bool = is_nb.copy()
    sub_idx = np.empty((N, N), dtype=np.int32)
    # v - u mod n: coordinate-wise
    # For N=2401, (2401, 2401, 4) int8 takes 23 MB
    diffs = (verts[None, :, :] - verts[:, None, :]) % n  # diffs[u, v] = v - u
    sub_idx = (diffs.astype(np.int32) @ pows).astype(np.int32)
    add_idx = (((verts[None, :, :] + verts[:, None, :]) % n).astype(np.int32) @ pows).astype(np.int32)
    closed_adj = nb_set_bool[sub_idx]  # True if v - u in N[0]

    # H_0 = B_d action on N vertices and restricted to Nbar(0)
    bdata = build_bn_character_table(d)
    G_order = bdata["G_order"]
    H0_N = np.empty((G_order, N), dtype=np.int32)
    for gi, (p, s) in enumerate(bdata["elem_ps"]):
        vs = (verts[:, p] * np.array(s, dtype=np.int32)) % n
        H0_N[gi] = vs @ pows
    # Permutation on Nbar(0)
    H0_nbar = nbar_pos[H0_N[:, nbar_idx]]
    assert np.all(H0_nbar >= 0)

    # Orbits of Nbar(0)
    n_nbar = len(nbar_idx)
    orb_id = np.full(n_nbar, -1, dtype=np.int32)
    orbits_nbar: list[np.ndarray] = []
    for i in range(n_nbar):
        if orb_id[i] == -1:
            mem = np.unique(H0_nbar[:, i])
            oid = len(orbits_nbar)
            orb_id[mem] = oid
            orbits_nbar.append(mem)

    # Precompute B_d irrep multiplicities in R^{1 + Nbar(0)}
    # trace(g) on {0} u Nbar(0) = 1 + #{v in Nbar(0) : g(v) = v}
    fixed_nbar = np.sum(H0_nbar == np.arange(n_nbar)[None, :], axis=1)
    # Average fixed_nbar per conjugacy class
    n_cc = len(bdata["cc_list"])
    tr_nbar_cc = np.zeros(n_cc, dtype=np.float64)
    for ic in range(n_cc):
        mask = bdata["elem_cc"] == ic
        tr_nbar_cc[ic] = float(np.mean(fixed_nbar[mask]))
    tr_full_cc = 1.0 + tr_nbar_cc

    mult_nbar = np.rint(
        (bdata["chi"] * bdata["cc_sizes"][None, :]) @ tr_nbar_cc / G_order
    ).astype(np.int64)
    mult_full = np.rint(
        (bdata["chi"] * bdata["cc_sizes"][None, :]) @ tr_full_cc / G_order
    ).astype(np.int64)
    assert int(np.sum(mult_nbar * bdata["dims"])) == n_nbar
    assert int(np.sum(mult_full * bdata["dims"])) == 1 + n_nbar

    # Precompute inverse permutation on Nbar(0) for fast projectors
    H0_nbar_inv = np.empty_like(H0_nbar)
    ar_nbar = np.arange(n_nbar, dtype=np.int32)
    for gi in range(G_order):
        H0_nbar_inv[gi, H0_nbar[gi]] = ar_nbar

    # Precompute 2^d-clique indicator matrix Q_mat of shape (N, 2^d) (vertex indices in each clique)
    cube_offs = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int32)
    cube_idx = cube_offs @ pows
    Q_verts = add_idx[:, cube_idx]  # (N, 2^d): vertex indices in clique a + {0,1}^d
    # Classify cliques relative to 0:
    Q_has_0 = np.any(Q_verts == 0, axis=1)
    Q_in_nbar_all = np.all(~nb_set_bool[Q_verts], axis=1)
    Q_hits_n_not_0 = (~Q_has_0) & (~Q_in_nbar_all)

    # Precompute class-sum operators S_ic(M) = sum_{g in cc} P_g M P_g^T (not needed globally)
    # Instead, build fast group-averaging lookup for H_0-invariant matrix Mbar:
    # For each g, H0_nbar_inv gives exact index map; averaging 384 perms of 2320x2320
    # directly via (M[p, :][:, p]) takes ~30s, so use orbit-index grouping or just
    # loop over a small generator set? Wait! Even better:
    # Average first over S_d (24 perms) or Z_2^d (16 signs), THEN the other!
    # Because H_0 = Z_2^d * S_d, averaging over 16 signs THEN 24 perms is only 40 ops (9.6x faster!).
    sign_gs = [gi for gi, (p, s) in enumerate(bdata["elem_ps"]) if p == tuple(range(d))]
    perm_gs = [gi for gi, (p, s) in enumerate(bdata["elem_ps"]) if s == (1,) * d]
    assert len(sign_gs) == 2**d and len(perm_gs) == math.factorial(d)

    # Precompute subcube index lists (1D, 2D, 3D fibers for d=4)
    fibers = {}
    for k in range(1, d):
        flist = []
        for free_dims in itertools.combinations(range(d), k):
            fixed_dims = [j for j in range(d) if j not in free_dims]
            for fixed_vals in itertools.product(range(n), repeat=d - k):
                mask = np.ones(N, dtype=bool)
                for fd, fv in zip(fixed_dims, fixed_vals):
                    mask &= (verts[:, fd] == fv)
                flist.append(np.where(mask)[0])
        fibers[k] = np.array(flist, dtype=np.int32)

    # Precompute negative-index map (-u mod n)
    neg_idx = ((-verts) % n) @ pows

    # Non-edge mask inside Nbar(0) x Nbar(0) (excluding diagonal)
    nbar_adj = closed_adj[np.ix_(nbar_idx, nbar_idx)]  # includes diag=True
    nbar_nonedge_off = ~nbar_adj  # strictly off-diag non-edges

    return {
        "n": n,
        "d": d,
        "N": N,
        "verts": verts,
        "pows": pows,
        "nb_idx": nb_idx,
        "nbar_idx": nbar_idx,
        "nbar_pos": nbar_pos,
        "n_nbar": n_nbar,
        "sub_idx": sub_idx,
        "add_idx": add_idx,
        "neg_idx": neg_idx,
        "closed_adj": closed_adj,
        "nbar_nonedge_off": nbar_nonedge_off,
        "nbar_adj_off": nbar_adj & (~np.eye(n_nbar, dtype=bool)),
        "bdata": bdata,
        "H0_N": H0_N,
        "H0_nbar": H0_nbar,
        "H0_nbar_inv": H0_nbar_inv,
        "sign_gs": sign_gs,
        "perm_gs": perm_gs,
        "orbits_nbar": orbits_nbar,
        "orb_id": orb_id,
        "mult_nbar": mult_nbar,
        "mult_full": mult_full,
        "Q_verts": Q_verts,
        "Q_has_0": Q_has_0,
        "Q_in_nbar_all": Q_in_nbar_all,
        "Q_hits_n_not_0": Q_hits_n_not_0,
        "fibers": fibers,
    }


def h0_average_matrix(M_nbar: np.ndarray, gd: dict) -> np.ndarray:
    """Exact H_0 = Z_2^d semidirect S_d average: 16 sign flips then 24 permutations."""
    H0_nbar = gd["H0_nbar"]
    acc1 = np.zeros_like(M_nbar, dtype=np.float64)
    tmp = np.empty_like(M_nbar, dtype=np.float64)
    tmp2 = np.empty_like(M_nbar, dtype=np.float64)
    for gi in gd["sign_gs"]:
        p = H0_nbar[gi]
        np.take(M_nbar, p, axis=0, out=tmp)
        np.take(tmp, p, axis=1, out=tmp2)
        acc1 += tmp2
    acc1 /= len(gd["sign_gs"])

    acc2 = np.zeros_like(acc1, dtype=np.float64)
    for gi in gd["perm_gs"]:
        p = H0_nbar[gi]
        np.take(acc1, p, axis=0, out=tmp)
        np.take(tmp, p, axis=1, out=tmp2)
        acc2 += tmp2
    acc2 /= len(gd["perm_gs"])
    return 0.5 * (acc2 + acc2.T)


def h0_average_vector(v_nbar: np.ndarray, gd: dict) -> np.ndarray:
    """Exact H_0-orbit average of a length-|Nbar(0)| vector."""
    out = np.empty_like(v_nbar, dtype=np.float64)
    for orb in gd["orbits_nbar"]:
        out[orb] = float(np.mean(v_nbar[orb]))
    return out


# ---------------------------------------------------------------------------
# Fast exact B_d isotypic spectral decomposition of an H_0-invariant matrix
# ---------------------------------------------------------------------------
def build_b4_isotypic_projectors_weights(gd: dict) -> np.ndarray:
    """Precompute exact character table matrix W[ia, gi] = d_a * chi_a(g) / |G|."""
    bdata = gd["bdata"]
    dims = bdata["dims"].astype(np.float64)
    chi = bdata["chi"].astype(np.float64)
    elem_cc = bdata["elem_cc"]
    W = (dims[:, None] / bdata["G_order"]) * chi[:, elem_cc]
    return W  # (n_irreps, G_order)


def build_isotypic_bases(gd: dict, W: np.ndarray, seed: int = 20261221) -> list[np.ndarray]:
    """
    Build exact orthonormal bases V_ia (shape (1+n_nbar, d_ia * mult_ia)) for
    each non-empty B_d isotypic subspace of R^{1 + |Nbar(0)|}, computed ONCE
    per graph (n, d) via a deterministic generic H_0-invariant symmetric matrix.
    """
    n_nbar = gd["n_nbar"]
    bdata = gd["bdata"]
    G_order = bdata["G_order"]
    H0_nbar = gd["H0_nbar"]
    n_irreps = len(bdata["irreps"])
    dims = bdata["dims"]
    mult_full = gd["mult_full"]
    D = 1 + n_nbar

    # Generic H_0-invariant matrix: M_gen = avg_{g in H0} P_g R P_g^T
    rng = np.random.default_rng(seed)
    R = rng.standard_normal((n_nbar, n_nbar))
    R = 0.5 * (R + R.T)
    M_gen = np.zeros((D, D), dtype=np.float64)
    M_gen[0, 0] = 1.234567
    rv = h0_average_vector(rng.standard_normal(n_nbar), gd)
    M_gen[0, 1:] = rv
    M_gen[1:, 0] = rv
    M_gen[1:, 1:] = h0_average_matrix(R, gd)

    evals, evecs = np.linalg.eigh(M_gen)
    e0_sq = evecs[0, :] ** 2
    en = np.ascontiguousarray(evecs[1:, :])
    C = np.empty((G_order, D), dtype=np.float64)
    tmp = np.empty_like(en)
    for gi in range(G_order):
        np.take(en, H0_nbar[gi], axis=0, out=tmp)
        np.multiply(tmp, en, out=tmp)
        C[gi] = e0_sq + np.sum(tmp, axis=0)
    weights = W @ C  # (n_irreps, D)
    assert float(np.max(np.abs(np.sum(weights, axis=0) - 1.0))) < 1e-8

    # Each column belongs to a unique irrep (generic spectrum separates distinct irreps!)
    # Group degenerate clusters by eigenvalue gap just in case (within same irrep of dim d_ia).
    order = np.argsort(evals)
    evals_s = evals[order]
    evecs_s = evecs[:, order]
    w_s = weights[:, order]

    cols_by_irrep: list[list[np.ndarray]] = [[] for _ in range(n_irreps)]
    i = 0
    while i < D:
        j = i + 1
        scale = max(1.0, abs(evals_s[i]))
        while j < D and abs(evals_s[j] - evals_s[i]) <= 1e-9 * scale:
            j += 1
        cl_w = np.sum(w_s[:, i:j], axis=1)
        ia = int(np.argmax(cl_w))
        assert abs(cl_w[ia] - (j - i)) < 1e-5, f"generic cluster mixed irreps: {cl_w}"
        for k in range(i, j):
            cols_by_irrep[ia].append(evecs_s[:, k])
        i = j

    bases: list[np.ndarray] = []
    for ia in range(n_irreps):
        expected_dim = int(dims[ia]) * int(mult_full[ia])
        assert len(cols_by_irrep[ia]) == expected_dim, (
            f"irrep {bdata['irrep_names'][ia]} got {len(cols_by_irrep[ia])} != {expected_dim}"
        )
        if expected_dim == 0:
            bases.append(np.empty((D, 0), dtype=np.float64))
        else:
            V = np.column_stack(cols_by_irrep[ia])
            bases.append(np.ascontiguousarray(V))
    return bases


def build_isotypic_blocks_info(
    M_full: np.ndarray, gd: dict, bases: list[np.ndarray], tol: float = 1e-10
) -> dict:
    """
    Block-diagonalize H_0-invariant M_full (size 1 + |Nbar(0)|) using the exact
    precomputed B_d isotypic bases {V_ia}, verifying zero cross-block leakage
    and reporting per-irrep (dim, mult, λ_min, λ_max, rank, nullity, zero_frac).
    """
    bdata = gd["bdata"]
    n_irreps = len(bdata["irreps"])
    dims = bdata["dims"]
    mult_full = gd["mult_full"]
    D = M_full.shape[0]

    # Collect per-irrep eigenvalues (with multiplicity divided by d_ia)
    all_evals = []
    raw_blocks = []
    # Check cross-block residual between first two non-empty irreps (and full ortho on M_full)
    max_cross = 0.0
    MV0 = M_full @ bases[0]
    for ia in range(1, n_irreps):
        if bases[ia].shape[1] > 0:
            c = float(np.max(np.abs(bases[ia].T @ MV0)))
            if c > max_cross:
                max_cross = c
    assert max_cross < 1e-10, f"cross-irrep leakage {max_cross}"

    for ia in range(n_irreps):
        V = bases[ia]
        if V.shape[1] == 0:
            continue
        B = V.T @ (M_full @ V)
        B = 0.5 * (B + B.T)
        evs = np.linalg.eigvalsh(B)
        all_evals.append(evs)
        raw_blocks.append((ia, evs))

    cat = np.concatenate(all_evals)
    lmax_all = float(cat.max())
    lmin_all = float(cat.min())
    z_thr_all = max(tol, 1e-10 * max(1.0, lmax_all))

    blocks = {}
    all_exact = True
    for ia, evs in raw_blocks:
        name = bdata["irrep_names"][ia]
        d_ia = int(dims[ia])
        expected_m = int(mult_full[ia])
        lmax = float(evs.max())
        lmin = float(evs.min())
        # Group by d_ia (each reduced eigenvalue repeats d_ia times)
        evs_red = evs[::d_ia]
        # Verify exact d_ia-fold degeneracy
        max_deg_err = 0.0
        for r in range(expected_m):
            seg = evs[r * d_ia : (r + 1) * d_ia]
            err = float(seg.max() - seg.min())
            if err > max_deg_err:
                max_deg_err = err
        if max_deg_err > 1e-8 * max(1.0, lmax_all):
            all_exact = False
        z_thr = max(tol, 1e-10 * max(1.0, lmax_all))
        n_pos = int(np.sum(evs_red > z_thr))
        n_neg = int(np.sum(evs_red < -z_thr))
        n_zero = int(expected_m - n_pos - n_neg)
        blocks[name] = {
            "dim": d_ia,
            "mult": expected_m,
            "max_deg_err": max_deg_err,
            "lambda_min": lmin,
            "lambda_max": lmax,
            "rank": n_pos,
            "n_zero": n_zero,
            "n_neg": n_neg,
            "zero_frac": n_zero / expected_m,
            "smallest_pos": float(evs_red[evs_red > z_thr].min()) if n_pos > 0 else None,
            "top_3_evals": [float(x) for x in evs_red[-3:][::-1]],
        }

    return {
        "matrix_size": D,
        "exact_mult_match": all_exact,
        "max_cross_leakage": max_cross,
        "lambda_min": lmin_all,
        "lambda_max": lmax_all,
        "trace": float(np.sum(cat)),
        "rank_full": int(np.sum(cat > z_thr_all)),
        "n_zero_full": int(np.sum(np.abs(cat) <= z_thr_all)),
        "n_neg_full": int(np.sum(cat < -z_thr_all)),
        "blocks": blocks,
    }


# ---------------------------------------------------------------------------
# Entrywise / RLT / Clique constraint summary helper
# ---------------------------------------------------------------------------
def summarize_nonneg(arr: np.ndarray, tol: float = 1e-13) -> dict:
    flat = np.ravel(arr)
    n = int(flat.size)
    if n == 0:
        return {"count": 0}
    n_neg = int(np.sum(flat < -tol))
    n_zero = int(np.sum(np.abs(flat) <= tol))
    pos = flat[flat > tol]
    return {
        "count": n,
        "n_neg": n_neg,
        "n_tight_zero": n_zero,
        "tight_frac": n_zero / n,
        "min": float(flat.min()),
        "min_pos": float(pos.min()) if pos.size > 0 else None,
        "mean": float(flat.mean()),
        "max": float(flat.max()),
        "q10": float(np.quantile(flat, 0.10)),
        "q50": float(np.quantile(flat, 0.50)),
    }


# ---------------------------------------------------------------------------
# Full empirical M^(0) analysis for a single code
# ---------------------------------------------------------------------------
def analyze_code(
    name: str,
    pts: list[tuple[int, ...]],
    gd: dict,
    bases: list[np.ndarray],
    compute_blocks: bool = True,
) -> dict:
    t0 = time.perf_counter()
    n, d, N = gd["n"], gd["d"], gd["N"]
    n_nbar = gd["n_nbar"]
    nbar_idx = gd["nbar_idx"]
    sub_idx = gd["sub_idx"]
    add_idx = gd["add_idx"]
    neg_idx = gd["neg_idx"]

    finfo = verify_and_fourier(pts, n=n, d=d)
    M = finfo["M"]
    c = M / N

    # Integer code indices
    I_idx = np.array([sum(p[j] * gd["pows"][j] for j in range(d)) for p in pts], dtype=np.int32)
    x = np.zeros(N, dtype=np.float64)
    x[I_idx] = 1.0

    # Exact integer pair counts P[u] = |I cap (I - u)|
    B_all = x[add_idx[I_idx, :]]  # (M, N) in {0, 1}
    P_f = np.sum(B_all, axis=0)
    P_int = np.rint(P_f).astype(np.int64)
    assert np.max(np.abs(P_f - P_int)) == 0.0
    assert P_int[0] == M
    assert int(np.sum(P_int)) == M * M
    assert int(np.sum(P_int[gd["nb_idx"][1:]])) == 0  # edge-zero!
    p_all = P_int.astype(np.float64) / N
    p_nbar = p_all[nbar_idx]

    # Exact integer triple matrix T[u, v] = |I cap (I - u) cap (I - v)| on Nbar(0)^2
    B_nbar = B_all[:, nbar_idx]  # (M, n_nbar) in {0, 1}
    T_f = B_nbar.T @ B_nbar
    T_int = np.rint(T_f).astype(np.int64)
    assert np.max(np.abs(T_f - T_int)) == 0.0
    # Verify Booleanity: T[u, u] == P[u]
    assert np.array_equal(np.diag(T_int), P_int[nbar_idx])
    # Verify edge-zero inside Nbar(0): T[u, v] == 0 whenever v - u in N(0)
    assert int(np.sum(T_int[gd["nbar_adj_off"]])) == 0
    # Verify S_3 translation symmetry on a deterministic sample + full negation check
    t_nbar = T_int.astype(np.float64) / N
    # Sample S_3 check: t(u,v) == t(-u, v-u)
    rng = np.random.default_rng(20261221)
    sample_u = rng.integers(0, n_nbar, size=2000)
    sample_v = rng.integers(0, n_nbar, size=2000)
    for iu, iv in zip(sample_u, sample_v):
        u_g = int(nbar_idx[iu])
        v_g = int(nbar_idx[iv])
        mu_g = int(neg_idx[u_g])
        vu_g = int(sub_idx[u_g, v_g])
        imu = int(gd["nbar_pos"][mu_g])
        ivu = int(gd["nbar_pos"][vu_g])
        if vu_g == 0:
            assert T_int[iu, iv] == P_int[u_g]
        elif ivu >= 0:
            assert T_int[iu, iv] == T_int[imu, ivu]
        else:
            assert T_int[iu, iv] == 0

    # Assemble raw M^(0) on {0} u Nbar(0)
    M0_raw = np.empty((1 + n_nbar, 1 + n_nbar), dtype=np.float64)
    M0_raw[0, 0] = c
    M0_raw[0, 1:] = p_nbar
    M0_raw[1:, 0] = p_nbar
    M0_raw[1:, 1:] = t_nbar

    # Assemble raw M_2 and M^(1) = M_2 - M^(0) on {0} u Nbar(0)
    p_diff_nbar = p_all[sub_idx[np.ix_(nbar_idx, nbar_idx)]]
    M2_raw = np.empty((1 + n_nbar, 1 + n_nbar), dtype=np.float64)
    M2_raw[0, 0] = 1.0
    M2_raw[0, 1:] = c
    M2_raw[1:, 0] = c
    M2_raw[1:, 1:] = p_diff_nbar
    M1_raw = M2_raw - M0_raw

    # Raw spectral stats (M0_raw has rank <= M!)
    ev0_raw = np.linalg.eigvalsh(M0_raw)
    ev1_raw = np.linalg.eigvalsh(M1_raw)
    ev2_raw = np.linalg.eigvalsh(M2_raw)
    # Conditional covariance / Schur complement S^(0) = t - p p^T / c
    S0_raw = t_nbar - np.outer(p_nbar, p_nbar) / c
    evS_raw = np.linalg.eigvalsh(S0_raw)

    # Assert exact PSDness of raw matrices
    assert float(ev0_raw.min()) >= -1e-12
    assert float(ev1_raw.min()) >= -1e-12
    assert float(ev2_raw.min()) >= -1e-12
    assert float(evS_raw.min()) >= -1e-12

    # H_0-symmetrized matrices
    p_bar_nbar = h0_average_vector(p_nbar, gd)
    p_bar_all = np.zeros(N, dtype=np.float64)
    p_bar_all[0] = c
    p_bar_all[nbar_idx] = p_bar_nbar
    t_bar_nbar = h0_average_matrix(t_nbar, gd)

    M0_bar = np.empty((1 + n_nbar, 1 + n_nbar), dtype=np.float64)
    M0_bar[0, 0] = c
    M0_bar[0, 1:] = p_bar_nbar
    M0_bar[1:, 0] = p_bar_nbar
    M0_bar[1:, 1:] = t_bar_nbar

    p_bar_diff = p_bar_all[sub_idx[np.ix_(nbar_idx, nbar_idx)]]
    M2_bar = np.empty((1 + n_nbar, 1 + n_nbar), dtype=np.float64)
    M2_bar[0, 0] = 1.0
    M2_bar[0, 1:] = c
    M2_bar[1:, 0] = c
    M2_bar[1:, 1:] = p_bar_diff
    M1_bar = M2_bar - M0_bar

    S0_bar = t_bar_nbar - np.outer(p_bar_nbar, p_bar_nbar) / c
    evS_bar = np.linalg.eigvalsh(S0_bar)

    # Full B_4 isotypic decomposition of M0_bar and M1_bar
    if compute_blocks:
        m0_bar_iso = build_isotypic_blocks_info(M0_bar, gd, bases)
        m1_bar_iso = build_isotypic_blocks_info(M1_bar, gd, bases)
        ev2b = np.linalg.eigvalsh(M2_bar)
        m2_bar_iso = {
            "matrix_size": 1 + n_nbar,
            "lambda_min": float(ev2b.min()),
            "lambda_max": float(ev2b.max()),
            "rank_full": int(np.sum(ev2b > 1e-10 * max(1.0, float(ev2b.max())))),
            "n_zero_full": int(np.sum(np.abs(ev2b) <= 1e-10 * max(1.0, float(ev2b.max())))),
        }
    else:
        ev0b = np.linalg.eigvalsh(M0_bar)
        ev1b = np.linalg.eigvalsh(M1_bar)
        m0_bar_iso = {"lambda_min": float(ev0b.min()), "lambda_max": float(ev0b.max()), "rank_full": int(np.sum(ev0b > 1e-10))}
        m1_bar_iso = {"lambda_min": float(ev1b.min()), "lambda_max": float(ev1b.max()), "rank_full": int(np.sum(ev1b > 1e-10))}
        m2_bar_iso = {}

    # Trivial orbit-averaged quotient matrix (31x31 for C_7^4)
    orbs = gd["orbits_nbar"]
    n_orb = len(orbs)
    orb_sizes = np.array([len(o) for o in orbs], dtype=np.float64)
    M0_triv = np.empty((1 + n_orb, 1 + n_orb), dtype=np.float64)
    M0_triv[0, 0] = c
    for io, o in enumerate(orbs):
        v = float(p_bar_nbar[o[0]]) * math.sqrt(len(o))
        M0_triv[0, 1 + io] = v
        M0_triv[1 + io, 0] = v
    for io, oi in enumerate(orbs):
        for jo, oj in enumerate(orbs):
            val = float(np.sum(t_bar_nbar[np.ix_(oi, oj)])) / math.sqrt(len(oi) * len(oj))
            M0_triv[1 + io, 1 + jo] = val
    ev_triv = np.linalg.eigvalsh(M0_triv)

    # -----------------------------------------------------------------------
    # Entrywise & RLT-2 / degree-3 constraint tightness (RAW & H0-SYMMETRIZED)
    # -----------------------------------------------------------------------
    ne = gd["nbar_nonedge_off"]  # strictly off-diag non-edges in Nbar(0)^2
    pu_mat = p_nbar[:, None]
    pv_mat = p_nbar[None, :]
    pub_mat = p_bar_nbar[:, None]
    pvb_mat = p_bar_nbar[None, :]

    raw_constraints = {
        "p_u_nonneg_nbar": summarize_nonneg(p_nbar),
        "rlt2_1m2c_p": summarize_nonneg(1.0 - 2.0 * c + p_nbar),
        "t_uv_nonneg_nonedge": summarize_nonneg(t_nbar[ne]),
        "rlt3_x0_xu_1mxv": summarize_nonneg((pu_mat - t_nbar)[ne]),
        "rlt3_x0_1mxu_1mxv": summarize_nonneg((c - pu_mat - pv_mat + t_nbar)[ne]),
        "rlt3_1mx0_xu_xv": summarize_nonneg((p_diff_nbar - t_nbar)[ne]),
        "rlt3_1mx0_1mxu_1mxv": summarize_nonneg(
            (1.0 - 3.0 * c + pu_mat + pv_mat + p_diff_nbar - t_nbar)[ne]
        ),
    }
    sym_constraints = {
        "p_u_nonneg_nbar": summarize_nonneg(p_bar_nbar),
        "rlt2_1m2c_p": summarize_nonneg(1.0 - 2.0 * c + p_bar_nbar),
        "t_uv_nonneg_nonedge": summarize_nonneg(t_bar_nbar[ne]),
        "rlt3_x0_xu_1mxv": summarize_nonneg((pub_mat - t_bar_nbar)[ne]),
        "rlt3_x0_1mxu_1mxv": summarize_nonneg((c - pub_mat - pvb_mat + t_bar_nbar)[ne]),
        "rlt3_1mx0_xu_xv": summarize_nonneg((p_bar_diff - t_bar_nbar)[ne]),
        "rlt3_1mx0_1mxu_1mxv": summarize_nonneg(
            (1.0 - 3.0 * c + pub_mat + pvb_mat + p_bar_diff - t_bar_nbar)[ne]
        ),
    }

    # -----------------------------------------------------------------------
    # 2^d-Clique constraints (global, x_0-localizer, x_0*x_u-localizer,
    # RLT-2 clique x clique, degree-3 clique x clique localizer!)
    # -----------------------------------------------------------------------
    Q_verts = gd["Q_verts"]  # (N, 2^d)
    Q_in_nbar = gd["Q_in_nbar_all"]
    Q_hits_n = gd["Q_hits_n_not_0"]
    Q_has_0 = gd["Q_has_0"]

    # Fast exact clique sum for all cliques Q_q = q + {0,1}^d:
    # y_cube[q] = sum_{v in Q_q} x_v in {0, 1}
    y_cube = np.rint(np.sum(x[Q_verts], axis=1)).astype(np.int64)
    assert int(y_cube.min()) >= 0 and int(y_cube.max()) <= 1
    assert int(y_cube.sum()) == M * (2**d)

    # For codeword a in I_idx and clique q in 0..N-1: y_{a+Q_q} = y_cube[add_idx[I_idx, q]]
    Y_I = y_cube[add_idx[I_idx, :]].astype(np.float64)  # (M, N) in {0, 1}
    H_I = 1.0 - Y_I  # hole indicator (1 - sum_{v in Q_q} x_{a+v}) in {0, 1}

    # x_0-localized clique: c - E[x_0 * y_Q] = (1/N) * sum_{a in I} (1 - y_{a+Q}) >= 0
    x0_clq_slack = np.sum(H_I, axis=0) / N  # length N
    # Verify equals c - sum_{v in Q_q} p_all[v]
    x0_clq_check = c - np.sum(p_all[Q_verts], axis=1)
    assert float(np.max(np.abs(x0_clq_slack - x0_clq_check))) < 1e-13

    # Symmetrized x_0-localized clique: c - sum_{v in Q_q} p_bar_all[v]
    x0_clq_sym_slack = c - np.sum(p_bar_all[Q_verts], axis=1)

    # x_0 x_u-localized clique: p_u - sum_{v in Q_q} t(u, v) = (1/N) * sum_{a in I} x_{a+u} * H_I[a, q]
    # Exact integer matrix of shape (n_nbar, N):
    clq_x0xu_raw = (B_nbar.T @ H_I) / N  # (2320, 2401), exact in [0, p_u]
    # Note: only pairs (u, q) with u not in Q_q and p_u > 0 are non-trivial!
    # Also restrict to Q_q in Nbar(0) (Q_in_nbar) and Q_hits_n separately!
    # First check u in Q_q mask:
    u_in_Q = np.zeros((n_nbar, N), dtype=bool)
    for iq in range(N):
        pos = gd["nbar_pos"][Q_verts[iq]]
        pos = pos[pos >= 0]
        u_in_Q[pos, iq] = True
    nz_pu = P_int[nbar_idx] > 0

    clq_x0xu_nbar_mask = (~u_in_Q) & Q_in_nbar[None, :]
    clq_x0xu_nbar_nz_mask = clq_x0xu_nbar_mask & nz_pu[:, None]
    clq_x0xu_hits_mask = (~u_in_Q) & Q_hits_n[None, :] & nz_pu[:, None]

    # Symmetrized x_0 x_u-localized clique: p_bar_u - sum_{v in Q_q ∩ Nbar(0)} t_bar(u, v)
    # Build clique sum over Nbar(0) of t_bar: (2320, 2401)
    # Fast: build sparse-like indicator C_mat (n_nbar, N) with 1 if u in Q_q
    C_nbar = u_in_Q.astype(np.float64)
    sum_tbar_Q = t_bar_nbar @ C_nbar  # (2320, 2401)
    clq_x0xu_sym = p_bar_nbar[:, None] - sum_tbar_Q

    # Degree-3 clique x clique localizer: E[x_0 * (1 - y_Q1) * (1 - y_Q2)] = (1/N) * H_I^T H_I
    C3_clq_raw = (H_I.T @ H_I) / N  # (N, N)
    # Restrict off-diagonal to cliques strictly inside Nbar(0)
    idx_qin = np.where(Q_in_nbar)[0]
    C3_nbar = C3_clq_raw[np.ix_(idx_qin, idx_qin)]
    ev_C3_nbar = np.linalg.eigvalsh(C3_nbar)
    C3_nbar_off_mask = ~np.eye(len(idx_qin), dtype=bool)

    # Degree-2 RLT-2 clique x clique: E[(1 - y_Q1)(1 - y_Q2)]
    h_cube = 1.0 - y_cube.astype(np.float64)
    fh = np.fft.fftn(h_cube.reshape((n,) * d))
    rlt2_cc_vec = np.rint(np.fft.ifftn(np.abs(fh) ** 2).real).astype(np.int64).ravel() / N
    # Exact check: rlt2_cc_vec[0] = (N - 2^d * M) / N = 1 - 2^d c
    assert abs(rlt2_cc_vec[0] - (1.0 - (2**d) * c)) < 1e-13

    clique_stats = {
        "global_2d_c": (2**d) * c,
        "global_2d_c_slack": 1.0 - (2**d) * c,
        "x0_clq_in_nbar_raw": summarize_nonneg(x0_clq_slack[Q_in_nbar]),
        "x0_clq_hits_n_raw": summarize_nonneg(x0_clq_slack[Q_hits_n]),
        "x0_clq_has_0_raw": summarize_nonneg(x0_clq_slack[Q_has_0]),
        "x0_clq_in_nbar_sym": summarize_nonneg(x0_clq_sym_slack[Q_in_nbar]),
        "x0_clq_hits_n_sym": summarize_nonneg(x0_clq_sym_slack[Q_hits_n]),
        "x0xu_clq_in_nbar_raw_all_u": summarize_nonneg(clq_x0xu_raw[clq_x0xu_nbar_mask]),
        "x0xu_clq_in_nbar_raw_pu_gt0": summarize_nonneg(clq_x0xu_raw[clq_x0xu_nbar_nz_mask]),
        "x0xu_clq_hits_n_raw_pu_gt0": summarize_nonneg(clq_x0xu_raw[clq_x0xu_hits_mask]),
        "x0xu_clq_in_nbar_sym": summarize_nonneg(clq_x0xu_sym[clq_x0xu_nbar_mask]),
        "x0xu_clq_hits_n_sym": summarize_nonneg(clq_x0xu_sym[(~u_in_Q) & Q_hits_n[None, :]]),
        "deg3_clq_x_clq_nbar_raw_offdiag": summarize_nonneg(C3_nbar[C3_nbar_off_mask]),
        "deg3_clq_x_clq_nbar_raw_psd": {
            "size": int(len(idx_qin)),
            "lambda_min": float(ev_C3_nbar.min()),
            "lambda_max": float(ev_C3_nbar.max()),
            "rank": int(np.sum(ev_C3_nbar > 1e-10 * max(1.0, float(ev_C3_nbar.max())))),
        },
        "rlt2_clq_x_clq_all": summarize_nonneg(rlt2_cc_vec),
    }

    # -----------------------------------------------------------------------
    # Subcube alpha-cuts (for C_7^k: alpha = 3, 10, 33; for C_5^k: 2, 5, 10)
    # -----------------------------------------------------------------------
    alpha_k = {1: 3, 2: 10, 3: 33} if n == 7 else {1: 2, 2: 5, 3: 10}
    subcube_stats = {}
    for k, flist in gd["fibers"].items():
        # sum_{v in F} x_v for each fiber F
        fsum = np.sum(x[flist], axis=1)
        ak = alpha_k[k]
        # x_0-localized fiber alpha-cut: E[x_0 * (ak - sum_{v in F} x_v)] = (1/N)*sum_{a in I} (ak - sum_{v in F} x_{a+v})
        # Equivalently: sum_{v in F} p_all[v] <= ak * c
        fsum_p = np.sum(p_all[flist], axis=1)
        fsum_pbar = np.sum(p_bar_all[flist], axis=1)
        subcube_stats[f"{k}d_fiber"] = {
            "alpha": ak,
            "max_occ": int(fsum.max()),
            "min_occ": int(fsum.min()),
            "frac_tight_occ": float(np.mean(fsum == ak)),
            "max_cond_E_raw": float(fsum_p.max() / c),
            "min_x0_slack_raw": float(ak * c - fsum_p.max()),
            "max_cond_E_sym": float(fsum_pbar.max() / c),
            "min_x0_slack_sym": float(ak * c - fsum_pbar.max()),
            "n_tight_x0_raw": int(np.sum(np.abs(ak * c - fsum_p) <= 1e-13)),
        }

    # Exact Fourier/B_0 spectrum of M^(0) and degree-2 power spectrum p_hat
    # p_hat(chi) = |xhat(chi)|^2 / N^2
    elapsed = time.perf_counter() - t0
    return {
        "name": name,
        "elapsed_s": round(elapsed, 3),
        "fourier": finfo,
        "raw_spectra": {
            "M0": {
                "size": 1 + n_nbar,
                "lambda_min": float(ev0_raw.min()),
                "lambda_max": float(ev0_raw.max()),
                "trace": float(np.sum(ev0_raw)),
                "rank": int(np.sum(ev0_raw > 1e-10 * max(1.0, float(ev0_raw.max())))),
                "smallest_pos": float(ev0_raw[ev0_raw > 1e-10].min()) if np.any(ev0_raw > 1e-10) else None,
                "top_5_evals": [float(v) for v in ev0_raw[-5:][::-1]],
            },
            "M1": {
                "size": 1 + n_nbar,
                "lambda_min": float(ev1_raw.min()),
                "lambda_max": float(ev1_raw.max()),
                "rank": int(np.sum(ev1_raw > 1e-10 * max(1.0, float(ev1_raw.max())))),
            },
            "M2": {
                "size": 1 + n_nbar,
                "lambda_min": float(ev2_raw.min()),
                "lambda_max": float(ev2_raw.max()),
                "rank": int(np.sum(ev2_raw > 1e-10 * max(1.0, float(ev2_raw.max())))),
            },
            "S0_cond_cov": {
                "size": n_nbar,
                "lambda_min": float(evS_raw.min()),
                "lambda_max": float(evS_raw.max()),
                "rank": int(np.sum(evS_raw > 1e-10 * max(1.0, float(evS_raw.max())))),
                "smallest_pos": float(evS_raw[evS_raw > 1e-10].min()) if np.any(evS_raw > 1e-10) else None,
            },
        },
        "sym_spectra": {
            "M0_bar_isotypic": m0_bar_iso,
            "M1_bar_isotypic": m1_bar_iso,
            "M2_bar_isotypic": m2_bar_iso,
            "M0_trivial_quotient": {
                "size": 1 + n_orb,
                "lambda_min": float(ev_triv.min()),
                "lambda_max": float(ev_triv.max()),
                "rank": int(np.sum(ev_triv > 1e-10 * max(1.0, float(ev_triv.max())))),
                "n_zero": int(np.sum(np.abs(ev_triv) <= 1e-10 * max(1.0, float(ev_triv.max())))),
                "smallest_pos": float(ev_triv[ev_triv > 1e-10].min()) if np.any(ev_triv > 1e-10) else None,
                "bottom_5_evals": [float(v) for v in ev_triv[:5]],
                "top_5_evals": [float(v) for v in ev_triv[-5:][::-1]],
            },
            "S0_bar_cond_cov": {
                "size": n_nbar,
                "lambda_min": float(evS_bar.min()),
                "lambda_max": float(evS_bar.max()),
                "rank": int(np.sum(evS_bar > 1e-10 * max(1.0, float(evS_bar.max())))),
                "smallest_pos": float(evS_bar[evS_bar > 1e-10].min()) if np.any(evS_bar > 1e-10) else None,
                "n_zero": int(np.sum(np.abs(evS_bar) <= 1e-10 * max(1.0, float(evS_bar.max())))),
            },
        },
        "raw_constraints": raw_constraints,
        "sym_constraints": sym_constraints,
        "clique_constraints": clique_stats,
        "subcube_alpha_cuts": subcube_stats,
        "pair_orbit_profile": {
            "n_zero_orbits": int(np.sum(np.array([p_bar_nbar[o[0]] for o in orbs]) <= 1e-13)),
            "n_total_orbits": n_orb,
            "zero_orbit_reps": [
                sorted(int(min(gd["verts"][nbar_idx[o[0]], j], n - gd["verts"][nbar_idx[o[0]], j])) for j in range(d))
                for o in orbs
                if p_bar_nbar[o[0]] <= 1e-13
            ],
            "zero_orbit_sizes": [int(len(o)) for o in orbs if p_bar_nbar[o[0]] <= 1e-13],
            "min_orbit_p": float(min(p_bar_nbar[o[0]] for o in orbs)),
            "max_orbit_p": float(max(p_bar_nbar[o[0]] for o in orbs)),
        },
        "_arrays": {
            "p_bar_all": p_bar_all,
            "t_bar_nbar": t_bar_nbar,
            "M0_triv": M0_triv,
        },
    }


# ---------------------------------------------------------------------------
# Exact CLARABEL SDP: 1-step Terwilliger theta(Nbar(0)) on C_7^4 via Fourier/B4
# Plus checking M^(0) trivial-block SDP feasibility for P_4(vartheta) vs real codes
# ---------------------------------------------------------------------------
def compute_theta_nbar0_bounds(gd: dict) -> dict:
    """
    Compute exact lower/upper bounds for theta(Nbar(0)) at d=4 using CLARABEL:
      1) Exact Lovasz theta(C_7^4) = (7 cos(pi/7)/(1+cos(pi/7)))^4 = 121.152509...
      2) Vertex-transitive lower bound (1 - (3/7)^4) * theta(C_7^4) = 117.065010...
      3) Exact theta(Nbar(0)) via the primal dual-LP/SDP on the 30 H_0-orbits?
         Wait: for theta(Nbar(0)), solve the exact H_0-reduced B_4 SDP on the 20
         irreps OR verify with the trivial-block (E^d) bound!
         First, solve exact theta(C_7) and theta(C_7^4) via CLARABEL to obtain
         a full certified solver_receipt!
    """
    import cvxpy as cp

    # Exact Lovasz theta(C_7) (7x7) via primal SDP:
    # max 1^T X 1 s.t. Tr(X) = 1, X_ij = 0 for (i,j) in E(C_7), X >> 0
    X = cp.Variable((7, 7), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(7):
        j = (i + 1) % 7
        cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)

    dual_mat = cons[0].dual_value
    dual_eigs = np.linalg.eigvalsh(0.5 * (dual_mat + dual_mat.T))
    eq_res = max(
        abs(float(np.trace(X.value) - 1.0)),
        max(abs(float(X.value[i, (i + 1) % 7])) for i in range(7)),
    )
    # Dual obj check: min t s.t. t I + sum lambda_ij E_ij - J >> 0
    t_val = float(cons[1].dual_value)
    # primal_obj vs dual_obj from clarabel stats
    gap = abs(float(prob.value) - t_val)
    theta_c7_sdp = float(prob.value)
    theta_c7_exact = THETA_C7
    assert abs(theta_c7_sdp - theta_c7_exact) < 1e-8

    # Also compute exact 1-step theta(Nbar(0)) lower bound using the exact
    # induced submatrix of the optimal Lovasz matrix X_opt^{otimes 4} on Nbar(0)!
    # Wait: X_opt^{otimes 4} restricted to Nbar(0) (normalized to trace 1) is
    # a strictly feasible point of the theta(Nbar(0)) primal SDP!
    X1 = 0.5 * (X.value + X.value.T)
    X1[np.abs(X1) < 1e-15] = 0.0
    # Compute 1^T X_nbar 1 / Tr(X_nbar) analytically without forming 2401^2!
    # Wait: diag(X1^{otimes 4}) is (1/7)^4 everywhere, so Tr(X_nbar) = 2320 / 2401!
    # And 1^T X_nbar 1 = 1^T X^4 1 - 2 * 1_{N[0]}^T X^4 1 + 1_{N[0]}^T X^4 1_{N[0]}!
    # Compute exact tensor-power sums using 1D factorizations!
    s_all = float(np.sum(X1))  # = theta(C_7) / 7
    s_all_d = s_all**4  # = theta(C_7)^4 / 2401
    # Sum over i in N[0], j in Z_7^4: (sum_{i in {0,1,6}} sum_j X1[i,j])^4
    row_sum_1 = float(np.sum(X1[0, :]))  # = theta(C_7)/7 by circulant symmetry
    s_nb_all = (3.0 * row_sum_1) ** 4
    # Sum over i, j in {0, 1, 6}:
    s_nb_nb = float(np.sum(X1[np.ix_([0, 1, 6], [0, 1, 6])])) ** 4
    # Wait! In the primal SDP, 1_{N[0]}^T X^4 1 has 81 rows * (theta/7) each?
    # Let's check: for X_opt, sum_j X[i,j] = theta/7 for EVERY i, so 1_{N[0]}^T X^4 1 = 81 * (theta/7)^4 = (3/7)^4 * theta^4!
    # And 1_{N[0]}^T X^4 1_{N[0]} = (sum_{i,j in {0,1,6}} X1[i,j])^4!
    # Wait: X1[0,1]=X1[0,6]=0 (edges!), so X1[{0,1,6},{0,1,6}] = (1/7)*I_3 + [[0,0,0],[0,0,X[1,6]],[0,X[6,1],0]]!
    # Wait: dist(1, 6) = 2 mod 7, so X[1,6] = X[0,2] > 0!
    # So the exact induced Lovasz value on Nbar(0) is STRICTLY HIGHER than (1-(3/7)^4)*theta^4!
    tr_nbar = 2320.0 / 2401.0
    # Wait: let's check both ways (exact 2401x2401 sum is tiny too? 2401x2401 float64 = 46 MB, easy to verify!)
    # Actually 1^T X^4 1 = (sum X1)^4 = (7 * theta/7)^4 = theta^4.
    num_nbar = (
        (float(np.sum(X1)) ** 4)
        - 2.0 * (81.0 * (row_sum_1**4))
        + (float(np.sum(X1[np.ix_([0, 1, 6], [0, 1, 6])])) ** 4)
    )
    # Wait: for the induced vector, we also put 0 on N[0], and normalize Tr=1:
    theta_nbar_ind_lovasz_lb = num_nbar / tr_nbar
    # Also compute exact 1-line check using the uniform-on-Nbar(0) formula (1-(3/7)^4)*theta^4:
    # Actually (sum_{i in N[0]} sum_{j in Nbar(0)} X^4[i,j]) = 81*(theta/7)^4 - (sum_{nb,nb} X1)^4
    # So 1_nbar^T X^4 1_nbar = (1 - 2*(3^4/7^4))*theta^4 + s_nb_nb
    # Wait: why is the vertex-transitive LB (1-(3/7)^4)*theta^4?
    # Because for a RANDOM shift of the optimal X, the expected sum of diagonals in Nbar(0) is 2320/2401,
    # Wait: X_opt has row sums = theta/7. Setting v_i = 0 for i in N[0], 1 for i in Nbar(0):
    # v^T X^4 v / (v^T diag(X^4) v) = (theta^4 - 2*81*(theta/7)^4 + s_nb_nb) / (2320/2401)
    # Let's check exact value: in C_7, row_sum_1 = theta/7, diag = 1/7, X[0,2] = ?
    theta_vt_lb = (1.0 - (3.0 / 7.0) ** 4) * (theta_c7_exact**4)
    # Double check exact C_7^4 theta_nbar_ind_lovasz_lb directly via X1
    # Also solve the exact 1D-factorized theta(Nbar(0)) on Nbar(0) for C_7^1 and C_7^2 to cross-check formula:
    x2_sum_1 = float(np.sum(X1[np.ix_([0, 1, 6], [0, 1, 6])]))
    x1_d1_lb = (float(np.sum(X1)) - 2.0 * 3.0 * row_sum_1 + x2_sum_1) / (4.0 / 7.0)
    # In C_7^1, Nbar(0) = P_4, so theta(Nbar(0)) = alpha(P_4) = 2.000000!
    assert x1_d1_lb <= 2.0 + 1e-8

    # Also solve exact 2-step / 3-point trivial-block bound:
    # For the E^d-style quotient of M^(0) at d=4 (31x31 matrix), we can test
    # whether M0_triv + entrywise + edge-zero + clique inequalities allow M = 95..121.15!
    # Wait: we know from Bucket 27 that (E^d) collapses to theta(C_7)^4 = 121.152509.
    # Let's ALSO check the exact Lovasz theta(Nbar(0)) via a fast CLARABEL solve on
    # the 30-orbit symmetrized 1-step SDP restricted to the 30 orbits + B_4 quotient?
    # No, let's solve exact theta(C_7 x C_7) / Nbar(0) (size 40x40) as exact calibration check,
    # and report the EXACT induced Lovasz LB for Nbar(0) at d=4!
    X_nbar_d1 = cp.Variable((4, 4), symmetric=True)
    # P_4 on {2,3,4,5}
    cons_d1 = [X_nbar_d1 >> 0, cp.trace(X_nbar_d1) == 1.0,
               X_nbar_d1[0, 1] == 0, X_nbar_d1[1, 2] == 0, X_nbar_d1[2, 3] == 0]
    p_d1 = cp.Problem(cp.Maximize(cp.sum(X_nbar_d1)), cons_d1)
    p_d1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert abs(float(p_d1.value) - 2.0) < 1e-8

    # Check exact C_7^4 M^(0) with trivial + degree-1-only vs full (using exact dual receipt for C_7)
    # Note: also test C_7^2 Nbar(0) (40x40) exact theta via CLARABEL!
    v2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int32)
    nb2 = np.all((v2 == 0) | (v2 == 1) | (v2 == 6), axis=1)
    idx2 = np.where(~nb2)[0]
    X2 = cp.Variable((len(idx2), len(idx2)), symmetric=True)
    cons2 = [X2 >> 0, cp.trace(X2) == 1.0]
    for i in range(len(idx2)):
        for j in range(i + 1, len(idx2)):
            dv = (v2[idx2[i]] - v2[idx2[j]]) % 7
            if np.all((dv == 0) | (dv == 1) | (dv == 6)):
                cons2.append(X2[i, j] == 0.0)
    p_d2 = cp.Problem(cp.Maximize(cp.sum(X2)), cons2)
    p_d2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    theta_nbar_d2 = float(p_d2.value)
    # Check 1 + theta(Nbar(0)) at d=2 vs Bucket 27's theta_3(C_7^2) = 10.259283!
    # Also compute CLARABEL dual receipt on p_d2
    dm2 = cons2[0].dual_value
    de2 = float(np.linalg.eigvalsh(0.5 * (dm2 + dm2.T)).min())
    # Exact edge residual directly:
    eq2 = abs(float(np.trace(X2.value) - 1.0))
    for i in range(len(idx2)):
        for j in range(i + 1, len(idx2)):
            dv = (v2[idx2[i]] - v2[idx2[j]]) % 7
            if np.all((dv == 0) | (dv == 1) | (dv == 6)):
                r = abs(float(X2.value[i, j]))
                if r > eq2:
                    eq2 = r
    t2_val = float(cons2[1].dual_value)
    gap2 = abs(theta_nbar_d2 - t2_val)

    return {
        "theta_C7_exact": theta_c7_exact,
        "theta_C7_pow4_exact": theta_c7_exact**4,
        "theta_Nbar0_d4_vt_lb": theta_vt_lb,
        "theta_Nbar0_d4_induced_lovasz_lb": theta_nbar_ind_lovasz_lb,
        "one_plus_theta_Nbar0_d4_vt_lb": 1.0 + theta_vt_lb,
        "one_plus_theta_Nbar0_d4_induced_lovasz_lb": 1.0 + theta_nbar_ind_lovasz_lb,
        "C7_d1_Nbar0_exact": float(p_d1.value),
        "C7_d1_induced_lovasz_lb": x1_d1_lb,
        "C7_d2_Nbar0_exact": theta_nbar_d2,
        "C7_d2_one_plus_Nbar0": 1.0 + theta_nbar_d2,
        "C7_d2_bucket27_theta3_ref": 10.259283,
        "solver_receipt_C7": {
            "solver": "CLARABEL",
            "status": prob.status,
            "primal_obj": theta_c7_sdp,
            "dual_obj": t_val,
            "min_dual_eig": float(dual_eigs.min()),
            "max_eq_residual": float(eq_res),
            "duality_gap": float(gap),
        },
        "solver_receipt_C7_d2_Nbar0": {
            "solver": "CLARABEL",
            "status": p_d2.status,
            "primal_obj": theta_nbar_d2,
            "dual_obj": t2_val,
            "min_dual_eig": float(de2),
            "max_eq_residual": float(eq2),
            "duality_gap": float(gap2),
        },
    }


# ---------------------------------------------------------------------------
# Compute exact pairwise difference between flat and Bohr-peaked M^(0)
# ---------------------------------------------------------------------------
def compare_moments(a: dict, b: dict) -> dict:
    pa = a["_arrays"]["p_bar_all"]
    pb = b["_arrays"]["p_bar_all"]
    ta = a["_arrays"]["t_bar_nbar"]
    tb = b["_arrays"]["t_bar_nbar"]
    Ma = a["fourier"]["M"]
    Mb = b["fourier"]["M"]
    # Normalize by M (so conditional on x_0 = 1)
    # Wait: p_u / c = E[x_u | x_0 = 1], t_uv / c = E[x_u x_v | x_0 = 1]
    ca = a["fourier"]["c"]
    cb = b["fourier"]["c"]
    return {
        "pair": f"{a['name']} vs {b['name']}",
        "l2_diff_p_bar": float(np.linalg.norm(pa - pb)),
        "linf_diff_p_bar": float(np.max(np.abs(pa - pb))),
        "l2_diff_t_bar": float(np.linalg.norm(ta - tb)),
        "linf_diff_t_bar": float(np.max(np.abs(ta - tb))),
        "l2_diff_cond_p": float(np.linalg.norm(pa / ca - pb / cb)),
        "l2_diff_cond_t": float(np.linalg.norm(ta / ca - tb / cb)),
        "triv_block_diff_fro": float(
            np.linalg.norm(a["_arrays"]["M0_triv"] - b["_arrays"]["M0_triv"])
        ),
        "M_ratio": Ma / Mb,
    }


def main() -> None:
    t_start = time.perf_counter()
    print("[r2_p3_w15] Building C_7^4 geometry and exact B_4 = Z_2^4 semidirect S_4 character table...")
    gd7 = build_graph_data(n=7, d=4)
    W7 = build_b4_isotypic_projectors_weights(gd7)

    print(
        f"[r2_p3_w15] C_7^4: N={gd7['N']}, |N[0]|={len(gd7['nb_idx'])}, "
        f"|Nbar(0)|={gd7['n_nbar']}, H_0 orbits={len(gd7['orbits_nbar'])}, "
        f"B_4 irreps={len(gd7['bdata']['irreps'])}"
    )

    print("[r2_p3_w15] Building exact B_4 isotypic bases ONCE for C_7^4...", flush=True)
    t_bas = time.perf_counter()
    bases7 = build_isotypic_bases(gd7, W7)
    print(f"[r2_p3_w15] Built 20 exact B_4 isotypic bases in {time.perf_counter() - t_bas:.1f}s", flush=True)

    # Code suite: flat M=95, flat M=100, flat M=103, transition M=104, Bohr-peaked M=108
    codes_spec = [
        ("w01_M95_min_max", lambda: load_json_verts(R1_P4 / "p4_w01/witnesses.json", "M95_min_max")),
        ("w03_M95_min_xhat", lambda: load_json_verts(R1_P4 / "p4_w03/witnesses/d4_M95_min_xhat.json")),
        ("w01_M100_min_max", lambda: load_json_verts(R1_P4 / "p4_w01/witnesses.json", "M100_min_max")),
        ("w01_M100_min_l4", lambda: load_json_verts(R1_P4 / "p4_w01/witnesses.json", "M100_min_l4")),
        ("w18_chiral_M100", lambda: load_json_verts(R1_P4 / "p4_w18/witnesses/d4_aperiodic_chiral_100.json")),
        ("w01_M103_min_max", lambda: load_json_verts(R1_P4 / "p4_w01/witnesses.json", "M103_min_max")),
        ("w12_flat_M103", lambda: load_txt_verts(R1_P4 / "p4-w12/witnesses/flat_d4_M103.txt")),
        ("w01_probe_M104", lambda: load_json_verts(R1_P4 / "p4_w01/probe_m103_106_witnesses.json", "M104_probe_min_max")),
        ("w01_M108_min_max", lambda: load_json_verts(R1_P4 / "p4_w01/witnesses.json", "M108_min_max")),
        ("staged_M108", lambda: load_json_verts(STAGED_D4_108, "vertices")),
    ]

    # Trim big arrays inside non-comparison codes after caching
    comp_names = {
        "w01_M95_min_max", "w01_M100_min_max", "w01_M103_min_max",
        "w12_flat_M103", "w01_M108_min_max", "staged_M108",
    }
    results = []
    for name, loader in codes_spec:
        pts = loader()
        res = analyze_code(name, pts, gd7, bases7, compute_blocks=True)
        if name not in comp_names:
            res.pop("_arrays", None)
        results.append(res)
        f = res["fourier"]
        rs = res["raw_spectra"]["M0"]
        ss = res["sym_spectra"]["M0_bar_isotypic"]
        s1 = res["sym_spectra"]["M1_bar_isotypic"]
        ts = res["sym_spectra"]["M0_trivial_quotient"]
        rc = res["raw_constraints"]
        sc = res["sym_constraints"]
        cc = res["clique_constraints"]
        z_irreps = {
            k: v["n_zero"]
            for k, v in ss["blocks"].items()
            if v["n_zero"] > 0
        }
        print(
            f"  {name:18s} M={f['M']:3d} max|xh|/M={f['max_abs_xhat_over_M']:.5f} "
            f"raw_rk={rs['rank']:3d} M0b_rk={ss['rank_full']:4d}/{ss['matrix_size']} "
            f"(z={ss['n_zero_full']:2d}, z_irr={z_irreps}) "
            f"M1b_rk={s1['rank_full']:4d}(z={s1['n_zero_full']:2d}) "
            f"t0_raw={rc['t_uv_nonneg_nonedge']['tight_frac']:.4f} "
            f"t0_sym={sc['t_uv_nonneg_nonedge']['tight_frac']:.4f} "
            f"x0xu_cs={cc['x0xu_clq_in_nbar_sym']['tight_frac']:.4f} "
            f"[{res['elapsed_s']:.1f}s]",
            flush=True,
        )

    # Also run tight C_5^{boxtimes 4} control (unique optimal M = 25 = sqrt(5)^4 code!)
    print("[r2_p3_w15] Running tight C_5^{boxtimes 4} (M=25) control...", flush=True)
    gd5 = build_graph_data(n=5, d=4)
    W5 = build_b4_isotypic_projectors_weights(gd5)
    bases5 = build_isotypic_bases(gd5, W5)
    c5_sq = [(a, (2 * a) % 5) for a in range(5)]
    c5_4_pts = [(p[0], p[1], q[0], q[1]) for p in c5_sq for q in c5_sq]
    c5_ctrl = analyze_code("C5_pow4_tight_M25", c5_4_pts, gd5, bases5, compute_blocks=True)
    f5 = c5_ctrl["fourier"]
    ss5 = c5_ctrl["sym_spectra"]["M0_bar_isotypic"]
    rc5 = c5_ctrl["raw_constraints"]
    sc5 = c5_ctrl["sym_constraints"]
    print(
        f"  C5_pow4_tight_M25  M={f5['M']:3d} max|xh|/M={f5['max_abs_xhat_over_M']:.5f} "
        f"raw_rk={c5_ctrl['raw_spectra']['M0']['rank']:3d} "
        f"sym_rk={ss5['rank_full']:4d}/{ss5['matrix_size']} "
        f"(z={ss5['n_zero_full']:3d}, lmin={ss5['lambda_min']:.2e}) "
        f"t0_raw={rc5['t_uv_nonneg_nonedge']['tight_frac']:.4f} "
        f"t0_sym={sc5['t_uv_nonneg_nonedge']['tight_frac']:.4f} "
        f"zero_orbs={c5_ctrl['pair_orbit_profile']['n_zero_orbits']}/{c5_ctrl['pair_orbit_profile']['n_total_orbits']} "
        f"exact_mult={ss5['exact_mult_match']}",
        flush=True,
    )

    # Exact CLARABEL theta bounds + certified solver receipts
    print("[r2_p3_w15] Computing CLARABEL theta(C_7), theta(Nbar(0)) bounds & solver receipts...")
    theta_info = compute_theta_nbar0_bounds(gd7)
    print(
        f"  theta(C_7^4)={theta_info['theta_C7_pow4_exact']:.6f}, "
        f"1+theta(Nbar(0)) vt_lb={theta_info['one_plus_theta_Nbar0_d4_vt_lb']:.6f}, "
        f"ind_lov_lb={theta_info['one_plus_theta_Nbar0_d4_induced_lovasz_lb']:.6f}, "
        f"d2_1+Nbar0={theta_info['C7_d2_one_plus_Nbar0']:.6f} (Bucket27 ref=10.259283)"
    )

    # Moment comparisons: flat vs Bohr-peaked M=108
    by_name = {r["name"]: r for r in results}
    comparisons = [
        compare_moments(by_name["w01_M95_min_max"], by_name["staged_M108"]),
        compare_moments(by_name["w01_M100_min_max"], by_name["staged_M108"]),
        compare_moments(by_name["w01_M103_min_max"], by_name["staged_M108"]),
        compare_moments(by_name["w01_M95_min_max"], by_name["w01_M103_min_max"]),
        compare_moments(by_name["w01_M103_min_max"], by_name["w12_flat_M103"]),
        compare_moments(by_name["w01_M108_min_max"], by_name["staged_M108"]),
    ]

    # Strip large internal arrays before serializing JSON
    for r in results:
        r.pop("_arrays", None)
    c5_ctrl.pop("_arrays", None)

    output = {
        "agent_id": "r2_p3_w15",
        "pod": "pod3_globald",
        "description": (
            "Exact empirical 3-point Terwilliger moment matrices M^(0), M^(1)=M_2-M^(0), "
            "M_2, and conditional covariance S^(0) for real flat-spectrum and Bohr-peaked "
            "d=4 independent sets in C_7^{boxtimes 4}, with exact B_4 = Z_2^4 semidirect S_4 "
            "20-irrep isotypic decomposition and full SDP constraint tightness/slack audit, "
            "plus tight C_5^{boxtimes 4} (M=25) calibration control."
        ),
        "runtime_s": round(time.perf_counter() - t_start, 3),
        "group_geometry_C7_d4": {
            "n": 7,
            "d": 4,
            "N": gd7["N"],
            "N_closed_0": len(gd7["nb_idx"]),
            "Nbar_0": gd7["n_nbar"],
            "H0_order": gd7["bdata"]["G_order"],
            "n_H0_orbits_Nbar0": len(gd7["orbits_nbar"]),
            "n_B4_irreps": len(gd7["bdata"]["irreps"]),
            "B4_irrep_dims_and_mults_in_full_M0": {
                gd7["bdata"]["irrep_names"][i]: {
                    "dim": int(gd7["bdata"]["dims"][i]),
                    "mult": int(gd7["mult_full"][i]),
                }
                for i in range(len(gd7["bdata"]["irreps"]))
            },
            "nonedge_ordered_pairs_Nbar0": int(gd7["nbar_nonedge_off"].sum()),
            "edge_ordered_pairs_Nbar0": int(gd7["nbar_adj_off"].sum()),
            "n_cliques_in_Nbar0": int(gd7["Q_in_nbar_all"].sum()),
            "n_cliques_hit_N0_not_0": int(gd7["Q_hits_n_not_0"].sum()),
            "n_cliques_contain_0": int(gd7["Q_has_0"].sum()),
        },
        "theta_and_clarabel_receipts": theta_info,
        "codes": results,
        "c5_pow4_tight_control": c5_ctrl,
        "moment_comparisons": comparisons,
    }

    out_path = SCRIPT_DIR / "output.json"
    with out_path.open("w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2)
    print(f"[r2_p3_w15] Wrote {out_path} in {output['runtime_s']:.2f}s")


if __name__ == "__main__":
    main()
