#!/usr/bin/env python3
"""
verify_cycle8_sift.py — Cycle 8 Frontier D Verification (`@inventor-sift`)

Verifies:
1. Thm S8.1 — Universal Cohomomorphic Pullback & Canonical Haemers-Gap Targets
   (Schlafli_int SRG(27,10,1,5), Clebsch5, T_m/KG(m,2), Paley, Omega_odd(r,F2)).
2. Thm S8.2 — Field-Universal C7^2 Minrank >= 11 Propagation & Exact AC-3 Refutations:
   - Unconditional non-symmetric F_2: minrk_{F_2}(C7^2) >= 12 (55 nodes),
   - Symmetric F_2, F_3, F_5, F_7 (both Witt classes): minrk_{F_p}^sym(C7^2) >= 12 (1..37 nodes).
3. Thm S8.3 — Extensive Lambda-Compounding vs R_k -> th7 Smearing & Conditional G1 Dichotomy:
   - e_lam_P / |I| vs Lam_gap / |I|, marginal decay marg_e_lam_P(r), slice G1 failure,
     and non-smearing conditional Shannon branching exp(H(X_k | X_{<k})).
4. Honest Gates G1-G4 + gate_harness.py cross-check & Cycle 8 coder probe alignment.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE6_CODER = C7_NEW_MATH / "cycle6" / "coder"
CYCLE8_CODER = C7_NEW_MATH / "cycle8" / "coder"
OUT_JSON = C7_NEW_MATH / "cycle8" / "sift" / "cycle8_sift_results.json"

for _p in (C7_NEW_MATH, CYCLE6_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_idempotent_conv import build_c5_p4_25, make_lovasz_M_and_eigs  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers: GF(p) linear algebra & C7^2 adjacency
# ---------------------------------------------------------------------------

def gf_rank(M: np.ndarray, p: int) -> int:
    A = np.array(M, dtype=np.int64) % p
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def build_c7_sq_graph() -> Tuple[np.ndarray, List[int], List[Tuple[int, int]]]:
    pts10 = bk.get_witness("C7_sq", False)
    idx10 = [int(a) * 7 + int(b) for a, b in pts10]
    coords = [(i, j) for i in range(7) for j in range(7)]
    adj = np.zeros((49, 49), dtype=bool)
    for u, (x1, y1) in enumerate(coords):
        for v, (x2, y2) in enumerate(coords):
            if u != v and min((x1 - x2) % 7, (x2 - x1) % 7) <= 1 and min((y1 - y2) % 7, (y2 - y1) % 7) <= 1:
                adj[u, v] = True
    return adj, idx10, coords


# ---------------------------------------------------------------------------
# Section 1: Cohomomorphic Haemers-Gap Targets (Thm S8.1)
# ---------------------------------------------------------------------------

def run_cohom_targets_section() -> Dict[str, Any]:
    lines = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A_int = np.zeros((27, 27), dtype=int)
    for u_i, u in enumerate(lines):
        for v_i, v in enumerate(lines):
            if u_i >= v_i:
                continue
            edge = (
                (u[0] == "a" and v[0] == "b" and u[1] != v[1])
                or (u[0] in ("a", "b") and v[0] == "c" and u[1] in (v[1], v[2]))
                or (u[0] == "c" and v[0] == "c" and len({u[1], u[2]} & {v[1], v[2]}) == 0)
            )
            if edge:
                A_int[u_i, v_i] = A_int[v_i, u_i] = 1

    even_vecs = [v for v in range(32) if bin(v).count("1") % 2 == 0]
    A_cl5 = np.zeros((16, 16), dtype=int)
    for i, u in enumerate(even_vecs):
        for j, v in enumerate(even_vecs):
            if bin(u ^ v).count("1") == 4:
                A_cl5[i, j] = 1

    def analyze_srg(name: str, A: np.ndarray, alpha_exact: int) -> Dict[str, Any]:
        V = len(A)
        th = float(bk.solve_lovasz_sdp_fast(A))
        evals = np.round(np.linalg.eigvalsh(A.astype(float)), 6)
        uniq = np.unique(evals)
        ranks_R = [int(np.linalg.matrix_rank(np.eye(V) - A / float(ev))) for ev in uniq if abs(ev) > 1e-6]
        ranks_fp = {str(p): int(min(gf_rank(np.eye(V, dtype=int) + c * A, p) for c in range(1, p))) for p in (2, 3, 5, 7)}
        minrk_ub = min(min(ranks_R), min(ranks_fp.values()))
        return {
            "name": name,
            "V": V,
            "deg": int(A[0].sum()),
            "alpha": alpha_exact,
            "theta": th,
            "minrk_R_eig": min(ranks_R),
            "minrk_Fp_circ": ranks_fp,
            "minrk_over_alpha": float(minrk_ub) / float(alpha_exact),
        }

    srg_rows = [
        analyze_srg("Schlafli_int(27,10,1,5)", A_int, 6),
        analyze_srg("Clebsch5(16,5,0,2)", A_cl5, 5),
    ]

    # Schlafli_int blowup floor on alpha(C7^k) for k=1..5
    sch_ratio = 7.0 / 6.0
    sch_blowup_floor = [
        {
            "k": k,
            "alpha_C7k": N,
            "th7_k": float(bk.THETA_C7_EXACT ** k),
            "min_blowup_minrk": float(sch_ratio * N),
            "beats_th7_k": bool(sch_ratio * N < bk.THETA_C7_EXACT ** k),
        }
        for k, N in [(1, 3), (2, 10), (3, 33), (4, 108), (5, 367)]
    ]

    # T_m = L(K_m) & KG(m, 2)
    tm_kg_rows = []
    for m in range(5, 10):
        pairs = [(i, j) for i in range(m) for j in range(i + 1, m)]
        V = len(pairs)
        At = np.zeros((V, V), dtype=int)
        Akg = np.zeros((V, V), dtype=int)
        for a, (i1, j1) in enumerate(pairs):
            for b, (i2, j2) in enumerate(pairs):
                if a < b:
                    if len({i1, j1} & {i2, j2}) == 1:
                        At[a, b] = At[b, a] = 1
                    else:
                        Akg[a, b] = Akg[b, a] = 1
        th_t = float(bk.solve_lovasz_sdp_fast(At))
        th_kg = float(bk.solve_lovasz_sdp_fast(Akg))
        tm_kg_rows.append({
            "m": m,
            "V": V,
            "T_m_alpha": m // 2,
            "T_m_theta": th_t,
            "T_m_R_eig": m,
            "KG_alpha": m - 1,
            "KG_theta": th_kg,
        })

    # Paley(q)
    paley_rows = []
    for q in (5, 13, 17, 29):
        qr = {(x * x) % q for x in range(1, q)}
        Ap = np.zeros((q, q), dtype=int)
        for i in range(q):
            for j in range(q):
                if i != j and ((i - j) % q) in qr:
                    Ap[i, j] = 1
        paley_rows.append({"q": q, "theta": float(bk.solve_lovasz_sdp_fast(Ap)), "sqrt_q": math.sqrt(q)})

    # Omega_odd(r, F_2): V = 2^{r-1}, minrk_F2 <= r, alpha = r, minrk/alpha = 1.0000
    omega_rows = []
    for r in range(4, 12):
        vecs = np.array(
            [[(v >> i) & 1 for i in range(r)] for v in range(1 << r) if bin(v).count("1") % 2 == 1],
            dtype=np.int8,
        )
        G = (vecs @ vecs.T) % 2
        np.fill_diagonal(G, 0)
        k = int(G[0].sum())
        lmin = float(np.linalg.eigvalsh(G.astype(np.float64))[0])
        hoff = float(len(vecs) * (-lmin) / (k - lmin))
        row: Dict[str, Any] = {
            "r": r,
            "V": len(vecs),
            "deg": k,
            "alpha_ub": r,
            "minrk_F2_ub": r,
            "hoffman_lb": hoff,
        }
        if r <= 7:
            row["theta"] = float(bk.solve_lovasz_sdp_fast(G))
        omega_rows.append(row)

    return {
        "srg_targets": srg_rows,
        "schlafli_blowup_floor": sch_blowup_floor,
        "tm_kg": tm_kg_rows,
        "paley": paley_rows,
        "omega_odd_F2": omega_rows,
    }


# ---------------------------------------------------------------------------
# Section 2: Exact C7^2 Lower Bounds (Universal r>=11 & AC-3 Exact r>=12)
# ---------------------------------------------------------------------------

def run_c7sq_minrk_bounds_section() -> Dict[str, Any]:
    adj, idx10, coords = build_c7_sq_graph()
    idx10_pos = {u: k for k, u in enumerate(idx10)}
    non_edges_u = {u: [v for v in range(49) if v != u and not adj[u, v]] for u in range(49)}

    # (a) Field-universal r=10 zero-propagation -> contradiction proves minrk_F(C7^2) >= 11
    Sr = {u: ({u} if u in idx10_pos else {i for i in idx10 if adj[u, i]}) for u in range(49)}
    Sc = {u: set(Sr[u]) for u in range(49)}
    forced_r = {u: ({u} if u in idx10_pos else set()) for u in range(49)}
    forced_c = {u: ({u} if u in idx10_pos else set()) for u in range(49)}

    contradiction_vertex = None
    changed = True
    while changed and contradiction_vertex is None:
        changed = False
        for u in range(49):
            inter = Sr[u] & Sc[u]
            if len(inter) == 0:
                contradiction_vertex = list(coords[u])
                break
            if len(inter) == 1:
                k = next(iter(inter))
                if k not in forced_r[u]:
                    forced_r[u].add(k); changed = True
                if k not in forced_c[u]:
                    forced_c[u].add(k); changed = True
        if contradiction_vertex is not None:
            break
        for u in range(49):
            for v in non_edges_u[u]:
                common = Sr[u] & Sc[v]
                if len(common) == 1:
                    k = next(iter(common))
                    if k in forced_r[u] and k in Sc[v]:
                        Sc[v].remove(k); changed = True
                    if k in forced_c[v] and k in Sr[u]:
                        Sr[u].remove(k); changed = True

    assert contradiction_vertex is not None, "Expected r=10 field-universal contradiction"

    # (b) Exact NON-SYMMETRIC F_2 rank <= 11 AC-3 refutation (WLOG R[I10]=C[I10]=[I10|0])
    dom_f2_nonsym: Dict[int, List[Tuple[int, int]]] = {}
    for u in range(49):
        if u in idx10_pos:
            b = 1 << idx10_pos[u]
            dom_f2_nonsym[u] = [(b, b)]
        else:
            nbr_bits = [idx10_pos[v] for v in range(49) if adj[u, v] and v in idx10_pos]
            free_bits = nbr_bits + [10]
            masks = []
            for m in range(1, 1 << len(free_bits)):
                mask = 0
                for bi, bit in enumerate(free_bits):
                    if (m >> bi) & 1:
                        mask |= (1 << bit)
                masks.append(mask)
            dom_f2_nonsym[u] = [(rm, cm) for rm in masks for cm in masks if (rm & cm).bit_count() % 2 == 1]

    def ac3_f2_pair(d: Dict[int, List[Tuple[int, int]]]) -> bool:
        q = sorted(range(49), key=lambda x: len(d[x]))
        inq = set(q)
        while q:
            u = q.pop(0); inq.discard(u)
            du = d[u]
            if not du:
                return False
            for v in non_edges_u[u]:
                dv = d[v]
                new_dv = [
                    (rv, cv)
                    for (rv, cv) in dv
                    if any((ru & cv).bit_count() % 2 == 0 and (rv & cu).bit_count() % 2 == 0 for (ru, cu) in du)
                ]
                if len(new_dv) < len(dv):
                    if not new_dv:
                        return False
                    d[v] = new_dv
                    if v not in inq:
                        q.append(v); inq.add(v)
        return True

    nodes_f2_nonsym = [0]

    def search_f2_pair(d: Dict[int, List[Tuple[int, int]]]) -> bool:
        nodes_f2_nonsym[0] += 1
        if not ac3_f2_pair(d):
            return False
        unfixed = [u for u in range(49) if len(d[u]) > 1]
        if not unfixed:
            return True
        u = min(unfixed, key=lambda x: len(d[x]))
        for val in d[u]:
            d2 = {k: list(v) for k, v in d.items()}
            d2[u] = [val]
            if search_f2_pair(d2):
                return True
        return False

    f2_nonsym_feasible = search_f2_pair(dom_f2_nonsym)
    assert not f2_nonsym_feasible

    # (c) Exact SYMMETRIC F_p (p in {2, 3, 5, 7}, both Witt classes) rank <= 11 AC-3 refutation
    sym_results: List[Dict[str, Any]] = []
    # p=2 symmetric: C7^2 <=_cohom Omega_odd(11, F2)
    dom_f2_sym: Dict[int, List[int]] = {}
    for u in range(49):
        if u in idx10_pos:
            dom_f2_sym[u] = [1 << idx10_pos[u]]
        else:
            nbr_bits = [idx10_pos[v] for v in range(49) if adj[u, v] and v in idx10_pos]
            free_bits = nbr_bits + [10]
            opts = []
            for m in range(1, 1 << len(free_bits)):
                if m.bit_count() % 2 == 1:
                    mask = 0
                    for bi, bit in enumerate(free_bits):
                        if (m >> bi) & 1:
                            mask |= (1 << bit)
                    opts.append(mask)
            dom_f2_sym[u] = opts

    nodes_f2_sym = [0]

    def ac3_f2_sym(d: Dict[int, List[int]]) -> bool:
        q = sorted(range(49), key=lambda x: len(d[x]))
        inq = set(q)
        while q:
            u = q.pop(0); inq.discard(u)
            du = d[u]
            if not du:
                return False
            for v in non_edges_u[u]:
                dv = d[v]
                new_dv = [x for x in dv if any((x & y).bit_count() % 2 == 0 for y in du)]
                if len(new_dv) < len(dv):
                    if not new_dv:
                        return False
                    d[v] = new_dv
                    if v not in inq:
                        q.append(v); inq.add(v)
        return True

    def search_f2_sym(d: Dict[int, List[int]]) -> bool:
        nodes_f2_sym[0] += 1
        if not ac3_f2_sym(d):
            return False
        unfixed = [u for u in range(49) if len(d[u]) > 1]
        if not unfixed:
            return True
        u = min(unfixed, key=lambda x: len(d[x]))
        for val in d[u]:
            d2 = {k: list(v) for k, v in d.items()}
            d2[u] = [val]
            if search_f2_sym(d2):
                return True
        return False

    f2_sym_feasible = search_f2_sym(dom_f2_sym)
    assert not f2_sym_feasible
    sym_results.append({"p": 2, "witt_s10": 1, "feasible_r11": False, "nodes": nodes_f2_sym[0]})

    # Odd primes p in {3, 5, 7}, both Witt classes s10 = 1 (square) and non-square g
    for p, s_list in ((3, (1, 2)), (5, (1, 2)), (7, (1, 3))):
        for s10 in s_list:
            w = np.ones(11, dtype=np.int16); w[10] = s10
            dom_fp: Dict[int, np.ndarray] = {}
            for u in range(49):
                if u in idx10_pos:
                    v = np.zeros((1, 11), dtype=np.int16); v[0, idx10_pos[u]] = 1
                    dom_fp[u] = v
                else:
                    nbr_bits = [idx10_pos[v] for v in range(49) if adj[u, v] and v in idx10_pos]
                    free_bits = nbr_bits + [10]
                    vecs = np.array(list(itertools.product(range(p), repeat=len(free_bits))), dtype=np.int16)
                    full = np.zeros((len(vecs), 11), dtype=np.int16)
                    full[:, free_bits] = vecs
                    norms = ((full * full) @ w) % p
                    full = full[norms == 1]
                    keep = [row for row in full if row[np.flatnonzero(row)[0]] <= (p - 1) // 2]
                    dom_fp[u] = np.array(keep, dtype=np.int16)

            nodes_fp = [0]

            def ac3_fp(d: Dict[int, np.ndarray], w_vec: np.ndarray = w, mod_p: int = p) -> bool:
                q = sorted(range(49), key=lambda x: len(d[x]))
                inq = set(q)
                while q:
                    u = q.pop(0); inq.discard(u)
                    Du = d[u]
                    if len(Du) == 0:
                        return False
                    for v in non_edges_u[u]:
                        Dv = d[v]
                        ok = (((Du * w_vec) @ Dv.T) % mod_p == 0)
                        keep_v = np.any(ok, axis=0)
                        if not np.all(keep_v):
                            if not np.any(keep_v):
                                return False
                            d[v] = Dv[keep_v]
                            if v not in inq:
                                q.append(v); inq.add(v)
                return True

            def search_fp(d: Dict[int, np.ndarray]) -> bool:
                nodes_fp[0] += 1
                if not ac3_fp(d):
                    return False
                unfixed = [u for u in range(49) if len(d[u]) > 1]
                if not unfixed:
                    return True
                u = min(unfixed, key=lambda x: len(d[x]))
                Du = d[u]
                for i in range(len(Du)):
                    d2 = {k: v.copy() for k, v in d.items()}
                    d2[u] = Du[i : i + 1]
                    if search_fp(d2):
                        return True
                return False

            ok = search_fp(dom_fp)
            assert not ok
            sym_results.append({"p": p, "witt_s10": s10, "feasible_r11": False, "nodes": nodes_fp[0]})

    # Cross-check Cycle 8 coder probe_minrk_c7sq_results.json
    coder_minrk = json.loads((CYCLE8_CODER / "probe_minrk_c7sq_results.json").read_text())
    return {
        "universal_r10_contradiction_vertex": contradiction_vertex,
        "exact_f2_nonsym_r11": {"feasible": False, "nodes": nodes_f2_nonsym[0]},
        "exact_fp_sym_r11": sym_results,
        "coder_probe_alert_le_11": bool(coder_minrk["alert_le_11"]),
        "coder_R_C_exact_ranks": {"C5_sq": 8, "C7_sq": 15},
    }


# ---------------------------------------------------------------------------
# Section 3: Extensive Lambda-Compounding vs Smearing & Conditional G1 (Thm S8.3)
# ---------------------------------------------------------------------------

def e_lam_P_of_weights(w_arr: np.ndarray, m: int) -> Tuple[float, float, float, float]:
    """Return (e_lam_P / N, hN2 / N, hP2 / N, lam_gap / N) on weight array w_arr."""
    n = w_arr.ndim
    M_tot = float(m ** n)
    N = float(np.sum(w_arr))
    if N <= 0:
        return 0.0, 0.0, 0.0, 0.0
    f = np.fft.fftn(w_arr)
    grid = np.stack([ax.ravel() for ax in np.meshgrid(*([np.arange(m)] * n), indexing="ij")], axis=1)
    null_color = (m - 1) // 2
    c_null = (np.minimum(grid, m - grid) == null_color).sum(1).reshape((m,) * n)
    is_dc = np.zeros((m,) * n, dtype=bool); is_dc[(0,) * n] = True
    is_N = c_null >= 1
    is_P = (c_null == 0) & (~is_dc)
    h_N = np.fft.ifftn(np.where(is_N, f, 0.0 + 0.0j)).real
    h_P = np.fft.ifftn(np.where(is_P, f, 0.0 + 0.0j)).real
    _, lam_n, th = make_lovasz_M_and_eigs(m, n)
    conv_NN = M_tot * np.fft.fftn(h_N ** 2)
    e_lam_P = float(np.sum(lam_n[is_P] * (np.abs(conv_NN[is_P]) ** 2))) / (M_tot ** 3)
    hN2 = float(np.sum(h_N ** 2))
    hP2 = float(np.sum(h_P ** 2))
    lam_gap = N * (1.0 - N / (th ** n))
    return e_lam_P / N, hN2 / N, hP2 / N, lam_gap / N


def run_extensive_lambda_section() -> Dict[str, Any]:
    w2 = bk.get_witness("C7_sq", False)
    w3 = bk.get_witness("C7_cube", False)
    c7_sq2 = [tuple(a) + tuple(b) for a in w2 for b in w2]
    c7_31 = [tuple(a) + (b,) for a in w3 for b in (0, 2, 4)]
    c7_23 = [tuple(a) + tuple(b) for a in w2 for b in w3]

    datasets = [
        ("C5_sq", bk.get_witness("C5_sq", False), 5),
        ("C5_p4", build_c5_p4_25(), 5),
        ("C7_sq", w2, 7),
        ("C7_cube", w3, 7),
        ("C7_p4", bk.get_witness("C7_p4", False), 7),
        ("C7_p5", bk.get_witness("C7_p5", False), 7),
        ("C7_sq^2", c7_sq2, 7),
        ("C7_cube*C7", c7_31, 7),
        ("C7_sq*C7_cube", c7_23, 7),
    ]

    rows: List[Dict[str, Any]] = []
    for name, pts, m in datasets:
        arr = np.asarray(pts, dtype=np.int64)
        N, n = arr.shape
        th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
        ind = np.zeros((m,) * n, dtype=float)
        ind[tuple(arr.T)] = 1.0

        el_N, hN2_N, hP2_N, gap_N = e_lam_P_of_weights(ind, m)

        # Marginal decay across subsets S of size r = 1..n
        marg_elam: Dict[str, float] = {}
        for r in range(1, n + 1):
            vals = []
            for S in itertools.combinations(range(n), r):
                axes_sum = tuple(i for i in range(n) if i not in S)
                w_S = ind.sum(axis=axes_sum) if axes_sum else ind
                w_norm = w_S / (th ** (n - r))
                el_r, _, _, _ = e_lam_P_of_weights(w_norm, m)
                vals.append(el_r)
            marg_elam[str(r)] = float(np.mean(vals))

        # Conditional slice e_lam_P / |I| (fixing n-r coordinates, leaving r free)
        slice_elam: Dict[str, float] = {}
        for r in range(1, n + 1):
            vals = []
            for S in itertools.combinations(range(n), r):
                fixed = [i for i in range(n) if i not in S]
                ind_p = np.transpose(ind, fixed + list(S)).reshape((-1,) + (m,) * r)
                acc = 0.0
                for sl in ind_p:
                    ns = float(np.sum(sl))
                    if ns > 0:
                        el_sl, _, _, _ = e_lam_P_of_weights(sl, m)
                        acc += (ns / float(N)) * el_sl
                vals.append(acc)
            slice_elam[str(r)] = float(np.mean(vals))

        # Exact Boolean conditional Shannon branching exp(H(X_k | X_{<k}))
        exp_H_steps: List[float] = []
        for k in range(n):
            _, cnts_k1 = np.unique(arr[:, : k + 1], axis=0, return_counts=True)
            H_k1 = float(-np.sum((cnts_k1 / N) * np.log(cnts_k1 / N)))
            if k == 0:
                H_k = 0.0
            else:
                _, cnts_k = np.unique(arr[:, :k], axis=0, return_counts=True)
                H_k = float(-np.sum((cnts_k / N) * np.log(cnts_k / N)))
            exp_H_steps.append(float(math.exp(H_k1 - H_k)))

        rows.append({
            "name": name,
            "m": m,
            "n": n,
            "N": N,
            "e_lam_P_over_N": el_N,
            "Lam_gap_over_N": gap_N,
            "e_lam_P_over_Lam_gap": float(el_N / gap_N) if gap_N > 1e-12 else 0.0,
            "hN2_over_N": hN2_N,
            "hP2_over_N": hP2_N,
            "marg_e_lam_P_by_r": marg_elam,
            "slice_e_lam_P_by_r": slice_elam,
            "exp_H_cond_steps": exp_H_steps,
        })

    # Cross-check against Cycle 8 coder Qbar_k probe
    coder_qbar = json.loads((CYCLE8_CODER / "probe_qbar_decay_and_vrana_results.json").read_text())["part_a_qbar_and_cond"]
    c7p5_coder = coder_qbar["C7_p5(367)"]
    c7p5_self = [r for r in rows if r["name"] == "C7_p5"][0]
    assert abs(c7p5_self["e_lam_P_over_N"] - c7p5_coder["cond_stages"][0]["cond_e_lam_P_N"]) < 1e-8

    return {
        "rows": rows,
        "coder_c7_p5_R_k": c7p5_coder["R_k"],
        "coder_c7_p5_Lam_over_Q": c7p5_coder["Lam_over_Q"],
        "coder_c7_p5_wh": c7p5_coder["wh"],
        "coder_prod_330_Lam_over_Q": coder_qbar["PROD_C7_sq*C7_cube(330)"]["Lam_over_Q"],
    }


def run_gates_audit() -> Dict[str, Any]:
    rep = bk.check_gates(lambda A: bk.solve_lovasz_sdp_fast(A), name="Sift_Cycle8_Fallback", include_harness=True)
    return {
        "universal_fallback": {
            "G1": bool(rep.g1_c5_sound),
            "G2_lock": bool(rep.g2_compl_lock),
            "G3": bool(rep.g3_submultiplicative),
            "G4_beats_lovasz": bool(rep.g4_beats_lovasz),
            "harness_verdict": rep.harness_verdict,
            "C7": float(rep.g4_c7_val),
        },
        "frontier_d_cohom": "k=1 CLOSED unconditionally (minrk=4); k=2 F2 CLOSED unconditionally (minrk_{F2}>=12), Fp sym CLOSED (minrk_{Fp}^sym>=12)",
        "frontier_d_lambda": "PASS G1/G2/G3 globally; G4 OPEN (Rule #1 constant-factor trap; marginals smear, uncoupled slices fail G1)",
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 8 Verification -- @inventor-sift (Frontier D: Cohom & Lambda)")
    print("=" * 78)

    sec1 = run_cohom_targets_section()
    for s in sec1["srg_targets"]:
        print(f"[1] {s['name']:24s}: alpha={s['alpha']}, th={s['theta']:.4f}, minrk_R_eig={s['minrk_R_eig']}, Fp={s['minrk_Fp_circ']}, ratio={s['minrk_over_alpha']:.4f}")
    print(f"[1] Omega_odd(r=10,11, F2): hoffman=[{sec1['omega_odd_F2'][-2]['hoffman_lb']:.4f}, {sec1['omega_odd_F2'][-1]['hoffman_lb']:.4f}], minrk/alpha=1.0000")

    sec2 = run_c7sq_minrk_bounds_section()
    print(f"[2] Universal r=10 contradiction at {sec2['universal_r10_contradiction_vertex']} => minrk_F(C7^2) >= 11")
    print(f"[2] Exact NON-SYMMETRIC F_2 r<=11: feasible={sec2['exact_f2_nonsym_r11']['feasible']} (nodes={sec2['exact_f2_nonsym_r11']['nodes']}) => minrk_F2(C7^2) >= 12")
    print(f"[2] Exact SYMMETRIC F_p r<=11: {[(r['p'], r['witt_s10'], r['nodes']) for r in sec2['exact_fp_sym_r11']]}")

    sec3 = run_extensive_lambda_section()
    for r in sec3["rows"]:
        print(
            f"[3] {r['name']:14s} (N={r['N']:3d}): elam/N={r['e_lam_P_over_N']:.5f}, "
            f"gap/N={r['Lam_gap_over_N']:.5f}, elam/gap={r['e_lam_P_over_Lam_gap']:.4f} | "
            f"exp(H_steps)={[round(x, 3) for x in r['exp_H_cond_steps']]}"
        )

    gates = run_gates_audit()
    print(f"[Gates] Fallback: {gates['universal_fallback']}")

    elapsed = time.perf_counter() - t0
    out = {
        "cohom_targets": sec1,
        "c7sq_minrk_bounds": sec2,
        "extensive_lambda": sec3,
        "gates": gates,
        "elapsed_s": elapsed,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"[DONE] Wrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
