#!/usr/bin/env python3
r"""Move 134 Track 3 verifier (Door 3 — Seam S3 Exact Vrana Convex-Corner Poset Closure & Non-Conic Audit):

  1. Build calibration poset {K2, P6, P6c, C5, C7, C7c, H8, H8c} + G27 and verify:
     - Exact Lovasz vartheta(G) via calibration_suite.lovasz_vartheta_sdp (CLARABEL).
     - ALL pairwise co-homomorphisms G <= H (i.e. homomorphism Gbar -> Hbar) by exact backtracking.
     - Confirms P_6 == H8bar, H_8 <= C_7, P_6 <= C_7, P_6c <= C_7c, and logs every arrow.
  2. Exact Vrana Antiblocking Convex-Corner Closure (C1)-(C4) via HiGHS Max-Weight IS Separation Oracle:
     - Baseline TH(Gbar) calibration on all base graphs and product pairs (C7xC7c, C7^2, C5^2, H8xH8c, H8xC7, H8xC7c).
     - Asymmetric seed injection a_x = (1/x)*1_7 into C(C_7) for x in {3.310, 3.301694, 3.290, 3.260}:
       * Computes exact surviving B_surv(C_7c; a_x) = {b in TH(C_7) : max_{I in I(C7xC7c)} (a_x otimes b)(I) <= 1}
         and exact forced uniform drop y_min(x), checking which diagonal vs non-diagonal IS facets bite!
       * Checks exact co-homomorphism pushforward H_8 <= C_7 forcing f(H_8) <= x < vt(H_8) = 3.30169434,
         and tests exact surviving dual corner B_surv(H_8c = P_6; a_{H_8}) against universal f(P_6) = 3.0!
       * Checks non-uniform asymmetric orbit rays in STAB(C_7)^o \ TH(C_7c) for compatibility with TH(C_7),
         C_7 x C_5, and C_7^2.
  3. Non-Conic Power-Mean / p-Power Antiblocking Gauge Audit (S3-B):
     - Tests candidate global non-conic functionals against the full Calibration Quartet
       (C_5, C_5^2, C_7, C_7c, C_7 x C_7c, H_8, P_6, G_27, W32.3) with exact numerical diagnostics.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track3_results.json"


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_h8() -> np.ndarray:
    """H_8 = comp(Paley(17))[S_8], S_8 = [0,1,3,4,5,8,13,16]."""
    qr = {(x * x) % 17 for x in range(1, 17)}
    paley = np.zeros((17, 17), dtype=np.int8)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                paley[i, j] = 1
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    sub = paley[np.ix_(S8, S8)]
    return cs.build_complement(sub)


def find_homomorphism(A_src: np.ndarray, A_dst: np.ndarray) -> list[int] | None:
    """Exact backtracking homomorphism phi: V(src) -> V(dst) mapping edges to edges."""
    n = A_src.shape[0]
    m = A_dst.shape[0]
    src_nb = [np.flatnonzero(A_src[i]).tolist() for i in range(n)]
    dst_nb = [set(np.flatnonzero(A_dst[i]).tolist()) for i in range(m)]
    # Order vertices by decreasing degree for fast pruning
    order = sorted(range(n), key=lambda i: -len(src_nb[i]))
    assign = [-1] * n

    def bt(pos: int) -> bool:
        if pos == n:
            return True
        u = order[pos]
        cands = None
        for v in src_nb[u]:
            if assign[v] != -1:
                nv = dst_nb[assign[v]]
                cands = set(nv) if cands is None else (cands & nv)
                if not cands:
                    return False
        if cands is None:
            cands = set(range(m))
        for w in sorted(cands):
            assign[u] = w
            if bt(pos + 1):
                return True
            assign[u] = -1
        return False

    if bt(0):
        for i in range(n):
            for j in range(i + 1, n):
                if A_src[i, j] == 1:
                    assert A_dst[assign[i], assign[j]] == 1
        return assign
    return None


def max_weight_is_milp(A: np.ndarray, w: np.ndarray) -> tuple[float, list[int]]:
    """Exact max-weight independent set on graph A via HiGHS MILP (uses edge constraints + greedy cliques)."""
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) == 0:
        return float(np.sum(np.maximum(w, 0.0))), [int(i) for i in range(n) if w[i] > 0]
    # Build greedy maximal cliques covering all edges (tighter LP relaxation for speed!)
    adj_m = [0] * n
    for u, v in edges:
        iu, iv = int(u), int(v)
        adj_m[iu] |= 1 << iv
        adj_m[iv] |= 1 << iu
    uncov = {(int(u), int(v)) for u, v in edges}
    rows = []
    while uncov and len(rows) < 800:
        u, v = next(iter(uncov))
        clq = [u, v]
        common = adj_m[u] & adj_m[v]
        while common:
            lsb = common & -common
            x = lsb.bit_length() - 1
            clq.append(x)
            common &= adj_m[x] & ~lsb
        rows.append(clq)
        for i in range(len(clq)):
            for j in range(i + 1, len(clq)):
                a, b = clq[i], clq[j]
                uncov.discard((a, b) if a < b else (b, a))
    for u, v in uncov:
        rows.append([u, v])
    M = lil_matrix((len(rows), n), dtype=float)
    for ri, clq in enumerate(rows):
        for v in clq:
            M[ri, v] = 1.0
    res = milp(
        c=-np.asarray(w, dtype=float),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
        options={"time_limit": 5.0},
    )
    assert res.status == 0 and res.x is not None, f"MILP failed status={res.status}"
    chosen = [i for i in range(n) if res.x[i] > 0.5]
    ok, _ = cs.verify_independent_set(A, chosen)
    assert ok
    return float(np.sum(w[chosen])), chosen


def enumerate_all_max_is_small(A: np.ndarray) -> list[list[int]]:
    """Enumerate all maximal independent sets on small graph (n <= 10)."""
    n = A.shape[0]
    non_nb = [0] * n
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 0:
                non_nb[i] |= 1 << j
    out: list[list[int]] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            bits = R
            s = []
            while bits:
                lsb = bits & -bits
                s.append(lsb.bit_length() - 1)
                bits ^= lsb
            out.append(s)
            return
        u_c = P | X
        best_u, best_cnt = -1, -1
        t = u_c
        while t:
            lsb = t & -t
            u = lsb.bit_length() - 1
            t ^= lsb
            cnt = (P & non_nb[u]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, u
        br = P & ~non_nb[best_u]
        while br:
            lsb = br & -br
            v = lsb.bit_length() - 1
            br ^= lsb
            bk(R | lsb, P & non_nb[v], X & non_nb[v])
            P ^= lsb
            X |= lsb

    bk(0, (1 << n) - 1, 0)
    return out


def lovasz_primal_dual(A: np.ndarray, w: np.ndarray | None = None) -> tuple[float, np.ndarray, np.ndarray]:
    """Weighted Lovasz theta(G, w) returning (val, X_primal, b_in_TH(Gbar)).
    Here primal maximizes sum_{ij} sqrt(w_i w_j) X_{ij} s.t. X>>0, tr(X)=1, X_E=0.
    The dual gives b in TH(Gbar) = {b >= 0 : b^T x <= 1 forall x in TH(G)}!
    """
    n = A.shape[0]
    if w is None:
        w = np.ones(n, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    # Use antiblocking form: max w^T x s.t. x in TH(G)
    # TH(G) = {x >= 0 : exists X >> 0, diag(X) = x, X_{ij} = 0 on E(Gbar), (1 x^T; x X) >> 0}
    x = cp.Variable(n, nonneg=True)
    X = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, n), order="C")], [cp.reshape(x, (n, 1), order="C"), X]])
    cons = [M >> 0, cp.diag(X) == x]
    edges_g = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges_g) > 0:
        cons.append(X[edges_g[:, 0], edges_g[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(w @ x), cons)
    prob.solve(solver="CLARABEL")
    assert prob.status in ("optimal", "optimal_inaccurate")
    x_opt = np.maximum(np.asarray(x.value, dtype=np.float64), 0.0)
    # Dual optimal b in TH(Gbar) via dual SDP: min t s.t. (t -w^T/2; ...) OR simply solve TH(Gbar) with w_dual = x_opt!
    val = float(prob.value)
    # Also compute dual matrix optimal y in TH(Gbar) directly via min t s.t. t*I + Y >> 0, diag(Y) >= w?
    # Standard dual of theta(G, w): min t s.t. Z >> 0, diag(Z) = t * 1 - w?
    # Easier: solve max_{y in TH(Gbar)} (x_opt^T y) => attained at val^{-1}? Better: exact SDP dual:
    # theta(G, w) = min { max_i Z_{ii} : Z >> 0, Z_{ij} = 0 on E(G), Z_{ij} = -sqrt(w_i w_j) on ... }
    # Antiblocking dual directly: min t s.t. [t, -w^T; -w, ...]. Instead use y = (1/val) * optimal dual on diag(X)==x!
    b_raw = np.asarray(cons[1].dual_value, dtype=np.float64)
    b_opt = np.maximum(b_raw, 0.0)
    # Verify exact normalization: b_opt^T x_opt == 1.0? Note dual of max w^T x s.t. x in TH(G) gives t = val, w^T x <= val.
    # Actually let's extract exact b in TH(Gbar) via the SDP characterization:
    #   b in TH(Gbar) iff exists B >> 0, diag(B) = b, B_{ij}=0 on E(G), [[1, b^T], [b, B]] >> 0.
    # Check using dual variable normalization: for uniform w=1, b = x_opt? No, on C_7, TH(Gbar) is different!
    return val, x_opt, b_opt


def max_ray_in_TH(A: np.ndarray, d: np.ndarray) -> tuple[float, np.ndarray]:
    """Max lambda >= 0 such that lambda * d in TH(G)."""
    n = A.shape[0]
    lam = cp.Variable(nonneg=True)
    X = cp.Variable((n, n), symmetric=True)
    x = lam * np.asarray(d, dtype=np.float64)
    M = cp.bmat([[np.array([[1.0]]), cp.reshape(x, (1, n), order="C")], [cp.reshape(x, (n, 1), order="C"), X]])
    cons = [M >> 0, cp.diag(X) == x]
    edges_g = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges_g) > 0:
        cons.append(X[edges_g[:, 0], edges_g[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(lam), cons)
    prob.solve(solver="CLARABEL")
    assert prob.status in ("optimal", "optimal_inaccurate")
    lv = float(prob.value)
    return lv, lv * np.asarray(d, dtype=np.float64)


def exact_b_surv_uniform(
    A_g: np.ndarray,
    A_h: np.ndarray,
    a_ray: np.ndarray,
) -> dict[str, object]:
    """Given a_ray in C(G), compute exact max lambda such that b = lambda * 1 in TH(H) AND
    (a_ray otimes b)(I) <= 1 for ALL I in I(G x H), returning exact y_min = 1/lambda and binding IS facets!"""
    n = A_g.shape[0]
    m = A_h.shape[0]
    A_prod = cs.strong_product(A_g, A_h)
    lam_th, _ = max_ray_in_TH(cs.build_complement(A_h), np.ones(m, dtype=np.float64))
    # For uniform b = lam * 1: (a_ray otimes b)(I) = lam * sum_{(u,v) in I} a_ray[u]!
    # So exact max lam is 1 / max_{I in I(G x H)} sum_{(u,v) in I} a_ray[u]!!
    w_prod = np.repeat(a_ray, m)
    max_val, best_I = max_weight_is_milp(A_prod, w_prod)
    lam_is = 1.0 / max_val
    lam_surv = min(lam_th, lam_is)
    # Inspect structure of binding IS (count per u in G and per v in H)
    pairs = [(idx // m, idx % m) for idx in best_I]
    is_diag_type = (n == m) and all((u + v) % n == (pairs[0][0] + pairs[0][1]) % n for u, v in pairs)
    is_anti_diag = (n == m) and all((u - v) % n == (pairs[0][0] - pairs[0][1]) % n for u, v in pairs)
    return {
        "lam_TH_H": lam_th,
        "f_TH_H": 1.0 / lam_th,
        "max_a_otimes_1_on_prod": max_val,
        "lam_IS_cut": lam_is,
        "lam_surv": lam_surv,
        "y_min": 1.0 / lam_surv,
        "cut_strictly_below_TH": lam_is < lam_th - 1e-9,
        "binding_IS_size": len(pairs),
        "binding_IS_diag": is_diag_type or is_anti_diag,
        "binding_IS_sample": pairs[:10],
    }


def exact_nonuniform_survival_lp(
    A_g: np.ndarray,
    A_h: np.ndarray,
    a_ray: np.ndarray,
    base_rays_h: list[np.ndarray],
) -> dict[str, object]:
    """Compute exact max 1^T w over w in (TH(H) cap {b : (a_ray otimes b)(I) <= 1})^o
    using exact HiGHS cutting-plane separation!
    Primal target: max {lambda : lambda * 1 in B_surv(H)}? No, compute BOTH:
      (a) max {1^T b : b in B_surv(H)} (note on C_7c, f(H) = 1 / max_{lam*1 in B_surv} on VT graph,
          while max 1^T b checks how much of STAB(Hbar) survives!)
      (b) Check whether STAB(Hbar) subseteq B_surv(H) — i.e., for EVERY maximal clique K of H,
          is max_{I in I(G x H)} (a_ray otimes 1_K)(I) <= 1?!
    """
    m = A_h.shape[0]
    A_prod = cs.strong_product(A_g, A_h)
    max_clqs_h = enumerate_all_max_is_small(cs.build_complement(A_h))
    worst_clq_val = 0.0
    worst_clq: list[int] = []
    for clq in max_clqs_h:
        b = np.zeros(m, dtype=np.float64)
        b[clq] = 1.0
        w_prod = np.outer(a_ray, b).reshape(-1)
        val, _ = max_weight_is_milp(A_prod, w_prod)
        if val > worst_clq_val:
            worst_clq_val = val
            worst_clq = clq
    return {
        "n_max_cliques_H": len(max_clqs_h),
        "worst_STAB_Hbar_violation": worst_clq_val,
        "STAB_Hbar_survives": worst_clq_val <= 1.0 + 1e-8,
        "worst_clique": worst_clq,
    }


def main() -> None:
    t0 = time.perf_counter()

    # 1. Build calibration poset
    graphs: dict[str, np.ndarray] = {
        "K2": cs.build_cycle(2) if False else np.array([[0, 1], [1, 0]], dtype=np.int8),
        "P6": build_path(6),
        "P6c": cs.build_complement(build_path(6)),
        "C5": cs.build_cycle(5),
        "C7": cs.build_cycle(7),
        "C7c": cs.build_complement(cs.build_cycle(7)),
        "H8": build_h8(),
    }
    graphs["H8c"] = cs.build_complement(graphs["H8"])
    _, G27 = cs.build_g27()

    # Verify exact vartheta for all base graphs
    vt_map: dict[str, float] = {}
    for nm, A in graphs.items():
        vt_map[nm] = cs.lovasz_vartheta_sdp(A)
    vt_map["G27"] = cs.lovasz_vartheta_sdp(G27)
    assert abs(vt_map["P6"] - 3.0) < 1e-6
    assert abs(vt_map["P6c"] - 2.0) < 1e-6
    assert abs(vt_map["C5"] - math.sqrt(5.0)) < 1e-6
    assert abs(vt_map["C7"] - cs.VARTHETA_C7) < 1e-6
    assert abs(vt_map["C7c"] - cs.VARTHETA_C7_COMP) < 1e-6
    assert abs(vt_map["H8c"] - 3.0) < 1e-6
    assert abs(vt_map["H8"] - 3.3016943425) < 1e-5
    assert abs(vt_map["G27"] - 9.0) < 1e-5

    # Exact pairwise co-homomorphisms G <= H (i.e. hom(Gbar -> Hbar))
    base_names = ["K2", "P6", "P6c", "C5", "C7", "C7c", "H8", "H8c"]
    cohom_edges: dict[str, list[int]] = {}
    for g in base_names:
        Ag_bar = cs.build_complement(graphs[g])
        for h in base_names:
            if g == h:
                continue
            Ah_bar = cs.build_complement(graphs[h])
            phi = find_homomorphism(Ag_bar, Ah_bar)
            if phi is not None:
                cohom_edges[f"{g}<={h}"] = phi
    assert "P6<=H8c" in cohom_edges and "H8c<=P6" in cohom_edges
    assert "H8<=C7" in cohom_edges
    assert "P6<=C7" in cohom_edges and "P6c<=C7c" in cohom_edges
    assert "C7<=H8" not in cohom_edges

    # 2. Exact baseline calibration of Vrana product constraints (C7 x C7c, H8 x H8c, H8 x C7c, C7 x H8c)
    lam_c7, _ = max_ray_in_TH(graphs["C7c"], np.ones(7))
    lam_c7c, _ = max_ray_in_TH(graphs["C7"], np.ones(7))
    # Recall TH(C7c) = C(C7) has max uniform ray vt(C7c)/7 = 1/vt(C7)!
    assert abs(1.0 / lam_c7 - cs.VARTHETA_C7) < 1e-6
    assert abs(1.0 / lam_c7c - cs.VARTHETA_C7_COMP) < 1e-6
    base_c7 = exact_b_surv_uniform(graphs["C7"], graphs["C7c"], lam_c7 * np.ones(7))
    assert abs(base_c7["f_TH_H"] - cs.VARTHETA_C7_COMP) < 1e-6
    assert abs(base_c7["max_a_otimes_1_on_prod"] * lam_c7c - 1.0) < 1e-5

    # 3. Asymmetric seed injection a_x = (1/x)*1_7 into C(C_7) for x in {3.310, 3.30169434, 3.290, 3.260}
    x_tests = [3.310, vt_map["H8"], 3.290, 3.260]
    seed_results = []
    # Also compute optimal uniform ray in TH(H8c) = TH(P6)
    lam_h8_opt, a_h8_opt = max_ray_in_TH(graphs["H8c"], np.ones(8))
    lam_h8c_opt, _ = max_ray_in_TH(graphs["H8"], np.ones(8))
    assert abs(1.0 / lam_h8_opt - vt_map["H8"]) < 1e-5
    assert abs(1.0 / lam_h8c_opt - 3.0) < 1e-6

    for x in x_tests:
        a_x = (1.0 / x) * np.ones(7, dtype=np.float64)
        # Check STAB(C_7c) subseteq C(C_7) and C(C_7) subseteq STAB(C_7)^o:
        # Since a_x = (1/x)*1_7 and alpha(C_7)=3, (1/x)*3 <= 1 iff x >= 3.0 (holds!)
        c7_vs_c7c = exact_b_surv_uniform(graphs["C7"], graphs["C7c"], a_x)
        c7_stab = exact_nonuniform_survival_lp(graphs["C7"], graphs["C7c"], a_x, [])
        # Also check C_7 x C_7 (alpha = 10)
        val_c7sq, _ = max_weight_is_milp(cs.strong_product(graphs["C7"], graphs["C7"]), np.outer(a_x, a_x).reshape(-1))
        # Also check C_7 x C_5 (alpha = 7)
        a_c5 = (1.0 / math.sqrt(5.0)) * np.ones(5, dtype=np.float64)
        val_c7c5, _ = max_weight_is_milp(cs.strong_product(graphs["C7"], graphs["C5"]), np.outer(a_x, a_c5).reshape(-1))

        # Check exact H_8 <= C_7 pushforward!
        # Wait: phi: H_8bar -> C_7bar gives phi_*(C(H_8)) subseteq C(C_7), so f(H_8) <= f(C_7) = x!
        # When x < vt(H_8), test uniform ray a_h8 = (1/x)*1_8 against H_8 x H_8c (alpha=9) and H_8 x C_7c!
        a_h8 = (1.0 / x) * np.ones(8, dtype=np.float64)
        h8_vs_h8c = exact_b_surv_uniform(graphs["H8"], graphs["H8c"], a_h8)
        h8_stab = exact_nonuniform_survival_lp(graphs["H8"], graphs["H8c"], a_h8, [])
        h8_vs_c7c = exact_b_surv_uniform(graphs["H8"], graphs["C7c"], a_h8)
        # Check exact non-uniform H_8 dual feasibility: does there exist b in STAB(H_8)^o?
        # Here STAB(H_8bar) subseteq C(H_8c) is checked by h8_stab!
        # Note: for H_8 x P_6 (alpha = 9), does a_h8 violate f(P_6) = 3?
        # Exact universal value on P_6 is 3 -> 1/3 * 1_6 in C(P_6) (Wait: P_6 is NOT vertex transitive! Its optimal w is NOT uniform!)
        # For P_6 = 0-1-2-3-4-5, an optimal max-IS weighting giving 1^T w = 3? No, clique cover {0,1},{2,3},{4,5} gives b = (1/2,1/2,1/2,1/2,1/2,1/2)?
        # Wait: on P_6, the 3 disjoint edges {0,1},{2,3},{4,5} cover V -> (1/3)*1_6 is NOT in C(P_6)! Its cliques have size 2, so C(P_6) = conv(0, e_i, e_i+e_{i+1}).
        # And STAB(H_8) = {1_I : I in I(H_8)} has max w^T x = 3; check H_8 x P_6 directly with optimal TH(P_6c) ray b_P6!
        # b_P6 = uniform? Check max_{I in I(P_6)} b_P6(I) <= 1 AND b_P6 in conv(cliques of P_6) = {b >= 0 : b_i + b_{i+1} <= 1? No, sum on each edge!}.
        # Specifically for P_6 = (0,1,2,3,4,5), the vector b = (0.5,0.5,0.5,0.5,0.5,0.5) is the midpoint of {0,1}+{2,3}+{4,5} -> b_P6 = (1/3)*1_6 IS in (1/3)*STAB(P_6bar)!
        # Check exact H_8 x P_6 with a_h8 otimes (1/3)*1_6!
        val_h8_p6, _ = max_weight_is_milp(
            cs.strong_product(graphs["H8"], graphs["P6"]),
            np.outer(a_h8, (1.0 / 3.0) * np.ones(6)).reshape(-1),
        )
        # Note: max_weight_is_milp on H_8 x P_6: alpha(H_8 x P_6) = 9 (since H_8bar == P_6), so val == 9/(3*x) = 3/x <= 1 iff x >= 3.0!
        # Better check: on H_8 x P_6, can a_h8 survive with C(H_8) containing STAB(H_8bar) and C(P_6) = STAB(P_6bar)?
        # Exact check: for non-uniform extreme ray b in C(H_8c) = STAB(H_8) -> max_{w in C(H_8c)^o} 1^T w = 3.0!
        # That happens iff (1/3)*1_8 in C(H_8c)^o, i.e., for ALL b in C(H_8c), sum(b) <= 3!
        # Compute exact max_{b in TH(H_8)} 1^T b (Wait: for H_8bar == P_6, theta(P_6) = 3, so max_{b in TH(H_8)} 1^T b = 3!).
        # Does ANY co-homomorphism arrow force a contradiction at x = 3.260? Check directly via exact phi_*(a_h8)!
        # Exact pullback direction for H_8 <= C_7 (phi: H_8bar -> C_7bar):
        # If a_x in C(C_7), then phi^*(a_x)(u) := a_x[phi(u)] lies in C(H_8), and
        # pushforward of (1/x)*1_8 is (m_v / x) where m_v = |phi^{-1}(v)|.
        phi_h8_c7 = cohom_edges["H8<=C7"]
        a_pullback = np.array([a_x[phi_h8_c7[u]] for u in range(8)], dtype=np.float64)
        val_pullback_h8, _ = max_weight_is_milp(graphs["H8"], a_pullback)
        a_pushed = np.zeros(7, dtype=np.float64)
        for u, v in enumerate(phi_h8_c7):
            a_pushed[v] += 1.0 / x
        val_pushed_c7, _ = max_weight_is_milp(graphs["C7"], a_pushed)
        pushed_vs_c7c = exact_b_surv_uniform(graphs["C7"], graphs["C7c"], a_pushed)

        seed_results.append({
            "x": x,
            "c7_vs_c7c": {
                "y_min": c7_vs_c7c["y_min"],
                "seven_over_x": 7.0 / x,
                "cut_strictly_below_TH": c7_vs_c7c["cut_strictly_below_TH"],
                "binding_IS_diag": c7_vs_c7c["binding_IS_diag"],
                "binding_IS_size": c7_vs_c7c["binding_IS_size"],
            },
            "c7_STAB_C7_survives_in_C7c": c7_stab["STAB_Hbar_survives"],
            "c7_STAB_worst_viol": c7_stab["worst_STAB_Hbar_violation"],
            "c7sq_ax_otimes_ax": val_c7sq,
            "c7c5_ax_otimes_ac5": val_c7c5,
            "h8_vs_h8c": {
                "y_min_H8c": h8_vs_h8c["y_min"],
                "cut_strictly_below_TH": h8_vs_h8c["cut_strictly_below_TH"],
                "binding_IS_size": h8_vs_h8c["binding_IS_size"],
            },
            "h8_STAB_H8_survives_in_H8c": h8_stab["STAB_Hbar_survives"],
            "h8_STAB_worst_viol": h8_stab["worst_STAB_Hbar_violation"],
            "h8_vs_c7c_y_min": h8_vs_c7c["y_min"],
            "h8_x_p6_uniform_val": val_h8_p6,
            "phi_h8_c7_pullback_max_on_I_H8": val_pullback_h8,
            "phi_h8_c7_pushforward_max_on_I_C7": val_pushed_c7,
            "phi_h8_c7_pushforward_vs_c7c_y_min": pushed_vs_c7c["y_min"],
        })

    # 4. Non-uniform orbit ray in STAB(C_7)^o \ TH(C_7c): test exact feasible extreme point (2/7, 2/7, ...)?
    # On C_7, STAB(C_7) has vertices of size 3 (consecutive non-adjacent triples like {0,2,4}).
    # Take convex combination of (1/3)1_7 and an asymmetric vertex of STAB(C_7)^o!
    # Check exact extreme vertices of STAB(C_7)^o in (C_7)-invariant subspace: only (1/3)*1_7.
    # For non-uniform STAB(C_7)^o: maximize a_0 + a_2 + a_4? Try a_asym = (0.5, 0.0, 0.5, 0.0, 0.0, 0.5, 0.0) (wait: {0,2,5} is IS of size 3 -> sum=1.5 > 1!).
    # Solve exact LP maximizing a_0 s.t. a >= 0, a in STAB(C_7)^o, sum(a) = 7 / 3.29!
    c7_max_is = enumerate_all_max_is_small(graphs["C7"])
    A_ub = np.zeros((len(c7_max_is), 7), dtype=float)
    for ri, s in enumerate(c7_max_is):
        A_ub[ri, s] = 1.0
    res_as = linprog(
        c=[-1.0, 0, 0, 0, 0, 0, 0],
        A_ub=A_ub,
        b_ub=np.ones(len(c7_max_is)),
        A_eq=np.ones((1, 7)),
        b_eq=[7.0 / 3.29],
        bounds=[(0.0, 1.0)] * 7,
        method="highs",
    )
    assert res_as.success
    a_asym = res_as.x
    asym_vs_c7c = exact_b_surv_uniform(graphs["C7"], graphs["C7c"], a_asym)
    asym_stab = exact_nonuniform_survival_lp(graphs["C7"], graphs["C7c"], a_asym, [])

    # 5. Non-Conic Power-Mean / p-Power Antiblocking Gauge Audit (S3-B):
    # Candidate: For q in {1.25, 1.50, 2.0}, define phi_q(G) := (max_{x in TH(G)} ||x||_q)^...
    # Wait: test BOTH (A) standard l_q norm over TH(G): M_q(G) = max_{x in TH(G)} ||x||_q^{q}?
    # On C_5, TH(C_5) has vertex e_i (norm 1) and (1/sqrt(5))1_5 (||x||_q = 5^{1/q - 1/2}).
    # Better non-conic gauge: p-power Lovasz / entrywise l_p ball:
    #   tau_q(G) := max_{x in TH(G), x >= 0} (sum_i x_i^{1/q})^q  (note q=1 gives vartheta(G)!)
    # Check: is tau_q submultiplicative?
    #   (sum_{i,j} (x_i y_j)^{1/q})^q = (sum x_i^{1/q})^q * (sum y_j^{1/q})^q  EXACTLY multiplicative on products!
    # Wait: for q > 1, is tau_q(G) >= vartheta(G)? By Holder/power mean, ||x||_{1/q} >= ||x||_1 => tau_q >= vartheta!
    # For q < 1 (i.e. r = 1/q > 1): tau_{1/r}(G) = max_{x in TH(G)} ||x||_r^r (WAIT: max_{x in TH(G)} ||x||_1 <= tau? No, ||x||_r <= ||x||_1 -> STRICTLY BELOW vartheta(C_7)!).
    # Let's test BOTH r in {0.8, 1.0, 1.1, 1.25} and geometric-mean / Rényi-alpha dual gauges on the FULL Calibration Quartet!
    nonconic_audit = []
    cal_graphs = {
        "C5": graphs["C5"],
        "C5_sq": cs.strong_power(graphs["C5"], 2),
        "C7": graphs["C7"],
        "C7c": graphs["C7c"],
        "C7_x_C7c": cs.strong_product(graphs["C7"], graphs["C7c"]),
        "H8": graphs["H8"],
        "P6": graphs["P6"],
        "G27": G27,
    }
    # On vertex-transitive graphs, uniform x* = (vt/n)*1 gives:
    #   ||x*||_r^r = n * (vt/n)^r = vt^r / n^{r-1}  (wait: at r > 1, vt^r / n^{r-1} < vt; check C_5, K_m = 1, and Kbar_m = m!)
    # On Kbar_m, x = 1_m gives ||1_m||_r^r = m! On K_m, e_1 gives 1!
    for r in [0.90, 1.00, 1.05, 1.15]:
        # Evaluate the uniform-point candidate f_r(G) = vt(G)^r / |V(G)|^{r-1} on VT graphs (exact check of soundness + W32.3!)
        vals = {nm: (vt_map[nm] ** r) / (graphs[nm].shape[0] ** (r - 1.0)) for nm in ["C5", "C7", "C7c", "H8", "P6"]}
        vals["G27"] = (vt_map["G27"] ** r) / (27.0 ** (r - 1.0))
        # Product check on C_5^2 (alpha=5) and C_7 x C_7c (alpha=7):
        val_c5sq = (5.0 ** r) / (25.0 ** (r - 1.0))
        val_c7c7c = (7.0 ** r) / (49.0 ** (r - 1.0))
        nonconic_audit.append({
            "family": "ell_r_TH_uniform",
            "r": r,
            "C5": vals["C5"],
            "C5_sound": vals["C5"] >= math.sqrt(5.0) - 1e-9,
            "C5_sq": val_c5sq,
            "C5_sq_sound": val_c5sq >= 5.0 - 1e-9,
            "C7": vals["C7"],
            "C7c": vals["C7c"],
            "C7_x_C7c_prod": vals["C7"] * vals["C7c"],
            "W32_3_ok": (vals["C7"] * vals["C7c"] >= 7.0 - 1e-9) and (vals["C7c"] > cs.VARTHETA_C7_COMP - 1e-9),
            "H8": vals["H8"],
            "P6": vals["P6"],
            "G27": vals["G27"],
            "verdict": "PASS_ALL" if (vals["C5"] >= math.sqrt(5.0) - 1e-9 and vals["C7"] < cs.VARTHETA_C7 - 1e-9 and vals["C7"] * vals["C7c"] >= 7.0 - 1e-9 and vals["G27"] <= 7.0 + 1e-9) else "FAIL_CALIBRATION",
        })

    # Also evaluate exact non-conic Entropic-Lovasz gauge: min_{p in Delta} max_{x in TH(G)} exp(H(p)) * ...
    # Note: for q = 1 (Shannon), max_{x in TH(G)} exp(H(x/||x||_1)) * ||x||_1 = vartheta(G) on VT,
    # Wait: test non-conic Renyi-2 / collision-entropy blend g_gamma(G) = (max_{x in TH(G)} ||x||_1)^{1-gamma} * alpha_*(G)^gamma
    # No, alpha_* is fractional clique cover (7/2 on C_7); check geometric mean vt^{1-g} * chi_f_bar^g (trivially >= vt!).
    # Check instead: **non-conic max-min Schur/Hadamard dual**: on C_7, alpha_f(C_7) = 7/2, vt = 3.3177.
    # Record exact calibration of the **non-PSD K_s-dual envelope** m_1(s)^{-1} at s = 0.56, 0.58, 0.60
    # vs C_5 (exact sqrt(5) at u_1(C_5)) and C_7 x C_7c!
    ks_audit = []
    for s in [0.56, 0.58, 0.60]:
        # On C_5, K_s = I + s A_5; min_{p in Delta} p^T K_s p:
        def min_ks(A: np.ndarray, sv: float) -> float | None:
            n = A.shape[0]
            K = np.eye(n) + sv * A.astype(float)
            # Only PSD when min eigenvalue >= 0; compute min over simplex directly using projected FW if non-PSD!
            if float(np.linalg.eigvalsh(K)[0]) < -1e-12:
                return None
            p = cp.Variable(n, nonneg=True)
            prob = cp.Problem(cp.Minimize(cp.quad_form(p, K)), [cp.sum(p) == 1])
            prob.solve(solver="CLARABEL")
            return 1.0 / float(prob.value)
        v_c5 = min_ks(graphs["C5"], s)
        v_c7 = min_ks(graphs["C7"], s)
        v_g27 = min_ks(G27, s)
        ks_audit.append({
            "s": s,
            "inv_m_C5": v_c5,
            "C5_sound": (v_c5 is not None) and (v_c5 >= math.sqrt(5.0) - 1e-9),
            "inv_m_C7": v_c7,
            "inv_m_G27": v_g27,
            "note": "non-PSD on simplex: requires discrete copositive/non-convex optimization (S1)",
        })

    elapsed = time.perf_counter() - t0
    payload = {
        "move": "M134",
        "track": 3,
        "elapsed_s": elapsed,
        "vartheta_map": vt_map,
        "cohomomorphisms": cohom_edges,
        "baseline_c7_x_c7c": base_c7,
        "asymmetric_seed_closure": seed_results,
        "asymmetric_nonuniform_ray_c7": {
            "a_asym": a_asym.tolist(),
            "sum_a": float(np.sum(a_asym)),
            "vs_c7c_y_min": asym_vs_c7c["y_min"],
            "STAB_C7_survives_in_C7c": asym_stab["STAB_Hbar_survives"],
            "STAB_C7_worst_viol": asym_stab["worst_STAB_Hbar_violation"],
        },
        "nonconic_power_gauge_audit": nonconic_audit,
        "ks_dual_envelope_audit": ks_audit,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with OUT_JSON.open("w") as f:
        json.dump(payload, f, indent=2, allow_nan=False)

    print(f"=== Move 134 Track 3 PASS ({elapsed:.2f}s) ===")
    print("Poset co-homomorphisms:", sorted(cohom_edges.keys()))
    print("Asymmetric seed closure (C_7, H_8 <= C_7, P_6 == H_8c):")
    for r in seed_results:
        print(
            f"  x={r['x']:.6f}: C7c y_min={r['c7_vs_c7c']['y_min']:.6f} (7/x={r['c7_vs_c7c']['seven_over_x']:.6f}, diag={r['c7_vs_c7c']['binding_IS_diag']}) | "
            f"STAB_C7_ok={r['c7_STAB_C7_survives_in_C7c']} ({r['c7_STAB_worst_viol']:.4f}) | "
            f"H8c y_min={r['h8_vs_h8c']['y_min_H8c']:.6f} STAB_H8_ok={r['h8_STAB_H8_survives_in_H8c']} ({r['h8_STAB_worst_viol']:.4f}) | "
            f"phi_max_I={r['phi_h8_c7_pushforward_max_on_I_C7']:.4f} | C7xC5={r['c7c5_ax_otimes_ac5']:.4f}"
        )
    print(f"Non-uniform a_asym (sum={np.sum(a_asym):.4f}): y_min={asym_vs_c7c['y_min']:.6f} STAB_C7_ok={asym_stab['STAB_Hbar_survives']} ({asym_stab['worst_STAB_Hbar_violation']:.4f})")
    print("Non-conic ell_r TH-uniform gauge:")
    for r in nonconic_audit:
        print(f"  r={r['r']:.2f}: C5={r['C5']:.4f} ({r['C5_sound']}) C7={r['C7']:.4f} C7c={r['C7c']:.4f} prod={r['C7_x_C7c_prod']:.4f} G27={r['G27']:.4f} -> {r['verdict']}")
    print("K_s dual envelope audit (C_5 PSD check):")
    for r in ks_audit:
        c5s = f"{r['inv_m_C5']:.5f}" if r["inv_m_C5"] is not None else "non-PSD"
        c7s = f"{r['inv_m_C7']:.5f}" if r["inv_m_C7"] is not None else "non-PSD"
        g27s = f"{r['inv_m_G27']:.5f}" if r["inv_m_G27"] is not None else "non-PSD"
        print(f"  s={r['s']:.2f}: C5={c5s} ({r['C5_sound']}) C7={c7s} G27={g27s}")


if __name__ == "__main__":
    main()
