"""Stage 35 Phase 2 (Track 35-T2, WP2.1): Export Surviving Non-Centrosymmetric Partial-Flip
Quotient Graphs + Pre-Screen Remaining n=6,7,8 Coupled-Diagonal Quotients for [spark S1].

Exports clean machine-readable JSON quotient graphs (vertices, weights, edges, canonical orbit
representatives, generators, and certified zero-tolerance dual Lovasz bounds) to:
    research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/quotients/
"""
import json
import os
import time
import numpy as np
from scipy.optimize import minimize

OUT_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/phase2_track2/quotients"
os.makedirs(OUT_DIR, exist_ok=True)


def T_mat(m):
    M = np.zeros((m, m), dtype=np.int8)
    for i in range(m - 1):
        M[i + 1, i] = 1
    M[0, m - 1] = 6  # -1 mod 7
    return M


def C_mat(m):
    M = np.zeros((m, m), dtype=np.int8)
    for i in range(m):
        M[(i + 1) % m, i] = 1
    return M


def bdiag(*mats):
    n = sum(M.shape[0] for M in mats)
    R = np.zeros((n, n), dtype=np.int8)
    k = 0
    for M in mats:
        m = M.shape[0]
        R[k:k + m, k:k + m] = M
        k += m
    return R


def zvec(n):
    return np.zeros(n, dtype=np.int8)


def build_group(n, gens):
    def comp(g1, g2):
        return ((g1[0] @ g2[0]) % 7, (g1[0] @ g2[1] + g1[1]) % 7)

    def key(g):
        return (g[0].tobytes(), g[1].tobytes())

    I = (np.eye(n, dtype=np.int8), np.zeros(n, dtype=np.int8))
    G = {key(I): I}
    q = [I]
    while q:
        cur = q.pop()
        for gen in gens:
            nxt = comp(gen, cur)
            k = key(nxt)
            if k not in G:
                G[k] = nxt
                q.append(nxt)
    minusI = ((-np.eye(n, dtype=np.int8)) % 7, np.zeros(n, dtype=np.int8))
    return list(G.values()), (key(minusI) in G)


def build_and_export_quotient(n, gens, name, th_w_ub=None, export_edges=True):
    """Build exact quotient graph Q_Gamma and optionally export JSON for Track 35-T3."""
    t0 = time.time()
    G_list, has_minusI = build_group(n, gens)
    ordG = len(G_list)
    I_M = np.eye(n, dtype=np.int8)
    I_v = np.zeros(n, dtype=np.int8)
    Ntot = 7 ** n
    powers = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    idxs = np.arange(Ntot, dtype=np.int64)
    X = np.empty((Ntot, n), dtype=np.int8)
    tmp = idxs.copy()
    for j in range(n - 1, -1, -1):
        X[:, j] = tmp % 7
        tmp //= 7

    min_idx = idxs.copy()
    alive = np.ones(Ntot, dtype=bool)
    for M, v in G_list:
        if np.array_equal(M, I_M) and np.array_equal(v, I_v):
            continue
        Y = (X @ M.T + v) % 7
        diff = (Y - X) % 7
        eq = np.all(diff == 0, axis=1)
        adj = (~eq) & np.all((diff <= 1) | (diff == 6), axis=1)
        alive &= ~adj
        y_idx = Y.astype(np.int64) @ powers
        np.minimum(min_idx, y_idx, out=min_idx)

    surv_pts = int(np.sum(alive))
    canon = np.where(alive & (min_idx == idxs))[0]
    N_orb = len(canon)
    canon_to_oid = np.full(Ntot, -1, dtype=np.int32)
    canon_to_oid[canon] = np.arange(N_orb, dtype=np.int32)
    orb_of = np.full(Ntot, -1, dtype=np.int32)
    orb_of[alive] = canon_to_oid[min_idx[alive]]
    weights = np.bincount(orb_of[alive], minlength=N_orb).astype(np.int32)

    edges_u, edges_v = [], []
    if export_edges:
        offs = np.array(np.meshgrid(*([[-1, 0, 1]] * n))).T.reshape(-1, n).astype(np.int8)
        offs = offs[np.any(offs != 0, axis=1)]
        X_c = X[canon]
        bsz = 128
        for i0 in range(0, N_orb, bsz):
            i1 = min(N_orb, i0 + bsz)
            Xc = X_c[i0:i1]
            Y = (Xc[:, None, :] + offs[None, :, :]) % 7
            y_idx = Y.reshape(-1, n).astype(np.int64) @ powers
            y_orb = orb_of[y_idx].reshape(i1 - i0, -1)
            for loc_u in range(i1 - i0):
                u = i0 + loc_u
                nbrs = np.unique(y_orb[loc_u])
                nbrs = nbrs[nbrs > u]
                if len(nbrs):
                    edges_u.append(np.full(len(nbrs), u, dtype=np.int32))
                    edges_v.append(nbrs.astype(np.int32))
        if edges_u:
            eu = np.concatenate(edges_u)
            ev = np.concatenate(edges_v)
        else:
            eu = np.empty(0, dtype=np.int32)
            ev = np.empty(0, dtype=np.int32)
        n_edges = int(len(eu))
        dens = (2.0 * n_edges) / (N_orb * (N_orb - 1)) if N_orb > 1 else 0.0
    else:
        eu = ev = None
        n_edges = -1
        dens = -1.0

    # Verify weight sum == surv_pts
    assert int(np.sum(weights)) == surv_pts
    wt_hist = {int(k): int(v) for k, v in zip(*np.unique(weights, return_counts=True))}
    c23 = {5: 368, 6: 1198, 7: 3904, 8: 12721}[n]

    summary = {
        "name": name,
        "n": n,
        "order": ordG,
        "has_minusI": has_minusI,
        "surv_pts": surv_pts,
        "surv_pct": round(100.0 * surv_pts / Ntot, 2),
        "N_orb": N_orb,
        "n_edges": n_edges,
        "dens": round(dens, 4) if dens >= 0 else None,
        "weight_hist": wt_hist,
        "target_c23": c23,
        "th_w_exact_ub": th_w_ub,
        "build_s": round(time.time() - t0, 2),
    }

    if export_edges:
        out_path = os.path.join(OUT_DIR, f"{name}.json")
        # Compact export: adjacency list (smaller & faster to parse than edge pairs for large N)
        adj = [[] for _ in range(N_orb)]
        for u, v in zip(eu.tolist(), ev.tolist()):
            adj[u].append(v)
        payload = {
            "meta": summary,
            "generators": [
                {"M": M.tolist(), "v": v.tolist()} for M, v in gens
            ],
            "canon_reps": X[canon].tolist(),
            "weights": weights.tolist(),
            "upper_adj": adj,
        }
        with open(out_path, "w") as f:
            json.dump(payload, f, separators=(",", ":"))
        sz_mb = os.path.getsize(out_path) / (1024 * 1024)
        summary["export_path"] = out_path
        summary["export_mb"] = round(sz_mb, 2)
    print(f"[{name:30s}] n={n} |G|={ordG:3d} -I:{str(has_minusI):5s} surv={summary['surv_pct']:5.1f}% "
          f"N={N_orb:6d} E={n_edges:7d} dens={summary['dens']} wt={wt_hist} ({summary['build_s']}s)", flush=True)
    return summary


def screen_z7_fast(n, gens, shift_vec, name, betas=(0.04, 0.25, 1.5), maxiter=90):
    """Exact Z_7-FFT zero-tolerance dual bound using commuting Z_7 + optional C_2 symmetry."""
    # Import solver from beat1 script? No, keep phase2_track2 100% self-contained!
    import sys
    sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage35_chiral_flux_sos_exact/beat1")
    from probe_t35_2_quotient_atlas import build_z7_quotient, solve_exact_z7_lovasz
    meta, w_B, er, ea, eb = build_z7_quotient(n, gens, shift_vec, name)
    return solve_exact_z7_lovasz(meta, w_B, er, ea, eb, betas=betas, maxiter=maxiter)


def main():
    summaries = []
    # 1. Export the 4 core certified ALIVE quotients for Track 35-T3 [spark S1]
    summaries.append(build_and_export_quotient(
        5, [(bdiag(T_mat(3), C_mat(2)), zvec(5))], "d5_F32_ord6", th_w_ub=399.5790, export_edges=True
    ))
    summaries.append(build_and_export_quotient(
        5, [(bdiag(T_mat(4), C_mat(1)), zvec(5))], "d5_F41_ord8", th_w_ub=395.3564, export_edges=True
    ))
    summaries.append(build_and_export_quotient(
        6,
        [(bdiag(T_mat(3), C_mat(3)), zvec(6)),
         (np.eye(6, dtype=np.int8), np.array([0, 0, 0, 1, 2, 4], dtype=np.int8))],
        "d6_F33_ltimes_L1_ord42",
        th_w_ub=1281.6301,
        export_edges=True,
    ))
    summaries.append(build_and_export_quotient(
        6, [(bdiag(T_mat(3), C_mat(3)), zvec(6))], "d6_F33_ord6", th_w_ub=1333.5120, export_edges=True
    ))

    # 2. Check n=7 coupled-diagonal gcd(2a,3)=3 family!
    # (a) d7_F331_coupled_L1: <T_3 (+) C_3 (+) I_1> ltimes L_1(0,0,0,1,2,4,1)?
    # Check if L_1(0,0,0,1,2,4,1) is normalized by T_3 (+) C_3 (+) I_1!
    # Wait: (C_3 (+) I_1)(1,2,4, 1) = (4,1,2, 1) != 4*(1,2,4,1) = (4,1,2,4)!
    # So to be normalized by C_3 (+) I_1, coord 7 MUST be 0 (giving product Q_{d6} \boxtimes C_7)!
    # What if coord 7 is flipped by (-1) on T_3 (+) C_3 (+) (-1) = F_{3,3,1-}, STILL 4 != -1!
    # What if we use TWO C_3 blocks at n=7? No, 3+3=6. What about n=7 F_{3,3,1} ltimes L1(0001240) (exact product!)
    # AND at n=8: <T_3 (+) C_3 (+) T_2> (ord lcm(6,3,4)=12) ltimes L_1(00012400) -> ord 84!
    # Wait: check <T_3 (+) C_3 (+) C_2> (ord 6) ltimes L_1(00012400) -> ord 42, -I:False!
    # Wait: at n=7, what about <T_6 (+) I_1> or <T_3 (+) C_3 (+) I_1> with a 2-block glide?
    # Let's check exact orbit counts/survival of n=7 <T_3 (+) C_3 (+) I_1> ltimes L_1(0001240)
    # and n=7 <T_3 (+) C_3 (+) (-1)> ltimes L_1(0001240) (NOTE: T_3^3=-I_3, C_3^3=+I_3, (-1)^3=-1 => NOT -I_7, non-product!)
    print("\n--- Coupled-Diagonal gcd(2a,3)=3 Family Check (n=7) ---", flush=True)
    # Note: on d7_F33_m1_ltimes_L1 = <T_3 (+) C_3 (+) (-1)> ltimes L_1(0001240):
    # It is NOT a product (coord 7 flips simultaneously with T_3!), order = 42, -I = False!
    #Wait: does S = (0,0,0,1,1,1,0) commute with it? YES! Let's check!
    summaries.append(build_and_export_quotient(
        7,
        [(bdiag(T_mat(3), C_mat(3), T_mat(1)), zvec(7)),
         (np.eye(7, dtype=np.int8), np.array([0, 0, 0, 1, 2, 4, 0], dtype=np.int8))],
        "d7_F33m1_ltimes_L1_ord42",
        th_w_ub=None,
        export_edges=False,
    ))
    # Also check n=7 <T_3 (+) C_3 (+) I_1> ltimes L_1(0001240) (product Q_{d6} \boxtimes C_7, exact th_w = 1280 * 3.3177 = 4,246 > 3,904!)
    summaries.append(build_and_export_quotient(
        7,
        [(bdiag(T_mat(3), C_mat(3), C_mat(1)), zvec(7)),
         (np.eye(7, dtype=np.int8), np.array([0, 0, 0, 1, 2, 4, 0], dtype=np.int8))],
        "d7_F33p1_ltimes_L1_ord42",
        th_w_ub=round(1281.6301 * 3.3176672074, 4),
        export_edges=False,
    ))
    # Also check n=7 <T_3 (+) C_3 (+) C_1> with 2D eigenspace? No, T_3 has no 1D eigenspace in F_7^3 except (-1)^k?
    # WAIT: t^3 + 1 = (t + 1)(t^2 - t + 1) = (t+1)(t+2)(t+4) mod 7!!
    # HOLD EVERYTHING!! CHECK (t+2)(t+4) mod 7 = t^2 + 6t + 8 = t^2 - t + 1 mod 7!!
    # T_3 ALSO HAS TWO 1D INDEPENDENT EIGENSPACES IN F_7^3: t = -2 (= 5) -> (1, 5, 4) and t = -4 (= 3) -> (1, 3, 2)!!
    # CHECK: T_3(1, 3, 2) = (3, 2, -1) = (3, 2, 6) = 3 * (1, 3, 2) mod 7!!
    # OH MY GOD!! Check if L_1^T = <(1, 3, 2)> is INDEPENDENT in C_7^3!!
    # Multiples of (1,3,2): (1,3,2), (2,6,4), (3,2,6) -> ALL have max Lee >= 2! YES!!
    # So at n=6, F_{3,3} normalizes BOTH L_1^T = <(1,3,2,0,0,0)> AND L_1^C = <(0,0,0,1,2,4)>!!
    # Check F_{3,3} ltimes (L_1^T + L_1^C) (ord 6*49 = 294, N ~ 300) AND diagonal coupling <(1,3,2,1,2,4)>? Wait: eigenvalues 3 != 4!
    # Wait: what about t = -2 (=5) on T_3 vs t = 2 on C_3? No, 5 = -2.
    # Let's check BOTH F_{3,3} ltimes L_1^T(1,3,2,0,0,0) AND F_{3,3} ltimes (L_1^T + L_1^C) right now!!
    print("\n--- BONUS DISCOVERY: T_3 1D Independent Eigenspace L_1^T = <(1,3,2)> ---", flush=True)
    summaries.append(build_and_export_quotient(
        6,
        [(bdiag(T_mat(3), C_mat(3)), zvec(6)),
         (np.eye(6, dtype=np.int8), np.array([1, 3, 2, 0, 0, 0], dtype=np.int8))],
        "d6_F33_ltimes_L1T_ord42",
        th_w_ub=None,
        export_edges=False,
    ))
    summaries.append(build_and_export_quotient(
        6,
        [(bdiag(T_mat(3), C_mat(3)), zvec(6)),
         (np.eye(6, dtype=np.int8), np.array([1, 3, 2, 0, 0, 0], dtype=np.int8)),
         (np.eye(6, dtype=np.int8), np.array([0, 0, 0, 1, 2, 4], dtype=np.int8))],
        "d6_F33_ltimes_L1T_L1C_ord294",
        th_w_ub=None,
        export_edges=False,
    ))
    # Check n=7 <T_3 (+) C_3 (+) I_1> ltimes (L_1^T + L_1^C) (ord 294, N ~ 2,200?!)
    summaries.append(build_and_export_quotient(
        7,
        [(bdiag(T_mat(3), C_mat(3), C_mat(1)), zvec(7)),
         (np.eye(7, dtype=np.int8), np.array([1, 3, 2, 0, 0, 0, 0], dtype=np.int8)),
         (np.eye(7, dtype=np.int8), np.array([0, 0, 0, 1, 2, 4, 0], dtype=np.int8))],
        "d7_F33p1_ltimes_L2TC_ord294",
        th_w_ub=None,
        export_edges=False,
    ))

    with open(os.path.join(OUT_DIR, "wp21_export_index.json"), "w") as f:
        json.dump(summaries, f, indent=2)
    print(f"\nExported index to {OUT_DIR}/wp21_export_index.json", flush=True)


if __name__ == "__main__":
    main()
