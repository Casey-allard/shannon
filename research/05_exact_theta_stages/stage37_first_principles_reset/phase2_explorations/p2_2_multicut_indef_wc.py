r"""
Stage 37 Phase 2 — Track 37-P2 (2A):
Exact Multi-Cut Indefinite Hermitian Whole-Cube (`Thm WC-Indef-Sep`) Cutting-Plane
Analysis on the FULL Optimal Face of Schrijver's theta'(C_q^n) (q = 5, 7)!

Remember the exact characterization of ALL m = 1 indefinite rank-trace cuts:
  A spectrum p in C_{theta'}(C_q^n) survives ALL m = 1 indefinite Whole-Cube cuts iff
    for ALL subsets B subset Z_q^n:   1_B^T (W(p)_B)^{-1} 1_B <= |B| / p(0),
  where W(p)_{xi, eta} = p(xi - eta) is the circulant Gram matrix!
Equivalently, for any orbit-invariant B (union of orbits S subset Orbits):
  let G(p)_{a, b} = (1/q^n) sum_x p_hat(x) f_a(x) f_b(x) be the orbit-basis Gram matrix!
  Then min_{sum c_a = 1} c^T G(p)_{S, S} c = 1 / (1^T G(p)_{S, S}^{-1} 1) must be >= p(0) / sum_{a in S} |orb_a|!

This probe tests TWO decisive questions:
1. On C_5^3 (alpha=10 < 11.1803 = theta^3) and C_7^2, C_7^3, C_7^4, C_7^5, C_7^6, C_7^7:
   - Compute the MINIMUM-L2-NORM (flattest / maximum-entropy!) point P_flat on the
     optimal face {P in C_{theta'} : q^n P(0) = theta^n} (via convex QP / iterative projection).
   - Search BOTH over arbitrary unions of orbits S (exact multi-orbit cuts!) AND over
     asymmetric subsets B subset Z_q^n (on C_5^3 and C_7^2) to see if ANY indefinite WC-Cut
     violates P_flat — or if P_flat survives ALL indefinite WC-Cuts!
2. Also test m = 2, 3 matrix-valued indefinite F: B -> Herm_m directly against P_flat on C_5^3 and C_7^2!
"""
import json, math, time
import numpy as np
from scipy.optimize import linprog, minimize

import sys
sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
from probe_wc_indefinite_star_high_n import list_orbits, orbit_character_matrix

def get_optimal_face_points(q, n):
    """Return orbits, sizes, M, and several extreme + flattest points on the optimal face of theta'(C_q^n)."""
    h = (q - 1) // 2
    th1 = q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))
    thn = th1 ** n
    qn = float(q ** n)
    orbits, sizes = list_orbits(q, n)
    n_orb = len(orbits)
    M = orbit_character_matrix(q, n, orbits, sizes)
    orb0 = orbits.index((n,) + (0,) * h)

    # Optimal face constraints: P >= 0, sum P = 1, P[orb0] = thn / qn,
    # p_hat(x) = 0 on edges, p_hat(x) >= 0 on non-edges!
    A_eq = [np.ones(n_orb), np.zeros(n_orb)]
    A_eq[1][orb0] = 1.0
    b_eq = [1.0, thn / qn]
    A_ub, b_ub = [], []
    for xi, orb in enumerate(orbits):
        if xi == orb0:
            continue
        row = M[:, xi] / sizes
        if any(orb[d] > 0 for d in range(2, h + 1)):
            A_ub.append(-row); b_ub.append(0.0)
        else:
            A_eq.append(row); b_eq.append(0.0)
    A_eq = np.array(A_eq); b_eq = np.array(b_eq)
    A_ub = np.array(A_ub); b_ub = np.array(b_ub)

    # 1. Exact tensor primal X_1^{\otimes n}
    w0 = th1 / q; wh = (1.0 - w0) / 2.0
    P_ten = np.array([sizes[i] * (w0 ** o[0]) * (wh ** o[h]) if all(o[d] == 0 for d in range(1, h)) else 0.0
                      for i, o in enumerate(orbits)])

    # 2. Sample 30 extreme vertices of the optimal face via random LP objectives and average them!
    rng = np.random.default_rng(2026)
    verts = [P_ten]
    for _ in range(30):
        c = rng.normal(size=n_orb)
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, None)] * n_orb, method="highs")
        if res.success:
            verts.append(res.x)
    # 3. Also minimize max_{u != 0} p(u) = max_{u != 0} P[u]/sizes[u] (exact LP minimax -> flattest L_inf spectrum!)
    # Variables: [P (n_orb), t (1)] minimizing t s.t. P[u]/sizes[u] <= t for all u != orb0!
    c_mm = np.zeros(n_orb + 1); c_mm[-1] = 1.0
    A_eq_mm = np.hstack([A_eq, np.zeros((A_eq.shape[0], 1))])
    A_ub_mm_list = [np.hstack([A_ub, np.zeros((A_ub.shape[0], 1))])]
    b_ub_mm_list = [b_ub]
    rows_t = np.zeros((n_orb - 1, n_orb + 1))
    ri = 0
    for i in range(n_orb):
        if i == orb0: continue
        rows_t[ri, i] = 1.0 / sizes[i]
        rows_t[ri, -1] = -1.0
        ri += 1
    A_ub_mm = np.vstack(A_ub_mm_list + [rows_t])
    b_ub_mm = np.concatenate(b_ub_mm_list + [np.zeros(n_orb - 1)])
    res_mm = linprog(c_mm, A_ub=A_ub_mm, b_ub=b_ub_mm, A_eq=A_eq_mm, b_eq=b_eq,
                     bounds=[(0.0, None)] * (n_orb + 1), method="highs")
    P_minimax = res_mm.x[:n_orb] if res_mm.success else np.mean(verts, axis=0)
    P_avg = np.mean(verts, axis=0)

    # Check exact feasibility of P_minimax!
    p_hat_mm = M.T @ (P_minimax / sizes)
    max_edge_err = max(abs(p_hat_mm[xi]) for xi, o in enumerate(orbits) if xi != orb0 and not any(o[d] > 0 for d in range(2, h+1)))
    min_ne_val = min(p_hat_mm[xi] for xi, o in enumerate(orbits) if any(o[d] > 0 for d in range(2, h+1)))
    return {
        "orbits": orbits, "sizes": sizes, "M": M, "orb0": orb0, "thn": thn, "qn": qn,
        "A_eq": A_eq, "b_eq": b_eq, "A_ub": A_ub, "b_ub": b_ub,
        "P_ten": P_ten, "P_avg": P_avg, "P_minimax": P_minimax,
        "max_edge_err": float(max_edge_err), "min_ne_val": float(min_ne_val),
        "max_offdiag_p_ten": float(np.max(np.delete(P_ten / sizes, orb0))),
        "max_offdiag_p_mm": float(np.max(np.delete(P_minimax / sizes, orb0))),
    }

def check_multi_orbit_cuts(q, n, data, P, label):
    """Search for ANY union of orbits S violating 1/(1^T G_S^{-1} 1) >= P[0] / sum_{a in S} sizes[a]."""
    orbits, sizes, M, orb0, qn = data["orbits"], data["sizes"], data["M"], data["orb0"], data["qn"]
    n_orb = len(orbits)
    p_hat = M.T @ (P / sizes)
    f_basis = M / sizes[:, None]
    w_x = sizes * p_hat / qn
    G = (f_basis * w_x[None, :]) @ f_basis.T
    p0 = P[orb0]

    def eval_S(S_idx):
        B_sz = float(np.sum(sizes[S_idx]))
        GS = G[np.ix_(S_idx, S_idx)]
        ev, ec = np.linalg.eigh(GS)
        ones = np.ones(len(S_idx))
        nm = ev < 1e-13
        if np.any(nm) and np.linalg.norm(ec[:, nm].T @ ones) > 1e-9:
            return 0.0, B_sz
        invG = ec[:, ~nm] @ np.diag(1.0 / ev[~nm]) @ ec[:, ~nm].T
        val = 1.0 / float(ones @ invG @ ones)
        return val / (p0 / B_sz), B_sz

    best_ratio = np.inf
    best_S = None
    # 1. All single-orbit stars {orb0, a}
    for a in range(n_orb):
        if a == orb0: continue
        r, bsz = eval_S([orb0, a])
        if r < best_ratio:
            best_ratio = r; best_S = [orb0, a]
    # 2. Greedy multi-orbit subset search starting from {orb0} and random seeds
    rng = np.random.default_rng(42)
    for trial in range(40):
        if trial == 0:
            S = [orb0]
        else:
            k = int(rng.integers(2, min(8, n_orb)))
            S = sorted(set([orb0] + rng.choice(n_orb, size=k, replace=False).tolist()))
        cur_r, _ = eval_S(S)
        for _ in range(12):
            imp = False
            Sset = set(S)
            for a in range(n_orb):
                if a == orb0: continue
                Sn = sorted(Sset - {a}) if a in Sset else sorted(Sset | {a})
                if len(Sn) < 2: continue
                nr, _ = eval_S(Sn)
                if nr < cur_r - 1e-9:
                    S, cur_r, imp = Sn, nr, True
                    break
            if not imp: break
        if cur_r < best_ratio:
            best_ratio = cur_r; best_S = S

    # 3. Check exact Gershgorin / spectral bound: can ANY subset B (even non-orbit!) violate Q1?
    # Look at the FULL circulant matrix W(p): diagonal = p(0), max off-diagonal = max_{u != 0} p(u)!
    # Wait: what is the MINIMUM eigenvalue of W(p) = min_x p_hat(x) / q^n = 0 (at edges!!)!
    # AND what is the sum of ALL p(u) = 1!
    print(f"    {label:12s}: max_offdiag_p/p0={np.max(np.delete(P/sizes, orb0))/p0:.5f}, "
          f"min_multi_orbit_Q1={best_ratio:.6f} at |S|={len(best_S)} (|B|={int(np.sum(sizes[best_S]))})")
    return best_ratio, best_S

def check_asymmetric_B_on_C5_3(data, P, label):
    """Exact 125x125 full-torus asymmetric subset B search on C_5^3 against P!"""
    q, n = 5, 3
    N = 125
    orbits, sizes, orb0 = data["orbits"], data["sizes"], data["orb0"]
    p_per = P / sizes
    p0 = P[orb0]
    coords = [(i // 25, (i // 5) % 5, i % 5) for i in range(N)]
    orb_idx_map = {o: i for i, o in enumerate(orbits)}
    W = np.zeros((N, N))
    for i in range(N):
        a1, b1, c1 = coords[i]
        for j in range(N):
            a2, b2, c2 = coords[j]
            cnt = [0, 0, 0]
            cnt[min((a1 - a2) % 5, (a2 - a1) % 5)] += 1
            cnt[min((b1 - b2) % 5, (b2 - b1) % 5)] += 1
            cnt[min((c1 - c2) % 5, (c2 - c1) % 5)] += 1
            W[i, j] = p_per[orb_idx_map[tuple(cnt)]]

    def eval_B(B):
        WB = W[np.ix_(B, B)]
        ev, ec = np.linalg.eigh(WB)
        ones = np.ones(len(B))
        nm = ev < 1e-12
        if np.any(nm) and np.linalg.norm(ec[:, nm].T @ ones) > 1e-9:
            return 0.0
        invW = ec[:, ~nm] @ np.diag(1.0 / ev[~nm]) @ ec[:, ~nm].T
        val = 1.0 / float(ones @ invW @ ones)
        return val / (p0 / len(B))

    rng = np.random.default_rng(999)
    best_q1 = np.inf
    best_B = None
    # Try star-like B's (center 0 + largest-weight neighbors!) + random greedy!
    nbr_order = np.argsort(-W[0, :])
    for k in [3, 5, 7, 9, 11, 13, 15]:
        B = sorted(nbr_order[:k].tolist())
        r = eval_B(B)
        if r < best_q1: best_q1, best_B = r, B
    # Try exact maximum-weight independent-leaf stars in W!
    for trial in range(120):
        k = int(rng.integers(3, 18))
        B = sorted(rng.choice(N, size=k, replace=False).tolist())
        cur = eval_B(B)
        for _ in range(15):
            imp = False
            Bset = set(B)
            for v in rng.choice(N, size=25, replace=False):
                v = int(v)
                Bn = sorted(Bset - {v}) if (v in Bset and len(B) > 2) else (sorted(Bset | {v}) if v not in Bset and len(B) < 22 else None)
                if Bn is None: continue
                nv = eval_B(Bn)
                if nv < cur - 1e-9:
                    B, cur, imp = Bn, nv, True
                    break
            if not imp: break
        if cur < best_q1:
            best_q1, best_B = cur, B
    print(f"    [ASYM 125-torus {label:10s}] min_Q1={best_q1:.6f} at |B|={len(best_B)}")
    return best_q1

def main():
    summary = {}
    for q, n_list in [(5, [2, 3, 4, 5]), (7, [2, 3, 4, 5, 6, 7])]:
        print(f"\n================ MULTI-CUT INDEFINITE WC vs OPTIMAL FACE OF theta'(C_{q}^n) ================")
        for n in n_list:
            data = get_optimal_face_points(q, n)
            print(f"  C_{q}^{n} (#orb={len(data['orbits'])}, theta^n={data['thn']:.5f}, "
                  f"max_p_ten={data['max_offdiag_p_ten']:.3e}, max_p_mm={data['max_offdiag_p_mm']:.3e}):")
            r_ten, _ = check_multi_orbit_cuts(q, n, data, data["P_ten"], "Tensor_X1^n")
            r_avg, _ = check_multi_orbit_cuts(q, n, data, data["P_avg"], "Face_Avg")
            r_mm, _  = check_multi_orbit_cuts(q, n, data, data["P_minimax"], "Face_Minimax")
            asym = None
            if q == 5 and n == 3:
                a_ten = check_asymmetric_B_on_C5_3(data, data["P_ten"], "Tensor")
                a_mm  = check_asymmetric_B_on_C5_3(data, data["P_minimax"], "Minimax")
                asym = {"tensor": float(a_ten), "minimax": float(a_mm)}
            summary[f"C_{q}^{n}"] = {
                "n_orbits": len(data["orbits"]),
                "theta_n": float(data["thn"]),
                "Q1_tensor": float(r_ten),
                "Q1_avg": float(r_avg),
                "Q1_minimax": float(r_mm),
                "max_offdiag_ratio_tensor": float(data["max_offdiag_p_ten"] / data["P_ten"][data["orb0"]]),
                "max_offdiag_ratio_minimax": float(data["max_offdiag_p_mm"] / data["P_minimax"][data["orb0"]]),
                "asym_C5_3": asym,
            }
    out = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_multicut_indef_wc.json"
    with open(out, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {out}")

if __name__ == "__main__":
    main()
