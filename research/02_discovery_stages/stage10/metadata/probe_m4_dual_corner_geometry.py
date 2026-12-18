#!/usr/bin/env python3
"""
Metadata Probe M4: Exact Geometric Anatomy of the Dual Convex Corner [GAP-UB2]
Enumerates all vertices of STAB(G)^o for G in {C_5, C_7, C_7^c} and computes the exact
Lovasz theta body TH(bar{G}) radial gauge mu_TH(x) = min { t : x in t * TH(bar{G}) } on EVERY
extremal vertex of STAB(G)^o! Also probes C_7 ⊠ C_7^c structured slices via CVXPY CLARABEL.
"""
import json
import math
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.spatial import HalfspaceIntersection
import cvxpy as cp

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage10/metadata")


def adj_c5():
    A = np.zeros((5, 5), dtype=int)
    for i in range(5):
        A[i, (i + 1) % 5] = A[i, (i - 1) % 5] = 1
    return A


def adj_c7():
    A = np.zeros((7, 7), dtype=int)
    for i in range(7):
        A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
    return A


def all_indep_sets(A):
    n = A.shape[0]
    indep = []
    for mask in range(1, 1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        ok = True
        for i in range(len(verts)):
            for j in range(i + 1, len(verts)):
                if A[verts[i], verts[j]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            vec = np.zeros(n, dtype=float)
            vec[verts] = 1.0
            indep.append((verts, vec))
    return indep


def lovasz_gauge_exact(A, x):
    """
    Exact conic gauge min { t >= 0 : x in t * TH(bar{G}) }!
    Recall B in TH(bar{G}) iff there exists Hermitian/symmetric M >= 0 with M_00 = 1,
    M_{0,i} = B_i, M_{i,i} = B_i, and M_{i,j} = 0 whenever {i,j} is a NON-edge of G?
    Wait carefully! Check Lovasz sandwich characterization of TH(bar{G}) = { x >= 0 : min_{c} ... }!
    Standard Grötschel–Lovász–Schrijver theorem:
      TH(bar{G}) = { x in R^n_+ : there exists PSD matrix Y of size (n+1)x(n+1) with
                     Y_{0,0} = 1, Y_{0,i} = Y_{i,i} = x_i for i=1..n,
                     and Y_{i,j} = 0 for all NON-edges i != j of bar{G}, i.e., for all EDGES (i,j) in E(G)? }
    Let's verify this on C_5 and C_7 IMMEDIATELY against alpha(G) and sum(x) <= theta(G)!
    Check C_5 (d=1) at x = s * 1: sum(x) = 5 s. Wait: for x = s * 1, can we achieve t = 1 iff 5 s <= vartheta(C_5) = sqrt(5)?
    Wait! In GLS (1988), TH(G) is the theta body of G (bounded by alpha(G) <= vartheta(G)), so:
      TH(G) = { x >= 0 : exists (n+1)x(n+1) Y >= 0, Y_{00}=1, Y_{0i}=Y_{ii}=x_i, Y_{ij}=0 for (i,j) in E(G) }!
    Wait check both! If Y_{ij} = 0 for (i,j) in E(G), then sum_{i,j in S}? Wait if S is an independent set of G, then (i,j) not in E(G) for ALL i,j in S!
    Then x = 1_S gives Y = [1, 1_S^T; 1_S, 1_S 1_S^T] >= 0, which has Y_{ij} = 1 on NON-edges and 0 whenever x_i=0 or x_j=0, so 1_S in TH(G) iff Y_{ij} = 0 on E(G)!
    AND what is max_{x in TH(G)} 1^T x?! It equals vartheta(G)!
    Wait: THEN TH(bar{G}) has Y_{ij} = 0 for (i,j) in E(bar{G}), i.e., for NON-edges of G!
    AND STAB(G)^o = TH(bar{G})? No: antiblocker of STAB(G) = conv{1_S : S in IS(G)} is { x >= 0 : s^T x <= 1 forall S in IS(G) } = QSTAB(G) / fractional clique polytope? Wait:
    Antiblocker of conv{1_S : S indep in G} = { x >= 0 : sum_{i in S} x_i <= 1 forall S in IS(G) } = STAB(G)^o = CLIQUE(bar{G})? Wait: an independent set S in G IS a clique in bar{G}! So STAB(G)^o contains TH(bar{G})!
    Let's verify at x = (1/alpha(G)) * 1:
      - sum_{i in S} (1/alpha) <= 1 trivially, so (1/alpha) * 1 in STAB(G)^o!
      - What is t = gauge_{TH(bar{G})}(x)? We need Y_{00} = t, Y_{0i} = Y_{ii} = x_i, Y_{ij} = 0 for (i,j) in E(bar{G}) (i.e. i != j not in E(G))!
      Check: max_{(1/s)*x in TH(bar{G})} for x = 1 gives 1/s = theta(bar{G}) / n = 1 / theta(G)! Thus x = c * 1 in TH(bar{G}) iff c <= theta(G)/n? No: max_{Y in TH(bar{G})} sum x_i = theta(bar{G}), so c * n <= theta(bar{G}) = n / theta(G) => c <= 1 / theta(G)!
      And since alpha(G) <= theta(G), 1/theta(G) <= 1/alpha(G), so (1/alpha(G)) * 1 PROTRUDES OUTSIDE TH(bar{G}) by ratio theta(G) / alpha(G)!!
    THAT MATCHES 100%!
    Let's write lovasz_gauge_exact(A, x) solving:
      minimize t
      s.t. Y >= 0 ((n+1)x(n+1) symmetric PSD),
           Y[0,0] == t, Y[0,1:] == x, diag(Y)[1:] == x,
           Y[i+1, j+1] == 0 for every (i,j) in E(bar{G}) (i.e. i != j and A[i,j] == 0).
    """
    n = A.shape[0]
    Y = cp.Variable((n + 1, n + 1), symmetric=True)
    t = cp.Variable()
    cons = [Y >> 0, Y[0, 0] == t]
    for i in range(n):
        cons.append(Y[0, i + 1] == float(x[i]))
        cons.append(Y[i + 1, i + 1] == float(x[i]))
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(Y[i + 1, j + 1] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), prob.status
    return float(t.value)


def enumerate_antiblocker_vertices(A):
    n = A.shape[0]
    indep = all_indep_sets(A)
    # Halfspaces: a . x + b <= 0
    # x >= 0  -> -x_i <= 0
    # s^T x <= 1 -> s^T x - 1 <= 0
    hs = []
    for i in range(n):
        row = np.zeros(n + 1)
        row[i] = -1.0
        hs.append(row)
    for _, vec in indep:
        row = np.zeros(n + 1)
        row[:n] = vec
        row[n] = -1.0
        hs.append(row)
    hs = np.array(hs, dtype=float)
    interior = np.full(n, 0.05, dtype=float)
    hsi = HalfspaceIntersection(hs, interior)
    verts = hsi.intersections
    # Deduplicate & clean near-zeros
    verts = np.where(np.abs(verts) < 1e-11, 0.0, verts)
    # Keep strictly canonical unique vertices (rounded to 9 decimals for key)
    uniq = {}
    for v in verts:
        key = tuple(np.round(v, 8))
        if key not in uniq:
            uniq[key] = v
    return list(uniq.values()), indep


def analyze_graph(name, A):
    n = A.shape[0]
    verts, indep = enumerate_antiblocker_vertices(A)
    rows = []
    for v in verts:
        if np.max(v) < 1e-9:
            continue
        t_th = lovasz_gauge_exact(A, v)
        # Fourier shell norms on Z_n
        v_hat = np.fft.fft(v)
        # Real spectral energy per frequency k=0..floor(n/2)
        spec = {0: float(np.abs(v_hat[0]) ** 2 / n)}
        for k in range(1, (n - 1) // 2 + 1):
            spec[k] = float((np.abs(v_hat[k]) ** 2 + np.abs(v_hat[n - k]) ** 2) / n)
        tot_sq = float(np.sum(v ** 2))
        rows.append({
            "v": np.round(v, 6).tolist(),
            "l1": float(np.sum(v)),
            "sup_norm": float(np.max(v)),
            "nz": int(np.sum(v > 1e-7)),
            "t_TH": t_th,
            "spec_frac": {k: round(spec[k] / max(1e-15, tot_sq), 5) for k in spec},
        })
    rows.sort(key=lambda r: (-r["t_TH"], -r["l1"]))
    # Group into orbits (unique up to sorted v / (t_TH, l1, nz, spec_frac))
    orbits = {}
    for r in rows:
        sig = (round(r["t_TH"], 7), round(r["l1"], 7), r["nz"], tuple(sorted(np.round(r["v"], 5))), tuple(r["spec_frac"].items()))
        if sig not in orbits:
            orbits[sig] = {"rep": r, "count": 0}
        orbits[sig]["count"] += 1
    orb_list = sorted(orbits.values(), key=lambda o: -o["rep"]["t_TH"])
    print(f"\n=== {name} (n={n}, |IS|={len(indep)}, non0_verts={len(rows)}, orbits={len(orb_list)}) ===", flush=True)
    for idx_o, o in enumerate(orb_list[:15]):
        r = o["rep"]
        print(f"  orb#{idx_o:2d} (mult={o['count']:3d}): mu_TH={r['t_TH']:.8f}  sum={r['l1']:.5f}  nz={r['nz']}  v={r['v']}  spec={r['spec_frac']}", flush=True)
    return {"name": name, "n": n, "n_verts": len(rows), "orbits": orb_list}


def probe_c7_prod_c7c():
    """Check STAB(C_7 ⊠ C_7^c)^o along Kronecker/diagonal/product candidate rays against TH(bar(C_7 ⊠ C_7^c))!"""
    A7 = adj_c7()
    A7c = 1 - np.eye(7, dtype=int) - A7
    # Strong product adjacency on Z_7 x Z_7: (i1,j1)~(i2,j2) iff both <=1 step in G1,G2 & not equal
    N = 49
    Ap = np.zeros((N, N), dtype=int)
    for i1 in range(7):
        for j1 in range(7):
            u = 7 * i1 + j1
            for i2 in range(7):
                for j2 in range(7):
                    v = 7 * i2 + j2
                    if u == v:
                        continue
                    c1 = (i1 == i2) or (A7[i1, i2] == 1)
                    c2 = (j1 == j2) or (A7c[j1, j2] == 1)
                    if c1 and c2:
                        Ap[u, v] = 1
    # Test rays: uniform 1/7 (Wait: alpha(C7 ⊠ C7^c) = 7! Check max sum(x) in TH and in STAB^o!)
    print("\n=== C_7 ⊠ C_7^c (n=49) Exact Kronecker Protrusion Rays ===", flush=True)
    # Also compute exact alpha(C7 ⊠ C7^c) = 7 check and test several structured vectors x = x1 ⊗ x2
    #Wait: for any x1 in STAB(C7)^o and x2 in STAB(C7^c)^o, is x1 ⊗ x2 in STAB(C7 ⊠ C7^c)^o?
    # Test against exact maximum independent sets of C7 ⊠ C7^c (alpha=7)!
    # Let's test specific extremal x1 from C_7 and x2 from C_7^c
    v7_verts, _ = enumerate_antiblocker_vertices(A7)
    v7c_verts, _ = enumerate_antiblocker_vertices(A7c)
    # Pick top orbits of C_7 and C_7^c + uniform
    x_unif = np.full(49, 1.0 / 7.0)
    t_unif = lovasz_gauge_exact(Ap, x_unif)
    print(f"  Ray uniform (1/7)*1: mu_TH(x) = {t_unif:.8f} (expected = 1.00000000 since vartheta=7=alpha!)", flush=True)

    # Check non-uniform Kronecker rays x1 ⊗ x2? Wait: x1 ⊗ x2 needs s^T(x1 ⊗ x2) <= 1 forall S in IS(C_7 ⊠ C_7^c)!
    # We can enumerate ALL IS of size <= 7? Let's enumerate maximal IS or run fast branch-and-bound in <0.2s!
    # Or simpler: solve max_{S indep} s^T x with CP-SAT or small BnB! Actually N=49 is tiny for backtracking independent sets?
    # Wait even faster: max_indep_dot(Ap, x) via OR-Tools CP-SAT!
    from ortools.sat.python import cp_model
    def exact_max_indep_dot(x):
        m = cp_model.CpModel()
        vars_b = [m.NewBoolVar(f"x{i}") for i in range(49)]
        for i in range(49):
            for j in range(i + 1, 49):
                if Ap[i, j]:
                    m.AddBoolOr([vars_b[i].Not(), vars_b[j].Not()])
        SCALE = 10**6
        m.Maximize(sum(int(round(x[i] * SCALE)) * vars_b[i] for i in range(49)))
        sol = cp_model.CpSolver()
        st = sol.Solve(m)
        assert st == cp_model.OPTIMAL
        return sol.ObjectiveValue() / SCALE

    # Pick unique orbit reps of C_7 and C_7^c
    def top_reps(verts):
        seen = set(); out = []
        for v in verts:
            if np.max(v) < 1e-8:
                continue
            sig = (round(float(np.sum(v)), 5), int(np.sum(v > 1e-6)), tuple(sorted(np.round(v, 5))))
            if sig not in seen:
                seen.add(sig); out.append(v)
        return out

    reps7 = top_reps(v7_verts)
    reps7c = top_reps(v7c_verts)
    best_ratio = 1.0
    best_info = None
    for i, x1 in enumerate(reps7):
        for j, x2 in enumerate(reps7c):
            xk = np.kron(x1, x2)
            # Scale so xk in STAB(C7 ⊠ C7^c)^o exactly!
            s_max = exact_max_indep_dot(xk)
            xk_norm = xk / s_max
            t_th = lovasz_gauge_exact(Ap, xk_norm)
            if t_th > best_ratio:
                best_ratio = t_th
                best_info = (i, j, float(np.sum(x1)), float(np.sum(x2)), s_max, t_th, np.round(x1, 4).tolist(), np.round(x2, 4).tolist())
    print(f"  Best Kronecker vertex ray x1⊗x2 scaled to STAB^o: max mu_TH = {best_ratio:.8f} info={best_info}", flush=True)
    return {"t_unif": t_unif, "best_kron_ratio": best_ratio, "best_info": best_info}


def main():
    print("=== M4: DUAL CONVEX CORNER ANATOMY [GAP-UB2] (STAB^o vs TH(bar{G})) ===", flush=True)
    r5 = analyze_graph("C_5", adj_c5())
    A7 = adj_c7()
    r7 = analyze_graph("C_7", A7)
    A7c = 1 - np.eye(7, dtype=int) - A7
    r7c = analyze_graph("C_7^c", A7c)
    rp = probe_c7_prod_c7c()
    with open(OUT_DIR / "m4_dual_corner_geometry.json", "w") as f:
        json.dump({"C5": r5, "C7": r7, "C7c": r7c, "C7_prod_C7c": rp}, f, indent=2)
    print("\n[M4 DONE] -> m4_dual_corner_geometry.json", flush=True)


if __name__ == "__main__":
    main()
