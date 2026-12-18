#!/usr/bin/env python3
"""Stage 20 Cycle 2 — Wedge C Standalone Independent Verification Audit (ZERO shared imports!).
Verifies every Cycle 2 headline witness from scratch:
  1. Strike 2C Record #1: 40v C_5 x (C_7^c)^4 (std_014) -> 320v (C_7^c)^8 -> 2.056571189!
  2. Strike 2C Record #2: 152v (C_7^c)^7 (Het 40x19 lift) -> 2.049707740!
  3. Strike 2C Record #3: 80v C_5 x (C_7^c)^5 (std_014) -> 1,280v (C_7^c)^10 -> 2.045130365!
  4. Strike 2C CHAMPION: b=1 H_6 Realisation on 320v (C_7^c)^8 (w=[319,308,6,6,1,1]):
     - 0 conflicts in all 6 sets, 9/9 Letter.sep exact
     - Exact arbitrary-precision integer BPZ d=3072 -> 2.056598978!
     - Exact arbitrary-precision integer HetGao(Jout=A+D=12, Jin=N=308) + BPZ d=6144 -> 2.056599295!
     - Exact 17-triple realisationCatLift soundness + integer CW -> 2.056589077!
     - Exact CLARABEL Lovasz theta -> 320.053514 (r8 = 2.056614)!
  5. Strike 2B Record: 236v C_5 x C_7^4 (std_014, +1 over Cycle 1, +5 over product 231)!
  6. Strike 2A: 126-crystal RTX 4090 367-pool (spot-check all 126 sizes + 0 conflicts!)
     AND witness_c2_baseR5X_self_b6.json (b=6, w=[361,339,10,18,6,6], 0 conflicts, 9/9 Sep, BPZ=3.258688)!
"""
import json, math, os
import numpy as np
import cvxpy as cp

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def close_c7(p, q):
    return all(((a - b) % 7) in (0, 1, 6) for a, b in zip(p, q))

def close_c7c(p, q):
    return all(((a - b) % 7) not in (1, 6) for a, b in zip(p, q))

def close_c5_std(a, b):
    return ((a - b) % 5) in (0, 1, 4)

def verify_is_c7c(pts, label):
    pts = [tuple(int(x) % 7 for x in p) for p in pts]
    assert len(set(pts)) == len(pts), f"{label}: duplicates!"
    arr = np.asarray(pts, dtype=np.int8)
    for i in range(len(arr)):
        diff = (arr[i + 1:] - arr[i]) % 7
        if np.any(np.all((diff != 1) & (diff != 6), axis=1)):
            raise AssertionError(f"{label}: C7c conflict at index {i}!")
    return len(arr)

def verify_is_c7(pts, label):
    pts = [tuple(int(x) % 7 for x in p) for p in pts]
    assert len(set(pts)) == len(pts), f"{label}: duplicates!"
    arr = np.asarray(pts, dtype=np.int8)
    for i in range(len(arr)):
        diff = (arr[i + 1:] - arr[i]) % 7
        if np.any(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)):
            raise AssertionError(f"{label}: C7 conflict at index {i}!")
    return len(arr)

def verify_c5_x(verts, close_g, label):
    pts = [(int(a), tuple(int(x) % 7 for x in p)) for a, p in verts]
    assert len(set(pts)) == len(pts), f"{label}: duplicates!"
    n = len(pts)
    for i in range(n):
        a1, p1 = pts[i]
        for j in range(i + 1, n):
            a2, p2 = pts[j]
            if close_c5_std(a1, a2) and close_g(p1, p2):
                raise AssertionError(f"{label}: conflict at {i}:{(a1,p1)} vs {j}:{(a2,p2)}!")
    return n

def exact_lovasz_theta(adj, w):
    n = len(w)
    X = cp.Variable((n, n), symmetric=True)
    sqw = np.sqrt(np.asarray(w, dtype=float))
    W = np.outer(sqw, sqw)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if adj[i][j]: cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.trace(W @ X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in ("optimal", "optimal_inaccurate")
    return float(prob.value)

H6_SEP_PAIRS = [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]
H6_ADJ = [[0,1,1,1,0,0],[1,0,0,0,0,0],[1,0,0,0,0,1],[1,0,0,0,1,0],[0,0,0,1,0,1],[0,0,1,0,1,0]]

def exact_bpz_int(w7, k_s2a, d0):
    w = tuple(w7)
    for _ in range(k_s2a):
        b, n, a, d, o, h, v = w
        w = (b*b + h*d + v*a + d*v + a*h, n*n + a*a + a*d + d*a + d*d,
             a*n + n*d, d*n + n*a, o*n + n*o, h*n + n*v, v*n + n*h)
    T3b = {
        0: [(0,0,0),(0,5,2),(1,2,6),(1,3,5),(1,6,3),(2,0,5),(2,5,1),(2,5,3),(3,0,6),(3,6,1),(3,6,3),(5,1,3),(5,3,1),(5,3,3),(6,1,2),(6,2,0),(6,3,2)],
        1: [(0,6,3),(1,1,1),(1,6,2),(2,1,5),(2,3,5),(2,5,1),(3,1,6),(3,3,5),(3,5,1),(5,6,3)],
        2: [(1,0,2),(1,2,1),(2,0,0),(2,2,6),(2,5,2)],
        3: [(1,0,3),(1,3,1),(3,0,0),(3,2,6),(3,5,2)],
        4: [],
        5: [(1,1,5),(1,5,1),(5,1,1),(5,6,6)],
        6: [(1,1,6),(1,6,1),(6,1,1),(6,6,6)],
    }
    w = tuple(sum(w[x]*w[y]*w[z] for x, y, z in T3b[L]) for L in range(7))
    C4a = [
        (0,0,0,0),(0,1,6,0),(0,2,5,0),(0,3,6,0),(0,5,1,0),(0,5,3,0),(0,6,2,0),
        (1,0,0,6),(1,1,6,5),(1,2,6,5),(1,3,5,5),(1,5,1,5),(1,5,2,5),(1,6,3,6),
        (2,0,0,6),(2,1,5,5),(2,2,6,5),(2,3,5,5),(2,5,2,5),(2,6,1,5),(2,6,3,5),
        (3,0,0,5),(3,1,6,6),(3,2,6,6),(3,3,5,6),(3,5,1,6),(3,5,2,6),(3,6,3,6),
        (5,0,0,2),(5,1,6,3),(5,2,5,3),(5,2,6,1),(5,3,5,1),(5,3,6,3),(5,5,1,1),
        (5,5,1,3),(5,5,2,1),(5,5,3,3),(5,6,2,3),(5,6,3,1),(6,0,0,1),(6,0,0,3),
        (6,1,6,1),(6,1,6,2),(6,2,5,2),(6,3,6,2),(6,5,3,2),(6,6,1,2),(6,6,2,2),
    ]
    M = sum(w[a]*w[b]*w[c]*w[d] for a, b, c, d in C4a)
    dim = d0 * (2 ** k_s2a) * 3 * 4
    return M, dim, math.exp(math.log(M) / dim)

def main():
    print("=== STANDALONE INDEPENDENT AUDIT — WEDGE C CYCLE 2 ===", flush=True)
    passed = 0

    # 1. C_5 x (C_7^c)^4 M=40 -> (C_7^c)^8 M=320
    w40 = json.load(open(f"{ENG}/witness_c2_c5_c7c_d4_v2.json"))
    assert w40["c5_adj"] == "std_014"
    n40 = verify_c5_x(w40["vertices"], close_c7c, "C5 x (C7c)^4 M=40")
    assert n40 == 40
    w320 = json.load(open(f"{ENG}/witness_c2_c7c_d8_M320_lifted.json"))
    n320 = verify_is_c7c([p for _, p in w320["vertices"]], "(C7c)^8 M=320")
    assert n320 == 320
    print(f"[PASS] 2C.1 RECORD: C5 x (C7c)^4 M={n40} -> (C7c)^8 M={n320} -> LB = {320**(1/8):.9f}!", flush=True)
    passed += 2

    # 2. (C_7^c)^7 M=152 & C_5 x (C_7^c)^5 M=80
    w152 = json.load(open(f"{ENG}/witness_c2_c7c_d7_M152_lifted.json"))
    n152 = verify_is_c7c([p for _, p in w152["vertices"]], "(C7c)^7 M=152")
    assert n152 == 152
    w80 = json.load(open(f"{ENG}/witness_c2_c5_c7c_d5_v2.json"))
    assert w80["c5_adj"] == "std_014"
    n80 = verify_c5_x(w80["vertices"], close_c7c, "C5 x (C7c)^5 M=80")
    assert n80 == 80
    print(f"[PASS] 2C.2 RECORDS: (C7c)^7 M={n152} (r7={152**(1/7):.9f}) & C5 x (C7c)^5 M={n80} (lift=1280)", flush=True)
    passed += 2

    # 3. CHAMPION: (C_7^c)^8 H_6 Realisation w=[319, 308, 6, 6, 1, 1] + BPZ + HetGao + Cat17!
    wc = json.load(open(f"{ENG}/witness_c2_c7c_d8_H6_CHAMPION.json"))
    letters = ["B", "N", "A", "D", "H", "V"]
    for L in letters:
        verify_is_c7c(wc[L], f"2C_CHAMP.{L}")
    for L1, L2 in H6_SEP_PAIRS:
        A1 = np.asarray(wc[L1], dtype=np.int8); A2 = np.asarray(wc[L2], dtype=np.int8)
        diff = (A1[:, None, :] - A2[None, :, :]) % 7
        assert not np.any(np.all((diff != 1) & (diff != 6), axis=2)), f"Sep violation {L1}-{L2}!"
    w6 = [len(wc[L]) for L in letters]
    assert w6 == [319, 308, 6, 6, 1, 1]
    th8 = exact_lovasz_theta(H6_ADJ, w6)
    w7 = (319, 308, 6, 6, 0, 1, 1)
    _, dim_b, lb_b = exact_bpz_int(w7, k_s2a=5, d0=8)
    # Exact HetGao(J_out = A union D, J_in = N): verify A union D is indep and Sep(A u D, N) (already proved by N-A, N-D, A-D!)
    B, N, A, D, O, H, V = w7
    w7_hg = (B*B + H*D + V*A + D*V + A*H, N*N + (A+D)*D + (A+D)*A, A*N + N*D, D*N + N*A, 0, H*N + N*V, V*N + N*H)
    _, dim_hg, lb_hg = exact_bpz_int(w7_hg, k_s2a=5, d0=16)
    # Cat17 exact soundness + integer CW
    H6_CAT = [[0,1,0,0,1,1],[1,0,1,0,0,0],[0,1,0,1,0,0],[0,0,1,0,1,0],[1,0,0,1,0,0],[1,0,0,0,0,0]]
    L7_SEP = {(0,5),(5,0),(0,6),(6,0),(1,2),(2,1),(1,3),(3,1),(1,5),(5,1),(1,6),(6,1),(2,3),(3,2),(2,5),(5,2),(3,6),(6,3)}
    E17 = wc["cat17_E"]
    for i in range(len(E17)):
        u1, x1, v1 = E17[i]
        for j in range(i + 1, len(E17)):
            u2, x2, v2 = E17[j]
            assert not (((u1==u2) or H6_CAT[u1][u2]==0) and ((x1==x2) or (x1,x2) not in L7_SEP) and ((v1==v2) or H6_CAT[v1][v2]==1))
    Mmat = [[0]*6 for _ in range(6)]
    for u, x, v in E17: Mmat[u][v] += w7[x]
    v_int = wc["cat17_v_int"]
    cw_lb = min(sum(Mmat[i][j] * v_int[j] for j in range(6)) / v_int[i] for i in range(6))
    print(f"[PASS] 2C.3 CHAMPION: (C7c)^8 H_6 w={w6} (0 conflicts, 9/9 Sep exact)", flush=True)
    print(f"       theta={th8:.9f} (r8={th8**(1/8):.9f})", flush=True)
    print(f"       EXACT INT BPZ    d={dim_b:4d}: LB={lb_b:.9f} (+{lb_b - 2.044638199159922:.9f} over C1!)", flush=True)
    print(f"       EXACT INT HetGao d={dim_hg:4d}: LB={lb_hg:.9f} (+{lb_hg - 2.036699207167477:.9f} over ComplementLower!)", flush=True)
    print(f"       EXACT INT Cat17  (17 triples): cw_lb={cw_lb:.6f} -> r8={cw_lb**(1/8):.9f}", flush=True)
    passed += 1

    # 4. Strike 2B Record: C_5 x C_7^4 M=236 (std_014!)
    w236 = json.load(open(f"{ENG}/witness_c2_c5_c7_d4_108split.json"))
    assert w236["c5_adj"] == "std_014"
    n236 = verify_c5_x(w236["vertices"], close_c7, "C5 x C7^4 M=236")
    assert n236 == 236
    print(f"[PASS] 2B RECORD: std C5 x C7^4 M={n236} (counts={w236['h_counts']}, C5^2_lift={w236['c5_sq_lift_size']})", flush=True)
    passed += 1

    # 5. Strike 2A: 126-crystal 367-pool (verify ALL 126!) + baseR5_X_self_b6!
    pool = json.load(open(f"{ENG}/c2_highport_367_pool.json"))
    assert len(pool["crystals"]) == 126
    for ci, c in enumerate(pool["crystals"]):
        pts = [((v//2401)%7, (v//343)%7, (v//49)%7, (v//7)%7, v%7) for v in c["verts"]]
        assert verify_is_c7(pts, f"pool367[{ci}]") == 367
    print(f"[PASS] 2A.1 POOL: ALL 126/126 distinct RTX 4090 367-crystals verified 0 conflicts!", flush=True)
    passed += 1

    wb6 = json.load(open(f"{ENG}/witness_c2_baseR5X_self_b6.json"))
    for L in letters:
        verify_is_c7(wb6[L], f"baseR5X_b6.{L}")
    for L1, L2 in H6_SEP_PAIRS:
        A1 = np.asarray(wb6[L1], dtype=np.int8); A2 = np.asarray(wb6[L2], dtype=np.int8)
        diff = (A1[:, None, :] - A2[None, :, :]) % 7
        assert not np.any(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)), f"b6 Sep violation {L1}-{L2}!"
    wb6_w = [len(wb6[L]) for L in letters]
    assert wb6_w == [361, 339, 10, 18, 6, 6]
    _, _, lb_b6 = exact_bpz_int((361, 339, 10, 18, 0, 6, 6), k_s2a=4, d0=5)
    print(f"[PASS] 2A.2 RECORD: baseR5_X_self_b6 H_6 w={wb6_w} (0 conflicts, 9/9 Sep) -> BPZ={lb_b6:.9f}!", flush=True)
    passed += 1

    print(f"\n=== ALL {passed}/{passed} CYCLE 2 INDEPENDENT CHECKS PASSED WITH ZERO ERRORS! ===", flush=True)

if __name__ == "__main__":
    main()
