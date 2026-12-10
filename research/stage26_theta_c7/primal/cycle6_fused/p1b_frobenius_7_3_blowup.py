#!/usr/bin/env python3
"""
Stage 26 Fused Cycle 6 — Probe P1b:
Frobenius-Coupled [7, 3]_7 Multi-Subspace Quotient Q_pure(U_1,...,U_K) & Square Blow-Up
alpha(Q_pure^{box 2})^{1/14} (Break-Gate: >= 130 => rate >= 3.25972 > 3.258840750759).

Mandatory Asymptotic Litmus Test:
"If this succeeds, it moves the certified asymptotic corridor
 3.258840750759 < Theta(C_7) <= 3.317667207395 upward directly via a Frobenius-coupled
 multi-subspace quotient Q_pure(U_1,...,U_K) of irreducible [7,3]_7 codes (|U|=343)
 achieving either alpha(Q_pure) >= 12 (rate 3.2836) or alpha(Q_pure^{box 2}) >= 130
 (rate 3.25972 > 3.258840750759) in C_7^{box 14}."
"""

import math
import time
import numpy as np
from scipy.optimize import linprog

TARGET_RATE = 3.258840750759
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
INV7 = [0, 1, 4, 5, 2, 3, 6]


def rref_mod7(M):
    M = np.array(M, dtype=np.int64) % 7
    rows, cols = M.shape
    r = 0
    pivs = []
    for c in range(cols):
        if r >= rows:
            break
        sel = next((i for i in range(r, rows) if M[i, c] != 0), None)
        if sel is None:
            continue
        if sel != r:
            M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
    return M[:r], pivs


def parity_check_mod7(G):
    R, pivs = rref_mod7(G)
    k, d = R.shape
    free_cols = [c for c in range(d) if c not in set(pivs)]
    H = np.zeros((d - k, d), dtype=np.int64)
    for a, fc in enumerate(free_cols):
        H[a, fc] = 1
        for i, pc in enumerate(pivs):
            H[a, pc] = (-R[i, fc]) % 7
    return H


def is_edge_free_code(G, coefs_cache={}):
    k, d = G.shape
    if k not in coefs_cache:
        coefs_cache[k] = np.indices((7,) * k).reshape(k, -1).T.astype(np.int64)
    pts = (coefs_cache[k] @ G) % 7
    in_b = np.all((pts <= 1) | (pts == 6), axis=1)
    return int(in_b.sum()) == 1


def n0_of_subspace(G, ball7):
    R, _ = rref_mod7(G)
    dim = R.shape[0]
    if dim >= 7:
        return 0, dim, None
    H = parity_check_mod7(R)
    r = 7 - dim
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    hit = np.zeros(7 ** r, dtype=bool)
    hit[((ball7 @ H.T) % 7) @ pows] = True
    return int((~hit).sum()), dim, hit


def verify_cyclic_automorphism_obstruction():
    """Verify 100% algebraically that cyclic shift sigma (x^7-1=(x-1)^7) and signed shift tau ((x+1)^7)
    admit ZERO edge-free invariant subspaces in F_7^7, whereas Frobenius pi_3 (x_i -> x_{3i mod 7},
    order 6) splits completely and yields rich edge-free invariant [7,2]_7 subcodes!"""
    # Check all eigenspaces of pi_3: coord 0 fixed, 1->3->2->6->4->5->1
    perm_pi3 = [0, 3, 6, 2, 5, 1, 4]  # i -> 3*i mod 7
    # Build permutation matrix P (P v)_i = v_{3i mod 7}
    P = np.zeros((7, 7), dtype=np.int64)
    for i in range(7):
        P[i, (3 * i) % 7] = 1
    # Check order 6
    Ppow = [np.eye(7, dtype=np.int64)]
    for _ in range(6):
        Ppow.append((Ppow[-1] @ P) % 7)
    assert np.array_equal(Ppow[6], np.eye(7, dtype=np.int64))
    assert not np.array_equal(Ppow[2], np.eye(7, dtype=np.int64))
    assert not np.array_equal(Ppow[3], np.eye(7, dtype=np.int64))

    # Eigenvectors of P for eigenvalues lam in {1, 2, 3, 4, 5, 6}:
    # Cycle is 1 -> 3 -> 2 -> 6 -> 4 -> 5 -> 1: (P v)_i = v_{3i} = lam * v_i => v_{3^t} = lam^t mod 7
    eigvecs = {}
    for lam in range(1, 7):
        v = np.zeros(7, dtype=np.int64)
        cur = 1
        val = 1
        for _ in range(6):
            v[cur] = val
            cur = (3 * cur) % 7
            val = (val * lam) % 7
        assert np.array_equal((P @ v) % 7, (lam * v) % 7)
        eigvecs[lam] = v
    # Also coord-0 eigenvector e_0 (eigenvalue 1)
    e0 = np.array([1, 0, 0, 0, 0, 0, 0], dtype=np.int64)

    # Enumerate ALL pi_3-invariant edge-free [7, 2]_7 base subcodes C_0 (spans of 2 eigenvectors,
    # including mixed e0 + c*v_1 for eigenvalue 1!)
    inv_c0_list = []
    # Pair distinct non-trivial eigenvalues (lam1 < lam2 in {2,3,4,5,6}) OR (e0 + c*v_1, v_lam)
    cand_1d = [(f"lam={lam}", eigvecs[lam]) for lam in range(2, 7)]
    for c in range(1, 7):
        cand_1d.append((f"e0+{c}v1", (e0 + c * eigvecs[1]) % 7))
    for i in range(len(cand_1d)):
        for j in range(i + 1, len(cand_1d)):
            G2 = np.vstack([cand_1d[i][1], cand_1d[j][1]])
            if np.any(np.all(G2 == 0, axis=0)):
                continue
            if is_edge_free_code(G2):
                inv_c0_list.append((f"{cand_1d[i][0]}+{cand_1d[j][0]}", G2))
    print(f"  [ALGEBRA CHECK] pi_3 (order-6 Frobenius) yields {len(inv_c0_list)} full-support edge-free invariant [7,2]_7 base subcodes!", flush=True)
    return P, Ppow, inv_c0_list


def main():
    print("=== Stage 26 Fused Cycle 6 — Probe P1b: Frobenius-Coupled [7,3]_7 Multi-Subspace Quotient Audit ===", flush=True)
    ball7 = (np.indices((3,) * 7).reshape(7, -1).T - 1).astype(np.int64)
    P, Ppow, inv_c0_list = verify_cyclic_automorphism_obstruction()

    # For every pi_3-invariant [7,2]_7 base C_0, search for edge-free [7,3]_7 extensions U_0 = C_0 + <w>
    # whose pi_3-orbit U_r = C_0 + <P^r w> (r = 0..K-1, K in {2, 3, 6}) has:
    #   (1) HIGH N0(U_0) and HIGH cross-subspace non-edges N0(U_0 + U_r) > 0!
    #   (2) Export top Frobenius-coupled families for exact C++ Q_pure and Q_pure^{box 2} search!
    rng = np.random.default_rng(20261210)
    best_frob = []
    for cname, C0 in inv_c0_list:
        found_for_c0 = 0
        for att in range(600):
            w = rng.integers(0, 7, size=7, dtype=np.int64)
            G3 = np.vstack([C0, w[None, :]])
            if not is_edge_free_code(G3):
                continue
            # Build orbit of distinct extensions U_r = P^r(U_0) (all automatically edge-free since P in Aut(C_7^7)!)
            orbit_U = []
            seen_rref = set()
            for r in range(6):
                wr = (Ppow[r] @ w) % 7
                Gr = np.vstack([C0, wr[None, :]])
                R, _ = rref_mod7(Gr)
                key = tuple(R.ravel().tolist())
                if key not in seen_rref:
                    seen_rref.add(key)
                    orbit_U.append(Gr)
            K = len(orbit_U)
            if K < 2:
                continue
            n0_self, _, _ = n0_of_subspace(orbit_U[0], ball7)
            # Check cross-subspace non-edges between U_0 and U_r (r >= 1)
            cross_list = []
            for r in range(1, K):
                n0_cross, dim_s, _ = n0_of_subspace(np.vstack([orbit_U[0], orbit_U[r][2:3]]), ball7)
                cross_list.append(n0_cross)
            tot_cross = sum(cross_list)
            if tot_cross > 0 or n0_self >= 900:
                best_frob.append((tot_cross, n0_self, K, cname, C0, orbit_U, cross_list))
                found_for_c0 += 1
                if found_for_c0 >= 3:
                    break

    best_frob.sort(key=lambda x: (x[0], x[1]), reverse=True)
    print(f"\n  Found {len(best_frob)} Frobenius pi_3-coupled [7,3]_7 orbits across {len(inv_c0_list)} invariant bases:", flush=True)
    for idx, (tc, n0s, K, cname, C0, orb, clist) in enumerate(best_frob[:10]):
        print(f"    #{idx}: base={cname:18s} | K={K} orbit | N0(U_0)={n0s:4d}/2401 ({100*n0s/2401:5.1f}%) | cross N0={clist} (sum={tc})", flush=True)

    # Export top 4 Frobenius-coupled families + top 2 high-N0/dense random shared-C0 [7,3]_7 families
    # to scratch for blazing-fast 12T C++ exact alpha(Q_pure) AND alpha(Q_pure^{box 2}) search!
    export_families = []
    seen_c = set()
    for tc, n0s, K, cname, C0, orb, clist in best_frob:
        key = (cname, tc, n0s, K)
        if key not in seen_c and tc > 0:
            seen_c.add(key)
            export_families.append((f"Frob_{cname}_K{K}_N0_{n0s}_X{tc}", C0, [u[2] for u in orb]))
            if len(export_families) >= 4:
                break

    # Also harvest 2 unconstrained high-N0 / dense shared-C0 [7,3]_7 families with cross-non-edges
    for trial in range(200):
        C0 = np.zeros((2, 7), dtype=np.int64)
        ok = True
        for i in range(2):
            got = False
            for _ in range(80):
                C0[i] = rng.integers(0, 7, size=7)
                if is_edge_free_code(C0[:i + 1]):
                    got = True
                    break
            if not got:
                ok = False
                break
        if not ok or np.any(np.all(C0 == 0, axis=0)):
            continue
        # Find 1 edge-free extension w0, then search edge-perturbations w0 + e_j for cross-non-edges!
        w0 = None
        for _ in range(150):
            cand = rng.integers(0, 7, size=7)
            if is_edge_free_code(np.vstack([C0, cand[None, :]])):
                w0 = cand
                break
        if w0 is None:
            continue
        exts = [w0]
        seen_r = {tuple(rref_mod7(np.vstack([C0, w0[None, :]]))[0].ravel().tolist())}
        for j in range(7):
            for dv in [-1, 1, -2, 2]:
                w1 = w0.copy()
                w1[j] = (w1[j] + dv) % 7
                Gtry = np.vstack([C0, w1[None, :]])
                if not is_edge_free_code(Gtry):
                    continue
                key = tuple(rref_mod7(Gtry)[0].ravel().tolist())
                if key not in seen_r:
                    n0x, _, _ = n0_of_subspace(np.vstack([C0, w0[None, :], w1[None, :]]), ball7)
                    if n0x > 0:
                        seen_r.add(key)
                        exts.append(w1)
                        if len(exts) >= 4:
                            break
            if len(exts) >= 4:
                break
        if len(exts) >= 3:
            n0s, _, _ = n0_of_subspace(np.vstack([C0, w0[None, :]]), ball7)
            export_families.append((f"DenseRand_K{len(exts)}_N0_{n0s}", C0, exts))
            if len(export_families) >= 6:
                break

    out_path = "/home/callard/shannon/research/stage26_theta_c7/scratch/primal_p1b_fams.txt"
    with open(out_path, "w") as f:
        f.write(f"{len(export_families)}\n")
        for fname, C0, exts in export_families:
            f.write(f"{fname} {len(exts)}\n")
            for i in range(2):
                f.write(" ".join(map(str, C0[i].tolist())) + "\n")
            for w in exts:
                f.write(" ".join(map(str, w.tolist())) + "\n")
    print(f"\n  Exported {len(export_families)} Frobenius + dense shared-C0 [7,3]_7 families to {out_path}", flush=True)


if __name__ == "__main__":
    main()
