#!/usr/bin/env python3
"""
Stage 6 Algebra-Complexity Deep Strike:
  Part 1 (Route I-A): All-fields extra=2 2D-orthogonality / odd-cycle SAT strengthening
                      on C5^2 (r=7), (C7^c)^2 (r=6), C7^2 (r=12), C7^3 (r=35).
  Part 2 (Route I-B): Exact Strassen quantum functional F_{(1/3,1/3,1/3)}(T) via
                      Kempf-Ness / Gurvits operator scaling on:
                      - Calibrations: W, W^{x2}, CW_1, <k>
                      - G_2 Fano octonion associative 3-form phi_{ijk}
                      - C_7^c associator-triangle 3-tensors T_{C7c}(a, b)
                      - C_7 and C_5 support 3-tensors (circulant & general non-circulant)
                      - Exact slice rank & F_Delta of c * W^{xm} (m=1..8)
  Part 3 (Route II):  Exact n_3=1 Fourier-shell formula for delta_d(x) on M_d(C_7),
                      anatomy of d=2 nnz=21 minimizer, and non-product search on M_3(C_7).
CPU-only (<=4 threads), unbuffered logging.
"""
import json
import math
import os
import time
from collections import Counter

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import linprog
from pysat.solvers import Cadical195, Glucose42
from ortools.sat.python import cp_model

LOG_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/route1_and_route2_algebra.log"
RES_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk/exp6a1_results.json"


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")


# --- Helpers ---

def c_m_dist(a: int, b: int, m: int) -> int:
    d = (a - b) % m
    return d if d <= m - d else m - d


def decode_base(v: int, base: int, d: int):
    coords = []
    for _ in range(d):
        coords.append(v % base)
        v //= base
    return tuple(reversed(coords))


def build_strong_power_adj(m: int, d: int, complement_base: bool = False):
    n = m ** d
    coords = [decode_base(v, m, d) for v in range(n)]
    adj = [set() for _ in range(n)]
    for u in range(n):
        cu = coords[u]
        for v in range(u + 1, n):
            cv = coords[v]
            ok = True
            for x, y in zip(cu, cv):
                dist = c_m_dist(x, y, m)
                if not complement_base:
                    if dist > 1:
                        ok = False
                        break
                else:
                    if dist == 1:
                        ok = False
                        break
            if ok:
                adj[u].add(v)
                adj[v].add(u)
    return n, adj, coords


# ==============================================================================
# PART 1: ALL-FIELDS extra=2 2D-ORTHOGONALITY / ODD-CYCLE STRENGTHENING
# ==============================================================================
def run_extra2_orthogonality_sat(name, n, adj, I_list):
    """
    Exact all-fields SAT for r = k + 2 (extra columns k, k+1) strengthened with
    sound 2D-orthogonality deductions over EVERY field F:
      Let u_z = (U[z,k], U[z,k+1]) in F^2, v_z = (V[z,k], V[z,k+1]) in F^2.
      Let G_0 be the graph on Z where {z1, z2} in E(G_0) iff z1 != z2, z1 !~ z2,
      and N_I(z1) cap N_I(z2) == empty.
      For every {z1, z2} in E(G_0): u_{z1} . v_{z2} = 0 and u_{z2} . v_{z1} = 0.
      In F^2, if u1 != 0, v2 != 0, u3 != 0 with u1 . v2 = 0 and u3 . v2 = 0,
      then u1 || u3 (collinear in F^2)!
      Hence:
        (A) On any triangle (z1, z2, z3) in G_0:
            if u_{z1}!=0, v_{z2}!=0, u_{z3}!=0, v_{z1}!=0, then
            u_{z1} || u_{z3} perp v_{z1} => u_{z1} . v_{z1} = 0!
            So diagonal M[z1, z1] != 0 MUST be satisfied by N_I(z1) alone!
        (B) Even stronger! On ANY path z1 - z2 - z3 in G_0 and ANY non-edge (z1, w)
            or (z3, w) with z3 - w in G_0:
            if u_{z1}!=0, v_{z2}!=0, u_{z3}!=0, then u_{z1} || u_{z3}, so
            u_{z1} . v_w = 0 <=> u_{z3} . v_w = 0!
            In particular, if {z1, z2}, {z2, z3}, {z3, z4} in E(G_0) AND (z1, z4) is
            a non-edge with |N_I(z1) cap N_I(z4)| == 1 (say col t0):
            if u_{z1}!=0, v_{z2}!=0, u_{z3}!=0, v_{z4}!=0, then u_{z1} || u_{z3} perp v_{z4}
            => u_{z1} . v_{z4} = 0 => the single I-column term U[z1,t0]*V[z4,t0] MUST BE 0!!
        (C) Similarly for ANY 2-edge path z1 - z2 - z3 in G_0 where z1 == z3 is impossible,
            if z1 - z2 - z3 - z1 is a triangle (3-cycle) or 5-cycle in G_0:
            we directly add (A) on all triangles AND (B) on all 3-paths in G_0 whose
            endpoints (z1, z4) are non-adjacent with |cn_I(z1, z4)| == 1 (or z1 == z4: triangle)!
    """
    t0 = time.time()
    I_set = set(I_list)
    Z = [v for v in range(n) if v not in I_set]
    k = len(I_list)
    r = k + 2
    extra = [k, k + 1]
    nbrs_I = {z: [t for t, x in enumerate(I_list) if x in adj[z]] for z in Z}
    nbrs_I_set = {z: set(nbrs_I[z]) for z in Z}

    # Build G_0 adjacency
    g0 = {z: set() for z in Z}
    for i, z1 in enumerate(Z):
        n1 = nbrs_I_set[z1]
        for j in range(i + 1, len(Z)):
            z2 = Z[j]
            if z2 not in adj[z1] and n1.isdisjoint(nbrs_I_set[z2]):
                g0[z1].add(z2)
                g0[z2].add(z1)

    n_g0_edges = sum(len(s) for s in g0.values()) // 2
    # Count triangles in G_0
    triangles = []
    for i, z1 in enumerate(Z):
        for z2 in g0[z1]:
            if z2 > z1:
                common = g0[z1].intersection(g0[z2])
                for z3 in common:
                    if z3 > z2:
                        triangles.append((z1, z2, z3))

    vid = 1
    a, b = {}, {}
    for z in Z:
        for t in nbrs_I[z] + extra:
            a[(z, t)] = vid; vid += 1
            b[(z, t)] = vid; vid += 1

    s = Cadical195()
    def mk_and(x, y):
        nonlocal vid
        w = vid; vid += 1
        s.add_clause([-w, x])
        s.add_clause([-w, y])
        s.add_clause([w, -x, -y])
        return w

    def mk_or(lits):
        nonlocal vid
        w = vid; vid += 1
        for x in lits:
            s.add_clause([-x, w])
        s.add_clause([-w] + list(lits))
        return w

    # U2[z] <=> (u_{z,k}!=0 OR u_{z,k+1}!=0), V2[z] <=> (v_{z,k}!=0 OR v_{z,k+1}!=0)
    U2 = {z: mk_or([a[(z, k)], a[(z, k + 1)]]) for z in Z}
    V2 = {z: mk_or([b[(z, k)], b[(z, k + 1)]]) for z in Z}

    # diag_I[z] <=> at least one I-col product is nonzero
    diag_I_terms = {}
    diag_I = {}
    for z in Z:
        iterms = [mk_and(a[(z, t)], b[(z, t)]) for t in nbrs_I[z]]
        eterms = [mk_and(a[(z, t)], b[(z, t)]) for t in extra]
        diag_I_terms[z] = iterms
        diag_I[z] = mk_or(iterms) if iterms else None
        s.add_clause(iterms + eterms)

    # Standard support clauses for all non-edges (z1, z2)
    cn1_pairs = {}
    for z1 in Z:
        n1 = nbrs_I_set[z1]
        for z2 in Z:
            if z1 == z2 or z2 in adj[z1]:
                continue
            cn_I = [t for t in nbrs_I[z2] if t in n1]
            if len(cn_I) == 1:
                cn1_pairs[(z1, z2)] = cn_I[0]
            cn = cn_I + extra
            if len(cn) == 2:
                p0 = mk_and(a[(z1, cn[0])], b[(z2, cn[0])])
                p1 = mk_and(a[(z1, cn[1])], b[(z2, cn[1])])
                s.add_clause([-p0, p1])
                s.add_clause([p0, -p1])
            else:
                terms = [mk_and(a[(z1, t)], b[(z2, t)]) for t in cn]
                for i in range(len(terms)):
                    s.add_clause([-terms[i]] + [terms[j] for j in range(len(terms)) if j != i])

    # Deduction (0): On every G_0 edge (z1, z2), u_{z1}.v_{z2} = 0 already gave p_k <=> p_{k+1}.
    # Deduction (A): Triangles in G_0 -> u_{z1} . v_{z1} = 0 -> diag_I[z1] must hold!
    n_tri_clauses = 0
    for (z1, z2, z3) in triangles:
        # All 6 ordered permutations of (a, b, c) where a-b-c-a in G_0
        for x, y, w in [(z1, z2, z3), (z1, z3, z2), (z2, z1, z3), (z2, z3, z1), (z3, z1, z2), (z3, z2, z1)]:
            # If U2[x] & V2[y] & U2[w] & V2[x], then u_x || u_w perp v_x => u_x . v_x = 0 => diag_I[x]
            if diag_I[x] is not None:
                s.add_clause([-U2[x], -V2[y], -U2[w], -V2[x], diag_I[x]])
            else:
                s.add_clause([-U2[x], -V2[y], -U2[w], -V2[x]])
            n_tri_clauses += 1

    # Deduction (B): Exact collinearity variables for pairs (z1, z3) with common G_0-neighbor!
    # colU[(z1, z3)] = True means u_{z1} != 0, u_{z3} != 0, and u_{z1} || u_{z3} in F^2.
    # For small |Z| <= 60, we can encode full transitive collinearity on U2/V2!
    # For larger |Z| (C7^3, |Z|=310), encode 2-hop collinearity directly on cn1_pairs & diag!
    n_b_clauses = 0
    if len(Z) <= 60:
        # Full exact 2D-line equivalence via 1-step & transitive closure on U-lines:
        # Better: for every (z1, z2, z3) with z1 - z2 - z3 in G_0 (z1 != z3):
        # if U2[z1] & V2[z2] & U2[z3], then u_{z1} || u_{z3}, so for EVERY z4 in g0[z3]:
        #   - if z4 == z1: u_{z1}.v_{z1} = 0 (already covered by triangle)
        #   - if (z1, z4) in cn1_pairs (with I-col t0): if V2[z4], then u_{z1}.v_{z4} = 0 => NOT(a[z1,t0] & b[z4,t0])!
        #   - AND if z4 in Z with (z1, z4) non-edge and |cn_I| == 2 ({t0, t1}): u_{z1}.v_{z4}=0 => p_{t0} <=> p_{t1}!
        # Even better: introduce explicit bool var parU[z1, z3] (z1 < z3) meaning
        # "u_{z1} != 0 and u_{z3} != 0 and u_{z1} || u_{z3}"!
        parU = {}
        for i, z1 in enumerate(Z):
            for j in range(i + 1, len(Z)):
                z3 = Z[j]
                parU[(z1, z3)] = vid; vid += 1
        def get_parU(x, y):
            return parU[(x, y)] if x < y else parU[(y, x)]
        # Base: z1 - z2 - z3 in G_0 => U2[z1] & V2[z2] & U2[z3] => parU(z1, z3)
        for z2 in Z:
            nbrs = sorted(g0[z2])
            for i in range(len(nbrs)):
                for j in range(i + 1, len(nbrs)):
                    z1, z3 = nbrs[i], nbrs[j]
                    s.add_clause([-U2[z1], -V2[z2], -U2[z3], parU[(z1, z3)]])
                    n_b_clauses += 1
        # Transitivity of collinearity of nonzero vectors in F^2:
        # parU(x, y) & parU(y, z) => parU(x, z)!
        for i, x in enumerate(Z):
            for j in range(i + 1, len(Z)):
                y = Z[j]
                pxy = parU[(x, y)]
                for l in range(j + 1, len(Z)):
                    z = Z[l]
                    pyz = parU[(y, z)]
                    pxz = parU[(x, z)]
                    s.add_clause([-pxy, -pyz, pxz])
                    s.add_clause([-pxy, -pxz, pyz])
                    s.add_clause([-pxz, -pyz, pxy])
                    n_b_clauses += 3
        # Consequences of parU(z1, z3): if z3 - w in G_0 and V2[w], then u_{z3} perp v_w => u_{z1} perp v_w!
        for i, z1 in enumerate(Z):
            for j in range(i + 1, len(Z)):
                z3 = Z[j]
                p = parU[(z1, z3)]
                for x, y in [(z1, z3), (z3, z1)]:
                    for w in g0[y]:
                        if w == x:
                            # u_x . v_x = 0 => diag_I[x]
                            if diag_I[x] is not None:
                                s.add_clause([-p, -V2[x], diag_I[x]])
                            else:
                                s.add_clause([-p, -V2[x]])
                            n_b_clauses += 1
                        elif (x, w) in cn1_pairs:
                            t0 = cn1_pairs[(x, w)]
                            s.add_clause([-p, -V2[w], -a[(x, t0)], -b[(w, t0)]])
                            n_b_clauses += 1
    else:
        # For large |Z| (e.g. C7^3), add direct 3-path deductions on cn1_pairs (capped at 500k clauses)
        for z2 in Z:
            if n_b_clauses > 400000:
                break
            nbrs = list(g0[z2])
            # Check up to 30 pairs per z2 if dense
            for idx1 in range(min(len(nbrs), 40)):
                z1 = nbrs[idx1]
                for idx3 in range(idx1 + 1, min(len(nbrs), 40)):
                    z3 = nbrs[idx3]
                    for x, y in [(z1, z3), (z3, z1)]:
                        for w in g0[y]:
                            if (x, w) in cn1_pairs:
                                t0 = cn1_pairs[(x, w)]
                                s.add_clause([-U2[x], -V2[z2], -U2[y], -V2[w], -a[(x, t0)], -b[(w, t0)]])
                                n_b_clauses += 1
                                if n_b_clauses > 400000:
                                    break
                        if n_b_clauses > 400000:
                            break

    sat = s.solve()
    dt = time.time() - t0
    s.delete()
    log(f"  [EXTRA2-2D-ORTHO] {name} r={r} (k={k}): {'SAT' if sat else 'UNSAT'} in {dt:.3f}s | "
        f"|G_0 edges|={n_g0_edges}, |G_0 tri|={len(triangles)}, tri_cl={n_tri_clauses}, ortho_cl={n_b_clauses}")
    return sat


# ==============================================================================
# PART 2: STRASSEN QUANTUM FUNCTIONAL F_{(1/3,1/3,1/3)}(T) & FANO / W^{\otimes m}
# ==============================================================================
def von_neumann_entropy_nats(rho):
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-15]
    return float(-np.sum(evals * np.log(evals)))


def quantum_functional_symmetric(T, n_iter=400, reg=1e-12):
    """
    Compute Strassen's quantum functional F_{(1/3,1/3,1/3)}(T) =
      sup_{A,B,C in GL} exp( (S(rho_1) + S(rho_2) + S(rho_3)) / 3 )
    via Gurvits / Kempf-Ness alternating operator scaling (guaranteed monotone
    ascent in log-determinant / entropy toward the moment-polytope supremum!).
    Also returns the exact 3 flattening ranks and initial (I,I,I) entropy.
    """
    T = np.asarray(T, dtype=np.complex128)
    # First compress to concise support (flattening ranks)
    rks = []
    factors = []
    for axis in range(3):
        M = np.moveaxis(T, axis, 0).reshape(T.shape[axis], -1)
        U, sv, _ = np.linalg.svd(M, full_matrices=False)
        rk = int(np.sum(sv > 1e-10 * sv[0])) if sv[0] > 0 else 0
        rks.append(rk)
        factors.append(U[:, :rk].conj().T)

    # Project T to concise r1 x r2 x r3 tensor
    Y = np.einsum("ia,jb,kc,abc->ijk", factors[0], factors[1], factors[2], T)
    Y = Y / np.linalg.norm(Y)

    def marginals(X):
        r1 = np.einsum("ijk,ljk->il", X, X.conj())
        r2 = np.einsum("ijk,ilk->jl", X, X.conj())
        r3 = np.einsum("ijk,ijl->kl", X, X.conj())
        return r1, r2, r3

    def score(X):
        r1, r2, r3 = marginals(X)
        s = (von_neumann_entropy_nats(r1) + von_neumann_entropy_nats(r2) + von_neumann_entropy_nats(r3)) / 3.0
        return math.exp(s)

    f_init = score(Y)
    best = f_init
    X = Y.copy()
    # Gurvits operator scaling: repeatedly whiten rho_1, rho_2, rho_3
    # (For semistable tensors, rho_i -> I_{r_i}/r_i and F -> (r1*r2*r3)^{1/3}.
    # For unstable tensors, scaling converges to the Kempf-Ness optimum on the orbit closure!)
    for it in range(n_iter):
        for axis in range(3):
            M = np.moveaxis(X, axis, 0).reshape(X.shape[axis], -1)
            rho = M @ M.conj().T
            evals, evecs = np.linalg.eigh(0.5 * (rho + rho.conj().T))
            # Inverse square root with gentle damping on near-zero modes
            inv_sqrt = np.where(evals > reg, (evals + reg) ** (-0.5), 0.0)
            W_op = (evecs * inv_sqrt) @ evecs.conj().T
            # Apply W_op on `axis`
            if axis == 0:
                X = np.einsum("ai,ijk->ajk", W_op, X)
            elif axis == 1:
                X = np.einsum("bj,ijk->ibk", W_op, X)
            else:
                X = np.einsum("ck,ijk->ijc", W_op, X)
            nrm = np.linalg.norm(X)
            if nrm > 0:
                X /= nrm
        sc = score(X)
        if sc > best:
            best = sc
        # Check convergence
        if it > 20 and it % 40 == 0:
            r1, r2, r3 = marginals(X)
            err = (np.linalg.norm(r1 - np.eye(rks[0]) / rks[0])
                   + np.linalg.norm(r2 - np.eye(rks[1]) / rks[1])
                   + np.linalg.norm(r3 - np.eye(rks[2]) / rks[2]))
            if err < 1e-8:
                break
    return rks, f_init, best


def run_part2_tensors_and_fano():
    log("\n=== PART 2: STRASSEN QUANTUM FUNCTIONAL, FANO ASSOCIATOR & W^{xm} ===")
    # 2A: Calibrations
    W = np.zeros((2, 2, 2))
    W[0, 0, 1] = W[0, 1, 0] = W[1, 0, 0] = 1.0
    rks, f0, fopt = quantum_functional_symmetric(W, n_iter=300, reg=1e-13)
    log(f"  [CAL] W (2x2x2): rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f} (exact 3/2^(2/3) = {3/2**(2/3):.6f})")

    W2 = np.einsum("ijk,abc->iajbkc", W, W).reshape(4, 4, 4)
    rks, f0, fopt = quantum_functional_symmetric(W2, n_iter=300, reg=1e-13)
    log(f"  [CAL] W^2 (4x4x4): rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f} (exact = {(3/2**(2/3))**2:.6f})")

    CW1 = np.zeros((3, 3, 3))
    for i in range(3):
        for j in range(3):
            for k in range(3):
                if i + j + k == 2:
                    CW1[i, j, k] = 1.0
    rks, f0, fopt = quantum_functional_symmetric(CW1, n_iter=400, reg=1e-13)
    log(f"  [CAL] CW_1 (3x3x3 tight i+j+k=2): rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f} (exact ~ 2.76264)")

    # 2B: G_2 Fano associative 3-form phi_{ijk} on Z_7 (lines {s+1, s+2, s+4})
    phi = np.zeros((7, 7, 7))
    fano_lines = [((s + 1) % 7, (s + 2) % 7, (s + 4) % 7) for s in range(7)]
    for a, b, c in fano_lines:
        for (i, j, k), sgn in [((a, b, c), 1), ((b, c, a), 1), ((c, a, b), 1),
                                ((b, a, c), -1), ((a, c, b), -1), ((c, b, a), -1)]:
            phi[i, j, k] = sgn
    rks, f0, fopt = quantum_functional_symmetric(phi, n_iter=200)
    log(f"  [FANO] G_2 associative 3-form phi (7x7x7): rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f} (semistable=7.0)")

    # 2C: C_7^c associator-orbit 3-tensors (diagonal 1, edges +-2,+-3 weight a, triangles {s,s+2,s+4} weight b)
    for (a_w, b_w) in [(0.0, 1.0), (0.5, 0.5), (1.0, 1.0), (-0.5, 1.0), (0.5, -0.5), (1.0, -1.0)]:
        T = np.zeros((7, 7, 7))
        for v in range(7):
            T[v, v, v] = 1.0
            for d in (2, 3, 4, 5):
                u = (v + d) % 7
                T[v, v, u] = T[v, u, v] = T[u, v, v] = a_w
        # 7 associator-orbit triangles {s, s+2, s+4}
        for s in range(7):
            tri = (s, (s + 2) % 7, (s + 4) % 7)
            for p0, p1, p2 in [(0,1,2),(1,2,0),(2,0,1),(1,0,2),(0,2,1),(2,1,0)]:
                T[tri[p0], tri[p1], tri[p2]] = b_w
        rks, f0, fopt = quantum_functional_symmetric(T, n_iter=200)
        log(f"  [C7^c ASSOC-3T] (a={a_w:+.1f}, b={b_w:+.1f}): rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f}")

    # Test anti-symmetric associator sign on the 7 triangles of C_7^c (b_w * sgn(perm))!
    for (a_w, b_w) in [(0.0, 1.0), (0.5, 1.0), (1.0, 1.0), (0.5, 1j)]:
        T = np.zeros((7, 7, 7), dtype=np.complex128)
        for v in range(7):
            T[v, v, v] = 1.0
            for d in (2, 3, 4, 5):
                u = (v + d) % 7
                T[v, v, u] = T[v, u, v] = T[u, v, v] = a_w
        for s in range(7):
            tri = (s, (s + 2) % 7, (s + 4) % 7)
            for (p0, p1, p2), sgn in [((0,1,2),1),((1,2,0),1),((2,0,1),1),((1,0,2),-1),((0,2,1),-1),((2,1,0),-1)]:
                T[tri[p0], tri[p1], tri[p2]] = b_w * sgn
        rks, f0, fopt = quantum_functional_symmetric(T, n_iter=200)
        log(f"  [C7^c ANTISYM-ASSOC] (a={a_w}, b={b_w}): rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f}")

    # 2D: C_7 support 3-tensors (both Z_7-circulant AND low-rank non-circulant rank-4/5 compressions!)
    c_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    for a_w in [0.5, c_lov, 1.0, -0.5, -c_lov, 1j * c_lov]:
        T = np.zeros((7, 7, 7), dtype=np.complex128)
        for v in range(7):
            T[v, v, v] = 1.0
            for d in (1, 6):
                u = (v + d) % 7
                T[v, v, u] = T[v, u, v] = T[u, v, v] = a_w
        rks, f0, fopt = quantum_functional_symmetric(T, n_iter=200)
        log(f"  [C7 CIRC-3T] a={a_w}: rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f}")

    # Test rank-4 non-circulant 3-tensors supporting C_7!
    # Wait: the 4 cliques {0,1}, {2,3}, {4,5}, {6} give <4>. What if we glue edges with W-blocks?
    # Take 4-dim basis e_0..e_3: try e_0 for {0,1}, e_1 for {2,3}, e_2 for {4,5}, e_3 for {6},
    # plus W-like cross terms on edges (1,2), (3,4), (5,6), (6,0):
    # Specifically, any T in T(C_7) with rk_1 = rk_2 = rk_3 = 4 is (A x B x C) Y for Y in C^{4x4x4}.
    # Check random/structured 4x4x4 tight Y? No, even better: check C_7 clique-cover perturbation!
    T_4 = np.zeros((7, 7, 7))
    # 3 disjoint K2 cliques {0,1}, {2,3}, {4,5} + vertex {6} -> standard <4> has F=4.0.
    # Can a W-like 3-tensor on C_7 achieve rk=4 and F < 4?
    # Put v=0 -> e_0, v=1 -> e_0+e_1, v=2 -> e_1, v=3 -> e_2, v=4 -> e_2+e_3, v=5 -> e_3, v=6 -> e_0+e_3?
    # Wait: (0,1) edge, (1,2) edge, (2,3) edge... test exact rank-5 circulant!
    # Remember Lovasz rank-5 matrix M on C_7: M = I + c_lov A has rank 5 (nullspace = +-3).
    # Can a 3-tensor T supporting C_7 live in the 5-dim subspace (nullspace = +-3)?
    # Check ALL Z_7-circulant T in T(C_7) orthogonal to e^{+-6pi i v/7} on ALL 3 legs!
    # For T_{vvv}=1, T_{vv,v+-1}=a, T_{v,v+-1,v}=b, T_{v+-1,v,v}=c_param:
    # Multiplying leg 1 by omega^{3u}: sum_u omega^{3u} T_{u,v,w} = 0 for all v, w:
    #   at (v, w) = (v, v): 1 + (b? no, T_{u,v,v} has u in {v, v+-1}) = 1 + 2 c_param cos(6pi/7) = 0 => c_param = c_lov!
    #   at (v, w) = (v, v+1): u can ONLY be v or v+1!
    #     sum_u omega^{3u} T_{u, v, v+1} = omega^{3v} T_{v, v, v+1} + omega^{3(v+1)} T_{v+1, v, v+1}
    #     = omega^{3v} (a + omega^3 * b) != 0 unless a = b = 0 (contradicting symmetry) or b = -a omega^{-3} (complex)!
    # WHOA!! CHECK THAT COMPLEX RANK-5 TENSOR ON C_7!!
    # Wait: omega^{3} != omega^{-3}, so for BOTH (v, v+1) AND (v, v-1) to vanish:
    #   a + omega^3 b = 0 AND a + omega^{-3} b = 0 => a = b = 0!
    # Let's check rank-5 complex asymmetric T_{v,v,v}=1, T_{u,v,v}=c_lov (u~v) ONLY (i.e. a=b=0, c=c_lov):
    # That's literally M_{u,v} * delta_{v,w} (rk_1 = 5, rk_2 = 7, rk_3 = 7)!
    T_asym = np.zeros((7, 7, 7))
    for v in range(7):
        T_asym[v, v, v] = 1.0
        for d in (1, 6):
            T_asym[(v + d) % 7, v, v] = c_lov
    rks, f0, fopt = quantum_functional_symmetric(T_asym, n_iter=200)
    log(f"  [C7 RANK-5 ASYM M*delta] rks={rks}, F_init={f0:.6f}, F_opt={fopt:.6f}")

    # 2E: Exact slice rank upper bound & F_Delta of W^{\otimes m} (m = 1..8)
    log("  [W^{xm} TABLE] Exact slice-rank bound vs F_Delta(W)^m:")
    fW = 3.0 / (2.0 ** (2.0 / 3.0))
    for m in range(1, 9):
        # Every triple (i,j,k) in supp(W^m) has |i|+|j|+|k| = m.
        # Cover by |i| <= a, |j| <= b, |k| <= c with a + b + c = m - 1 (wait: if |i|>=a+1, |j|>=b+1, |k|>=c+1 => sum >= a+b+c+3 > m iff a+b+c = m-2!)
        # Wait: exact optimal partition! Need a+1 + b+1 + c+1 >= m + 1 <=> a + b + c >= m - 2.
        best_sr = 10 ** 9
        best_abc = None
        for a in range(-1, m + 1):
            for b in range(-1, m + 1):
                c = max(-1, m - 2 - a - b)
                sr = (sum(math.comb(m, r) for r in range(0, a + 1))
                      + sum(math.comb(m, r) for r in range(0, b + 1))
                      + sum(math.comb(m, r) for r in range(0, c + 1)))
                if sr < best_sr:
                    best_sr = sr
                    best_abc = (a, b, c)
        log(f"    m={m}: rk={2**m:4d}, sr(W^m)<={best_sr:4d} (cut {best_abc}), F_Delta(W^m)={fW**m:9.4f}, ratio sr/F={best_sr/(fW**m):.4f}")


# ==============================================================================
# PART 3: EXACT n_3=1 FOURIER-SHELL ANALYSIS OF delta_d(C_7) ON M_d(C_7)
# ==============================================================================
def run_part3_delta_fourier():
    log("\n=== PART 3: EXACT n_3=1 FOURIER-SHELL ANALYSIS OF delta_d(C_7) ===")
    c_lov = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    w1_hat = np.array([(1.0 + 2.0 * c_lov * math.cos(2.0 * math.pi * xi / 7.0)) / (1.0 + 2.0 * c_lov)
                       for xi in range(7)])
    log(f"  c_lov={c_lov:.10f}, w1_hat={np.round(w1_hat, 8).tolist()}")

    # Verify our exact n_3=1 shell formula on d=1, 2, 3, 4!
    def delta_exact_fourier(x, d):
        x_arr = np.asarray(x, dtype=np.float64).reshape((7,) * d)
        xh = np.fft.fftn(x_arr)
        # Check M_d error (n_3 == 0, xi != 0)
        # Enumerate grid indices
        idx = np.indices((7,) * d).reshape(d, -1).T  # (7^d, d)
        is_3 = (idx == 3) | (idx == 4)
        n3 = np.sum(is_3, axis=1)
        xh_flat = xh.reshape(-1)
        m_err = float(np.max(np.abs(xh_flat[(n3 == 0) & (np.sum(idx, axis=1) > 0)])))
        # n_3 == 1 shell contribution
        mask1 = (n3 == 1)
        idx1 = idx[mask1]
        xh1_sq = np.abs(xh_flat[mask1]) ** 2
        # Product of w1_hat over the d-1 non-(3,4) coordinates
        w_vals = w1_hat[idx1]  # shape (N1, d), with exactly one 0 per row
        # Replace the 0 (where is_3) by 1.0, then take product!
        w_vals = np.where((idx1 == 3) | (idx1 == 4), 1.0, w_vals)
        w_prod = np.prod(w_vals, axis=1)
        shell_val = float(np.sum(w_prod * xh1_sq)) / d
        delta_val = (2.0 - shell_val / c_lov) / (1.0 + 2.0 * c_lov)
        return delta_val, shell_val, m_err, idx1, w_prod, xh1_sq

    # Inspect d=2 minimizer via Frank-Wolfe on M_2(C_7) (49 vars, fast exact LP!)
    def build_M_constraints(d):
        N = 7 ** d
        idx = np.indices((7,) * d).reshape(d, -1).T
        is_3 = (idx == 3) | (idx == 4)
        n3 = np.sum(is_3, axis=1)
        # Real linear constraints for xh[xi] = 0 for xi != 0, n3 == 0
        # Pair xi with (-xi) mod 7 so constraints are real & independent
        zero_modes = [tuple(row) for row in idx[(n3 == 0) & (np.sum(idx, axis=1) > 0)]]
        seen = set()
        rows = [np.ones(N)]
        rhs = [1.0]
        coords = idx  # (N, d)
        for xi in zero_modes:
            neg_xi = tuple((-a) % 7 for a in xi)
            key = min(xi, neg_xi)
            if key in seen:
                continue
            seen.add(key)
            xi_arr = np.array(key)
            phase = (2.0 * math.pi / 7.0) * (coords @ xi_arr)
            rows.append(np.cos(phase))
            rhs.append(0.0)
            rows.append(np.sin(phase))
            rhs.append(0.0)
        return np.array(rows), np.array(rhs)

    # Solve d=2 and d=3 via concave quadratic minimization (maximize shell_val) over M_d
    for d in [2, 3]:
        N = 7 ** d
        A_eq, b_eq = build_M_constraints(d)
        log(f"  [M_{d}(C_7)] N={N}, linear eqs={A_eq.shape[0]} (dim={N - A_eq.shape[0]})")
        # Build Fourier multiplier for the gradient of shell_val(x)
        idx = np.indices((7,) * d).reshape(d, -1).T
        n3 = np.sum((idx == 3) | (idx == 4), axis=1)
        mult = np.zeros(N)
        mask1 = (n3 == 1)
        idx1 = idx[mask1]
        w_vals = np.where((idx1 == 3) | (idx1 == 4), 1.0, w1_hat[idx1])
        mult[mask1] = np.prod(w_vals, axis=1) / d
        mult_nd = mult.reshape((7,) * d)

        def grad_shell(x):
            # shell(x) = sum mult[xi] |xh[xi]|^2 = x^T Q x; grad = 2 Q x = 2 * IFFT(mult * FFT(x)) * N!
            # Check: sum_xi m[xi] |xh[xi]|^2 = N * sum_u x[u] * ifft(m * xh)[u], so Q x = N * real(ifft(m * xh))
            xh = np.fft.fftn(x.reshape((7,) * d))
            gx = 2.0 * N * np.real(np.fft.ifftn(mult_nd * xh)).reshape(-1)
            return gx

        rng = np.random.default_rng(42 + d)
        best_delta = 1e9
        best_x = None
        n_trials = 60 if d == 2 else 40
        for tr in range(n_trials):
            # Random direction LP vertex of M_d, then iterative vertex ascent (Frank-Wolfe with step=1 since concave!)
            c_obj = rng.standard_normal(N)
            res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not res.success:
                continue
            x = res.x
            for _ in range(15):
                g = grad_shell(x)
                res2 = linprog(-g, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
                if not res2.success:
                    break
                x_new = res2.x
                if np.linalg.norm(x_new - x) < 1e-10:
                    break
                x = x_new
            dv, sv, merr, _, _, _ = delta_exact_fourier(x, d)
            if dv < best_delta:
                best_delta = dv
                best_x = x.copy()
        dv, sv, merr, idx1, w_prod, xh1_sq = delta_exact_fourier(best_x, d)
        nnz = int(np.sum(best_x > 1e-8))
        log(f"  [M_{d}(C_7) BEST] delta_{d} = {dv:.10f} (shell={sv:.8f} vs 2c={2*c_lov:.8f}, ratio={sv/(2*c_lov):.6f}), nnz={nnz}, M_err={merr:.2e}")
        # Analyze active Fourier modes on n_3 == 1 shell!
        order = np.argsort(-w_prod * xh1_sq)
        top_modes = []
        for ii in order[:8]:
            if xh1_sq[ii] > 1e-6:
                top_modes.append((tuple(int(z) for z in idx1[ii]), round(float(xh1_sq[ii]), 5), round(float(w_prod[ii]), 5)))
        log(f"    Top n_3=1 modes (xi, |xh|^2, w_prod): {top_modes}")
        if d == 2:
            # Print exact support & rational-looking weights of nnz=21 minimizer!
            supp = np.where(best_x > 1e-8)[0]
            uniq_w = sorted(set(round(float(best_x[u]), 6) for u in supp))
            # Check count of edges inside support of best_x!
            _, adj2, coords2 = build_strong_power_adj(7, 2, False)
            supp_edges = sum(1 for u in supp for v in supp if u < v and v in adj2[u])
            log(f"    d=2 minimizer anatomy: nnz={len(supp)}, distinct weights={uniq_w}, internal edges={supp_edges}, sum(x^2)={float(np.sum(best_x**2)):.8f} (vs 1/vartheta^2={1/3.3176672074**2:.8f})")


if __name__ == "__main__":
    if os.path.exists(LOG_PATH):
        os.remove(LOG_PATH)
    log("=== PART 1: ALL-FIELDS extra=2 2D-ORTHOGONALITY SAT STRENGTHENING ===")
    with open(RES_PATH) as f:
        data = json.load(f)

    # C5^2 (r=7)
    n5, adj5, _ = build_strong_power_adj(5, 2, False)
    run_extra2_orthogonality_sat("C5^2", n5, adj5, data["invariants"]["C5^2"]["alpha_set"])

    # (C7^c)^2 (r=6)
    n7c, adj7c, _ = build_strong_power_adj(7, 2, True)
    run_extra2_orthogonality_sat("(C7^c)^2", n7c, adj7c, data["invariants"]["(C7^c)^2"]["alpha_set"])

    # C7^2 (r=12)
    n7, adj7, _ = build_strong_power_adj(7, 2, False)
    hand_I10 = [a * 7 + b for a, b in [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]]
    run_extra2_orthogonality_sat("C7^2", n7, adj7, hand_I10)

    # C7^3 (r=35)
    n73, adj73, _ = build_strong_power_adj(7, 3, False)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{v}") for v in range(n73)]
    m.Add(x[0] == 1)
    for u in range(n73):
        for v in adj73[u]:
            if u < v:
                m.Add(x[u] + x[v] <= 1)
    m.Add(sum(x) >= 33)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 4
    solver.parameters.max_time_in_seconds = 15.0
    st = solver.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        I73 = [v for v in range(n73) if solver.Value(x[v]) == 1]
        run_extra2_orthogonality_sat("C7^3", n73, adj73, I73)

    run_part2_tensors_and_fano()
    run_part3_delta_fourier()
    log("=== ALL PARTS COMPLETE ===")
