#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-1):
Test Z_7^d-equivariant bsd(C_7^d) (GL(k)-invariant linear separation of all maximal bicliques)
at d = 2 (calibration: MUST fail at k=3 since ht(w_1)=3 proves bsd(C_7^2)=4!),
at d = 3 (target: bsd(C_7^3) <= 7, beating svc_inv(C_7^3) = 8!),
and at d = 4 (target: bsd(C_7^4) <= 19 < 2.1099^4 = 19.82!).

Key algebraic simplification:
  Because bsd is GL(k, R)-invariant, for a Z_7^d-equivariant real representation
  phi_S(x) = (cos(2pi s.x/7), sin(2pi s.x/7))_{s in S} [plus optional 1],
  the positive weights c_s cancel out! Feasibility depends ONLY on the character set S!
  And by Z_7^d-equivariance, separating ALL maximal bicliques (A, B) of C_7^d reduces to
  separating ONLY the maximal bicliques with 0 in A (only 32 for d=2, 1063 for d=3!).
  Even faster: a necessary condition is separating the 2^d-cliques (boxes {0,1}^d split into A u B)!
  Actually, EVERY biclique (A, B) with A u B subset {0,1}^d is a split of a 2^d-clique,
  which already forces dim >= 2^d - 1! For d=3, a 7D embedding separates all splits of {0,1}^3
  iff the 8 vectors {phi_S(v) : v in {0,1}^3} are affinely independent (wait: linearly dependent
  with a UNIQUE relation having ALL POSITIVE coefficients, i.e., 0 in int conv(phi({0,1}^3))!!).
  WAIT A SECOND!
  For 8 points in R^7 to have EVERY nonempty split (A, B) of {0,1}^3 strictly separated through 0:
  That holds IFF there is NO nontrivial relation sum_{v in {0,1}^3} alpha_v phi(v) = 0 with mixed signs —
  i.e., the 1D kernel of the 7x8 matrix [phi(v)]_{v in {0,1}^3} is spanned by a vector with ALL STRICTLY
  POSITIVE entries!!
  Let's use THAT as a 0.00001-second EXACT algebraic filter before checking the remaining maximal bicliques!
"""
import itertools, json, os, sys, time
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))


def max_bicliques_at_0(n, d):
    """Return all maximal bicliques (A, B) of C_n^d with 0 in A, as lists of vertex coords."""
    V = list(itertools.product(range(n), repeat=d))
    idx = {v: i for i, v in enumerate(V)}
    N = len(V)
    off = [o for o in itertools.product((-1, 0, 1), repeat=d) if any(o)]
    nbr = [0] * N
    for i, v in enumerate(V):
        m = 0
        for o in off:
            m |= 1 << idx[tuple((v[k] + o[k]) % n for k in range(d))]
        nbr[i] = m
    gens = [nbr[j] for j in range(N) if (nbr[0] >> j) & 1]
    closed0 = set(gens)
    q = list(gens)
    qi = 0
    while qi < len(q):
        s = q[qi]; qi += 1
        for g in gens:
            t = s & g
            if t not in closed0:
                closed0.add(t); q.append(t)
    full = (1 << N) - 1

    def cn(mask):
        res = full
        m = mask
        while m:
            lsb = m & -m
            res &= nbr[lsb.bit_length() - 1]
            m ^= lsb
        return res

    bics = []
    for a in closed0:
        b = cn(a)
        A_pts = [V[i] for i in range(N) if (a >> i) & 1]
        B_pts = [V[i] for i in range(N) if (b >> i) & 1]
        bics.append((A_pts, B_pts))
    return bics


def phi_matrix(pts, pairs, use0, n=7):
    pts_arr = np.array(pts, dtype=float)  # m x d
    cols = []
    for s in pairs:
        ang = 2.0 * np.pi * (pts_arr @ np.array(s, dtype=float)) / n
        cols.append(np.cos(ang))
        cols.append(np.sin(ang))
    if use0:
        cols.append(np.ones(len(pts), dtype=float))
    return np.column_stack(cols)  # m x k


def separates(A_pts, B_pts, pairs, use0, n=7):
    """True iff exists w in R^k with w.phi(a) >= 1 (a in A) and w.phi(b) <= -1 (b in B)."""
    PA = phi_matrix(A_pts, pairs, use0, n)
    PB = phi_matrix(B_pts, pairs, use0, n)
    # Constraints: -PA w <= -1, PB w <= -1
    M = np.vstack([-PA, PB])
    b = -np.ones(len(M))
    k = PA.shape[1]
    res = linprog(np.zeros(k), A_ub=M, b_ub=b, bounds=[(None, None)] * k, method="highs")
    return res.status == 0


def cube_filter(pairs, use0, d, n=7):
    """Necessary condition for bsd in R^{2^d - 1}:
    The 2^d cube vertices Q = {0,1}^d form a clique of size 2^d.
    In R^{2^d - 1}, EVERY nontrivial split (A, B) of Q is separated through 0
    IFF the (2^d-1) x 2^d matrix P^T has rank 2^d - 1 and its 1D right kernel has all entries of the SAME strict sign!"""
    Q = list(itertools.product((0, 1), repeat=d))
    P = phi_matrix(Q, pairs, use0, n)  # 2^d x (2^d - 1)
    assert P.shape == (1 << d, (1 << d) - 1)
    # Right nullspace of P^T = left nullspace of P: compute SVD of P
    U, s, Vt = np.linalg.svd(P, full_matrices=True)
    if s[-1] < 1e-8:
        return False
    ker = U[:, -1]  # unit vector orthogonal to all columns of P (i.e. sum ker_v phi(v) = 0)
    return (np.all(ker > 1e-7) or np.all(ker < -1e-7))


def test_d2_calib():
    bics = max_bicliques_at_0(7, 2)
    print(f"Calibration C_7^2: {len(bics)} max bicliques at 0")
    pairs = []
    seen = set()
    for s in itertools.product(range(7), repeat=2):
        if not any(s) or s in seen: continue
        seen.add(s); seen.add(tuple((-x) % 7 for x in s))
        pairs.append(s)
    # k = 3: 1 pair + use0=1
    passed_cube = 0
    passed_all = 0
    for s in pairs:
        if cube_filter([s], True, 2):
            passed_cube += 1
            if all(separates(A, B, [s], True) for A, B in bics):
                passed_all += 1
    print(f"  C_7^2 k=3 (1 pair + const, all {len(pairs)}): cube_filter={passed_cube}, full_bsd={passed_all} (MUST BE 0!)")
    # k = 4: test known svc support [(1,1), (1,6)]? Wait: (1,1) and (2,5)? Let's test [(1,2), (2,6)] or first feasible!
    for s1, s2 in itertools.combinations(pairs, 2):
        if all(separates(A, B, [s1, s2], False) for A, B in bics):
            print(f"  C_7^2 k=4 positive control PASS: support={[s1, s2]}")
            break


def test_d3_k7():
    t0 = time.time()
    bics = max_bicliques_at_0(7, 3)
    print(f"\n=== Exhaustive Z_7^3-equivariant bsd(C_7^3) <= 7 (3 pairs + const) ===")
    print(f"  {len(bics)} maximal bicliques at 0 (built in {time.time()-t0:.2f}s)", flush=True)
    # Enumerate ALL 3-pair subsets up to Aut(C_7^3) = {+-1}^3 rtimes S_3 (order 48)!
    pairs = []
    seen = set()
    for s in itertools.product(range(7), repeat=3):
        if not any(s) or s in seen: continue
        seen.add(s); seen.add(tuple((-x) % 7 for x in s))
        pairs.append(s)
    # Build Aut action on pairs (order 48, modded by +-1 -> 24 or 48)
    perms = list(itertools.permutations(range(3)))
    signs = list(itertools.product((-1, 1), repeat=3))
    pidx = {s: i for i, s in enumerate(pairs)}
    for i, s in enumerate(pairs):
        pidx[tuple((-x) % 7 for x in s)] = i
    aut_maps = []
    for prm in perms:
        for sgn in signs:
            mp = [pidx[tuple((sgn[k] * s[prm[k]]) % 7 for k in range(3))] for s in pairs]
            aut_maps.append(mp)
    # Deduplicate aut_maps
    aut_maps = list({tuple(m) for m in aut_maps})
    print(f"  |pairs|={len(pairs)}, |Aut on pairs|={len(aut_maps)}", flush=True)

    # First filter pairs by orbit of s1 (only ~12 orbits!), then enumerate s2, s3!
    # Wait: even simpler! There are only 171*170*169/6 = 818,919 triples.
    # Let's canonicalize s1 first (keep one rep of each Aut-orbit of singletons -> only ~10 reps!),
    # then for each s1 rep, iterate s2 < s3 over all pairs (10 * 171 * 170 / 2 = 145k -> ~4s!)
    # Wait: cube_filter only takes 0.02ms in numpy! 145k * 0.02ms = 3 seconds!!
    s1_reps = []
    covered = set()
    for i in range(len(pairs)):
        if i in covered:
            continue
        s1_reps.append(i)
        for mp in aut_maps:
            covered.add(mp[i])
    print(f"  s1 orbit reps: {len(s1_reps)} -> {[pairs[i] for i in s1_reps]}", flush=True)

    # Precompute phi columns for ALL 171 pairs on the 8 cube vertices Q = {0,1}^3!
    Q = np.array(list(itertools.product((0, 1), repeat=3)), dtype=float)  # 8 x 3
    P_arr = np.array(pairs, dtype=float)  # 171 x 3
    angQ = 2.0 * np.pi * (Q @ P_arr.T) / 7.0  # 8 x 171
    cosQ = np.cos(angQ)
    sinQ = np.sin(angQ)
    onesQ = np.ones((8, 1))

    # Even faster! To test if 7 columns [c1,s1,c2,s2,c3,s3,1] (8x7) have a strictly-positive left kernel vector:
    # The left kernel of an 8x7 matrix M is the vector of signed 7x7 minors!
    # Better: M^T is 7x8; numpy.linalg.svd or QR on batches, or simple 8x8 det?
    # Wait: 145k is tiny — let's vectorize in batches of 5000 with np.linalg.svd!
    tested = 0
    cube_pass = []
    for i1 in s1_reps:
        # Build all (i1, i2, i3) with i2 < i3 and i2 != i1, i3 != i1
        # Further reduce by stabilizer of i1!
        stab1 = [mp for mp in aut_maps if mp[i1] == i1]
        # Canonicalize (i2, i3) under stab1
        cand = []
        seen23 = set()
        for i2 in range(len(pairs)):
            if i2 == i1: continue
            for i3 in range(i2 + 1, len(pairs)):
                if i3 == i1: continue
                if (i2, i3) in seen23: continue
                cand.append((i2, i3))
                for mp in stab1:
                    a, b = mp[i2], mp[i3]
                    if a > b: a, b = b, a
                    seen23.add((a, b))
        # Batch SVD check
        B = 4096
        for start in range(0, len(cand), B):
            chunk = cand[start:start + B]
            m = len(chunk)
            tested += m
            i2s = [c[0] for c in chunk]
            i3s = [c[1] for c in chunk]
            # Build (m, 8, 7) tensor
            M = np.empty((m, 8, 7), dtype=float)
            M[:, :, 0] = cosQ[:, i1]
            M[:, :, 1] = sinQ[:, i1]
            M[:, :, 2] = cosQ[:, i2s].T
            M[:, :, 3] = sinQ[:, i2s].T
            M[:, :, 4] = cosQ[:, i3s].T
            M[:, :, 5] = sinQ[:, i3s].T
            M[:, :, 6] = 1.0
            # SVD: U is (m, 8, 8), S is (m, 7)
            U, S, _ = np.linalg.svd(M, full_matrices=True)
            ker = U[:, :, 7]  # (m, 8)
            ok = (S[:, 6] > 1e-8) & (np.all(ker > 1e-7, axis=1) | np.all(ker < -1e-7, axis=1))
            for idx_ok in np.where(ok)[0]:
                cube_pass.append((i1, i2s[idx_ok], i3s[idx_ok]))
    print(f"  Tested ALL {tested} Aut-inequivalent 3-pair supports in {time.time()-t0:.2f}s!", flush=True)
    print(f"  Passed exact 8-clique cube filter: {len(cube_pass)}", flush=True)

    # Now test ALL cube_pass supports against ALL 1,063 maximal bicliques!
    # Sort bics by size (largest / hardest first for instant pruning!)
    bics_sorted = sorted(bics, key=lambda ab: -(len(ab[0]) + len(ab[1])))
    full_pass = []
    max_bics_passed = 0
    best_supp = None
    for idx_c, (i1, i2, i3) in enumerate(cube_pass):
        supp = [pairs[i1], pairs[i2], pairs[i3]]
        ok = True
        cnt = 0
        for A, B in bics_sorted:
            if not separates(A, B, supp, True):
                ok = False
                break
            cnt += 1
        if cnt > max_bics_passed:
            max_bics_passed = cnt
            best_supp = supp
        if ok:
            full_pass.append(supp)
            print(f"  !!! FOUND Z_7^3-EQUIVARIANT bsd(C_7^3) <= 7 WITNESS: {supp} !!!", flush=True)
    print(f"  DONE: full_pass={len(full_pass)}/{len(cube_pass)}, max_bics_passed={max_bics_passed}/{len(bics)} (best={best_supp}) total={time.time()-t0:.2f}s", flush=True)
    json.dump({
        "n_orbits_tested": tested,
        "n_cube_pass": len(cube_pass),
        "n_full_bsd_k7_pass": len(full_pass),
        "witnesses": [[list(s) for s in supp] for supp in full_pass],
        "max_bics_passed": max_bics_passed,
        "total_bics": len(bics),
    }, open(os.path.join(HERE, "wc_c2_bsd_c7_3_equiv_k7.json"), "w"), indent=1)


if __name__ == "__main__":
    test_d2_calib()
    test_d3_k7()
