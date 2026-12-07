#!/usr/bin/env python3
"""Stage 21 Cycle 2 Wedge C (C2-1): Exact Z_2-Equivariant Cohomology & Stiefel-Whitney Height
of the Box Complex B(G) ~=_{Z_2} Hom(K_2, G) ~=_{Z_2} Delta(C(G)).

Theory:
  C(G) = poset of nonempty double-closed bicliques (A, B):
    A != empty, B != empty, A = CN(CN(A)), B = CN(CN(B)), A x B subset E(G),
  ordered by componentwise inclusion, with free Z_2-involution nu(A, B) = (B, A).
  Because cl(A, B) = (CN^2(A), CN^2(B)) is an order-preserving, Z_2-equivariant closure operator
  on Hom(K_2, G), Delta(C(G)) is Z_2-homotopy equivalent to Hom(K_2, G) ~=_{Z_2} B(G).
  Furthermore, any bsd(G) <= k embedding gives a Z_2-map Delta(C(G)) -> S^{k-1}, so:
      ht(w_1)(Delta(C(G))) <= ind_{Z_2}(B(G)) <= bsd(G) - 1 <= svc(G) - 1 <= chi(G) - 2.

Exact F_2 Gysin sequence for the free Z_2-chain complex C_*(X; F_2) (X = Delta(C(G))):
  0 -> C^*(X/Z_2) --pi^*--> C^*(X) --tr^*--> C^*(X/Z_2) -> 0
  Connecting homomorphism delta : H^k(X/Z_2; F_2) -> H^{k+1}(X/Z_2; F_2) is cup product with w_1.
  Starting from alpha_0 = 1 in Z^0(X/Z_2), we compute exact cocycles alpha_k = w_1^k in Z^k(X/Z_2),
  and test alpha_k in im(d_{k-1} : C^{k-1}(X/Z_2) -> C^k(X/Z_2)) via exact sparse/dense GF(2) elimination!
  Equivalently (by F_2 duality):
      w_1^k != 0 in H^k(X/Z_2)  <==>  exists k-cycle z in Z_k(X/Z_2; F_2) with <alpha_k, z> = 1 (mod 2).
  When w_1^k != 0, we ALSO extract an explicit minimal-ish k-cycle certificate z!
"""
import itertools, json, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def cyc(n, comp=False):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            if i != j:
                e = ((i - j) % n) in (1, n - 1)
                A[i, j] = (not e) if comp else e
    return A


def circ_clique(p, q):
    A = np.zeros((p, p), dtype=bool)
    for i in range(p):
        for j in range(p):
            d = (i - j) % p
            if q <= d <= p - q:
                A[i, j] = True
    return A


def complete(n):
    return ~np.eye(n, dtype=bool)


def strong(A, B):
    C = np.kron(A | np.eye(len(A), dtype=bool), B | np.eye(len(B), dtype=bool)).astype(bool)
    np.fill_diagonal(C, False)
    return C


def closed_sets_bitmasks(A):
    """Return all nonempty closed subsets A = CN(CN(A)) (with CN(A) != empty) as integer bitmasks."""
    n = len(A)
    nbr = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= (1 << j)
        nbr[i] = m
    full = (1 << n) - 1

    def cn(mask):
        res = full
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            res &= nbr[v]
            m ^= lsb
        return res

    # Closed sets with CN(S) != 0 are precisely ALL nonempty intersections of neighborhoods N(v)!
    # Generate by intersecting closed sets with N(v) (standard NextClosure / closure-by-intersections).
    closed = set()
    queue = []
    for v in range(n):
        if nbr[v] != 0:
            s = nbr[v]
            if s not in closed:
                closed.add(s)
                queue.append(s)
    # Also every intersection of a closed set with nbr[v] (if nonempty and CN != 0)
    idx = 0
    while idx < len(queue):
        s = queue[idx]
        idx += 1
        for v in range(n):
            t = s & nbr[v]
            if t != 0 and t not in closed:
                # Note: since s = CN(X) and nbr[v] = CN({v}), s & nbr[v] = CN(X u {v}) is ALWAYS closed!
                # And its CN contains X u {v} != empty!
                closed.add(t)
                queue.append(t)
    # Verify every element has CN(CN(s)) == s and CN(s) != 0
    cn_map = {s: cn(s) for s in closed}
    for s, cs in cn_map.items():
        assert cs != 0 and cn(cs) == s
    return sorted(closed), cn_map


def build_double_closed_poset(A):
    """Build C(G) = {(a, b) : a, b in closed, a subset CN(b)} (equivalently b subset CN(a)).
    Returns:
      elems: sorted list of (a, b) pairs
      nu: involution index map nu[i] = index of (b, a)
      lt: list of sets/lists of strictly larger elements j > i
    """
    closed, cn_map = closed_sets_bitmasks(A)
    elems = []
    for a in closed:
        ca = cn_map[a]
        for b in closed:
            if (b & ca) == b:  # b subset CN(a) <=> a x b subset E
                elems.append((a, b))
    elems.sort()
    eidx = {e: i for i, e in enumerate(elems)}
    m = len(elems)
    nu = [eidx[(b, a)] for (a, b) in elems]
    for i in range(m):
        assert nu[i] != i and nu[nu[i]] == i
    # Build strict order: (a1, b1) < (a2, b2) iff a1 subset a2 and b1 subset b2 and !=
    # Optimize using subset lookup on closed sets
    c_sub = {x: [y for y in closed if (x & y) == x] for x in closed}
    gt = [[] for _ in range(m)]
    for i, (a1, b1) in enumerate(elems):
        for a2 in c_sub[a1]:
            ca2 = cn_map[a2]
            for b2 in c_sub[b1]:
                if (b2 & ca2) == b2 and (a2 != a1 or b2 != b1):
                    gt[i].append(eidx[(a2, b2)])
        gt[i].sort()
    return elems, nu, gt


def gf2_in_rowspan(rows, target):
    """Exact GF(2) test: is integer bitmask `target` in span of `rows`?
    Also returns a witness dual vector (orthogonal to all rows, dot target == 1) if NOT in span!
    Wait: rows are bitmasks over columns 0..ncols-1. To extract a cycle z (in ker(d^T) with <target, z>=1),
    we just track linear combinations OR solve d_k^T z = 0 directly on the pivot columns!
    Let's do exact bitmask Gaussian elimination on transpose or directly on rows!
    """
    basis = {}  # pivot_bit -> row_mask
    for r in rows:
        x = r
        while x:
            pb = x.bit_length() - 1
            if pb in basis:
                x ^= basis[pb]
            else:
                basis[pb] = x
                break
    t = target
    while t:
        pb = t.bit_length() - 1
        if pb in basis:
            t ^= basis[pb]
        else:
            return False, basis
    return True, basis


def extract_dual_cycle(basis, target, ncols):
    """Given RREF-like upper-triangular basis {pb: row_mask} with target NOT in row span,
    find bitmask z over 0..ncols-1 such that popcount(row & z) == 0 (mod 2) for all row in basis
    and popcount(target & z) == 1 (mod 2)."""
    # Reduce basis to strict RREF (clear above pivots) — actually back-substitution directly!
    # Find a non-pivot bit p0 where reduced target has a 1!
    t = target
    while t:
        pb = t.bit_length() - 1
        if pb in basis:
            t ^= basis[pb]
        else:
            p0 = pb
            break
    # Set z[p0] = 1, all other non-pivot bits = 0.
    # For each pivot bit pb in increasing order: basis[pb] has top bit pb and lower bits!
    # Wait: basis[pb] has HIGHEST set bit = pb! So iterate pb in INCREASING order:
    # row[pb] * z[pb] + sum_{j < pb} row[j] * z[j] = 0 => z[pb] = parity(basis[pb] & z)!
    z = 1 << p0
    for pb in sorted(basis.keys()):
        if (basis[pb] & z).bit_count() & 1:
            z |= (1 << pb)
    assert (target & z).bit_count() & 1 == 1
    for row in basis.values():
        assert (row & z).bit_count() & 1 == 0
    return z


def compute_sw_height(name, A, max_k=4, save_cert=False):
    t0 = time.time()
    elems, nu, gt = build_double_closed_poset(A)
    m = len(elems)
    print(f"\n=== {name}: |V|={len(A)}, |C(G)|={m} (Z2 orbits={m//2}), build={time.time()-t0:.2f}s ===", flush=True)

    # Enumerate chains of length 1..max_k+1 (i.e. simplices of dim 0..max_k) up to Z_2!
    # Canonical representative of a Z_2-orbit {sigma, nu(sigma)}: whichever is lexicographically smaller!
    # Note: because nu is order-preserving and free, sigma = (v_0 < ... < v_k) has nu(sigma) = (nu(v_0) < ... < nu(v_k)).
    # Canonical rep: sigma if sigma[0] < nu[sigma[0]] else nu(sigma)!
    # Let's store for each dim k:
    #   orbits[k] = list of canonical tuples (v_0, ..., v_k) with v_0 < nu[v_0]
    #   oidx[k] = dict mapping canonical tuple -> orbit_id
    # For any chain tau, sign_bit(tau) = 0 if tau[0] < nu[tau[0]] (it IS the canonical rep), else 1 (it is nu(canonical)).
    orbits = []
    oidx = []

    # dim 0
    orb0 = [(i,) for i in range(m) if i < nu[i]]
    orbits.append(orb0)
    oidx.append({s: idx for idx, s in enumerate(orb0)})
    print(f"  dim 0: {len(orb0)} Z2-orbits", flush=True)

    for k in range(1, max_k + 1):
        orb_k = []
        for s in orbits[k - 1]:
            last = s[-1]
            for nxt in gt[last]:
                orb_k.append(s + (nxt,))
        orbits.append(orb_k)
        oidx.append({s: idx for idx, s in enumerate(orb_k)})
        print(f"  dim {k}: {len(orb_k)} Z2-orbits (t={time.time()-t0:.2f}s)", flush=True)
        if not orb_k:
            break

    # Compute exact Stiefel-Whitney cocycles alpha_k = w_1^k in Z^k(X/Z_2; F_2) as integer bitmasks!
    # For k=0: alpha_0 = all 1s on orbits[0].
    # Given alpha_k in Z^k(X/Z_2):
    # Lift tilde_alpha_k in C^k(X) by setting tilde_alpha_k(sigma^+) = alpha_k(bar_sigma) on canonical reps (sign_bit=0),
    # and tilde_alpha_k(nu(sigma^+)) = 0 on non-canonical reps (sign_bit=1)!
    # Then for a canonical (k+1)-simplex tau = (v_0, ..., v_{k+1}) (which has v_0 < nu[v_0]):
    #   (d tilde_alpha_k)(tau) = sum_{i=0}^{k+1} tilde_alpha_k(face_i(tau))  (mod 2)
    # Wait: face_i(tau) for i >= 1 starts with v_0 < nu[v_0], so sign_bit = 0 (canonical!).
    # ONLY face_0(tau) = (v_1, ..., v_{k+1}) can have sign_bit = 1 (if v_1 > nu[v_1])!
    # CHECK THAT!
    # For face_i(tau):
    #   - if i >= 1: starts with v_0, so canonical rep is face_i(tau) itself, sign_bit = 0, contributes alpha_k[oidx[k][face_i(tau)]]!
    #   - if i == 0: starts with v_1. If v_1 < nu[v_1], sign_bit = 0, contributes alpha_k[oidx[k][face_0(tau)]].
    #                If v_1 > nu[v_1], sign_bit = 1, so tilde_alpha_k(face_0(tau)) = 0!
    # DOUBLE CHECK: Does d(tilde_alpha_k)(nu(tau)) == d(tilde_alpha_k)(tau) (i.e. Z_2-invariant)?
    # On nu(tau) = (nu(v_0), nu(v_1), ..., nu(v_{k+1})):
    #   - faces i >= 1 start with nu(v_0) > v_0 -> sign_bit = 1 -> tilde_alpha_k = 0!
    #   - face 0 is (nu(v_1), ..., nu(v_{k+1})): sign_bit = 0 iff nu(v_1) < v_1 iff v_1 > nu[v_1]!
    #   - Since alpha_k is a cocycle in Z^k(X/Z_2), sum_{i=0}^{k+1} alpha_k(bar(face_i(tau))) = 0 (mod 2)!
    #   - Therefore: (sum_{i>=1} alpha_k(bar(face_i)) + [v_1 < nu(v_1)] alpha_k(bar(face_0)))
    #                == [v_1 > nu(v_1)] alpha_k(bar(face_0))   (mod 2)!!
    # WHOA!! THAT SIMPLIFIES TO A ONE-LINE FORMULA FOR alpha_{k+1}!!
    #   alpha_{k+1}[tau] = alpha_k[bar(face_0(tau))]  if v_1 > nu[v_1],  else 0 !!
    # WAIT A SECOND! VERIFY THAT FORMULA!
    # Let's check BOTH sides explicitly in code as a runtime assertion so there is ZERO chance of error!

    def canon(tup):
        if tup[0] < nu[tup[0]]:
            return tup, 0
        return tuple(nu[x] for x in tup), 1

    # Also build coboundary matrix d_k : C^k(X/Z_2) -> C^{k+1}(X/Z_2), stored as rows (for each k-orbit j, bitmask of (k+1)-orbits containing it)
    alpha = []
    a0 = (1 << len(orbits[0])) - 1
    alpha.append(a0)

    ht = 0
    certs = {}
    for k in range(1, len(orbits)):
        if not orbits[k]:
            break
        n_prev = len(orbits[k - 1])
        n_cur = len(orbits[k])
        # Build d_{k-1} columns (i.e. rows of d_{k-1}^T = image generators of d_{k-1} in C^k)
        # row_im[j] = bitmask over 0..n_cur-1 of (d_{k-1} e_j)
        row_im = [0] * n_prev
        ak = 0
        a_prev = alpha[k - 1]
        for tid, tau in enumerate(orbits[k]):
            bit = 1 << tid
            val_pos = 0
            val_neg = 0
            for i in range(k + 1):
                face = tau[:i] + tau[i + 1:]
                cface, sgn = canon(face)
                fid = oidx[k - 1][cface]
                row_im[fid] ^= bit
                if (a_prev >> fid) & 1:
                    if sgn == 0:
                        val_pos ^= 1
                    else:
                        val_neg ^= 1
            assert val_pos == val_neg, f"Cocycle invariance failed at dim {k}, tau={tau}!"
            if val_pos:
                ak |= bit
        alpha.append(ak)
        # Test ak in span(row_im)
        t_el = time.time()
        in_span, basis = gf2_in_rowspan(row_im, ak)
        print(f"  w_1^{k}: nonzero_entries={ak.bit_count()}/{n_cur}, rank(d_{k-1})={len(basis)}, "
              f"w_1^{k} {'== 0 (COBOUNDARY)' if in_span else '!= 0 (NONTRIVIAL!!)'} ({time.time()-t_el:.2f}s)", flush=True)
        if not in_span:
            ht = k
            if save_cert:
                z = extract_dual_cycle(basis, ak, n_cur)
                z_indices = [i for i in range(n_cur) if (z >> i) & 1]
                # Independently verify boundary dz == 0 mod 2 and <ak, z> == 1 mod 2
                bd = {}
                for tid in z_indices:
                    tau = orbits[k][tid]
                    for i in range(k + 1):
                        cface, _ = canon(tau[:i] + tau[i + 1:])
                        bd[cface] = bd.get(cface, 0) ^ 1
                assert all(v == 0 for v in bd.values()), "Cycle check failed!"
                assert (ak & z).bit_count() % 2 == 1, "Pairing check failed!"
                print(f"    -> Extracted explicit F_2 {k}-cycle certificate: {len(z_indices)} simplices, boundary=0, <w_1^{k}, z>=1!", flush=True)
                certs[k] = {
                    "dim": k,
                    "n_simplices": len(z_indices),
                    "simplices_elem_idx": [list(orbits[k][tid]) for tid in z_indices],
                    "simplices_AB": [[(elems[v][0], elems[v][1]) for v in orbits[k][tid]] for tid in z_indices],
                }
        else:
            # Once w_1^k == 0, all higher powers are 0 too!
            break

    print(f"==> {name}: EXACT ht(w_1) = {ht}  ==>  bsd({name}) >= {ht + 1}, svc({name}) >= {ht + 1}", flush=True)
    return ht, certs, elems, nu


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "benchmarks"
    if mode == "benchmarks":
        tests = [
            ("K2", complete(2), 2),
            ("K3", complete(3), 3),
            ("K4", complete(4), 4),
            ("K5", complete(5), 4),
            ("C5", cyc(5), 3),
            ("C7", cyc(7), 3),
            ("C7c", cyc(7, True), 3),
            ("C5xK2", strong(cyc(5), complete(2)), 4),
            ("C7cxK2", strong(cyc(7, True), complete(2)), 6),
        ]
        for name, A, mk in tests:
            compute_sw_height(name, A, max_k=mk, save_cert=False)
    elif mode == "squares":
        for name, A, mk in [
            ("C5^2", strong(cyc(5), cyc(5)), 4),
            ("C7^2", strong(cyc(7), cyc(7)), 4),
        ]:
            ht, certs, elems, nu = compute_sw_height(name, A, max_k=mk, save_cert=True)
            if ht in certs:
                out = os.path.join(HERE, f"wc_c2_z2_cert_{name.replace('^','p')}.json")
                json.dump({
                    "graph": name,
                    "n_vertices": len(A),
                    "ht_w1": ht,
                    "n_poset_elems": len(elems),
                    "cert": certs[ht],
                }, open(out, "w"))
                print(f"  Saved certificate -> {out}", flush=True)


if __name__ == "__main__":
    main()
