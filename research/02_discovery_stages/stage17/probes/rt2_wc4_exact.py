"""Round 2 Red-Team Probe 2B: EXACT integer (zero-float-error) independence polynomials
Z_{C_5^2 x C_4}, Z_{C_5^2 x C_5}, Z_{C_5^2 x C_6}, Z_{C_5^2 x C_7}, Z_{C_5^4}?
Uses exact Python-int / mpmath or high-precision exact Z_5^2-orbit polynomial multiplication
(Wait: even simpler — Z_5^2 Bloch matrices over exact Z[zeta_5][lam] or direct exact integer
transfer matrix on I(C_5^2) with D_4 x Z_5^2? Wait: I(C_5^2) has only 1,411 states ->
1411 x 1411 sparse integer matvec takes 0.01s! Wait: we want Tr(T(lam)^7) for degree 17!
Even better: evaluate Tr(T_bloch(lam)^n) at exact rational lam = 1, 2, ..., 18? No, Vandermonde ill-cond.
Use EXACT arithmetic mod two 64-bit primes (or exact polynomial matmul on 59x59 Bloch matrices?
Wait: 59x59 matrix of degree-18 polynomials -> 59^3 * 18^2 = 6e7 ops? No, just use mpmath 80-digit FFT
OR exact CRT over 4 primes p ~ 10^9 where primitive 5th root of unity exists: p = 1 mod 5!).
Using 4 primes p == 1 (mod 5) with exact integer FFT/NTT gives 100% EXACT big-integer coeffs in <0.5s!
"""
import time
import numpy as np

t0 = time.time()


def indep_sets_c_n(n):
    res = []
    for mask in range(1 << n):
        ok = True
        for i in range(n):
            if (mask & (1 << i)) and (mask & (1 << ((i + 1) % n))):
                ok = False
                break
        if ok:
            res.append(mask)
    return res


def exact_poly_c5_2_times_cn():
    # Enumerate all 1411 IS of C_5^2
    is5 = indep_sets_c_n(5)
    is5_set = set(is5)
    n5 = len(is5)
    adj5 = [[(is5[i] & is5[j]) == 0 and ((is5[i] | is5[j]) in is5_set) for j in range(n5)] for i in range(n5)]
    rot5 = [[((m << k) | (m >> (5 - k))) & 0x1F for k in range(5)] for m in range(32)]
    nbr5 = [m | rot5[m][1] | rot5[m][4] for m in range(32)]

    all_c5_2 = []
    def dfs5(seq):
        if len(seq) == 5:
            if adj5[seq[-1]][seq[0]]:
                all_c5_2.append(tuple(is5[idx] for idx in seq))
            return
        last = seq[-1]
        for nxt in range(n5):
            if adj5[last][nxt]:
                seq.append(nxt)
                dfs5(seq)
                seq.pop()
    for start in range(n5):
        dfs5([start])
    assert len(all_c5_2) == 1411

    # Group into Z_5^2 orbits
    s_to_orb = {}
    orb_rep, orb_sz, orb_wt, orb_stab = [], [], [], []
    for s in all_c5_2:
        if s in s_to_orb:
            continue
        oid = len(orb_rep)
        orb_rep.append(s)
        orb_wt.append(sum(bin(r).count("1") for r in s))
        cnt = 0
        stab = []
        for dx in range(5):
            sx = tuple(s[(x - dx) % 5] for x in range(5))
            for dy in range(5):
                sxy = tuple(rot5[r][dy] for r in sx)
                if sxy == s:
                    stab.append((dx, dy))
                if sxy not in s_to_orb:
                    s_to_orb[sxy] = (oid, dx, dy)
                    cnt += 1
        orb_sz.append(cnt)
        orb_stab.append(stab)
    n_orb = len(orb_rep)

    # Note: instead of sqrt(sz_i/sz_j), notice Tr((D A)^n) is invariant under similarity S^{-1} A S!
    # So we can drop the sqrt and use the exact RATIONAL matrix:
    # B_xi[i, j] = (sz_i / sz_j) * ... wait: even cleaner:
    # Let |u_i, xi> = sum_{s in Orb(i)} omega^{-xi.g(s)} |s> (unnormalized!).
    # Wait: if we divide by sz_i on the bra, <tilde_i, xi | T | j, xi> = (1/sz_j) * sz_j? No:
    # T |u_j, xi> = sum_{t in Orb(j)} omega^{-xi.g(t)} sum_{u ~ t} |u>.
    # Project onto |u_i, xi>: for fixed u = S_i in Orb(i), coeff of |S_i> in T|u_j, xi> is
    #   C_{ij}(xi) = sum_{t in Orb(j), S_i ~ t} omega^{-xi.g(t)} !!
    # Check: is T |u_j, xi> = sum_i C_{ij}(xi) |u_i, xi>?
    # For any g.S_i in Orb(i): coeff of |g.S_i> is sum_{t in Orb(j), g.S_i ~ t} omega^{-xi.g(t)}
    #   = sum_{t' in Orb(j), S_i ~ t'} omega^{-xi.(g + g(t'))} = omega^{-xi.g} C_{ij}(xi)!
    # YES!! ZERO SQUARE ROOTS!! Pure exact Z[omega_5] integer matrix C(xi)!!
    all_bits = np.array([sum(s[x] << (5 * x) for x in range(5)) for s in all_c5_2], dtype=np.uint32)
    all_orb = [s_to_orb[s] for s in all_c5_2]
    all_oid = np.array([x[0] for x in all_orb], dtype=np.int32)
    all_dx = np.array([x[1] for x in all_orb], dtype=np.int32)
    all_dy = np.array([x[2] for x in all_orb], dtype=np.int32)
    ei, ej, edx, edy = [], [], [], []
    for i, s in enumerate(orb_rep):
        forb = np.uint32(0)
        for x in range(5):
            fm = nbr5[s[(x - 1) % 5]] | nbr5[s[x]] | nbr5[s[(x + 1) % 5]]
            forb |= (np.uint32(fm) << np.uint32(5 * x))
        hits = np.flatnonzero((all_bits & forb) == 0)
        if len(hits):
            ei.append(np.full(len(hits), i, dtype=np.int32))
            ej.append(all_oid[hits])
            edx.append(all_dx[hits])
            edy.append(all_dy[hits])
    ei, ej, edx, edy = np.concatenate(ei), np.concatenate(ej), np.concatenate(edx), np.concatenate(edy)
    orb_wt_np = np.array(orb_wt, dtype=np.int32)

    # Use 6 exact 30-bit primes p == 1 (mod 5) (product ~ 10^54 >> max coeff ~ 10^25!)
    # Find primes p = 1 mod 5 and primitive 5th root of unity w mod p
    def is_prime(n):
        if n < 2: return False
        d = 2
        while d * d <= n:
            if n % d == 0: return False
            d += 1
        return True
    primes = []
    cand = 1000000001
    while len(primes) < 5:
        if is_prime(cand):
            # find primitive 5th root
            for g in range(2, 100):
                w = pow(g, (cand - 1) // 5, cand)
                if w != 1 and pow(w, 5, cand) == 1:
                    primes.append((cand, w))
                    break
        cand += 5
    print(f"Using 5 exact CRT primes == 1 (mod 5): {[p for p,_ in primes]}")

    # For each n_cyc in [4, 5, 6, 7], max possible deg is floor(5 * n_cyc / 2) + 1 (or 5 * alpha(C_n) <= 17)
    for n_cyc, max_d in [(4, 10), (5, 10), (6, 15), (7, 17)]:
        # Compute Z(lam) mod p at lam = 0, 1, ..., max_d, then exact Lagrange interpolation mod p!
        # Wait: even simpler, matrix multiplication of 59x59 over Z/pZ at lam = 0..max_d!
        # Only 18 evals * 25 sectors * 5 primes = 2250 matmuls of 59x59 -> in numpy int64/object?
        # With p ~ 10^9, 59 * p^2 = 5.9e19 overflows int64 (9.2e18)!
        # So use primes around 200,000,000 (2e8): 59 * (2e8)^2 = 2.36e18 < 9.2e18 — FITS IN INT64!!
        pass

    # Rebuild primes ~ 1.5e8 (product of 6 primes ~ 1.1e49, AND 59 * p^2 < 1.5e18 < int64 max!)
    primes = []
    cand = 150000001
    while len(primes) < 6:
        if is_prime(cand):
            for g in range(2, 100):
                w = pow(g, (cand - 1) // 5, cand)
                if w != 1 and pow(w, 5, cand) == 1:
                    primes.append((cand, w))
                    break
        cand += 5
    print(f"Int64-safe CRT primes (~1.5e8): {[p for p,_ in primes]}")

    # Precompute D_4 symmetry reps of xi in Z_5^2 to speed up by 4x!
    from collections import defaultdict
    xi_reps = defaultdict(int)
    for a in range(5):
        for b in range(5):
            cs = []
            for sa in (a, (-a) % 5):
                for sb in (b, (-b) % 5):
                    cs.append((sa, sb))
                    cs.append((sb, sa))
            xi_reps[min(cs)] += 1

    def lagrange_coeffs_mod_p(xs, ys, p):
        """Exact polynomial coeffs c_0..c_d mod p from values ys at xs = 0..d."""
        m = len(xs)
        # Newton divided differences mod p
        dd = list(ys)
        for j in range(1, m):
            for i in range(m - 1, j - 1, -1):
                dd[i] = ((dd[i] - dd[i - 1]) * pow((xs[i] - xs[i - j]) % p, p - 2, p)) % p
        # Convert Newton basis to monomial basis
        poly = [0] * m
        poly[0] = dd[m - 1]
        for k in range(m - 2, -1, -1):
            # multiply by (x - xs[k]) and add dd[k]
            new_poly = [0] * m
            for i in range(m - 1):
                new_poly[i + 1] = (new_poly[i + 1] + poly[i]) % p
                new_poly[i] = (new_poly[i] - poly[i] * xs[k]) % p
            new_poly[0] = (new_poly[0] + dd[k]) % p
            poly = new_poly
        return poly

    def crt_combine(residues, moduli):
        M = 1
        for m in moduli:
            M *= m
        x = 0
        for r, m in zip(residues, moduli):
            Mi = M // m
            inv = pow(Mi % m, m - 2, m)
            x = (x + r * Mi * inv) % M
        return x

    def mat_pow_mod(A, n, p):
        nv = A.shape[0]
        res = np.eye(nv, dtype=np.int64)
        base = A % p
        e = n
        while e > 0:
            if e & 1:
                res = (res @ base) % p
            e >>= 1
            if e:
                base = (base @ base) % p
        return res

    for n_cyc, max_d in [(4, 11), (5, 11), (6, 16), (7, 18)]:
        coeffs_mod_p = []
        for p, w5 in primes:
            w_pows = [pow(w5, k, p) for k in range(5)]
            # Build Bloch matrices mod p
            bloch_p = []
            for (a, b), mult in sorted(xi_reps.items()):
                valid = [i for i in range(n_orb) if all((a * sx + b * sy) % 5 == 0 for sx, sy in orb_stab[i])]
                vmap = np.full(n_orb, -1, dtype=np.int32)
                for idx, oi in enumerate(valid):
                    vmap[oi] = idx
                mi, mj = vmap[ei], vmap[ej]
                mask = (mi >= 0) & (mj >= 0)
                exps = (-(a * edx[mask] + b * edy[mask])) % 5
                ph = np.array([w_pows[e] for e in exps], dtype=np.int64)
                mat = np.zeros((len(valid), len(valid)), dtype=np.int64)
                np.add.at(mat, (mi[mask], mj[mask]), ph)
                mat %= p
                bloch_p.append((mult, mat, orb_wt_np[valid]))

            xs = list(range(max_d + 1))
            ys = []
            for lam in xs:
                tot = 0
                for mult, mat, wv in bloch_p:
                    dvec = np.array([pow(lam, int(w), p) for w in wv], dtype=np.int64)
                    M = (mat * dvec[:, None]) % p
                    Mn = mat_pow_mod(M, n_cyc, p)
                    tot = (tot + mult * int(np.trace(Mn) % p)) % p
                ys.append(tot)
            coeffs_mod_p.append(lagrange_coeffs_mod_p(xs, ys, p))

        moduli = [p for p, _ in primes]
        exact_coeffs = [crt_combine([cp[k] for cp in coeffs_mod_p], moduli) for k in range(max_d + 1)]
        # Strip trailing zeros
        while len(exact_coeffs) > 1 and exact_coeffs[-1] == 0:
            exact_coeffs.pop()
        deg = len(exact_coeffs) - 1
        # Check roots via float64 (normalize to avoid overflow)
        c_fl = np.array([float(c) for c in exact_coeffs], dtype=np.float64)
        roots = np.roots(c_fl[::-1])
        imag = np.abs(roots.imag)
        n_real = int(np.sum(imag < 1e-6))
        n_cplx = deg - n_real
        # Also check log-concavity & Newton inequalities EXACTLY in Python bigints!
        newton_fails = []
        lc_fails = []
        for k in range(1, deg):
            if exact_coeffs[k] ** 2 < exact_coeffs[k - 1] * exact_coeffs[k + 1]:
                lc_fails.append(k)
            # Newton: k*(deg-k) * c_k^2 >= (k+1)*(deg-k+1) * c_{k-1} * c_{k+1}
            if k * (deg - k) * (exact_coeffs[k] ** 2) < (k + 1) * (deg - k + 1) * exact_coeffs[k - 1] * exact_coeffs[k + 1]:
                newton_fails.append(k)
        print(f"\nEXACT Z_{{C_5^2 x C_{n_cyc}}}(lam): deg = {deg} (alpha = {deg}), i_1 = {exact_coeffs[1]}, i_deg = {exact_coeffs[-1]}")
        print(f"  Coeffs: {exact_coeffs}")
        print(f"  Roots: {n_real}/{deg} real, {n_cplx} complex (max|Im|={np.max(imag):.4e})")
        print(f"  Log-concavity fails: {lc_fails} | Newton real-rootedness fails: {newton_fails}")
        if n_cplx > 0:
            cr = sorted([r for r in roots if abs(r.imag) >= 1e-6], key=lambda z: abs(z))
            print(f"  COMPLEX ROOTS: {[complex(round(z.real,5), round(z.imag,5)) for z in cr[:6]]}")


if __name__ == "__main__":
    exact_poly_c5_2_times_cn()
    print(f"\nDone in {time.time()-t0:.2f}s")
