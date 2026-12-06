#!/usr/bin/env python3
"""Group cohomology (F_2 sign cocycles, F_7 invariant sublattices & glide cocycles) in D_7 wr S_d."""
import itertools
from collections import deque


def compose(a, b, d):
    ap, asgn, ash = a
    bp, bsgn, bsh = b
    rp = tuple(bp[ap[i]] for i in range(d))
    rsgn = tuple(asgn[i] * bsgn[ap[i]] for i in range(d))
    rsh = tuple((((asgn[i] * bsh[ap[i]]) % 7) + ash[i]) % 7 for i in range(d))
    return (rp, rsgn, rsh)


def identity(d):
    return (tuple(range(d)), tuple([1] * d), tuple([0] * d))


def close_py(gens, d, max_order=5000):
    eid = identity(d)
    seen = {eid}
    elems = [eid]
    q = deque([eid])
    while q:
        cur = q.popleft()
        for g in gens:
            for nxt in (compose(g, cur, d), compose(cur, g, d)):
                if nxt not in seen:
                    seen.add(nxt)
                    elems.append(nxt)
                    q.append(nxt)
                    if len(elems) > max_order:
                        return None
    return elems


def write_gens(gens, d, path):
    with open(path, "w") as f:
        for p, s, t in gens:
            f.write(
                " ".join(str(x) for x in p)
                + " "
                + " ".join(str(1 if x == 1 else -1) for x in s)
                + " "
                + " ".join(str(x % 7) for x in t)
                + "\n"
            )


def _rref_f2(rows, ncols):
    """Return pivot columns and RREF rows over F_2."""
    M = [r[:] for r in rows]
    pivots = []
    r_idx = 0
    for c in range(ncols):
        piv = None
        for i in range(r_idx, len(M)):
            if M[i][c]:
                piv = i
                break
        if piv is None:
            continue
        M[r_idx], M[piv] = M[piv], M[r_idx]
        for i in range(len(M)):
            if i != r_idx and M[i][c]:
                M[i] = [a ^ b for a, b in zip(M[i], M[r_idx])]
        pivots.append(c)
        r_idx += 1
    return pivots, M[:r_idx]


def _nullspace_f2(rows, ncols):
    pivots, rref = _rref_f2(rows, ncols)
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for r_i, pc in enumerate(pivots):
            if rref[r_i][fc]:
                vec[pc] = 1
        basis.append(vec)
    return basis


def _rref_f7(rows, ncols):
    M = [[x % 7 for x in r] for r in rows]
    pivots = []
    r_idx = 0
    for c in range(ncols):
        piv = None
        for i in range(r_idx, len(M)):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r_idx], M[piv] = M[piv], M[r_idx]
        inv = pow(M[r_idx][c], 5, 7)  # a^-1 mod 7
        M[r_idx] = [(x * inv) % 7 for x in M[r_idx]]
        for i in range(len(M)):
            if i != r_idx and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [(M[i][j] - fac * M[r_idx][j]) % 7 for j in range(ncols)]
        pivots.append(c)
        r_idx += 1
    return pivots, M[:r_idx]


def _nullspace_f7(rows, ncols):
    pivots, rref = _rref_f7(rows, ncols)
    piv_set = set(pivots)
    free_cols = [c for c in range(ncols) if c not in piv_set]
    basis = []
    for fc in free_cols:
        vec = [0] * ncols
        vec[fc] = 1
        for r_i, pc in enumerate(pivots):
            if rref[r_i][fc] != 0:
                vec[pc] = (-rref[r_i][fc]) % 7
        basis.append(vec)
    return basis


def sign_cocycles_h1(perm_gens, d, max_order=1500):
    """
    Enumerate ALL non-conjugate sign cocycle lifts H_eps <= C_2^d wr H_0
    representing distinct classes in H^1(H_0, F_2^d).
    Note: perm_gens are permutations p (tuple of len d) where (p.x)_i = x[p[i]].
    """
    eid = tuple(range(d))
    # Build BFS spanning tree of H_0 using right multiplication: cur_new = g_k * cur
    # Wait: in our compose((p,1,0), (q,1,0)), (a*b).perm[i] = b[a[i]].
    def pcomp(a, b):
        return tuple(b[a[i]] for i in range(d))

    elem_to_idx = {eid: 0}
    elems = [eid]
    # Express each elem's cocycle value in terms of r*d generator bits:
    # A cocycle c(g) in F_2^d satisfies c(a*b)[i] = c(a)[i] XOR c(b)[a[i]].
    r = len(perm_gens)
    ncols = r * d
    # Symbolic vector of len ncols for each elem's d coordinates: sym[elem_idx][i] = bitmask (int) over ncols vars
    sym = [[0] * d]
    eqs = []  # integers representing F_2 equations over ncols vars

    q = deque([0])
    while q:
        u_idx = q.popleft()
        u = elems[u_idx]
        for k, g in enumerate(perm_gens):
            v = pcomp(g, u)  # v = g * u
            # c(g * u)[i] = c(g)[i] ^ c(u)[g[i]]
            expr = [((1 << (k * d + i)) ^ sym[u_idx][g[i]]) for i in range(d)]
            if v not in elem_to_idx:
                v_idx = len(elems)
                elem_to_idx[v] = v_idx
                elems.append(v)
                sym.append(expr)
                q.append(v_idx)
                if len(elems) > max_order:
                    return []
            else:
                v_idx = elem_to_idx[v]
                for i in range(d):
                    rel = expr[i] ^ sym[v_idx][i]
                    if rel:
                        eqs.append(rel)

    rows = [[(eq >> c) & 1 for c in range(ncols)] for eq in eqs]
    z1_basis = _nullspace_f2(rows, ncols)

    # Coboundaries B^1: for u in F_2^d, c_u(g_k)[i] = u[i] ^ u[g_k[i]]
    b1_rows = []
    for coord in range(d):
        row = [0] * ncols
        for k, g in enumerate(perm_gens):
            for i in range(d):
                bit = (1 if i == coord else 0) ^ (1 if g[i] == coord else 0)
                row[k * d + i] = bit
        b1_rows.append(row)

    # Quotient Z^1 / B^1: pick basis of Z^1 that extends B^1
    _, b1_rref = _rref_f2(b1_rows, ncols)
    b1_pivs, _ = _rref_f2(b1_rows, ncols)
    # Reduce each z in z1_basis against b1_rref
    quot_basis = []
    cur_rows = [r[:] for r in b1_rref]
    for z in z1_basis:
        v = z[:]
        for r_i, pc in enumerate(b1_pivs):
            if v[pc]:
                v = [a ^ b for a, b in zip(v, b1_rref[r_i])]
        # Check if linearly independent of cur_rows
        pivs_before, _ = _rref_f2(cur_rows, ncols)
        pivs_after, rref_after = _rref_f2(cur_rows + [v], ncols)
        if len(pivs_after) > len(pivs_before):
            quot_basis.append(z)
            cur_rows.append(v)

    # Enumerate all 2^dim(H^1) classes (cap at dim <= 6 -> 64 classes)
    dim_h1 = len(quot_basis)
    lifts = []
    for mask in range(1 << min(dim_h1, 6)):
        vec = [0] * ncols
        for b in range(min(dim_h1, 6)):
            if (mask >> b) & 1:
                vec = [x ^ y for x, y in zip(vec, quot_basis[b])]
        gens_lifted = []
        for k, g in enumerate(perm_gens):
            sgn = tuple(-1 if vec[k * d + i] else 1 for i in range(d))
            gens_lifted.append((g, sgn, tuple([0] * d)))
        lifts.append((mask, gens_lifted))
    return lifts


def shift_cocycles_h1(lin_gens, d, max_order=1500):
    """
    Given K <= C_2^d wr S_d (generators with zero shifts), compute H^1(K, F_7^d):
    all non-conjugate pure glide/shift cocycles t: K -> F_7^d!
    """
    eid = identity(d)
    elem_to_idx = {eid: 0}
    elems = [eid]
    r = len(lin_gens)
    ncols = r * d
    # Symbolic F_7 linear expressions: list of d lists of length ncols
    sym = [[[0] * ncols for _ in range(d)]]
    eqs = []

    q = deque([0])
    while q:
        u_idx = q.popleft()
        u = elems[u_idx]
        for k, g in enumerate(lin_gens):
            v = compose(g, u, d)
            # t(g*u)[i] = g.sign[i] * t(u)[g.perm[i]] + t(g)[i] mod 7
            expr = []
            gp, gs, _ = g
            for i in range(d):
                row = [(gs[i] * sym[u_idx][gp[i]][c]) % 7 for c in range(ncols)]
                row[k * d + i] = (row[k * d + i] + 1) % 7
                expr.append(row)
            if v not in elem_to_idx:
                v_idx = len(elems)
                elem_to_idx[v] = v_idx
                elems.append(v)
                sym.append(expr)
                q.append(v_idx)
                if len(elems) > max_order:
                    return []
            else:
                v_idx = elem_to_idx[v]
                for i in range(d):
                    diff = [(expr[i][c] - sym[v_idx][i][c]) % 7 for c in range(ncols)]
                    if any(diff):
                        eqs.append(diff)

    z1_basis = _nullspace_f7(eqs, ncols)
    if not z1_basis:
        return []

    # Coboundaries: t_u(g_k)[i] = u[i] - g_k.sign[i] * u[g_k.perm[i]]
    b1_rows = []
    for coord in range(d):
        row = [0] * ncols
        for k, (gp, gs, _) in enumerate(lin_gens):
            for i in range(d):
                val = (1 if i == coord else 0) - (gs[i] if gp[i] == coord else 0)
                row[k * d + i] = val % 7
        b1_rows.append(row)

    b1_pivs, b1_rref = _rref_f7(b1_rows, ncols)
    quot_basis = []
    cur_rows = [r[:] for r in b1_rref]
    for z in z1_basis:
        v = z[:]
        for r_i, pc in enumerate(b1_pivs):
            if v[pc] != 0:
                fac = v[pc]
                v = [(v[j] - fac * b1_rref[r_i][j]) % 7 for j in range(ncols)]
        p_bef, _ = _rref_f7(cur_rows, ncols)
        p_aft, _ = _rref_f7(cur_rows + [v], ncols)
        if len(p_aft) > len(p_bef):
            quot_basis.append(z)
            cur_rows.append(v)

    return quot_basis


# Canonical non-abelian permutation group constructors
def gen_cyclic(d):
    return [tuple((i + 1) % d for i in range(d))]


def gen_dihedral(d):
    rot = tuple((i + 1) % d for i in range(d))
    ref = tuple((d - 1 - i) % d for i in range(d))
    return [rot, ref]


def gen_agl1(p):
    """Frobenius AGL(1, p) of order p*(p-1) on p points (prime p)."""
    # Find primitive root mod p
    for a in range(2, p):
        s = set(pow(a, k, p) for k in range(1, p))
        if len(s) == p - 1:
            prim = a
            break
    shift = tuple((i + 1) % p for i in range(p))
    mult = tuple((prim * i) % p for i in range(p))
    return [shift, mult]


def gen_f21_on7():
    """Frobenius F_21 = C_7 : C_3 on 7 points."""
    shift = tuple((i + 1) % 7 for i in range(7))
    mult2 = tuple((2 * i) % 7 for i in range(7))
    return [shift, mult2]


def gen_pgl2(p):
    """PGL(2, p) acting transitively on p+1 points {0..p-1, p=infty}."""
    pts = list(range(p)) + [p]
    def apply_mobius(a, b, c, d_):
        perm = []
        for z in pts:
            if z == p:
                nz = p if c == 0 else (a * pow(c, p - 2, p)) % p
            else:
                denom = (c * z + d_) % p
                if denom == 0:
                    nz = p
                else:
                    nz = ((a * z + b) * pow(denom, p - 2, p)) % p
            perm.append(nz)
        return tuple(perm)

    # Generators of GL(2, p): shift z->z+1, inv z->-1/z, scale z->prim*z
    for a in range(2, p):
        if len(set(pow(a, k, p) for k in range(1, p))) == p - 1:
            prim = a
            break
    g1 = apply_mobius(1, 1, 0, 1)
    g2 = apply_mobius(0, -1 % p, 1, 0)
    g3 = apply_mobius(prim, 0, 0, 1)
    return [g1, g2, g3]


def gen_psl2(p):
    """PSL(2, p) acting on p+1 points (or on p points for p=7!)."""
    pts = list(range(p)) + [p]
    def apply_mobius(a, b, c, d_):
        perm = []
        for z in pts:
            if z == p:
                nz = p if c == 0 else (a * pow(c, p - 2, p)) % p
            else:
                denom = (c * z + d_) % p
                nz = p if denom == 0 else ((a * z + b) * pow(denom, p - 2, p)) % p
            perm.append(nz)
        return tuple(perm)

    for a in range(2, p):
        if len(set(pow(a, k, p) for k in range(1, p))) == p - 1:
            prim = a
            break
    g1 = apply_mobius(1, 1, 0, 1)
    g2 = apply_mobius(0, -1 % p, 1, 0)
    g3 = apply_mobius(prim, 0, 0, pow(prim, p - 2, p))
    return [g1, g2, g3]


def gen_psl2_7_fano():
    """PSL(2, 7) of order 168 acting 2-transitively on 7 points of Fano plane PG(2, 2)."""
    # Points of PG(2,2) = nonzero vectors in F_2^3: 1..7 -> mapped to 0..6
    # GL(3, 2) generators:
    # g1: (x0, x1, x2) -> (x0 ^ x1, x1, x2)
    # g2: cycle (x0, x1, x2) -> (x1, x2, x0)
    # g3: (x0, x1, x2) -> (x0, x1 ^ x2, x2) -- wait, g1 and cyclic shift generate SL(3,2)!
    # Wait: let's check order of <g1, g2>: in GL(3,2), transvection e0->e0+e1 + 3-cycle of basis!
    # Wait: (0,1,2) cycle + e0->e0+e1 generates ALL of GL(3,2) = PSL(2,7)! Let's verify in close_py!
    def mat_perm(M):
        perm = []
        for v in range(1, 8):
            b0, b1, b2 = v & 1, (v >> 1) & 1, (v >> 2) & 1
            n0 = (M[0][0] * b0 ^ M[0][1] * b1 ^ M[0][2] * b2) & 1
            n1 = (M[1][0] * b0 ^ M[1][1] * b1 ^ M[1][2] * b2) & 1
            n2 = (M[2][0] * b0 ^ M[2][1] * b1 ^ M[2][2] * b2) & 1
            nv = n0 | (n1 << 1) | (n2 << 2)
            perm.append(nv - 1)
        return tuple(perm)

    M1 = [[1, 1, 0], [0, 1, 0], [0, 0, 1]]
    M2 = [[0, 1, 0], [0, 0, 1], [1, 0, 0]]
    return [mat_perm(M1), mat_perm(M2)]


def gen_agl3_2_on8():
    """AGL(3, 2) = 2^3 : PSL(2, 7) of order 1344 acting 3-transitively on 8 points."""
    p7 = gen_psl2_7_fano()
    # Extend Fano perms fixing 0 (origin of F_2^3) to all 8 points (0..7), plus translation x -> x ^ 1
    gens = []
    for g in p7:
        # g acts on 0..6 representing 1..7; shift +1 and put 0 -> 0
        ng = [0] + [x + 1 for x in g]
        gens.append(tuple(ng))
    trans1 = tuple(v ^ 1 for v in range(8))
    gens.append(trans1)
    return gens


if __name__ == "__main__":
    # Quick self-test of all group generators and cohomology solvers
    for name, d, p_gens in [
        ("F20_d5", 5, gen_agl1(5)),
        ("A5_d5", 5, [(1, 2, 0, 3, 4), (0, 2, 3, 4, 1)]),
        ("PGL2_5_d6", 6, gen_pgl2(5)),
        ("PSL2_5_d6", 6, gen_psl2(5)),
        ("F21_d7", 7, gen_f21_on7()),
        ("AGL1_7_d7", 7, gen_agl1(7)),
        ("PSL2_7_d7", 7, gen_psl2_7_fano()),
        ("PGL2_7_d8", 8, gen_pgl2(7)),
        ("AGL3_2_d8", 8, gen_agl3_2_on8()),
    ]:
        lifted = sign_cocycles_h1(p_gens, d, max_order=2000)
        lin_gens = [(p, tuple([1] * d), tuple([0] * d)) for p in p_gens]
        elems = close_py(lin_gens, d, max_order=2000)
        h1_shift = shift_cocycles_h1(lin_gens, d, max_order=2000)
        print(
            f"{name:12s} d={d} |H0|={len(elems) if elems else '>2000'} "
            f"|H^1(F_2^d)|={len(lifted)} dim_H^1(F_7^d)={len(h1_shift)}"
        )
