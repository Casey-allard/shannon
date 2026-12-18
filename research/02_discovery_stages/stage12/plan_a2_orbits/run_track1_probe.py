#!/usr/bin/env python3
"""Track 1 Round 1 sweep: Non-abelian subgroups H <= D_7 wr S_d (d=5, 6, 7)."""
import os
import subprocess
import sys
import time
from track1_groups import (
    compose,
    identity,
    close_py,
    write_gens,
    sign_cocycles_h1,
    shift_cocycles_h1,
    gen_cyclic,
    gen_dihedral,
    gen_agl1,
    gen_f21_on7,
    gen_pgl2,
    gen_psl2,
    gen_psl2_7_fano,
    _rref_f7,
    _nullspace_f7,
)
from solve_mwis import solve_graph
from verify_witness import save_witness

BASE = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits"
ENGINE = os.path.join(BASE, "a2_engine")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)


def lift_perms(p_gens, d):
    return [(p, tuple([1] * d), tuple([0] * d)) for p in p_gens]


def neg_id_gen(d):
    return (tuple(range(d)), tuple([-1] * d), tuple([0] * d))


def shift_gen(vec, d):
    return (tuple(range(d)), tuple([1] * d), tuple(x % 7 for x in vec))


def embed_block(gens_a, da, gens_b, db):
    """Direct product embedding of G_a <= D_7 wr S_da and G_b <= D_7 wr S_db into d = da + db."""
    d = da + db
    out = []
    for pa, sa, ta in gens_a:
        p = tuple(list(pa) + list(range(da, d)))
        s = tuple(list(sa) + [1] * db)
        t = tuple(list(ta) + [0] * db)
        out.append((p, s, t))
    for pb, sb, tb in gens_b:
        p = tuple(list(range(da)) + [da + x for x in pb])
        s = tuple([1] * da + list(sb))
        t = tuple([0] * da + list(tb))
        out.append((p, s, t))
    return out


def embed_coupled_sign(gens_a, da, char_fn, db=1):
    """Embed G_a on da coords, flipping sign of coord da according to char_fn(g) in {+1, -1}."""
    d = da + db
    out = []
    for g in gens_a:
        pa, sa, ta = g
        c = char_fn(g)
        p = tuple(list(pa) + list(range(da, d)))
        s = tuple(list(sa) + [c] * db)
        t = tuple(list(ta) + [0] * db)
        out.append((p, s, t))
    return out


def perm_parity(p):
    inv = 0
    n = len(p)
    for i in range(n):
        for j in range(i + 1, n):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv % 2) else 1


def find_invariant_1d_indep(lin_gens, d):
    """Find 1D K-invariant subspaces L=<v> over F_7 that avoid {-1,0,1}^d."""
    # v is an eigenvector with same eigenvalue (modulo scalar) or fixed by K?
    # Specifically check eigenvectors of sum/simple combinations or brute force all 1-dim lines for d<=7!
    # Wait: for d=5,6,7, check if v in F_7^d has Orbit_K(v) <= F_7 * v!
    # An invariant 1D line means for every generator g, g*v = lambda_g * v mod 7.
    # For each tuple of eigenvalues lambda_g in {1..6}, solve nullspace!
    # Even simpler: for linear K with <= 3 generators, brute force lambda in {1..6}^r (at most 216 combos!).
    r = len(lin_gens)
    if 6**r > 1500:
        # Just test standard all-1 and simple vectors
        cands = [[1] * d]
        found = []
        for v in cands:
            ok = True
            for gp, gs, _ in lin_gens:
                nv = [(gs[i] * v[gp[i]]) % 7 for i in range(d)]
                # Check if nv is a scalar multiple of v
                nz = next((i for i in range(d) if v[i] != 0), None)
                if nz is None or nv[nz] == 0:
                    ok = False
                    break
                lam = (nv[nz] * pow(v[nz], 5, 7)) % 7
                if any((lam * v[i]) % 7 != nv[i] for i in range(d)):
                    ok = False
                    break
            if ok:
                found.append(v)
        return found

    import itertools
    found_keys = set()
    found = []
    for lams in itertools.product(range(1, 7), repeat=r):
        rows = []
        for k, (gp, gs, _) in enumerate(lin_gens):
            lam = lams[k]
            for i in range(d):
                row = [0] * d
                row[i] = (row[i] - lam) % 7
                row[gp[i]] = (row[gp[i]] + gs[i]) % 7
                rows.append(row)
        ns = _nullspace_f7(rows, d)
        if len(ns) == 1:
            v = ns[0]
            # Check independence: none of 1..6 * v in {-1, 0, 1}^d
            indep = True
            for m in range(1, 7):
                if all(((m * x) % 7) in (0, 1, 6) for x in v):
                    indep = False
                    break
            if indep:
                # Normalize first nonzero to 1
                nz = next(i for i in range(d) if v[i] != 0)
                inv = pow(v[nz], 5, 7)
                vn = tuple((x * inv) % 7 for x in v)
                if vn not in found_keys:
                    found_keys.add(vn)
                    found.append(list(vn))
    return found


def quotient_shift_cocycles(lin_gens, L_basis, d, max_order=1500):
    """
    Compute non-trivial cocycles in Z^1(K, F_7^d / L) that are NOT in B^1(K, F_7^d / L)
    (and check which ones lift cleanly to a finite group in D_7 wr S_d containing L!).
    Actually: in F_7^d / L, ANY cocycle t_bar: K -> F_7^d / L defines an extension H = L . K!
    """
    # Map any vector v mod 7 to canonical coset rep by reducing against RREF of L_basis!
    _, L_rref = _rref_f7(L_basis, d)
    L_pivs, _ = _rref_f7(L_basis, d)
    # Free coords (size r_quot = d - dim(L)):
    piv_set = set(L_pivs)
    free_cols = [c for c in range(d) if c not in piv_set]
    # Build matrix M_proj reducing F_7^d -> F_7^d / L (representing cosets by free_cols? Wait: L-invariant action!)
    # Express each basis vector e_j mod L in terms of free_cols:
    e_mod_L = []
    for j in range(d):
        v = [0] * d
        v[j] = 1
        for r_i, pc in enumerate(L_pivs):
            if v[pc] != 0:
                fac = v[pc]
                v = [(v[c] - fac * L_rref[r_i][c]) % 7 for c in range(d)]
        e_mod_L.append([v[c] for c in free_cols])

    rq = len(free_cols)
    if rq == 0:
        return []

    eid = identity(d)
    elem_to_idx = {eid: 0}
    elems = [eid]
    r = len(lin_gens)
    ncols = r * rq
    sym = [[[0] * ncols for _ in range(rq)]]
    eqs = []

    from collections import deque
    q = deque([0])
    while q:
        u_idx = q.popleft()
        u = elems[u_idx]
        for k, g in enumerate(lin_gens):
            v = compose(g, u, d)
            gp, gs, _ = g
            # Action of g on coset rep (free_cols -> F_7^d -> mod L -> rq coords):
            # g(e_{free_cols[m]}) has coord i = gs[i] if gp[i] == free_cols[m], i.e. e_{gp^-1(free_cols[m])}!
            # Easier: compute matrix A_g (rq x rq) directly: column m = image of e_{free_cols[m]} under g, reduced mod L!
            A_g = [[0] * rq for _ in range(rq)]
            for m, fc in enumerate(free_cols):
                img = [0] * d
                for i in range(d):
                    if gp[i] == fc:
                        img[i] = gs[i] % 7
                # reduce img mod L
                red = [0] * rq
                for j in range(d):
                    if img[j] != 0:
                        for ri in range(rq):
                            red[ri] = (red[ri] + img[j] * e_mod_L[j][ri]) % 7
                for ri in range(rq):
                    A_g[ri][m] = red[ri]

            expr = []
            for ri in range(rq):
                row = [0] * ncols
                for m in range(rq):
                    if A_g[ri][m]:
                        for c in range(ncols):
                            row[c] = (row[c] + A_g[ri][m] * sym[u_idx][m][c]) % 7
                row[k * rq + ri] = (row[k * rq + ri] + 1) % 7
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
                for ri in range(rq):
                    diff = [(expr[ri][c] - sym[v_idx][ri][c]) % 7 for c in range(ncols)]
                    if any(diff):
                        eqs.append(diff)

    z1_basis = _nullspace_f7(eqs, ncols)
    if not z1_basis:
        return []

    # Coboundaries in F_7^d / L
    b1_rows = []
    for coord in range(rq):
        fc = free_cols[coord]
        row = [0] * ncols
        for k, (gp, gs, _) in enumerate(lin_gens):
            # image of e_fc under g:
            img = [0] * d
            for i in range(d):
                if gp[i] == fc:
                    img[i] = gs[i] % 7
            red = [0] * rq
            for j in range(d):
                if img[j] != 0:
                    for ri in range(rq):
                        red[ri] = (red[ri] + img[j] * e_mod_L[j][ri]) % 7
            for ri in range(rq):
                val = (1 if ri == coord else 0) - red[ri]
                row[k * rq + ri] = val % 7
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

    # Convert each basis element back to d-dim shift vectors for each generator
    lifted_sets = []
    for z in quot_basis:
        new_gens = []
        for k, (gp, gs, _) in enumerate(lin_gens):
            t_vec = [0] * d
            for ri, fc in enumerate(free_cols):
                t_vec[fc] = z[k * rq + ri] % 7
            new_gens.append((gp, gs, tuple(t_vec)))
        for lv in L_basis:
            new_gens.append(shift_gen(lv, d))
        lifted_sets.append(new_gens)
    return lifted_sets


def run_case(d, tag, gens, tlim=20.0, best_tracker=None):
    gfile = os.path.join(RES, f"t1_d{d}_{tag}.gens")
    graph_file = os.path.join(RES, f"t1_d{d}_{tag}.a2gr")
    write_gens(gens, d, gfile)
    p = subprocess.run(
        [ENGINE, "orbit", str(d), gfile, graph_file, "25000", "10"],
        capture_output=True,
        text=True,
    )
    if p.returncode != 0:
        print(f"[SKIP] d={d} {tag}: {p.stderr.strip()}")
        return None
    info = p.stdout.strip()
    # Parse surv_orbits and surv_wt
    parts = dict(kv.split("=") for kv in info.split()[1:] if "=" in kv)
    surv_m = int(parts["surv_orbits"])
    surv_wt = int(parts["surv_wt"])
    H_ord = int(parts["|H|"])
    edges = int(parts["edges"])
    is_ab = int(parts["abelian"])

    # Quick bound pruning: if surv_wt <= current baseline-50 or M > 8000, handle smartly
    if surv_m == 0:
        print(f"[ZERO] d={d} {tag:28s} |H|={H_ord} surv_orbits=0")
        return None
    if surv_m > 18000:
        print(f"[TOO_BIG] d={d} {tag:28s} |H|={H_ord} surv_m={surv_m} surv_wt={surv_wt}")
        return None

    t0 = time.time()
    if edges > 60000 or surv_m > 2500:
        # Fast 10-thread C++ bitset ILS first!
        reps_tmp = os.path.join(RES, f"t1_d{d}_{tag}.ils.reps")
        coset_bin = os.path.join(BASE, "coset_fast")
        ip = subprocess.run(
            [coset_bin, "solve_a2gr", graph_file, "2500", "42", reps_tmp, "10"],
            capture_output=True,
            text=True,
            check=True,
        )
        # parse best_wt=...
        ip_parts = dict(kv.split("=") for kv in ip.stdout.split() if "=" in kv)
        obj = int(ip_parts["best_wt"])
        ub = surv_wt
        st = "ILS_CPP"
        sel_reps = [int(x) for x in open(reps_tmp).read().split()]
        warm_wt = obj
        if surv_m <= 3000 and obj >= (best_tracker.get("threshold", 999999) - 80):
            res = solve_graph(graph_file, time_limit=tlim, workers=10, verbose=False)
            if res["obj"] >= obj:
                obj = res["obj"]
                sel_reps = res["selected_reps"]
            ub = res["bound"]
            st = f"ILS+{res['status']}"
    else:
        res = solve_graph(graph_file, time_limit=tlim, workers=10, verbose=False)
        obj = res["obj"]
        ub = res["bound"]
        st = res["status"]
        sel_reps = res["selected_reps"]
        warm_wt = res["warm_wt"]

    print(
        f"[T1 d={d}] {tag:30s} |H|={H_ord:4d} ab={is_ab} M_orb={surv_m:4d} E={edges:6d} "
        f"-> obj={obj:5d} (ub={ub:5d}, warm={warm_wt:5d}, {st}, {time.time()-t0:.1f}s)"
    )
    if best_tracker is not None and obj >= best_tracker.get("threshold", 0):
        reps_file = os.path.join(RES, f"t1_d{d}_{tag}.reps")
        dec_file = os.path.join(RES, f"t1_d{d}_{tag}_M{obj}.txt")
        with open(reps_file, "w") as f:
            for r in sel_reps:
                f.write(f"{r}\n")
        dp = subprocess.run(
            [ENGINE, "decode_orbit", str(d), gfile, reps_file, dec_file, "25000"],
            capture_output=True,
            text=True,
            check=True,
        )
        print(f"   >>> DECODED & VERIFIED: {dp.stdout.strip()} -> {dec_file}")
    return obj


def sweep_d5():
    print("\n================ TRACK 1: d=5 CALIBRATION & PROBE ================")
    cases = []
    # Base transitive groups on 5 pts + sign twists + -I
    for name, pg in [
        ("C5", gen_cyclic(5)),
        ("D5", gen_dihedral(5)),
        ("F20", gen_agl1(5)),
        ("A5", [(1, 2, 0, 3, 4), (0, 2, 3, 4, 1)]),
    ]:
        lifts = sign_cocycles_h1(pg, 5)
        for mask, lg in lifts:
            cases.append((f"{name}_s{mask}", lg))
            cases.append((f"{name}_s{mask}_neg", lg + [neg_id_gen(5)]))
    # Coupled 4+1 (D4, S4, A4 with coupled sign on 5th coord)
    d4_p = gen_dihedral(4)
    s4_p = [(1, 2, 3, 0), (1, 0, 2, 3)]
    a4_p = [(1, 2, 0, 3), (1, 0, 3, 2)]
    for bname, bg in [("D4", d4_p), ("A4", a4_p), ("S4", s4_p)]:
        for mask, lg in sign_cocycles_h1(bg, 4):
            # direct embed + fix 5th, or flip 5th by parity/sign
            g_fix = embed_block(lg, 4, [], 1)
            cases.append((f"{bname}p1_s{mask}", g_fix))
            g_c2 = embed_block(lg, 4, [neg_id_gen(1)], 1)
            cases.append((f"{bname}xC2_s{mask}", g_c2))
            g_tw = embed_coupled_sign(lg, 4, lambda g: perm_parity(g[0]), 1)
            cases.append((f"{bname}_tw1_s{mask}", g_tw))
    # 3+2 (S3 x D2, S3 wr? etc.)
    s3_p = [(1, 2, 0), (1, 0, 2)]
    for mask, lg in sign_cocycles_h1(s3_p, 3):
        cases.append((f"S3pC2_s{mask}", embed_block(lg, 3, [( (1,0), (1,1), (0,0) )], 2)))
        cases.append((f"S3xD2_s{mask}", embed_block(lg, 3, [( (1,0), (1,1), (0,0) ), neg_id_gen(2)], 2)))

    # Also test C5 + invariant 1D lattice L_1 = <1,1,1,1,1> and F20 + L_1
    f20_lg = lift_perms(gen_agl1(5), 5)
    cases.append(("L1_F20", f20_lg + [shift_gen([1, 1, 1, 1, 1], 5)]))
    cases.append(("L1_F20_neg", f20_lg + [neg_id_gen(5), shift_gen([1, 1, 1, 1, 1], 5)]))
    # Non-split sign-extended C5 where C5^5 = -I: (x0..x4) -> (-x1, x2, x3, x4, x0)
    c5_neg_gen = ((1, 2, 3, 4, 0), (-1, 1, 1, 1, 1), (0, 0, 0, 0, 0))
    cases.append(("C10_nonsplit", [c5_neg_gen]))
    # D10_nonsplit: add reflection (x0..x4) -> (x4, x3, x2, x1, x0) or twisted!
    d5_ref = ((4, 3, 2, 1, 0), (1, 1, 1, 1, 1), (0, 0, 0, 0, 0))
    cases.append(("D10_nonsplit", [c5_neg_gen, d5_ref]))
    # F40_nonsplit: F20 generator mult + c5_neg_gen
    f20_mult = ((0, 2, 4, 1, 3), (1, 1, 1, 1, 1), (0, 0, 0, 0, 0))
    cases.append(("F40_nonsplit", [c5_neg_gen, f20_mult]))

    best = 0
    for tag, gens in cases:
        obj = run_case(5, tag, gens, tlim=6.0, best_tracker={"threshold": 365})
        if obj and obj > best:
            best = obj
    print(f">>> d=5 Track 1 Best: {best}")


def gen_octahedral_s4_on6():
    # Vertices 0..5 = +e0,-e0,+e1,-e1,+e2,-e2
    # Swap axes (0,1)<->(2,3), cycle axes (0,1)->(2,3)->(4,5), and sign flip (0<->1)
    g1 = (2, 3, 4, 5, 0, 1)  # 3-cycle of axes
    g2 = (3, 2, 0, 1, 4, 5)  # swap axis0<->axis1 with flip on one (even signed perm -> S_4, order 24!)
    g3 = (1, 0, 2, 3, 4, 5)  # single axis flip -> doubles to order 48 (S_4 x C_2)
    return [g1, g2], [g1, g2, g3]


def gen_s3_wr_c2_on6():
    g1 = (1, 2, 0, 3, 4, 5)
    g2 = (1, 0, 2, 3, 4, 5)
    g3 = (3, 4, 5, 0, 1, 2)
    return [g1, g2, g3]


def sweep_d6():
    print("\n================ TRACK 1: d=6 NON-ABELIAN ORBITS ================")
    cases = []
    s4_oct, s4c2_oct = gen_octahedral_s4_on6()
    s3wc2 = gen_s3_wr_c2_on6()
    for name, pg in [
        ("D6", gen_dihedral(6)),
        ("S4_oct", s4_oct),
        ("S4xC2_oct", s4c2_oct),
        ("S3wrC2", s3wc2),
        ("PSL2_5", gen_psl2(5)),
        ("PGL2_5", gen_pgl2(5)),
    ]:
        for mask, lg in sign_cocycles_h1(pg, 6):
            cases.append((f"{name}_s{mask}", lg))
            cases.append((f"{name}_s{mask}_neg", lg + [neg_id_gen(6)]))
            # Find invariant 1D independent sublattices for crystallographic L1 : K
            l1s = find_invariant_1d_indep(lg, 6)
            for li, lv in enumerate(l1s[:2]):
                cases.append((f"L1_{li}_{name}_s{mask}", lg + [shift_gen(lv, 6)]))

    # Non-split double covers: sign-twisted PGL(2,5) with antipodal/even flips, plus 5+1 & 3+3 coupled
    f20_5 = lift_perms(gen_agl1(5), 5)
    for mask, lg5 in sign_cocycles_h1(gen_agl1(5), 5):
        # 5+1 coupled by F20 -> {+1,-1} sign character (mult by 2 has order 4 -> parity!)
        cases.append((f"F20_5p1_tw_s{mask}", embed_coupled_sign(lg5, 5, lambda g: perm_parity(g[0]), 1)))
        cases.append((f"F20_5p1_C2_s{mask}", embed_block(lg5, 5, [neg_id_gen(1)], 1)))
        cases.append((f"F20_5p1_C2_neg_s{mask}", embed_block(lg5, 5, [neg_id_gen(1)], 1) + [neg_id_gen(6)]))

    # 3+3 twisted
    s3_p = [(1, 2, 0), (1, 0, 2)]
    for m1, lg3 in sign_cocycles_h1(s3_p, 3):
        cases.append((f"S3xS3_s{m1}", embed_block(lg3, 3, lg3, 3)))
        cases.append((f"S3xS3_neg_s{m1}", embed_block(lg3, 3, lg3, 3) + [neg_id_gen(6)]))

    best = 0
    for tag, gens in cases:
        obj = run_case(6, tag, gens, tlim=10.0, best_tracker={"threshold": 1050})
        if obj and obj > best:
            best = obj
    print(f">>> d=6 Track 1 Best: {best}")


def sweep_d7():
    print("\n================ TRACK 1: d=7 FANO / FROBENIUS ORBITS ================")
    cases = []
    # Fano simplex [7,3,4]_2 sign group generators (3 vectors of weight 4)
    # Fano lines: 1..7 in binary: lines are {v : (u . v) == 1}? No, parity check = 3x7 Hamming -> Simplex rows!
    simplex_gens = []
    for bit in range(3):
        # Points 1..7 -> 0..6, bit=1 means coordinate in simplex word? Let's make Simplex[7,3,4]: bit=0 (1 in {1,3,5,7} -> 0,2,4,6)
        vec = tuple(-1 if ((v + 1) >> bit) & 1 else 1 for v in range(7))
        simplex_gens.append((tuple(range(7)), vec, tuple([0] * 7)))

    for name, pg in [
        ("F21", gen_f21_on7()),
        ("AGL1_7", gen_agl1(7)),
        ("PSL2_7", gen_psl2_7_fano()),
    ]:
        for mask, lg in sign_cocycles_h1(pg, 7):
            cases.append((f"{name}_s{mask}", lg))
            cases.append((f"{name}_s{mask}_neg", lg + [neg_id_gen(7)]))
            # Crystallographic L1 = <1,...,1>
            l1s = find_invariant_1d_indep(lg, 7)
            for li, lv in enumerate(l1s[:2]):
                cases.append((f"L1_{li}_{name}_s{mask}", lg + [shift_gen(lv, 7)]))
                # Also non-split glide cocycles mod L1!
                q_cocs = quotient_shift_cocycles(lg, [lv], 7)
                for qi, qg in enumerate(q_cocs[:2]):
                    cases.append((f"GlideL1_{li}_c{qi}_{name}_s{mask}", qg))

    # Simplex [7,3,4]_2 x PSL(2,7), F42, F21
    f21_lg = lift_perms(gen_f21_on7(), 7)
    f42_lg = lift_perms(gen_agl1(7), 7)
    psl_lg = lift_perms(gen_psl2_7_fano(), 7)
    cases.append(("Simplex_F21", f21_lg + simplex_gens))
    cases.append(("Simplex_F42", f42_lg + simplex_gens))
    cases.append(("Simplex_PSL2_7", psl_lg + simplex_gens))
    cases.append(("Simplex_PSL2_7_neg", psl_lg + simplex_gens + [neg_id_gen(7)]))
    cases.append(("L1_Simplex_F21", f21_lg + simplex_gens + [shift_gen([1] * 7, 7)]))
    cases.append(("L1_Simplex_PSL2_7", psl_lg + simplex_gens + [shift_gen([1] * 7, 7)]))

    # L2 = span(1, i) invariant under F21 and AGL(1,7) (|L2|=49, |H|=49*21=1029 or 49*42=2058)
    l2_gens = [shift_gen([1] * 7, 7), shift_gen([0, 1, 2, 3, 4, 5, 6], 7)]
    cases.append(("L2_F21", f21_lg + l2_gens))
    cases.append(("L2_AGL1_7", f42_lg + l2_gens))
    cases.append(("L2_AGL1_7_neg", f42_lg + l2_gens + [neg_id_gen(7)]))
    # Glide mod L2 for F21 and AGL1_7!
    for li, qg in enumerate(quotient_shift_cocycles(f21_lg, [[1]*7, [0,1,2,3,4,5,6]], 7)[:2]):
        cases.append((f"GlideL2_c{li}_F21", qg))
    for li, qg in enumerate(quotient_shift_cocycles(f42_lg, [[1]*7, [0,1,2,3,4,5,6]], 7)[:2]):
        cases.append((f"GlideL2_c{li}_AGL1_7", qg))

    # L3 = Reed-Solomon [7,3,5]_7 invariant under AGL(1,7) (|L3|=343, |H|=343*21=7203 or 343*42=14406)
    l3_gens = l2_gens + [shift_gen([(i * i) % 7 for i in range(7)], 7)]
    cases.append(("L3_F21", f21_lg + l3_gens))
    cases.append(("L3_AGL1_7", f42_lg + l3_gens))
    cases.append(("L3_AGL1_7_neg", f42_lg + l3_gens + [neg_id_gen(7)]))

    best = 0
    for tag, gens in cases:
        obj = run_case(7, tag, gens, tlim=12.0, best_tracker={"threshold": 3500})
        if obj and obj > best:
            best = obj
    print(f">>> d=7 Track 1 Best: {best}")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "d5"):
        sweep_d5()
    if mode in ("all", "d6"):
        sweep_d6()
    if mode in ("all", "d7"):
        sweep_d7()
