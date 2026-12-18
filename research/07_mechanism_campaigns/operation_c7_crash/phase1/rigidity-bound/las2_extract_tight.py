import itertools, json, math
import numpy as np
import cvxpy as cp
OUTDIR = '/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound'

def solve_las2_sdp_and_whole_cube(q: int, n: int, regime: str = "unrestricted", check_whole_cube: bool = False) -> dict:
    """Solve exact Aut(C_q^n)-symmetrized AND V_4=D_4/{+-I} abelian irrep-reduced
    level-2 Lasserre SDP on C_q^2 via CLARABEL (100% from scratch).
    Because -I acts trivially on every unordered pair {-h, +h}, Stab_{B_2}({+k, -k}) / {+-I}
    is ALWAYS abelian (subgroups of V_4 = Z_2 x Z_2), so every momentum block M_2(k) splits
    into exact multiplicity-free real symmetric irrep blocks via commuting involutions.
    Cross-checked directly against the full vertex-space M_2 matrix to < 1e-12.
    """
    assert n == 2
    N = q ** n
    h_stop = (q - 1) // 2
    coords = np.array(list(itertools.product(range(q), repeat=n)), dtype=np.int32)
    powers = np.array([q, 1], dtype=np.int32)

    non_edge = np.array([
        max(min(int(c[0]), q - int(c[0])), min(int(c[1]), q - int(c[1]))) >= 2
        for c in coords
    ], dtype=bool)

    perms = list(itertools.permutations(range(n)))
    signs = list(itertools.product([1, -1], repeat=n))

    def canonical_is_orbit(verts_tuple):
        if len(verts_tuple) == 0:
            return ()
        V = coords[list(verts_tuple)]
        best = None
        for anchor in range(len(verts_tuple)):
            shifted = (V - V[anchor]) % q
            for p in perms:
                sh_p = shifted[:, p]
                for sg in signs:
                    transformed = (sh_p * sg) % q
                    idxs = tuple(sorted(int(x) for x in (transformed @ powers)))
                    if best is None or idxs < best:
                        best = idxs
        return best

    orbit_to_var = {}
    var_card = []

    def get_orbit_id(verts_list):
        uniq = sorted(set(verts_list))
        for i in range(len(uniq)):
            for j in range(i + 1, len(uniq)):
                diff_idx = int(((coords[uniq[i]] - coords[uniq[j]]) % q) @ powers)
                if not non_edge[diff_idx]:
                    return -1
        key = canonical_is_orbit(tuple(uniq))
        if key not in orbit_to_var:
            orbit_to_var[key] = len(orbit_to_var)
            var_card.append(len(uniq))
        return orbit_to_var[key]

    H_vecs = np.array([
        coords[idx] for idx in range(1, N)
        if idx < int(((-coords[idx]) % q) @ powers)
        and non_edge[int(((2 * coords[idx]) % q) @ powers)]
    ], dtype=np.int32)
    H = len(H_vecs)
    h_map = {tuple(H_vecs[i]): i for i in range(H)}

    def act_on_h(h_idx, g):
        p, s0, s1 = g
        v = H_vecs[h_idx]
        w = np.array([v[p[0]] * s0, v[p[1]] * s1], dtype=np.int32) % q
        tw = tuple(w)
        if tw in h_map:
            return h_map[tw]
        return h_map[tuple((-w) % q)]

    orb_single = get_orbit_id([0])
    orb_pairs = [
        get_orbit_id([int(((-H_vecs[ih]) % q) @ powers), int(H_vecs[ih] @ powers)])
        for ih in range(H)
    ]
    ss_orbs = [get_orbit_id([0, d]) for d in range(N)]
    sp_orbs = np.full((H, N), -1, dtype=np.int32)
    for ih in range(H):
        hv = H_vecs[ih]
        for d in range(N):
            dv = coords[d]
            v1 = int(((dv - hv) % q) @ powers)
            v2 = int(((dv + hv) % q) @ powers)
            sp_orbs[ih, d] = get_orbit_id([0, v1, v2])

    pp_orbs = np.full((H, H, N), -1, dtype=np.int32)
    for ih1 in range(H):
        h1 = H_vecs[ih1]
        a1 = int(((-h1) % q) @ powers)
        b1 = int(h1 @ powers)
        for ih2 in range(ih1, H):
            h2 = H_vecs[ih2]
            for d in range(N):
                dv = coords[d]
                c1 = int(((dv - h2) % q) @ powers)
                d1 = int(((dv + h2) % q) @ powers)
                oid = get_orbit_id([a1, b1, c1, d1])
                pp_orbs[ih1, ih2, d] = oid
                if ih1 != ih2:
                    neg_d = int(((-dv) % q) @ powers)
                    pp_orbs[ih2, ih1, neg_d] = oid

    n_vars = len(orbit_to_var)
    var_card = np.array(var_card, dtype=np.int32)

    B2 = [(p, s0, s1) for p in [(0, 1), (1, 0)] for s0 in [1, -1] for s1 in [1, -1]]

    def perm_mat(g, dim, off):
        P = np.zeros((dim, dim), dtype=np.float64)
        for i in range(off + 1):
            P[i, i] = 1.0
        for ih in range(H):
            P[off + 1 + act_on_h(ih, g), off + 1 + ih] = 1.0
        return P

    k_orbits = list(itertools.combinations_with_replacement(range(h_stop + 1), n))
    irrep_blocks = []
    max_cross_leak = 0.0
    total_block_dim = 0

    for k_tup in k_orbits:
        k_vec = np.array(k_tup, dtype=np.int32)
        cos_kd = np.cos((2.0 * math.pi / q) * (coords @ k_vec))
        is_zero = all(x == 0 for x in k_tup)
        dim = H + 2 if is_zero else H + 1
        off = 1 if is_zero else 0

        Coeff = np.zeros((dim, dim, n_vars), dtype=np.float64)
        C0 = np.zeros((dim, dim), dtype=np.float64)
        if is_zero:
            C0[0, 0] = 1.0
            Coeff[0, 1, orb_single] += math.sqrt(N)
            Coeff[1, 0, orb_single] += math.sqrt(N)
            for ih in range(H):
                Coeff[0, 2 + ih, orb_pairs[ih]] += math.sqrt(N)
                Coeff[2 + ih, 0, orb_pairs[ih]] += math.sqrt(N)
        for d in range(N):
            if ss_orbs[d] >= 0:
                Coeff[off, off, ss_orbs[d]] += cos_kd[d]
        for ih in range(H):
            for d in range(N):
                oid = int(sp_orbs[ih, d])
                if oid >= 0:
                    w = cos_kd[d]
                    Coeff[off, off + 1 + ih, oid] += w
                    Coeff[off + 1 + ih, off, oid] += w
        for ih1 in range(H):
            for ih2 in range(H):
                for d in range(N):
                    oid = int(pp_orbs[ih1, ih2, d])
                    if oid >= 0:
                        Coeff[off + 1 + ih1, off + 1 + ih2, oid] += cos_kd[d]
        Coeff = 0.5 * (Coeff + np.transpose(Coeff, (1, 0, 2)))

        stab = []
        for g in B2:
            p, s0, s1 = g
            gk = np.array([k_vec[p[0]] * s0, k_vec[p[1]] * s1], dtype=np.int32) % q
            if np.array_equal(gk, k_vec) or np.array_equal(gk, (-k_vec) % q):
                stab.append(g)

        gens = []
        for g in [((0, 1), -1, 1), ((1, 0), 1, 1), ((1, 0), -1, 1)]:
            if g in stab:
                gens.append(perm_mat(g, dim, off))

        bases = [np.eye(dim)]
        for P in gens:
            new_bases = []
            for B in bases:
                PB = B.T @ P @ B
                if np.max(np.abs(PB @ PB - np.eye(PB.shape[0]))) > 1e-10:
                    new_bases.append(B)
                    continue
                vals, vecs = np.linalg.eigh(PB)
                for sg in (+1.0, -1.0):
                    idx = np.where(np.abs(vals - sg) < 1e-6)[0]
                    if len(idx) > 0:
                        new_bases.append(B @ vecs[:, idx])
            bases = new_bases

        # Verify exact orthogonal decomposition (zero cross-block leakage across all variables!)
        for bi in range(len(bases)):
            for bj in range(bi + 1, len(bases)):
                leak = float(np.max(np.abs(np.einsum("ia,ijv,jb->abv", bases[bi], Coeff, bases[bj]))))
                max_cross_leak = max(max_cross_leak, leak)
        for B in bases:
            total_block_dim += B.shape[1]
            C0_b = 0.5 * (B.T @ C0 @ B + (B.T @ C0 @ B).T)
            Cf_b = np.einsum("ia,ijv,jb->abv", B, Coeff, B)
            Cf_b = 0.5 * (Cf_b + np.transpose(Cf_b, (1, 0, 2)))
            irrep_blocks.append((C0_b, Cf_b))

    expected_dim = (H + 2) + (len(k_orbits) - 1) * (H + 1)
    assert total_block_dim == expected_dim and max_cross_leak < 1e-12

    y_var = cp.Variable(n_vars)
    psd_constrs = []
    for C0_b, Cf_b in irrep_blocks:
        d = C0_b.shape[0]
        M_expr = C0_b + cp.reshape(Cf_b.reshape(d * d, n_vars) @ y_var, (d, d), order="C")
        psd_constrs.append(M_expr >> 0)

    extra_constrs = []
    if regime == "all_ge0":
        extra_constrs.append(y_var >= 0)
    elif regime == "y2_y3_ge0":
        extra_constrs.append(y_var[var_card <= 3] >= 0)
    elif regime != "unrestricted":
        raise ValueError(f"Unknown regime {regime}")

    obj = cp.Maximize(N * y_var[orb_single])
    prob = cp.Problem(obj, psd_constrs + extra_constrs)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status ({q}, {regime}): {prob.status}"

    val = float(prob.value)
    y_opt = np.array(y_var.value, dtype=np.float64)
    np.save(OUTDIR + '/las2_yopt.npy', y_opt)
    json.dump([[int(x) for x in k] for k in orbit_to_var.keys()], open(OUTDIR + '/las2_orbkeys.json','w'))
    min_M_irrep = min(
        float(np.linalg.eigvalsh(C0_b + np.tensordot(Cf_b, y_opt, axes=([2], [0])))[0])
        for C0_b, Cf_b in irrep_blocks
    )
    Zs = [c.dual_value for c in psd_constrs]
    min_Z_eig = min(float(np.linalg.eigvalsh(0.5 * (Z + Z.T))[0]) for Z in Zs)
    dual_obj = sum(float(np.sum(irrep_blocks[i][0] * Zs[i])) for i in range(len(Zs)))
    dual_stat_err = None
    if regime == "unrestricted":
        grad = np.zeros(n_vars, dtype=np.float64)
        for i, Z in enumerate(Zs):
            grad += np.tensordot(Z, irrep_blocks[i][1], axes=([0, 1], [0, 1]))
        grad[orb_single] += N
        dual_stat_err = float(np.max(np.abs(grad)))

    res = {
        "q": q,
        "n": n,
        "regime": regime,
        "n_orbit_vars": n_vars,
        "n_irrep_blocks": len(irrep_blocks),
        "max_irrep_cross_leak": max_cross_leak,
        "status": prob.status,
        "primal_val": val,
        "dual_val": dual_obj,
        "primal_dual_gap": abs(val - dual_obj),
        "per_letter": val ** (1.0 / n),
        "min_M_irrep_eig": min_M_irrep,
        "min_Z_dual_eig": min_Z_eig,
        "dual_stat_err": dual_stat_err,
        "min_y_by_card": {str(c): float(np.min(y_opt[var_card == c])) for c in [1, 2, 3, 4]},
    }

    if check_whole_cube:
        deg12 = [(u,) for u in range(N)]
        for u in range(N):
            for v in range(u + 1, N):
                diff_idx = int(((coords[v] - coords[u]) % q) @ powers)
                if non_edge[diff_idx]:
                    deg12.append((u, v))
        L = len(deg12)
        orb_cache = {}
        M2_full = np.zeros((L, L), dtype=np.float64)
        for i in range(L):
            a = deg12[i]
            for j in range(i, L):
                b = deg12[j]
                S = tuple(sorted(set(a) | set(b)))
                if S in orb_cache:
                    oid = orb_cache[S]
                else:
                    oid = get_orbit_id(list(S))
                    orb_cache[S] = oid
                if oid >= 0:
                    val_ij = y_opt[oid]
                    M2_full[i, j] = val_ij
                    M2_full[j, i] = val_ij

        v0 = np.array([y_opt[orb_cache[m]] for m in deg12], dtype=np.float64)
        M2_vertex = np.empty((L + 1, L + 1), dtype=np.float64)
        M2_vertex[0, 0] = 1.0
        M2_vertex[0, 1:] = v0
        M2_vertex[1:, 0] = v0
        M2_vertex[1:, 1:] = M2_full
        min_eig_vertex = float(np.linalg.eigvalsh(M2_vertex)[0])

        rng = np.random.default_rng(20261213)
        min_op_gap = float("inf")
        min_trace_ratio = float("inf")
        n_frames = 30
        for trial in range(n_frames):
            R = [2, 3, 4][trial % 3]
            Ms = np.empty((N, R, R), dtype=np.complex128)
            for v in range(N):
                A = rng.standard_normal((R, R)) + 1j * rng.standard_normal((R, R))
                H_mat = 0.5 * (A + A.conj().T)
                if trial % 5 == 0:
                    H_mat -= (np.trace(H_mat).real / R) * np.eye(R)
                elif trial % 5 == 1:
                    vec = rng.standard_normal(R) + 1j * rng.standard_normal(R)
                    H_mat = (1.0 if (v % 2 == 0) else -1.5) * np.outer(vec, vec.conj())
                Ms[v] = H_mat

            Q = np.empty((L, R, R), dtype=np.complex128)
            for i, m in enumerate(deg12):
                if len(m) == 1:
                    u = m[0]
                    Q[i] = Ms[u] @ Ms[u]
                else:
                    u, v = m
                    Q[i] = Ms[u] @ Ms[v] + Ms[v] @ Ms[u]

            E1 = y_opt[orb_single] * np.sum(Ms, axis=0)
            E2 = np.tensordot(v0, Q, axes=([0], [0]))
            MQ = np.tensordot(M2_full, Q, axes=([0], [0]))
            E4 = np.einsum("iab,ibc->ac", MQ, Q)
            E4 = 0.5 * (E4 + E4.conj().T)

            op_diff = E4 - (E2 @ E2)
            op_diff = 0.5 * (op_diff + op_diff.conj().T)
            op_gap = float(np.linalg.eigvalsh(op_diff)[0])
            min_op_gap = min(min_op_gap, op_gap)

            tr_E1 = float(np.trace(E1).real)
            tr_E4 = float(np.trace(E4).real)
            rhs = (tr_E1 ** 4) / (R ** 3)
            if rhs > 1e-12:
                min_trace_ratio = min(min_trace_ratio, tr_E4 / rhs)

        res["vertex_M2_min_eig"] = min_eig_vertex
        res["whole_cube_frames_tested"] = n_frames
        res["whole_cube_min_op_gap"] = min_op_gap
        res["whole_cube_min_trace_ratio"] = min_trace_ratio


    # ---- flat extension defect analysis (inserted by rigidity-bound seat) ----
    states = [()] + [(v,) for v in range(N)] + [(i,j) for i in range(N) for j in range(i+1,N) if non_edge[int(((coords[j]-coords[i]) % q) @ powers)]]
    Ls = len(states)
    assert Ls == 1030, Ls
    var_card = list(var_card)
    oid_states = [get_orbit_id(list(s)) if s else -1 for s in states]
    assert min(oid_states[1:]) >= 0
    union_cache = {}
    M2 = np.zeros((Ls, Ls))
    for i in range(Ls):
        for j in range(i, Ls):
            S = tuple(sorted(set(states[i]) | set(states[j])))
            if S in union_cache:
                oid = union_cache[S]
            else:
                oid = get_orbit_id(list(S))
                union_cache[S] = oid
            if S == ():
                v = 1.0
            else:
                v = float(y_opt[oid]) if oid >= 0 else 0.0
            M2[i,j] = v; M2[j,i] = v
    M1 = M2[:50,:50].copy()
    np.save(OUTDIR + '/las2_M2.npy', M2)
    e2 = np.linalg.eigvalsh(M2)
    e1 = np.linalg.eigvalsh(M1)
    res['M2_eig_top'] = [float(x) for x in e2[::-1][:40]]
    res['M2_eig_bottom'] = [float(x) for x in e2[:40]]
    res['M1_eig'] = [float(x) for x in e1[::-1]]
    res['M2_rank'] = {str(t): int((e2 > t).sum()) for t in [1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3]}
    res['M1_rank'] = {str(t): int((e1 > t).sum()) for t in [1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3]}
    res['union_cache_size'] = len(union_cache)

    return res





if __name__ == '__main__':
    out = {}
    for regime in ['unrestricted']:
        r = solve_las2_sdp_and_whole_cube(7, 2, regime=regime, check_whole_cube=False)
        out[regime] = {k:v for k,v in r.items() if k not in ('_y_opt',)}
        print(regime, 'val', r['primal_val'], 'M2_rank', r['M2_rank'], 'M1_rank', r['M1_rank'], flush=True)
    json.dump(out, open(OUTDIR + '/flat_defect_las2.json','w'), indent=1)
    print('saved')
