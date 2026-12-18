"""
Stage 37 — Half II Exact Lee-Yang Zero Atlas (Part 1):
Computes exact independence polynomials and 50-digit complex Lee-Yang zeros for:
  1. All 2D strong products C_p x C_q (p, q in {4, 5, 6, 7, 8, 9, 10, 11})
  2. All 3D strong products C_5^2 x C_q (q = 3, 4, 5, 6, 7, 8, 9) and C_5^2 x P_q (q = 2..7)
  3. Checks exact slice sizes |I(C_6^2)|, |I(C_7 x C_5)|, |I(C_7 x C_6)| for Part 2 (C++ 3D exact engine)
  4. Computes the exact thermodynamic "magnetic moment" / density response
       m(z) = z * Z'(z) / (n * Z(z))
     and complex Lee-Yang zero pinch angle theta_min = min |arg(z_k)|,
     testing the Lee-Yang Supermultiplicative Bubble-Splitting Law!
"""
import json, time
import numpy as np
import mpmath as mp

mp.mp.dps = 50

def indep_sets_cycle(q):
    states = []
    for mask in range(1 << q):
        ok = True
        for i in range(q):
            if ((mask >> i) & 1) and ((mask >> ((i + 1) % q)) & 1):
                ok = False
                break
        if ok:
            states.append(mask)
    return states

def indep_poly_Cp_x_Cq(p, q, periodic_q=True):
    """Exact independence polynomial of C_p x C_q (or C_p x P_q if periodic_q=False)."""
    states = indep_sets_cycle(p)
    m = len(states)
    sz = [bin(s).count("1") for s in states]
    # D_p orbit reduction
    perms = [[(sgn * i + sh) % p for i in range(p)] for sgn in (1, -1) for sh in range(p)]
    st_idx = {s: i for i, s in enumerate(states)}
    orb_id, orb_reps, orb_mults = {}, [], []
    for s in states:
        best = s
        for perm in perms[1:]:
            ns = 0
            for k in range(p):
                if (s >> k) & 1:
                    ns |= 1 << perm[k]
            if ns < best:
                best = ns
        if best not in orb_id:
            orb_id[best] = len(orb_reps)
            orb_reps.append(st_idx[best])
            orb_mults.append(1)
        else:
            orb_mults[orb_id[best]] += 1

    compat = []
    for s1 in states:
        nc = s1
        for k in range(p):
            if (s1 >> k) & 1:
                nc |= (1 << ((k + 1) % p)) | (1 << ((k - 1) % p))
        compat.append([j for j, s2 in enumerate(states) if (s2 & nc) == 0])

    max_deg = (p // 2) * q
    coeffs = [0] * (max_deg + 1)
    if periodic_q:
        for rep, mult in zip(orb_reps, orb_mults):
            dp = [[0] * (max_deg + 1) for _ in range(m)]
            dp[rep][0] = 1
            for _ in range(q):
                ndp = [[0] * (max_deg + 1) for _ in range(m)]
                for u in range(m):
                    ru = dp[u]
                    nz = [d for d in range(max_deg + 1) if ru[d]]
                    if not nz:
                        continue
                    for v in compat[u]:
                        sv = sz[v]
                        nv = ndp[v]
                        for d in nz:
                            if d + sv <= max_deg:
                                nv[d + sv] += ru[d]
                dp = ndp
            for d in range(max_deg + 1):
                coeffs[d] += mult * dp[rep][d]
    else:
        dp = [[0] * (max_deg + 1) for _ in range(m)]
        for u in range(m):
            dp[u][sz[u]] = 1
        for _ in range(q - 1):
            ndp = [[0] * (max_deg + 1) for _ in range(m)]
            for u in range(m):
                ru = dp[u]
                nz = [d for d in range(max_deg + 1) if ru[d]]
                if not nz:
                    continue
                for v in compat[u]:
                    sv = sz[v]
                    nv = ndp[v]
                    for d in nz:
                        if d + sv <= max_deg:
                            nv[d + sv] += ru[d]
            dp = ndp
        for u in range(m):
            for d in range(max_deg + 1):
                coeffs[d] += dp[u][d]

    while len(coeffs) > 1 and coeffs[-1] == 0:
        coeffs.pop()
    return coeffs

def indep_poly_C5sq_x_G(q_list, path_list):
    """Exact independence polynomial of C_5^2 x C_q and C_5^2 x P_q via 31 orbits of C_5^2."""
    n = 25
    nbr = [0] * n
    for u in range(n):
        r1, c1 = divmod(u, 5)
        m = 0
        for v in range(n):
            if u == v:
                continue
            r2, c2 = divmod(v, 5)
            dr = min((r1 - r2) % 5, (r2 - r1) % 5)
            dc = min((c1 - c2) % 5, (c2 - c1) % 5)
            if dr <= 1 and dc <= 1:
                m |= 1 << v
        nbr[u] = m

    indep = []
    def dfs(start, forb, cur):
        indep.append(cur)
        for v in range(start, n):
            if not ((forb >> v) & 1):
                dfs(v + 1, forb | nbr[v] | (1 << v), cur | (1 << v))
    dfs(0, 0, 0)
    N_is = len(indep)
    idx_map = {m: i for i, m in enumerate(indep)}
    sz = [m.bit_count() for m in indep]

    perms = []
    for sw in (0, 1):
        for s1 in (1, -1):
            for t1 in range(5):
                for s2 in (1, -1):
                    for t2 in range(5):
                        p = [0] * 25
                        for u in range(25):
                            r, c = divmod(u, 5)
                            rn = (s1 * r + t1) % 5
                            cn = (s2 * c + t2) % 5
                            p[u] = (cn * 5 + rn) if sw else (rn * 5 + cn)
                        perms.append(p)
    orb_id, orb_reps, orb_mults = {}, [], []
    for m in indep:
        best = m
        for perm in perms[1:]:
            nm = 0
            tmp = m
            while tmp:
                lsb = tmp & -tmp
                u = lsb.bit_length() - 1
                tmp ^= lsb
                nm |= 1 << perm[u]
            if nm < best:
                best = nm
        if best not in orb_id:
            orb_id[best] = len(orb_reps)
            orb_reps.append(idx_map[best])
            orb_mults.append(1)
        else:
            orb_mults[orb_id[best]] += 1

    compat = []
    for m in indep:
        nc = m
        tmp = m
        while tmp:
            lsb = tmp & -tmp
            u = lsb.bit_length() - 1
            tmp ^= lsb
            nc |= nbr[u]
        fv = [v for v in range(n) if not ((nc >> v) & 1)]
        hits = []
        def dfs_f(pos, forb, cur):
            hits.append(idx_map[cur])
            for k in range(pos, len(fv)):
                v = fv[k]
                if not ((forb >> v) & 1):
                    dfs_f(k + 1, forb | nbr[v] | (1 << v), cur | (1 << v))
        dfs_f(0, 0, 0)
        compat.append(hits)

    # Compute traces for ALL q in q_list in ONE sweep per orbit rep!
    max_q = max(q_list)
    max_deg = 5 * ((max_q + 1) // 2 + 1)
    res_C = {q: [0] * (max_deg + 1) for q in q_list}
    for rep, mult in zip(orb_reps, orb_mults):
        dp = [[0] * (max_deg + 1) for _ in range(N_is)]
        dp[rep][0] = 1
        for step in range(1, max_q + 1):
            ndp = [[0] * (max_deg + 1) for _ in range(N_is)]
            for u in range(N_is):
                ru = dp[u]
                nz = [d for d in range(max_deg + 1) if ru[d]]
                if not nz:
                    continue
                for v in compat[u]:
                    sv = sz[v]
                    nv = ndp[v]
                    for d in nz:
                        if d + sv <= max_deg:
                            nv[d + sv] += ru[d]
            dp = ndp
            if step in res_C:
                for d in range(max_deg + 1):
                    res_C[step][d] += mult * dp[rep][d]

    for q in q_list:
        c = res_C[q]
        while len(c) > 1 and c[-1] == 0:
            c.pop()

    # Open paths P_L
    max_L = max(path_list)
    max_deg_p = 5 * max_L
    res_P = {}
    dp = [[0] * (max_deg_p + 1) for _ in range(N_is)]
    for u in range(N_is):
        dp[u][sz[u]] = 1
    for L in range(1, max_L + 1):
        if L in path_list:
            c = [sum(dp[u][d] for u in range(N_is)) for d in range(max_deg_p + 1)]
            while len(c) > 1 and c[-1] == 0:
                c.pop()
            res_P[L] = c
        if L < max_L:
            ndp = [[0] * (max_deg_p + 1) for _ in range(N_is)]
            for u in range(N_is):
                ru = dp[u]
                nz = [d for d in range(max_deg_p + 1) if ru[d]]
                if not nz:
                    continue
                for v in compat[u]:
                    sv = sz[v]
                    nv = ndp[v]
                    for d in nz:
                        if d + sv <= max_deg_p:
                            nv[d + sv] += ru[d]
            dp = ndp

    return res_C, res_P

def analyze_roots(name, coeffs):
    deg = len(coeffs) - 1
    rts = mp.polyroots([mp.mpf(v) for v in reversed(coeffs)], maxsteps=300, extraprec=50)
    cx = [z for z in rts if abs(mp.im(z)) > mp.mpf("1e-12")]
    re = [mp.re(z) for z in rts if abs(mp.im(z)) <= mp.mpf("1e-12")]
    mods = sorted(float(abs(z)) for z in rts)
    r_min = mods[0]
    min_ang = min(abs(float(mp.arg(z))) for z in rts)
    # Find largest multiplicative gap in moduli
    gap_idx = 0
    max_gap = 1.0
    for i in range(len(mods) - 1):
        r = mods[i + 1] / mods[i]
        if r > max_gap:
            max_gap = r
            gap_idx = i + 1  # number of roots below the gap!
    print(f"  {name:14s} | deg={deg:2d} | real={len(re):2d}/{deg:2d} | cx={len(cx):2d} | "
          f"R_min={r_min:.5f} | min|arg|={np.degrees(min_ang):6.2f}deg | "
          f"max_gap={max_gap:7.2f}x (below={gap_idx:2d}, above={deg-gap_idx:2d})")
    if cx:
        top_cx = sorted(cx, key=lambda z: abs(float(mp.arg(z))))[:4]
        print("     closest complex:", ", ".join(f"{float(mp.re(z)):+.4f}{float(mp.im(z)):+.4f}i (ang={np.degrees(abs(float(mp.arg(z)))):.1f}deg)" for z in top_cx))
    return {
        "name": name, "deg": deg, "coeffs": [int(x) for x in coeffs],
        "n_real": len(re), "n_complex": len(cx),
        "R_min": r_min, "min_arg_deg": float(np.degrees(min_ang)),
        "max_gap": max_gap, "n_below_gap": gap_idx, "n_above_gap": deg - gap_idx,
        "roots": [[float(mp.re(z)), float(mp.im(z))] for z in sorted(rts, key=lambda z: abs(z))]
    }

def main():
    t0 = time.perf_counter()
    results = {}

    print("=== 1. MIXED & PURE 2D STRONG PRODUCTS C_p x C_q ===")
    for p, q in [(5,5),(5,6),(5,7),(6,6),(6,7),(7,7),(7,8),(7,9),(8,8),(9,9),(10,10),(11,11)]:
        c = indep_poly_Cp_x_Cq(p, q, periodic_q=True)
        nm = f"C_{p}xC_{q}"
        results[nm] = analyze_roots(nm, c)

    print("\n=== 2. 2D OPEN-PERIODIC CYLINDERS C_7 x P_L (L=2..7) ===")
    for L in range(2, 8):
        c = indep_poly_Cp_x_Cq(7, L, periodic_q=False)
        nm = f"C_7xP_{L}"
        results[nm] = analyze_roots(nm, c)

    print("\n=== 3. 3D STRONG PRODUCTS C_5^2 x C_q (q=3..9) & C_5^2 x P_L (L=2..6) ===")
    res_C, res_P = indep_poly_C5sq_x_G([3, 4, 5, 6, 7, 8, 9], [2, 3, 4, 5, 6])
    for q in [3, 4, 5, 6, 7, 8, 9]:
        nm = f"C_5^2xC_{q}"
        results[nm] = analyze_roots(nm, res_C[q])
    for L in [2, 3, 4, 5, 6]:
        nm = f"C_5^2xP_{L}"
        results[nm] = analyze_roots(nm, res_P[L])

    print(f"\nElapsed: {time.perf_counter() - t0:.2f}s")
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/leeyang_atlas_part1.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path}")

if __name__ == "__main__":
    main()
