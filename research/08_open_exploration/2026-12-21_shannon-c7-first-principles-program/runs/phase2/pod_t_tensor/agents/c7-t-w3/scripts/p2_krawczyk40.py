#!/usr/bin/env python3
"""Repair attempt: Krawczyk on the FULL 40 distinct symmetric equations of the
mode-swap-symmetric ansatz. Requires a symmetric solution point with 40x40
invertible Jacobian submatrix; then all 40 distinct equations (and by exact
symmetry the remaining 24 duplicate rows) are certified on an interval box.
If no rank-40 point / Krawczyk inclusion is found, reports invalid/numeric-only."""
import sys, os, json, math, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p2_lib as L
from p2_o34_probe import build_O34, find_sym_numeric
from p1_block_ansatz import solve_linear_exact
import p2_krawczyk as K

HERE = Path(__file__).resolve().parent.parent
SWAPS = {"357": (0, 1), "367": (0, 2), "567": (1, 2)}

def distinct_rows(swap):
    """Representatives of 4x4x4 output entries under swapping the two swapped modes:
    coordinate at swap[0] <= coordinate at swap[1]."""
    rows = []
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                o = [o0, o1, o2]
                if o[swap[0]] <= o[swap[1]]:
                    rows.append(o0*16 + o1*4 + o2)
    assert len(rows) == 40, len(rows)
    return rows

def sym_jac_numeric(x, swap, Tn):
    maps = [np.asarray(M, dtype=float) for M in K.unpack_maps(np.asarray(x, float), swap)]
    Jfull = L.jacobian_d4(np.concatenate([maps[0].ravel(), maps[1].ravel(), maps[2].ravel()]), Tn)
    if swap == (0, 1):
        return np.concatenate([Jfull[:, 0:28] + Jfull[:, 28:56], Jfull[:, 56:84]], axis=1)
    if swap == (0, 2):
        return np.concatenate([Jfull[:, 0:28] + Jfull[:, 56:84], Jfull[:, 28:56]], axis=1)
    return np.concatenate([Jfull[:, 28:56] + Jfull[:, 56:84], Jfull[:, 0:28]], axis=1)

def main():
    out = {"meta": {"agent": "c7-t-w3", "phase": 2,
                    "repair_of": "p2_krawczyk.json (36-row subsystem was INCOMPLETE; retracted as a full D4 certificate)",
                    "method": "Krawczyk on all 40 distinct equations of the symmetric ansatz; omitted 24 rows are exact duplicates by the mode-swap symmetry(Phi[swap(o)]=Phi[o]) and T's swap invariance. Requires a rank-40 symmetric solution point and Krawczyk inclusion on the 40-row box."},
           "families": {}}
    for fam in ["357", "367", "567"]:
        T = build_O34(fam); swap = SWAPS[fam]
        Tn = np.asarray(L.T_to_numpy(T))
        rows = distinct_rows(swap)
        rec = {"swap": list(swap), "n_distinct_equations": 40}
        # search seeds for symmetric solution with rank 40 of 40x56 Jacobian
        found = None
        for sd in range(1, 32):
            val, xs = find_sym_numeric(T, swap=swap, restarts=1, seed=sd, max_nfev=120)
            if val > 1e-10 or xs is None:
                continue
            Jsym = sym_jac_numeric(xs, swap, Tn)
            J40 = Jsym[rows, :]
            sv = np.linalg.svd(J40, compute_uv=False)
            rk = int((sv > 1e-7).sum())
            rec["last_seed"] = sd; rec["last_sym_residual"] = val; rec["last_rank40"] = rk
            if rk == 40:
                found = (sd, xs); break
        if found is None:
            rec["status"] = "NO_RANK40_SYMMETRIC_POINT; numeric-only, no Q>=4 proof from this route"
            out["families"][fam] = rec
            print(fam, rec["status"], rec.get("last_rank40"), flush=True)
            continue
        sd, xstar = found
        rec["rank40_seed"] = sd
        J40full = sym_jac_numeric(xstar, swap, Tn)[rows, :]
        # complete pivoting for 40x40 invertible submatrix
        A = J40full.copy(); colperm = list(range(56)); okpiv = True
        for k in range(40):
            sub = np.abs(A[k:, k:])
            i, j = np.unravel_index(np.argmax(sub), sub.shape); i += k; j += k
            A[[k, i]] = A[[i, k]]
            A[:, [k, j]] = A[:, [j, k]]; colperm[k], colperm[j] = colperm[j], colperm[k]
            if abs(A[k, k]) < 1e-10:
                okpiv = False; break
            A[k, :] /= A[k, k]
            for r in range(k+1, 40):
                A[r, :] -= A[r, k] * A[k, :]
        if not okpiv:
            rec["status"] = "pivoting failed"; out["families"][fam] = rec; continue
        free = sorted(colperm[:40]); fixed = sorted(colperm[40:])
        rec["free_vars"] = free; rec["fixed_vars"] = fixed
        D = 10 ** 6
        x0 = [Fraction(int(round(float(v) * D)), D) for v in xstar]
        Phi0 = K.phi_exact(x0, swap, T)
        triples = [(r//16, (r//4) % 4, r % 4) for r in rows]
        F0 = [Phi0[a][b][c] - (Fraction(1) if a == b == c else Fraction(0)) for (a,b,c) in triples]
        Jex64 = K.jac_sym_exact_with_intervals(x0, swap, T)
        Jsel = [[Jex64[r][c] for c in free] for r in rows]
        sol = solve_linear_exact(Jsel, F0)
        if sol is None:
            rec["status"] = "exact 40x40 J singular at rational center (try higher D)"; out["families"][fam] = rec; continue
        zmax = max(abs(float(v)) for v in sol)
        Jnum = np.array([[float(Jsel[i][j]) for j in range(40)] for i in range(40)])
        B = np.linalg.inv(Jnum)
        r0 = max(zmax * 4.0, 1e-8)
        # Build interval box
        r0_iv = K.frac_to_iv(Fraction(r0))
        Xiv = []
        for kk in range(56):
            c = x0[kk]
            if kk in set(free):
                cf = K.frac_to_iv(c)
                Xiv.append((math.nextafter(cf[0] - r0, -math.inf), math.nextafter(cf[1] + r0, math.inf)))
            else:
                Xiv.append(K.frac_to_iv(c))
        ivx = Xiv; mapsiv = [None, None, None]
        Miv = [[ivx[r*7+c] for c in range(7)] for r in range(4)]
        Civ = [[ivx[28+r*7+c] for c in range(7)] for r in range(4)]
        mapsiv[swap[0]] = Miv; mapsiv[swap[1]] = Miv
        rem = [k for k in range(3) if k not in swap][0]; mapsiv[rem] = Civ
        def idev(m):
            outd = {}
            for row in range(4):
                for u in range(7):
                    vec = {}
                    for o0 in range(4):
                        for o1 in range(4):
                            for o2 in range(4):
                                if m == 0 and o0 != row: vec[(o0,o1,o2)] = (0.0,0.0); continue
                                if m == 1 and o1 != row: vec[(o0,o1,o2)] = (0.0,0.0); continue
                                if m == 2 and o2 != row: vec[(o0,o1,o2)] = (0.0,0.0); continue
                                sacc = (0.0, 0.0)
                                for a in range(7):
                                    for b in range(7):
                                        if m == 0:
                                            prod = K.iv_mul(K.iv_mul(mapsiv[1][o1][a], mapsiv[2][o2][b]), (float(T[u][a][b]), float(T[u][a][b])))
                                        elif m == 1:
                                            prod = K.iv_mul(K.iv_mul(mapsiv[0][o0][a], mapsiv[2][o2][b]), (float(T[a][u][b]), float(T[a][u][b])))
                                        else:
                                            prod = K.iv_mul(K.iv_mul(mapsiv[0][o0][a], mapsiv[1][o1][b]), (float(T[a][b][u]), float(T[a][b][u])))
                                        sacc = K.iv_add(sacc, prod)
                                vec[(o0,o1,o2)] = sacc
                    outd[(row,u)] = vec
            return outd
        Dm = [idev(m) for m in range(3)]
        def ivcol_M(i,u):
            if swap == (0,1):
                return {key: K.iv_add(Dm[0][(i,u)][key], Dm[1][(i,u)][key]) for key in Dm[0][(i,u)]}
            if swap == (0,2):
                return {key: K.iv_add(Dm[0][(i,u)][key], Dm[2][(i,u)][key]) for key in Dm[0][(i,u)]}
            return {key: K.iv_add(Dm[1][(i,u)][key], Dm[2][(i,u)][key]) for key in Dm[0][(i,u)]}
        ivcols = []
        for c in free:
            if c < 28:
                i,u = divmod(c, 7); ivcols.append(ivcol_M(i,u))
            else:
                i,u = divmod(c-28, 7); ivcols.append(Dm[rem][(i,u)])
        Jiv = [[ivcols[j][(r//16, (r//4)%4, r%4)] for j in range(40)] for r in rows]
        Biv = [[(float(B[i][j]), float(B[i][j])) for j in range(40)] for i in range(40)]
        F0iv = [K.frac_to_iv(v) for v in F0]
        ziv = [K.iv_dot(Biv[i], F0iv) for i in range(40)]
        BJ = K.iv_matmul(Biv, Jiv)
        Iiv = [[(1.0,1.0) if i==j else (0.0,0.0) for j in range(40)] for i in range(40)]
        Mmat = [[K.iv_sub(Iiv[i][j], BJ[i][j]) for j in range(40)] for i in range(40)]
        m_ivs = [K.frac_to_iv(x0[free[i]]) for i in range(40)]
        Xsel = [Xiv[free[i]] for i in range(40)]
        dx = [K.iv_sub(Xsel[i], m_ivs[i]) for i in range(40)]
        Mdx = K.iv_matvec(Mmat, dx)
        Kx = [K.iv_add(K.iv_sub(m_ivs[i], ziv[i]), Mdx[i]) for i in range(40)]
        included = all(Kx[i][0] > Xsel[i][0] and Kx[i][1] < Xsel[i][1] for i in range(40))
        margins = [min(Kx[i][0] - Xsel[i][0], Xsel[i][1] - Kx[i][1]) for i in range(40)]
        rec.update({"radius": r0, "zmax": zmax, "krawczyk_inclusion_40": bool(included),
                    "min_margin": float(min(margins)),
                    "status": "KRAWCZYK40_PASS_ALL_40_DISTINCT_EQUATIONS" if included else "KRAWCZYK40_FAIL"})
        out["families"][fam] = rec
        print(fam, rec["status"], "r", r0, "margin", rec["min_margin"], flush=True)
    with open(HERE / "outputs" / "p2_krawczyk40.json", "w") as f:
        json.dump(out, f, indent=1)
    print("WROTE p2_krawczyk40.json")

if __name__ == "__main__":
    main()
