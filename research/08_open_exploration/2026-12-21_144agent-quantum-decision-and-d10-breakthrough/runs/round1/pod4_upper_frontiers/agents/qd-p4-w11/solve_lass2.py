"""Solve the symmetry-reduced Lasserre level-2 SDP built by lass2_core.
Usage: python -B -W error solve_lass2.py D [solver] [out.json]
"""
from __future__ import annotations
import sys, json, time
import numpy as np
import cvxpy as cp
import lass2_core as L


def assemble_dense(meta, blocks):
    """Return list of dense coefficient arrays C[t] shape (n,n,nvars) complex."""
    out = []
    mats = blocks.matrices()
    for (r, c, v, w, n) in mats:
        Ct = np.zeros((n, n, 1 + len(meta['var_rep'])), dtype=np.complex128)
        np.add.at(Ct, (r, c, v), w)
        # lower triangle from stored upper triangle
        for i in range(n):
            for j in range(i + 1, n):
                Ct[j, i, :] = np.conj(Ct[i, j, :])
        # symmetrize tiny numerical noise
        Ct = 0.5 * (Ct + np.conj(np.transpose(Ct, (1, 0, 2))))
        out.append(Ct)
    return out


def solve(d, solver='CLARABEL', verbose=False):
    t0 = time.time()
    meta = L.enumerate_orbits(d)
    t_enum = time.time() - t0
    blocks = L.Blocks(meta)
    stats = blocks.stats()
    t_build = time.time() - t0 - t_enum
    C = assemble_dense(meta, blocks)
    nvars = 1 + len(meta['var_rep'])
    N = meta['N']
    y = cp.Variable(nvars)
    cons = [y[0] == 1]
    bvars = []
    for Ct in C:
        n = Ct.shape[0]
        Bexpr = cp.reshape(cp.Constant(Ct.reshape(n * n, nvars)) @ y, (n, n), order='C')
        cons.append(Bexpr >> 0)
        bvars.append((Ct, Bexpr))
    prob = cp.Problem(cp.Maximize(N * y[1]), cons)
    t_s = time.time()
    prob.solve(solver=solver, verbose=verbose)
    t_solve = time.time() - t_s
    res = dict(d=d, solver=solver, status=str(prob.status), value=float(prob.value) if prob.value is not None else None,
               N=int(N), vars=int(nvars), sizes=meta['sizes_counts'],
               K=int(blocks.K), nd=int(blocks.nd), nrows=[int(x) for x in blocks.nrows],
               nz_entries=int(stats['nz_entries']),
               t_enum=round(t_enum, 3), t_build=round(t_build, 3), t_solve=round(t_solve, 3))
    try:
        yv = np.array(y.value, dtype=float)
        res['y_single'] = float(yv[1])
        res['y_empty'] = float(yv[0])
        mineigs = []
        maxres = 0.0
        for Ct, Bexpr in bvars:
            Bval = np.array(Bexpr.value, dtype=np.complex128)
            mineigs.append(float(np.min(np.linalg.eigvalsh(Bval))))
            maxres = max(maxres, float(np.max(np.abs(Bval - Ct @ yv))))
        res['min_block_eig'] = float(min(mineigs))
        res['min_block_eigs'] = mineigs
        res['max_block_reconstruction_residual'] = maxres
        # dual objective from cvxpy constraint dual values
        dual_obj = 0.0
        for ci, (Ct, Bexpr) in enumerate(bvars):
            Z = np.array(cons[1 + ci].dual_value, dtype=np.complex128)
            # dual objective contribution: <Z_t, C_t(e_0)> + lam (from y0==1)
            dual_obj += float(np.real(np.sum(Z * Ct[:, :, 0])))
            mineigZ = float(np.min(np.linalg.eigvalsh(0.5 * (Z + Z.conj().T))))
            res.setdefault('min_dual_Z_eig', []).append(mineigZ)
        lam = float(np.real(cons[0].dual_value))
        res['dual_y0_multiplier'] = lam
        dual_obj += lam
        res['certified_dual_obj'] = dual_obj
        res['primal_dual_gap_abs'] = abs(float(prob.value) - dual_obj)
    except Exception as e:
        res['extract_error'] = repr(e)
    return res


if __name__ == '__main__':
    d = int(sys.argv[1])
    solver = sys.argv[2] if len(sys.argv) > 2 else 'CLARABEL'
    out = sys.argv[3] if len(sys.argv) > 3 else None
    r = solve(d, solver, verbose=False)
    print(json.dumps(r, indent=1, default=str))
    if out:
        with open(out, 'w') as f:
            json.dump(r, f, indent=1, default=str)
