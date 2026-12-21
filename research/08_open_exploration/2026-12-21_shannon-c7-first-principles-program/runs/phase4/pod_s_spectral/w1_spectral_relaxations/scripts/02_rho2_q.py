"""02_rho2_q.py -- Lasserre-2 (degree-4 SOS) rho_2 on Q_H via the translation
scheme Z7^2 (49 vertices, basis size 589).

Restriction to translation-invariant pseudo-distributions is w.l.o.g. because
the objective sum_v mu_v is invariant under Aut(Q) and the feasible set is
convex.  The moment matrix M indexed by independent subsets |S|<=2 commutes
with the translation group G=Z7^2, so Fourier transform on G block-diagonalizes
it:
  * character 0: block size 1 + 1 + 11 = 13 (empty orbit + singleton orbit +
    11 pair orbits);
  * each nonzero character: block size 12 (singleton + 11 pair orbits);
  * pairing a with -a gives real symmetric blocks of size 24 for the 24
    conjugate pairs and one 13x13 real block for a=0 (total dimension
    13 + 24*24 = 589).
The variables are the translation-orbit values mu_U for independent subsets
|U|=1..4: 1+11+28+15 = 55 real variables (empty fixed to 1).

We build the blocks sparsely from orbit lookup and solve with CLARABEL + SCS.
A full 589x589 moment-matrix reconstruction at the optimum is checked for PSD
and objective consistency (optional, moderate cost).
"""
import itertools
import json
import math
import os
import time
import warnings

import cvxpy as cp
import numpy as np

import qlib

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
P = 7
DIFFS = list(itertools.product(range(P), repeat=2))


def main():
    t0 = time.time()
    verts, A, S = qlib.build_Q()
    idx = {v: i for i, v in enumerate(verts)}
    orbit_id, reps, by_k = qlib.independent_sets_by_k(A, 4, verts)
    # reverse map from orbit id to representative vertex-index tuple
    id_to_rep = {}
    for canon, rep in reps.items():
        id_to_rep[orbit_id[canon]] = tuple(rep)
    oid_size = {oid: len(rep) for oid, rep in id_to_rep.items()}
    counts = {k: sum(1 for oid in oid_size if oid_size[oid] == k) for k in range(1, 5)}
    print("orbit counts by size:", counts, "total vars:", len(id_to_rep), flush=True)
    assert counts == {1: 1, 2: 11, 3: 28, 4: 15}, counts
    var_ids = sorted(id_to_rep)
    vid_of_oid = {oid: i for i, oid in enumerate(var_ids)}
    nvar = len(var_ids)
    # basis orbit representatives: empty special, singleton orbit, 11 pair orbits
    empty_index = None
    single_orbit = [oid for oid in var_ids if oid_size[oid] == 1][0]
    pair_orbits = [oid for oid in var_ids if oid_size[oid] == 2]
    assert len(pair_orbits) == 11
    # full orbit list for trivial character: empty + regular orbits
    regular_orbits = [single_orbit] + pair_orbits  # 12
    # representatives as vertex-index tuples for each basis orbit
    rep_basis = [id_to_rep[oid] for oid in regular_orbits]
    # translated basis sets: trans[j][tid] for j in 0..11 regular, tid 0..48
    trans = []
    for rep in rep_basis:
        row = []
        for t in DIFFS:
            row.append(tuple(sorted(idx[((verts[u][0] + t[0]) % P, (verts[u][1] + t[1]) % P)] for u in rep)))
        trans.append(row)

    # Precompute value entries: value(j,k,t) -> ('const',) / ('var', v) / None
    # For trivial char include empty orbit as j=0 (dim13), for nonzero chars
    # use regular orbits only (dim12).
    def union_value(rep_j, translated_k):
        U = tuple(sorted(set(rep_j) | set(translated_k)))
        if len(U) == 0:
            return ("const", None)
        # independence
        for a in range(len(U)):
            for b in range(a + 1, len(U)):
                if A[U[a], U[b]]:
                    return None
        Uc = tuple(verts[i] for i in U)
        canon = qlib.canon_translate_coords(Uc)
        oid = orbit_id[canon]
        return ("var", vid_of_oid[oid])

    # Precompute regular-regular orbit values (independent of character a).
    val_reg = [[[None for _ in range(49)] for _ in range(len(rep_basis))] for _ in range(len(rep_basis))]
    for j, rj in enumerate(rep_basis):
        for k in range(len(rep_basis)):
            tk = trans[k]
            for tid in range(49):
                val_reg[j][k][tid] = union_value(rj, tk[tid])

    def add_char_block(a_vec, use_empty):
        """Return (const complex, {vid: complex coeff}) for character a."""
        d = (13 if use_empty else 12)
        Bc = np.zeros((d, d), dtype=complex)
        Bcoef = {}
        chis = np.array([np.exp(2j * math.pi * (a_vec[0] * t[0] + a_vec[1] * t[1]) / P) for t in DIFFS])
        off = 1 if use_empty else 0
        for j in range(12):
            for k in range(12):
                for tid in range(49):
                    val = val_reg[j][k][tid]
                    if val is None:
                        continue
                    c = chis[tid]
                    jj = j + off
                    kk = k + off
                    if val[0] == "const":
                        Bc[jj, kk] += c
                    else:
                        v = val[1]
                        if v not in Bcoef:
                            Bcoef[v] = np.zeros((d, d), dtype=complex)
                        Bcoef[v][jj, kk] += c
        if use_empty:
            # normalized trivial orbit |empty>; entries to regular orbit states have factor sqrt(|G|)=7
            Bc[0, 0] = 1.0
            for j in range(12):
                oid = regular_orbits[j]
                v = vid_of_oid[oid]
                if v not in Bcoef:
                    Bcoef[v] = np.zeros((d, d), dtype=complex)
                Bcoef[v][0, j + 1] += 7.0
                Bcoef[v][j + 1, 0] += 7.0
        return Bc, Bcoef

    blocks = []  # (d, const_real, {v: coeff_real})
    B0, B0coef = add_char_block((0, 0), use_empty=True)
    R0 = np.real(B0)
    R0 = (R0 + R0.T) / 2
    coef0 = {}
    for v, M in B0coef.items():
        Rm = np.real(M)
        coef0[v] = (Rm + Rm.T) / 2
    blocks.append((13, R0, coef0))
    pair_reps = []
    seen = set()
    for a in DIFFS:
        if a == (0, 0) or a in seen:
            continue
        neg = ((-a[0]) % P, (-a[1]) % P)
        seen.add(a); seen.add(neg)
        pair_reps.append(a)
    assert len(pair_reps) == 24
    for a in pair_reps:
        Ba, Bacoef = add_char_block(a, use_empty=False)
        U = np.real(Ba); V = np.imag(Ba)
        herm = np.max(np.abs(Ba - Ba.conj().T))
        if herm > 1e-8:
            raise RuntimeError(("non-Hermitian block", a, herm))
        d = 12
        Rc = np.zeros((2 * d, 2 * d))
        Rc[:d, :d] = U; Rc[:d, d:] = -V
        Rc[d:, :d] = V; Rc[d:, d:] = U
        Rc = (Rc + Rc.T) / 2
        coefd = {}
        for v, M in Bacoef.items():
            Uv = np.real(M); Vv = np.imag(M)
            Rm = np.zeros((2 * d, 2 * d))
            Rm[:d, :d] = Uv; Rm[:d, d:] = -Vv
            Rm[d:, :d] = Vv; Rm[d:, d:] = Uv
            coefd[v] = (Rm + Rm.T) / 2
        blocks.append((24, Rc, coefd))
    print("blocks built:", len(blocks), "dims", [d for d,_,_ in blocks[:3]], flush=True)
    x = cp.Variable(nvar)
    cons = []
    for d, Rc, coefd in blocks:
        expr = cp.Constant(Rc)
        for v, C in coefd.items():
            expr = expr + C * x[v]
        cons.append(expr >> 0)
    single_vid = vid_of_oid[single_orbit]
    obj = cp.Maximize(49 * x[single_vid])
    prob = cp.Problem(obj, cons)
    out = {"orbit_counts": counts, "n_variables": nvar, "blocks": len(blocks),
           "trivial_block_dim": blocks[0][0], "nontrivial_block_dim": blocks[1][0],
           "solvers": {}}
    for solver in ["CLARABEL", "SCS"]:
        t = time.time()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            if solver == "CLARABEL":
                prob.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
            else:
                prob.solve(solver=solver, eps_abs=1e-6, eps_rel=1e-6, max_iters=30000)
        val = None if prob.value is None else float(prob.value)
        out["solvers"][solver] = {
            "value": val, "status": prob.status,
            "seconds": round(time.time() - t, 2),
            "mu_singleton": None if x.value is None else float(x.value[single_vid]),
        }
        print(solver, val, prob.status, flush=True)
    # reconstruction check with the CLARABEL optimum
    mu = {vid_of_oid[oid]: float(x.value[vid_of_oid[oid]]) for oid in var_ids}
    # build full basis index and matrix from orbit lookup
    basis = [()]
    basis += [(i,) for i in range(49)]
    for i in range(49):
        for j in range(i + 1, 49):
            if not A[i, j]:
                basis.append((i, j))
    b = len(basis)
    M = np.zeros((b, b))
    for p in range(b):
        for q in range(b):
            U = tuple(sorted(set(basis[p]) | set(basis[q])))
            if len(U) == 0:
                M[p, q] = 1.0
                continue
            ok = True
            for aa in range(len(U)):
                for bb in range(aa + 1, len(U)):
                    if A[U[aa], U[bb]]:
                        ok = False; break
                if not ok:
                    break
            if not ok:
                M[p, q] = 0.0
            else:
                Uc = tuple(verts[i] for i in U)
                canon = qlib.canon_translate_coords(Uc)
                oid = orbit_id[canon]
                M[p, q] = mu[vid_of_oid[oid]]
    out["reconstruction"] = {
        "basis_size": b,
        "min_eig_M": float(np.linalg.eigvalsh(M)[0]),
        "objective_from_M": float(np.sum(np.diag(M)[1:50])),
        "mu_singleton": None if x.value is None else float(x.value[single_vid]),
    }
    out["alpha_Q_record"] = 4
    out["theta_Q_record"] = 5.216754752740535
    out["comparison"] = {}
    best = out["solvers"].get("CLARABEL", {}).get("value")
    if best is not None:
        out["comparison"] = {
            "rho2": best,
            "alpha": 4,
            "theta": 5.216754752740535,
            "gap_theta_minus_rho2": 5.216754752740535 - best,
            "rho2_minus_alpha": best - 4,
            "strictly_below_theta": best < 5.216754752740535 - 1e-4,
        }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "02_rho2_q.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("result:", json.dumps(out, indent=1))
    print("wrote", os.path.join(OUT, "02_rho2_q.json"))


if __name__ == "__main__":
    main()
