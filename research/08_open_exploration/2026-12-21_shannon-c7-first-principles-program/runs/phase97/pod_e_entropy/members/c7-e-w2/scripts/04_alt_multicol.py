#!/usr/bin/env python3
"""p97-w2 04: alternate A cosets, rank1 functionals, multi-column U on nested records.

A. Full R_A coset spectra (n21,n12): only +-t* lie below R_A(0); scalar
   c*t tables c=0..6, losses, q-vectors for all 7 cosets.
B. Rank-1 functionals a (unconstrained coefficients over all B coordinates)
   on nested records: best single-column baseline delta*pmax, random-start
   coordinate ascent over F7^n, exhaustive genuine two-coordinate scan
   (sample-exact) on n45,n72, independent-sample validation.
C. Multi-column rank>=2: effective-space Hmax (max hyperplane zero mass)
   search for nested records; rigorous-form bound
       rank>=2 gain <= delta*Hmax - loss_min*(1-Hmax)
   evaluated against coordinate gain; direct random rank2 trials.
All random seeds new97xxxx; positives are validated, negatives labelled
sample-heuristic where proof is not supplied.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib97 as L

N_DP = 600


class Sampler:
    def __init__(self, AD, atoms, meta):
        self.AD = AD; self.atoms = atoms; self.meta = meta
        self.crows = {}; self.cprob = {}
        for A in L.F2_A:
            for c in (0, 1, 6):
                rows, wt = AD._get(A, c)
                w = L.U1 ** wt.astype(np.float64)
                self.crows[(A, c)] = rows
                self.cprob[(A, c)] = w / float(w.sum())

    def sample(self, s, M, rng):
        op = s["op"]
        if op[0] == "atom":
            a = self.atoms[op[1]]
            idx = rng.choice(len(a["D"]), size=M, p=a["p_row"])
            return a["D"][idx].astype(np.int8)
        if op[0] == "add":
            return np.concatenate([self.sample(s["children"][0], M, rng),
                                   self.sample(s["children"][1], M, rng)], axis=1)
        if op[0] == "f2":
            A = op[1]; sc = s["children"][0]
            y = self.sample(sc, M, rng)
            j = self.meta[id(sc)]["j"]
            v = y[:, j].astype(np.int64) % 7
            x = np.empty((M, A), dtype=np.int8)
            for cc in (0, 1, 6):
                mask = v == cc
                if mask.any():
                    rows = self.crows[(A, cc)]
                    idx = rng.choice(len(rows), size=int(mask.sum()),
                                     p=self.cprob[(A, cc)])
                    x[mask] = rows[idx]
            return np.concatenate([y, x], axis=1)
        raise RuntimeError(op)


def descend_rank1(Si, g, a, max_sweeps=5):
    M, n = Si.shape
    a = a.copy()
    c = (Si @ a) % 7
    sc = float(g[c].mean())
    for _ in range(max_sweeps):
        improved = False
        for j in range(n):
            colj = Si[:, j]; old = int(a[j])
            bestsc, bestv, bestc = sc, old, c
            for v in range(7):
                if v == old:
                    continue
                cn = (c + (v - old) * colj) % 7
                sn = float(g[cn].mean())
                if sn > bestsc + 1e-16:
                    bestsc, bestv, bestc = sn, v, cn
            if bestv != old:
                a[j] = bestv; c = bestc; sc = bestsc; improved = True
        if not improved:
            break
    return sc, a


def build_K(s, meta, cache):
    key = id(s)
    if key in cache:
        return cache[key]
    op = s["op"]
    if op[0] == "atom":
        K = L.K_ATOM[op[1]].astype(np.int64) % 7
    elif op[0] == "add":
        a = build_K(s["children"][0], meta, cache)
        b = build_K(s["children"][1], meta, cache)
        n1, n2 = a.shape[1], b.shape[1]
        K = np.zeros((a.shape[0] + b.shape[0], n1 + n2), dtype=np.int64)
        K[:a.shape[0], :n1] = a; K[a.shape[0]:, n1:] = b
    elif op[0] == "f2":
        A = op[1]; sc = s["children"][0]
        KB = build_K(sc, meta, cache)
        j = meta[id(sc)]["j"]
        KA = L.K_ATOM[A].astype(np.int64) % 7
        nB = KB.shape[1]; rA = KA.shape[0]
        U = np.zeros((rA, nB), dtype=np.int64)
        U[:, j] = (-L.TVEC[A]) % 7
        K = np.zeros((rA + KB.shape[0], nB + KA.shape[1]), dtype=np.int64)
        K[:rA, :nB] = U; K[:rA, nB:] = KA; K[rA:, :nB] = KB
    else:
        raise RuntimeError(op)
    cache[key] = K
    return K


def nullspace_basis(K):
    A = (K % 7).copy()
    r, n = A.shape
    piv = []; row = 0
    for c in range(n):
        if row >= r:
            break
        idx = np.nonzero(A[row:, c])[0]
        if len(idx) == 0:
            continue
        pr = row + int(idx[0])
        A[[row, pr]] = A[[pr, row]]
        inv = pow(int(A[row, c]), -1, 7)
        A[row] = (A[row] * inv) % 7
        rows = np.nonzero(A[:, c])[0]; rows = rows[rows != row]
        if len(rows):
            A[rows] = (A[rows] - A[rows, c, None] * A[row][None, :]) % 7
        piv.append(c); row += 1
    free = [c for c in range(n) if c not in piv]
    N = np.zeros((n, len(free)), dtype=np.int64)
    for k, f in enumerate(free):
        N[f, k] = 1
        for i, p in enumerate(piv):
            N[p, k] = (-A[i, f]) % 7
    return N


def search_hmax(Z, rng, nstarts=4, max_sweeps=5):
    """Maximise P(w.Z=0) over nonzero w in F7^d; returns best (train score,w)."""
    M, d = Z.shape
    best = -1.0; bestw = None
    for st in range(nstarts):
        w = np.zeros(d, dtype=np.int64)
        if st == 0:
            per = (Z == 0).mean(axis=0)
            w[int(per.argmax())] = 1
        elif st == 1:
            supp = rng.choice(d, size=min(2, d), replace=False)
            w[supp] = rng.integers(1, 7, size=len(supp))
        else:
            w = rng.integers(0, 7, size=d)
            if not w.any():
                w[0] = 1
        c = (Z @ w) % 7
        score = float((c == 0).mean())
        for _ in range(max_sweeps):
            imp = False
            for j in range(d):
                colj = Z[:, j]; old = int(w[j])
                nz = int((w != 0).sum())
                bsco, bv, bc = score, old, c
                for v in range(7):
                    if v == old:
                        continue
                    if v == 0 and nz == 1:
                        continue
                    cn = (c + (v - old) * colj) % 7
                    sn = float((cn == 0).mean())
                    if sn > bsco + 1e-16:
                        bsco, bv, bc = sn, v, cn
                if bv != old:
                    w[j] = bv; c = bc; score = bsco; imp = True
            if not imp:
                break
        if score > best:
            best, bestw = score, w.copy()
    return float(best), bestw


def main():
    t0 = time.time()
    AD = L.ACosetData()
    atoms = L.build_atoms()
    dp = L.dp_closure(AD, N_DP)
    meta = L.metadata_replay(dp, AD, N_DP)
    SML = Sampler(AD, atoms, meta)
    out = dict(seeds=dict(spectra=970400, rank1=970401, hmax=970402, rank2=970403),
               alternate_cosets={}, rank1=[], hmax=[], rank2=[])

    # ---------------- A: full spectra, c*t tables, q for all cosets
    for A in L.F2_A:
        R = AD.R_table_float(A); R0 = float(R[0])
        below = np.flatnonzero(R < R0 - 1e-15)
        above_vals = R[R > R0 + 1e-15]
        loss = float(above_vals.min() - R0)
        tab = AD.gain_table_float(A)  # R0 - R(c*t)
        qs = []
        sizes = []
        for c in range(7):
            rows, wt = AD._get(A, c)
            w = L.U1 ** wt.astype(np.float64); pr = w / w.sum()
            q = np.array([float(pr[rows[:, k] != 0].sum()) for k in range(A)])
            qs.append(q); sizes.append(int(len(rows)))
        # H_c(p) at sample p values
        p_ref = 0.5227389042557563
        hs = []
        for c in (0, 1, 2, 3, 4, 5, 6):
            v = (1 - p_ref) * qs[0] + p_ref * qs[c] if c else qs[0]
            hs.append(max(p_ref, float(v.max())) if c else float(qs[0].max()))
        out["alternate_cosets"][str(A)] = dict(
            n_cosets=int(R.size), R0=R0, n_below=int(len(below)),
            below_codes=[int(x) for x in below],
            below_R=[float(R[int(x)]) for x in below],
            loss_min_above=loss, scalar_c_table=[float(x) for x in tab],
            scalar_R_table=[float(R0 - x) for x in tab],
            coset_sizes=sizes,
            q_max_c=[float(q.max()) for q in qs],
            H_c_at_pref=hs,
            description="R_A(c*t)-R_A(0)=loss for c=0..6; only c=+-1 is negative (gain)")
        print(f"A=n{A}: n_cosets={R.size} below={len(below)} below_codes={below.tolist()} "
              f"delta={tab[1]:.12g} loss={loss:.12g}", flush=True)

    # ---------------- B/C selected nested records
    sel = [24, 33, 45, 54, 60, 63, 72, 150, 300]
    hsel = [24, 33, 45, 54, 72, 150, 300]
    rng = np.random.default_rng(970401)
    hcache = {}
    for n in sel:
        bs = min(dp[n], key=lambda s: s["R"])
        p_float = float(bs["p"])
        Mtr = 20000 if n <= 150 else 12000
        Mte = 80000 if n <= 150 else 50000
        S = SML.sample(bs, Mtr, rng)
        Si = S.astype(np.int64)
        S2 = SML.sample(bs, Mte, rng)
        Si2 = S2.astype(np.int64)
        # RMS weight for this record Z_B and D size from metadata
        mrec = meta[id(bs)]
        for A in (21, 12):
            g = AD.gain_table_float(A); delta = float(g[1]); loss = float(AD.R_table_float(A)[AD.coset_code(A, 2)] - AD.R_table_float(A)[0])
            coord_tr = g[Si % 7].mean(axis=0)
            j0 = int(coord_tr.argmax())
            coord_te = g[Si2 % 7].mean(axis=0)
            target = delta * p_float
            # local search starts
            starts = []
            a0 = np.zeros(n, dtype=np.int64); a0[j0] = 1; starts.append(("coord", a0))
            for k in range(2):
                a = np.zeros(n, dtype=np.int64)
                if k == 0:
                    supp = rng.choice(n, size=min(4, n), replace=False)
                    a[supp] = rng.integers(1, 7, size=len(supp))
                else:
                    a = rng.integers(0, 7, size=n)
                    if not a.any():
                        a[0] = 1
                starts.append((f"rand{k}", a))
            best_val = {}; best_noncoord = None; best_a = None; best_sc = -1
            for tag, ainit in starts:
                sc, a = descend_rank1(Si, g, ainit)
                sc_te = float(g[Si2 @ a % 7].mean())
                if tag != "coord":
                    if best_noncoord is None or sc_te > best_noncoord["test_gain"]:
                        best_noncoord = dict(tag=tag, train_gain=sc, test_gain=sc_te,
                                             support=int((a != 0).sum()))
                if sc_te > best_sc:
                    best_sc = sc_te; best_a = a.copy(); best_tag = tag
            # genuine two-coordinate exhaustive scan on n45,n72
            pair_res = None
            if n in (45, 72):
                vals = np.array([0, 1, 6])
                best_pair = (-1.0, None)
                for i in range(n):
                    yi = Si[:, i]
                    li = np.where(yi == 0, 0, np.where(yi == 1, 1, 2))
                    for j in range(i + 1, n):
                        yj = Si[:, j]
                        lj = np.where(yj == 0, 0, np.where(yj == 1, 1, 2))
                        cnt = np.bincount(li * 3 + lj, minlength=9).astype(float) / Mtr
                        cnt = cnt.reshape(3, 3)
                        for ci in range(1, 7):
                            for cj in range(1, 7):
                                gm = np.array([[g[(ci * u + cj * v) % 7] for v in vals] for u in vals])
                                sc = float((cnt * gm).sum())
                                if sc > best_pair[0]:
                                    best_pair = (sc, (i, j, ci, cj))
                pair_res = dict(train_gain=best_pair[0], coords=best_pair[1],
                                minus_coordinate=float(best_pair[0] - target))
            rec = dict(n=n, A=A, delta=delta, loss_min=loss, pmax_float=p_float,
                       target_single_column=target,
                       coord_train=float(coord_tr[j0]), coord_test=float(coord_te.max()),
                       j_coord=j0,
                       best_local_test=best_sc, best_local_tag=best_tag,
                       best_local_minus_coord=float(best_sc - coord_te.max()),
                       best_noncoord=best_noncoord,
                       pair_exhaustive=pair_res)
            out["rank1"].append(rec)
            pstr = "NA" if pair_res is None else f"{pair_res['minus_coordinate']:+.2e}"
            print(f"rank1 n{n} A{A}: target={target:.8g} coord_test={coord_te.max():.8g} "
                  f"best_local_test={best_sc:.8g} diff={best_sc-coord_te.max():+.2e} "
                  f"pair_minus_coord={pstr}", flush=True)

        if n not in hsel:
            continue
        # ---------------- C: Hmax in effective space
        K = build_K(bs, meta, hcache)
        Nmat = nullspace_basis(K)
        Zh = Si[:12000]
        Z = (Zh @ Nmat) % 7
        Z2 = (Si2 @ Nmat) % 7
        rng_h = np.random.default_rng(970402 + n)
        htr, w = search_hmax(Z, rng_h, nstarts=3, max_sweeps=3)
        hte = float(((Z2 @ w) % 7 == 0).mean())
        d = Z.shape[1]
        hrec = dict(n=n, d_eff=int(d), rank_K=int(K.shape[0]),
                    Hmax_train=htr, Hmax_test=hte, L_test=1 - hte,
                    support_w=int((w != 0).sum()))
        for A in (21, 12):
            delta = float(AD.gain_table_float(A)[1])
            loss = float(AD.R_table_float(A)[AD.coset_code(A, 2)] - AD.R_table_float(A)[0])
            pB = p_float
            hcrit = (loss + delta * pB) / (loss + delta)
            bound = delta * hte - loss * (1 - hte)
            hrec[f"A{A}"] = dict(delta=delta, loss=loss,
                                 H_critical_vs_coordinate=float(hcrit),
                                 bound_rank2plus_gain=float(bound),
                                 coord_gain=float(delta * pB),
                                 excluded_vs_coordinate_heuristic=bool(bound < delta * pB),
                                 excluded_vs_zero=bool(bound < 0))
        out["hmax"].append(hrec)
        print(f"Hmax n{n}: d={d} H_train={htr:.5f} H_test={hte:.5f} "
              f"A21 bound={hrec['A21']['bound_rank2plus_gain']:.3e} "
              f"A12 bound={hrec['A12']['bound_rank2plus_gain']:.3e}", flush=True)

        # ---------------- direct random rank2 trials (sample)
        rng_r = np.random.default_rng(970403 + n)
        RR = AD.R_table_float(21); rA = 7
        best_gain = -1e9; best_info = None
        for trial in range(30):
            # W = span(t*, u) with random u not in span(t*)
            u = rng_r.integers(0, 7, size=rA)
            tt = L.TVEC[21] % 7
            ppos = int(np.nonzero(tt)[0][0])
            invp = pow(int(tt[ppos]), -1, 7)
            # ensure u is not in span(t*)
            for _try in range(20):
                fac = (int(u[ppos]) * invp) % 7
                if not np.array_equal((fac * tt) % 7, u):
                    break
                u = rng_r.integers(0, 7, size=rA)
            # c1 = best coordinate functional, c2 = random dense functional
            a1 = np.zeros(n, dtype=np.int64); a1[j0] = 1
            a2 = rng_r.integers(0, 7, size=n)
            c1 = (Si @ a1) % 7
            c2 = (Si @ a2) % 7
            tgt = ((c1[:, None] * tt[None, :] + c2[:, None] * u[None, :]) % 7)
            codes = L.L94.encode_mod7(tgt)
            gain = float((RR[0] - RR[codes]).mean())
            if gain > best_gain:
                best_gain = gain; best_info = dict(trial=trial, c2_support=int((a2 != 0).sum()))
        out["rank2"].append(dict(n=n, A=21, trials=30,
                                 best_random_rank2_gain=float(best_gain),
                                 best_info=best_info,
                                 coord_gain=float(AD.gain_table_float(21)[1] * p_float),
                                 baseline_R0_gain=0.0))
        print(f"rank2 n{n}: best random gain={best_gain:.3e} (coord={out['rank2'][-1]['coord_gain']:.3e})", flush=True)

    out["elapsed_sec"] = round(time.time() - t0, 2)
    (L.OUT / "04_alt_multicol.json").write_text(json.dumps(out, indent=1))
    print("saved 04_alt_multicol.json elapsed", out["elapsed_sec"], flush=True)


if __name__ == "__main__":
    main()
