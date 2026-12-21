#!/usr/bin/env python3
"""qd-p1-w07: derive exact-zero rows and sum-rule identities for the m=10/11 K-lift.

Reads w06 prior export/layout read-only (imports clique_localizers from the prior
campaign directory). Writes only under this agent's outputs/.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
PRIOR = Path(
    "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
    "runs/round2/pod4_upper_round2/agents/lq-p4u-w06/scripts"
)
sys.path.insert(0, str(PRIOR))
import clique_localizers as CL  # noqa: E402


def build_sum_rows(m, orb, layout):
    """Return dict family -> list of (dict col->val, label)."""
    N = 49
    M = m * N
    msg = orb["msg"]
    vert = orb["vert"]
    nold = layout["nold"]
    par = layout["par_old"]
    rows = {"old": [], "X": [], "E": [], "T": []}

    # ---- old equalities: closed b zeros + E_sum rows ----
    for d in CL.OLD.CLOSED_ORBITS:
        rows["old"].append(({int(par["idx_b"][d]): 1.0}, f"b_closed_{d}"))
    E_sum, rank = CL.OLD.build_sum_constraints(m, par)
    for r in range(E_sum.shape[0]):
        nz = np.nonzero(np.abs(E_sum[r]) > 1e-13)[0]
        if nz.size:
            rows["old"].append(({int(j): float(E_sum[r, j]) for j in nz}, f"E_sum_{r}"))
    # ---- zero columns (different message & confusable vertices) ----
    # X zero orbits
    zeroX = [o for o, k in enumerate(orb["orbX_key"])
             if k[0] == 0 and (k[1], k[2]) in ((0, 0), (0, 1), (1, 1))]
    for o in zeroX:
        rows["X"].append(({int(layout["idxX"][o]): 1.0}, f"X_zero_orb{o}"))
    V = CL.VERTICES

    def conf(u, v):
        dx = (V[v][0] - V[u][0]) % 7
        dy = (V[v][1] - V[u][1]) % 7
        return min(dx, 7 - dx) <= 1 and min(dy, 7 - dy) <= 1

    rep_s, rep_t = orb["rep_s"], orb["rep_t"]
    addE = [o for o in range(orb["nte"])
            if (not orb["e_zero"][o]) and msg[rep_s[o]] != msg[rep_t[o]]
            and conf(vert[rep_s[o]], vert[rep_t[o]])]
    addT = [o for o in range(orb["nte"])
            if (not orb["t_zero"][o]) and msg[rep_s[o]] != msg[rep_t[o]]
            and conf(vert[rep_s[o]], vert[rep_t[o]])]
    for o in addE:
        for pidx, coef in layout["E_param"][o]:
            rows["E"].append(({int(pidx): 1.0}, f"E_zero_orb{o}_p{pidx}"))
    for o in addT:
        for pidx, coef in layout["T_param"][o]:
            rows["T"].append(({int(pidx): 1.0}, f"T_zero_orb{o}_p{pidx}"))

    # ---- sum-rule rows ----
    # helper: add complex linear functional of new vars (as real+imag rows)
    def add_complex_row(coeff, label):
        # coeff: dict pidx -> complex
        rr = {p: float(np.real(c)) for p, c in coeff.items() if abs(np.real(c)) > 1e-12}
        ii = {p: float(np.imag(c)) for p, c in coeff.items() if abs(np.imag(c)) > 1e-12}
        if rr:
            rows["__tmp__"].append((rr, label + "_re"))
        if ii:
            rows["__tmp__"].append((ii, label + "_im"))

    # representative sites under H0 = S_{m-1} x D4(Q0)
    # vertex orbits under D4(Q0)
    vorb = np.full(N, -1, dtype=np.int32)
    vreps = []
    perms = [p for (_, _, p) in CL.D4Q_ELEMS]
    for u in range(N):
        if vorb[u] >= 0:
            continue
        oid = len(vreps)
        vreps.append(u)
        for p in perms:
            vorb[int(p[u])] = oid
    nvorb = len(vreps)
    # sites reps: message 0 and message 1, each D4 vertex orbit rep
    site_reps = [(0, vreps[o]) for o in range(nvorb)] + [(1, vreps[o]) for o in range(nvorb)]

    # orbit value coefficient vectors for E/T/X
    # E/T values: eval(o) = sum_{pidx,coef} coef * x[pidx]
    # X: eval(o) = x[offX + o]
    orbTE = orb["orbTE"]
    orbX = orb["orbX"]
    E_param = layout["E_param"]
    T_param = layout["T_param"]
    offX = layout["offset_X"]
    # precompute per-orbit dicts
    Eval = {o: {int(p): complex(c) for p, c in E_param[o]} for o in E_param}
    Tval = {o: {int(p): complex(c) for p, c in T_param[o]} for o in T_param}
    Xval = {o: {int(offX + o): 1.0 + 0j} for o in range(20)}
    zeroE = {int(p): 1.0 + 0j for o in range(orb["nte"]) if not E_param.get(o)
             for p, _ in [(0, 0)]}
    # active zero orbits: evaluate as 0 anyway (e_zero excluded)

    rows["__tmp__"] = []
    # second-index sums: for each site rep s and each message k: S(s,k)=sum_{v} [s,(k,v)]
    for (j, u) in site_reps:
        s = j * N + u
        # X sums (real)
        for fam, valmap, orbmat in (("X", Xval, orbX),):
            sums = []
            for k in range(m):
                d = {}
                for v in range(N):
                    o = int(orbmat[s, k * N + v])
                    for p, c in valmap[o].items():
                        d[p] = d.get(p, 0.0) + c
                sums.append(d)
            for k in range(1, m):
                diff = {}
                for p in set(sums[k]) | set(sums[0]):
                    z = sums[k].get(p, 0.0) - sums[0].get(p, 0.0)
                    if abs(z) > 1e-12:
                        diff[p] = z
                if diff:
                    rows["X"].append(({p: float(np.real(z)) for p, z in diff.items() if abs(np.real(z)) > 1e-12},
                                      f"X_sum2_s{s}_k{k}"))
        # E sums (complex)
        sums = []
        for k in range(m):
            d = {}
            for v in range(N):
                o = int(orbTE[s, k * N + v])
                if o not in Eval:
                    continue
                for p, c in Eval[o].items():
                    d[p] = d.get(p, 0.0 + 0j) + c
            sums.append(d)
        for k in range(1, m):
            diff = {}
            for p in set(sums[k]) | set(sums[0]):
                z = sums[k].get(p, 0j) - sums[0].get(p, 0j)
                if abs(z) > 1e-12:
                    diff[p] = z
            if diff:
                add_complex_row(diff, f"E_sum2_s{s}_k{k}")
        # T sums (complex)
        sums = []
        for k in range(m):
            d = {}
            for v in range(N):
                o = int(orbTE[s, k * N + v])
                if o not in Tval:
                    continue
                for p, c in Tval[o].items():
                    d[p] = d.get(p, 0j) + c
            sums.append(d)
        for k in range(1, m):
            diff = {}
            for p in set(sums[k]) | set(sums[0]):
                z = sums[k].get(p, 0j) - sums[0].get(p, 0j)
                if abs(z) > 1e-12:
                    diff[p] = z
            if diff:
                add_complex_row(diff, f"T_sum2_s{s}_k{k}")
    # first-index sums for T (and E for completeness): for representative t, sum over s in msg k
    for (j, u) in site_reps:
        t = j * N + u
        for fam, valmap in (("T", Tval), ("E", Eval)):
            sums = []
            for k in range(m):
                d = {}
                for s in range(k * N, (k + 1) * N):
                    o = int(orbTE[s, t])
                    if o not in valmap:
                        continue
                    for p, c in valmap[o].items():
                        d[p] = d.get(p, 0j) + c
                sums.append(d)
            for k in range(1, m):
                diff = {}
                for p in set(sums[k]) | set(sums[0]):
                    z = sums[k].get(p, 0j) - sums[0].get(p, 0j)
                    if abs(z) > 1e-12:
                        diff[p] = z
                if diff:
                    add_complex_row(diff, f"{fam}_sum1_t{t}_k{k}")
    rows.update({"__tmp__": rows.pop("__tmp__", [])})
    # move tmp rows into family by label
    tmp = rows.pop("__tmp__", [])
    for d, lab in tmp:
        fam = lab.split("_")[0]
        rows[fam].append((d, lab))
    return rows


def rank_mod(rows, ncols, p):
    """Sparse-ish rank modulo prime p; rows list of dict col->float/int."""
    piv = {}
    r = 0
    for d in rows:
        row = {}
        for c, v in d.items():
            z = int(round(v)) % p
            if z:
                row[c] = z
        # eliminate
        while row:
            c = min(row)
            if c not in piv:
                inv = pow(row[c], p - 2, p)
                row = {k: (v * inv) % p for k, v in row.items()}
                # eliminate c from existing pivots? not needed for rank
                piv[c] = row
                r += 1
                break
            f = row[c]
            pr = piv[c]
            for k, v in pr.items():
                nv = (row.get(k, 0) - f * v) % p
                if nv:
                    row[k] = nv
                else:
                    row.pop(k, None)
    return r, piv


def main():
    t0 = time.time()
    for m in (10, 11):
        orb = CL.build_orbits(m)
        layout = CL.build_layout(m, orb)
        rows = build_sum_rows(m, orb, layout)
        stats = {}
        total_rank = 0
        for fam in ("old", "X", "E", "T"):
            rs = rows[fam]
            r, piv = rank_mod([d for d, _ in rs], layout["npar"], 2147483647)
            stats[fam] = {"n_rows": len(rs), "rank_mod": r}
            total_rank += r
            print(m, fam, len(rs), "rank", r, flush=True)
        stats["total_rank_mod"] = total_rank
        stats["npar"] = layout["npar"]
        stats["free_after"] = layout["npar"] - total_rank
        stats["time_s"] = time.time() - t0
        print(m, json.dumps(stats), flush=True)
        (OUT / f"identity_counts_m{m}.json").write_text(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()
