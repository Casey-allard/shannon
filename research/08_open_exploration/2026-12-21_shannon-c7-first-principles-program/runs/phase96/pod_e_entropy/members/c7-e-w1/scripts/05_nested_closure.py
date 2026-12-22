#!/usr/bin/env python3
"""Phase96 c7-e-w1: closure of additive products + single-column F2 mixing.

Operations on records (with Rphi R and max coordinate nonzero mass pmax):
  * atomic factor records n in {3,6,9,12,15,18,21}
  * additive block product: R=R1+R2, pmax=max(pmax1,pmax2)
  * F2 mixing with hitting A in {n21,n12} at the best coordinate of B:
        R' = R_B + R_A(0) - delta_A * pmax_B
        pmax' = max(pmax_B, max_k [(1-pmax_B) q_{A,0}[k] + pmax_B q_{A,t}[k]])
Pareto DP over (R, pmax) up to N=300; compares with Phase95 w5 DP records.
Also replays exact Decimal R for the improved lengths using exact Decimal
q-vectors / pmax values.
"""
from __future__ import annotations

import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lib96 as L

OUT = HERE.parent / "outputs"
P95_W1_OUT = L.P95_W1_OUT
P95_W5_OUT = HERE.parents[4] / "phase95" / "pod_e_entropy" / "members" / "c7-e-w5" / "outputs"

ATOMS = ["n3", "n6", "n9", "n12", "n15", "n18", "n21"]
F2A = [("n21", 21), ("n12", 12)]


def build_atoms():
    atoms = {}
    for name in ATOMS:
        n = int(name[1:])
        B = L.build_B(name, verbose=True)
        bc, allc = L.max_coordinate_pnz(B)
        atoms[n] = dict(n=n, name=name, R=float(B["R_phi"]),
                        pmax=float(bc["pnz"]), j=int(bc["j"]),
                        R2=float(B["R2"]), RJ=float(B["RJ"]),
                        Rfull=float(B["Rfull"]), Ea=float(B["Ea"]),
                        target=float(B["target"]), Cfull=float(B["Cfull"]))
    return atoms


def q_float():
    """q_A[0][k], q_A[1][k] for A=n21,n12 (coset 0 and +t)."""
    from importlib import import_module
    mod = import_module("02_nested_coord") if False else None
    q = {}
    for Aname in ("n21", "n12"):
        t = L.TSTAR[Aname]
        rows0, wt0 = coset_rows(Aname, int(L.L.encode_mod7(t[None, :] * 0)[0]))
        rows1, wt1 = coset_rows(Aname, int(L.L.encode_mod7(t[None, :])[0]))
        qq = []
        for rows, wt in ((rows0, wt0), (rows1, wt1)):
            w = L.U ** wt.astype(np.float64)
            Z = float(w.sum())
            qq.append(np.array([float(w[rows[:, k] != 0].sum() / Z)
                                for k in range(rows.shape[1])]))
        q[Aname] = qq
    return q


def coset_rows(Aname, code):
    nA = int(Aname[1:])
    if nA == 12:
        T = L.L.ternary(12)
        Tm = L.L.ternary_mod(12).astype(np.int32)
        S = (Tm @ L.M.K12_NP.T.astype(np.int32)) % 7
        cc = L.L.encode_mod7(S)
        idx = np.flatnonzero(cc == code)
        rows = T[idx]
        wt = (rows != 0).sum(axis=1).astype(np.int16)
        return rows, wt
    E = L.L.N21CosetEngine()
    return E.coset(int(code))


def H_A(A, p, q):
    v = (1.0 - p) * q[A][0] + p * q[A][1]
    return max(p, float(v.max())), int(v.argmax())


def closure(atoms, q, N=300, keep_pareto=True):
    # dp[n]: dict keyed by rounded pmax -> state with minimal R
    dp = {}
    for n, a in atoms.items():
        dp[n] = {round(a["pmax"], 14): dict(R=a["R"], pmax=a["pmax"],
                                             comp=("atom", n))}
    R_A0 = {A: float(L.scalar_coset_table(A)[0]) for A, _ in F2A}
    delta = {A: float(L.scalar_coset_table(A)[0] - L.scalar_coset_table(A)[1])
             for A, _ in F2A}
    for n in range(3, N + 1, 3):
        cand = dict(dp.get(n, {}))
        # additive combinations
        for a in range(3, n - 2, 3):
            b = n - a
            if b < 3 or a not in dp or b not in dp:
                continue
            for sa in dp[a].values():
                for sb in dp[b].values():
                    R = sa["R"] + sb["R"]
                    pm = max(sa["pmax"], sb["pmax"])
                    key = round(pm, 14)
                    if key not in cand or R < cand[key]["R"] - 1e-15:
                        cand[key] = dict(R=R, pmax=pm, comp=("add", a, b))
        # F2 mixing on a record at n-A
        for A, nA in F2A:
            m = n - nA
            if m < 3 or m not in dp:
                continue
            for sm in dp[m].values():
                pnew, argk = H_A(A, sm["pmax"], q)
                R = sm["R"] + R_A0[A] - delta[A] * sm["pmax"]
                key = round(pnew, 14)
                if key not in cand or R < cand[key]["R"] - 1e-15:
                    cand[key] = dict(R=R, pmax=pnew,
                                     comp=("f2", A, m, argk))
        # Pareto prune: sort by R ascending, keep strictly increasing pmax
        states = sorted(cand.values(), key=lambda s: (s["R"], -s["pmax"]))
        pruned = []
        best_pm = -1.0
        for s in states:
            if s["pmax"] > best_pm + 1e-13:
                pruned.append(s)
                best_pm = s["pmax"]
        dp[n] = {round(s["pmax"], 14): s for s in pruned}
    return dp


def main():
    t0 = time.time()
    getcontext().prec = 180
    atoms = build_atoms()
    q = q_float()
    print("atoms:", {n: (a["R"], a["pmax"]) for n, a in atoms.items()}, flush=True)
    # numeric checks of H fixed points
    for A, _ in F2A:
        ps = [0.254749321037, 0.386131053763, 0.453888485359, 0.481911802090,
              0.496853494591, 0.510190441133, 0.522738904]
        print(A, [(round(p, 6), round(H_A(A, p, q)[0], 9)) for p in ps], flush=True)
    dp = closure(atoms, q)
    # best R per n and comparison
    w5 = json.loads((P95_W5_OUT / "ptc_phase95_propagation_audit.json").read_text())
    cur = w5["new_DP_records"]
    rows = []
    improved = []
    for n in range(3, 301, 3):
        if n not in dp or not dp[n]:
            continue
        best = min(dp[n].values(), key=lambda s: s["R"])
        curval = float(cur[str(n)]["R_phi"]) if str(n) in cur else None
        rec = dict(n=n, R_new=best["R"], R_old=curval,
                   comp=best["comp"], pmax=best["pmax"],
                   frontier_size=len(dp[n]))
        if curval is not None:
            rec["delta_vs_old"] = curval - best["R"]
            rec["improves"] = bool(best["R"] < curval - 1e-12)
            if rec["improves"]:
                improved.append(rec)
        rows.append(rec)
    print(f"closure computed: {len(rows)} lengths, improved {len(improved)}",
          flush=True)
    for r in improved[:15]:
        print(f"  n{r['n']}: new={r['R_new']:.15f} old={r['R_old']:.15f} "
              f"delta={r['delta_vs_old']:.6e} comp={r['comp']} "
              f"pmax={r['pmax']:.9f} frontier={r['frontier_size']}", flush=True)
    # exact replay of best R for every improved length (and all lengths maybe)
    exact = replay_exact(atoms, q, dp, improved)
    out = dict(closure=rows, improved=improved, exact=exact,
               elapsed_sec=round(time.time() - t0, 2))
    (OUT / "05_nested_closure.json").write_text(json.dumps(out, indent=1))
    print("elapsed", out["elapsed_sec"], flush=True)


def replay_exact(atoms, q_float_, dp, improved):
    """Replay exact Decimal R and pmax along each best composition tree."""
    # exact atom tokens from Phase95 06_decimal_candidates.json
    dec = json.loads((P95_W1_OUT / "06_decimal_candidates.json").read_text())
    fac = dec["factor_tokens"]
    # exact u
    u1, ln1u, pi = L.L.dec_consts(200)
    # exact q vectors for A cosets
    qex = {}
    for Aname in ("n21", "n12"):
        t = L.TSTAR[Aname]
        qv = []
        for c in (0, 1):
            code = int(L.L.encode_mod7(((c * t) % 7)[None, :])[0])
            rows, wt = coset_rows(Aname, code)
            # group weights by (k, nonzero)
            nA = rows.shape[1]
            wts = [u1 ** int(w) for w in wt.tolist()]
            Z = sum(wts, Decimal(0))
            arr = np.zeros(nA)
            for k in range(nA):
                arr[k] = 1.0 if False else 0.0
            qk = []
            wt_np = wt.astype(int)
            maxw = int(wt_np.max())
            uw = [u1 ** w for w in range(maxw + 1)]
            for k in range(nA):
                mask = rows[:, k] != 0
                hist = np.bincount(wt_np[mask], minlength=maxw + 1)
                s = sum((Decimal(int(c)) * uw[w] for w, c in enumerate(hist) if c),
                        Decimal(0))
                qk.append(s / Z)
            qv.append(qk)
        qex[Aname] = qv
    # exact pmax of atoms: recompute from D coordinate weight histograms
    # exact n6 token missing from Phase95 factor tokens: compute fresh
    import lib96 as _L
    f6 = _L.M.build_factor_D("n6")
    st6 = _L.L.decimal_stats_D(f6["D"], f6["wt"], n=6, prec=200)
    fac = dict(fac)
    fac["n6"] = dict(R_phi=str(st6["R_phi"]))
    exact_atoms = {}
    for n, a in atoms.items():
        name = a["name"]
        B = L.build_B(name)
        # find exact pmax from stored float p via exact type conversion? use hist
        D, wt = B["D"], B["wt"]
        wt_np = wt.astype(int)
        maxw = int(wt_np.max())
        uw = [u1 ** w for w in range(maxw + 1)]
        histall = np.bincount(wt_np, minlength=maxw + 1)
        Z = sum((Decimal(int(c)) * uw[w] for w, c in enumerate(histall) if c),
                Decimal(0))
        best = None
        for j in range(D.shape[1]):
            col = D[:, j]
            hist = np.bincount(wt_np[col != 0], minlength=maxw + 1)
            num = sum((Decimal(int(c)) * uw[w] for w, c in enumerate(hist) if c),
                      Decimal(0))
            p = num / Z
            if best is None or p > best[0]:
                best = (p, j)
        exact_atoms[n] = dict(pmax=best[0], j=best[1],
                              R=Decimal(fac[name]["R_phi"]))
    # exact scalar tables: R_A(0), R_A(t*) from coset tokens
    ct = dec["coset_tokens"]
    R_A0_ex = {"n21": Decimal(ct["n21_0"]["R_phi"]),
               "n12": Decimal(ct["n12_0"]["R_phi"])}
    R_At_ex = {"n21": Decimal(ct["n21_t"]["R_phi"]),
               "n12": Decimal(ct["n12_t"]["R_phi"])}

    from functools import lru_cache

    @lru_cache(maxsize=None)
    def ev(n, R_float, pmax_float):
        # locate state in dp[n] matching R_float/pmax
        st = None
        for s in dp[n].values():
            if abs(s["R"] - R_float) < 1e-12 and abs(s["pmax"] - pmax_float) < 1e-12:
                st = s
                break
        assert st is not None, (n, R_float, pmax_float)
        comp = st["comp"]
        if comp[0] == "atom":
            a = exact_atoms[n]
            return a["R"], a["pmax"]
        if comp[0] == "add":
            a, b = comp[1], comp[2]
            # find states at a,b in dp corresponding
            # search pairs in dp[a],dp[b] matching R sum and pmax
            for sa in dp[a].values():
                for sb in dp[b].values():
                    if abs(sa["R"] + sb["R"] - R_float) < 1e-12 and \
                       abs(max(sa["pmax"], sb["pmax"]) - pmax_float) < 1e-12:
                        Ra, pa = ev(a, sa["R"], sa["pmax"])
                        Rb, pb = ev(b, sb["R"], sb["pmax"])
                        return Ra + Rb, max(pa, pb)
            raise RuntimeError("add replay")
        if comp[0] == "f2":
            A, m, argk = comp[1], comp[2], comp[3]
            # match pmax_new via H
            bestpair = None
            for sm in dp[m].values():
                pn = H_A(A, sm["pmax"], q_float_)[0]
                if abs(pn - pmax_float) < 1e-12:
                    # R predicted
                    d = float(R_At_ex[A] - R_A0_ex[A])
                    # float pmax vs exact: match using float R
                    if abs(sm["R"] + float(R_A0_ex[A]) + d * sm["pmax"] - R_float) < 1e-10:
                        bestpair = sm
                        break
            if bestpair is None:
                # fallback: match float R
                for sm in dp[m].values():
                    d = float(R_At_ex[A] - R_A0_ex[A])
                    if abs(sm["R"] + float(R_A0_ex[A]) + d * sm["pmax"] - R_float) < 1e-11:
                        bestpair = sm
                        break
            assert bestpair is not None, (A, m, R_float, pmax_float)
            Rm, pm = ev(m, bestpair["R"], bestpair["pmax"])
            # exact x-block pmax
            vmax = Decimal(-1)
            for k in range(len(qex[A][0])):
                vk = (Decimal(1) - pm) * qex[A][0][k] + pm * qex[A][1][k]
                if vk > vmax:
                    vmax = vk
            pnew = max(pm, vmax)
            # exact R = Rm + R_A(0) - delta_exact * pm, delta from tokens
            Re = Rm + R_A0_ex[A] - (R_A0_ex[A] - R_At_ex[A]) * pm
            return Re, pnew
        raise RuntimeError(comp)

    ex = {}
    for r in improved:
        n = r["n"]
        # recover best state
        st = min(dp[n].values(), key=lambda s: s["R"])
        try:
            Re, pe = ev(n, st["R"], st["pmax"])
            ex[str(n)] = dict(Rphi=str(Re), Rphi_float=float(Re),
                              pmax=str(pe), pmax_float=float(pe),
                              improves=bool(float(Re) < r["R_old"]))
            print(f"  exact n{n}: {str(Re)[:60]} (old delta {str(Decimal(str(r['R_old']))-Re)[:22]})",
                  flush=True)
        except Exception as e:
            ex[str(n)] = dict(error=str(e))
            print("  exact replay error", n, e, flush=True)
    return ex


if __name__ == "__main__":
    main()
