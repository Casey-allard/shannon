#!/usr/bin/env python3
"""p98r-w2: exact restricted coset recursion for pure F2[n21] towers.

For chain C_m = F2[n21](...F2[n21](atom n21)...) with m outer n21 steps
(n=21(m+1)), all block syndromes outside {0,+-t*} have Rphi penalty >0.055
(huge vs delta ~6e-4), so the global min over the full coset space is attained
with each block syndrome a_i*t*, a_i in {0,1,6}.  We compute EXACTLY over that
3^(m+1) restricted set:
  R_C(a_m,...,a_0), interface coordinate value distributions, min drop delta_m,
  q-vectors of coset 0 and min coset, fixed point p*_m, and gamma_m.
Also confirms R_C(0) against Phase97 DP records for multiples of 21.
"""
from __future__ import annotations
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
P97 = HERE.parents[4] / "phase97" / "pod_e_entropy" / "members" / "c7-e-w1" / "scripts"
sys.path.insert(0, str(P97))
import lib96 as L

M = L.M; L94 = L.L; U = float(L.U)
OUT = HERE.parent / "resume_outputs"
P95OUT = L.P95_W1_OUT
TA = L.TSTAR["n21"]
K21 = L94.K21_NP.astype(np.int64)
TSTAR_CODE = int(L94.encode_mod7(TA[None, :])[0])


def n21_coset_tables():
    R21 = np.load(P95OUT / "spectrum_n21_Rphi.npy").astype(np.float64)
    E = L94.N21CosetEngine()
    tab = np.zeros(7)
    pval = {}  # pval[c][l] = (p_neg,p_zero,p_pos) maybe dict v->prob
    qvec = {}
    stats_check = {}
    for c in range(7):
        code = 0 if c == 0 else int(L94.encode_mod7(((c * TA) % 7)[None, :])[0])
        tab[c] = float(R21[code])
        rows, wts = E.coset(code)
        w = U ** wts.astype(np.float64)
        Z = float(w.sum())
        pv = np.zeros((21, 3))  # columns: v=-1,0,+1
        for vi, v in enumerate((-1, 0, 1)):
            pv[:, vi] = [float(w[rows[:, l] == v].sum() / Z) for l in range(21)]
        pval[c] = pv
        qvec[c] = 1.0 - pv[:, 1]
        st = L94.stats_D(rows, wts, n=21)
        stats_check[str(c)] = dict(R_engine=float(st["R_phi"]), diff=float(st["R_phi"] - tab[c]),
                                   size=int(len(rows)))
    return tab, pval, qvec, stats_check


def main():
    t0 = time.time()
    tab, pval, qvec, checks = n21_coset_tables()
    print("n21 scalar table", np.round(tab, 9), flush=True)
    print("engine coset checks", {k: v["diff"] for k, v in checks.items()}, flush=True)

    # load phase97 DP R for multiples of 21
    dp = json.loads((P97.parents[1] / "c7-e-w2" / "outputs" / "01_dp_extend.json").read_text())
    Rdp = {int(r["n"]): float(r["R_phi_float"]) for r in dp["rows"]}

    gamma21 = 0.04507545880914533
    res = {"n21_tab": tab.tolist(), "n21_coset_checks": checks,
           "levels": [], "gamma21_ref": gamma21}
    MAXM = 8

    # level structure: states keyed by tuple (a_k,...,a_0)
    # each state stores R, interface value-prob vector (for v=-1,0,1) of best coord,
    # and per-block coordinate marginals q[block][local].
    states = {}
    for a0 in (0, 1, 6):
        key = (a0,)
        # interface coord of atom is local 10; value probs pval[a0][10]
        iv = pval[a0][10].copy()  # columns -1,0,+1
        # marginals: block0 local l -> qvec[a0][l]
        states[key] = dict(R=float(tab[a0]), iface=iv, q=[qvec[a0].copy()])
        # R must equal tab[a0]

    for m in range(0, MAXM + 1):
        # states currently represent C_m (m outer steps), n=21*(m+1)
        n = 21 * (m + 1)
        keys = list(states.keys())
        Rvals = np.array([states[k]["R"] for k in keys])
        imin = int(np.argmin(Rvals))
        kmin = keys[imin]
        R0 = states[(0,) * (m + 1)]["R"]
        delta = R0 - float(Rvals[imin])
        # q0 and qt
        q0 = np.concatenate(states[(0,) * (m + 1)]["q"])
        qt = np.concatenate(states[kmin]["q"])
        cand = np.where(qt > q0, q0 / (1.0 - (qt - q0)), q0)
        kstar = int(np.argmax(cand))
        pstar = float(cand[kstar])
        lam = float(qt[kstar] - q0[kstar])
        gamma = (R0 - delta * pstar) / n
        rec = dict(m=m, n=n, R0=float(R0),
                   R_dp=Rdp.get(n), diff_dp=None if n not in Rdp else float(R0 - Rdp[n]),
                   min_R=float(Rvals[imin]), delta=float(delta),
                   argmin=list(kmin), second_min=float(np.sort(Rvals)[1]) if len(Rvals) > 1 else None,
                   pstar=pstar, kstar=kstar, lambda_=lam, gamma=float(gamma),
                   gamma_minus_gamma21=float(gamma - gamma21),
                   beats_gamma21=bool(gamma < gamma21 - 1e-15),
                   n_below_baseline=int((Rvals < R0 - 1e-13).sum()))
        res["levels"].append(rec)
        print(f"m={m} n={n}: R0={R0:.15f} dpdiff={rec['diff_dp']} delta={delta:.12g} "
              f"argmin={kmin} p*={pstar:.15f} gamma={gamma:.15f} "
              f"beats={rec['beats_gamma21']}", flush=True)
        if m == MAXM:
            break
        # build C_{m+1}: new step a_{m+1} in (-1,0,1), interface coord j_m
        # is local 13 of newest block for m>=1, or local 10 for m=0 atom.
        newstates = {}
        for a_new in (0, 1, 6):
            for k in keys:
                st = states[k]
                iv = st["iface"]  # probs for v=-1,0,+1 of interface coordinate j_m
                # E[tab[(a_new+v) mod7]]
                vvals = np.array([-1, 0, 1])
                Rnew = st["R"] + float(sum(iv[vi] * tab[(a_new + vvals[vi]) % 7] for vi in range(3)))
                # new block (block m+1) coset s = (a_new + v) mod 7 of n21
                # its coords marginals = mixture pv[a_new+v]
                qnewblock = np.zeros(21)
                iface_new = np.zeros(3)
                for vi in range(3):
                    pv = iv[vi]
                    if pv == 0.0:
                        continue
                    c = (a_new + vvals[vi]) % 7
                    qnewblock += pv * qvec[c]
                    iface_new += pv * pval[c][13]
                key2 = (a_new,) + k
                newstates[key2] = dict(R=Rnew, iface=iface_new,
                                       q=st["q"] + [qnewblock])
        states = newstates

    out = res
    (OUT / "03_chain_depth.json").write_text(json.dumps(out, indent=1))
    print("elapsed", round(time.time() - t0, 2), "saved")


if __name__ == "__main__":
    main()
