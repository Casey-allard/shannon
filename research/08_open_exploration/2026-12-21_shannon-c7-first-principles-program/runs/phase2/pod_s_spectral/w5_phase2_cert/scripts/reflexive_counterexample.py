#!/usr/bin/env python3
"""w5 Phase-2 falsification of the reflexive-monomial LP candidates on DISCONNECTED graphs.

The LP candidates f(G)=prod_F t(F,G^refl)^{e_F} from lead/w2 were constrained on a
testbed of connected graphs plus edgeless graphs.  Validity f(G)>=alpha(G) must
hold on ALL graphs, in particular disconnected ones.  We evaluate the reported
candidates on small disconnected graphs with exact rational densities t and our
own exact hom-counting (no use of w2's hom_reflexive for the counts; only the
list of F graph definitions is obtained from the w2 library as input data).

Counterexamples found (values depend slightly on which optimal LP minimizer is
reported; the script evaluates the exponents read at run time):
  * w2 extended_LP e:    G=K2 union K1 union K1 (n=4, alpha=3) fails by >2
                          G=P3 union K1 (n=4, alpha=3) fails by >0.8
  * w2 ext+Theta_lo e:   same graphs fail
  * lead (9-F) LP e:     G=K3 union K1 (alpha=2) fails; P3 union K1 fails
The huge margins make this robust to LP float64 noise.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/reflexive_counterexample.py
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
POD = os.path.normpath(os.path.join(HERE, "..", ".."))
W2_SCRIPTS = os.path.join(POD, "w2_closure_hypotheses", "scripts")
if HERE not in sys.path:
    sys.path.insert(0, HERE)


def union(A, B):
    n, m = A.shape[0], B.shape[0]
    C = np.zeros((n + m, n + m), dtype=np.int64)
    C[:n, :n] = A
    C[n:, n:] = B
    return C


def hom_count_own(F, G, loops=True):
    """Exact hom(F, target) by backtracking; target reflexive if loops=True."""
    nF, nH = F.shape[0], G.shape[0]
    adjF = [int(sum((1 << j) for j in range(nF) if F[i, j])) for i in range(nF)]
    adjH = []
    for i in range(nH):
        mask = 0
        for j in range(nH):
            if G[i, j] or (loops and i == j):
                mask |= 1 << j
        adjH.append(mask)
    order = sorted(range(nF), key=lambda v: -bin(adjF[v]).count("1"))
    assign = [-1] * nF
    count = 0

    def bt(pos):
        nonlocal count
        if pos == nF:
            count += 1
            return
        v = order[pos]
        cand = (1 << nH) - 1
        for u in range(nF):
            if assign[u] >= 0 and (adjF[v] >> u) & 1:
                cand &= adjH[assign[u]]
                if cand == 0:
                    return
        q = cand
        while q:
            lsb = q & -q
            w = lsb.bit_length() - 1
            q ^= lsb
            assign[v] = w
            bt(pos + 1)
            assign[v] = -1

    bt(0)
    return count


def density_own(F, G):
    n = G.shape[0]
    h = hom_count_own(F, G, loops=True)
    return Fraction(h, n ** F.shape[0]), h


def main():
    # Import only the graph definitions of F (input data) from the read-only w2 lib.
    if W2_SCRIPTS not in sys.path:
        sys.path.insert(0, W2_SCRIPTS)
    import reflexive_lib as RL  # noqa: E402

    Fset38 = RL.connected_up_to5() + [RL.cycle(6), RL.cycle(7), RL.cycle(8),
                                      RL.cycle(9), RL.path(6), RL.path(7), RL.path(8)]
    leadFset = [
        RL.complete(2), RL.path(3), RL.complete(3), RL.path(4),
        np.array([[0, 1, 1, 1], [1, 0, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0]], dtype=int),
        RL.cycle(4), RL.path(5), RL.cycle(5),
        np.array([[0, 1, 1, 1, 1], [1, 0, 0, 0, 0], [1, 0, 0, 0, 0],
                  [1, 0, 0, 0, 0], [1, 0, 0, 0, 0]], dtype=int),
    ]
    # counterexample graphs (exact componentwise alpha)
    graphs = {
        "K3_union_K1": (union(RL.complete(3), RL.edgeless(1)), 2,
                        "alpha(K3)+alpha(K1)=1+1=2"),
        "K2_union_K1_union_K1": (union(RL.complete(2), RL.edgeless(2)), 3,
                                 "alpha(K2)+2*alpha(K1)=1+1+1=3"),
        "P3_union_K1": (union(RL.path(3), RL.edgeless(1)), 3,
                        "alpha(P3)+alpha(K1)=2+1=3"),
    }
    with open(os.path.join(POD, "w2_closure_hypotheses", "outputs",
                           "01_reflexive_monomials.json")) as fh:
        w2 = json.load(fh)
    with open(os.path.join(POD, "lead", "outputs", "reflexive_monomial_lp.json")) as fh:
        lead = json.load(fh)
    candidates = {
        "w2_extended_LP": (w2["extended_LP"]["e"], Fset38),
        "w2_extended_Theta_lo": (w2["extended_LP_with_Theta_lo"]["e"], Fset38),
        "lead_9F_LP": (lead["e"], leadFset),
    }
    out = {"candidates": {}, "density_cache": {}}
    # compute exact densities for each graph/F once
    dens = {}
    for gname, (G, alpha, alpha_note) in graphs.items():
        dens[gname] = {}
        for idx, F in enumerate(Fset38):
            tval, h = density_own(F, G)
            dens[gname][idx] = (tval, h)
    # lead Fset: all are in Fset38? compute separately
    dens_lead = {}
    for gname, (G, alpha, alpha_note) in graphs.items():
        dens_lead[gname] = {}
        for idx, F in enumerate(leadFset):
            tval, h = density_own(F, G)
            dens_lead[gname][idx] = (tval, h)

    for cname, (e, Fs) in candidates.items():
        is_lead = cname == "lead_9F_LP"
        rec = {"n_F": len(e), "graphs": {}}
        for gname, (G, alpha, alpha_note) in graphs.items():
            dmap = dens_lead[gname] if is_lead else dens[gname]
            logf = 0.0
            exact_t = {}
            for idx, ei in enumerate(e):
                if abs(ei) < 1e-14:
                    continue
                tval, h = dmap[idx]
                logf += float(ei) * math.log(float(tval))
                exact_t[str(idx)] = {"t": str(tval), "hom": h}
            fval = math.exp(logf)
            rec["graphs"][gname] = {
                "n": int(G.shape[0]), "alpha": alpha, "alpha_certificate": alpha_note,
                "f_value": fval, "log_f": logf, "margin": fval - alpha,
                "violates_validity": fval < alpha - 1e-9,
                "exact_t_used": exact_t,
            }
        out["candidates"][cname] = rec
    out["robustness"] = {
        "max_abs_exponent": max(max(abs(x) for x in c[0]) for c in candidates.values()),
        "note": "violations have margins >=0.109 (w2 ext, K3+K1) up to 2.71 (K2+K1+K1); "
                "LP exponents are float64 (~1e-12 noise), so the violations are robust.",
    }
    out["pass"] = all(
        any(v["violates_validity"] for v in rec["graphs"].values())
        for rec in out["candidates"].values())
    with open(os.path.join(OUT_ROOT, "reflexive_counterexample.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("reflexive_counterexample PASS" if out["pass"] else "FAIL")
    for cname, rec in out["candidates"].items():
        print(cname, {g: (round(v["f_value"], 6), v["alpha"], round(v["margin"], 6))
                      for g, v in rec["graphs"].items()})
    return 0 if out["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
