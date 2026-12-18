"""05_adelic_ledger_paper_sign.py -- the ATG Thm 1.3 adelic ledger in its correct (paper) sign.

Paper functional (Simultaneous adelic comparison, Sec. 1): for integral T rank q with
nonzero Smith factors d1..dq,  H(T)=log q,  P_lam(T)=log sum_j |d_j|_p^lam
= log sum_j p^{-lam e_j}  (|d|_p = p^{-ord_p d}),  loss  H-P = log(q / sum_j p^{-lam e_j}).
Ledger:   sum_p ( H(T) - P_lam(T) )  <=  lam * log ||T||_F .
(For diag(1,p^m): loss=log(2/(1+p^{-m lam})) -- matches the paper's worked example.)

We evaluate the ledger on the integral C7/C5/G27 fitting matrices from 01.
Cross-check: for unit-SNF matrices (all d_j=1) every loss is 0 (ledger trivially holds
with large slack); non-unit SNF matrices give a strictly positive, still slack loss.
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
d = json.load(open(os.path.join(OUT, "01_smith_haemers.json")))
lams = [0.01, 0.1, 0.5, 1.0, 2.0, 10.0]
out = {}

for name, sm in d["smith"].items():
    q = sm["q"]
    nF = sm["normF"]
    hinf = math.log(nF)
    rows = {}
    for lam in lams:
        loss = 0.0
        per = {}
        for p in (2, 3, 5, 7):
            e = sm["p%d" % p]["e"]
            S = sum(p ** (-lam * x) for x in e)
            l = math.log(q) - math.log(S)
            per["p%d" % p] = l
            loss += l
        rows[str(lam)] = {"lhs_sum_loss": loss, "rhs_lam_hinf": lam * hinf,
                          "slack": lam * hinf - loss, "per_p": per,
                          "ok": loss <= lam * hinf + 1e-12}
    out[name] = {"q": q, "hinf": hinf, "ledger": rows}
    r = rows["1.0"]
    print("%-18s q=%-2d hinf=%.4f  lam=1: LHS=%.5f RHS=%.5f slack=%.4f ok=%s"
          % (name, q, hinf, r["lhs_sum_loss"], r["rhs_lam_hinf"], r["slack"], r["ok"]))
    print("   lam=10: LHS=%.5f RHS=%.5f" % (rows["10.0"]["lhs_sum_loss"], rows["10.0"]["rhs_lam_hinf"]))

# G27 I-A (unit SNF rank 7, integral, from 03) has all d_j=1 -> losses 0.
# C7 I+A loss at p=3 = log(7/(6+3^{-lam})).
# Also: the '2-place (theta, H_f^{F7})' refinement: the theorem's H is the geometric tensor
# functional log q for a placed matrix, NOT theta; no theta-instance exists.
out["note_2place"] = "Thm 1.3 gives H(T)=log q for a placed matrix; not theta. No (theta,H_f)-ledger instance exists from this theorem."
with open(os.path.join(OUT, "05_adelic_ledger_paper_sign.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("wrote 05_adelic_ledger_paper_sign.json")
