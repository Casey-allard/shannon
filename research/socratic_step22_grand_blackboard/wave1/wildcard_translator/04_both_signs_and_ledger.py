"""04_both_signs_and_ledger.py -- reconcile the two readings of the Smith valuation weight.

Reading A (brief literal):  phi_lam(M) = log sum_j |d_j|_p^{-lam} = log sum_j p^{lam e_j}
      (weights INCREASE with e; x=p^{lam}>1).
Reading B (the paper's P_lam; 'interpolates rank_Q to rank_Fp'):
      P_lam(M) = log sum_j |d_j|_p^{lam} = log sum_j p^{-lam e_j}
      (weights DECREASE with e; x=p^{-lam} in (0,1]).
      At lam->0: P -> log q = H(T) (rank);  at lam->inf: P -> log rank_{F_p}(T).
      This is exactly Theorem alpha-1's beta(A) = inf_{0<x<=1} x^{-k} sum_i x^{e_i}
      once a diagonal valuation k is allowed: beta_k(A) = inf_{0<x<=1} x^{-k} sum_i x^{e_i}.
Both readings are multiplicative on Smith forms (elementary divisors add under tensor
product).  This script tabulates both, plus the beta-normalised values, from the SNFs
already computed in results/01_smith_haemers.json.
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
d = json.load(open(os.path.join(OUT, "01_smith_haemers.json")))

lams = ["0.01", "0.1", "0.5", "1.0", "2.0", "10.0"]
out = {"lams": lams, "mats": {}}

for name, sm in d["smith"].items():
    q = sm["q"]
    row = {"q": q, "by_p": {}}
    for p in (2, 3, 5, 7):
        e = sm["p%d" % p]["e"]
        k = 0  # all matrices here have unit diagonal or k handled separately below
        A = {}
        for lam in lams:
            L = float(lam)
            A[lam] = {
                "readingA_sum_p^le": sum(p ** (L * x) for x in e),
                "readingB_sum_p^-le": sum(p ** (-L * x) for x in e),
            }
        beta = min(sum(p ** (-L * x) for x in e) for L in (0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 40.0))
        row["by_p"]["p%d" % p] = {"e": e, "scans": A, "beta_k0_min_over_lams": beta}
    out["mats"][name] = row
    print(name, "q=", q)
    for p in (2, 3, 5, 7):
        r = row["by_p"]["p%d" % p]
        print("  p=%d e=%s  A(lam=1)=%.4g  B(lam=1)=%.4g  B(lam=10)=%.4g  beta=%.4g"
              % (p, r["e"], r["scans"]["1.0"]["readingA_sum_p^le"], r["scans"]["1.0"]["readingB_sum_p^-le"],
                 r["scans"]["10.0"]["readingB_sum_p^-le"], r["beta_k0_min_over_lams"]))

# diagonal-valuation normalised matrix: G27 3(I-A) has diagonal valuation k=1.
# (data: e all 1 at p=3, all 0 else). beta=7 for every lambda.
out["G27_3I_minus_3A_note"] = "diag valuation k=1; beta = x^{-1} sum x^{e} = 7*3^{lam-1}*3^{-lam} ... = 7 for x=1/3; all p: beta=7"
# C5 one-copy p-adic Schatten bound can be < fractional Haemers (round8_arith): cite only.

with open(os.path.join(OUT, "04_both_signs_and_ledger.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print("wrote 04_both_signs_and_ledger.json")
