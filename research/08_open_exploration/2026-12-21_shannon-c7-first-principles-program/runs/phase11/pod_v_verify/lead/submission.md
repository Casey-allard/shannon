# c7-pod-v — Phase 11 lead submission

**Answer: NO complete proof of Theta(C7) exists in audited Phase-11 material.** Corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; ledger 37 entries, 0 solution claims.

Deliverables: `PHASE11_VERIFICATION.md`, `CLAIM_LEDGER.md/json`, `ROSTER.json`, `POD_REPORT.md/json`, `README.md`; six member dirs with README/submission/scripts/outputs.

**Headline:** Gibbs-coupling diagonal-atom CE positivity target is REFUTED for every c>0 (even c=0) at exact u1 GLOBAL minimizers: uniform p=1/7^n all n≥2 (n2 M −.086832451 c −.043416226; n3 −.590250355 c −.196750118; n4 −1.039214; n5 −1.435941→−∞), H^k direct sums (H×H n6 −.213077538; H³ n9 −.671860654; H⁴ n12 −1.182279), K⊥ n4/n5, p1⁴. CE inequality itself valid pointwise but margin negative; actual H−L positive at all these (uniform n2 1.4932965, n3 2.2399448; H×H .5880693), so NOT a counterexample to true entropy gap/weak TRMI. CE target dropped.

**True entropy gap/weak TRMI/collision/PZ remains OPEN, no certified-global counterexample:** no proof any c>0/β>0/H≥17/16L/collision/PZ/H≥2/3nln7. All 28 window candidates c>0 min .0980115451 u1 H n3; outside crystals fail. H≥H2=L+ln1/qx; exponential collision qx≤e^{-cn} sufficient missing lemma; Rényi row bound dominated; cap-aware φ_s valid but insufficient (Ψ negative uniform n≥4/H×H); quadratic insufficient; slack Δ large (uniform n2 1.580128,n3 2.830194,H×H .801147); need full offdiag row structure.

**n=2 global still OPEN:** exact rational strict-local KKT candidates m=.0911629981345412/.0922653877108960/.09325707016762995; exact p>0,residual0,positive slacks,tangent Hessian min eig .124271/.109744/.096265>0; beat m1² at s>u1. K1 gaps 8.2635e-5/3.1079e-4/4.9190e-4 (.56/.58 float,.60 exact rational prior); DNN floats disagree ~1e-6; w5/w4 rational DNN m_rat=.0908519569864053 rigorous weak all-window lower (N≥0 exact, Gram PSD, identity exact) but 1.53e-8 below θ^{-2} and ≥.000311 below .56 candidate, still weak; no global cert/no counterexample. n2 max-atom weak H≥2.401648939>L2 but <(17/16)L2 gap .14678. Bugs caught: w1 JSON residual/tangent artifacts corrected; log/report typos; root honest.

**Carried:** exact finite α(Q_H²)=21 (four independent kInfeasible runs); theta(Q)=5.216754752740535; theta-tightness OPEN; no Θ(C7) bound/corridor movement. H3 route dead; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. See `PHASE11_VERIFICATION.md`, `CLAIM_LEDGER.*`, `POD_REPORT.*`.
