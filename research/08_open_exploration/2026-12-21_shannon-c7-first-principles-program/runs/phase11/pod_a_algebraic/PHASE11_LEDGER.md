# PHASE11_LEDGER.md — Pod A Round 11

## A. n=2 exact candidates and structure

| id | statement | status | evidence |
|---|---|---|---|
| P11-1 | s=14/25: exact KKT candidate support21 m=13190812676266797/144694809804295625=.0911629981345412; positive p (min .00332356), zero on-support residual, exact positive dual slacks; tangent Hessian min eig .124271482>0 ⇒ strict local min | **exact rational (Fraction) KKT + positivity; local** | w1 01/03; w2 n2_certificates; w4 summary |
| P11-2 | s=29/50: support20 m=60526034141811/655999347571844=.0922653877108960; min p .00465612; tangent min eig .109743941; exact dual feasible | **exact rational KKT; strict local min** | w1; w2; w4 |
| P11-3 | s=3/5: support20 m=143104/1534511=.09325707016762995; min p .00227678; tangent min eig .096264535; exact dual feasible | **exact rational KKT; strict local min** | w1; w2; w4 |
| P11-4 | u1: m2=θ^{-2}=.0908519722822266; product p1⊗p1 and nonproduct p2 tie; nonproduct support21 | **known/verified numerical/exact relation** | w1; Phase10 w2 |
| P11-5 | Symmetry orbits under (D7×D7)⋊S2 order392: each winning support orbit size98, stabilizer4; .58 and .60 same orbit, .56 distinct; supports sizes21/20/20 | **computed exact orbit classification** | w1 03_support_orbits_classification.json |
| P11-6 | No higher-order zero modes; translation-average energy .091722449 at .56 worse than candidate .091162998; weight multiplicities [1,4,4,4,4,4] at .56 (6 unique weights) | **computed/numerical** | w1; w4 summary |
| P11-7 | Multistart 260 starts×300 iters at .56/.58/.60: no lower; best .56 .09118998096 (>candidate), .58/.60 match candidates; grid .555→.09085718095(supp48), .565→.09154524957(supp22), .575→.09200014642(supp20), .59→.09277571137(supp20) | **numerical negative** | w1 02_multistart_search |

## B. Lower bounds / certification status

| id | statement | status | evidence |
|---|---|---|---|
| P11-8 | DNN lower m2: .56 .090852073974, .58 .090852205887, .60 .090851152034 | **floating SDP** | w2 Phase10; w4 |
| P11-9 | **K1 copositive SDP lower bounds:** .56 .091080363083 (gap8.2635e−5), .58 .091954596054 (gap3.1079e−4), .60 .092765173 (exact rational, gap4.9190e−4); K1 closes ~73% DNN gap at .56 | **SDP numerical (exact rational at .60); global optimum not certified** | w4 phase11_summary; README |
| P11-10 | K1 structure: rank P=6, max asymmetry P ~.085/.088, λ_min(K_T) .0100/.00589/.00250>0; M=W⊗W has 20 negative eigenvalues for s>u1 (explains DNN looseness) | **computed** | w4 summary |
| P11-11 | Coordinatewise monotonicity B&B bound f(p)≥f(l)+2(Ml)·(p−l) valid; 49D coarse boxes weak, no adaptive B&B certificate; exhaustive support exclusion not done | **negative/partial** | w4 README |
| P11-11b | w5 exact rational PSD+nonnegative certificate: m2(s)>=.0908519569864053 for all s in window (1.53e−8 below θ^{-2}; u1 bracket [.0908519569864,.0908519722822]); single add/remove/swap support search no better valid KKT; exact KKT candidates reproduced | **exact rational rigorous lower bound; global open** | w5 phase11 README/submission/outputs |
| P11-12 | n=2 global optimum equals exact candidates | **OPEN; gaps above** | — |
| P11-13 | No better local/global minimizer than candidates | **negative numeric; not proof** | w1; w4 |

## C. Entropy gap

| id | statement | status | evidence |
|---|---|---|---|
| P11-14 | **CE bound not uniformly positive (proved obstruction):** uniform p=7^{-n} at u1 is global minimizer (Fourier support {0}⊂P_n); CE RHS n1 +.3820199, n2 **−.0868324511**, n3 **−.5902503553**; hyperplane n3 +.1174559; actual H−L positive at uniform, so not gap violation | **proved/computed exact obstruction** | w3 phase11_obstruction.json |
| P11-15 | H≥H2=L_n+ln(1/q_x); exponential collision decay q_x=‖p‖²/m_n≤e^{−c n} (c>0) ⇒ H≥L_n+c n ⇒ TRMI(β=c/lnθ) ⇒ conditional Θ<θ | **proved implication; bound open** | w3 |
| P11-16 | Uniform qx: n2 .2246309, n3 .1064644; hyperplane .74525068; max-atom p_x≤m only q_x≤1 | **computed/known** | w3; Phase10 |
| P11-17 | Conditional Rényi-2 row bound H(Y|X)≥−ln(B/m²), B=Σp_xp_y²M_xy²; B≤m||p||² ⇒ bound dominated by H2 gap; numerics uniform n3 R2 2.1108 vs H2 2.2399, hyperplane .08125 vs .29403 | **proved domination/numerical** | w3 |
| P11-18 | Rényi α family gives only bounds ≤L_n; α→∞ max p_x≤m | **proved obstruction** | w3; Phase10 |
| P11-19 | No proof of any positive uniform c/β or H≥(17/16)L_n; no counterexample H≥L_n+c n | **open/no counterexample** | w3; w1/w4/w5 |
| P11-20 | u1-face norm floor ||p||²≤7^{-2n/3}, all-n/s>u1 proof, n≥2 global certification | **open** | carried |

## D. Verification (w5)

| id | statement | status | evidence |
|---|---|---|---|
| P11-21 | w5 independent certification/verification of n=2 exact candidates, dual feasibility, tangent, K1 etc | **receipts in agents/c7-a-w5/outputs/** | w5 n2_certify.log, README/submission |
| P11-22 | Corridor unchanged; no finite-level Θ claim | **held** | all |

## E. Conclusion

n=2: exact rational KKT candidates certified strict local minima and dual
feasible; K1 copositive lower bounds reduce DNN gaps substantially
(remaining 8.26e−5, 3.11e−4, 4.92e−4; exact rational K1 at .60); no better
minimizer found; global optimality still open. Entropy: CE bound refuted as
uniform mechanism by uniform u1 minimizers; positive linear gap reduces to
exponential collision decay q_x≤e^{−c n}, still open. No positive uniform
beta/c proved; no counterexample. Corridor unchanged.
