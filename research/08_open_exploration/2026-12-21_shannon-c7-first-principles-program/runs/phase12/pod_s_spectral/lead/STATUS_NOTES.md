# Phase 12 lead notes — m=4 theta-tight quotient graphs

Pod `c7-pod-s`, task-105, tree-6be26c8968d658d3. Read WILDCARD_IDEAS.

## Lines/graphs
D4={0,±1}^4. Projective lines in F7^4:400; H∩D4={0}:360; signed-perm orbits8:
(0,0,1,2)24,(0,1,1,2)48,(0,1,1,3)48,(0,1,2,3)32,(1,1,1,2)32,(1,1,1,3)32,
(1,1,2,2)48,(1,1,2,3)96. π not injective on D4 generally; Q_H=Cay(F7^4/H,S),
S=π(D4\{0}) distinct; degrees62,68,74,80,72,78,76,80; edges10633,11662,12691,
13720,12348,13377,13034,13720; all simple/symmetric/connected343v. Inertia
distinct (29,314),(115,228),(125,218),(117,226),(123,220),(129,214),(119,224),
(113,230) ⇒ no two isomorphic. Spectrum λ_k=Σ_{s∈S}ω^{k·s}; matches.

## Theta correction
θ target=θ(C7)^4/7=17.307456172184565.
SIX θ-tight reps: (0,1,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)
all θ=17.3074561721845. FIVE θ′-tight = same excluding (0,1,1,2) (its
θ′=17.180196128). Non-tight θ: (0,0,1,2)=11.006915699 (=θ²),
(0,1,1,3)=16.576864043 (θ′=15.367024989). Memo's "five theta-tight" is θ′
count; lead initial 17.180196128/15.367024989 were θ′ values due theta/theta′
mix and asymmetric LP missing sin constraints; corrected in w1/w2/w5.
θ LP HiGHS optimal gaps≤3.2e-13, primal X certs; numerical not exact algebraic.
θ(Q_H²)=θ(Q_H)²=299.548039152.

## Equality implication (verified w1,w2,w4,w5)
α^H(C7^{4n})=7^nα(Q_H^n) for H∩D4={0} even without injectivity (preimage of
independent set independent; H^n-invariant independent descends). Hence
Θ(C7)^4≥7Θ(Q_H), Θ(Q_H)≤Θ(C7)^4/7≤θ^4/7=θ(Q_H). If ANY ONE of six θ-tight
Q_H has Θ(Q_H)=θ(Q_H), then Θ(C7)=θ. Contrapositive Θ(C7)<θ ⇒ all six
Θ(Q_H)<θ(Q_H). Sufficient not necessary; non-tight reps can't force equality.

## Alpha/structure
Explicit independent witnesses: F0112 14,A0123 14,B1112 15,C1113 15,D1122 14,
E1123 15. θ upper α≤17. α∈[14,17] for0112,0123,1122; [15,17] for1112,1113,1123.
MILP60s A incumbent14 dual19; B incumbent15 dual19; no exact. No indep≥16.
Clique/chromatic/association rank open; inertia/Hoffman weak. α(Q²)≤299;
product baseline196/225; no new Q² construction; ≥260 beats certified C7
checkpoint via quotient, ≥290 sqrt≥17.0294, ≥300 contradicts θ.
m3 Q_H:49v deg26 θ=θ³/7=5.21675475274 α=4.

## w5 audit
computation pass True; overall pass False for memo five vs six theta; flags
lead error/degree/B4 family.

## Open
Theta-tightness Θ(Q_H)=θ(Q_H) for one of six; exact α; α(Q²) lower; structure;
exact algebraic theta; corridor unchanged; no finite-only C7 claim.
