# Pod S — Phase 12 LEDGER (task-105, tree-6be26c8968d658d3)

Statuses: PROVED, VERIFIED, NUMERICAL, CORRECTED, OPEN. All writes under
`runs/phase12/pod_s_spectral/`.

| # | Item | Status | Evidence / reason |
| --- | --- | --- | --- |
| Z1 | Projective lines/orbits | VERIFIED (lead,w1,w2,w5) | 400 projective lines; 360 with H∩D4={0}, D4={0,±1}^4; 8 signed-perm orbits reps/sizes (0012)24,(0112)48,(0113)48,(0123)32,(1112)32,(1113)32,(1122)48,(1123)96. |
| Z2 | Quotient graph construction | VERIFIED | Q_H=Cay(F7^4/H,S), S=π(D4\{0}) distinct cosets; π not injective generally; degrees62,68,74,80,72,78,76,80; edges10633,11662,12691,13720,12348,13377,13034,13720; all simple/symmetric/connected 343v. |
| Z3 | Spectrum/inertia/nonisomorphism | VERIFIED | λ_k=Σ_{s∈S}ω^{k·s} over distinct S, k∈H^⊥; matches eigvalsh ≤2e-13; inertia all distinct (29,314),(115,228),(125,218),(117,226),(123,220),(129,214),(119,224),(113,230) ⇒ no two reps isomorphic; full rank. |
| Z4 | **θ-tight count: SIX; θ′-tight: FIVE** | **VERIFIED; MEMO/LEAD CORRECTED** | θ target17.307456172184565. Six θ-tight reps 0112,0123,1112,1113,1122,1123 all θ=17.3074561721845 (Delsarte LP HiGHS optimal, primal/dual checks, gaps≤3.2e-13; numerical not exact algebraic). Five θ′-tight = same excluding0112 (its θ′=17.180196128). Non-tight both:0012 θ=11.006915699(=θ²),0113 θ=16.576864043, θ′=15.367024989. Memo's "five theta-tight" is θ′ count. Lead early values17.180196128/15.367024989 were θ′ not θ (asymmetric LP missing sin constraints); degree80 assumption false. |
| Z5 | **Equality implication** | **PROVED** (w1,w2,w4,w5) | α^H(C7^{4n})=7^nα(Q_H^n) for H∩D4={0} even without injectivity (preimage of independent set independent; H^n-invariant independent descends). Hence Θ(C7)^4≥7Θ(Q_H) and Θ(Q_H)≤Θ(C7)^4/7≤θ^4/7=θ(Q_H) for θ-tight H. If any one of six Θ(Q_H)=θ(Q_H) ⇒ Θ(C7)=θ(C7). Contrapositive Θ(C7)<θ ⇒ all six Θ(Q_H)<θ(Q_H). Sufficient not necessary. |
| Z6 | α(Q_H) lower bounds | VERIFIED witnesses (w3,w4) | F0112≥14,A0123≥14,B1112≥15,C1113≥15,D1122≥14,E1123≥15; explicit independent npy verified. θ upper α≤floor17. So α∈[14,17] for0112,0123,1122; [15,17] for1112,1113,1123. Exact α OPEN. |
| Z7 | α MILP | NUMERICAL time-limited | HiGHS60s/repl: A0123 status1 incumbent14 dual19 gap.3571; B1112 status1 incumbent15 dual19 gap.2667; supports verified. C,D,E not completed; F not run. No optimal cert; no independent set≥16 found. |
| Z8 | Clique/chromatic structure | OPEN/partial | full rank spectra/dims; inertia/Hoffman weak (53–129 vs θ17); clique number/chromatic/fractional clique cover exact not computed; fractional cover343/α∈[20.18,343/L]; χ≥21. Aut order beyond translations not computed; association scheme rank not computed. |
| Z9 | α(Q_H²)/theta-tightness | OPEN | θ(Q_H²)=θ(Q_H)²=299.548039152 ⇒ α≤299; product baseline196/225; no new Q² construction/independent set computed; ≥260 beats certified C7 lower via quotient; ≥290 sqrt≥17.0294; ≥300 contradicts θ. |
| Z10 | m=3 calibration | VERIFIED (w1,w2) | H=span(1,2,3), 49v degree26 (π injective), θ=5.21675475274=θ^3/7, α=4. |
| Z11 | B4 family check | VERIFIED diagnostic | B4={0,±1,±2}^4 gives128 lines/2 orbits [(0123),(1123)], not intended; memo D4={0,±1}^4 family is360/8 orbits. |
| Z12 | w5 audit | COMPUTATION PASS; overall pass FALSE | primal/dual LP cross-check, degrees/spectra, six vs five, equality; pass false until memo corrected. Flags lead bug theta/theta′ mix+missing sin; degree80 false. |
| Z13 | No Θ(C7) claim | VERIFIED | corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; equality implication conditional only; alpha/theta bounds finite only. |

## One-line Phase-12 outcome
360 admissible lines/8 orbits; simple quotients degrees62–80; **SIX θ-tight**
(θ=θ^4/7=17.30745617218), FIVE θ′-tight; memo five is θ′ count. Equality
implication Θ(Q_H)=θ(Q_H) for any one of six ⇒ Θ(C7)=θ(C7) proved via coset
lift without injectivity. α only [14,17]/[15,17]; α(Q²)≤299; theta-tightness
OPEN. Corridor unchanged.
