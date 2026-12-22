# Pod S — Phase 35 BLOCKER (task-174, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: extract all conditional supports S_i(u), collisions at
n9 shear; test sharp support-type envelopes; compare n12/n15 products and
look for new types; assess finite-state/KKT support-stratification route. No
finite-only Θ claim.

## VERIFIED RESULTS

1. **n9 baseline nodes/supports (w1,w5):** K9 rows [[4,5,0,2,5,1,1,0,0],
   [5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]], D39; trie differences
   D⊂{0,±1}^9; **185 nodes**, per-level counts [1,3,7,11,23,23,39,39,39];
   masses sum1 each level; supports size≤3 subset of {0,1,6} relative.
   Normalized types: singleton{0}:156 nodes total mass4.200412080;
   adjacent_pair{0,1}~{−1,0}:12 nodes mass.616243729; gap2_pair{−1,1}~{0,2}:
   8 nodes mass.371690065; contiguous_triple{−1,0,1}:9 nodes mass3.811654127.
   Per-level/type masses,C,meanY table in PHASE35_RESULTS.md §1; full node
   table w1 outputs/01_support_nodes.json. Σμ1.6558385738039127,
   Σ−lnEC1.6287252449370775, Σgaps.0271133288668353, RJ−.020822570099730,
   R2.006290758767103. **C is constant within each of 20 (level,type)
   groups (w5 zero violations), conditional variance0, sorted probability
   pattern identical within type; even unmerged exact subsets C spread0.**
2. **Sharp support-type envelope at n9 (w2,w5):** barG_T_i=μ_i+lnΣ_T a_T
   exp(G2(μ_T,v_T;ln|T|)−μ_T). Since each type class has v_T=0,C constant,
   G2=0 and exact law is point mass: **ΣbarG_type=.027113328866836095 equals
   actual gap .027113328866836428 to3.3e−16; RJ+ΣbarG_type=
   .006290758767103888 equals R2 .006290758767103055 to8.3e−16; c_type=
   .000698973196344876≈c0 .000698973196344784.** Size envelope
   ΣbarG_size=.027110716433221993,RJ+Σ=.006288146333489786>0; residual
  2.612433614e−6 entirely level i3/index4 size2 mixing s2_d1 mass.299345
   C.780326806 and s2_d2 mass.164649 C.795573430 (size2 μ.241175972,
   v8.57202187e−5,G2=3.70729993e−5). w5 discrepancy: w2 "certifies" wording
   — type-envelope exactness is a tautological identity E[e^{−Y}]=e^{−μ}
   within each pure conditional class at finite n9, not a new inequality or
   rigorous/interval certificate. Numeric double precision only.
3. **Products n12/n15/n18/new types (w4,w5):** conditional symbols subset
   {x_i−1,x_i,x_i+1}; only four normalized shapes possible; **no new type in
   any tested product/order; distance3 size2 impossible.** Six crystals n9,
   n18 n9bestR2², n12 K*⊕K*, n12 K*⊕K* order-min, n15 n6bestR2⊕n9bestR2,
   n15+line: only s1,s2_d1,s2_d2,s3. Type envelope equals actual gap
   numerically ≤1e−12 for all; RJ+barG_type=R2>0. Size envelope residual:
   n9 2.612e−6,n18 5.225e−6,n15 2.612e−6,K* zero. Table values: n9 gap
   .027113328867; n18 n9bestR2² gap.054226657734,R2.012581517534,RJ−.041645;
   n12 K*⊕K* gap.102290455869,R2.061494215950,RJ−.040796; order-min
   gap.038556100538,R2.043910864451,RJ+.005355; n15 gap.060637676436,
   R2.028246190993,RJ−.032391; n15+line width18 gap same,R2.109497402081,
   RJ+.048860. barG_type closes gaps in all tested products; no new-type
   loss because none exist.
4. **Finite-state/KKT assessment (w3):** four centered support shapes, but
   state needs normalized probability vector/sibling weight ratios; same
   support pattern can have different C/probabilities across levels/crystals.
   Weight states are integer polynomials in u1 degree≤suffix, finite for
   fixed n (huge) but unbounded across n; products make states multiply;
   15+3 shears have7^10 distinct φ-dependent states. Known supports sizes
   range5–7^12. KKT faces indexed by active zero coordinates, up to2^{7^n}
   strata; observed supports5..7^12; KKT active sets do not fix conditional
   probabilities/C (same support type can be deterministic C=1,gap0 or
   uniform3 C=1/3,gap ln3; baseline distinct C); local KKT cannot globally
   bound masses/moments/target/RJ. **Finite-state/KKT support-stratification
   alone is a barrier, not an all-n proof.** Fixed-n canonicalized state DP
   could at best certify one n; universal route needs small state
   inequalities valid for all reachable weight polynomials; none known.
   G3/barG/higher-moment envelopes crystal-specific; deterministic size1
   zero gap; products/shears/coupled states; no all-n certificate.

## REMAINING BLOCKERS

### B1. Type envelope is exact numerically but tautological/crystal-specific
Within each pure type C constant/v0, so type envelope reduces to exact
conditional law; it recovers R2/c0 at n9 numerically, but supplies no new
inequality or uniform bound; not rational/interval certified (Phase33 G3
interval cert separate). n9 R2 near-cancellation RJ−.020823+gap.027113.

### B2. No finite-state/KKT all-n proof
Four support shapes only, but probability vectors/C vary; state space grows
exponentially with n and changes under products/shears; KKT strata exponential
and do not determine probabilities. No finite automaton or finite set of
state inequalities proved; deterministic branches zero gap; repeated products
can have tiny per-level gap; all-n positivity R2/Rphi unproved.

### B3. New types absent in tested products only; not exhaustive
w4 tested six known product/order crystals; only same four types; no
exhaustive all K/n; support shapes are mathematically four given d_i∈{−1,0,1},
so normalized shape set is universal, but probability-pattern types may
proliferate with n/crystal; type envelope exactness could fail in crystals
with mixed C within a type (not observed). No all-crystal verification.

### B4. Numeric only/no counterexample
All double precision; w5 final audit pass true,audit_complete true; only
discrepancy w2 "certifies" wording; no exact/interval cert; no all-n proof;
R2/Rphi positive at all tested; no R2≤0; no finite-only Θ claim; corridor
unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954.

## Single most important blocker
> **At n9 all185 conditional nodes fall into four normalized support types
> and within each pure (level,type) C is constant/v0; type-conditioned
> envelope closes size residual2.612e−6 to3.3e−16 and recovers R2/c0
> numerically (tautological, not a new inequality). Products n12/n15/n18
> show only same four types; no new types. Finite-state/KKT route: state
> needs probability ratios and grows with n; KKT strata exponential and do
> not fix probabilities — no all-n proof. Numeric only; no counterexample;
> no finite-only Θ claim.**
