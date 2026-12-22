# Pod S — PHASE 35 RESULTS (task-174, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase35/pod_s_spectral/`. **Status:** Phase-35 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** extract all conditional supports S_i(u), collisions at n9 shear;
test sharp support-type envelopes; compare n12/n15 products and look for new
types; assess finite-state/KKT support-stratification route.

**VERDICT:** Conditional support types at the n9 R2 shear are **only four**
(normalized under translation/negation): singleton {0}, adjacent pair
{0,1}, gap-2 pair {−1,1}, contiguous triple {−1,0,1}. The full trie has **185
nodes** with counts [1,3,7,11,23,23,39,39,39]; raw relative supports are
subsets of {0,1,6} ({0,1,6},{0,1},{0,6},{1,6},{0},{1},{6}). **Within every
(level,support-type) group, C is constant, conditional variance is 0, and the
sorted probability pattern is identical; therefore the sharp
support-type-conditioned envelope closes the size-envelope residual exactly
numerically:** size envelope ΣbarG_size=.027110716433221993
(RJ+Σ=.006288146333489786>0), residual2.6124336e−6 from level index3
support-size2 mixing types (0,1) C=.780326806426 and (1,6) C=.795573430068;
type envelope **ΣbarG_type=.027113328866836095 equals actual gap
.027113328866836428 to 3.3e−16; RJ+ΣbarG_type=.006290758767103888 equals
baseline R2=.006290758767103055 to 8.3e−16; c_type=
.000698973196344876≈c0=.000698973196344784**. This is a numerical identity at
n9, not a rational/interval certificate; no finite-only Θ claim.
**No new support type appears in n12/n15/n18 products/orders:** all six tested
crystals (n9, n18 n9bestR2², n12 K*⊕K*, n12 K*⊕K* order-min, n15
n6bestR2⊕n9bestR2, n15⊕line) have only s1,s2_d1,s2_d2,s3; type-conditioned
envelope equals actual gap numerically for all (≤1e−12), RJ+ΣbarG_type=R2>0.
**Finite-state/KKT assessment (w3):** only four centered support shapes, but a
state must include normalized probability vector/sibling weight ratios; same
support pattern can have different C/probabilities at different levels; state
space finite per fixed n but grows/unbounded across n and changes under
products/shears; KKT active-set strata are exponential and do not determine
conditional probabilities/C; support-type/KKT stratification is a barrier to
an all-n proof, not a certificate. No counterexample; all tested R2/Rphi
remain positive; no all-n proof. w5 final audit pass:true,audit_complete:true (early false superseded); verified baseline nodes/types/C-constancy and audited w1–w4; only discrepancy is w2 'certifies' wording: type-envelope exactness is a numerical/tautological identity at finite n9, not a new inequality or rigorous certificate.

---

## 1. n9 baseline conditional support nodes (w1; w5 early verified)

K9 rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]];
D39, weights W_d=u1^{wt}; trie of difference prefixes u=d_<i. **185 nodes**;
per-level counts [1,3,7,11,23,23,39,39,39]; masses sum1 at each level; next
difference d_i∈{−1,0,1}, so support S_i(u)⊂{0,1,6} (relative symbols) of
size≤3. Full node table (prefix, mass, support, probs,C,Y) saved
`w1_n9_support_states/outputs/01_support_nodes.json`, summary.json.
Global normalized types: **singleton {0}:156 nodes total mass4.200412080;
adjacent_pair {0,1}~{−1,0}:12 nodes mass.616243729; gap2_pair {−1,1}~{0,2}:
8 nodes mass.371690065; contiguous_triple {−1,0,1}:9 nodes mass3.811654127.**
(The masses sum over levels, not probabilities across a single level.)
Per level/type masses, C values, meanY:
| i | nodes | type: mass → C (meanY) | EC_i | μ_i | gap_i |
|---:|---:|---|---:|---:|---:|
|0|1|s3:1→.650216817 (.430449407)|.650216817|.430449407|0|
|1|3|s3:.792958894→.847369104 (.165618901); s2_d2:.207041106→.714205544 (.336584481)|.819798773|.201015804|.002319436706|
|2|7|s3:.728515975→.576242440 (.551226805); s1:.100206040→1 (0); s2_d1:.171277985→.530629349 (.633691526)|.610892988|.510114941|.017281463891|
|3|11|s3:.536005838→.847321711 (.165674832); s2_d1:.299345204→.780326806 (.248042464); s2_d2:.164648958→.795573430 (.228692129)|.818746807|.200706920|.000726528389|
|4|23|s1: mass1→1 (various patterns)|1|0|0|
|5|23|s3:.754173420→.719231803 (.329571577); s1:.100206040→1 (0); s2_d1:.145620540→.639961283 (.446347600)|.735823056|.313551502|.006785899881|
|6–8|39 each|s1 mass1→1|1|0|0|
Σμ=1.6558385738039127; Σ−lnEC=1.6287252449370775; Σgaps=
.0271133288668353; RJ=−.020822570099730; R2=.006290758767103. Within each
(level,type), all nodes share identical C and sorted probability pattern;
conditional variance=0; unmerged exact subsets also C spread0.

## 2. Sharp support-type envelope at n9 (w2)

Size-conditioned barG (Phase32): size groups s; residual from mixing types.
Type partition: T=support subset modulo negation; barG_T_i=μ_i+
ln Σ_T a_T exp(G2(μ_T,v_T;ln|T|)−μ_T). Since each type has v_T=0,C=C_T
point mass, G2=0 and barG_T_i reduces to exact mixture law: ΣbarG_type=
actual gap. Values: actual gap sum=.027113328866836428; barG_size=
.027110716433221993 residual2.612433614e−6 (entirely level i3/index4:
size2 mass.463994 mixes s2_d1 mass.299345 C.780326806 and s2_d2 mass.164649
C.795573430; within size2 μ.241175972,v8.57202187e−5,G2=3.70729993e−5);
**barG_type=.027113328866836095; residual3.33e−16; RJ+barG_type=
.006290758767103888 vs R2=.006290758767103055 diff8.3e−16; c_type=
.000698973196344876 vs c0=.000698973196344784.** Thus type envelope
recovers baseline R2/c0 numerically exactly; size envelope misses c0 by
~2.90e−7 in c (residual2.612e−6 in gap). All double precision; not a new
rational/interval certificate; no all-n proof. Types with internal C
spread/variance do not exist at this baseline; second/third moments
unneeded; even exact unmerged subsets pure.

## 3. n12/n15/n18 product comparison/new types (w4)

At each level conditional symbols are subset of {x_i−1,x_i,x_i+1}; up to
translation/negation only four shapes possible: s1{0}, s2_d1{0,1},
s2_d2{−1,1}, s3{−1,0,1}. **No new support type appears in any tested
product/order crystal; distance3 size2 impossible.** Type masses shift with
product/order but same four types. Tested six crystals (all type envelope =
actual gap numerically ≤1e−12; RJ+barG_type=R2>0):
| crystal | n | D | R_J | R2 | gap | barG_size | barG_type |
|---|---:|---:|---:|---:|---:|---:|---:|
| n9 baseline |9|39|−.020823|.006290758767|.027113328867|.027110716433|.027113328867|
| n18 n9bestR2² |18|1521|−.041645|.012581517534|.054226657734|.054221432867|.054226657734|
| n12 K*⊕K* |12|121|−.040796|.061494215950|.102290455869|.102290455869|.102290455869|
| n12 K*⊕K* order-min |12|121|.005355|.043910864451|.038556100538|.038556100538|.038556100538|
| n15 n6bestR2⊕n9bestR2 |15|429|−.032391|.028246190993|.060637676436|.060635064002|.060637676436|
| n15 plus line (width18) |18|1287|.048860|.109497402081|.060637676436|.060635064002|.060637676436|
barG_size matches Phase32 (n9 residual2.612e−6,n18 5.225e−6,n15 2.612e−6,
K* zero); type envelope closes all. Example n12 K* order-min type masses:
level2 s3 .661/s1 .222/s2_d2 .117; same four types. n18 n9R2² repeats n9
spectrum twice. Full masses/meanY/varY/C atoms per level saved
`w4_products_types/outputs/01_support_types.json`.

## 4. Finite-state/KKT support-stratification assessment (w3)

**Finite-state abstraction:** at prefix u, P_i(σ|u)=W_{u,σ}/W_u,
C_i(u)=Σ P_i(σ|u)², W_{u,σ} integer polynomials in u1. Support shapes four
types, but state needs support type + normalized probability vector/sibling
weight ratios; same support pattern can have different C/probabilities
(different levels/crystals). Baseline states/level [1,3,7,11,23,23,39,39,39];
unique C values/level [1,1,2,3,1,3,1,1,1] (per w1 per-type; w3 counts unique C
per level [1,2,3,3,1,3,1,1,1] counting across types); type totals full9,
adjacent12,distance2 8,size1 156. State space finite for fixed n (weight
polynomials degree≤suffix, coefficients bounded by #D/3^m) but grows with n
and is not a uniform finite automaton; products make D product/states
multiply; 15+3 shears add 7^10 distinct φ-dependent states. Known supports
p sizes range5–7^12 across n6..n18.
**KKT support-stratification:** P_n faces indexed by active zero coordinates/
support subset; potential strata up to2^{7^n}; observed supports span5 to
7^12. KKT active sets do not fix conditional probabilities/C_i; same support
type can be deterministic C=1,gap0 or uniform3 C=1/3,gap ln3; baseline has
distinct C across types. Local KKT per face cannot globally bound barG class
masses/moments or target/RJ; global positivity needs all strata plus
quantitative probability/moment bounds. **Finite-state/KKT support-
stratification alone is a barrier, not a proof.** Fixed-n canonicalized state
DP could at best certify one n (huge; n6 already4228 hitting signed
multisets); all-n universal route needs small set of state inequalities
(mass-weighted gap/variance/skew lower bounds tied to global target/RJ) valid
for all reachable weight polynomials; none known. G3/barG/higher-moment
envelopes close n9 crystal but are crystal-specific; deterministic size1
branches zero gap; repeated products/shears/coupled states; KKT strata
exponential. No all-n finite-state/KKT certificate.

## 5. Audit/status

w5 final audit: **pass:true,audit_complete:true** (early false superseded).
Independently confirmed all185 nodes, counts [1,3,7,11,23,23,39,39,39],
per-level masses sum1, support sizes1–3, EC/Elog/gaps matching; **C constant
within each of 20 (level,support-type) groups (zero violations)**; global
type totals match w1; verified w1 nodes/moments; w2 type envelope values and
size residual; w4 six crystals only same four types/no new types/barG_type
values consistent; w3 finite-state/KKT qualitative. Discrepancy only:
w2's 'certifies' wording — exact type-envelope recovery follows from
E[e^{−Y}]=e^{−μ} within each pure conditional class (tautological identity
at finite n9), not a new inequality or rigorous/interval certificate.
Lead/root may still audit w2/w4 tables. All numeric double precision; no
rational/interval certificate; no all-n/uniform proof; no counterexample;
no finite-only Θ claim; corridor unchanged.

## 6. Files

`PHASE35_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n9_support_states/`,
`w2_type_envelope/`, `w3_finite_state_theory/`, `w4_products_types/`,
`w5_phase35_audit/`.
