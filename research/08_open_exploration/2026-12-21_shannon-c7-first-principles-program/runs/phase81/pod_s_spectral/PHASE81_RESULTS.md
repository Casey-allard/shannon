# Pod S — PHASE 81 RESULTS (timeline solve-phase81, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Status:** Phase-81
complete. **No corridor movement:** 3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954;
no finite-only Θ claim.

**Task:** independently optimize 27-coordinate order of CURRENT n27=n21(D7721)⊕n6best
(D84931,Rphi1.2437452145094772 at block identity). Try all swaps, random interleavings,
SA/beam; seek lower Rphi. Also sample order interleavings for n33=D1181313 and
n36=D4346923 if feasible (current Rphi1.5059860904577344/1.6343827662191055).
Do not alter D/rank; verify candidacy. **Order-only permutations; D/rank/hitting
invariant; full D set/kernel evaluation; no D-slicing.**

# HEADLINE: NO genuine Rphi below CURRENT n27 `.1.2437452145094772` and NO
# Rphi≤0 found in Phase81; n27 block-identity order remains best Rphi. All351
# single swaps none lower (swap[9,10] rounding tie only); steepest-swap hillclimb
# local optimum at iter0; w2 337? complete order/interleaving search and w4
# 626 permutations/567 distinct projected orders none lower; w1 partial SA
# 200/400 iters no improvements; w2 block9↔11 n6last gives Rphi ROUNDING TIE
# only with genuine secondary R2 lower `.775177348157035` vs `.7755337971460774`
# (improvement .0003564489869) but RJ worse `.5636482313751916` vs
# `.5620598867412401`—NOT an Rphi record. n33 sample29 evals baseline best; n36
# baseline+2 interleavings tie; no n33/n36 lower. w4 `genuine_below_baseline:true`
# was corrected to false/rounding artifact (best perm identity). Still far above
# n9 `.429682791149`; no Rphi≤0.

## 1. Current n27 baseline
K27 = Phase79 w1 `n27_new K_rows`: first7 n21(D7721) rows padded6 zeros + n6
rows [[0,0,0,1,2,3],[3,1,2,0,0,1]] padded21; rank9,D84931,Z14.101930717569086;
hitting total7^9=40,353,607 nonzero40,353,606 bad0 by direct-sum factor theorem
(n21 full823542bad0,n6 full48bad0). Baseline block-identity:
Rphi `1.2437452145094772` (w5 full .1.243745214509409; w1 p36 .5094783; w2 direct
.5139458; w4 .5074195 rounding),R2 `.7755337971460774` (w5 .1460818;w1
.1460774;w2 .1439156),RJ `.5620598867441311` (w5 .7437261;w2 .7412401),Rfull
−.42000420806011984,Ea9.265642064456992,target5.456190130131173,Cfull
.006498486846214761. w5 independently full-D rebuild D=7721×11=84931,rank9,
hitting product theorem; docs present.

## 2. w1 all351 single swaps + hillclimb + partial SA (frozen; docs present)
Full D set84931,rank9,Z14.101930717569086;p36 baseline Rphi1.2437452145094783,
R2.7755337971460774,RJ.5620598867441311. **All C(27,2)=351 single swaps evaluated
56.6s: minimum Rphi1.2437452145074177 at swap[9,10] order[0..8,10,9,11..26] vs
baseline safe1.2437452145074186 — −9e−16 tie/rounding, no lower; R2
.7755337971431153 same.** Steepest-swap Rphi hillclimb local optimum iter0
identity; distinct evaluated352 incl baseline; seconds56.8. **Random-transposition
SA partial frozen at200/400 iters, no improvements beyond baseline; best_sa
identity1.2437452145074186; current different order Rphi1.2477170874753476,R2
.7345092759329352; distinct orders547; SA wall98.35s.** Secondary minima swap5↔12
order[0,1,2,3,4,12,6,7,8,9,10,11,5,13..26]: R2 `.5165361907777566`,RJ
`.33752006026737025` (vs baseline .7755337971/.5620598867), but Rphi
`1.3384265647393576` > baseline—tradeoff not record. No Rphi≤0; partial SA not
global27! proof; docs present.

## 3. w2 order/interleaving search (complete; docs present)
Own full MITM D27=84931,rank9; direct D27 baseline Rphi1.2437452145139458,R2
.7755337971439156,RJ.5620598867412401,Rfull−.42000420806011984,Ea
9.265642064456992,target5.456190130131173,Cfull.006498486846214761,Z
14.101930717569086 (assignment1.2437452145094772,~4.5e−12 float/phi rounding).
**n6 all720 internal orders:min Rphi .2968474043464955 (identity and
[0,1,2,3,5,4] tie),max.478948; n6 identity optimal. n21 internal search410
unique evals:210 swaps+120 random full21 perms+80 SA moves(23 insertions,23
reversals); best Rphi .9468978101682062 at block9↔11 perm[0..8,11,10,9,12..20]
vs baseline .1682346 −2.8e−14 pure rounding tie; bestR2 .3445814008316779/
bestRJ .19162904081852794 at swap5↔12 perm[0,1,2,3,4,12,6,7,8,9,10,11,5,13..20],
Rphi1.0415791604013327 tradeoff.** Structured direct D27: block identity
Rphi1.2437452145139458,R2.7755337971439156,RJ.5620598867412401; n6-first
[21..26,0..20] Rphi1.2437452145138872,R2.7755337971440133,RJ.5620598867414897
rounding tie; **block9↔11 n6last [0..8,11,10,9,12..26] Rphi1.2437452145139174
rounding tie,R2 `.775177348157035` genuinely lower by `.0003564489869` secondary,
RJ `.5636482313751916` worse; direct D27=84931,rank9; NOT Rphi record.**
15 product-preserving interleavings factorized Rphi maxdiff0.0; direct random
interleave Rphi1.2437452145139236,R2.7755337971439067; **80 random full27
permutations screened best Rphi1.4016763069297 much worse.** BestR2 factorized
n27 `.5165361907812414` at n21 bestR2 order+n6 identity global perm
[0,1,2,3,4,12,6,7,8,9,10,11,5,13..20,21..26],Rphi1.3384265647426905,RJ
.33752006026859194 tradeoff (factorized via exact product, not direct full D27).
No genuine lower/no Rphi≤0; hitting direct-sum theorem;docs present.

## 4. w3 n33/n36 interleaving samples (n33 complete; n36 partial 3 evals; JSON+docs present)
**n33 D1181313,rank11:** base expected1.5059860904577344; baseline in log
Rphi1.5059860904577365,R2.9376453741756592,RJ.6679634347445322,elapsed1.81s;
completed29 evals57.43s,best=base. Interleave0/1 tie factorized; block9↔11
R2.937288925189 lower secondary,RJ.669551779378 worse,Rphi tie; random global
permutation0 Rphi2.198271534525,R2 1.416684426761; random swaps/insertions/SA
moves ranged mostly worse or tie (e.g randswap Rphi1.52568,1.74110,1.52054;
insertions1.505986/tie or1.528/1.847;SA mostly1.5–1.88, some tie); no n33 lower.
**n36 D4346923,rank12:** baseline Rphi1.6343827662191055,R2 1.0286144552604606,RJ
.7241327088667449,elapsed6.67s; interleave0 elapsed11.24s exact tie; interleave1
elapsed14.91s exact tie; only3 evals (base+2 interleaves) completed, random
n36 permutations/swaps/insertions/SA not sampled; partial frozen; no lower
observed. Worker later saved `outputs/01_interleave.json` (real JSON),
01_n33_partial,01_n36_partial and README/submission docs; summary_fallback.json
retained but JSON is authoritative. No Rphi≤0; order only;D/rank invariant.

## 5. w4 independent deep order search (complete corrected; docs present)
Own exact product evaluator: D21 MITM D7721,D6 D11,full D27 materialized D84931;
all720 n6 orders precomputed. Interleaving independent factors leaves each
factor prefix conditionals unchanged; metrics additive; full S27 moves via exact
projection to n21 order and validated on full D27. Baseline full D27 Rphi
`1.2437452145074195`,R2.7755337971431162,RJ.5620598867407889,Rfull
−.42000420806011896,E9.26564206445699,target5.456190130131172,Cfull
.006498486846214761,D84931. **Deep S27 search626 permutations,567 distinct
projected n21 orders:all26 adjacent swaps+100 random full perms+500 SA/hillclimb
moves(swap/insertion/reversal/block). No lower Rphi; identity order remains best;
n6 all720 min identity. Full best K27 rank9,D84931; hitting theorem all
7^27−1=65,712,362,363,534,280,139,542 nonzero coefficients;w4 wall34.4s.**
**Correction:** w4 initial `genuine_below_baseline:true` was evaluator-rounding
artifact; best_Rphi perm is identity and differs from baseline raw only
~2.1e−12. w4 corrected JSON `genuine_below_baseline:false,
rounding_artifact_only:true`; no order lowers Rphi; baseline holds; no Rphi≤0;
docs present.

## 6. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: n27 baseline independently
full-D verified D84931,rank9,hitting product theorem,Z14.101930717569086,Rphi
1.243745214509409 (target .5094772 diff6.9e−14),R2.7755337971460818,RJ
.5620598867437261,Rfull−.42000420806011896,Ea9.26564206445699,target
5.456190130131172,Cfull.00649848684621476. w1 all351 swaps no lower,hillclimb
iter0 identity,partial SA no improvements; w2 block9↔11 n6last Rphi rounding tie
not lower,R2 secondary lower .0003564489869,RJ worse; interleavings factorized
invariant/random mostly worse; w4 corrected flag rounding artifact best perm
identity; w3 n33 complete29 evals no lower,n36 only3 evals baseline+2 interleaves exact tie partial. w3 JSON+README/submission docs present.
**No genuine Rphi<1.2437452145094772 and no Rphi≤0.** Semi-audit caveat: w3
n36 sampling partial/log-only; w1 SA partial200/400; some w2/w4 projected
factorized eval; no exhaustive27! proof;all w1–w5 docs/outputs present.

**Open:** CURRENT n27 D84931 block-identity Rphi `.1.2437452145094772` holds;
no genuine lower/no Rphi≤0; still above n9 `.429682791149`; w2 block9↔11 Rphi
rounding tie only,secondary R2 lower but RJ worse—not Rphi record; w1 351 swaps
no lower,SA partial; w2 337 unique order evals+80 random global none lower;
w4 626 permutations/567 projected orders none lower,corrected flag; w3 n33
29 evals none lower,n36 baseline+2 interleave ties partial; arbitrary random
global interleavings mostly worse;global min not proven;no all-n proof;Rphi
positivity proof absent;float64 only;no exact/interval cert;no finite-only Θ;
corridor unchanged.

## 7. Files
`PHASE81_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n27_swaps/`,
`w2_n27_interleave/`, `w3_n33_n36_interleave/`, `w4_independent_order/`,
`w5_phase81_audit/`.
