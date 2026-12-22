# Pod S — PHASE 83 RESULTS (timeline solve-phase83, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Status:** Phase-83
complete with partial workers; **no corridor movement:** 3.2588407547461085 ≤
Θ(C7) ≤ 3.3176672073940954; no finite-only Θ claim.

**Task:** independent direct structural/gauge search on CURRENT n27 D84931
(rank9) code from n21 D7721⊕n6; allow D change; random-gauge SA/ILS/column
replacements; seek lower Rphi. **Full-kernel MITM/direct D rebuild on full 9×27
K27; full hitting nonzero7^9−1=40,353,606; no D-slicing.**

# HEADLINE: NO genuine Rphi below CURRENT n27 `.1.2437452145094772` and NO
# Rphi≤0 found in Phase83; baseline D84931 block-identity holds among completed/
# partial searches. w1 frozen partial SA4 proposals,2 hitting-valid structural
# candidates with D changed both higher (Rphi1.3085,D86735;1.2902,D107291);
# w2 stochastic ILS14 generated,14 rank9,11 screen pass,only1 fullhit pass
# col_random j25 Rphi1.62573886,D108283,10 fullhit reject; w3 gauge/probes rowGL/
# sign exact ties,structural replacements/shears valid all higher; w4 partial
# gauge-only eval_order10,no structural mutations executed. Still above n9
# `.429682791149`; no Rphi≤0.

## 1. CURRENT n27 baseline
K27=Phase79 w1 `n27_new K_rows`: first7 current n21(D7721) rows padded6 zeros+
n6 K6min [[0,0,0,1,2,3],[3,1,2,0,0,1]] padded21; rank9,D84931,
Z14.101930717569086,hitting theorem nonzero40,353,606 bad0 (n21 full823542bad0,
n6 full48bad0); Rphi `.1.2437452145094772` (w5 full .509409;p36 .5094783;w1
safe .5072143;w2 .5138996;w4 .507718 rounding),R2 `.7755337971460774` (w5
.1460818;w1 .1430407;w2 .1436118;w4 .1436109),RJ `.5620598867441311` (w5
.7437261;w1 .7412063;w2 .7410491;w4 .7410482),Rfull−.42000420806011984,
Ea9.265642064456992,target5.456190130131173,Cfull.006498486846214761. Rphi/R2
positive,no Rphi≤0; still above n9 `.429682791149`.

## 2. w1 random-gauge structural SA/ILS (frozen partial; docs present)
Seed full-kernel MITM split13+14 full9×27 K27: D84931,Z14.101930717569086,
Rphi safe1.2437452145072143(p36 baseline .5094783),R2.7755337971430407,RJ
.5620598867412063. **Exact full bitmask hitting over all7^9=40,353,607 tuples:
good40,353,606,bad_all_incl_zero1,bad_nonzero0** (prototype validated against
direct rank4 tests and n6/n21/n24). **Frozen structural/gauge SA total4
proposals—main3,b1;2 hit-reject,2 hitting-valid structural candidates with D
changed,both higher: main ch0 step2 D86735,Rphi1.3085107221326338,R2
.7844403088804555,RJ.5675050207540009; b ch0 step0 D107291,Rphi
1.290169643569202,R2.8403574895950507,RJ.5714344207019186. Both rebuilt via
full-kernel MITM13+14 D; no D slicing.** Main counters proposals3,rank9=3,
screen_pass3,full_bitmask_checks3,hit_reject2,hit_pass1,D_rebuilds1,stats1,
sec_eval10.94;chain0 step2,11.79s,completefalse. b counters proposals1,rank9=1,
screen_pass1,full checks1,hit_reject0,hit_pass1,D rebuilds1,stats1,sec9.96;
chain0 step0,10.0s,completefalse. Best remains baseline D84931,Rphi safe
.5072143; no lower/no Rphi≤0; partial chains only; docs present.

## 3. w2 column-replacement ILS (stochastic partial; real JSON/archive; fallback docs)
Baseline full MITM D84931,rank9,Z14.101930717569086,hitting all40,353,606
bad0,FULL hit True sec7.3; Rphi1.2437452145138996,R2.7755337971436118,RJ
.5620598867410491. **ILS generated14,rank9_pass14,screen_pass11,screen_rejected3,
fullhit_pass1,fullhit_rejected10,fully_evaluated1; kinds generated block_three6,
col_random3,col_shear1,n6_block_random1,coupled2,col_sparse1; only col_random
passed1. Best col_random j=25,D108283,Rphi `1.6257388614337982`,R2
1.1119971726775173,RJ.8236302343399862>baseline; all others rejected/worse.
seconds100.6.** Hitting is strong filter (1/14 fully evaluated,10 fullhit
rejected). No lower Rphi/no Rphi≤0; stochastic partial; full K rows in archive
JSON; docs fallback from saved JSON.

## 4. w3 gauge theory/structural full-kernel probes (complete partial probes; docs present)
Baseline canonical pivots[0,1,2,3,4,7,11,21,24],free18,RREF degrees162; rank9,
sign stabilizer4/orbit33554432; natural MI(21|6)=0 product,MI(24|3)=1ln7,other
cuts positive (3:3,6:5,9:6,12:7,15:6,18:3,24:1 over ln7). **D84931,
Z14.101930717569086,Ea9.265642064456992,target5.456190130131173,Cfull
.00649848684621476;Rphi `1.2437452145094783`,R2 `.7755337971462559`,RJ
.562059886741948,Rfull−.42000420806011984,gap `.468211417363222`,per
`.046064637574`,b* margin `1.191346924111219`>0,Iq26.923880834530397,ratio
21.647424665789714.** Base full chunked hitting all40,353,606 passed4.2s.
**RowGL1: full MITM+full hitting D84931,Rphi1.2437452145094792,R2
.7755337971462568,10.36s—exact tie/no lower. Sign1: D84931,Rphi
1.2437452145094783,R2.7755337971462568,7.42s—exact tie/no lower. Column
permutations2 order-only Rphi1.932927282,1.6631302>base. Non± scalings4:0/4
hitting pass. Replace n6-block cols21–26(6):1pass/5fail; valid col24 Rphi
1.636879256539,R2 1.102760898416 worse. Replace n21 cols0–20(6):0/6 pass.
Shears trials0–4(5 completed of intended8):3pass/2fail; dst26/src12/c6 Rphi
1.380584146915,R2.818723556854; dst14/src20/c3 Rphi1.560233257376,R2
1.022313794581; dst14/src0/c1 Rphi1.471768470996,R2.904698815515; invalid
dst7/src14/c5,dst9/src18/c5. All valid structural candidates worse Rphi;
captured valid R2 all>base,no R2 lower.** Stopped during shear5 on instruction;
D fields of valid structural candidates not captured; rowGL/sign D84931
confirmed. Partial true; no lower/no Rphi≤0;docs present.

## 5. w4 independent n27 gauge/structural search (partial gauge-only; real JSON; fallback docs)
Partial search: baseline full-kernel MITM split13+14 D84931,rank9,Rphi
`1.243745214507718`,R2 `.7755337971436109`,RJ `.5620598867410482`,Rfull
−.42000420806011984,E9.265642064456992,target5.456190130131173,Cfull
.00649848684621476. **eval_order10 (rowGL/order gauge),mutation_attempts0,
accepted0,eval_mutations_accepted0,checkpoints[],partial true,wall30.84s.**
Best baseline identity; gauge/order ties only; no lower/no Rphi≤0. **Structural
mutation stage did not execute before freeze—w4 provides only partial gauge
evidence, not structural SA coverage.** No D-slicing; docs fallback from JSON.

## 6. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true** with partial caveats:
baseline n27 full-D verified D84931,rank9,Z14.101930717569086,Rphi1.243745214509409,
R2.7755337971460818,RJ.5620598867437261; w4 partial baseline only eval_order10,
no mutations; w2 baseline fullhit7.3s+PASS1 col_random j25 Rphi1.62573886,D
108283; w1 frozen partial2 hitting-valid structural both worse,D86735/D107291;
w3 rowGL/sign exact ties,structural valid all worse. No genuine Rphi<
1.2437452145094772/no Rphi≤0. Semi-audit caveat:w1 partial4 proposals;w2
stochastic14 generated/only1 fully evaluated;w3 partial shears;w4 gauge-only
partial no mutations;no full independent deep-search recompute;no global proof.

**Open:** CURRENT n27 D84931 block-identity Rphi `.1.2437452145094772` holds
among completed/partial work; no genuine lower/no Rphi≤0; still above n9
`.429682791149`; w1 partial no lower; w2 stochastic only1 hitting-valid fully
evaluated,col_random Rphi1.6257>base; w3 exact rowGL/sign ties,structural valid
all higher; w4 partial gauge-only no structural mutations; hitting filter is
strong; arbitrary deep random-gauge structural SA/ILS not exhausted; global min
not proven; no all-n proof; Rphi positivity proof absent; float64 only; no
exact/interval cert; no finite-only Θ; corridor unchanged.

## 7. Files
`PHASE83_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n27_gauge_sa/`,
`w2_n27_column_ils/`, `w3_n27_gauge_theory/`, `w4_independent_n27/`,
`w5_phase83_audit/`.
