# Pod S — POD_REPORT (Phase 52)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-225` |
| Phase | 52 — n18 shears/extensions from n15 record/other families; local orders; Rphi |
| Write scope | `runs/phase52/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-52 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No Rphi below n12 D141 record .5692533082091198 and no Rphi≤0 counterexample; no new n18 record.** Best n18 overall remains Phase47 n9phi² product **.8593655822778619** (D1681,R2 .5229029753030008), below D141-based best D141⊕K6min **.8661007125431222** (D1551,R2 .5135440256307731). D141-based best unchanged. **w3 finding: D141⊕K6min is itself the n18 15+3 sheared neighbor s=[0,0,0,0,2] of split D141⊕H3⊕H3; s0 split Rphi .8742346341164224, D1269,R2 .5040916578584711.** Full16807 not exhausted; no lower than .859365582278; no Rphi≤0.

## w3 n18 15+3 setup/structure and sampled shears
K18(s)=[K15_i|φ_i]i1..5+[0¹⁵|L3], K15=D141⊕H3, L3=(1,2,3); D3∩L⊥={0,±v},v=(1,1,6),u³; effective s∈K15*=F7⁵, **16807 shears**. s0 split D141⊕H3⊕H3 rank6,MI0.
- **s0: D1269,Z5.836946568353,Ea5.340777357819,target3.144984071718,Cfull.038381310463,Rfull.115200572838,R2 .5040916578584711,Rphi .8742346341164224,RJ .43084565269040587; EC includes .587847183 at levels13,16; additive D141 .569253308209+2×H3 .152490662954.**
- Nonzero s first15 rank5,last3 rank2 ⇒ MI(15|3)=ln7. D18(s) formula f=(d12·K12 rows,L·d3')∈F7^5; D15base423; d12 groups f4 (2401,f4=0 size141); d3' L·d3' counts {0:3,1..6:4}.
- **24 single-coordinate neighbors min s=[0,0,0,0,2]: D1551,Rphi .8661007125504803,R2 .5135440256307309,RJ .41423424996314,Rfull .000869261739274485 — exactly reproduces D141⊕K6min baseline (.8661007125431222/R2 .5135440256307731/D1551); difference~7e−12 rounding, NOT new record.** Other14 neighbors Rphi .896763–1.20318 (second s=[0,0,0,0,3] .896763,R2 .520531). 15 random s Rphi1.023350–1.285257,R2 .5663–.9222,D1471–2415; min random s=[0,1,1,6,6] Rphi1.02335,R2.610019. Total31 shears sampled; none below .86610071255. Docs present.

## w4 independent sampled n18 15+3 scan (1454/16807, wall120.92s)
Structured/random: 1-sparse, s5 scans, 3^5 low grid,450 random F7^5. s0 same. **Best Rphi s=[0,0,0,0,2]: D1551,Rphi .8661007125504838,R2 .51354402563073,RJ .41423424996312264,Rfull .000869261739274485 = D141⊕K6min within rounding, NOT new record; below_prior_n18 false.** **Best R2 s=[2,2,0,0,0]: D1287,R2 .4598486049205146,Rphi .9243335343449184,RJ.3851020253070576,Rfull.048114763230082236,E5.5047590246082985,target3.2415467433209644,Cfull.03726646171465789** (lower R2 but much higher Rphi). below_n12 false,Rphi_le0 false. Not exhaustive all16807. Docs present.

## w2 other families/twists and n15 recheck
- **D141→n15 all2401 shears re-run independently23.9s: best Rphi split s0 .7217439711493414** (D423,R2 .4228404467698206,RJ .34959444160179576,Rfull .03394936174938046,Ea4.576529394707505,target2.6949470247123837,Cfull.06529130629110999); difference from Phase51 canonical .7217439711627707 is **1.34e−11 rounding noise**, not improvement. Best R2 .37859739383186586 at s[2,2,0,0],D429,Rphi .771842871385,Rfull−.033136447858571394.
- n18 other D141⊕K6: K6star direct Rphi .897447886660,R2 .372336343656; K6bestR2 .896675358382,R2 .363544667907; two_lines L3⊕L3 direct Rphi .874234634102,R2 .504091657858. **40 random general/rank1 Φ twists per K6 (120 evals): best Rphi remained each direct baseline; no twist lowered Rphi.** K6min baseline .866100712543,R2 .513544025631,D1551 remains best D141-based. No D141-based n18 below .8661; above target .569253 and n9phi² .859365582278. Twist non-exhaustive; no new order scans. Docs present.

## w1 n18 targeted scan (complete targeted39/16807; docs present)
Full D15 preimage map 3^15=14,348,907;D15 kernel423;preimages393–1020;precompute32.71s. **Only targeted39 unique s evaluated before wrap: s0,w3 neighbor[0,0,0,0,2],30 coordinate directions,8 random;33.97s;D18 range1269–2423; full16807 sweep not completed.** Fast vectorized stats validated against p36.stats within~1e−12. **Best targeted Rphi .8661007125505029 at s=[0,0,0,0,5]: D1551,R2 .5135440256307668,RJ.4142342499632,Rfull.0008692617393,Ea5.5826729892022,target3.2874273635369,Cfull.0373173607381 — matches D141⊕K6min .8661007125431222 within~1e−11 rounding, NOT new record.** s[0,0,0,0,2] .8661007125505034 essentially same; s0 D1269,Rphi.874234634116,R2.504091657858. Best targeted K18 witness rank6/all117648 nonzero hitting_bad0; rows/D in w1 README and02_validate_best_n18.json. Best targeted R2 .5040916578584946 at s0. No beat .859365582278/.569253308209/no Rphi≤0. `01_n18_targeted_scan.json`,`02_validate_best_n18.json`,`summary.json`,README/submission present.

## Bounds/gain and Rphi≤0
Rphi≥R2; n18 s0 gap .370142976 (=D141 .227664073+2×.071239452); s5=2 gap .352556687 (=D141 gap+K6 gap .124892614). Equality iff all conditional laws uniform on support C=1/m; strict here. Per-level Rphi n9 .0477425,D141 .0474378 lowest,n15 split .0481163,n18 products .0481167,n18 s0 .0485686. Beat prior D141-based n18 .8661: equal/any reduction; beat overall n18 best .859365582278 needs ~.006735 reduction; beat D141 absolute .569253 from .86610071255 needs .296847404341 (34.27%) reduction (per-level <.031625 vs current .0481167, far beyond observed gains); no theorem impossible. D141 deterministic negative-h tail offset positive; H3/K6 add positive levels; no Rphi≤0 candidate; Rphi≤0⇒R2≤0; no structural lower bound/all-n proof.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** updated with w2/w3/w4: w2 all2401 n15 confirms split .721743971149 (1.34e−11 rounding noise); w3/w4 neighbor best .86610071255 rounding-equal D141⊕K6min .8661007125431222 not new record; w4 sampled1454/16807 not exhaustive; w1 targeted39/16807 flagged; no Rphi<.569253/no Rphi≤0; semi-audit only no full independent recompute. w1/w2/w3/w4 docs present. **Open:** no Rphi below .5692533082091198/no Rphi≤0; no new n18 record (overall n9phi² .859365582278, D141-based .8661007125431222); full16807 not exhausted (w4 sampled1454,w3 31,w1 targeted39); twists non-exhaustive; local orders not newly scanned; no structural lower bound; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE52_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n18_from_n15/ (INCOMPLETE),
w2_n18_other_families/, w3_structure/, w4_independent_n18/,
w5_phase52_audit/.
