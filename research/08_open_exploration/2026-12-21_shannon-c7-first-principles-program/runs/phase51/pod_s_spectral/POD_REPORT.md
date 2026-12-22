# Pod S — POD_REPORT (Phase 51)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-222` |
| Phase | 51 — n15/n18 shear/twist families from D141 record; local shears/orders; Rphi |
| Write scope | `runs/phase51/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-51 complete; w5 semi-audit final pass:true,audit_complete:true |

## Verdict
**No Rphi below n12 D141 record .5692533082091198 and no Rphi≤0 counterexample.** Best n15 found **.7217439711627698** (D141⊕L3 split s[0,0,0,0], D423, R2 .422840446769817, RJ .3495944416017722, Rfull .03394936174938046, Ea4.576529394707505, target2.6949470247123837, Cfull.06529130629110999). Best n18 found **.8661007125431222** (D141⊕K6min direct Φ=0, D1551, R2 .5135440256307731, RJ .4142342499632097, Rfull .0008692617392740409, Ea5.582672989202183, rank6, hitting all117648 nonzero/0bad). Both exceed D141 .569253; Rphi grows additively with added factor. D141 remains best relevant n12; n9 .429682791149 global best.

## w1 n15 shear scan (PARTIAL 200 rows at wrap)
Family K15=(K12_i|φ_i)i1..4+(0_12|L3),φ_i=(s_i,0,0),s∈F7⁴ (2401). `01_n15_shear_scan.json`: **rows count200**, seconds32.05. Best of first200 **s[0,0,0,0], D423, Rphi .7217439711627698, R2 .422840446769817, RJ .3495944416017722, Rfull .03394936174938046, Ea4.576529394707505, target2.6949470247123837, Cfull.06529130629110999**. Best R2 **.40884467110036304** at s[0,3,4,3], Rphi.8099690518248304, D549,RJ.3031815300325,Rfull−.1738868315935. No row below D141/no Rphi≤0. Full2401 not completed/saved at wrap; docs fallback. **D423 confirmed w5; w3 printed D625 stale metadata bug (D141×D3=423), metrics match w1 valid.**

## w4 independent n15 shear scan (complete, docs present)
**All2401 s∈F7⁴ over L3=(1,2,3)+343 sampled s4=0 shears for each of other7 hitting L3 lines = 4,802 n15 evaluations (~92s).** **Best n15 Rphi .7217439711627707 s[0,0,0,0], line h3=(1,2,3); D423,R2 .42284044676981836,RJ .3495944416017709,Rfull .033949361749381346,Ea4.576529394707504,target2.694947024712383,Cfull.06529130629110999; direct sum D141 K12⊕h3; NO shear improves Rphi.** Other7 hitting-line samples all best at s0000. Best R2 in line-h3 sweep **.378597393832** (at s[5,5,0,0]); Rphi higher. No beat D141/no Rphi≤0/no R2≤0. n18 twist not run by w4 (w2 covers); additive K6best baseline .896675358404/R2 .363544667906. w4 README/submission/outputs present.

## w2 n18 D141⊕K6/twist family
- **D141⊕K6min: D1551,Rphi .8661007125431222,R2 .5135440256307731,RJ .4142342499632097,Rfull .0008692617392740409,Ea5.582672989202183**; additive D141 .569253308209+K6min .296847404346. rank6,hitting117648/0bad; rows K12 first12+K6min last6 in01_twists.json.
- D141⊕K6star: Rphi .8974478866596076,R2 .3723363436561593,RJ.24794511055345,Rfull.0008692617392749291.
- D141⊕K6bestR2: Rphi .8966753583821037,R2 .3635446679066301,RJ.2567743151697792.
- **Twist search234 evals (90 random Φ+144 single-entry hill checks, K6min, φ_i∈F7² 8 params): best Rphi direct Φ=0 .8661007125431222, no improvement,hill_steps0.** Best twisted R2 **.42607559575840437** at Φ [[6,0,6,3,5,1],[4,0,4,2,1,3],[2,0,2,1,4,5],[2,0,2,1,4,5]], Rphi.9476429176202599 worse. No lower/no≤0. Coverage gaps: K6min only234 evals; no K6star/other twists/order/local column mutations/two-line H3² twists.

## w3 structure/theory of D141→n15/n18
K15(s)=[K12|φ_i]+[0¹²|L3],L=(1,2,3); D3∩L⊥={0,±v},v=(1,1,6),weight u³; D15 depends effective s=v·φ∈K12*=F7⁴; D15(s)={(d12,0):d12∈D12∩K12⊥}∪{(d12,±v):f(d)=∓s}, f=d·K12 rows; |D12∩K12⊥|=141. **Split s0 D141⊕H3 product: D423,Z4.349988393135,Ea4.576529395,target2.694947025,Cfull.065291306,Rfull.033949362; R2 .422840446770 (=D141 .341589236+H3 .081251211); Rphi .721743971163 (=D141 .569253308+H3 .152490663); RJ .349594442; EC[.533201219,.559679249,.595346567,.561310722,.862438010,.941838808,1,1,1,1,1,1,.587847183,1,1].** Ranks split K15=5,first12=4,last3=1⇒MI0; nonzero s rankB3=2⇒MI=ln7.
**145 sampled shears (all24 neighbors+120 random): every one has Rphi>split .721743971.** Neighbor min **.774837042** (s[0,0,0,2]/[0,0,0,5],D459,R2.473897358). Random min **.771842871** (s[5,5,0,0],D429,R2.378597394,RJ.303850814,Rfull−.033136448,Ea4.740511,target2.791510). Some shears lower R2 (.422840→.378597) but raise Rphi. s0 strict local min in sampled family; only145/2401 tested; D rises to~600; no Rphi≤0/R2≤0. **D-count bug:** w3 printed split D625 is stale/wrong len(D) metadata; true D=141×3=423; w3 metrics valid (w5 resolved).
n18 product baselines: w3 D141⊗K6min Rphi .866100712555,R2≈.389241230?; w2 D141⊕K6min R2 .513544025631 both Rphi~.8661 additive,D1551; D141⊗K* .897447886682. Both>D141; per-level .8661/18=.0481167 >D141 .0474378, n15 split .721744/15=.0481163. No twist lower yet; n18 15+3 has16807 effective shears untested. **Bounds:** Rphi≥R2; D141 gap .227664; n15 split gap .298904=D141+.071239(H3 gap); products additive; equality iff uniform conditional support. No structural lower bound n15/n18 vs n12/n9; Rphi≤0 needs avg h≤0 realizable flow; D141 negative tail insufficient; no candidate/no all-n proof. Per-level Rphi:n9 .0477425,D141 .0474378 best,n15 split .0481163,n18 product .0481167.

## Audit/open
w5 semi-audit final **pass:true,audit_complete:true** updated: D discrepancy resolved w1 D423 correct/w3 printed D625 metadata bug only; w1 n15 partial200 rows best s0 .721743971; w2 n18 twists234 evals no Rphi improve; w3 ranks/structure qualitative; w4 pending/no output; no Rphi<.569253/no Rphi≤0; semi-audit only no full independent recompute. w2/w3/w4 docs present; w1 partial fallback; w4 completed n15 scan after w5 audit (not yet re-audited). **Open:** no Rphi below .569253308209/no Rphi≤0; w1 full2401 n15 scan incomplete (200 saved); w3 sampled145/2401 all above split; w2 n18 twists234 evals K6min only, no Rphi improve; w4 n15 completed4802 evals best .721743971 s0 no Rphi improve; n18 15+3 16807 shears untested; no structural lower bound; float64 only; no exact/interval cert; no all-n proof; no finite-only Θ claim; corridor unchanged.

Files: PHASE51_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n15_shears/ (PARTIAL),
w2_n18_twists/, w3_structure/, w4_independent_extensions/ (INCOMPLETE),
w5_phase51_audit/.
