# Pod S — POD_REPORT (Phase 36)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-177` |
| Phase | 36 — n21 7D hitting subspaces; R2/Rphi minima |
| Write scope | `runs/phase36/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-36 complete; w1/w2/w3/w4 outputs complete; w5 audit pass:false/incomplete because w4 outputs appeared after its re-audit |

## Final answer
**No n21 R2≤0 or R_phi≤0; no drop below n9 R2 .006290758767.** Lowest n21 R2 found = **.050201623217962066** at two direct sums **n12bestR2⊕n9bestR2** and **n15bestR2⊕n6bestR2** (w1; w3 agrees; D4719), above n18 .012581517534 and n9 .006290758767. Lowest n21 Rphi found = **1.0539522456709673** at w2 shear key n6bestR2⊕n9bestRphi⊕line, s=[0,0,0,0,0,5], D4961, R2=.455361709827 (positive); below direct seven-lines Rphi1.067434640676. Best sheared R2 **.12126817400090761** (w2 key n6bestR2⊕n9bestR2⊕line, s=[1,5,0,0,0,0], D4563, Rphi1.157844119309, RJ.040227680418, Rfull+.067322318160), above direct best .050201623218. No n21 shear beat direct R2; no counterexample. n21 dim7=n/3 tight; |K|=823543 (823542 nonzero), direct bases hitting0 bad; |K⊥|=7^14; H−L21=14ln7−21lnθ=2.058242447593166. All float64; no exact/interval cert; no all-n proof.

## Direct sums (w1,w3,w5)
| construction | D | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| AB n9bestR2²⊕L3 |4563|6.366735874203|3.749132677079|.021563882767|+.039606070889|.093832728623|1.185353812532|+.087602780826|
| C n12bestR2⊕n9bestR2 |4719|6.342027070757|—|—|−.015467806188|**.050201623218**|1.171275675179|+.099518007026|
| D n15bestR2⊕n6bestR2 |4719|6.342027070757|—|—|−.029714103487|**.050201623218**|1.171275675179|+.099518007026|
| E seven_lines |2187|5.349735590|3.150155913|.017493293|+.568758477621|.568758477621|1.067434640676|+.568758477621|

AB R2=.01258151753420744+.08125121108865302; Rphi=1.032863149578008+.1524906629536505; RJ=−.04164514019953458+.08125121108865302; Rfull=.00635156973758777+.08125121108865302=.08760278082624079 (one L3 block; assignment's .250105203 used 3×line inconsistent). w1 closing table target/Cfull typo; JSON/w5 verified target3.7491326770793356,Cfull.021563882767355307,Ea6.3667358742026465. C/D R2 same additive; RJ differs due decompositions. w1 order scan sampled17 evals/base: R2 unchanged all bases; min Rphi AB1.115165026,C1.164610847,D1.171275675; Rfull/E/target invariant.

## Shears n18→n21 (w2 complete outputs/witnesses; fallback docs overwritten by real README)
K21 rows (v_i|φ_i)i=1..6 from K18 plus (0_18|(1,2,3)); all shears hitting. Effective reduction D3∩L⊥={0,±v},v=(1,1,6) ⇒ values depend only on s_i=φ_i·v∈F7,i=1..6 (F7^6=117649; 7^6 φ-fibers). Five K18 keys; **926 evals total** (A303,B244,C107,D165,E107; sparse support≤1+random+hillclimb; not exhaustive117649 s/key). Baselines R2/Rphi/D: A n9bestR2² .093832728623/1.185353812536/4563; B n6bestR2⊕n9bestRphi⊕line .445909342054/1.062086167230/4059; C n9bestR2⊕n9bestRphi .348993457507/1.098605028883/4797; D n6bestR2⊕n9bestR2⊕line .190748613170/1.148834950882/3861; E n9leadK6line⊕n9Kstarline .464754214267/1.114486617889/3861.
| key | best R2 (s,D) | best Rphi (s,D) |
|---|---|---|
|A|.093832728623 baseline ([0,0,0,0,0,0],4563)|1.137264688178 ([6,1,1,0,6,4],8129)|
|B|.376428902885 ([1,5,0,0,0,0],4797)|**1.053952245671** ([0,0,0,0,0,5],4961)|
|C|.348993457507 baseline|1.076095348238 ([0,0,1,0,0,0],6355)|
|D|** .121268174001** ([1,5,0,0,0,0],4563)|1.126325270237 ([0,0,0,0,1,0],5115)|
|E|.464754214267 baseline|1.106352696330 ([0,0,2,0,0,0],4719)|
Global best shear R2 .12126817400090761 keyD s[1,5,0,0,0,0],D4563,Rphi1.157844119309,RJ.040227680418,Rfull+.067322318160. Global best shear Rphi1.0539522456709673 keyB s[0,0,0,0,0,5],D4961,R2.455361709827,Rphi1.053952245671,RJ.336951677244,Rfull+.049197779637. KeyA best Rphi1.137264688178 s[6,1,1,0,6,4]D8129,R2.289542680636,RJ.136058877325,Rfull−.376338483294,Ea7.243353464315,Cfull.020465770663,target4.265339995449. Some shears negative RJ/Rfull (min Rfull−.586563 keyC? w2 JSON key n9bestR2_n9bestRphi best Rfull−.5865631453640505 s[0,3,3,3,0,5]D9663); no R2/Rphi≤0; no shear beat direct best R2 .050201623; best shear R2 .121268>direct; best shear Rphi1.053952<seven-lines1.067435. Witnesses full7×21 rank7/hitting823542 verified by w2 only; w5 did not fully re-evaluate.

## Theory (w3)
n21 dim7 tight; 18+3 shear theorem any φ, distinct shears modulo L-valued φ 7^12=13,841,287,201 but effective s∈F7^6=117649; verified 3 random φ on six-line K18 all823542 nonzero0 violations; D18/d3 formulas; general block triangular. n9 shear R2 .125286→.006291(95%); n18 Phase34 .109497→.040017(63.5%) still above direct .0125815; n21 split .09383; no shear drop below direct/n9 in w2 search; R2≤Rphi; support types4/prob crystal-specific; finite-state/KKT barriers; no all-n proof.

## w4 independent search (completed after w5 re-audit)
n21 shear family K21 rows [K18_i|φ_i]+line; MITM syndrome matching/evaluator validated n9 .006290758767,n12 K* order-min .043910864451,n18 n9bestR2² .012581517534,n21 shear baseline .093832728623,direct n12bestR2⊕n9bestR2 .050201623218. **363 n21 shears over3 K18 bases** (12 random s+greedy coordinate hillclimb3 steps for R2/Rphi each): **no R2 improvement over s=0 baseline; no R2/Rphi≤0; no R2 below n9 .006290758767.** Direct n12bestR2⊕n9bestR2 .050201623218 is best R2; full7×21 matrix in outputs/03_final_check.json hitting all823542 nonzero verified. Shear baseline s0 R2.093832728623,Rphi1.185353812532,D4563; best shear Rphi s[0,0,0,0,0,2],D4961,R2.455361709826,Rphi1.053952245685,RJ.336951677244,Rfull+.049197779637 (matches w2 keyB best Rphi1.053952245671 within rounding). Search not exhaustive117649/general7×21 covers. w4 outputs appeared after w5 re-audit, so w5 had not audited them; w4 self-verified hitting823542.

## Audit/open
w5 re-audit: **pass:false,audit_complete:false,core_checks_pass:true** only because w4 outputs appeared after its re-audit. Verified AB direct D4563; w1 AB/C/D/E/order scans; w2 five keys minima numeric (not fully re-evaluated), no R2/Rphi≤0/no drop below n9; w3 effective s∈F7^6/direct/theory match. w4 outputs now present (02_search21.json,03_final_check.json) but not audited by w5; lead/root may audit; w4 self-verified hitting823542 for direct/baseline vectors. w2 witnesses only w2-verified. Search not exhaustive: w2 926 evals/16807 s/key; w4 363 shears/3 K18. All float64, no exact cert, no all-n proof; no R2/Rphi≤0; no drop below n9; no finite-only Θ claim; corridor unchanged.

Files: PHASE36_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n21_direct/, w2_n21_shears/,
w3_n21_theory/, w4_n21_search/ (complete after w5 audit), w5_phase36_audit/.
