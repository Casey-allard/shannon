# Pod S — Phase 51 BLOCKER/VERDICT (task-222, tree-6be26c8968d658d3)

**NO Rphi below n12 D141 record .5692533082091198 and NO Rphi≤0 counterexample.**
Best n15 found **.7217439711627698** (D141⊕L3 split s[0,0,0,0],D423,R2
.422840446769817,RJ.3495944416017722,Rfull.03394936174938046,Ea4.576529394707505,
target2.6949470247123837,Cfull.06529130629110999). Best n18 found
**.8661007125431222** (D141⊕K6min direct Φ=0,D1551,R2.5135440256307731,RJ
.4142342499632097,Rfull.0008692617392740409,Ea5.582672989202183,rank6,hitting
all117648 nonzero/0bad). Both exceed D141 .569253; Rphi grows additively with
added factor; D141 remains best relevant n12; n9 .429682791149 global best.

w1 n15 shear scan PARTIAL at wrap: rows count200 of2401,seconds32.05; best of
first200 s[0,0,0,0] Rphi.7217439711627698,R2.422840446769817,D423; bestR2
.40884467110036304 at s[0,3,4,3],Rphi.8099690518248304,D549,RJ.3031815300325,
Rfull−.1738868315935. No row below D141/no≤0. Full2401 pending; docs fallback.
D423 confirmed w5; w3 printed D625 stale metadata bug (block D141×D3=423);
w3 R2/Rphi/RJ/Rfull/Ea/target/Cfull match w1 valid.

w2 n18 baseline D141⊕K6min D1551,Rphi.8661007125431222,R2.5135440256307731,RJ
.4142342499632097,Rfull.0008692617392740409,Ea5.582672989202183; K6star
.8974478866596076,R2.3723363436561593; K6bestR2 .8966753583821037,R2
.3635446679066301. **Twist search234 evals(90 random Φ+144 single-entry hill
checks,K6min,φ_i∈F7² 8 params): best Rphi direct Φ0 .8661007125431222, no
improve,hill_steps0; best twisted R2 .42607559575840437 at Φ[[6,0,6,3,5,1],
[4,0,4,2,1,3],[2,0,2,1,4,5],[2,0,2,1,4,5]],Rphi.9476429176202599 worse.** No
Rphi≤0/no lower. K6min only234 evals not exhaustive; no K6star/other twists;
no order/column mutations/two-line twists. docs present.

w3 structure: n15 D141→12+3 shear, D3∩L⊥={0,±v},v=(1,1,6),u³; D15 depends
effective s=v·φ∈F7⁴. Split s0 D141⊕H3 product D423,Z4.349988393135,Ea
4.576529395,target2.694947025,Cfull.065291306,Rfull.033949362; R2.422840446770
(D141.341589236+H3.081251211); Rphi.721743971163(D141.569253308+H3.152490663);
RJ.349594442; EC[.533201219,.559679249,.595346567,.561310722,.862438010,
.941838808,1,1,1,1,1,1,.587847183,1,1]; ranks split K15=5,first12=4,last3=1 MI0;
nonzero s rankB3=2 MI=ln7. **145 sampled shears(all24 neighbors+120 random):
all Rphi>split .721743971; neighbor min .774837042 s[0,0,0,2]/[0,0,0,5],D459,
R2.473897358; random min .771842871 s[5,5,0,0],D429,R2.378597394,RJ.303850814,
Rfull−.033136448,Ea4.740511,target2.791510.** Some lower R2(.422840→.378597)
raise Rphi; s0 strict local min sampled; only145/2401 tested; no≤0.
**w3 D625 label wrong; D423 correct (w5 resolved).** n18 D141⊗K6min Rphi
.866100712555,R2≈.389241230? vs w2 D141⊕K6min R2.513544025631; both Rphi~.8661
additive,D1551; D141⊗K* .897447886682,R2.372336343656. Both>D141; per-level
.8661/18=.0481167>D141.0474378,n15 split .0481163. 15+3 n18 16807 shears untested.
Rphi≥R2; D141 gap .227664,n15 split gap .298904=D141+.071239; equality uniform
support. No structural lower bound/no all-n proof/all-n; Rphi≤0 needs avg h≤0
realizable flow; no candidate.

w4 independent n15 COMPLETE: all2401 s∈F7⁴ over L3=(1,2,3)+343 sampled s4=0 for each other7 hitting L3 lines=4,802 n15 evals~92s; **best Rphi .7217439711627707 s[0,0,0,0],line h3=(1,2,3),D423,R2.42284044676981836,RJ.3495944416017709,Rfull.033949361749381346,Ea4.576529394707504,target2.694947024712383,Cfull.06529130629110999; direct sum; NO shear improves Rphi.** Other7 lines samples all best s0000. Best R2 line-h3 .378597393832 at s[5,5,0,0]. No beat D141/no Rphi≤0/no R2≤0. n18 twist not run by w4 (w2 covers). w4 docs/outputs present.

w5 semi-audit final pass:true,audit_complete:true: D discrepancy resolved
w1 D423 correct/w3 D625 metadata bug; w1 partial200; w2 twists no improve; w3
ranks qualitative; w4 n15 completed (not yet in w5 audit); no Rphi<.569253/no≤0; semi-audit only
no full independent recompute. w2/w3 docs present; w1 partial fallback; w4 docs present. Open: w1 n15 scan saved only200 (w4 completed family); n18
twists234 evals K6min only; 15+3 16807 shears untested; no lower/no≤0;float64
only;no exact cert;no all-n proof;no finite-only Θ; corridor unchanged
3.2588407547461085≤Θ(C7)≤3.3176672073940954.
