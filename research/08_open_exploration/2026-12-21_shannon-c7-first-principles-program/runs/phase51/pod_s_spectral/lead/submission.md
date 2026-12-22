# Pod S lead submission — Phase 51 (task-222)

- Claimed task-222; same five workers under runs/phase51/pod_s_spectral/.
- **No Rphi below n12 D141 record .5692533082091198 and no Rphi≤0
  counterexample.** Best n15 .7217439711627698 (D141⊕L3 split s0,D423,R2
  .422840446769817,RJ.3495944416017722,Rfull.03394936174938046,Ea
  4.576529394707505,target2.6949470247123837,Cfull.06529130629110999); best
  n18 .8661007125431222 (D141⊕K6min direct Φ0,D1551,R2.5135440256307731,RJ
  .4142342499632097,Rfull.0008692617392740409,Ea5.582672989202183,rank6,
  hitting117648/0bad); both additive above D141.
- w1 n15 shear scan PARTIAL rows200/2401,seconds32.05: best first200 s0
  .7217439711627698,R2.422840446769817,D423; bestR2.40884467110036304 at
  s[0,3,4,3],Rphi.8099690518248304,D549; no row below D141/no≤0; full2401
  pending; docs fallback. D423 correct.
- w2 n18 twists: K6star Rphi.897447887,R2.372336344; K6bestR2 .896675358,
  R2.363544668; twist234 evals(90 random+144 hill,K6min,φ_i∈F7²) no Rphi
  improvement,best direct Φ0 .8661007125431222; best twisted R2
  .42607559575840437 at Φ[[6,0,6,3,5,1],[4,0,4,2,1,3],[2,0,2,1,4,5],
  [2,0,2,1,4,5]],Rphi.9476429176202599 worse; no lower/no≤0; docs present.
- w3: n15 shear D3∩L⊥={0,±v},v(1,1,6),u³; D15 effective s=v·φ. Split s0
  D141⊕H3 D423,Z4.349988393135,Ea4.576529395,target2.694947025,Cfull.065291306,
  Rfull.033949362,R2.422840446770,Rphi.721743971163,RJ.349594442,EC[...],
  ranks K15=5,first12=4,last3=1 MI0; shear rankB3=2 MIln7.145 sampled shears
  all Rphi>split; neighbor min.774837042(s[0,0,0,2]/5,D459,R2.473897358);
  random min.771842871(s[5,5,0,0],D429,R2.378597394,RJ.303850814,Rfull
  −.033136448); some lowerR2 raiseRphi. **w3 printed D625 stale/wrong
  metadata bug; true D423 (w5 resolved),metrics valid.** n18 products
  D141⊗K6min .866100712555,D141⊗K* .897447886682; Rphi≥R2; gaps;per-level
  Rphi n9.0477425,D141.0474378 best,n15 split.0481163,n18prod.0481167; no
  structural lower bound/no all-n; docs present.
- w5 semi-audit final pass:true,audit_complete:true updated: D discrepancy
  resolved w1 D423 correct/w3 D625 metadata bug only; w1 partial200; w2 no
  improve; w3 qualitative; w4 pending/no output; no Rphi<.569253/no≤0;
  semi-audit only no full independent recompute.
- w4 independently completed n15 shear scan: all2401 s∈F7⁴ over L3=(1,2,3)+343 sampled s4=0 for each other7 hitting L3 lines=4802 evals~92s; **best Rphi .7217439711627707 s[0,0,0,0],h3,D423,R2.42284044676981836,RJ.3495944416017709,Rfull.033949361749381346,Ea4.576529394707504,target2.694947024712383,Cfull.06529130629110999; NO shear improves Rphi.** Other7 lines best s0000; bestR2.378597393832 at s[5,5,0,0]. n18 not run by w4 (w2 covers); docs present. w4 completed after w5 audit, not re-audited.
- Open: no Rphi below .569253308209/no≤0; w1 n15 saved only200 (w4 completed family);
  w2 twists234 K6min only; n18 15+3 16807 shears untested; no structural
  lower bound; float64 only; no exact/interval cert; no all-n proof; no
  finite-only Θ claim; corridor unchanged.
