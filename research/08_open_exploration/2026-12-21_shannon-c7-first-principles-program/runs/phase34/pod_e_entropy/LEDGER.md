# LEDGER (Phase 34) — Pod E, task-170

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-34 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **n18 scan w2** | 48 n18 6D hitting planes (18 block/direct-sum bases+10 shears n9⊕n9+12 shears n9⊕n6⊕line+12 shears n6³; MITM D1287–2197,Hcube1287–3035). any_R2_le_0=False,any_Rphi_le_0=False. Min R2+.012581517534 at n9best² D1521,Rphi1.032863149578=2×.516431574789,RJ−.0416451402,Rfull.006351570,Ea5.602488. Min Rphi+.984583735418 at n6K*³ D1331,R2.092241323925. All shears above direct; no drop below n9 .006290758767/global Rphi min .429682791149. Other bases listed results. w5 min RJ−.06119436,minRfull−.9153307374 shear_n6lead3_3 | **positive; no drop** |
| W1 | **MITM D-trie/direct sums w1** | split9+9 39366 half offsets vs3^18; D-build.09–.27s,total.68–1.62s/candidate; D1331–2197; additivity≤1.3e−13. n9best² D1521 R2.012581517534206,Rphi1.03286314957801,RJ−.0416451402,Rfull.006351569738; n9 Rphi-best pair D1681 R2.522902975303/Rphi.859365582298; mixed D1599;K6+K*²D1573;K6³D2197;K*³D1331;n15best+lineD1521; Hline^6 D729 R2.487507266532/Rphi.914943977722. All positive. w5 independent matched | **verified** |
| T1 | **PG(5,7)/direct sums/corrections w3** | n18 6D hitting⇔PG(5,7)19608 points/117648 nonzero vectors; coord values cover all3 classes F7*/± iff K∩{0,±1,±2}^18={0} iff 2n=36 affine hyperplanes ℓ_i=±3 cover K\\{0}; |K⊥|7^12=13841287201 uniform exact P18 u1; H−L1.7642078122. H-periodic q∈Δ_{7^6} face; triangular shears preserve; dimension not monotone. Direct sums K6+n12bestR2 .234164337/.983664151;K6+n12bestRphi .538853345/.902719194;n15bestR2+line .109497402/.996344285;n9best+K6+line .277795443/.997742285;K*³.092241324/.984583735;K6³.570760419/.986460152;K6+K6+K*.411254054/.985834680;K6+K*².251747689/.985209208. Corrections: hyperplane count2n(36 n18,30 n15; earlier18 n15 wrong); phase30 K6bestR2⊕n9shear Rphi .813278979 paired different n6 orbits→corrected .843853625,R2 .028246190993 unchanged | **proved/empirical** |
| W4 | **independent perms/shears w4** | docs present after salvage. perms40 minR2.012581517534206554/minRphi.973515619140342; >=50 distinct hitting shears minR2.012581517534205666,minRphi.9619959532215581 at n9(K6+line)⊕n9(K*+line); direct remains best; killed deadline; no dense random6D cover; no negative | **partial log only** |
| B1 | **Baselines/dimension** | n9 R2.006290758767/Rphi.516431574789/global Rphi min.429682791149; n12 PodS bestR2.043910864451/Rphi.573899143626; n15 bestR2.028246190993/Rphi.72638980658; n18 minR2.012581517534/Rphi.984583735418. No n18 drop; R2 twice n9; Rphi>2×n9 min; R2 fragile,Rphi robust; no uniform proof/counterexample | **positive; no drop** |
| M1 | **Missing** | full greedy F7^6 cover not completed; structured/nonexhaustive; no exact/global cert; no uniform proof; no R2/Rphi counterexample; w4 salvage docs present; no dense random6D cover; no invalid support-E L; no unconditional Theta bound | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |
| A1 | **Audit w5** | PTC PASS3/3 docs present: n18.direct_sums_D_trie; bound.HminusL_n18; audit.phase34_member_claims. independent n18 direct sums incl Hline^6, H−L1.764207812223; audited w2 48 planes minR2.012581517534/minRphi.984583735418, w3 counts/corrections,w4 partial log; w1 JSON present final root | **audit PASS** |

## Verdict

- **n18 6D hitting-plane search: no R2≤0/Rphi≤0; no drop below n9 R2
  `.006290758767`/global Rphi min `.429682791149`. Min n18 R2
  `+.012581517534` at n9best⊕n9best (=2×n9); min n18 Rphi `+.984583735418`
  at n6K*³. Shears above direct minima; dimension not monotone; R2 fragile,
  Rphi robust. w4 partial log only.**
- **No all-n proof; no R2/Rphi counterexample; missing full greedy cover/
  exact cert; R_J/R_full already refuted; no invalid support-E L; no
  unconditional Theta bound; corridor unchanged; EOH out of scope.**
