# LEDGER (Phase 8) — Pod E, task-88

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `conditional`, `unproved`, `lab`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-8 results | Status |
| :--- | :--- | :--- | :--- |
| G1 | **Entropy-gap lemma** `H>=(17/16)L_n` | Target for all n, s∈[u1,3/5], global minimizers. All known window candidates pass; tightest u1 hyperplane H=H2=ln49, L=3lnθ, margin +.06917303; outside n2 crystal s=.7 fails −.004812; s=1 fails. No proof; no certified-global violation | **unproved** |
| G2 | **Exact reductions** | I_q=L_n−nΛ ln(1/s)<=L_n; H>=17/16 L_n ⇒ nΔ>=L_n/16>=I_q/16 ⇒ TRMI(1/16); Phase-7 integration conditional Θ≤3.3141480544. H2=L_n+ln(1/q_x); H2>=17/16L_n ⇔ q_x<=m_n^{1/16} ⇔ ||p||²<=m_n^{17/16}. Constant H>=17/16 n lnθ=1.27421575n suffices; H>=2/3 n ln7=1.29727343n stronger and gives TRMI(β0=.0817265571)>1/16. H>=L_n+c n gives TRMI(beta<=c/lnθ); beta=1/16 needs c>=lnθ/16=.07495387. u1-face H2 floor ||p||²<=7^{-2n/3} is u1-only | **proved conditional reductions** |
| G3 | **Known candidate margins** | u1 hyperplane tightest: H=H2=3.89182030, L=3.59778566, gap17 +.06917303, H2gap17 +.06917303, norm² 1/49=.02040816≤m^{17/16}=.02186983 (margin .00146167), qx=.74525068≤m^{1/16}=.79862674 (margin .05337606). H×H n6: gap17 .13834606, gap23 0, norm margin .00006180, qx margin .08240609. H deformation s=.6 non-global KKT: H=H2=ln49 equality floors, gap17 .13827530, qx=.698324; fails TRMI(1/8) ratio .116944948. S62 .197186/.133268 (H2 gap17); S65 .228209/.157033; p* .265869/.126196; n2 S20 .214796/.135013; p1 .253422/.191767; p2 .298103/.213444; p1⊗p2 .551525/.405211; p2⊗p2 n4 .429591/.270026. Outside n2 s=.7: H=2.481728, L=2.340274, gap17 −.004812 FAIL, gap23 −.112817, norm² .087907>m^{17/16}=.083197, qx .912832>m^{1/16}=.863927; s=.8 fails; s=1 code10 H=0 gap17 −.143912 qx=1 fails | **exact/lab; all window pass** |
| G4 | **Proof obstructions** | Atom cap p_x≤m ⇒ ||p||²≤m only, weaker by m^{-1/16} (~6.8–12%); support |supp|≥1/m no improvement (cap-filled extremum qx~1 fails); water-filling cap+collision minH exceeds target at tested points (hyperplane +.069173, H def +.138275, S62 +.135842, S65 +.158786, p* +.127566, S20 +.145635); proving qx<=Q_cap(m) closes; no such bound beyond qx≤1. Nonlinear u1 face p1,p2 Fourier support not additive, linear polynomial method insufficient; need nonlinear positivity/entropy inequality. s>u1 needs global optimality beyond KKT/SOSC (p_H KKT non-global saturates H/H2 floors) | **negative/obstructions** |
| G5 | **u1-face search (w2)** | No violations of ||p||²>m^{17/16}, qx>m^{1/16}, H<17/16L, H<2/3 nln7, H2<17/16L: n1 all7 vertices; n2 400 random LP vertices max norm² .0610242, max atom .090852=m cap, max norm/qx ratio .78032, min H2 margin +.24805; n3 357 points (56 affine cosets+uniform+300 LP vertices) min H=ln49 equality, max norm² 1/49, max atom .0273843=m cap attained, max norm/qx ratio .933165, min margins +.069173; n4 40 sampled hyperplanes+80207 products max norm² .00471125, max atom .00291545, min H 5.419458, min margins +.32260/.26094; n5 5 hyperplanes. n4 full-face not enumerated (dim1776,N2401) | **negative coverage; open** |
| G6 | **Global search (w4)** | All known window candidates pass. Targeted n3 FISTA best energies at s=.5552,.556,.56,.57,.58,.59,.60:.0273917130,.0274161659,.0275362449,.0276806425,.0278496152,.0280413002,.0282464671,.0284379907; pHtie=False; gap17 .5509→.2659, gap23 .4814→.1566, beta .2400→.1453. p_H tie at .5552/.5560 artifact (E(pH)=.0273934186371 vs E(p1⊗p2)=.0273917200142 diff +1.699e-6 at .5552; +4.256e-4 at .60); pH non-global; n4 known products pass; numeric search not global certificate | **negative coverage; global-min TRMI strictly (u1,.6] open** |
| G7 | **u1 face n=1 exact (w3)** | 7 vertices; max norm² .230851008 < .273275883=7^{-2/3}; min H=1.527637785>1.297273433; min H2−17/16L=+.191767; all pass. Linear Fourier theorem: linear K⊆A_allowed ⇒ dim K<=n/3, H≥(n−dimK)ln7≥(2/3)nln7; sharp H/H×H. Products n4 pass | **exact finite + linear subclass proved** |
| A1 | **Audit (w5)** | Phase-8 PTC harness PASS 5/5 checks: constants; entropy_gap table (16 rows); exact reductions; member claims; inventory. w1/w4/w5 tables agree; w2 no violations 7/400/357 sampled; w3 n=1 exact consistent; w4 pH artifact corrected | **audit PASS** |
| O1 | **Carried** | TRMI(1/8)/RENI/LP refuted at u1; all-KKT/SOSC refuted s>u1; weak-TRMI reduction conditional; lower bound min known ratio .0934110919; global cert K1 n=2 .092765173 gap .000491897 (.52746%), p*/n2 s<1/n4 open | **negative/carried** |

## Verdict

- **No proof of H>=(17/16)L_n or H>=(2/3)n ln7** for all window global
  minimizers, and no certified-global violation. Tightest candidate u1
  hyperplane: margin +.06917303 in H−17/16L, H=H2=ln49 saturates stronger floor;
  norm² margin .00146167, qx margin .05337606. All known window candidates pass;
  outside crystals fail. u1-face H2 floor is u1-only; s>u1 separate (p_H is KKT
  non-global saturating H/H2 floors but failing TRMI(1/8)).
- **If proved**, H-gap gives TRMI(1/16) ⇒ conditional Θ≤3.3141480544 (Phase-7
  integration; any positive beta would give Θ<θ); still unproved/conditional.
- Corridor unchanged; no unconditional Theta claim; EOH out of scope.
