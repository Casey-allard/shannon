# LEDGER (Phase 32) — Pod E, task-164

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-32 results | Status |
| :--- | :--- | :--- | :--- |
| G1 | **L=ln3 sharp mean+variance envelope** | G=ln[(d²e^{v/d}+v e^−d)/(d²+v)],d=L−μ sharp (w2/w3 LP err≤5.7e−8). n9 RJ−.0208225701,R2+.006290758767,gap.027113328867,ΣG .019878462866,RJ+ΣG−.000944107234<0 short .000944107234. Per-level EC/mu/VarY/g/G listed in results; levels5,7,8,9 deterministic; active maxsupport all3→L_i=ln3 identical. Naive class sum .0000172 weak. w1/w3/w4 reproduce | **insufficient at n9; verified** |
| S1 | **Support-conditioned barG** | Valid: partition support s=1,2,3,Y∈[0,ln s],μ_s,v_s,G_s=G(μ_s,v_s;ln s)≤g_s; barG=μ+lnΣ mass_s exp(G_s−μ_s)≤μ+lnΣ mass_s E_s[e^−Y]=g. n9 ΣbarG .027110716433, residual gap−barG 2.6124e−6, RJ+ΣbarG +.006288146333>0 ⇒ certifies R2≥.006288146333 at n9 (float64). Gcond [0,.002319436706,.017281463891,.000723915955,0,.006785899881,0,0,0]. Residual only level4 support2 internal variance; other conditional variances0 | **valid; closes n9** |
| A1 | **w4 all13 crystals** | RJ+ΣbarG>0 all: n9best+.006288146333(min),n6K*+.030747108,n15K*+n9best+.037035254,n12K*+K*+.061494216,n9K*+line+.111998319,n6K+.190253473,n9K6+line+.271504684,n12K6+K*+.221000581,n12K6+K6+.380506946,n15K6+n9best+.196541619,n15K*+K*+line+.142745427,n9 3lines+.243753633,H n3+.081251211. any_Gcond_gt_g=False all; negative list empty; docs updated | **all tested certified** |
| W2 | **w2 stratified flag** | G_stratified exceeds g (level2 .002918>.002319) due inconsistent class means/moments (s2μ .069687 vs w3 .336584); w2 stratified NOT accepted; w2 corrected via script05 valid Gcond matching n9 .027110716433/RJ+.006288146333; docs present | **flagged invalid stratified** |
| M1 | **Missing** | Uniform all-n proof sumg≥cn/R2≥cn/Rphi≥cn; distribution-free support-aware envelope with crystal-independent class masses; interval/rational cert; w2 docs corrected; w5 PASS2/2 docs present; no invalid support-E L; no unconditional Theta bound | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ | **conditional** |
| A2 | **Audit w5** | w5 PTC PASS2/2 docs present: independently n9 base short .000944107234, valid support Gcond .027110716433/RJ+.006288146333, all13 w4 positive, flagged w2 invalid stratified .036474842212>gap; w3/w4/w2-corrected agree; w1 global match | **partial audit** |

## Verdict

- **Root L=ln3 sharp mean+variance envelope short `.000944` at n9; verified
  insufficient.**
- **Valid support-conditioned barG closes n9: ΣbarG `.027110716433`, residual
  `2.6124e−6`, R_J+ΣbarG `+.006288146333>0`, conditionally certifying R2
  positive at n9. All13 tested crystals have R_J+ΣbarG>0 (min n9
  `.006288146333`), no barG>g. Not a uniform all-n proof (crystal-specific
  masses/moments; no c n/interval cert). w2 invalid stratified flagged/corrected; w2/w5 docs present. R_J/R_full already refuted; R2/Rphi live; no invalid
  support-E L; no unconditional Theta bound; corridor unchanged; EOH out of
  scope.**
