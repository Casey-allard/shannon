# LEDGER (Phase 27) — Pod E, task-149

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `verified`, `refuted`, `valid`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-27 results | Status |
| :--- | :--- | :--- | :--- |
| L1 | **Lead K n6 hitting crystal** | K basis v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6) from pairs; K size49 every nonzero coord in{3,4} hitcounts1:24,2:16,3:4,4:4; K∩D6={0}; K⊥2401; Fourier support exactly K⊂A6; W^{⊗6}p=θ^-6 1 residual7.59e−19, energyθ^-6, KKT equality all states ⇒ exact u1 minimizer. Ea2.01228718899063,target1.18496067764987,Cfull.326405868418297,Rfull−.065347000818783<0,RJ.105648766899351,R2.190253473025412,Rphi.328820050558503,EH1.77302994839,Ephi1.51378072821,H−L=ln2401−6lnθ=.588069270740073 (2401=7^4; brief typo4.47989 corrected). EC[.494144,.826585,.728297,.924795,1,1],Ephi[.725260,.253585,.428182,.106754,0,0],Hcube13. Only R_full negative; RJ/R2/Rphi/H−L positive | **verified exact** |
| K* | **R_J positivity REFUTED on P6** | K* basis v1=(4,2,1,4,3,0),v2=(4,3,1,1,0,2); all48 nonzero hitting{3,4}; K∩D6={0}; K⊥2401; uniform p∈P6 exact u1 global minimizer (w2,w5 independently). Ea1.7703915576,Λ.2950652596,target1.0425173858,Cfull.33598508936,Rfull+.04817111108,EC[.7346970641,.7376848874,.6928428331,.9582643319,1,1],RJ−.02039811996<0,R2+.03074710797,Rphi.32819457847,H−L.5880692707. R_J≤R2 holds; R2/Rphi positive; refutes R_J relaxation only not H−L/TRMI | **refuted R_J positivity** |
| S1 | **n6 scan w2** | 647 distinct hitting 2D subspaces (64 direct sums+lead+582 random; GL2 RREF reps not signed-perm orbit-quotiented): 96 R_full<0; min Rfull lead K −.065347 (no further); min RJ −.02039811996 at K*; min R2 +.02195543223; min Rphi +.29684740434; no R2/Rphi≤0; nonexhaustive | **lab negative-coverage** |
| S2 | **n9 limited w4** | 8 n3 lines Rfull .0812512111; K6⊕line 8 variants K⊥117649,mθ^-9,Ea2.7765351521,Cfull.1918767702,Rfull+.0159042103,additive RJ.1868999781,R2.2715046841,Rphi.4813106630; line³ 5 combos Ea2.292743889,Cfull.203139010,Rfull+.24375363,additive RJ=R2=.24375363,Rphi.45747199; all positive no n9 negative in 13 constructions; not exhaustive 3D sweep | **limited positive** |
| T1 | **Theory/meaning** | hitting K⊂A6 and K∩D6={0} -> uniform K⊥ Fourier support K allowed, energyθ^-6, KKT equality => exact u1 minimizer; negative R_full or R_J at global minimizer kills that valid relaxation only; actual H−L=.58806927>0; R2/Rphi positive all tested incl K,K*; any all-n proof must target R2/Rphi/true gap not R_J/R_full positivity; R_J≤R2 preserved; no invalid support-E L | **proved/obstruction** |
| M1 | **Missing** | R2≥cn or Rphi≥cn or true H−L gap; or find R2/Rphi≤0 hitting-plane crystal; all-n proof absent | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; no proof/no unconditional Theta bound | **conditional** |
| A1 | **Audit** | w1 exact K/Kperp/P6/values; w2 K*/647 scan+independent script; w3 theory (README/output; submission status see ROSTER); w4 n9 limited docs present; w5 PTC PASS5/5 independent K* confirmed Ea1.77039155761,target1.04251738583,Cfull.335985089360,Rfull.048171111078>0,RJ−.020398119960<0,R2.030747107974>0,Rphi.328194578472>0,H−L.58806927074 | **audit PASS** |

## Verdict

- **Lead K verified exactly: exact u1 P6 minimizer; R_full=−.065347<0,
  R_J=.105649,R2=.190253,Rphi≈.32882,H−L=.58806927 positive.**
- **w2 K* independently confirms R_J=−.02039812<0 on u1 P6 global minimizer;
  R2=.030747>0,Rphi=.328195>0,H−L=.58806927>0. R_J positivity on u1 face is
  REFUTED (relaxation only); R2/Rphi positivity not refuted. n6 scan 647:
  96 Rfull<0, min R_J K*, min R2/Rphi positive. n9 limited 13 constructions
  all positive; full n9 not swept.**
- No all-n proof; missing R2/Rphi≥cn or true gap; no unconditional Theta
  bound; corridor unchanged; EOH out of scope.
