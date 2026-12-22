# LEDGER (Phase 29) — Pod E, task-155

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-29 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **n12 scan w2** | Expanded 712 n12 hitting 4D subspaces (4 direct n6 sums+8 Pod S n9shear⊕n3-line+700 greedy column covers; Hcube103–171). any_R2_le_0=False,any_Rphi_le_0=False. Min R2+.061494215949902 at direct_star_star K*⊕K*,D121,Ea3.540783115212,target2.085034771661,RJ−.040796239919,Rphi.656389156946,Rfull.096342222157. Min Rphi+.616071422755 at greedy_334,Hcube123,R2.27894357714,columns[(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),(1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),(2,2,6,1)]; initial .656389156946 superseded. Min RJ−.040796239919(K*⊕K* only); min Rfull−.274558079785 greedy_66. no R2/Rphi negative | **positive; lab scan** |
| W4 | **independent random/shear w4** | 14 random n12 planes R2 .297243044–.737302637 (min rand4d_7),Rphi .735546059–1.042555668 all positive; Rfull negative13/14 min−.257763332; negative_R2/Rphi empty. Partial shear search up to340 distinct hitting shears evaluated running min R2+.0527025402 positive (not saved labelled JSON); n9+n3 full/n6⊕n6 twists unfinished. Direct K6+2lines R2.352755895/Rphi.633801376 D117; K*+2lines .193249530/.633175904 D99; n9best+line .087541970/.668922238 D117. No negative | **independent positive; coverage partial** |
| W1 | **n12 D-trie/direct sums** | Vectorized D-trie filter3^12=531441 by4 constraints .054–.072s,total .061–.079s/candidate; D sizes169/121/143/117. K6+K6 R2.380506946052,Rphi.657640101119,RJ.211297533798,Rfull−.130694001638; K*+K* .061494215950/.656389156946/−.040796239919/.09634222216; K6+K* .221000581001/.657014629032/.08525064694/−.017175889739; n9shear+L3 .087541969856/.668922237954/.060428641/.084426996. H−L=8ln7−12lnθ=1.176138541482; additive≤9e−16. All R2/Rphi positive | **verified** |
| T1 | **theory/twists w3** | 4D hitting K≤F7^12 ↔ PG(3,7) 400 points/2400 vectors covering all3 classes F7*/± iff K∩{0,±1,±2}^12={0} iff18 affine hyperplanes ℓ_i=±3 cover K\{0}. 1500 random twists hits,12 evaluated min R2.383633561738/minRphi.834098222187. Triangular upper-block shear theorem; K6+K6 1500 random shears hitting,12 eval min R2.383634/Rphi.834098; K6+line+line160 shears min R2.324598/Rphi.734064; none negative. Shears alter D/trie/collision tails; RJ Jensen-before-log can go negative while R2 pointwise log/Rphi exact φ positive | **empirical/partial proof** |
| B1 | **n9 baseline** | Phase28 Pod S n9 shear R2+.006290758767 rows(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3),Rphi.516431574789,RJ−.0208225701,Rfull.003175785; n9 Rphi min+.429682791. Verified w1/w5. n12 best R2+.0527025402(partial)/+.06149421595(saved)>n9 .00629076; n12 best Rphi .616071423>n9 .429683; no n12 improvement | **baseline positive** |
| M1 | **Missing** | R2≥cn or Rphi≥cn or true H−L gap; or R2/Rphi≤0 hitting crystal (none; n12 coverage712+14+12+~340 shears, no exhaustive orbit classification; n9 minima lower); no invalid support-E L; no unconditional Theta bound | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; no proof/no unconditional Theta bound | **conditional** |
| A1 | **Audit w5** | PTC PASS3/3 docs present: n12.direct_sums_D_trie; bound.HminusL_n12; audit.phase29_member_claims; independently verified direct sums/H−L/audited w2 initial snapshot; w3/w4 absent at harness run but present final root; expanded results not in w5 harness | **audit PASS** |

## Verdict

- **n12 search: no R2≤0/Rphi≤0. Saved n12 min R2 `+.06149421595` at K*⊕K*;
  w4 partial-shear running min R2 `+.0527025402` positive (unsaved labelled).
  Overall n12 min Rphi `+.616071423` at w2 greedy_334. All n12 R2/Rphi
  positive; R_J/R_full negative on some (relaxations only).**
- **n12 did NOT beat n9 shear minima R2 `.00629075876`/Rphi `.42968279`;
  R2 margin remains tiny at n9, Rphi robust. Coverage limited; no proof; no
  counterexample. R2/Rphi only live entropy bounds; no invalid support-E L;
  no unconditional Theta bound; corridor unchanged; EOH out of scope.**
