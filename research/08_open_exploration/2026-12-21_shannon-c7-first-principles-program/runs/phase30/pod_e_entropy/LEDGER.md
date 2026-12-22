# LEDGER (Phase 30) — Pod E, task-158

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-30 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **n15 scan w2** | 268 n15 hitting 5D K (8 direct-sum bases lead/K*×n9shear both orders, lead/K*×lead/K*×line3;160 random triangular shears n9shear⊕K6/K*;100 random shears K6⊕K6⊕line; D363–507). any_R2_le_0=False,any_Rphi_le_0=False. Min R2+.037037866742 at direct K*⊕n9shear D429,Rphi.8446261533,=.030747108+.006290759. Min Rphi in w2+.808879819899 at K*⊕K*⊕line D363,R2.1427454270; superseded by w4 twist. No negative R2/Rphi examples | **positive; lab scan** |
| W4 | **independent shears w4** | 311 distinct hitting shears evaluated,335 hits,320 rows,~19.6s around5 bases. Min R2+.03703786674205345 K*+n9best D429,Rphi.844626153262,Rfull.051346895947. Overall n15 min Rphi+.7775326457677765 at n12(K*+2lines)+line_sh26 D363,R2.283953109013,Rfull.177593433246,Ea4.30503107832,target2.535071818666,Cfull.066359705478. negative_R2=[],negative_Rphi=[]. n12(K*+2lines)+line D297 R2.274500741,Rphi.785666567. All positive | **independent positive** |
| W1 | **MITM D-trie/direct sums** | Meet-in-middle 7+8 split 3^7+3^8=8748 halves matched by5 syndromes; D-filter.012–.014s,total.058–.063s/candidate. Direct sums additive≤1.4e−14: K6⊕n9shear D507 R2.196544231793,Rphi.845251625348,RJ.084826196800,Rfull−.062171215949; K*⊕n9shear D429 .037037866742/.844626153262/−.041220690059/.051346895947; K6⊕K6⊕L3 D507 .461758157141/.810130764072/.292548744887/−.049442790548; K*⊕K*⊕L3 D363 .142745427039/.808879819899/.040454971169/.177593433246; Hline^5 D243 .406256055443/.762453314768. H−L=10ln7−15lnθ=1.470173176852. All R2/Rphi positive | **verified** |
| T1 | **theory w3** | 5D hitting K≤F7^15 iff PG(4,7)2801 points/16806 nonzero vectors coord values cover all3 classes F7*/± iff K∩{0,±1,±2}^15={0} iff18 affine hyperplanesℓ_i=±3 cover K\\{0}; |K⊥|7^10=282475249 uniform exact P15 u1 minimizer. Triangular upper-block shears preserve hitting; direct sums positive (K6bestR2⊕n9shear R2.028246191/Rphi.813278979 smallest direct,>n9; line^5 .406256055/.762453300; n12bestR2⊕line .125162076/.807334760; n12bestRphi⊕line .429851083/.726389804). Shears/order alter D/trie/collision tails/target, inflate RJ Jensen gap; R2 fragile .00629,Rphi robust .42968; dimension not monotone | **empirical/partial proof** |
| B1 | **n9/n12 baselines** | Phase29 synthesis n9 PodS shear R2+.006290758767/Rphi.516431574789/RJ−.0208225701/Rfull.003175785,n9 Rphi min+.429682791149. n12 PodS best R2+.043910864451 (order-min K*⊕K*,RJ.005354764,Rphi.6548441,Rfull.096342222); n12 best Rphi+.573899143626 (R2.348599872,RJ.272202479,Rfull−.047301849). n15 best R2.0370378667>n9 .00629076; n15 best Rphi.777532646>n9 .42968279; no n15 improvement | **baseline positive** |
| M1 | **Missing** | R2≥cn or Rphi≥cn or true H−L gap; or R2/Rphi≤0 crystal (none); full greedy F7^5 column-cover search not completed; coverage nonexhaustive; no exact global cert; R_J/Rfull negativity relaxations only; no invalid support-E L; no unconditional Theta bound | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; no proof/no unconditional Theta bound | **conditional** |
| A1 | **Audit w5** | PTC PASS3/3 docs present: n15.direct_sums_D_trie; bound.HminusL_n15; audit.phase30_inventory. Independent direct sums verified incl Hline^5 R2.406256055443/Rphi.762453314768 D243; H−L1.470173176852. Audited w1 trie15 matches,w2 268 planes min R2.037037866742/minRphi.808879819899/any false,w3 counts,w4 311 shears/335 hits min R2.037037866742/minRphi.777532645768 at n12(K*+2lines)+line_sh26,negative lists empty | **audit PASS** |

## Verdict

- **n15 5D hitting search: no R2≤0/Rphi≤0. Best n15 R2 `.037037866742` at
  direct K*⊕n9shear (w2/w4); overall n15 min Rphi `.777532645768` at w4
  n12(K*+2lines)+line_sh26. All n15 R2/Rphi positive; R_J/R_full negative on
  some (relaxations only); H−L `.1.470173176852` positive.**
- **No n15 improvement: n15 best R2 `.0370378667` > n9 `.0062907588`; n15
  best Rphi `.777532646` > n9 `.429682791`. R2 margin tiny at n9, Rphi
  robust; dimension not monotone. Coverage limited 268+311 shears etc; no
  exhaustive classification; no all-n proof; no R2/Rphi counterexample. R2/
  Rphi only live entropy bounds; no invalid support-E L; no unconditional
  Theta bound; corridor unchanged; EOH out of scope.**
