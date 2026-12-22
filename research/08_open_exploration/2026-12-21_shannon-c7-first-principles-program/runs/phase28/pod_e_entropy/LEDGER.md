# LEDGER (Phase 28) — Pod E, task-152

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `verified`, `valid`, `refuted`, `unproved`, `open`, `negative`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-28 results | Status |
| :--- | :--- | :--- | :--- |
| S1 | **n9 3D hitting scan w2** | 5064 hitting 3D K≤F7^9 (64 distinct direct-sum reps+5000 greedy random column covers padded to9 rank3; sorted-column keys not signed-perm orbit quotient). any_R2_le_0=false, any_Rphi_le_0=false. Min R2 +.01686774718 at greedy_3113 columns [(4,1,1),(2,4,4),(6,5,5),(3,4,4),(0,4,4),(2,5,5),(2,2,3),(1,1,4),(3,6,4)], Hcube39, wtcounts{0:1,3:2,4:4,5:6,6:4,7:10,8:10,9:2}, Ea2.801243956,Λ.311249328,target1.649547815,RJ−.000315682<0,Rphi.519132699,Rfull.003175785. Min Rphi +.43268273728 at greedy_430 columns [(5,3,1),(6,5,4),(3,6,2),(5,0,3),(1,3,0),(1,4,4),(6,2,0),(3,0,1),(2,0,0)], Hcube41,R2.187077158,RJ.137854739,Rfull.001273647. Rfull≤0 3604/5064,min−.07717714482 greedy_1; RJ≤0 5 planes | **positive R2/Rphi; lab scan** |
| W4 | **Independent random n9 scan w4** | 12 distinct 3D hitting planes via randomized set-cover ~22s not exhaustive: R2 .135556655–.529991174 (min rand7), Rphi .451954401–.760472522 (min rand7), all positive; Rfull negative 11/12,min−.077177145(rand4/5/10),positive rand9 .067908218. D-trie verified n6 K/K*, n9 direct sums. No R2/Rphi≤0 | **independent positive** |
| W1 | **D-trie DP / direct sums** | Exact translation-invariant D-trie (D=K⊥∩{0,±1}^n,W_d=u^wt/Z,leaf W/Z); n6 K R2 .190253473026,Rphi .328820050559,RJ .105648766899,H−L .588069270741; K* R2 .030747107975,Rphi .328194578473,RJ−.020398119960; n3 R2 .081251211089,Rphi .152490662954; n9 K6+L3 R2 .271504684115,Rphi .481310713513; K*+L3 .111998319064/.480685241426; L3³ .243753633266/.457471988861; H−L 6ln7−9lnθ=.882103906111; D sizes n9 39/33/27,n6 13/11,n3 3; additivity 1e−12. All positive | **verified** |
| T1 | **Theory/structure** | 3D hitting K≤F7^9 = 9 column forms ℓ_i∈(F7^3)* cover every nonzero k (some ℓ_i(k)∈{3,4}); K∩D9={0},K⊂A9; uniform K⊥ size7^6=117649 exact P9 u1 minimizer; R2/Rphi via D-trie; R_J/R_full can be negative relaxations only; H−L positive .882103906. R2/Rphi positive all tested n6/n9; n9 min R2 .016867747<n6 .021955432; Rphi n9 min .432682737 (n6 .296847). No R2/Rphi≤0; no proof | **partial/empirical** |
| M1 | **Missing** | R2≥cn or Rphi≥cn or true H−L gap; or R2/Rphi≤0 hitting crystal (none in 5064 n9 + n6 4228); R_J/R_full positivity already refuted; no invalid support-E L | **open** |
| C1 | **Conditional chain** | uniform R2≥cn or Rphi≥cn ⇒ H−L≥cn ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ; no proof/no unconditional Theta bound | **conditional** |
| A1 | **Audit** | w1 exact D-trie verified; w2 5064 scan columns/minima/any flags; w4 12-plane independent docs present; w3 theory docs present; w5 PTC report PASS3/3 docs present independently verified direct sums/H−L/audited w2/w4 | **audit in progress** |

## Verdict

- **n9 3D hitting-plane scan 5064 planes: no R2≤0/R_phi≤0; min R2
  `.01686774718` (greedy_3113), min R_phi `.43268273728` (greedy_430); both
  positive, lower than n6 minima for R2. R_full≤0 on 3604 (min
  `−.077177145`); R_J≤0 on 5 (min `−.000315682`); relaxations only; H−L
  `.882103906`>0. w4 12 independent random planes all R2/R_phi positive.
  Direct sums/D-trie verified all positive.**
- **R2/R_phi remain the only live entropy lower bounds; no all-n proof; no
  counterexample to R2/R_phi; missing uniform quantitative lower bound;
  no invalid support-E L; no unconditional Theta bound; corridor unchanged;
  EOH out of scope.**
