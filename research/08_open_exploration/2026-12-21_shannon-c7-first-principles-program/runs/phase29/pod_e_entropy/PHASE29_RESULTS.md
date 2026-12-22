# PHASE 29 RESULTS — Pod E: n12 4D hitting-plane search; R2/R_phi stay positive (best n12 R2 .0614942, Rphi .6331759); no n12 improvement on n9 shear min R2 .00629076

**Program:** Shannon C7 first-principles program · **Phase:** 29 (goal round 28)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-155`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **No `R2≤0` or `R_phi≤0` found among n12 4D hitting subspaces** (w2 expanded 712 planes: 4 direct n6 sums +8 Pod S n9shear⊕n3-line +700 greedy covers, Hcube103–171; w4 14 independent random; w3 12 evaluated random twists; w1 direct sums). **All n12 R2/Rphi positive.**
2. **Best n12 R2 found: `+.061494215949902` (w2/w4/w1) at `K*⊕K*`**
   (D121; E[a]=3.540783115212; target=2.085034771661; R_J=−.040796239919;
   R_phi=.656389156946; R_full=.096342222157). w2 same plane min R2/min Rphi.
   **Overall n12 min Rphi `+.616071422755` at w2 greedy_334** (columns [(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),(1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),(2,2,6,1)], Hcube123, R2=.27894357714, positive); w4 independent min Rphi `.633175904380069` at `K*+line+line` superseded by greedy_334. w2 initial snapshot min `.656389156946` also superseded.
3. **n12 direct sums verified exact/additive (w1/w5):**
   `K6⊕K6` R2 `.380506946052`, Rphi `.657640101119`, R_J `.211297533798`,
   R_full `−.130694001638`, D169; `K*⊕K*` above D121; `K6⊕K*` R2
   `.221000581001`, Rphi `.657014629032`, R_J `.08525064694`, R_full
   `−.017175889739`, D143; `n9shear⊕L3` R2 `.087541969856`, Rphi
   `.668922237954`, R_J `.060428641`, R_full `.084426996`, D117. All positive
   R2/Rphi; Rfull negative at K6⊕K6/K6⊕K*, R_J negative at K*⊕K*.
   `H−L=8ln7−12lnθ=1.176138541482` positive.
4. **n12 search did NOT beat Phase28 Pod S n9 shear minima:** verified n9 shear
   baseline R2 `.006290758767` (rows `(4,5,0,2,5,1,1,0,0)`,
   `(5,3,4,5,5,6,6,1,1)`, `(0,0,0,0,0,0,1,2,3)`), Rphi `.516431574789`,
   R_J `−.0208225701`, R_full `.003175785`; n9 Rphi min `.429682791`.
   n12 best R2 `.06149421595` > n9 `.00629076`; n12 best Rphi `.616071423` > n9
   `.429683`. So no crossing observed; n9 shear remains the global tested R2
   minimum.
5. **w3 theory:** 4D hitting K≤F7^12 ↔ PG(3,7) 400 points `(7^4−1)/6`/2400
   nonzero vectors; hitting iff at each projective point coordinate values
   cover all three classes `F7*/{±1}`; iff `K∩{0,±1,±2}^12={0}`; iff 18
   affine hyperplanes `ℓ_i=±3` cover `K\{0}`. Random twists 1500 hits, 12
   evaluated min R2 `.383633561738`, min Rphi `.834098222187`; direct sums
   positive; shears mix columns across blocks, some preserve hitting (4
   shear9 in w2), coupling changes D and lowers R2/Rphi; no R2/Rphi≤0 known.
   Mechanism: shears change conditional collision distribution C_i and
   deterministic tails; R_J Jensen-before-log can go negative while R2 pointwise
   log and Rphi exact φ remain positive.
6. **w2 scan details:** **712 n12 hitting planes** (4 direct n6 sums +8 Pod S n9shear⊕n3-line +700 greedy column covers; Hcube103–171). **No R2≤0/Rphi≤0.** min R2 `.061494215949902` at direct_star_star K*⊕K* (Rphi .656389156946, RJ−.040796239919,Rfull .096342222157); **min Rphi `.616071422755` at greedy_334** (Hcube123,R2 .27894357714); min R_J `−.040796239919`; min R_full `−.274558079785` at greedy_66; no negative R2/Rphi examples.
   w4 14 random n12 hitting planes; R2 random range .297243044–.737302637 (min rand4d_7), Rphi .735546059–1.042555668, all R2/Rphi positive; Rfull negative13/14 min−.257763332; negative_R2=[], negative_Rphi=[]. **w4 partial shear search: up to340 distinct hitting shears evaluated at final write, running min R2 `.0527025402` positive (not saved labelled JSON); no negative; n9+n3 full shears/n6⊕n6 twists unfinished.** w4 direct sums K6+2lines R2 .352755895/Rphi .633801376 D117; K*+2lines R2 .193249530/Rphi .633175904 D99; n9best+line .087541970/.668922238 D117. w3 shears: K6+K6 1500 random shears all hitting,12 evaluated min R2 .383634/minRphi .834098; K6+line+line160 shears min R2 .324598/Rphi .734064; none negative.

## 1. Audit / missing

w1 n12 vectorized D-trie (.06–.08s/candidate; 3^12=531441 filter by4
constraints; D sizes169/121/143/117; direct sums additive ≤9e−16); w2 712-plane scan; w3 PG(3,7)/twist theory; w4 14 random planes independent; w5
PTC report **PASS 3/3** (n12.direct_sums_D_trie; bound.HminusL_n12;
audit.phase29_member_claims), docs present. Missing: `R2≥c n` or
`R_phi≥c n` or true H−L gap; or find R2/Rphi≤0 hitting crystal (none; n12
search coverage limited: 712+14+12+~340 shears evaluations, no exhaustive n12 orbit
classification; n9 shear minima remain lower). No invalid support-E L used;
no unconditional Theta bound. R_J/R_full positivity already refuted at n6/n9;
only R2/Rphi live. If uniform R2≥c n or Rphi≥c n proved ⇒ H−L≥c n ⇒
TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification unchanged:
K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4 global OPEN.
Corridor unchanged; EOH out of scope.
