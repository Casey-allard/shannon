# PHASE 30 RESULTS — Pod E: n15 5D hitting-plane search; R2/R_phi stay positive; best n15 R2 .0370378667, best Rphi .7775326458; n9 shear minima remain lower

**Program:** Shannon C7 first-principles program · **Phase:** 30 (goal round 29)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-158`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Headline

1. **No `R2≤0` or `R_phi≤0` found among n15 5D hitting subspaces.** All
   tested n15 R2/Rphi positive. **No n15 value beats n9 shear minima**
   `R2=.006290758767`, `R_phi=.429682791149`; R2 margin at n9 remains tiny.
2. **w2 scan: 268 n15 hitting 5D K** (8 direct-sum bases: lead/K* × n9shear
   both orders, lead/K* × lead/K* × line3; +160 random triangular shears of
   n9shear⊕K6/K*; +100 random shears of K6⊕K6⊕line; meet-in-middle D-trie
   D363–507). `any_R2_le_0=false`, `any_Rphi_le_0=false`.
   - **Min R2 `+.037037866742` at direct K*⊕n9shear** (`direct_kstar_n9n6`,
     D429; Rphi `.8446261533`; = `.030747108+.006290759`).
   - Min Rphi in w2 `+.808879819899` at direct K*⊕K*⊕line (R2 `.1427454270`,
     D363); superseded by w4 twist below.
3. **w4 independent: 311 shears evaluated, 335 hits** (total rows incl direct
   sums; elapsed etc in JSON). **Min R2 `+.03703786674205345` at K*+n9best**
   (D429, Rphi `.8446261532617716`, R_full `.051346895947`; consistent w2).
   **Overall n15 min Rphi `+.7775326457677765` at
   `n12(K*+2lines)+line_sh26`** (D363; R2 `.28395310901316595`, R_full
   `.1775934332457`, E[a]=4.30503107832, target 2.535071818666, C_full
   .066359705478). R2 at min-Rphi plane positive. `negative_R2=[]`,
   `negative_Rphi=[]`.
4. **w1/w5 direct sums verified additive ≤1.4e−14:** `K6⊕n9shear` D507 R2
   `.196544231793`, Rphi `.845251625348`, R_J `.084826196800`, R_full
   `−.062171215949`; `K*⊕n9shear` D429 R2 `.037037866742`, Rphi
   `.844626153262`, R_J `−.041220690059`, R_full `.051346895947`;
   `K6⊕K6⊕L3` D507 R2 `.461758157141`, Rphi `.810130764072`, R_J
   `.292548744887`, R_full `−.049442790548`; `K*⊕K*⊕L3` D363 R2
   `.142745427039`, Rphi `.808879819899`, R_J `.040454971169`, R_full
   `.177593433246`. `H−L=10ln7−15lnθ=1.470173176852`; meet-in-middle D-filter
   `.012–.014s`, total `.058–.063s/candidate` (w1).
5. **n9/n12 baselines (Phase29 synthesis):** n9 Pod S shear R2
   `+.006290758767`/Rphi `.516431574789`/R_J `−.0208225701`/R_full
   `.003175785`; n9 Rphi min `+.429682791149`. n12 Pod S best R2
   `+.043910864451` (order-minimized K*⊕K*, R_J `.005354764`, Rphi
   `.654844100`, R_full `.096342222`); n12 best Rphi `+.573899143626` (perm
   search, R2 `.348599872`, R_J `.272202479`, R_full `−.047301849`).
   n12 H−L `1.176138541482`. **n15 best R2 `.0370378667` > n9 `.00629076`;
   n15 best Rphi `.777532646` > n9 `.42968279`.**
6. **w3 theory:** 5D hitting K≤F7^15 ⇔ PG(4,7) 2801 projective points/16806
   nonzero vectors; coordinate values cover all3 classes `F7*/±`; ⇔
   `K∩{0,±1,±2}^15={0}`; ⇔18 affine hyperplanes `ℓ_i=±3` cover K\{0};
   |K⊥|=7^10=282,475,249 uniform exact P15 u1 minimizer. Triangular
   upper-block shears preserve hitting (first nonzero block hits in diagonal
   block). Direct sums positive: K6bestR2⊕n9shear R2 `.028246191`/Rphi
   `.813278979` (smallest direct sum, still > n9), line^5 `.406256055`/
   `.762453300`, n12bestR2⊕line `.125162076`/`.807334760`, n12bestRphi⊕line
   `.429851083`/`.726389804`. Mechanism: shears/order alter D/trie/
   collision tails and target, inflate R_J Jensen gap; R2 fragile `.00629`,
   Rphi robust `.42968`; dimension not monotone (n12/n15 direct sums worse
   than n9). No proof positivity or obstruction to negative.

## 1. Audit / missing

w1 meet-in-middle n15 D-trie exact/direct sums; w2 268-plane scan; w3
PG(4,7)/shear theory; w4 311 shears/335 hits; w5 PTC report **PASS 3/3**
(`n15.direct_sums_D_trie`; `bound.HminusL_n15`; `audit.phase30_inventory`)
docs status in ROSTER. Missing: `R2≥c n` or `R_phi≥c n` or true H−L gap; or
find R2/Rphi≤0 crystal (none). Full greedy F7^5 column-cover search not
completed; coverage nonexhaustive; no exact global certificate. R_J/R_full
positivity already refuted at n6/n9; negative values on n15 direct sums/
shears are relaxation failures only; actual H−L `1.470173176852`>0; H−L/TRMI
not refuted. No invalid support-E L used; no unconditional Theta bound. R2/
Rphi only live entropy bounds. If uniform R2≥c n or Rphi≥c n proved ⇒
H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification
unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; EOH out of scope.
