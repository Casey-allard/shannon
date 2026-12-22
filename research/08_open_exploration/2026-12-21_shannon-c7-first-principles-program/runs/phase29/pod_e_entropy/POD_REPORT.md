# POD E REPORT — Phase 29 (goal round 28): n12 4D hitting-plane search; R2/R_phi stay positive; no n12 improvement over n9 shear R2 .00629076

**Program:** Shannon C7 first-principles program · **Phase:** 29 (goal round 28)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-155`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 1. No R2≤0/R_phi≤0; all n12 tests positive

**w2 expanded scan: 712 n12 hitting 4D subspaces** (4 direct n6 sums +8 Pod S
n9shear⊕n3-line +700 greedy column covers; Hcube103–171). **`any_R2_le_0=False`,
`any_Rphi_le_0=False`.**
- **Min R2 `+.061494215949902` at K*⊕K*** (direct_star_star, D121;
  E[a]=3.540783115212, target=2.085034771661, R_J=−.040796239919, R_phi
  `.656389156946`, R_full `.096342222157`).
- **Overall n12 min R_phi `+.616071422755` at greedy_334** (Hcube123;
  R2 `.27894357714`, columns `[(2,6,2,3),(3,2,3,1),(1,3,1,5),(2,0,6,2),
  (1,5,2,3),(3,5,1,5),(2,5,1,0),(4,2,5,1),(1,0,1,6),(5,6,6,5),(4,5,5,6),
  (2,2,6,1)]`). Initial snapshot min `.656389156946` superseded.
- min R_J `−.040796239919` (only R_J≤0 plane); min R_full `−.274558079785`
  at greedy_66; negative R2/Rphi lists empty.

**w4 independent 14 random n12 planes:** R2 `.297243044–.737302637` (min
rand4d_7), R_phi `.735546059–1.042555668`, all positive; R_full negative
13/14 min `−.257763332`; `negative_R2=[]`, `negative_Rphi=[]`.
**w4 partial shear search: up to 340 distinct hitting shears evaluated at final
write, running min R2 `+.0527025402` positive (not saved labelled JSON); no
negative; n9+n3 full shears/n6⊕n6 twists unfinished.**

**w1/w5 direct sums verified exact/tensor-additive:** `K6⊕K6` R2
`.380506946052`, Rphi `.657640101119`, R_J `.211297533798`, R_full
`−.130694001638`, D169; `K*⊕K*` R2 `.061494215950`, Rphi `.656389156946`,
R_J `−.040796239919`, R_full `.09634222216`, D121; `K6⊕K*` R2
`.221000581001`, Rphi `.657014629032`, R_J `.08525064694`, R_full
`−.017175889739`, D143; `n9shear⊕L3` R2 `.087541969856`, Rphi
`.668922237954`, R_J `.060428641`, R_full `.084426996`, D117. w4:
`K6+2lines` R2 `.352755895`, Rphi `.633801376`, D117; `K*+2lines` R2
`.193249530`, Rphi `.633175904`, D99. **H−L=8ln7−12lnθ=1.176138541482**.

**w3 theory/twists:** PG(3,7) 400 points/2400 nonzero vectors; hitting iff
coordinate values at each projective point cover all three classes
`F7*/{±1}`, iff `K∩{0,±1,±2}^12={0}`, iff 18 affine hyperplanes `ℓ_i=±3`
cover `K\{0}`. 1500 random twists hits, 12 evaluated min R2 `.383633561738`,
min Rphi `.834098222187`; triangular upper-block shear theorem; K6+K6 1500
random shears hitting,12 eval min R2 `.383634`/Rphi `.834098`; K6+line+line
160 shears min R2 `.324598`/Rphi `.734064`; none negative. Shears alter
D/trie/collision tails; R_J Jensen-before-log can go negative while R2
pointwise log and Rphi exact φ stay positive.

## 2. No n12 improvement over n9 shear minima

Verified Phase28 Pod S n9 shear baseline R2 **`+.006290758767`** (rows
`(4,5,0,2,5,1,1,0,0)`,`(5,3,4,5,5,6,6,1,1)`,`(0,0,0,0,0,0,1,2,3)`),
R_phi `.516431574789`, R_J `−.0208225701`, R_full `.003175785`; n9 Rphi min
`.429682791`. **No n12 value beat n9:** n12 best R2 `.0527025402` (w4 partial
shears; saved labelled min `.06149421595`) > n9 `.00629076`; n12 best Rphi
`.616071423` > n9 `.429683`. R2 margin remains tiny at n9 `.00629`, Rphi
robust. Coverage limited: 712+14+12+~340 shears evaluations; no exhaustive
orbit classification; w4 shears unfinished.

## 3. Missing / audit

Missing `R2≥c n` or `R_phi≥c n` or true H−L gap; or R2/Rphi≤0 crystal
(none). R_J/R_full positivity already refuted at n6/n9; relaxations only;
H−L/TRMI not refuted. No invalid support-E L; no unconditional Theta bound.
w1 D-trie; w2 expanded712 scan; w3 PG(3,7)/twists; w4 random14/shears; w5 PTC
report **PASS 3/3** docs present (`n12.direct_sums_D_trie`;
`bound.HminusL_n12`; `audit.phase29_member_claims`; independent direct
sums/H−L/initial w2 snapshot audit). All w1–w5 docs present. If uniform R2≥c n
or Rphi≥c n proved ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7.
Global certification unchanged: K1 n=2 `.092765173` gap `.000491897`
(.52746%); p*, n2 s<1, n4 global OPEN. Corridor unchanged; EOH out of scope.
