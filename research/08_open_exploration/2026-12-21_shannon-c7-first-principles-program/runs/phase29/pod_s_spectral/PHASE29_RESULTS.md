# Pod S — PHASE 29 RESULTS (task-156, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase29/pod_s_spectral/`. **Status:** Phase-29 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim.

**Task:** construct 4D hitting subspaces K≤F7^12, evaluate R2/R_phi by trie,
optimize/shear/search for minimal R2; report minima/counterexample.

**VERDICT:** **No R2≤0 or R_phi≤0 counterexample found at n=12.** Lowest numeric
R2 found **+.043910864451** (w1 order-minimized K*⊕K*; w5 independently
verified); lowest numeric R_phi found **+.573899143626** (w4 permutation
candidate; w5 independently verified). Both minima are **higher than the n9
minima** (.006290758767 R2, .429682791149 R_phi) and n6 minima
(.021955432225 R2, .296847404346 R_phi); n12 did not lower either bound in the
tested set. R_J can be negative at K*⊕K* base (−.040796239919) and R_full
negative at lead⊕lead/mixed products, but R2/R_phi stay positive. All values
float64 finite sums; hitting exact on enumerated 2400 nonzero K; no
exhaustive all-4D hitting K/all-orders/interval/rational certificate/global
exact minimum. w5 final audit pass:true,audit_complete:true,discrepancies
empty.

---

## 1. n12 products/direct sums (w1,w3,w5; all verified)

K4=K6a⊕K6b (first6/last6): |K|=7^4=2401 (2400 nonzero), hitting {3,4} 0 bad,
K∩B12={0}; |K⊥|=7^8=5,764,801; exact P12 u1 minimizer; H−L12=8ln7−12lnθ=
1.1761385414818104.
| base | D size | E[a] | target | C_full | R_J | R2 | R_phi | R_full |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| lead⊕lead |169|4.024574378|2.369921355|.106540791|.211297534|.380506946|.657640101|−.130694002|
| K*⊕K* |121|3.540783115|2.085034772|.112885980|−.040796240|.061494216|.656389157|+.096342222|
| K*⊕lead=lead⊕K* |143|3.782678747|2.227478064|.109667505|.085250647|.221000581|.657014629|−.017175890|
| n9r2best⊕L3 |117|3.565491919|2.099584862|.112588933|.060428641|.087541970|.668922238|+.084426996|
| n9rphibest⊕L3 |123|3.665535821|2.158496975|.111625725|.283880784|.342702699|.582173454|+.034106769|
| four_lines |81|3.056991852|1.800148188|.119414693|.325004844|.325004844|.609962652|+.325004844|

Bases used: lead K6 v1=(1,1,2,4,6,4),v2=(5,3,2,1,5,6); K* ordered basis
[0,2,3,1,1,0],[1,5,3,2,0,2]; n9r2best rows[[4,5,0,2,5,1,1,0,0],
[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]; n9rphibest rows[[6,4,4,4,2,1,
3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]; L3=<(1,2,3)>.

## 2. w1 coordinate-order/interleaving scan (all block-preserving
interleavings +200 random + swap hill-climb per base; sampled, not exhaustive
12!)

| base | min R2 | min R_phi | min R_J | R_full invariant |
|---|---:|---:|---:|---:|
| lead⊕lead |.119450131034|.654654437868|.044263557232|−.130694002|
| **K*⊕K*** |**.043910864451**|.639585159641|.005354763912|+.096342222|
| K*⊕lead |.081680497742|.639490328380|.001733658656|−.017175890|
| lead⊕K* |.081680497742|.654749269129|.001733658656|−.017175890|
| n9r2best⊕L3 |.087541969856|.616535854326|.060428641|+.084426996|
| n9rphibest⊕L3 |.189927572688|.582173454103|.155364180|+.034106769|
| four_lines |.325004844355|.609962651815|.325004844|+.325004844|

Global lowest R2 found: **K*⊕K* order [6,9,7,0,8,3,4,5,2,11,10,1]** with
R2=**.043910864451**, R_J=.005354763912, R_phi=.654844100390, R_full
+.096342222157, D121, hitting0 bad (w1; w5 independently matched). Base order
K*⊕K* was R2=.061494216; order reduced R2 to .043910864. R_J base K*⊕K* was
negative −.040796240; its min-order R_J positive .005354764. All R2/R_phi
positive in all sampled orders.

## 3. Rank-1 shears n9→n12 (w2,w3,w4,w5)

Construction: K12=K9×0+span{(u,L)}, L=(1,2,3) hitting line last3, u∈F7^9
mod K9; **117,649 shears per K9 per hitting line**; all hitting (t≠0 tL hits
last3; t=0 nonzero K9 hits). K⊥={(y9,y3):y9∈K9⊥, y3·L=−y9·u};
D12∩K⊥={(d9,d3)∈D9×D3: d9∈K9⊥, d3·L=−d9·u}; shear dot-product couples
factors.

- **w2:** 5 K9 keys (bestR2,bestRphi,leadK6+L,K*+L,three_lines); **8,725
  shears sampled/hill-climbed** out of 588,245 possible. For every key sampled
  minima of R2 and R_phi attained at u=0 direct sum; **no shear lowered R2 or
  R_phi below split**. Global sampled minima: R2=.087541969856 (bestR2 key),
  R_phi=.582173454092 (bestRphi key), R_J=.034997508545 (shear can lower R_J
  below direct; positive). No R2/Rphi/RJ≤0. Witness hitting all true, D81–151.
- **w3:** 20 random shears each for n9 lead/K*/bestR2 (60 total; L=(1,2,3),
  fixed order): all R2/Rphi larger than split (bestR2 split R2 .087541970,
  shear R2 .134660–.180248; Rphi split .668922238, shear .706974–.743415).
  R_full more negative in many shears (bestR2 down to −.182476634; n9 lead
  down −.175259496; K* [−.048138,+.051432]); R_J positive in these60. No
  R2/Rphi≤0. R2 is nonmonotone/order-dependent: shears can lower R2 from
  low-R2 n6 base (Phase28 w4 best n9 .006290759 vs base split) but raise for
  other bases/levels.
- **w4:** 5,559 evaluations: rank-1 shears from n9 bases (random u), K6lead +
  random hitting K6' with shear, and coordinate permutations; no R2/Rphi≤0;
  **best_Rphi=+.573899143626** (below w2 .582173 and w1 min .582173, above n9
  min .429682791). Candidate rows K=[[6,4,0,3,0,0,1,4,4,2,0,6],
  [6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],
  [2,2,4,2,1,2,1,2,4,0,3,6]], perm[0,1,8,6,9,10,5,3,2,4,11,7]; A_size/D141,
  Z3.241831803465,C_full=.111068502502,E[a]=3.812281431596,
  target=2.244909977707,R_J=.272202479484,R2=.348599872351,
  R_phi=.573899143626,R_full=−.047301849339. w5 independently verified 2400
  nonzero/0 bad,D141,all values match. w4 best searched R2=.0899069144
  (permutation; above baseline .08754197 and K*⊕K* min .043910864); w4's
  best_R2 summary omitted K*⊕K*, so not global min. w4 negative_count=0 for R2/Rphi; some R_full/R_J negative. w4 tests5559, not
  exhaustive.

## 4. Theory (w3)

π:K→F7^3 last3, r=rankπ∈{1,2,3,4} (since kernel K0=K∩F7^9×0 dim4−r must
be hitting in F7^9, dim≤3 by Alon–Füredi). r=1: K0 n9 3D hitting plane;
image line L; if L hitting (8 lines) any shear u works, 117,649 per K0/line;
split iff u∈K0 mod; non-hitting L needs affine cosets au+K0 avoid B9 (open).
r=2: K0 dim2 n6 hitting plane; W=π(K) 2-plane in F7^3 has bad w; affine
2-plane lifts over bad w must avoid B9; not constructed/proved impossible.
r=3: K0 dim1 hitting line in F7^9; all bad t∈B3 lifts affine lines avoid B9;
not constructed. r=4: graph A:F7^3→F7^9 with At∉B9 for215 bad t; no example.
Hitting⇒K⊂A12⇒uniform K⊥ exact P12 via Fourier zero modes. Weight
formulas: N_a=|D12∩K⊥ weight a|,Z=ΣN_a u1^a=7^8θ^-12,E=ΣaN_a u1^a/Z,
Cfull=θ^24ΣN_a u1^{2a}/7^16,target=E ln(1/u1),Rfull=−lnCfull−target.
Products additive (weights convolve; Z,Cfull multiply; E,target,R_full,R_J,R2,
Rphi add). Shear coupling formula above. Hitting rate≤1/3 tight at n12 dim4
(not 1/4); no all-n proof. R_full can be more negative under shears; R_J
negative at K*×K*; R2/Rphi positive in every tested plane.

## 5. Audit (w5 final)

pass:true,audit_complete:true (early false superseded),discrepancies empty.
Independently implemented n12 D-trie; calibrated n6 leadK .190253473026/
.328820050559, n6 K* .030747107975/.328194578473, n9 bestR2 .006290758767/
.516431574789. Verified products base values; **K*⊕K* base R2
.061494215950,Rphi .656389156946,RJ−.040796239919,Rfull+.096342222157**;
independently recomputed w1 min-order **K*⊕K* R2=.043910864451**
(order[6,9,7,0,8,3,4,5,2,11,10,1]; RJ .005354763912,Rphi .654844100390,
Rfull+.096342222157,D121,bad0) and min Rphi .639585159641; verified w2
witnesses/minima; independently verified w4 best_Rphi K (2400 nonzero,0
bad,D141,all values match). Global lowest R2 .043910864451; lowest Rphi
.573899143626; both positive. All float64 finite sums; no interval/rational
cert; no finite-only Θ claim.

## 6. Status/gaps

**Established numeric:** n12 base products positive R2 .061494216 (K*⊕K*) to
.380506946 (lead⊕lead), Rphi .582173454 (n9bestRphi⊕L3) to .668922238;
order scan min R2 **.043910864451** at K*⊕K* (global lowest n12 R2 found);
w4 best Rphi **.573899143626** (global lowest n12 Rphi found); w2 8725 sampled
shears no lowering below split, no nonpositive; w3 60 shears raise R2/Rphi,
deepen negative Rfull; w4 5559 evals no R2/Rphi≤0; w5 audited all. Both n12
minima above n9 minima .006290758767/.429682791149 and n6
.021955432225/.296847404346. **Open:** no exhaustive all-4D hitting K/all
orders/rigorous global minimum; all float64; r2–r4 existence open; r1
non-hitting image lines open; shears only sampled (w2 8725/588245); no
positivity proof for R2/Rphi; no finite-only Θ claim; corridor unchanged.

## 7. Files

`PHASE29_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n12_products/`,
`w2_n12_shears/`, `w3_n12_theory/`, `w4_n12_opt/`, `w5_phase29_audit/`.
