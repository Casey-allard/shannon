# Pod S — PHASE 34 RESULTS (task-171, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase34/pod_s_spectral/`. **Status:** Phase-34 finalized at lead's
urgent request. **No corridor movement:** `3.2588407547461085 ≤ Θ(C7) ≤
3.3176672073940954`; no finite-only C7 claim.

**Task:** construct/optimize 6D hitting subspaces K≤F7^18; evaluate R2/R_phi;
seek minima/counterexample.

**VERDICT: NO R2≤0 or R_phi≤0 counterexample at n18; NO drop below the n9 R2
.006290758767.** Lowest n18 R2 found remains the direct sum
**n9bestR2⊕n9bestR2: R2=.012581517534207443, R_phi=1.032863149578008,
R_J=−.04164514019953458, R_full=.00635156973758777**, D=1521 (w5 independent
verification; w3 agrees). **Lowest n18 R_phi found by Pod S: .9095955042771373**
(w2 shear search key n6bestR2⊕n9bestRphi at s=0 split/baseline; w2 witnesses
and logs), lower than Pod E reported .961995953222; no R_phi≤0. Best sheared
R2 was **.0400169629121061** (w2 key n6bestR2⊕n9bestR2, s=[6,2,0,0,0]):
drops from split .109497402081 but still far above n9 .006290758767 and
direct n9best² .012581517534. No counterexample. w2 shear search completed
(4,064 evaluations across 4 K15 keys; witnesses hitting/rank verified by w2);
w3 theory completed; w5 early audit verified direct sum but predates w2
outputs (pass:false, audit incomplete). w1 direct-sum/order-scan and w4 broad
search processes were still running/no outputs saved at lead's finalization
order; fallback INCOMPLETE docs; their results are not used. H−L18=
12ln7−18lnθ=1.7642078122227147. All numeric; no exact/rational cert; no
all-n proof.

---

## 1. Theory/structure (w3 complete)

n18 dim6=k=n/3 tight (Alon–Füredi); hitting K⊂A18; uniform K⊥ (|K⊥|=7^12=
13,841,287,201) exact P18 u1 minimizer; H−L18=1.7642078122227147.
**15+3 shear theorem:** K15 hitting dim5, L=<ℓ> hitting line in F7³, any
linear φ:K15→F7³: K18={(k,φ(k)+tℓ):k∈K15,t∈F7} is hitting for every φ:
k≠0 hits first15; k=0,t≠0 gives tℓ hits last3. Distinct shears modulo
L-valued φ: 7^10=282,475,249 per K15,L. Verified 10 random φ (3×5) on
five-line K15: all117648 nonzero,0 violations. General block-triangular:
hitting diagonal blocks + arbitrary off-diagonal maps from earlier into
later blocks; first nonzero diagonal component lies in hitting block.
Shear D18(φ)={(d15,d3):d3·L=0,d15+φ^T d3∈K15⊥}; φ=0 product.
n9 shear lesson: K6base split R2 .125286164→optimal φ-shear .006290759
(95% drop), Rphi .48379785→.516431575 (+6.75%); shear collapses R2 via
prefix collisions but raises Rphi; R2/Rphi minima not aligned. n18
n15bestR2⊕line split R2 .109497402 might drop under shear; w2 found to
.040016963, not below direct n9best². R2≤Rphi so R2≤0 forces Rphi≤0.
Support C_i∈[1/3,1], Y∈[0,ln3]; no universal bound; no all-n proof.

## 2. Direct sums (w3,w5; w1 unfinished)

| construction | R2 | R_phi | R_J | R_full | D |
|---|---:|---:|---:|---:|---:|
| **n9bestR2⊕n9bestR2** | **.012581517534207443** | **1.032863149578008** | −.04164514019953458 | +.00635156973758777 |1521|
| n6bestR2^⊕3 | .06586629667626354 | .936489327 (order-min .312163109×3) | — | — | — |
| n12bestR2⊕n6bestR2 | .065866296 | — | — | — | — |
| n15bestR2⊕line | .10949740208865319 | .9963442879297086 (w2 key1 baseline) | .048859725645554 | .132598107036 |1287|
| six lines | .4875072665319191 | .9149439777219006 | — | — | — |

n9bestR2⊕n9bestR2 verified w5: D=1521, Z=5.83694656835274, Ea=5.602487911091446,
target=3.299095630073618, Cfull=.036682803624929886; R2=.012581517534207443
(2×.00629075876710372), Rphi=1.032863149578008 (2×), RJ=−.04164514019953458,
Rfull=.00635156973758777; H−L18=1.7642078122227147. w1 direct/order-scan
outputs were not produced at finalization (process running); no order-minimized
n18 direct value from w1; w5 check only block order. w3/w2 agree.

## 3. Completed n18 shear-extension search (w2; full witnesses)

Construction: K18 rows (v_i|φ_i) i=1..5 from K15=K6⊕K9 plus
(0_15|(1,2,3)); all shears hitting (t≠0 last block tL hits; t=0 K15 hits).
**Exact s-reduction:** D3∩L⊥={0,±v},v=(1,1,6), so D18/values depend on φ only
through **s_i=φ_i·v∈F7,i=1..5** (s∈F7^5,16807 possibilities, not F7^15);
φ_i=(s_i,0,0) realizes it. D-trie validated vs generic eval ~1e−13 and
baseline additivity.
Baselines φ=0: key1 n6bestR2⊕n9bestR2 D1287,R2=.109497402081,Rphi=
.996344287930,RJ=.048859725646,Rfull=.132598107036,Ea5.335883476; key2
n6bestR2⊕n9bestRphi D1353,R2=.364658130966,Rphi=.909595504277; key3
n6lead⊕n9bestR2 D1521,R2=.277795442882,Rphi=.997742288312; key4
n6lead⊕n9bestRphi D1599,R2=.532956171766,Rphi=.910993504660.
Search: sparse support≤2 +600 random s + hillclimb per key; **4,064
evaluations total** (1066 key1,1008 key2,1002 key3,988 key4); not exhaustive
over 16,807 s/key.
| key | best R2 (s) | best Rphi (s) |
|---|---:|---:|
| n6bestR2⊕n9bestR2 | **.0400169629121061** ([6,2,0,0,0]) | .9512173138311475 ([0,0,2,4,4]) |
| n6bestR2⊕n9bestRphi | .2951776917964879 ([6,2,0,0,0]) | **.9095955042771373** ([0,0,0,0,0] baseline) |
| n6lead⊕n9bestR2 | .2399287739215028 ([0,0,0,6,4]) | .9648634063797017 ([0,0,2,5,6]) |
| n6lead⊕n9bestRphi | .494356954351991 ([0,0,5,5,0]) | .9109935046597055 ([0,0,0,0,0]) |
Global best sheared R2=.0400169629121061 key1 s=[6,2,0,0,0]: witness rows
6×18 in outputs/04_witnesses.json; rank6,hitting True (117648 nonzero),D1521,
Rphi=1.0053534563560644,RJ=−.041023530670996955,Rfull=−.013928892928947167,
Ea=5.6470116364258764,Cfull=.0364656304299683,target=3.325313986992268.
Global best Rphi=.9095955042771373 at key2 s=0 (n6bestR2⊕n9bestRphi⊕line
split): witness rows,rank6,hitting true,D1353,R2=.364658130966,Rphi=
.909595504277; other values in witnesses.json. No R2≤0/Rphi≤0; no drop below
n9 R2 .006290758767; best R2 still above direct n9best² .012581517534.
Some shears have negative R_J/R_full (known failures; min Rfull −.5572 key4);
Rphi min .909595504 at split is lower than Pod E's reported .961995953222;
Pod S claims only numeric witness w2 (w5 did not audit w2 outputs before
finalization). Witnesses hitting verified by w2; lead/root may audit.

## 4. w5 early audit / unfinished workers

w5 early audit: **pass:false, audit_complete:false, core_checks_pass:true**.
Independently verified n9 calibration and n9bestR2⊕n9bestR2 D1521,R2
.012581517534207443,Rphi1.032863149578008,RJ−.04164514019953458,Rfull
.00635156973758777,H−L18; no w2/w4 outputs present at audit time; did not
audit w2 shears/Rphi .909596 or w4. w1_n18_direct and w4_n18_search: only
scripts at finalization, processes still running/no outputs; fallback
INCOMPLETE docs; results not used. w2/w3 complete outputs/README/submission.
No w5 final pass exists.

## 5. Status/gaps

**Established:** no n18 R2/Rphi≤0; best n18 R2 .012581517534 direct
n9bestR2² (w5 verified), best n18 Rphi .909595504277 from w2 split key2
(unverified by w5, lower than Pod E .961995953); sheared R2 best .040016963
(drops split .109497 but > direct n9best²/n9); theory shear-preserves-hitting
and s-reduction; w2 4,064 evals 4 keys, witnesses hitting verified w2; w5
direct sum verified. **Open:** w1 direct/order-scan and w4 broad search
unfinished; w5 final audit/w2 audit absent; search not exhaustive16807 s/key
nor other block families/random greedy; no drop below n9 R2/no negative;
no all-n/uniform proof; all numeric/no exact cert; no finite-only Θ claim;
corridor unchanged.

## 6. Files
`PHASE34_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`; `w1_n18_direct/` (INCOMPLETE
scripts), `w2_n18_shears/` (complete search outputs/witnesses/README),
`w3_n18_theory/` (complete theory), `w4_n18_search/` (INCOMPLETE scripts),
`w5_phase34_audit/` (early audit pass:false).
