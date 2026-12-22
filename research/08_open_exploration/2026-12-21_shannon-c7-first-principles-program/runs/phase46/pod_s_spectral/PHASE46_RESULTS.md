# Pod S — PHASE 46 RESULTS (task-207, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase46/pod_s_spectral/`. **Status:** Phase-46 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** search other K9 bestgap mutations/all343 shears starting from D171 record and neighbours; evaluate R2/Rphi; seek further drop/counterexample. **STATUS: NUMERICAL COUNTEREXAMPLE R2<0 CONFIRMED by w2,w1,lead,w5; Rphi remains positive.**

# HEADLINE: NUMERICAL R2<0 COUNTEREXAMPLE AT n12 FOUND and independently CONFIRMED (w2,w1,lead,w5). R2 = −0.09165432488816 < 0 at a genuine rank4 hitting 4D K12 uniform crystal, D=171, 2400 nonzero/0 bad.

**Witness K12 rows** (4×12 over F7):
```
[[4,5,0,5,2,1,0,3,4,4,0,1],
 [5,3,4,5,5,6,0,3,1,2,0,5],
 [0,0,0,0,0,0,0,2,3,2,0,1],
 [0,0,0,0,0,0,3,0,0,1,2,5]]
```
Derived from Phase45 D171 record by coordinate swap columns6↔11.
- **rank4; hitting all7^4=2401 coefficient vectors: nonzero2400, hitting_bad=0.**
- **D=K⊥∩{0,±1}^12 size171**, Z=3.241831803464918; weight hist
  0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12.
- Ea=4.128111492897206,target=2.430890490582186,Cfull=.10750839906863438.
- EC=[.610108659,.736183350,.556482509,.877068779,.858232831,.821753513,
  .814984285,.814480015,1,1,1,1]; Elog=2.339236165694.
- **R2=−0.09165432488814851 (w2; independent direct3^12 enumeration gives −0.0916543248881605; lead and w1/w5 reproduce −.09165432488816).** **Rphi=.63118416676578 (>0),R_J
  =−.15422032613440972,R_full=−.20070418698672654.** R2/Rphi now R2 negative,
  Rphi still positive; **R2≤0 relaxation refuted numerically at n12**. R_J and
  R_full already negative at other points; H−L12=1.17613854148181>0 remains
  positive (R2=Elog−target negative does not by itself refute H−L12>0).
  NEGATIVE WITNESS INDEPENDENTLY CONFIRMED by lead (rebuilt D171, rank4, all2400
  bad0, Elog/target/EC/R2/Rphi/RJ/Rfull match) and w1 `02_verify_negative_R2.json`
  (rank4,hitting2400 bad0,D171,R2−.09165432488816,Rphi.63118416676045).
  **w5 semi-audit final pass:true,audit_complete:true: independently rebuilt D171/rank4/hitting2400 bad0/recomputed R2−.09165432488815961,Rphi.6311841667604474,RJ−.15422032613443948,Rfull−.20070418698672654; confirms numerical counterexample to R2 positivity at n12 (Rphi still positive; H−L12 positive).**

**Other drops/counterexamples in same search:**
- **w1 exhaustive single-entry edits** (288 tested;82 valid rank4/hitting):
  best R2 **−.01231490227476506** at edit row3 col7 0→5 on D171 record
  (K rows [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],
  [0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]]), D149,Rphi.658238108061,
  RJ−.053207557049,Rfull−.096185111771,Ea3.931516899692,target2.315123286149,
  Cfull.108724494008; another negative R2 point. Best Rphi edit .638258822395
  (same as record) no Rphi gain.
- **w4 random3000 coordinate permutations +2500 swap hillclimb** of D171: best R2 **−.025739337031672527** at perm[0,1,3,4,9,11,6,7,8,5,10,2] (full K rows [[4,5,5,2,4,0,1,3,4,1,0,0],[5,3,5,5,2,0,5,3,1,6,0,4],[0,0,0,0,2,0,1,2,3,0,0,0],[0,0,0,0,1,3,5,0,0,0,2,0]]),Rphi.6134937233564277,RJ−.09247457572033069,D171; independently revalidated dense D12; also negative edit [3,7]=5 R2−.012314902274765505 (matches w1). Best Rphi permutation .592597002804 still above target .573899143626. w4 docs present.
- **w2 swap search on D171 (132 evals):** negative R2 at swap6↔11
  −.091654324888; best Rphi from swap search .5957880380859777 at separate K
  with R2 .08227631644,RJ−.00307338,Rfull−.20070419,D171,rank4/hitting2400/0bad;
  still above known n12 best Rphi .573899143626. 288 single-entry edits on
  D171 (82 hitting) did not beat negative R2; best edit Rphi .63118417.
- No Rphi≤0 found; Rphi remains positive at all tested points; no drop below
  Rphi target .573899143626 found.

---

## 1. w2 negative R2 witness/verification (primary)
`w2_K9_mut_shears/outputs/02_verified_negative.json`, `03_summary.json`,README/
submission present. Direct enumeration all3^12=531441 ternary vectors gives
D171; independent trie_lib.eval_D R2=−.0916543248881605,Rphi=.6311841667657769,
RJ−.1542203261344235,Rfull−.20070418698672698. Lead independently derived K by
swapping columns6↔11 of D171 record, checked rank4/hitting2400 bad0, rebuilt D171
via D6×D6 syndrome, computed EC/Elog/target and reproduced R2=−.09165432488816.
w1 independently verified same witness in `w1_D171_local/outputs/02_verify_negative_R2.json`
(metric R2−.09165432488815961,Rphi.6311841667604474,RJ−.15422032613443948,
Rfull−.20070418698672654,Ea4.128111492897206,target2.430890490582186). **This
is a numerical counterexample to R2≥0 at n12; all arithmetic float64, not an
exact rational cert.** Coverage gap: other K9 bestgap mutations × all343
shears were not fully scanned before wrap (w2 focused D171 local moves where
negative appeared); w4 did all343 shears of D171-shaped baseline? see below.

## 2. w1 exhaustive local moves from D171 record
`01_exhaustive_edits.json`: baseline D171,R2.0132830642853,Rphi.638258822395,
RJ−.0598217110584. Single-entry edits288 tested,82 valid rank4/hitting;
**best R2 edit [3,7]=5** → R2−.01231490227476506,Rphi.658238108061,RJ
−.053207557049,Rfull−.096185111771,D149,Ea3.931516899692,target2.315123286149,
Cfull.108724494008 (negative R2, distinct from w2). Best Rphi edit .638258822395
(no improvement). Also row4_shift_moves,row3_last_moves,coordinate_swaps,
sign_flips,GL4_invariance evaluated; coordinate swaps included negative record;
details JSON; w1 scripts include 03_local_hillclimb.py (pending/process may add
more). w1 README/submission/summary/03_local_hillclimb now present; w1 local K hillclimb R2−.0190055 after2 edits; best order Rphi .587187059249 still >known .573899.

## 3. w4 independent search
`01_D171_search.json` keys baseline,shears_all343,perm,single_edits,wall.
shears_all343:343 tested;best R2 .019390791170123656,Rphi.6470151951342253,D149,
s[4,2,2] (this is a shear family around baseline shape; not the D171 record?);
best Rphi .6167986312526721 at R2.19376573352720872,D151,s[1,0,6].
Random3000 perms best R2 **−.025739337031672083**,RJ−.09247457572033069,D171,
Rphi in JSON; more negative R2 points. single_edits/perm details JSON. w4
README/submission pending→fallback docs.

## 4. w3 structure of D171 record
`01_d171_structure.json`: base pure shear swapped D149,R2 .019390791170123656,
Rphi.647015195134224,RJ−.020930932166701,Ea3.843092805524692,target2.263053643645234,
Cfull.111023022266802,EC/Elog/Ephi saved. D171 base R2 .013283064285295687,
Rphi.6382588223950365,RJ−.05982171105844358,Rfull−.20070418698672654,
Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863437,EC/Elog/
Ephi saved. single_scan/double_scan/rankMI/hist_base/hist_pure in JSON;
w3 README/submission/outputs now present; w3 independently verified secondary negative double-edit K (row3=5e6+5e7+L) by own direct3^12 D enumeration+p36.stats: D149,rank4,hitting2400 bad0,R2−.0123149022747651,Rphi.658238108060678,RJ−.053207557048811,Rfull−.096185111771239; also explains D171 structure, MI(9|3)=2ln7 for D171/negative double, only valid row3 a e_j+L is a5j6 and only valid second entry b5k7; w3 docs present. order swap columns6↔11 can
drive R2 negative while D/Z/Ea/target/Cfull invariant; R2 is highly order
sensitive and not bounded below by0 by these constraints.

## 5. Audit/status/open
w5 semi-audit final **pass:true,audit_complete:true**: independently confirmed negative R2 witness (rank4,all2400 bad0,D171,EC/R2/Rphi/RJ/Rfull match); Rphi positive/H−L12 positive; w1/w2/w3/w4 docs present. Open: numerical R2<0 counterexample at n12 confirmed by w1/w2/w4/lead/w5, still float64 only/no exact rational/interval cert; Rphi positive
.631184, Rphi target .573899 not reached; no R2/Rphi both≤0; no all-n proof;
corridor unchanged (finite-n numerical R2<0 does not alter certified corridor);
no finite-only Θ claim. Other K9 mutations/all343 scans incomplete; local
hillclimb may yield further negative points; no global theorem.

## 6. Files
`PHASE46_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_D171_local/`,
`w2_K9_mut_shears/`, `w3_structure/`, `w4_independent_search/`,
`w5_phase46_audit/`.
