# Pod S — PHASE 44 RESULTS (task-201, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase44/pod_s_spectral/`. **Status:** Phase-44 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only Θ.

**Task:** search non-product states n12/15/18/21 with R2 below semigroup
prediction a=.021955432225,b=.006290758767; tensor factorization/block correlations.

**VERDICT: NEW n12 NON-PRODUCT RECORD BELOW SEMIGROUP 2a FOUND (w1)!**
At n12, non-product rank-1 shear extension of K9=`n9bestgap` gives
**K12 rank4, hitting all2401 nonzero bad0, D=149, R2=+0.04042893361482491 <
2a=0.0439108644508406 by 0.003481930836 (7.93% below 2a)**; Rphi
0.6619989804046229,RJ−0.0032347355237143,Rfull−0.0650359522784276,Ea
3.84309280552469,target2.26305364364523,Cfull.111023022266802,Z3.24183180346492.
R2/Rphi positive; R_J/R_full negative allowed relaxations; **not R2≤0/Rphi≤0**.
No drop below b=.006290758767. This is a genuine non-product improvement over tensor-product semigroup prediction at n12. Lead independently verified K12 rank4,hitting2400/0 bad; w1 independently enumerated all3^12 offsets D149; **w5 independently rebuilt D(149),recomputed all stats matching w1 exactly and confirmed rank4/all2400 hitting bad0.** This refutes n12 semigroup R2 target/lower-bound conjecture; old 'no beat' statements apply only old candidate sets.
No non-product below semigroup found at n15 (best shear .122611039929 >a+b
.028246190993), n18 (twists baseline .065866297 >2b .012581517534), n21
(random twists .846–.995 >2a+b .050201623218; baseline .050201623218).
w3: atoms H,K*,n9baseline indecomposable; products MI0; n9 b from shear;
no general subadditivity; n12 negative R2 negative new record. w5 semi-audit final pass:true,audit_complete:true: independently confirmed new n12 witness (rank4/hitting2400 bad0/D149/stats match exactly); other candidates from worker outputs only. Old 'no beat' applies only other candidate sets. All float64; no exact/interval cert;
no all-n proof.

---

## 1. NEW n12 record below 2a (w1; lead verified hitting/rank)
K9 `n9bestgap` rows:
```
[[4,5,0,2,5,1,1,3,4],
 [5,3,4,5,5,6,5,3,1],
 [0,0,0,0,0,0,1,2,3]]
```
s=[4,2,2], φ_i=(s_i,0,0), L=(1,2,3). Full **K12** rows:
```
[4,5,0,2,5,1,1,3,4, 4,0,0]
[5,3,4,5,5,6,5,3,1, 2,0,0]
[0,0,0,0,0,0,1,2,3, 2,0,0]
[0,0,0,0,0,0,0,0,0, 1,2,3]
```
- K9 hitting bad0 (342 nonzero); K12 **rank mod7=4**, all7^4=2401 coefficients
  checked: nonzero2400,**hitting_bad=0**; lead independently rank4/nonzero2400/bad0.
- **Direct enumeration all3^12=531441 offsets: |D|=149**; weight hist
  0:1,3:4,4:2,5:6,6:10,7:12,8:30,9:38,10:30,11:14,12:2; Z=3.24183180346492.
- **stats: Ea=3.84309280552469,target=2.26305364364523,Cfull=.111023022266802,
  R2=+0.04042893361482491,Rphi=.6619989804046229,RJ=−.0032347355237143,
  Rfull=−.0650359522784276.** EC=[.623792649,.760238051,.570762776,.828811842,
  .917331230,.821129504,.617637758,1×5]; EH=[.692244227,.475451504,.745751974,
  .334832989,.171654767,.357983104,.661273620,0×5]. H−L12=1.17613854148181>0.
  R2 beats 2a=.0439108644508406 by.003481930836; w1 scan_row R2 .04042893361482447
  tiny eval-path diff; both below2a. Rphi .661999 > known n12 best Rphi
  .573899143626 (not below); R2/Rphi positive.
- w1 scanned **all343 shears s∈F7³ for five K9 bases=1715 shears,56.6s**:
  best R2 per base: n9bestR2 .049675300895 (no beat2a), n9bestRphi .278329658,
  orbit6 .352755895, orbit5 .174836668, **n9bestgap .0404289336148 (beats2a)**.
  Only n9bestgap beats2a. Files `01_n12_shear_scan.json`,`02_verify_witness.json`,
  `summary.json`,README/submission present. No local coordinate permutation
  scan of new witness due wrap; Rphi not minimized.
- Validation known n12 K*⊕K* D121 order[6,9,7,0,8,3,4,5,2,11,10,1] R2
  .0439108644508406 (2a),Rphi.654844100390; block-order .061494215949902.
  Among all462 six-plus-six coordinate partitions of K*⊕K*, only {0..5}|{6..11}
  gives K=K_A⊕K_B (dimsum4); factorizes P6⊗P6 under original blocks only;
  evaluation-order permutation does not change labeled-coordinate factorization.

## 2. w3 tensor factorization/block correlations (complete)
R2,Rphi,RJ,Rfull additive under tensor products,D product,support product,MI0.
Atoms **H(n3),K*(n6),n9baseline indecomposable over ALL coordinate bipartitions**:
natural cuts MI ln7(H 1|2,dA1,dB2),2ln7(K* 3|3,dA=dB3),2ln7(n9 6|3,dA6,dB2)
and ln7(n9 1|8,dA1,dB6). Products n12 K*² 6|6 MI0,dA=dB4,D121; n15 K*⊗n9
6|9 MI0,dA4,dB6,D429; n18 n9² 9|9 MI0,dA=dB6,D1521; n21 n12⊗n9 12|9 MI0,
dA8,dB6,D4719. n12 K*² canonical R2 .061494216 vs block-order2a .043910864451.
**n9 b from shear K6base+L:** K6base order .044034953,H .081251211, split
.125286164; product component minima a+h=.103206643; sheared K9 b=.006290759
far below; shear entangles first6/last3 MI=2ln7. No general subadditivity/
lower bound for R2 under coupling; product predictions not lower bounds for
coupled states; **new n12 shear witness confirms coupling can beat semigroup**.
No all-n proof.

## 3. Other n12 bases/w2 n15/w4 n18,n21
- **w1 other n12 bases:** n9bestR2 all343 shears best R2 .049675300895
  s[0,1,3],Rphi.656772268,RJ−.001812739,Rfull−.108415955 (split.08754);
  best Rphi .616756646 s[1,6,6]; n9bestRphi best R2 .278329658 s[1,4,5];
  orbit6 best .352755895; orbit5 best .174836668. None below2a.
- **w2 n15:** direct K6bestR2⊕K9bestR2 D429,R2 .028246190992527342=a+b,Rphi
  .8438536249769721,RJ−.032391485443,Rfull.0513468959473,rank5,hitting16806 bad0.
  All2401 shears n12bestR2+line (s∈F7⁴,φ_i=(s_i,0,0)) scanned14.2s,D363–699:
  split R2.125162075539/Rphi.807334763324; **best R2 .12261103992859734
  s[2,5,0,0],D429,Rphi.844578598402,RJ.056401997389,Rfull.038621795066**;
  best Rphi .8062623936032183 s[6,4,0,5],D513,R2.213208662111,Rfull−.128665893434;
  best Rfull−.330750390475 s[3,6,4,1],D699. Far above a+b .028246190993.
  Direct order105 swaps+base106 evals0.3s,D429: best R2 unchanged; best Rphi
  .7962926500708414 perm[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14],R2 .245204613428.
  Witnesses full5×15 rank5/hitting verified w2. Block-triangular K6→K9 twists
  not attempted. Docs present.
- **w4 n18:** K12best→K6best φ∈F7^{4×6}, hitting-preserving; baseline φ0
  D1331,R2 .065866296676,Rphi.982266150585,RJ−.006214151431,Rfull.144513333236;
  341 evals (base+40 random dense+300 single-entry hillclimb): no improvement/
  lower/negative; known n18 best n9best² .012581517534,D1521 unchanged.
- **w4 n21:** K12best→K9best φ∈F7^{4×9}, MITM split10+11; baseline
  D4719,R2 .050201623218,Rphi1.171275675179;5 evals (base+4 random dense
  twists D8409–8725): twists R2 .845899798–.994600950,Rphi1.372618138–1.509461852
  far worse; no twist improved; no negative. JSON lower_direct_n21:true is
  ~2e−13 floating artifact (best baseline .050201623217954 vs reference
  .050201623218155); not a real drop. Docs present.

## 4. Audit/status/open
w5 semi-audit final: **pass:true,audit_complete:true**; independently confirmed new n12 witness (rank4,hitting2400 bad0,D149,clean recompute Ea/target/Cfull/RJ/R2/Rphi/Rfull/EC matching w1 exactly); other candidates semi-audited from worker outputs only. This **refutes n12 semigroup R2 target/lower-bound conjecture**; old no-beat statements apply only old candidate sets. w1/w2/w3/w4 docs present. Open: new n12 record confirmed by w5, only in w1 shear family/K9=n9bestgap; no local
order optimization/Rphi/RJ minimization of it; no n15/n18/n21 sub-semigroup
found; n21 twist only5 random; block-triangular K6→K9 n15 not attempted; general
non-product spaces not exhausted; float64 only; no exact/interval cert; no all-n
proof; no R2/Rphi≤0; no drop below b=.006290758767; no finite-only Θ claim;
corridor unchanged.

## 5. Files
`PHASE44_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n12_nonsemigroup/`,
`w2_n15_nonsemigroup/`, `w3_factorization/`, `w4_n18_n21_nonsemigroup/`,
`w5_phase44_audit/`.
