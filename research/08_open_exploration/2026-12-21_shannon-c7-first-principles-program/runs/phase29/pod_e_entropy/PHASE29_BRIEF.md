# Pod E — Phase 29 brief (goal round 28): 4D hitting subspaces K≤F7^12; compute R2/Rphi; seek ≤0

**Program:** Shannon C7 first-principles program · **Phase:** 29 (goal round 28)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-155` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase29/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Search **4D subspaces `K≤F7^12` hitting `{3,4}`** (every nonzero k∈K has some
coordinate in `{3,4}`), so `K∩D12={0}`, `K⊂A12`, and uniform `p` on K⊥
(size `7^{12−4}=7^8=5,764,801`) is an exact P12 u1 minimizer. Compute **R2
and R_phi via D-trie**; seek `R2≤0` or `R_phi≤0`. **Include shears/twists of
n6/n9 codes.** Deliver PHASE29_RESULTS/blocker/ledger. No unconditional
Theta claim; EOH out of scope.

## D-trie / translation invariance (from Phase28)

`D=K⊥∩{0,±1}^12`, weights `W_d=u1^{wt(d)}`, `Z=ΣW_d`, leaf weights `W/Z`;
`m=Z/|K⊥|`, `K_x(x+d)=W_d/Z` independent of x; collision sequence from trie
of D. `E[a]=Σ(W/Z)wt`, target `=E[a]ln1/u`, `R2=Σ_i E[−ln C_i]−target`,
`R_phi=Σ_i E[φ(C_i)]−target`; actual `H−L=8ln7−12lnθ=1.176138541481...`
(4×n3 `.29403463537`). D candidates 3^12=531441 filter K·d=0; verify exact
timings. Direct sums tensor-additive. Known Phase28 baselines (Pod S shear
n9): **R2 min `+.006290758767`** at rows `(4,5,0,2,5,1,1,0,0)`,
`(5,3,4,5,5,6,6,1,1)`, `(0,0,0,0,0,0,1,2,3)`; `E[a]=2.80124396`,
`C_full=.191527553`, `R_J=−.020822570`, `R_phi=.516431575`,
`R_full=.003175785`; **R_phi min `+.429682791`** at another n9 shear
(`R2=.261451488`, `R_J=.202629573`, `R_full=−.047144443`). n6 minima R2
`.021955432`, Rphi `.29684740`; n9 Pod E scan min R2 `.016867747`, Rphi
`.432682737`; n9 direct sums R2 `.2715/.1120/.24375`, Rphi
`.48131/.48069/.45747`. All positive. R_J/R_full positivity already refuted
at n6/n9; only R2/Rphi live.

## Construction hints

- Direct sum n6 K/K* ⊕ n6 K/K* (dim4) gives R2 additive `.190253*.2?`
  (K⊕K 2×.190253=.380507; K*⊕K* 2×.030747=.061494; K⊕K* .221001) and
  Rphi ≈.656–.657; positive. n9 shear ⊕ line n3 gives R2 `.00629076+.08125`
  ≈.08754, Rphi .5164+.1525≈.6689; positive.
- n9 shear rows show extension/shear of K6⊕line: last3 columns depend on
  all three parameters while first6 depend only first2; row3 is line.
  General **shears/twists**: K = { (u,v): u∈K6-like first2-param block,
  v=S(u)+t·ℓ3 } embedded in F7^12 (e.g. two n6 blocks + shear, or n9 shear
  ⊕ line, or coupled columns across three n6 blocks, or line³+twists), with
  hitting tested over all 7^4−1=2400 nonzero k∈F7^4. Also greedy/SAT/random
  column covers: 12 columns ℓ_i∈(F7^4)* such that every nonzero k has some
  ℓ_i(k)∈{3,4}; rank4.
- Search objective primarily minimize R2 and Rphi; track R_J/R_full too.
  Report exact columns/rows, D size, values, coverage.

## Phase-29 tasks

1. **w1:** implement n12 D-trie evaluator (3^12 filter by 4 constraints,
   trie DP); verify n12 direct sums K6⊕K6, K*⊕K*, K6⊕K*, n9shear⊕line via
   tensor additivity; report D sizes/timings/exact known values.
2. **w2:** construct/search many 4D hitting K≤F7^12 via shears/twists of
   n6/n9 codes and greedy/random column covers; evaluate R2/Rphi via D-trie;
   seek R2≤0/Rphi≤0; report minima/columns/coverage, any counterexample.
3. **w3:** theory of 4D hitting subspaces: column covering over F7^4,
   shear/twist constructions preserving hitting; why shears lower R2
   (collision/deterministic tails); characterize candidate minima or
   obstruction to negative; relate n6/n9 orbit structure.
4. **w4:** independent search: shears/twists of n6/n9 codes (n9 shear×line,
   n6⊕n6 twists, n9+n3 shears, n6+two lines etc), greedy random 4D hitting;
   compute R2/Rphi; seek negative; report minima/coverage.
5. **w5:** PTC audit: independent n12 D-trie direct-sum values, H−L, audit
   w1–w4 hitting/minima/counterexample claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE29_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
