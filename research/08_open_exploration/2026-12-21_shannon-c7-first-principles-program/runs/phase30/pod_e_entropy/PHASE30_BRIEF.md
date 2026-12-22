# Pod E — Phase 30 brief (goal round 29): 5D hitting subspaces K≤F7^15; compute R2/Rphi; seek ≤0

**Program:** Shannon C7 first-principles program · **Phase:** 30 (goal round 29)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-158` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase30/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Search **5D subspaces `K≤F7^15` hitting `{3,4}`** (every nonzero k∈K has some
coordinate in `{3,4}`), so `K∩D15={0}`, `K⊂A15`, uniform `p` on K⊥
(size `7^{15−5}=7^10=282,475,249`) is exact P15 u1 minimizer. Compute **R2
and R_phi via D-trie**; seek `R2≤0` or `R_phi≤0`. Include **shears/direct
sums/random constructions**. Deliver PHASE30_RESULTS/blocker/ledger. No
unconditional Theta claim; EOH out of scope.

## D-trie / baselines

`D=K⊥∩{0,±1}^15`, `W_d=u1^{wt(d)}`, `Z=ΣW_d`, leaf weights `W/Z`;
`m=Z/|K⊥|`, `K_x(x+d)=W_d/Z` independent x; collision sequence from trie of
D. `E[a]=Σ(W/Z)wt`, target `=E[a]ln1/u`; `R2=Σ_iE[−lnC_i]−target`,
`R_phi=Σ_iE[φ(C_i)]−target`; actual `H−L=10ln7−15lnθ=1.470173176850...`
(5×n3 `.29403463537`). `D` candidates 3^15=14,348,907 filtered by5
constraints: need vectorized/meet-in-middle efficient code; direct sums
`K6⊕K9` etc have small D (products), shears increase D. Verify known n6/n9/
n12 values and direct-sum additivity before search.

**Phase29 synthesis baselines (authoritative overall):**
- n9 Pod S shear best R2 **`+.006290758767`**, R_phi `.516431574789`,
  R_J `−.0208225701`, R_full `.003175785`; n9 R_phi min `+.429682791149`.
  Rows `(4,5,0,2,5,1,1,0,0)`,`(5,3,4,5,5,6,6,1,1)`,`(0,0,0,0,0,0,1,2,3)`.
- n12 Pod S best R2 **`+.043910864451`** at order-minimized K*⊕K* (R_J
  `.005354764`, R_phi `.654844100`, R_full `.096342222`); n12 best R_phi
  **`+.573899143626`** at permutation-search plane (R2 `.348599872`, R_J
  `.272202479`, R_full `−.047301849`). Direct sums: K*⊕K* R2 `.061494216`,
  K6⊕K6 `.380506946`, K6⊕K* `.221000581`, n9shear⊕L3 `.087541969856`.
  Pod E n12 scan 712 planes: min R2 `.06149421595`, min Rphi `.616071423`;
  w4 partial shears running min R2 `.0527025402` positive.
- n12 H−L `1.176138541482`; n9 `.882103906111`; n6 `.588069270741`; n3
  `.294034635370`. All R2/Rphi positive at every tested n6/n9/n12 crystal;
  R_J/R_full positivity already refuted (relaxations only; H−L positive);
  R2/Rphi only live targets.

## Construction hints

- Direct sums dim5: `K6(2D)⊕K9(3D)` (e.g. lead K6⊕PodS n9 shear; D product
  13×D9 ~13*39=507); `K6⊕K6⊕line`, `K*⊕K9`, `line^5` (H^5) etc. R2/Rphi
  additive positive: e.g. lead K6 R2 `.190253473`/Rphi `.328820051` + n9
  shear R2 `.006290758767`/Rphi `.516431575` = R2 `.196544232`/Rphi
  `.8452516`; K* R2 `.030747108`+n9shear `.006290759`=.037037867; n6 best
  `.021955432`+n9 best `.006290759`=.02824619 (all positive, > n9 min).
- Shears/twists generalizing n9 shear and n12 order/shear: triangular
  upper-block shears of a direct sum (e.g. K6⊕K9 twisted across blocks;
  K6⊕K6⊕line twisted; n9shear⊕K6 shears; n12 K*⊕K* order/shear plus line),
  random greedy column covers: 15 columns `ℓ_i∈(F7^5)*` hitting every nonzero
  k∈F7^5. Check rank5, hitting all16806 nonzero words, D size, values.
- Search objective: minimize R2/Rphi; track R_J/R_full; report exact
  columns/basis, D size, values, coverage. Beware cost per candidate
  (3^15 filtering); choose efficient D enumeration and cache.

## Phase-30 tasks

1. **w1:** implement efficient n15 D-trie evaluator (vectorized/meet-in-
   middle 3^15 filter by5 constraints, trie DP); verify known n6/n9/n12 and
   n15 direct-sum values via tensor additivity; report D sizes/timing/H−L.
2. **w2:** construct/search many n15 5D hitting K via shears/twists and
   greedy/random column covers; compute R2/Rphi; seek R2≤0/Rphi≤0; report
   minima/columns/coverage, any counterexample.
3. **w3:** theory of 5D hitting K≤F7^15 (PG(4,7) 2801 points/16806 vectors
   covering 3 classes), shear constructions preserving hitting, mechanism
   lowering R2/Rphi, obstruction to negative; no overclaim.
4. **w4:** independent search: direct sums/twists n6+n9, n6+n6+line, n12
   best +line, shears/random greedy at n15; compute R2/Rphi; seek negative;
   report minima/coverage.
5. **w5:** PTC audit: independent n15 D-trie direct-sum values/H−L and audit
   w1–w4 hitting/minima/counterexample claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE30_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
