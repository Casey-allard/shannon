# Pod E — Phase 36 brief (goal round 35): n21 7D hitting subspaces K≤F7^21; R2/Rphi via MITM D-trie; seek drop/≤0

**Program:** Shannon C7 first-principles program · **Phase:** 36 (goal round 35)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-176` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase36/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Search **7D subspaces `K≤F7^21` hitting `{3,4}`** (every nonzero k∈K has some
coordinate in `{3,4}`), so `K∩D21={0}`, `K⊂A21`, uniform p on K⊥ (size
`7^{21−7}=7^14=678,223,072,849`) is exact P21 u1 minimizer. Evaluate **R2 and
R_phi via MITM D-trie**; seek drop below n9 R2 `.006290758767`/Rphi
`.429682791149` or R2/Rphi≤0. Include direct sums/shears. Deliver
PHASE36_RESULTS/blocker/ledger. No unconditional Theta claim; EOH out of
scope.

## D-trie / MITM / baselines

`D=K⊥∩{0,±1}^21`, weights W_d=u1^{wt(d)}, Z=ΣW_d, leaves W/Z; m=Z/|K⊥|;
row K_x(x+d)=W_d/Z translation-invariant. `R2=Σ_i E[−ln C_i]−target`,
`Rphi=Σ_i E[φ(C_i)]−target`, target=E[a]ln1/u. Actual
`H−L=14ln7−21lnθ=2.0582424476...` (7×n3 `.29403463537`).
Naive 3^21=10.46e9 offsets: **MITM split10+11** (59049+177147), syndromes
Kd∈F7^7 sum0, or direct product box for direct sums. D direct sums:
n9best²⊕line D39²*3=4563; K6³⊕line D13³*3=6591; K*³⊕line D11³*3=3993;
n12K*K*⊕n9best D121*39=4719; etc. Verify timer.

Baselines (Phase29–35): n9best R2 `.006290758767`/Rphi `.516431574789`
(D39); global n9 Rphi min `.429682791149` at different n9 Rphi-min plane
(rows `[(1,0,4,3,5,1,0,6,0),(0,1,2,0,0,4,0,5,3),(0,0,0,0,0,0,1,2,3)]`,
D41,R2 `.261451487651`); n6 R2-min `.021955432` (Rphi `.327422050`
specific orbit corrected w3 Phase34), n6 lead R2 `.190253473`/Rphi
`.328820051`, n6 K* R2 `.030747108`/Rphi `.328194578`; n12 PodS best R2
`.043910864451`/Rphi `.573899143626`; n15 best R2 `.028246190993`;
n18 min R2 `.012581518`/Rphi `.984583735418`; all positive. Known
factor additive values available from Phase34 synthesis/outputs. Direct sum
dim7 candidates: n18bestR2+line R2 `.093832729`; n9best+2 n6 R2-min
`.050201623`; n12K*K*+n9best `.050201623`; K*³+line `.173492535`. No drop
below n9 known.

## Constructions

Dim7 direct sums of known dims {1:line,2:n6,3:n9,4:n12,5:n15,6:n18};
triangular upper-block shears preserve hitting (twist last block by earlier
parameters, e.g. n9best²⊕line sheared, n9+2n6 sheared, n18+line sheared,
K*³⊕line sheared); coordinate/order permutations; random greedy 21-column
covers of F7^7 hitting every nonzero vector (21 columns ℓ_i∈(F7^7)*).
Test hitting over all 7^7−1=823542 nonzero words or syndrome coverage;
rank7. Search R2/Rphi; report rows/bases, D size, timing, coverage.

## Phase-36 tasks

1. **w1:** implement n21 MITM D-trie (split10+11 or product box); verify
   known n9/n12/n15/n18 and n21 direct sums additive; report D sizes/timing/
   exact values.
2. **w2:** construct/search n21 7D hitting K via direct sums/twists/shears
   and greedy/random column covers; compute R2/Rphi; seek drop below n9 or
   negative; report minima/bases/coverage.
3. **w3:** theory n21 dim7 hitting ⇔ PG(6,7) points(7^7−1)/6=137257/823542
   nonzero vectors covered 3 classes; hyperplane count2n=42; triangular
   shears; dimension monotonicity failure; obstruction to negative.
4. **w4:** independent search: shears/permutations around n9best²⊕line,
   n12K*K*⊕n9best, n9+2n6, n18+line, n15+n6, random greedy 7D covers;
   evaluate; seek drop/negative; report minima/coverage.
5. **w5:** PTC audit: independent n21 direct-sum values/H−L, audit w1–w4
   minima/claims; deterministic PASS/FAIL.

## Deliverables

Root: `PHASE36_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
