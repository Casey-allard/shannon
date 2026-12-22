# Pod E — Phase 28 brief (goal round 27): 3D hitting subspaces K≤F7^9; compute R2/R_phi; seek ≤0

**Program:** Shannon C7 first-principles program · **Phase:** 28 (goal round 27)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-152` (claimed)
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`,
`c7-e-w2`, `c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Write scope ONLY:** `runs/phase28/pod_e_entropy/` (lead root; workers only
`members/<name>/`). Prior phases read-only. No git/installs/protected edits.
**Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Mission

Search **3D subspaces `K≤F7^9` hitting `{3,4}`** (every nonzero k∈K has some
coordinate in `{3,4}`), so `K∩D9={0}`, `K⊂A9`, and `p=uniform on K⊥` (size
`7^{9−3}=117649`) is an exact P9 u1 minimizer. Compute **`R2` and `R_phi` via
prefix DP**; seek `R2≤0` or `R_phi≤0` (R_J already refuted on P6; R_full too).
Include products/direct sums/random 3D planes. Deliver PHASE28_RESULTS/
blocker/ledger. No unconditional Theta claim; EOH out of scope.

## Key computational simplification (translation invariance; verify)

For uniform p on linear K⊥, compatible differences `D=K⊥∩{0,±1}^9`
(`|D|` small; weight `W_d=u1^{wt(d)}`, `Z=Σ_{d∈D}W_d`; note W_xy nonzero only
for coord diffs 0,±1). For any x∈K⊥, row `K_x(x+d)=W_d/Z` independent of x;
in particular `m=Z/|K⊥|`, `q` prefix distribution over d is `W_d/Z`
translation-invariant. Collision sequence `C_i` distribution is the same for
every x, so compute **once** on the trie of D with leaf weights `W_d/Z`:
shift `y_<i=x_<i+d_<i`; conditional `q_i` over symbol `y_i=x_i+d_i` has
probabilities proportional to sums of `W_d` over d-prefix. Then
`R2=Σ_i E[−ln C_i]−target`, `R_phi=Σ_i E[φ(C_i)]−target`,
`target=E[a]ln1/u=Σ_d(W_d/Z) wt(d) ln1/u`, `E[a]=Σ W_d wt/Z`; actual
`H−L=6ln7−9lnθ` (`|K⊥|=7^6`, p uniform; H=ln7^6). Verify translation
invariance/exact values on direct sums before trusting.

Direct-sum constructed 3D K=K6⊕L3 (K6 hitting 2D in F7^6, L3 hitting line
in F7^3) gives K⊥=K6⊥⊗L3⊥ and tensor-additive R2/Rphi: lead K6
R2 `.1902534730`/Rphi `.3288200506` + H n3 line R2 `.0812512111`/Rphi
`.15249066` ⇒ R2 `.271504684`/Rphi `.48131066` positive; K* (R2 `.03074711`,
Rphi `.32819458`)+line ⇒ positive. Three n3 lines product R2=Rphi `.24375363`
/`.45747199` positive. Direct sums likely cannot go negative; need genuinely
3D indecomposable hitting K / random / exhaustive orbits.

## Known n6 results (Phase27 synthesis, authoritative)

Lead K basis `(1,1,2,4,6,4),(5,3,2,1,5,6)`: R_full−.065347, R_J .105648767,
R2 .190253473, R_phi .328820051, H−L .588069271. K* basis
`(4,2,1,4,3,0),(4,3,1,1,0,2)`: R_J−.02039812<0, R2 .030747108>0, Rphi
.328194578>0. n6 exhaustive 4228 hitting multisets/7 orbits: R_J negative only
orbit5 min−.02039812; R2 min+.0219554322; Rphi min+.2968474043; no R2/Rphi≤0.
n6 scan 647 planes: 96 Rfull<0; no R2/Rphi negative. n7? no. n9 general 3D
sweep incomplete; n9 direct-sum checks all positive. No R2/Rphi≤0 found yet.

## Phase-28 tasks

1. **w1:** implement exact trie/prefix DP for uniform K⊥ at n9 using
   translation-invariant D=K⊥∩{0,±1}^9; verify against known n6 lead K/K* and
   n9 direct sums (tensor additivity); compute R2,Rphi,E[a],H−L,EC/Q; report
   exact formulas/cost.
2. **w2:** search/construct many 3D hitting subspaces K≤F7^9 (random/SAT/
   backtracking/extensions of n6 hitting planes with coupling; not only direct
   sums), evaluate R2,Rphi via D-trie; seek R2≤0/Rphi≤0; report min values,
   coverage/orbit counts, any counterexample/certified exact.
3. **w3:** theory/structure: characterize hitting 3D subspaces as coverings of
   PG(2,7) by 9 double lines {ℓ_i∈{3,4}}; build/classify families, relate
   direct sums; prove positivity or identify mechanism for R2/Rphi decrease;
   analyze why R_J can go negative but R2/Rphi maybe stay positive.
4. **w4:** independent search/random 3D hitting or extensions, compute minima
   for R2/Rphi; check n9 products, K6×line, K*×line, coupled/graph
   constructions; seek negative; report exact/numeric.
5. **w5:** PTC audit: independent D-trie evaluator, known direct-sum values,
   audit w1–w4 hitting membership/counterexample/minimum claims; deterministic
   PASS/FAIL.

## Deliverables

Root: `PHASE28_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, this brief. Each member: README.md, submission.json,
scripts/, outputs/. No unconditional Theta claim; EOH out of scope; corridor
unchanged `3.2588407547461085 <= Theta <= vartheta=3.3176672073940954`.
