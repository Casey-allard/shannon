# PHASE 39 RESULTS — Pod E: general 7D hitting K≤F7^21 construction FAILED/partial; no general K or R2/Rphi evaluated; theory quantifies covering obstruction

**Program:** Shannon C7 first-principles program · **Phase:** 39 (goal round 38)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-185`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No unconditional Theta bound; EOH out of scope. Natural logs.

## 0. Outcome — honest failure/partial, no general K evaluated

1. **No general 7D hitting subspace K≤F7^21 was constructed or evaluated by
   the pod.** w4: enumerated823542 nonzero points; random21 columns +
   single-column stochastic repair on uncovered mask did not converge before
   deadline; deterministic sweep returned None after20 sweeps; stochastic run
   killed (log only `points (823542,7)`); **0 general covers evaluated**; no
   R2/Rphi values/drop/negative claim. w5: independent arbitrary hitting/MITM
   D-trie evaluator ready/verified on n9best, but **no general n21 K delivered
   to audit**; w4 crashed AttributeError NoneType.T at build_cover line83 (no
   JSON/K/values); w2 output empty; w1 no new phase39 general K output.
   **w2 NOW delivered honest partial docs/output:** greedy 21-column cover over pool350 (21 structured direct-sum seed columns+329 random nonzero) run12 times; residual uncovered counts `[6,62,34,4,272,4,48,216,34,258,4,62]`, min4; 1-swap repair did not close; **0 admissible general7D hitting K**, no general R2/Rphi/D-trie values evaluated; no invalid near-cover claimed; timing xlist0.46s,pool build~4s,12 attempts~12s; RREF/shear/generator moves prepared not run (no admissible base); no general R2/Rphi≤0/below-n9 claim. **w1 delivered honest partial docs/output:** efficient count hitting over823542; WLOG K=[I7|A], U0=78124; greedy pool500 14 cols leaves88 uncovered (~3.05s incl V gen; sequence78124→…→88); swap repair best18; SA30000 best10 uncovered (44.75s); rank7 guaranteed by I7 but NOT hitting; best partial columns saved; no complete general7D K; no new n21 R2/Rphi; arbitrary-K MITM trie21.py ready; Phase36 baselines verified. This strengthens construction-failure evidence (best10 uncovered after SA).
2. **w3 arithmetic correction (important):** `(5/7)^21=.0008537117341`, so
   random iid21-column **expected uncovered =823542*(5/7)^21=703.0674689,
   NOT ≈233** (brief/lead error). Fixed-vector cover probability
   `1−(5/7)^21=.999146288`, not .9997. Independent-vector Poisson heuristic
   `P(no uncovered)≈e^-703.07≈10^-305.34`; `E[U]<1` threshold
   `m*=ln823542/ln(7/5)=40.4829` columns (~2×21). Actual subspace-word
   correlations may raise hitting probability vs independence (n9 observed
   ~2e−4 vs independent heuristic e^-16.5), but random21 columns are far from
   covering; greedy/repair/structured construction needed.
3. **w3 counts/moves:** PG(6,7)137257 points/823542 nonzero vectors; 21
   columns →42 affine hyperplanes `ℓ_i=±3`, each size7^6=117649; incidences
   4,941,258, average multiplicity6.0000073; equivalent
   `K∩{0,±1,±2}^21={0}`; |K⊥|=7^14; uniform P21 face; H−L
   `14ln7−21lnθ=2.058242447593`. GL row ops trivial; RREF edits/pivot swaps
   may break hitting (full823542 test); coordinate/column permutations
   preserve hitting but not R2/Rphi/RJ/Rfull (order-dependent); triangular
   block shears preserve hitting; general shears/generator replacements need
   test. General K expected D≈3^21/7^7≈12700 vs39 n9best, requiring
   MITM10+11.
4. **No new n21 values; baselines only.** Phase36 best general-free direct
   sums: R2 min `+.050201623218` at n9best+2×n6R2min (D4719; Rphi
   `1.171275675`); Rphi min `+1.011856245252` at 2×n9Rphimin+line D5043
   (R2 `.604154186`). n9 best R2 `.006290758767`/Rphi `.429682791149` remain
   globally lowest tested. No R2/Rphi≤0 anywhere; no general n21 drop or
   counterexample. Why general K could help: dim7 direct sums positive R2
   .0502; n9 shear coupling lowered R2 .111998+→.006290759, so non-block K
   could alter D/trie/target/collision tails; no obstruction theorem/proof.
5. **No proof/uniform bound:** no all-n proof, no mixture/cover theorem
   yielding drop; no R2/Rphi counterexample. Results are a construction
   failure, not negative evidence that general7D K cannot beat n9.

## 1. Audit / missing

w3 covering theory/corrections docs present; w4 honest failure docs/output
present; w5 PTC **PASS 2/2** docs present (`general.n9_baseline`;
`audit.phase39_member_claims`), independent evaluator verified on n9best but
no general K to audit, reports w1 no output/w2 empty/w4 crash; **all w1–w5 docs present (w1/w2/w4 honest partial)**. Missing general greedy/repair cover
construction, general n21 K evaluations/R2/Rphi, local Grassmannian search on
general K, w1/w2 deliverables, w5 full audit; no all-n proof; no R2/Rphi
counterexample. No invalid support-E L; R_J/R_full already refuted; H−L
positive; no H−L/TRMI refutation. If uniform R2≥c n or Rphi≥c n proved ⇒
H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7. Global certification
unchanged: K1 n=2 `.092765173` gap `.000491897` (.52746%); p*, n2 s<1, n4
global OPEN. Corridor unchanged; EOH out of scope.
