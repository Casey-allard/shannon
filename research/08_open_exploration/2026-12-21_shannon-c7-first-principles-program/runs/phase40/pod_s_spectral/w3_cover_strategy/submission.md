# W3 Phase-40 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-189, tree-6be26c8968d658d3). **Scope:** only `runs/phase40/pod_s_spectral/w3_cover_strategy/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used. Strategy uses Phase39 w1/w4 data read-only.

## 1. Phase39 systematic-cover evidence

Systematic [I7|C14]; first7 cols leave A=D7\{0}, |A|=78124. Each column covers a·c∈{3,4}; sign c~−c same cover; coordinate/scalar column covers 2 of5 values of one a_i ⇒ **31,250** first-step (2/5).

**w1 pool12,000 (8000 dense+4000 sparse):** residual after14 **[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]**; increments **[31250,31250,6250,6250,1250,1250,250,250,50,50,10,10,2,2]** = 2×{31250,6250,1250,250,50,10,2}; after each pair residual shrinks ~×1/5: 78124→15624→3124→624→124→24→4→0. Chosen columns: sparse coordinate/short early, density grows late. Result D9533,R2=1.082317860,Rphi1.594580739,RJ.786685,Rfull−.927892,E[a]8.33428,target4.90775,Cfull.0186883.

**w4 pool~330 (250 random+80 sparse):** 2 trials residual **226,228**; local single-entry/column replacements stuck **222**; first step covers25,000 (lost6,250 vs max31,250); no hitting.

## 2. Pool design and greedy strategy

1. **Include structured columns:** all support1 scalars (42; mod sign21), support2–3 sparse, coordinate/scalar columns e_i,2e_i etc giving first coverage31,250; include direct-sum block columns2e_i,3e_i and shears/block columns from n18/n12/n15 crystals; fill dense random to pool~10k–50k. w1 12k succeeded; w4 330 failed. Large pool specifically needed at late residual (24→14→4→2→0).
2. Deduplicate modulo sign c~−c and zero; diverse supports.
3. **Greedy score:** exact max new coverage on current residual; tie-break toward low support/structured to keep D small; randomize ties for restarts. Starting first coverage31,250 matters; losing6,250 early led w4 to222.
4. **Randomization/restarts/beam:** w1 first trial succeeded; w4 2 trials failed. Many seeds, top-k/beam candidates, fresh pools; check first-step31,250.
5. **Local search/backtracking:** single replacements stuck222; use 2-column swaps, replace last columns, simulated annealing/exact cover/SAT on residual, or seed direct-sum/shear cover and perturb preserving cover.

## 3. Column choice/order ↔ D/R2/Rphi

- Column permutation changes prefix order only; D size/Rfull/target invariant; R2/Rphi/RJ order-dependent. Optimize order after cover found.
- w1 general greedy D=**9533**, R2=1.082,Rphi1.595; direct-sum seven lines D=2187,R2=.5688,Rphi1.067; structured shears/direct products D39–4563,R2 .006–.094. Generic sparse→dense greedy yields large D/high R2; low-R2 n9 crystals come from shear alignment with small base D and concentrated early prefix conditionals.
- **Low-R2 target .05 or less is implausible from generic random systematic covers**, but not impossible if C14 is constrained to sparse/structured columns or seeded from block/shear crystals. Direct sum [I7|2I,3I] is a valid structured cover (D2187); shears (18+3 effective s∈F7^6) can lower R2 (n18 .1095→.040017); n21 structured scan open. No proof D↔R2 relation; use D size/prefix proxies jointly with coverage.

## 4. Symmetry / bounds / obstructions

GL7 rows leave K; sign c~−c equivalent; scaling λ≠±1 changes target set; column perms order; column additions/triangular shears preserve hitting. General non-block covers inequivalent/classification open. Greedy set-cover has no guarantee; tight14 cols rugged (w4 222 vs w1 0). R2/Rphi positivity finite-n only; finite-state/KKT barriers Phase35; no all-n proof; no finite-only Θ claim.

## 5. Candidate directions

1. Large structured pool≥12k (support1–3 sparse+block/shear+dense random); sign dedup; top-k/beam greedy with sparse tie-break, many seeds; residual0.
2. Seed direct-sum [2I,3I]; local search/column replacements preserving cover to minimize D/sparse weight; then R2/Rphi column-order optimization.
3. Low-R2 search in structured block/shear families (18+3 s∈F7^6, n12best⊕n9best, n15best⊕n6best); random systematic covers mainly for existence/structure.
4. If stuck small residual r, exact cover/SAT/backtracking on residual or expand pool around columns covering those r.
5. Verify hitting all823542 a; compute D MITM; optimize order.

## Files

- `scripts/01_strategy.py` → `outputs/01_strategy.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Evidence:** w1 pool12k residual0 with increments two each of31250,6250,1250,250,50,10,2; w4 pool330 stuck222 (first loss6250); general cover D9533/R2=1.082/Rphi1.595 vs direct-sum D2187/.5688 vs structured .006–.094. **Strategy:** structured sparse/coordinate/block columns; large pool≥12k; exact greedy sparse tie-break, beam/restarts, local/backtracking; order optimization; low-R2 unlikely generic, pursue structured/shear covers. **Open:** low-D/low-R2 non-block systematic cover, minimal pool, all-n proof. No finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
