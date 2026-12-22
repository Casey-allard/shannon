# Pod S / W3 Phase 40 — strategy for general systematic n21 hitting covers and R2/Rphi optimization

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-189, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase40/pod_s_spectral/w3_cover_strategy/` only |
| status | phase-40 complete; strategy/theory using Phase39 w1/w4 data; w1 pool12000 succeeded residual0 with repeated coverage increments; w4 small pool stuck222; general cover D9533 R2=1.082 >> low-R2 structured crystals; candidate pool/search recommendations |

## 0. Setup / Phase39 evidence

Systematic G=[I7|C14]; first7 columns leave A=D7\{0}={{0,±1,±2}}^7\{0}, |A|=5^7−1=**78,124**. Each nonzero column c covers S_c∩A={a∈A:a·c∈{3,4}}. Sign symmetry c~−c (c and −c cover the same S_c because −{3,4}={4,3}); scaling λ≠±1 does not preserve target set. Coordinate/scalar column e_i or λe_i covers 2 values of a_i out of5 ⇒ **31,250** first-step (2/5); this is achieved by coordinate columns and is a useful max/sparse benchmark.

Phase39 w1 (pool12,000=8,000 dense random+4,000 sparse support1–4) one greedy trial:
* Residual after14: **[46874,15624,9374,3124,1874,624,374,124,74,24,14,4,2,0]** (first coverage31,250 exactly).
* Coverage increments: **[31250,31250,6250,6250,1250,1250,250,250,50,50,10,10,2,2]** = 2×{31250,6250,1250,250,50,10,2}; after each pair residual shrinks roughly factor5: 78124→15624→3124→624→124→24→4→0.
* Chosen columns: first sparse coordinate/short columns (e.g. [0,2,0,0,0,0,0],[0,3,0,0,0,0,0],[0,5,2,0,...], then support grows to dense final columns); greedy trade-off uses very sparse early columns to maximize exact elimination, dense columns only to kill final small residual.
* Result: hitting residual0; MITM D21 size **9533**; R2=**1.082317860**, Rphi=**1.594580739**, RJ=.786685063, Rfull=−.927891573 (Rfull negative allowed), E[a]=8.33428,target=4.90775,Cfull=.01868833; H−L21=2.05824>0.

Phase39 w4 small pool (250 random+80 sparse candidates per step; 2 trials) residual **226,228** after14; local single-entry/column replacements stuck **222**; no hitting. First greedy step only covered25,000 vs max31,250 (lost6,250 immediately); late residual cannot be closed with ~330 candidates.

## 1. Pool design and greedy/scoring strategy

1. **Must include structured columns:** all support1 scalars (6×7=42, mod sign21), support2–3 sparse columns, coordinate/scalar columns e_i,2e_i,... (these give first coverage31,250); include direct-sum block columns 2e_i,3e_i and columns of known shears/block-triangular n18/n12/n15 crystals; fill dense random to pool size ~10,000–50,000. w1 pool12,000 succeeded; w4 pool330 failed. Larger pool specifically helps at late residual (24→14→4→2→0) where only rare columns cover the last few vectors.
2. **Deduplicate modulo sign c~−c** (half pool) and zero columns; keep diverse supports. Dense random alone gives average coverage ~? about2/7 of current; sparse structured columns can cover exact high fractions and reach residual0.
3. **Greedy score:** exact maximum new coverage on current uncovered residual; tie-break toward low support / block-shear structured columns to keep D small and prefix-friendly; randomize tie among near-top for restarts. Stage weights: earlier columns affect all later residual; starting with31,250 coverage is important.
4. **Restarts/randomization:** w1 succeeded first trial; w4 failed2 trials; run many seeds with fresh pools; at each seed check first-step coverage31,250. Use beam search/top-k columns per step, not just argmax.
5. **Local search/backtracking when residual stays >0:** w4 single replacements stuck222; need 2-column swaps, replace last few columns, simulated annealing/exact set-cover on residual, or repair by adding candidate columns; alternatively seed from direct-sum/shear columns and perturb a few entries preserving cover. SAT/ILP over candidate columns×14 positions is a backup.

## 2. Column choice/order, D size, R2/Rphi

* D21={d∈{0,±1}^21:G d^T=0}; column permutation changes prefix order but **not D size/Rfull/target**; R2/Rphi/RJ are order-dependent. So after finding a hitting cover, optimize column order/prefix for R2/Rphi (evaluating trie cost; D unchanged).
* Column choice strongly changes D size and prefix trie. w1 general greedy D=9533, R2=1.082,Rphi=1.595; direct-sum seven lines D=2187,R2=.5688,Rphi1.067; structured shears/direct products D39–4563,R2 .006–.094. Sparse early columns + dense final columns give large D; low-R2 n9 crystals D39–41 arise from shears aligned with a small base D, with concentrated early prefix conditionals. **Random systematic covers leave D thousands and R2>1; low-R2 target .05 or less is implausible from generic greedy covers but not impossible if cover constrained to sparse/structured columns or seeded from block/shear crystals.**
* Direct sum [I7|2I,3I] is a systematic cover with residual0 and is a good structured starting seed; shears of direct-sum blocks/18+3 effective s∈F7^6 and block-triangular maps can reduce R2 (n18 shear .109→.040; n21 target open). To search low R2: constrain C14 to structured families (sparse/block/shear), minimize D size/prefix collision entropy jointly with coverage; use objective R2/Rphi only after coverage; no proof relation D↔R2.

## 3. Symmetry / equivalence

GL7 row operations leave K unchanged; systematic first7 I is a coordinate-choice normalization (choose a basis of K coord projection); column sign c~−c equivalent for coverage; coordinate scaling λ≠±1 changes {3,4} target set; column permutations reorder prefix (R2/Rphi); column additions/triangular shears preserve hitting; direct sums/shears related by block structure. General covers not block are inequivalent under these; classification open.

## 4. Low-R2 plausibility / bounds / obstructions

* w1 first successful general cover D9533,R2=1.082; far above low structured R2 .006–.094. Generic greedy pool selects dense columns late, inflating D and conditional entropy; R2/Rphi positive large. To approach .05 need block/shear alignment; systematic direct-sum R2 .5688 already far above .05, and shearing/optimizing n18/n21 structured families is more promising than random covers.
* Greedy set cover has no guarantee; tight14 columns makes residual landscape rugged (w4 stuck222 while w1 hits0 with large diverse pool). No proof pool12000 always succeeds or that14 columns can be found with small pool; direct-sum proves existence.
* R2/Rphi positivity finite-n only; no all-n proof; finite-state/KKT barriers Phase35. Alon–Füredi only dim≤7; equality classification open. No finite-only Θ claim.

## 5. Candidate directions for w1/w2/w4/w5

1. Large structured pool (≥12k): support1–3 all/most, block/shear columns, dense random fill; sign dedup; run greedy top-k/beam with sparse tie-break; repeat seeds until residual0; record chosen C.
2. Start from direct-sum [2I,3I] seeded cover; local search on C (column replacements preserving cover) to reduce D size/sparse weight; then optimize R2/Rphi over column permutations.
3. For low-R2: search within known block/shear families (18+3 effective s∈F7^6, n12best⊕n9best, n15best⊕n6best) and general block-triangular maps; compare ; random systematic covers only for existence/structure, not low R2.
4. Track residual sequence and pool composition; if stuck at small r (222 or 2), use exact cover/SAT/backtracking on residual or expand pool around sparse columns covering those r.
5. Verify hitting on all823542 a; compute D via MITM; column order optimize R2/Rphi.

## 6. Files

* `scripts/01_strategy.py` → `outputs/01_strategy.json` — residual/increment analysis from Phase39 w1/w4, pool-size comparison, first-step bound31,250, strategy/candidates/limits.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 7. Verdict / gaps

**Evidence/analysis:** w1 pool12,000 greedy residual0 with increments two each of31250,6250,1250,250,50,10,2; w4 pool330 stuck222 (first step loss6250); general cover D9533/R2=1.082/Rphi=1.595 vs direct-sum D2187/R2=.5688 and structured .006–.094. **Strategy:** include structured sparse/coordinate/block columns; large diverse pool≥12k; exact greedy with sparse tie-break, beam/restarts, then local/backtracking; optimize column order for R2/Rphi; low-R2 unlikely generic, pursue structured/shear covers. **Open:** low-D/low-R2 systematic non-block cover, pool minimality, all-n proof. No finite-only Θ claim.
