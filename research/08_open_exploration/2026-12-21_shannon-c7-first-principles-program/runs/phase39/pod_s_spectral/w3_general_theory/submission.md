# W3 Phase-39 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-186, tree-6be26c8968d658d3). **Scope:** only `runs/phase39/pod_s_spectral/w3_general_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Cover formulation and exact sanity checks

G 7×21 columns c_j∈F7^7; bad set B(K)={a∈F7^7\{0}:a·c_j∉{3,4} ∀j}; |U|=7^7−1=**823,542**. Hitting iff B=∅. Alon–Füredi dim≤n/3=7 tight; existence via direct sums/shears; equality classification unknown.

- Any nonzero column covers S_c={a≠0:a·c∈{3,4}} of exact size **2·7^6=235,298** (fraction2/7).
- Random 21 columns: \(E|B|=(7^7−1)(5/7)^{21}=\) **703.067469** (~704), so random G far from hitting. After k random columns N0(5/7)^k.
- Systematic [I7|C]: first7 columns leave \(D_7\setminus\{0\}=\{0,\pm1,\pm2\}^7\setminus\{0\}\), size **5^7−1=78,124** (fraction .094864); 14 columns must cover it.
- Direct-sum sanity: columns [I7|2I7,3I7] (block (e_i,2e_i,3e_i) = seven lines (1,2,3)). For any a_i∈{±1,±2}, one of2a_i,3a_i∈{3,4}; exhaustive check of all78,124 D7 nonzero vectors: **0 uncovered**. Systematic tight hitting exists; equivalent to block direct sum.

## 2. Greedy/cover landscape and local moves

First column removes exactly2/7=235,298 independent of c≠0; random remaining decays(5/7)^k. Structured columns overlap less redundantly; block columns cover D7 exactly. Counting doesn't obstruct14-column cover; greedy set-cover/local search on14 columns is concrete for non-block systematic tight covers. No greedy run/classification done here. Random G at dim7 unlikely to hit (expected703 uncovered; dependencies).

**Moves:** GL7 rows leave K/metrics unchanged; column permutations → order-dependent R2/Rphi/RJ, target/Rfull invariant; column sign flip swaps3↔4 and is C7 reflection automorphism (hitting/W metrics invariant); general scaling λ≠±1 changes target set and need not preserve hitting; column replacement changes K (check cover); triangular/shear column additions preserve hitting. 18+3 shear: any φ:K18→F7³; metrics depend only effective s=v·φ∈F7^6, v=(1,1,6), 7^6=117,649 values (7^12 distinct shears); general block triangular preserves hitting.

## 3. Constructions / low-R2 structure

Direct-sum seven lines: R2=.568758478,Rphi1.067434641,D2187. Direct sums: n9bestR2²⊕L .093832729/1.185353813/D4563; n18bestR2⊕L same; n12bestR2⊕n9bestR2 .050201623; n15bestR2⊕n6bestR2 .050201623. n18 n15best+line shear .109497→.040017 (w2), still above n18 direct .01258.

Low-R2 n9 comes from sheared K6 base+line: coupling concentrates early prefix conditional distributions, collapsing ΣElog while Rphi rises; R2=.00629 is cancellation RJ−.020823+gap.027113. Direct sums .05–.57; random general G leaves ~703 bad; hitting unstructured K likely larger D/entropy without shear-aligned prefix concentration. Search should be structure-guided (block/shear/direct sums/set-cover systematic), not uniform random.

## 4. Candidate search for w1/w2/w4

1. Greedy set-cover of D7\{0} by14 columns in systematic [I7|C], start block [2I,3I], exchange maximizing coverage; local search/annealing; evaluate R2/Rphi/D of hitting covers including non-block.
2. Local moves on G: column replacement, sign flips, column orders, GL7 normalization; maintain cover check.
3. Scan effective s∈F7^6 (117,649) for18+3 shears; block-triangular n12+n9/n15+n6/n9+n9+n3; coordinate interleavings.
4. Test non-block systematic covers beyond direct sum/shear; classify tight hit spaces open.
5. Constraint-aware search (random bad703 vs systematic78124).

## 5. Obstructions / gaps

Alon–Füredi only dim≤n/3; equality unclassified. Greedy bound heuristic; no proof greedy covers in14 or impossible; no exhaustive 7D hitting search. No all-n proof; finite-state/KKT barriers Phase35; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.

## Files

- `scripts/01_cover_theory.py` → `outputs/01_cover_theory.json`
- `README.md`, `submission.md`

## Verdict / gaps

**Verified:** random expected bad703.067469; systematic bad78,124; direct-sum systematic [I7|2I7,3I7] covers all (0 uncovered); single column235,298 (2/7). **Analysis:** cover/greedy landscape, local move invariants, effective s∈F7^6 shear, constructions/direct sums, low-R2 structure rationale, candidates. **Open:** non-block systematic covers, greedy/exhaustive classification, metrics of new tight covers, all-n proof. No finite-only Θ claim.
