# Pod S / W3 Phase 39 — general 7D hitting subspaces n21: cover formulation, random/greedy bounds, shears and local moves

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-186, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase39/pod_s_spectral/w3_general_theory/` only |
| status | phase-39 complete; cover formulation + exact sanity checks (random expected bad703.067, systematic remaining78124, direct-sum systematic covers all with0 uncovered); local moves/shears/constructions/candidates; no all-n proof |

## 0. Generator/cover formulation

Write K≤F7^21 dim7 as row span of generator G (7×21), columns c_j∈F7^7; codeword for a∈F7^7 is aG=(a·c_1,…,a·c_21). Hitting condition K∩B21={0} (B={0,±1,±2}) ⇔ for every nonzero a, some coordinate \(a·c_j∈\{3,4\}\). Bad set
\[
B(K)=\{a∈F7^7\setminus\{0\}: a·c_j\notin\{3,4\}\ \forall j\},\qquad |F7^7\setminus\{0\}|=7^7-1=823,542.
\]
Hitting ⇔ B(K)=∅. Since K dim7=n/3, Alon–Füredi polynomial bound k≤n/3 is tight; hitting exists (direct sums/shears). Equality classification is not known; Alon–Füredi does not say every tight K is block/direct-sum.

For any nonzero column c, \(S_c=\{a≠0:a·c∈\{3,4\}\}\) has exactly \(2·7^6=235,298\) elements (for uniform a on F7^7, a·c uniform), fraction2/7 of U=F7^7\{0}. For random independent columns c_j, each a survives with prob(5/7)^21:
\[
E|B(K)|=(7^7-1)(5/7)^{21}=\mathbf{703.067469}\approx704.
\]
So a random 7×21 G leaves ~703 bad vectors; hitting is a rare correlated cover event (expected uncovered not a proof of nonexistence, but random search is unpromising). After k random columns expected bad N0(5/7)^k: k=7→?; k=14→?; k=21→703.067; k=28→? (see JSON).

**Systematic [I7|C]:** first seven columns e_i give aG=(a_1,…,a_7). Bad vectors must have all a_i∈{0,±1,±2}; initial bad set \(D_7\setminus\{0\}=\{0,\pm1,\pm2\}^7\setminus\{0\}\), size **5^7−1=78,124** (fraction .094864 of U). The remaining14 columns c_1..c_14 must cover all78,124 bad vectors by the14 linear forms \(a·c_j∈\{3,4\}\).

**Direct-sum sanity check:** columns \([I_7|2I_7,3I_7]\), i.e. within each 3-coordinate block (e_i,2e_i,3e_i), are row-space equivalent to seven direct-sum hitting lines (1,2,3) in F7^3. Every nonzero a∈D7 has some a_i≠0 coordinate; for a_i∈{±1,±2}, one of2a_i,3a_i lies in{3,4}. Exhaustive check of all78,124 nonzero D7 vectors: **0 uncovered**. So systematic tight hitting exists and is dual to the block direct sum.

## 1. Greedy cover / expected bounds / landscape

* Any first column removes exactly235,298 of823,542 (2/7), independent of c≠0. Random remaining fraction(5/7)^k. Structured columns with overlapping S_c cover less redundantly; the block columns for systematic [I7|2I7,3I7] cover D7 exactly (no redundancy relative to needed set).
* Counting does not obstruct14 columns covering78,124 (each block column covers a large subset;14 suffice). A greedy set-cover on D7\{0} with candidate columns, or local search on the14 columns, is a concrete route to non-block systematic tight covers. No greedy run/orbit classification performed here; random7×21 G is far from hitting (~703 uncovered).
* **Local moves:** GL7 row operations leave K unchanged (metrics invariant); column permutation changes prefix order (R2/Rphi/RJ order-dependent; target/Rfull/weight enumerator invariant); column sign flip c_j→−c_j swaps3↔4 and is a C7 reflection automorphism (hitting and W metrics invariant); general scaling λ≠±1 changes {3,4} target and does not preserve hitting; replacing a column changes K and may preserve/break hitting (check via cover); triangular/shear column additions changing later-block columns by earlier hitting blocks preserve hitting. Arbitrary column permutations/interleavings can be used for order optimization.
* **Shears:** 18+3 extension K18 hitting dim6, L=(1,2,3) last3; any φ:K18→F7³ gives hitting K21; metrics depend only on effective \(s=v·φ∈F7^6\), v=(1,1,6), 7^6=117,649 values (7^12 distinct shears); general block-triangular maps preserve hitting by first nonzero diagonal block (Phase34/36).

## 2. Known constructions / why low-R2 crystals are structured

| construction | R2 | Rphi | D |
|---|---:|---:|---:|
| direct sum seven lines | .568758478 | 1.067434641 | 3^7=2187 |
| 18+3 direct/shear K18⊕L | candidate; split n15best⊕line .1094974, shear w2 .040017; n21 direct n12best⊕n9best≈.0502016 | — | — |
| n9bestR2²⊕L3 | .093832729 | 1.185353813 | 4563 |
| n18bestR2⊕L3 | .093832729 | — | — |
| n12bestR2⊕n9bestR2 | .050201623 | — | — |
| n15bestR2⊕n6bestR2 | .050201623 | — | — |

Low-R2 n9 crystal arises from sheared K6 base+line: shear couples differences and concentrates early prefix conditional distributions, collapsing ΣElog while Rphi rises; tiny R2=.00629 is crystal-specific cancellation RJ=−.020823+gap .027113. Direct sums have R2 .05–.57; random general 7×21 G leaves expected703 bad, and even a hitting unstructured K would generally have larger D/state entropy without shear-aligned prefix concentration. Thus search is best guided by block-triangular/shear/direct-sum structure and systematic cover designs, not uniform random G.

## 3. Candidate search ideas for w1/w2/w4

1. Greedy set-cover of D7\{0} by14 columns in systematic [I7|C]: start direct-sum columns [2I,3I], exchange candidates maximizing uncovered coverage; local search/annealing; then evaluate R2/Rphi/D for hitting covers (including non-block covers).
2. Local moves on G: column replacement, sign flips, column permutations/orders, GL7 normalizations; maintain coverage/hitting via bad-set check; compare R2/Rphi.
3. Scan 18+3 effective s∈F7^6 (117,649) and block-triangular n12+n9/n15+n6/n9+n9+n3 families, with coordinate interleavings.
4. Test whether systematic non-block covers exist beyond block direct sum/shears (e.g. greedy covers), and their metrics; classification of tight hitting K open.
5. Track hard constraints: expected random bad703, systematic initial78124; local changes seldom keep hitting, so constraint-aware set-cover search preferred.

## 4. Obstructions / gaps

* Alon–Füredi gives only dim≤n/3; equality cases not classified. Direct sums/shears establish existence; non-block systematic covers possible but not constructed/classified.
* Greedy cover bound is heuristic; no proof greedy reaches cover in14 or cannot; no exhaustive search of 7D hitting spaces.
* No all-n proof; R2/Rphi positivity remains computational finite-n; finite-state/KKT barriers Phase35. No finite-only Θ claim; corridor unchanged.

## 5. Files

* `scripts/01_cover_theory.py` → `outputs/01_cover_theory.json` — exact expected/size counts, direct-sum systematic cover check (0 uncovered), cover interpretation/greedy notes, local moves, constructions, low-R2 explanation, candidates.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Verified:** random expected bad=(7^7−1)(5/7)^21=703.067469; systematic bad5^7−1=78124; direct-sum systematic [I7|2I7,3I7] covers all78124 (0 uncovered); single column covers235298 (2/7). **Analysis:** greedy/set-cover landscape, local moves invariants, effective shear s∈F7^6, known constructions/direct sums, low-R2 structure rationale, candidate families. **Open:** non-block systematic covers, greedy/exhaustive classification, actual metrics of new tight covers, all-n proof. No finite-only Θ claim.
