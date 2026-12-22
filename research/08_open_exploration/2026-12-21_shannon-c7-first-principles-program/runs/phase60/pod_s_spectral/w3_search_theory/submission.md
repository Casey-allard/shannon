# W3 Phase-60 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-240, tree-6be26c8968d658d3). **Scope:** only `runs/phase60/pod_s_spectral/w3_search_theory/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## 1. Hitting characterization

K rank4, columns v_j∈F7^4, codewords cK. **K hitting ⇔ ∀c∈F7^4\{0} ∃j: c·v_j∈{3,4}**; equivalently the 24 affine hyperplanes c·v_j=3,4 cover all2400 nonzero c; or K∩A^12={0}, A=F7\{3,4}={0,1,2,5,6},|A|5. Each column covers2·7³=686 coefficient vectors; union bound2400(5/7)^12≈34 useless; naive independent prob tiny. Hitting is global rare/structured.

**Rank/column validation:** D141 rank4,first9=4,last3=3,MI3ln7,hitting_bad0,zero cols0; D149neg/D171 rank4,first9=4,last3=2,MI2ln7; pure shear+swap rank4,first9=3,last3=2,MIln7. No zero columns in these; column nonzero counts in JSON. Hitting not fixed rank pattern; systematic [I4|A] valid; MI=(rA9+rB3−4)ln7.

## 2. Symmetries/canonicalization

- **GL4 left row basis:** K→AK, A∈GL4(7), exact invariance D/p/Rphi/R2. |GL4(7)|=27,811,094,169,600. Canonicalize RREF.
- **Column sign flips {±1}^12 size4096:** d_j→−d_j; hitting preserved (3↔4); D bijective same weights; C/Pnonzero/order unchanged ⇒ **Rphi,R2,RJ,Rfull invariant**. D141 all cols nonzero: sign orbit **2048**, stabilizer2 (global −1). Canonical sign: after RREF flip each column first nonzero into{1,2,3}; generic quotient ≤4096/effective2048.
- **Coordinate permutations S12:** hitting preserved, D/target/Rfull invariant; **R2/Rphi order-dependent**. Not fixed-order symmetry; explicit order search (D141 identity .573899144→perm[0,1,8,4,5,3,6,7,2,9,10,11] .569253308).
- Column scaling λ only±1 preserves alphabet/hit set. Combined raw rank4 subspaces Gaussian binomial [12 choose4]_7=1.3197383365348436e27; GL4 quotient; sign upper ~3.2e23; coordinates/orders further variable. D141 one sign orbit size2048 within GL orbit.

## 3. D141 validation/why low/bounds

Direct trie: D141 rank4,hitting bad0,rankA9=4,rankB3=3,MI3ln7,D141,R2=.341589235681,Rphi**.569253308209**,RJ.268343230513,Rfull−.047301849339,Ea3.812281431596,target2.244909977707; perm order EC first6 nondegenerate,levels7–12 deterministic; gap .227664. Low Rphi = high target + small φ gap + many deterministic levels; small D141 and max MI3ln7. Phase54 lower bound b* margin **.526230** on D141perm; Rphi≥R2 rigorous. No universal lower bound.

**Can n12 Rphi<.429682791149?** Need reduce .139570517081 (24.51%) from .569253308209; per-symbol below .035806899 vs .047437776. No theorem forbids; longer n may allow more deterministic tail/higher target, but D141 already6 deterministic levels and per-symbol only slightly below n9 (.0474378 vs .0477425). No new low found; D171/D149 Rphi .638/.658. Not expected without new high-MI/low-gap plane; no proof impossible.

## 4. Global search design

1. Canonical RREF+sign normalization, rank4 pivots; vectorized hitting check2400 nonzero c; reject/repair bad count.
2. Construct: systematic [I4|A], block/shear extensions from n9/known n12, D141/other edits; target high-MI profiles first9=4,last3=3.
3. Moves: GL4 row ops and column sign flips are symmetry only; column permutation changes order; nontrivial column mutation v_j→v_j+δe_i/replace/swap then hitting check/repair; coordinate order hillclimb.
4. Global constrained generation: CP-SAT/SAT/backtracking over4×12 entries with2400 disjunctive hitting clauses OR_j[c·v_j∈{3,4}]; repair uncovered c by column changes; simulated annealing/tabu with hitting penalty; then Rphi/order optimization.
5. Diversity: quotient GL4/signs, sample rank profiles; avoid only D141 local edits (Phase47 w4 none improved); explore other GL/order orbits, block-triangular/twisted families.
6. Validate direct D/trie, rank/hitting0, GL/sign invariance, Rphi≥R2, independent evaluator.

## Files

- `scripts/01_search_theory.py` → `outputs/01_search_theory.json`
- `README.md`,`submission.md`,`submission.json`

## Verdict / gaps

**Rigorous:** hitting=coverage characterization; GL4 invariance size2.78110941696e13; sign-flip invariance, D141 sign orbit2048/stabilizer2; coordinate permutation order effect; Gaussian binomial1.3197e27; D141/D149/D171/pure rank profiles. **Validated:** D141 hitting bad0,Rphi.569253308,R2.341589236; no new n12 lower; no Rphi<.42968. **Open:** global constrained hitting search/repair, order optimization, universal lower/all-n proof; no finite-only Θ claim; corridor `3.2588407547461085<Theta(C7)<=3.3176672073940954` unchanged.
