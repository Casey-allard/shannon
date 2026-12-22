# Pod S / W3 Phase 60 — theory/design for global n12 hitting-subspace Rphi search; symmetries, canonicalization, bounds and validation

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (task-240, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase60/pod_s_spectral/w3_search_theory/` only |
| status | phase-60 complete theory/design; D141 hitting/rank profiles revalidated; GL4/sign/order symmetry group sizes; hitting coverage characterization; no universal lower bound; no new n12 lower found; no all-n proof |

## 1. Hitting characterization

Represent rank4 K by column vectors v_j∈F7^4, j=1..12 (K 4×12; codewords cK for c∈F7^4). Then
\[
K\ \text{hitting}\iff \forall c\in F7^4\setminus\{0\}\ \exists j:\ c\cdot v_j\in\{3,4\}.
\]
Equivalently the 24 affine hyperplanes \(\{c:c·v_j=3\}\) and \(\{c:c·v_j=4\}\) cover all2400 nonzero coefficient vectors; or
\[
K\cap A^{12}=\{0\},\qquad A=F7\setminus\{3,4\}=\{0,1,2,5,6\},\ |A|=5.
\]
Each column covers2·7³=686 coefficient vectors; union bound over2400 is 2400(5/7)^12≈34 (useless); naive independent probability (1−(5/7)^12)^2400 is tiny—hitting is a strong global condition. Straight random rank4 matrices rarely hit unless constructed/repaired.

**Projection rank patterns (validated):**
* **D141:** rankK4, first9=4 (=k injective), last3=3 (full), zero columns0; MI=(4+3−4)ln7=**3ln7**.
* **D149neg,D171:** rank4, first9=4, last3=2; MI2ln7; zero columns0.
* **pure shear+swap:** rank4, first9=3, last3=2; MIln7.
Other patterns possible (first9 rank3 or4; last3 rank1/2/3; zero columns allowed but reduce effective length); MI=(rank first9+rank last3−4)ln7. Hitting imposes coordinate-value3/4 coverage, not a fixed rank profile. Systematic forms [I4|A] are valid canonical coordinates; hitting then requires every nonzero c to hit either c_i∈{3,4} in identity part or A columns.

## 2. Symmetry / canonicalization

* **GL4 row basis:** K→A K, A∈GL4(7), leaves subspace/D/p/Rphi/R2 identical. |GL4(7)|=(7⁴−1)(7⁴−7)(7⁴−7²)(7⁴−7³)=**27,811,094,169,600**. Canonicalize by RREF (first nonzero pivot1, eliminate column).
* **Coordinate sign flips:** diagonal ε_j∈{±1} sends d_j→ε_j d_j, codeword coordinate value3↔4, so preserves hitting; D maps bijectively with same weights; conditional C/Pnonzero/order unchanged ⇒ **Rphi,R2,RJ,Rfull all invariant** (fixed order). Group size2¹²=4096. D141 columns all nonzero; sign orbit size **2048**, stabilizer2 (global −1: K→−K same rowspace); canonicalize by flipping each column so first nonzero entry lies in{1,2,3} after RREF. Generic quotient up to4096 (effective2048 for no zero columns).
* **Coordinate permutations S12:** preserve hitting? Any permutation maps coordinates; hitting remains (values3/4 preserved) and D/target/Rfull invariant. **R2/Rphi are order-dependent**, so for fixed order not a symmetry; instead an explicit search dimension (D141 identity Rphi.573899144→perm [0,1,8,4,5,3,6,7,2,9,10,11] .569253308). Coordinate permutation of K must be paired with same order of evaluation to keep metrics.
* **Column scaling λ∈F7*:** only λ=±1 preserves allowed difference alphabet{0,±1} and hit set{3,4}; other λ not symmetries.
* Combined canonical search space: row RREF modulo GL4, column sign normalization (±), optional coordinate-order variable; total raw rank4 subspaces = Gaussian binomial \([12\choose4]_7\)=**1.3197383365348436e27**; GL4 quotient; sign quotient upper ~3.2e23; coordinate permutations would identify ordered versions. D141 is one sign orbit of size2048 within its GL orbit.

## 3. Why D141 is low (validated) / bounds

Direct trie: D141 rank4,hitting bad0 (2400 nonzero),rankA9=4,rankB3=3,MI3ln7,D141,R2=.341589235681,Rphi=**.569253308209**,RJ=.268343230513,Rfull=−.047301849339,E[a]=3.812281431596,target=2.244909977707; perm order EC first6 nondegenerate,levels7–12 deterministic; gap Rphi−R2=.227664. Low Rphi arises from high target + small φ gap with many deterministic tail levels; D141 small and fully entangled (MI3ln7). Phase54 explicit lower bound b* gives margin **.526230** on D141perm; rigorous Rphi≥R2 holds. No universal lower bound; Rphi can in principle vary.

**Can Rphi<.429682791149 at n12?** Need reduce .139570517081 (24.51%) from .569253308209; per-symbol below .035806899 vs .047437776. No theorem forbids; longer n may have more deterministic levels/higher target, but n9 has per-symbol .0477425 and n12 currently only slightly better .0474378. D141 has6 deterministic levels already; further large drop would require a new low-gap/high-MI plane; not observed (Phase29/50/54 searches; D171/D149 Rphi .63–.66). No universal lower bound/expected-value claim.

## 4. Search strategies for global hitting subspaces

1. **Canonical RREF + sign normalization**; enforce rank4 (4 pivot columns); evaluate hitting all2400 nonzero c fast via vectorized cK mod7; reject/repair bad count>0.
2. **Direct constructions:** systematic [I4|A]; block/shear extensions from n9 hitting planes or known n12 planes (K9⊕L, swaps, edits); D141 local neighborhood; high-MI target profiles rank first9=4,last3=3.
3. **Hitting-preserving/exact moves:** GL4 row ops and column sign flips are symmetry moves (no new orbit); column permutation changes order (optimize Rphi); nontrivial column mutations v_j→v_j+δe_i / replace v_j / swap columns, then check hitting/repair; coordinate swap/order hillclimb.
4. **Global constrained generation:** CP-SAT/SAT/backtracking over 4×12 entries with2400 disjunctive hitting clauses (OR_j [c·v_j∈{3,4}]); repair bad coefficient set by adding/mutating columns to cover; simulated annealing/tabu with hitting penalty; then Rphi local search and order optimization.
5. **Diversity:** quotient GL4/signs; sample across rank profiles (first9 rank3/4,last3 1/2/3); avoid only D141 local edits (Phase47 w4 local edits found no improvement); search other GL/order orbits and block-triangular/twisted families.
6. **Validation:** direct D enumeration/trie, rank/hitting bad0, target/Rfull invariance under GL/sign/permutation with order, Rphi≥R2/Rphi positive; cross-check with independent evaluator (p36/w2).

## 5. Files

* `scripts/01_search_theory.py` → `outputs/01_search_theory.json` — hitting/rank/column counts for D141,D149,D171,pure_swap; GL4/Gaussian/sign orbit D141 counts; single-codeword coverage/union heuristic.

Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 6. Verdict / gaps

**Rigorous:** hitting=coverage of F7^4\{0} by affine hyperplanes c·v_j∈{3,4}; GL4 row invariance size2.78110941696e13; sign-flip invariance; D141 sign orbit2048/stabilizer2; coordinate permutation order effect; Gaussian binomial1.3197e27. **Validated:** D141 rank profile/hitting bad0/D141/Rphi.569253308,R2.341589236; D149/D171/pure profiles; no new lower n12 Rphi; no Rphi<.42968. **Open:** global hitting search/repair, full Rphi evaluation/order optimization, no universal lower/all-n proof; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
