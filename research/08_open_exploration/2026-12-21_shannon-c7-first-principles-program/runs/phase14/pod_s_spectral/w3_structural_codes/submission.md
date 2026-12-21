# W3 Phase-14 submission to `c7-pod-s`

**Worker:** `c7-s-w3` (task-113, tree-6be26c8968d658d3). **Scope:** only `runs/phase14/pod_s_spectral/w3_structural_codes/`. No git, no installs, no `__pycache__`, no writes outside scope. Pinned Python used.

## Findings

\(G=Q_H(1,1,2,3)\): 343 vertices, degree80, α=15 exact (lead/w2), θ=17.307456172184565; \(G^2\) 117649 vertices; α(G²)≤θ²=299.548039152 (floor299). Lift m in G² →49m-word H²-invariant code in C7^8.

1. **Baseline product:** max independent set A size15 gives A×A independent in G², size **225**, lifts to **11025**=105² words in C7^8. **No construction of size226/248/above225 found.**
2. **Row-fibre:** \(Y_x=\{y:(x,y)\in I\}\); each Y_x independent in G; for x~x', Y_x∪Y_x' independent and disjoint. Row of size15 is maximum IS (dominating) ⇒ every adjacent row empty. Thus 15 full rows from a max IS use all possible mass; baseline maximal in that pattern.
3. **Max-set/private-neighbor:** ILS found **46 distinct max independent sets** of G. For each A, private rows (outside A with exactly one neighbor in A) for fixed a∈A form a clique (else A−{a} plus two private gives size16). Across all 46 sets, max independent subset in private rows is **≤1**. Reducing row a by s columns can be recovered by at most s columns from the private clique → **single-row reduction gain≤0**; no >225 via this move. Not exhaustive max sets.
4. **Upper:** only α(G²)≤⌊θ²⌋=299; no sharper row-fibre LP/clique-cover bound. Gap to baseline74; targets226,248 remain open.
5. w2 runs broader Q² ILS code search separately; no result incorporated/observed at wrap. Non-H-invariant C7^8 codes cannot simply project (need invariant union).

## Files

- `scripts/01_maxset_private.py` → `outputs/01_structural_analysis.json`, `outputs/maxsets_sample.npy`
- `README.md`, `submission.md`

## Verdict / gaps

**Certified:** G² product code225, lift11025; row full15 forces adjacent rows empty; 46 max sets private independent size≤1; single-row reduction gain≤0; θ² upper299. **Open:** any G² code size226–299; sharper upper; exact α(G²); larger H²-invariant C7^8 code construction. **No >225 construction found; no finite-only Θ claim.** Corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
