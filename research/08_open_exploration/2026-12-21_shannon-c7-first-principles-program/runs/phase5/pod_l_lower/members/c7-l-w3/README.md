# c7-l-w3 — Phase 5: size-22 row-fibre pattern enumeration and lift refutations (PARTIAL, honest timeout)

Worker `c7-l-w3` (Pod L, task-73), Phase 5. Target: decide whether
`alpha(Q^2)` is 21 or 22 for `Q=Q_(1,2,3)` by analyzing size-22 row-fibre
relaxation solutions `m` (`sum m=22`, `m_x in {0,...,4}`, `sum_{x in C}m_x<=4`
for every maximal clique `C` of `Q`), classifying them up to `Aut(Q)` and
testing lifts `H_m -> complement(Q)` by exhaustive arc-consistency/MRV
backtracking.

Deliverables: this README, `submission.json`, `scripts/`, `outputs/`.
**No completion of the full enumeration was reached before the lead deadline.**

---

## 0. Bottom line

* **Rigorous interval unchanged: `21 <= alpha(Q^2) <= 22`**
  (`alpha(G') in [20,21]`). **NO proof of `alpha(Q^2)<=21` is claimed**, and
  **no 22-set was found**.
* **Certified partial coverage:** `67` distinct `Aut(Q)`-orbits of size-22
  row-fibre integer solutions `m` were enumerated and tested; **all 67 lift
  tests are UNSAT** (no homomorphism `H_m -> complement(Q)`). Every tested
  `m` has entries in `{0,1,2}`, sum22; pattern breakdown:
  - `61` orbits with pattern `(rows_with_2=0, rows_with_1=22)` (binary
    supports of size22),
  - `3` orbits with `(1,20)`,
  - `2` orbits with `(3,16)`,
  - `1` orbit with `(2,18)`.
  Total vertices covered by the orbits: 67 orbit classes (orbit sizes 147/294
  as recorded in `outputs/m22_enumerate.json`).
* **The enumeration did NOT reach infeasibility.** The running MILP
  (row-fibre constraints + no-good cuts for all Aut orbit members) was
  stopped by the lead deadline while still returning feasible unseen
  solutions. Therefore this is **partial exact coverage only, not a proof of
  `alpha(Q^2)<=21`**. The remaining orbits are unclassified.

---

## 1. What was done

### 1.1 Size-22 row-fibre model

For an independent set `S⊂Q^2=Q⊠Q`, row fibres `S_x={y:(x,y)∈S}` satisfy:
`|S_x|∈{0,...,4}` and `Σ_{x∈C}|S_x|<=alpha(Q)=4` for every clique `C` of
`Q` (the union over a clique of rows is independent in `Q`). Phase-4 lead
showed `m_x>=3` cannot occur at `sum m=22` (with `m_0>=3` max sum is19), so
every size-22 solution has entries in `{0,1,2}`. The lift condition for a row
count vector `m` is a graph homomorphism
```
H_m -> complement(Q),
```
where `H_m` replaces each row `x` by a clique of `m_x` copy-vertices, with
complete bipartite adjacency between copies of adjacent rows (`x~x'` in
`Q`), and no edges between non-adjacent rows. (Within a row the `m_x` chosen
columns must be distinct and non-adjacent in `Q`; adjacent rows must have all
cross differences in the 22-element non-edge set `A=Z7^2\S0`.) This is the
"hom H_m -> complement(Q)" formulation.

### 1.2 Enumeration method (`scripts/enumerate_m22.py`)

* Build `Q` (49 vertices), its `1379` maximal cliques (`49` size-8, `1330`
  size-7), and `Aut(Q)=Z7^2⋊C6` (`294` elements).
* Encode `m_x = u_x + w_x` with binary `u_x=1_{m_x>=1}`,
  `w_x=1_{m_x>=2}`, `w_x<=u_x`, and maximize feasibility under
  `Σ_C m_x<=4`, `Σ_x m_x=22`, with WLOG `u_0=1` (vertex-transitivity).
* On each new solution, compute its full `Aut(Q)`-orbit and add standard
  binary no-good cuts for every orbit member
  (`Σ_{ones} z − Σ_{zeros} z <= #ones−1` for both `u` and `w`), then re-solve
  for the next orbit.
* For each orbit representative, run exhaustive arc-consistency + MRV
  backtracking (MAC) for `H_m -> complement(Q)`; WLOG the first copy maps to
  `(0,0)` (complement is vertex-transitive). All tests completed without
  hitting the node limit (maximum nodes `27953 ≪ 200000`). All returned UNSAT.

### 1.3 Files / persistence

* `outputs/enumerate_m22_log.txt` — full live log (60+ orbit lines listed
  before termination; final parsed count **67**).
* `outputs/m22_enumerate_progress.json` — periodically updated progress
  snapshot (may lag final log).
* `outputs/m22_enumerate.json` — final parsed partial result: `completed:
  false`, `num_orbits_tested: 67`, `all_lifts_false: true`,
  `any_node_limit_hit: false`, full orbit list and pattern counts.
* `scripts/enumerate_m22.py` — reproducible enumerator/lift tester (was
  running when stopped; script writes final JSON on normal completion).
* No `M22_FOUND` file exists; no binaries/scratch were created.

---

## 2. Status, blockers, next steps

* **Exact `alpha(Q^2)` remains in `{21,22}`**; no new rigorous bound beyond
  Phase 4. The partial coverage proves only that the 67 enumerated orbits
  (including 61 binary size-22 support orbits) do not lift.
* **Why many orbits:** size-22 binary supports are numerous — even after
  fixing `u_0=1` and cutting full `Aut(Q)` orbits, the MILP kept producing
  new binary size-22 supports (61 binary orbits found before timeout), plus
  a few non-binary patterns; no simple classification into 12/removal orbits
  (those only cover subsets of the 147 size-23 supports) exhausts them.
* **To finish `alpha(Q^2)<=21`:** continue the same orbit enumeration to
  MILP infeasibility (or parallelize/faster MILP), or find a structural
  universal obstruction for all `H_m -> complement(Q)`; alternatively
  construct a 22-set. The known fraction `chi_f(H_m)=5.5<6.125=chi_f(\bar Q)`
  does **not** obstruct homomorphisms for sampled binary supports.
* Theta-tightness: no new all-n result; Phase-4 finite defect bounds
  (`delta_2 >= 0.19160831` from `alpha<=22`, `phi_2 >= 0.00421115`) remain
  unchanged. One-way conditional `Theta(Q)=theta(Q) => Theta(C7)=theta(C7)`
  unchanged; converse not established.
