# c7-l-w3 — Phase 4: exclusion of alpha(Q^2)=23; row-fibre supports and homomorphism obstruction

Worker `c7-l-w3` (Pod L, task-66), Phase 4. Target: close
`alpha(Q^2) in {21,22,23}` for `Q=Q_(1,2,3)` (`theta(Q)=5.216754752740535`,
`alpha(Q)=4`, maximal cliques of `Q`: 1379 = 49 size-8 + 1330 size-7).
Phase-3 interval was `21 <= alpha(Q^2) <= 23`.
Deliverables: this README, `submission.json`, `scripts/`, `outputs/`.

Run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/supports_and_hom.py`.

---

## 0. Main result

**Proved (computer-assisted exact): `alpha(Q^2) <= 22`.**
Together with the Phase-3 verified 21-set:
```
21 <= alpha(Q^2) <= 22,     alpha(G') = alpha(Q^2)-1 in [20,21].
```
Previously the exact value was only known in `{21,22,23}`; `23` is now
excluded. The proof has three steps, all in
`scripts/supports_and_hom.py` / `outputs/supports_and_hom.json`:

1. **All optimal row-fibre solutions are 0/1 supports (MILP).**
   The maximal-clique row-fibre integer LP
   `max sum_x m_x`, `m_x in {0,...,4}`, `sum_{x in C}m_x <=4` for all 1379
   maximal cliques `C` of `Q`, has optimum **23** (reproduced; Pod V phase3).
   Adding binary `z_x` with `2z_x <= m_x` and maximizing `sum z_x` at
   `sum m=23` gives optimum `4.2e-14` (=0): **no optimal row-fibre solution
   has any `m_x >= 2`**. Hence every optimal `m` is the indicator of a
   23-subset `S0⊂V(Q)` with `|S0∩C|<=4` for every clique `C` (equivalently
   `omega(Q[S0])<=4`).

2. **The optimal supports form one Aut(Q)-orbit of size 147.**
   `|Aut(Q)|=294` (`Z7^2 ⋊ C6`). The orbit of one optimum has 147 distinct
   subsets (stabilizer order 2). Adding the no-good cut
   `sum_{i in S}x_i <=22` for all 147 orbit members and re-solving gives
   **infeasible**; therefore every optimal 0/1 support is an Aut(Q)-translate
   of the representative `S0` (orbit size 147).

3. **No support lifts to an independent 23-set: no graph homomorphism
   `Q[S0] -> complement(Q)`.** Fixing WLOG `f(sup[0])=(0,0)` (the simple
   complement `\bar Q` is vertex-transitive because `Aut(Q)=Aut(\bar Q)`
   acts transitively), exhaustive arc-consistency backtracking (MAC) proves
   there is **no** function `f:S0→V(Q)` mapping every edge `xx'` of `Q[S0]`
   to a distinct non-adjacent pair `f(x),f(x')` in `Q` (i.e. an edge of
   `\bar Q`); non-edges are unconstrained. The search tree has **23 nodes**
   and completes in ~1.2 s.

   *Why this is exactly a lift:* a 23-independent set `I⊂Q^2` whose row
   counts are 0/1 chooses one column `f(x)` for each `x∈S0`. For an edge
   `xx'` of `Q[S0]`, `(x,f(x))` and `(x',f(x'))` are adjacent in `Q^2` iff
   `f(x),f(x')` are equal or related in `Q`; independence is precisely the
   homomorphism condition. Since all optimal supports lie in one Aut(Q)
   orbit and homomorphism existence is invariant under replacing `S0` by an
   Aut translate, the representative refutation covers every support.
   Combined with step 1, any independent 23-set would give such a support
   and homomorphism, contradiction. Hence `alpha(Q^2)<=22`.

**Structural data of the representative support `H=Q[S0]`.**
`S0` has 23 vertices; `H` has **128 edges**, degree distribution
`{10:5, 11:10, 12:8}`, **204 triangles**, **101 K4s**, clique number 4
(as imposed by the fibre constraints), connected. The target complement
`\bar Q` is 22-regular on 49 vertices with clique number `alpha(Q)=4`
(735 K4s); `H->\bar Q` would map each of the 101 K4s injectively onto a
maximum independent 4-set of `Q`. The MAC search is an exact exhaustive
certificate of non-existence (no LP/Hall shortcut is claimed).

---

## 1. Context and status

* **Bounds now:** `21 <= alpha(Q^2) <= 22`. Lower 21 is the Phase-3 verified
  non-product 21-set (independent verification, 210 pairs; w1). No 22-set
  was constructed in this round; exact value remains in `{21,22}`.
* **`G'` consequences:** `alpha(G')=alpha(Q^2)-1 in [20,21]` (phase-3
  translation argument; `G'=Q^2[Nbar(0)]` has 1672 vertices, order-72
  stabilizer, 45 vertex orbits). Everything else from Phase 3
  (`omega(G')=64`, spectrum, 42816 ordered-pair orbits, theta(G') not
  computed) is unchanged.
* **Theta-tightness / defect update (finite only).** For every independent
  `S⊂Q^2`, `delta_2 = 1-|S|/theta(Q)^2 >= 1-22/theta(Q)^2 =
  0.19160831076096263`, and with the Phase-2 positive dual maximum
  `mu_max2=49*25.270744108=1238.266...`,
  `phi_2(S) >= theta(Q)^2 delta_2/mu_max2 = 0.00421115350635`.
  The verified Phase-3 20/21-sets are well inside these bounds. This is
  still a **finite-level** strict gap `alpha(Q^2)<=22<theta(Q)^2=27.21453`.
  No all-`n` multiplicative bound below `theta(Q)` and no asymptotic
  `Theta(Q)<theta(Q)` proof were found; the conditional implication remains
  one-way: `Theta(Q)=theta(Q) => Theta(C7)=theta(C7)` (converse NOT
  established; contrapositive `Theta(C7)<theta => Theta(Q)<theta(Q)`).
* **Why no asymptotic consequence:** alpha is not submultiplicative; the
  fibre/homomorphism exclusion is specific to level 2. Delsarte LP,
  Schrijver theta' and theta all equal `theta(Q)^n` on all powers (Phase 2),
  so no scheme-LP gap is available.

---

## 2. Files

* `scripts/supports_and_hom.py` → `outputs/supports_and_hom.json`
  (and `*_stdout.txt`): maximal cliques 1379, row-fibre ILP optimum23,
  all-optimal-m-0/1 certificate, unique Aut orbit size147, support/H data,
  MAC homomorphism refutation (23 nodes), interval `[21,22]`.
* `README.md`, `submission.json`.

**Honest status.** New proved finite bound: `alpha(Q^2)<=22`
(superseding Phase-3 `<=23`); combined with verified lower21:
`alpha(Q^2)∈{21,22}`. Exact value, `Theta(Q)=theta(Q)`, and any strict
asymptotic upper bound remain open. No new runs or writes outside this
member directory.
