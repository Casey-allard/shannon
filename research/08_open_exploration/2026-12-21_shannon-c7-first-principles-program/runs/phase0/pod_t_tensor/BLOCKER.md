# BLOCKER.md — the single missing lemma / obstruction

**Task `task-47`, Pod T. Status: no corridor move. All target values below are
exact; no H with `H(T) < theta(C7)` was constructed.**

## 0. What would count as success

A sound (pattern-fitting, non-closed-clique) C7-fitting tensor `T` and a genuine
restriction-monotone multiplicative normalised functional `H` with
`H(T) < theta(C7) = 3.3176672073940954` (giving `Theta(C7) <= H(T) < theta`).
Equivalently (OBJECT §3.3): a sound C7-fitting tensor with
`Q~(T) < theta(C7)`.

## 1. The one missing lemma (two equivalent forms)

**Missing Lemma (ML).** *There exists a sound (e.g. `P3`-star-fitting) C7-fitting
tensor `T` and a restriction-monotone multiplicative normalised functional `H`
(equivalently: `T` has asymptotic subrank `Q~(T) < theta(C7)`) with
`H(T) < 3.3176672073940954`.*

or its negation, which is equally decisive:

**Missing Lemma' (ML').** *For every sound C7-fitting tensor `T` (any order, any
field) and every restriction-monotone multiplicative `H` with `H(⟨m⟩) >= m`, one
has `H(T) >= theta(C7)` — in particular the sharp form `H(T) >= 7/2 = H_f(C7)` for
every sound `T` (or at least `>= 3.317667...`).*

No proof of either form is in hand. The obstruction results below reduce ML to a
very thin locus.

## 2. What is proved, and exactly why each route is blocked

1. **Integer-valued functionals cannot win (Fact A).** For every sound C7-fitting
   `T` and every monotone multiplicative `H` with `H(⟨m⟩)>=m`, `H(T) >= Theta(C7) >
   3.25884`. Hence every integer-valued invariant (cut/tensor/slice/partition/border
   rank) is `>=4` on every sound `T`. A winning `H` must be non-integer and must
   take a value in the window `(3.2588407547, 3.3176672074)`.

2. **All cut-rank / geometric-cut functionals are `>=4` (Fact B).** Every
   bipartition flattening rank of a sound C7-fitting tensor is `>= minrank_F(C7)=4`
   (prior Stage-34 Thm 34-T2.3; also follows from integer + `Theta>3`). The
   arithmetic-tensor-geometry Gaussian cut integral (paper §2, Thm A.1) is a
   weighted geometric mean of these cut ranks with positive weights summing to 1,
   so it is `>=4 > theta` on every sound `T`, every order, every placement, every
   field. **The arithmetic-paper cut integral / geometric functional route cannot
   beat theta.** (The paper's ordinary compatible systems are genuine spectral
   points, but no explicit one is evaluable below the cut integral; the paper's
   construction targets lower bounds on wire cost, opposite to our needed upper
   bound.)

3. **All additive known spectral points are `>= 7/2 = H_f(C7) > theta`.** Prior
   Stage-34 `Thm 34-T2.2` proves for every order `s>=2`, every graph-universal
   `⊠`-sound support family (connected or disconnected), every field and blowup:
   `H_f(G) <= slice-rank/b <= asymptotic-slice-rank/b <= rho^theta/b` and over `C`
   `H_f^C(G) <= F_theta(T)/b`. On `C7`: `H_f(C7)=7/2` in every field. So CVZ quantum
   functionals `F_theta`, Strassen support functionals `rho^theta`, asymptotic
   slice rank are `>=3.5`; slice/partition/tensor/flattening ranks are `>=4`.
   (The external Mergen collapse preprint is consistent; Stage-34 is the in-repo
   proved statement covering all sound families incl. P3-star and P4 etc.)

4. **Generic P3 tensors are sealed at `>=4` by monomial degenerations (new).**
   w4's exact enumeration gives 8470 feasible monomial 4-matchings `D` for the
   P3-star support; a support `O` (nonzero off-diagonal triples) admits a
   coordinate-weight `⟨4⟩ <=_deg T` degeneration iff `E_D:=D\diag ⊆ O` for some `D`.
   The exact minimum hitting set of the `E_D` is 36 of 56 off-diagonal triples.
   Consequently **every P3-fitting `T` with at least 21 nonzero off-diagonal
   triples (at most 35 zero off-diagonals) satisfies `⟨4⟩ <=_deg T` and
   `H(T) >= 4` for every degeneration-monotone spectral point** — in particular
   all-ones P3 and every fully-supported/generic P3 tensor, and every P3 tensor
   with ≤35 zero entries off the diagonal. The Stage-30 clique certificate fails
   at one triple `(4,5,3)` (exponent −1); an adapted certificate
   `D={(0,6,6),(1,0,0),(2,1,1),(3,2,2)}` (weights `alpha=(0,-2,-4,-6,2,10,10)`,
   `beta=gamma=(0,1,2,3,4,4,5)`) seals generic P3. No certificate using only the 7
   true diagonal triples exists (exhaustive 2401/2401 infeasible).

5. **Therefore the only remaining locus for ML is:**
   - a **sparse P3-star-fitting 3-tensor** with at least 36 zero off-diagonal
     triples (at most 20 nonzero off-diagonal triples), whose zero/support pattern
     contains no `E_D` (a "degeneration-free support"); or
   - an analogous sparse escape tensor for a higher connected pattern (`P4` 189
     support, etc.);
   and a **non-additive (strictly sub-slice-rank) spectral point `H`** on it —
   necessarily `H` is not a cut rank/geometric cut integral, not `F_theta`/support/
   slice/partition, and the only known candidate is the asymptotic subrank `Q~`
   itself (or a new non-slice-rank point of the tensor asymptotic spectrum).

   Lead constructed an explicit minimal-escape support: 7 true diagonal triples +
   20 nonzero off-diagonal triples (`minimal_hitting.json`, `O` list; all-ones
   tensor has flattening ranks `(7,7,7)`). No argument currently proves
   `Q~(T) < 3.5` or `< theta` for it (or for any sparse escape tensor), and no
   argument proves `Q~(T) >= 3.5` for all sparse escape tensors either.

## 3. Precise statement of the remaining technical gap

For `T` supported on a degeneration-free sparse P3 pattern:
- Lower bound available: `Q~(T) >= Q(T) >= alpha(C7)=3` and, because `T` is sound,
  `Q~(T) >= Theta(C7) > 3.25884` (via independent sets in `C7^{⊠n}`). Also
  `Q~(T) >=` any border-subrank degeneration witness; none beyond `>=3` is
  currently found.
- Upper bounds available: `Q~(T) <= F_theta(T)`, `<= rho^theta(T)`, `<=` asymptotic
  slice rank; all these are provably `>=3.5` (Stage-34), so they do **not** give an
  upper bound below theta. A certified upper bound `Q~(T) < theta` would require
  either a new non-additive monotone multiplicative functional `H` with
  `H(T) < theta` or a direct subrank upper bound on `T^{⊗n}` (no such method is
  known; `Q~(T)` is the infimum over all ordinary spectral points).
- Thus ML is exactly the **sub-slice-rank / sub-partition-rank spectral-point
  gap** (`W1-TENSOR-03` / Stage-41 open frontier): a strictly sub-slice-rank
  monotone multiplicative invariant evaluated below `3.3177` (or a proof that the
  floor is `>= theta`/`>=3.5` for every sound fitting tensor).

**Single missing proof/obstruction to record in the ledger:**
> *Either prove `Q~(T) >= 7/2` for every sound C7-fitting tensor `T` (kills the
> single-fitting-tensor tensor-spectral-point route entirely, leaving
> `H_f(C7)=3.5` as the floor of every such functional), or construct a sound
> sparse P3-fitting `T` with `Q~(T) < theta(C7)` and its monotone multiplicative
> functional `H` (the only remaining road to `Theta(C7) <= H(T) < theta(C7)`).*

## 4. Routes explicitly NOT the blocker (closed by this pod / prior art)

- Closed clique tensors / clique-cover tensors: sealed at `>=4` (Stage-30, GL-equiv
  `⟨4⟩`), no new tensor there.
- Arithmetic-paper Gaussian cut integral / geometric cut valuation: proved `>=4`
  on all sound tensors (Fact B); the paper's spectral systems are not evaluable
  below it and target lower bounds on rank/wire cost.
- CVZ quantum functionals, Strassen support, slice/partition/tensor rank:
  `>=3.5`/`>=4` (Stage-34), including all `P3`-star and `P4` sound families.
- Generic / dense P3-star tensors: sealed at `>=4` by adapted monomial
  degenerations (w4, any ≥21 nonzero off-diagonal entries).
- Finite-level-only numbers (`alpha(C7^d)`, Lasserre/Terwilliger): not spectral
  points and asymptotically collapse; explicitly excluded by the task.
